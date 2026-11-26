"""vcc prep for production-valcheck-v1 (validation A/B/C copy), launched by the unchanged J watchdog as
<A2D>/j_prep_only.py (the watchdog's fixed wrapper name; this file is copied there). Mode from VALCHECK_PREP_MODE:
  dryrun  vcc prep <copy> -g gene_names.csv --perts pert_counts.csv --dry-run
  full    vcc prep <copy> -g gene_names.csv --perts pert_counts.csv -o <work>/production_valcheck_v1.vcc
The same command shape as the toki315 validation prep (official validation bundle files; contexts A,B,C, 400 cells per
target and 18533 genes are vcc's defaults). It runs in its own systemd scope named vcc-mock-def-full-prep-valcheck-*
so the watchdog's prep-scope pattern (vcc-mock-def-full-prep-*) finds it; the dry-run scope says "dryrun" (not
"dry-run") so the watchdog watches it too. TMPDIR is data/interim/_preptmp (the large disk). Never submits.
"""
import datetime as dt
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path("/home/user/vcc_mock_rehearsal")
WORK = ROOT / "data/interim/production_runs/validation_leaderboard/production_valcheck_v1"
H5AD = WORK / "prediction_ABC.h5ad"
VCC = WORK / "production_valcheck_v1.vcc"
GENES = ROOT / "data/external/vcc_2026_controls/gene_names.csv"
PERTS = ROOT / "data/external/vcc_2026_controls/pert_counts.csv"
TMP = ROOT / "data/interim/_preptmp"
MODE = os.environ.get("VALCHECK_PREP_MODE", "")


def now():
    return dt.datetime.now().astimezone().isoformat(timespec="seconds")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def size_gib(t):
    u = {"B": 1 / 2 ** 30, "K": 1 / 2 ** 20, "M": 1 / 2 ** 10, "G": 1.0, "T": 1024.0}
    m = re.match(r"([\d.]+)([BKMGT]?)", t)
    return float(m.group(1)) * u.get(m.group(2) or "B", 1 / 2 ** 30)


def scope_usage(unit):
    txt = ""
    for _ in range(20):
        txt = subprocess.run(["journalctl", "--user", "-u", f"{unit}.scope", "--no-pager", "-o", "cat"],
                             capture_output=True, text=True).stdout
        if "Consumed" in txt:
            break
        time.sleep(1)
    c = [l for l in txt.splitlines() if "Consumed" in l]
    mem = re.search(r"([\d.]+[BKMGT]?) memory peak", c[-1]) if c else None
    swp = re.search(r"([\d.]+[BKMGT]?) memory swap peak", c[-1]) if c else None
    return dict(memory_peak_gib=size_gib(mem.group(1)) if mem else None,
                swap_peak_gib=(size_gib(swp.group(1)) if swp else 0.0) if c else None,
                oom=bool(re.search(r"(?i)out of memory|oom[- ]kill|oom killer", txt)),
                journal=[l for l in txt.splitlines() if l.strip()][-3:])


def main():
    if MODE not in ("dryrun", "full"):
        print(f"refused: VALCHECK_PREP_MODE={MODE!r}")
        return 4
    TMP.mkdir(parents=True, exist_ok=True)
    unit = f"vcc-mock-def-full-prep-valcheck{'-dryrun' if MODE == 'dryrun' else ''}-{dt.datetime.now():%H%M%S}"
    log = Path(f"{VCC}.{'dry_run' if MODE == 'dryrun' else 'prep'}.log")
    vcc_args = ["vcc", "prep", str(H5AD), "-g", str(GENES), "--perts", str(PERTS)]
    vcc_args += ["--dry-run"] if MODE == "dryrun" else ["-o", str(VCC)]
    if MODE == "full" and VCC.exists():
        print(f"refused: {VCC} exists")
        return 4
    argv = ["systemd-run", "--user", "--scope", "--quiet", f"--unit={unit}", "-p", "OOMPolicy=continue", "--",
            "env", f"TMPDIR={TMP}", *vcc_args]
    t0 = time.time()
    print(f"[{now()}] {MODE}: {' '.join(vcc_args)} (scope {unit}, TMPDIR {TMP})", flush=True)
    with open(log, "w") as f:
        rc = subprocess.call(argv, cwd=ROOT, stdout=f, stderr=subprocess.STDOUT)
    res = dict(mode=MODE, at=now(), unit=unit, argv=argv, vcc_args=vcc_args, rc=rc, seconds=round(time.time() - t0, 1),
               log=str(log), log_sha256=sha(log), input_h5ad=str(H5AD), genes=str(GENES), genes_sha256=sha(GENES),
               perts=str(PERTS), perts_sha256=sha(PERTS))
    res.update(scope_usage(unit))
    if MODE == "full" and rc == 0 and VCC.exists():
        s = sha(VCC)
        Path(f"{VCC}.sha256").write_text(s + "\n")
        res.update(vcc=str(VCC), vcc_sha256=s, bytes=VCC.stat().st_size, input_h5ad_sha256=sha(H5AD))
        Path(f"{VCC}.record.json").write_text(json.dumps(dict(
            vcc=str(VCC), vcc_sha256=s, bytes=res["bytes"], input_h5ad=str(H5AD), input_h5ad_sha256=res["input_h5ad_sha256"],
            prep_contexts="A,B,C", prep_cells_per_pert=400, prep_gene_dim=18533, genes=str(GENES),
            genes_sha256=res["genes_sha256"], perts=str(PERTS), perts_sha256=res["perts_sha256"], command=vcc_args,
            prep_seconds=res["seconds"], prep_finished=now(), prep_log=str(log)), indent=1))
    (WORK / "watch" / f"prep_{MODE}_result.json").write_text(json.dumps(res, indent=1, default=str))
    print(f"[{now()}] {MODE}: rc {rc} in {res['seconds']} s; memory {res.get('memory_peak_gib')} GiB, swap "
          f"{res.get('swap_peak_gib')} GiB, oom {res.get('oom')}", flush=True)
    return 0 if rc == 0 and res.get("memory_peak_gib") is not None else (rc or 5)


if __name__ == "__main__":
    sys.exit(main())
