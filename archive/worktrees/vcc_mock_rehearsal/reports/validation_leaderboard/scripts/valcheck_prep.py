"""production-valcheck-v1 steps 9-10: resource preflight, vcc prep --dry-run (resource review gate), full prep,
independent validation. Both prep runs are watched by the J attempt-3 watchdog, unchanged: orchestrate.py is read
once, its SHA-256 must equal the approved value, and exactly those bytes are executed; only attempt identifiers and
record paths are re-pointed (A2, A2D -> <work>/watch, A2REC, a2). Rules and thresholds are asserted unchanged.
The watchdog launches <work>/watch/j_prep_only.py (a copy of valcheck_prep_wrapper.py). Never submits.
"""
import datetime as dt
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
import types
from pathlib import Path

ROOT = Path("/home/user/vcc_mock_rehearsal")
WD = ROOT / "reports/mock_def/attempt2_resume/orchestrate.py"
WD_SHA = "3fb2b3f738227b9bf08f50ec1061c94170a1b9d12f16f0e8ea84cfb3619522a5"
WORK = ROOT / "data/interim/production_runs/validation_leaderboard/production_valcheck_v1"
WATCH = WORK / "watch"
VCC = WORK / "production_valcheck_v1.vcc"
H5AD = WORK / "prediction_ABC.h5ad"
LOCK = ROOT / "baselines/toki315/baseline_artifacts.lock.json"
BUNDLE = ROOT / "data/external/vcc_2026_controls"
GIB = 2 ** 30
THRESHOLDS = dict(E_PSI_FULL=50.0, E_PSI_SECONDS=300, GAP_S=30.0, F_WINDOW_S=1800, F_CPU_S=60.0,
                  F_IO_BYTES=64 * 2 ** 20, F_SWAP_GROW=0.25 * GIB, SWAP_STOP=4.0)
RAM_REVIEW_GIB, ENTRIES_REVIEW = 64.0, 2.52e9


def now():
    return dt.datetime.now().astimezone().isoformat(timespec="seconds")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def load_watchdog():
    src = WD.read_bytes()
    if hashlib.sha256(src).hexdigest() != WD_SHA:
        raise SystemExit("watchdog SHA-256 differs from the approved one; not starting")
    m = types.ModuleType("orch_watchdog")
    m.__file__ = str(WD)
    exec(compile(src, str(WD), "exec"), m.__dict__)
    bad = {k: (getattr(m, k), v) for k, v in THRESHOLDS.items() if getattr(m, k) != v}
    if bad:
        raise SystemExit(f"watchdog thresholds differ {bad}; not starting")
    return m


def ac_60s():
    for _ in range(13):
        if Path("/sys/class/power_supply/AC1/online").read_text().strip() != "1":
            return False
        time.sleep(5)
    return True


def preflight(m, label):
    mi = m.meminfo()
    heavy = []
    for p in Path("/proc").iterdir():
        if p.name.isdigit():
            for line in m.rd(p / "status").splitlines():
                if line.startswith("VmRSS:") and int(line.split()[1]) * 1024 > 2 * GIB:
                    heavy.append(m.rd(p / "cmdline").replace("\0", " ")[:160])
    u = f"psicheck-{dt.datetime.now():%H%M%S}"
    pc = subprocess.run(["systemd-run", "--user", "--scope", "--quiet", f"--unit={u}", "--", "bash", "-c",
                         "cat /sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup)/memory.pressure"], capture_output=True,
                        text=True).stdout
    tmp_bytes, tmp_files = m.preptmp_stats()
    pw = m.power_ac()
    pend = m.reboot_pending()
    res = dict(at=now(), stage=label, ac_online_60s=ac_60s(), host_power_ac=pw, reboot_pending=pend,
               MemTotal_gib=mi["MemTotal"] / GIB, MemAvailable_gib=mi["MemAvailable"] / GIB,
               SwapTotal_gib=mi["SwapTotal"] / GIB, SwapFree_gib=mi["SwapFree"] / GIB, heavy=heavy,
               free_disk_gib=shutil.disk_usage(WORK).free / GIB, preptmp=dict(bytes=tmp_bytes, files=tmp_files),
               psi_probe=pc.strip().splitlines()[:2])
    res["checks"] = dict(ac_online_60s=res["ac_online_60s"], sleep_on_ac_never=pw.get("STANDBYIDLE") == "0x00000000"
                         and pw.get("HIBERNATEIDLE") == "0x00000000", lid_close_on_ac_do_nothing=pw.get("LIDACTION") ==
                         "0x00000000", no_reboot_pending=not pend, swap_free_ge_45_gib=res["SwapFree_gib"] >= 45.0,
                         no_other_heavy_process=not heavy, disk_ge_100_gib=res["free_disk_gib"] >= 100.0,
                         preptmp_empty=tmp_files == 0, cgroup_psi_available="full avg10=" in pc)
    res["verdict"] = "PASS" if all(res["checks"].values()) else "FAIL"
    return res


def watch(m, mode, rec, key):
    os.environ["VALCHECK_PREP_MODE"] = mode
    m.a2 = {}
    m.A2REC = WATCH / f"watch_{mode}_record.json"
    try:
        w = m.a2_watch()
    except Exception as e:  # noqa: BLE001 -- never leave a prep running unwatched
        for p in m.APP.glob("vcc-mock-def-full-prep-*.scope"):
            subprocess.run(["systemctl", "--user", "stop", p.name])
        w = dict(error=repr(e), stops=[dict(code="WATCHDOG_ERROR", message=repr(e))], observed=[])
    tsv = WATCH / "j_watchdog_attempt2.tsv"                 # the watchdog's fixed file name
    if tsv.exists():
        os.replace(tsv, WATCH / f"watchdog_{mode}.tsv")
    res = json.loads((WATCH / f"prep_{mode}_result.json").read_text()) if (WATCH / f"prep_{mode}_result.json").exists() else {}
    rec[key] = dict(watch={k: v for k, v in w.items() if k not in ("journal_clock_jump_lines",)}, wrapper=res)
    return w, res


def main():
    rec_path = WORK / "prep_validation.json"
    if rec_path.exists():
        print("refused: prep already ran (prep_validation.json exists)")
        return 1
    WATCH.mkdir(parents=True, exist_ok=True)
    m = load_watchdog()
    m.A2, m.A2D = "production-valcheck-v1-prep", WATCH
    shutil.copy(ROOT / "reports/validation_leaderboard/scripts/valcheck_prep_wrapper.py", WATCH / "j_prep_only.py")
    rec = dict(started=now(), watchdog_sha256=WD_SHA, thresholds=THRESHOLDS,
               wrapper_sha256=sha(WATCH / "j_prep_only.py"))
    # ---- inputs: relabel audit PASS for this exact copy; validation bundle = the toki315 record
    aud = json.loads((WORK / "context_relabel_audit.json").read_text())
    lock = json.loads(LOCK.read_text())
    bundle = {n: sha(BUNDLE / n) for n in ("gene_names.csv", "pert_counts.csv", "manifest.json", "context_A.h5ad",
                                          "context_B.h5ad", "context_C.h5ad")}
    want = {"gene_names.csv": lock["gene_names_csv"]["sha256"],
            "pert_counts.csv": lock["validation_inputs"]["pert_counts.csv"]["sha256"],
            "manifest.json": lock["validation_inputs"]["manifest.json"]["sha256"],
            **{f"context_{c}.h5ad": lock["controls"][c]["sha256"] for c in "ABC"}}
    ver = subprocess.run(["vcc", "--version"], capture_output=True, text=True).stdout.strip().splitlines()
    copy_sha = sha(H5AD)
    rec["inputs"] = dict(relabel_audit_verdict=aud["verdict"], relabel_audit_sha256=sha(WORK / "context_relabel_audit.json"),
                         copy_sha256=copy_sha, copy_sha256_in_audit=aud["copy_sha256_after_relabel"], bundle=bundle,
                         bundle_toki315_record=want, vcc_version=ver)
    rec["inputs"]["checks"] = dict(relabel_audit_pass=aud["verdict"] == "PASS",
                                   copy_unchanged_since_audit=copy_sha == aud["copy_sha256_after_relabel"],
                                   bundle_equals_toki315_record=bundle == want,
                                   vcc_version_0_2_0=bool(ver) and ver[0] == "vcc 0.2.0", vcc_absent=not VCC.exists())
    rec["preflight_dryrun"] = preflight(m, "before dry-run")
    rec_path.write_text(json.dumps(rec, indent=1, default=str))
    if not all(rec["inputs"]["checks"].values()) or rec["preflight_dryrun"]["verdict"] != "PASS":
        rec.update(verdict="STOPPED_BEFORE_DRY_RUN", finished=now())
        rec_path.write_text(json.dumps(rec, indent=1, default=str))
        print("STOPPED_BEFORE_DRY_RUN", rec["inputs"]["checks"], rec["preflight_dryrun"]["checks"])
        return 1
    # ---- dry-run under the watchdog, then the resource review gate
    w, res = watch(m, "dryrun", rec, "dryrun")
    log = Path(res.get("log", f"{VCC}.dry_run.log"))
    txt = log.read_text() if log.exists() else ""
    ent = re.search(r"([\d,]+) stored entries", txt)
    ram = re.search(r"may need about ([\d.]+) GiB of RAM", txt)
    entries = int(ent.group(1).replace(",", "")) if ent else None
    ram_gib = float(ram.group(1)) if ram else None
    n_perts = len([l for l in (BUNDLE / "pert_counts.csv").read_text().splitlines()[1:] if l.strip()])
    dchk = dict(rc_0=res.get("rc") == 0, no_watchdog_stop=not w.get("stops"), no_oom=not res.get("oom"),
                dry_run_line="dry run" in txt and "no .vcc written" in txt,
                contexts_ABC=bool(re.search(r"contexts:.*A=120000,\s*B=120000,\s*C=120000", txt)),
                targets_verified=bool(re.search(r"targets:\s+verified against the official list", txt)),
                targets_300=n_perts == 300 and aud["targets_per_context"] == {"A": 300, "B": 300, "C": 300},
                cells_360000_400_per_target=bool(re.search(r"cells:\s+360000\b", txt))
                and aud["checks"]["cells_400_per_context_target"],
                genes_18533=bool(re.search(r"genes:\s+18533\b", txt)),
                stored_entries_parsed=entries is not None, ram_estimate_parsed=ram_gib is not None,
                no_vcc_written=not VCC.exists())
    gate = dict(estimated_ram_gib=ram_gib, stored_entries=entries, ram_review_above_gib=RAM_REVIEW_GIB,
                entries_review_above=ENTRIES_REVIEW,
                stop_for_resource_review=(ram_gib is None or ram_gib > RAM_REVIEW_GIB)
                or (entries is None or entries > ENTRIES_REVIEW))
    rec["dryrun"].update(checks=dchk, resource_gate=gate, log_tail=[l for l in txt.splitlines() if l.strip()][-14:])
    rec_path.write_text(json.dumps(rec, indent=1, default=str))
    if not all(dchk.values()) or gate["stop_for_resource_review"]:
        rec.update(verdict="STOP_FOR_RESOURCE_REVIEW" if gate["stop_for_resource_review"] else "DRY_RUN_FAIL",
                   finished=now())
        rec_path.write_text(json.dumps(rec, indent=1, default=str))
        print(rec["verdict"], dchk, gate)
        return 1
    # ---- full prep under the watchdog (swap from the dry-run is released when it exits; wait up to 5 min)
    for _ in range(60):
        if m.meminfo()["SwapFree"] / GIB >= 45.0:
            break
        time.sleep(5)
    rec["preflight_full"] = preflight(m, "before full prep")
    rec_path.write_text(json.dumps(rec, indent=1, default=str))
    if rec["preflight_full"]["verdict"] != "PASS":
        rec.update(verdict="STOPPED_BEFORE_FULL_PREP", finished=now())
        rec_path.write_text(json.dumps(rec, indent=1, default=str))
        print("STOPPED_BEFORE_FULL_PREP", rec["preflight_full"]["checks"])
        return 1
    w, res = watch(m, "full", rec, "full")
    plog = Path(f"{VCC}.prep.log")
    ptxt = plog.read_text() if plog.exists() else ""
    recj = json.loads(Path(f"{VCC}.record.json").read_text()) if Path(f"{VCC}.record.json").exists() else {}
    actual = sha(VCC) if VCC.exists() else None
    meta = dict(validation_experiment=True, mock_only=False, candidate="production-valcheck-v1",
                submission_message="production-valcheck-v1: uniform cap + calibrated m + stable seeds",
                submissions_allowed=1, contexts=["A", "B", "C"],
                relabel={"D": "A", "E": "B", "F": "C"}, source_mock_prediction_sha256=aud["original_before"]["sha256"],
                source_mock_semantic_sha256=aud["semantic"]["original_semantic_sha256"],
                counts_only_semantic_sha256=aud["semantic"]["counts_only_semantic_sha256"]["copy"],
                resolved_spec_sha256="b99746de6238a81ffaf0a19784ebd7c55f46bd13136309c384ef76dcef757141",
                validation_copy_sha256=copy_sha, vcc_sha256=actual, plan_sha256=sha(
                    ROOT / "reports/validation_leaderboard/production_valcheck_v1_plan.yaml"),
                not_final_def_artifact=True)
    (WORK / "validation_metadata.json").write_text(json.dumps(meta, indent=1))
    fchk = dict(
        rc_0=res.get("rc") == 0, no_signal=res.get("rc") is not None and res.get("rc") >= 0,
        oom_0=not res.get("oom") and not w.get("journal_oom_lines"), no_watchdog_stop=not w.get("stops"),
        vcc_exists=VCC.exists(), vcc_nonzero=VCC.exists() and VCC.stat().st_size > 0,
        sha_eq_sha_file=actual is not None and Path(f"{VCC}.sha256").exists()
        and Path(f"{VCC}.sha256").read_text().strip() == actual,
        sha_eq_record=actual is not None and recj.get("vcc_sha256") == actual,
        bytes_eq_record=VCC.exists() and recj.get("bytes") == VCC.stat().st_size,
        input_is_audited_copy=recj.get("input_h5ad_sha256") == copy_sha == aud["copy_sha256_after_relabel"],
        prep_complete="prep complete" in ptxt,
        contexts_ABC=bool(re.search(r"contexts:.*A=120000,\s*B=120000,\s*C=120000", ptxt)),
        targets_verified=bool(re.search(r"targets:\s+verified against the official list", ptxt)),
        cells_360000=bool(re.search(r"cells:\s+360000\b", ptxt)), genes_18533=bool(re.search(r"genes:\s+18533\b", ptxt)),
        validation_metadata=meta["validation_experiment"] and not meta["mock_only"],
        command_is_validation_bundle=res.get("genes_sha256") == want["gene_names.csv"]
        and res.get("perts_sha256") == want["pert_counts.csv"])
    rec["full"].update(checks=fchk, vcc_sha256=actual, vcc_bytes=VCC.stat().st_size if VCC.exists() else None,
                       log_tail=[l for l in ptxt.splitlines() if l.strip()][-14:],
                       validation_metadata_sha256=sha(WORK / "validation_metadata.json"))
    rec["verdict"] = "PASS" if all(fchk.values()) else "FAIL"
    rec["finished"] = now()
    rec_path.write_text(json.dumps(rec, indent=1, default=str))
    print(rec["verdict"], [k for k, v in fchk.items() if not v], actual)
    return 0 if rec["verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
