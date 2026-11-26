"""Final Safe prep (dry-run / full) under the validated J watchdog. Untracked run tooling; never submits.

The watchdog is the accepted original (vcc_mock_rehearsal/reports/mock_def/attempt2_resume/orchestrate.py, SHA-pinned;
a2_watch and every threshold unchanged, as in the 2026-10-20 candidate prep). Only its filesystem bindings and the scope
names it observes are pointed at the final run. The child it launches calls the committed final driver's own
pipeline() (scripts/production/final_safe_build.py) with --stages prep_dry_run or prep, so the run_pipeline command
is the driver's. Full prep requires a recorded dry-run PASS whose resource gate passed.

Usage: python final_prep_watch.py dryrun|full <attempt-name>
"""
import datetime as dt
import hashlib
import json
import math
import re
import shutil
import sys
import types
from pathlib import Path

F = Path("/home/user/vcc_final_official")
SAFE = Path("/home/user/vcc_mock_rehearsal")
WATCHDOG = SAFE / "reports/mock_def/attempt2_resume/orchestrate.py"
WATCHDOG_SHA = "3fb2b3f738227b9bf08f50ec1061c94170a1b9d12f16f0e8ea84cfb3619522a5"
THRESHOLDS = dict(E_PSI_FULL=50.0, E_PSI_SECONDS=300, GAP_S=30.0, F_WINDOW_S=1800, F_CPU_S=60.0,
                  F_IO_BYTES=64 * 2 ** 20, F_SWAP_GROW=0.25 * 2 ** 30, SWAP_STOP=4.0)
APP = Path("/sys/fs/cgroup/user.slice/user-1000.slice/user@1000.service/app.slice")
HERE = Path(__file__).resolve().parent
GIB = 2 ** 30
sys.path.insert(0, str(F / "src"))
sys.path.insert(0, str(F / "scripts"))
sys.path.insert(0, str(F / "scripts" / "production"))
import final_safe_build as drv  # noqa: E402

INNER = "vcc-" + drv.RUN_ID.replace("_", "-") + "-prep-*.scope"       # run_pipeline --scoped prep subprocess scope
OUTER = "vcc-finalsafe-J-prep-*.scope"                                # final_safe_build.pipeline() outer scope
PATTERNS = {"vcc-mock-def-full-prep-*.scope": INNER, "vcc-mockdef-J-prep-attempt2-*.scope": OUTER}
MODES = {"dryrun": ("prep_dry_run", "J_prep_dry_run"), "full": ("prep", "J_prep")}


class Refusal(RuntimeError):
    pass


def now():
    return dt.datetime.now().astimezone().isoformat(timespec="seconds")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


class MappedScopeView:
    """The watchdog's two scope globs, mapped to the final run's scope names (unknown patterns match nothing)."""
    def __init__(self, app):
        self.app, self.unknown = app, []

    def glob(self, pattern):
        target = PATTERNS.get(pattern)
        if target is None:
            self.unknown.append(pattern)
            return []
        return sorted(self.app.glob(target))


def parse_dryrun(text):
    entries = re.findall(r"([\d,]+) stored entries", text)
    ram = re.findall(r"may need about ([\d.]+) GiB of RAM", text)
    if len(entries) != 1 or len(ram) != 1:
        raise Refusal("DRYRUN_RESOURCE_NUMBERS_MISSING_OR_AMBIGUOUS")
    n, gib = int(entries[0].replace(",", "")), float(ram[0])
    exp = drv.yaml.safe_load(drv.RELEASE_CFG.read_text())["expect"]
    per = int(exp["n_perturbations"]) * int(exp["cells_per_pert"])
    ctx = ",\\s*".join(f"{c}={per}" for c in exp["contexts"])
    checks = {"dry_run_complete": "dry run" in text and "no .vcc written" in text,
              "contexts": bool(re.search(r"contexts:.*" + ctx, text)),
              "cells": bool(re.search(r"cells:\s+%d\b" % (per * len(exp["contexts"])), text)),
              "genes": bool(re.search(r"genes:\s+%d\b" % int(exp["n_genes"]), text)),
              "targets_verified": "verified against the official list" in text}
    ok = all(checks.values()) and gib <= 64.0 and n <= 2520000000 and math.isfinite(gib)
    return dict(status="PASS" if ok else "STOP_RESOURCE_OR_PANEL_REVIEW", estimated_ram_gib=gib, stored_entries=n,
                ram_review_above_gib=64.0, entries_review_above=2520000000, checks=checks)


def load_watchdog(attempt, vcc, tmp):
    src = WATCHDOG.read_bytes()
    if hashlib.sha256(src).hexdigest() != WATCHDOG_SHA:
        raise Refusal("ORIGINAL_WATCHDOG_HASH_MISMATCH")
    m = types.ModuleType("final_original_watchdog")
    m.__file__ = str(WATCHDOG)
    exec(compile(src, str(WATCHDOG), "exec", dont_inherit=True), m.__dict__)
    if any(getattr(m, k) != v for k, v in THRESHOLDS.items()):
        raise Refusal("ORIGINAL_WATCHDOG_THRESHOLDS_MISMATCH")
    for k, v in list(vars(m).items()):
        if isinstance(v, Path) and v.resolve().is_relative_to(SAFE):
            setattr(m, k, attempt / "unused_original_bindings" / k)
    m.R, m.RUN = F, drv.RUN_DIR
    m.D = m.REP = attempt
    m.STATE, m.DRV_LOG = attempt / "unused_watchdog_state.json", attempt / "unused_driver.log"
    m.OLOG, m.OREC = attempt / "watchdog.log", attempt / "orchestrator.json"
    m.A2, m.A2D, m.A2REC = "final-safe-" + attempt.name, attempt, attempt / "watch_record.json"
    m.A2_APPROVAL, m.A2_CONSUMED = attempt / "unused_approval.json", attempt / "unused_consumed.json"
    m.rec, m.a2 = {}, {}
    m.APP = MappedScopeView(APP)

    def preptmp_stats():
        total = count = 0
        if tmp.exists():
            for p in tmp.rglob("*"):
                if p.is_file():
                    count += 1
                    try:
                        total += p.lstat().st_size
                    except OSError:
                        pass
        return total, count

    def fs_marker():
        sizes = [(p.stat().st_size if p.exists() else -1) for p in (Path(f"{vcc}.prep.log"), Path(f"{vcc}.dry_run.log"), vcc)]
        total, count = preptmp_stats()
        return tuple(sizes) + (total,), count

    m.preptmp_stats, m.fs_marker = preptmp_stats, fs_marker
    left = [k for k, v in vars(m).items() if isinstance(v, Path) and v.resolve().is_relative_to(SAFE)]
    if left:
        raise Refusal("SAFE_PATH_BINDING_REMAINS:" + ",".join(left))
    return m


CHILD = '''import json, sys
from pathlib import Path
sys.path[:0] = [{src!r}, {scripts!r}, {prod!r}]
import final_safe_build as drv
STAGE, LABEL = {stage!r}, {label!r}
st = drv.load_state()
need = ["G", "H1", "H2", "H3", "H4", "I"]
if not all(st["steps"].get(s, {{}}).get("status") == "PASS" for s in need):
    print("refused: build steps not all PASS", flush=True); sys.exit(4)
if STAGE == "prep" and (st.get("prep_dry_run") or {{}}).get("gate", {{}}).get("status") != "PASS":
    print("refused: no dry-run PASS recorded", flush=True); sys.exit(4)
head, dirty = drv.git_head()
if head != st["head"] or dirty:
    drv.stop(st, "J", f"HEAD changed or dirty ({{st['head']}} -> {{head}}, dirty {{dirty}})")
rc, rec = drv.pipeline(st, LABEL, [STAGE])
r, g = drv.gate()
print(json.dumps(dict(rc=rc, state=g["state"])), flush=True)
sys.exit(rc)
'''


def main():
    mode, name = sys.argv[1], sys.argv[2]
    stage, label = MODES[mode]
    attempt = HERE / name
    if attempt.exists():
        raise Refusal("ATTEMPT_DIR_EXISTS_NO_RETRY")
    st = drv.load_state()
    if not all(st["steps"].get(s, {}).get("status") == "PASS" for s in ("G", "H1", "H2", "H3", "H4", "I")):
        raise Refusal("BUILD_STEPS_NOT_ALL_PASS")
    r, g = drv.gate()
    out_dir, vcc = r.prep_paths()
    cfg = drv.yaml.safe_load(drv.CFG.read_text())
    tmp = (F / cfg["prep"]["tmpdir"]).resolve()
    mem = {l.split(":")[0]: int(l.split()[1]) * 1024 for l in Path("/proc/meminfo").read_text().splitlines()}
    ac = int(next(Path("/sys/class/power_supply").glob("AC*/online")).read_text().strip())
    heavy = [l for l in drv.subprocess.run(["ps", "-eo", "rss,args"], capture_output=True, text=True).stdout.splitlines()[1:]
             if int(l.split()[0]) > 2 * 2 ** 20 and "python" in l]
    pre = dict(swap_free_gib=mem["SwapFree"] / GIB, disk_free_gib=shutil.disk_usage(F).free / GIB,
               tmp_empty=not tmp.exists() or not any(tmp.iterdir()), ac_online=ac == 1, other_heavy=heavy,
               state=g["state"])
    ok = pre["swap_free_gib"] >= 45 and pre["disk_free_gib"] >= 100 and pre["tmp_empty"] and pre["ac_online"] and not heavy
    if mode == "full":
        dry = st.get("prep_dry_run") or {}
        ok = ok and dry.get("gate", {}).get("status") == "PASS" and not vcc.exists()
    attempt.mkdir(parents=True)
    rec = dict(mode=mode, stage=stage, label=label, started=now(), preflight=pre, watchdog_sha256=WATCHDOG_SHA,
               thresholds=THRESHOLDS, patterns=PATTERNS, wrapper_sha256=sha(__file__), vcc=str(vcc))
    if not ok:
        rec.update(status="REFUSED_PREFLIGHT")
        (attempt / "RESULT.json").write_text(json.dumps(rec, indent=1, default=str))
        print(json.dumps(rec, default=str)); return 3
    child = attempt / "j_prep_only.py"
    child.write_text(CHILD.format(src=str(F / "src"), scripts=str(F / "scripts"), prod=str(F / "scripts" / "production"),
                                  stage=stage, label=label))
    child.chmod(0o444)
    m = load_watchdog(attempt, vcc, tmp)
    rec["original_a2_watch_bytecode_sha256"] = hashlib.sha256(m.a2_watch.__code__.co_code).hexdigest()
    watch = m.a2_watch()
    rec.update(watch=watch, unknown_scope_patterns=m.APP.unknown, finished=now())
    st = drv.load_state()
    log = Path(f"{vcc}.dry_run.log" if mode == "dryrun" else f"{vcc}.prep.log")
    text = log.read_text() if log.exists() else ""
    good = watch.get("wrapper_rc") == 0 and not watch.get("stops") and not watch.get("journal_oom_lines")
    if mode == "dryrun":
        try:
            gate = parse_dryrun(text)
        except Refusal as e:
            gate = dict(status="STOP", reason=str(e))
        st["prep_dry_run"] = dict(rc=watch.get("wrapper_rc"), log=str(log), gate=gate if good else dict(status="STOP", reason="watch/rc"),
                                  attempt=name, text=text[-4000:])
        rec["gate"] = st["prep_dry_run"]["gate"]
        good = good and gate["status"] == "PASS"
    else:
        r, g = drv.gate()
        good = good and g["state"] == drv.sg.COMPLETE and Path(f"{vcc}.sha256").exists()
        st["prep"] = dict(rc=watch.get("wrapper_rc"), state=g["state"], vcc=str(vcc), log=str(log), attempt=name,
                          text_tail=text.strip().splitlines()[-40:])
        if good:
            st["steps"]["J"] = dict(status="PASS", at=now(), state=g["state"], attempt=name,
                                    vcc_sha256=Path(f"{vcc}.sha256").read_text().strip())
            rec["vcc_sha256"] = st["steps"]["J"]["vcc_sha256"]
    drv.save_state(st)
    rec["status"] = "PASS" if good else "STOPPED_OR_FAILED"
    (attempt / "RESULT.json").write_text(json.dumps(rec, indent=1, default=str))
    print(json.dumps({k: rec[k] for k in ("mode", "status", "finished")}))
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
