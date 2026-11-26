"""Step-wise orchestration of the attempt-2 resume after H1 (user decisions 2026-10-15). Untracked run record.

  A  wait for the H1 resume (resume_launcher.sh -> driver --steps H1) to finish with H1 PASS
  B  H2, H3, H4, I one driver step at a time; after each, the swap > 4 GiB STOP rule (existing rule, unchanged)
     on every scope record the step added
  C  pre-J checks: AC online, no reboot pending, host sleep still disabled on AC, memory / swap / cgroup limits /
     free space recorded, SwapFree >= 45 GiB; any failure -> stop before J
  D  J (driver --steps J: prep dry-run, then prep) under the J-only memory rule: swap > 4 GiB is a WARNING, not a
     STOP. Watchdog (5 s) stops the current prep scope only on: journal OOM / oom-kill / allocation failure,
     swap used >= 90 % of SwapTotal, SwapFree < 8 GiB, MemAvailable < 1 GiB for 60 s, no progress-marker change for
     30 min while swap still grows, AC lost > 60 s, reboot pending, host sleep / clock jump
  E  J judgement: rc, OOM evidence, outputs present, .vcc hash = record, manifest / gate COMPLETE, mock metadata
Nothing here edits tracked files, the cache, or a completed artifact. Never submits, never uploads.
"""
import datetime as dt
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

R = Path("/home/user/vcc_mock_rehearsal")
D = R / "reports/mock_def/attempt2_resume"
REP = R / "reports/mock_def"
STATE = REP / "rehearsal_state.json"
RUN = R / "data/interim/production_runs/mock_def_full"
PY = "/home/user/vcc/.venv/bin/python"
APP = Path("/sys/fs/cgroup/user.slice/user-1000.slice/user@1000.service/app.slice")
DRV_LOG = REP / "logs/driver_resume1.log"
OLOG = D / "orchestrator.log"
OREC = D / "orchestrator.json"
GIB = 2 ** 30
SWAP_GREEN, SWAP_STOP = 2.0, 4.0
REG = "/mnt/c/Windows/System32/reg.exe"
PC = "/mnt/c/Windows/System32/powercfg.exe"
REBOOT_KEYS = [r"HKLM\SOFTWARE\Microsoft\Windows\CurrentVersion\WindowsUpdate\Auto Update\RebootRequired",
               r"HKLM\SOFTWARE\Microsoft\Windows\CurrentVersion\Component Based Servicing\RebootPending"]
OOM_RE = re.compile(r"(?i)out of memory|oom[-_ ]?kill|oom killer|invoked oom|page allocation failure|"
                    r"memory allocation fail|cannot allocate memory")
JUMP_RE = re.compile(r"(?i)time jump|clock change detected")

rec = json.loads(OREC.read_text()) if OREC.exists() else dict(started=None, steps={})


def now():
    return dt.datetime.now().astimezone().isoformat(timespec="seconds")


def log(msg):
    line = f"[{now()}] {msg}"
    print(line, flush=True)
    with open(OLOG, "a") as f:
        f.write(line + "\n")


def save():
    OREC.write_text(json.dumps(rec, indent=1, default=str))


def finish(status, msg):
    rec.update(status=status, message=msg, finished=now())
    save()
    log(f"{status}: {msg}")
    sys.exit(0 if status == "DONE" else 1)


def state():
    return json.loads(STATE.read_text())


def driver_running():
    me = os.getpid()
    for p in Path("/proc").iterdir():
        if p.name.isdigit() and int(p.name) != me:
            try:
                cmd = (p / "cmdline").read_bytes().replace(b"\0", b" ").decode(errors="replace")
            except OSError:
                continue
            if "scripts/production/mock_def_rehearsal.py" in cmd:
                return True
    return False


def meminfo():
    m = {}
    for line in Path("/proc/meminfo").read_text().splitlines():
        k, v = line.split(":", 1)
        m[k] = int(v.split()[0]) * 1024
    return m


def rd(p, default=""):
    try:
        return Path(p).read_text().strip()
    except OSError:
        return default


def ac_online():
    return rd("/sys/class/power_supply/AC1/online") == "1"


def reboot_pending():
    found = []
    for k in REBOOT_KEYS:
        r = subprocess.run([REG, "query", k], cwd="/mnt/c", capture_output=True, timeout=60)
        if r.returncode == 0:
            found.append(k)
    return found


def power_ac():
    out = {}
    for sub, name in (("SUB_SLEEP", "STANDBYIDLE"), ("SUB_SLEEP", "HIBERNATEIDLE"), ("SUB_BUTTONS", "LIDACTION")):
        txt = subprocess.run([PC, "/qh", "SCHEME_CURRENT", sub, name], cwd="/mnt/c", capture_output=True,
                             timeout=60).stdout.decode("cp932", errors="replace")
        m = re.search(r"現在の AC 電源設定のインデックス: (0x[0-9a-f]+)", txt)
        out[name] = m.group(1) if m else None
    return out


def all_swap_peaks(r):
    peaks = [r.get("swap_peak_gib") or 0.0]
    for s in r.get("steps", []):
        peaks += [x.get("swap_peak_gib") or 0.0 for x in s.get("subprocess_steps", [])]
    return max(peaks)


def mem_peaks(r):
    peaks = [r.get("memory_peak_gib") or 0.0]
    for s in r.get("steps", []):
        peaks += [x.get("memory_peak_gib") or 0.0 for x in s.get("subprocess_steps", [])]
    return max(peaks)


def run_driver(step):
    with open(DRV_LOG, "a") as f:
        f.write(f"\n# [{now()}] orchestrator: driver --steps {step}\n")
        f.flush()
        return subprocess.Popen([PY, "scripts/production/mock_def_rehearsal.py", "--steps", step], cwd=R,
                                stdout=f, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)


# ---------------------------------------------------------------- A
def phase_a():
    llog = D / "resume_launcher.log"
    log("A: waiting for the H1 resume (launcher -> driver --steps H1)")
    while True:
        t = rd(llog)
        if "NOT LAUNCHED" in t or "STOPPED" in t:
            finish("STOPPED", f"launcher did not complete the H1 resume: {t.splitlines()[-1]}")
        if "launching driver" in t and "launcher done" in t and not driver_running():
            break
        time.sleep(30)
    st = state()
    h1 = st["steps"].get("H1", {})
    rec["steps"]["H1"] = dict(status=h1.get("status"), at=h1.get("at"), swap_peak_gib_resumed=h1.get("swap_peak_gib"),
                              swap_class_resumed=h1.get("swap_class"),
                              overall_class="ACCEPTED_YELLOW (dmat_cpm exception 5.0 GiB)")
    save()
    if h1.get("status") != "PASS":
        finish("STOPPED", f"H1 did not PASS: {h1}")
    log(f"A: H1 PASS, state {h1.get('state')}, resumed-invocation swap peak {h1.get('swap_peak_gib')}")


# ---------------------------------------------------------------- B
def phase_b():
    for step in ("H2", "H3", "H4", "I"):
        st = state()
        if st["steps"].get(step, {}).get("status") == "PASS":
            log(f"B: {step} already PASS; skipped")
            continue
        if driver_running():
            finish("STOPPED", f"another driver is running before {step}")
        n0 = len(st["resources"])
        t0 = time.time()
        log(f"B: driver --steps {step}")
        rc = run_driver(step).wait()
        st = state()
        new = st["resources"][n0:]
        swap = max([all_swap_peaks(r) for r in new] or [0.0])
        mem = max([mem_peaks(r) for r in new] or [0.0])
        r = dict(rc=rc, status=st["steps"].get(step, {}).get("status"), seconds=round(time.time() - t0, 1),
                 invocations=[x["label"] for x in new], memory_peak_gib=mem, swap_peak_gib=swap,
                 swap_class="GREEN" if swap <= SWAP_GREEN else ("YELLOW" if swap <= SWAP_STOP else "STOP"))
        rec["steps"][step] = r
        save()
        log(f"B: {step} rc {rc} status {r['status']} mem {mem} GiB swap {swap} GiB ({r['swap_class']})")
        if rc != 0 or r["status"] != "PASS":
            finish("STOPPED", f"{step} did not PASS (driver rc {rc}); see {DRV_LOG}")
        if swap > SWAP_STOP:
            st["steps"][step + "_resource_gate"] = dict(status="FAIL", at=now(),
                                                       reason=f"swap peak {swap:.2f} GiB > {SWAP_STOP} GiB")
            st["verdict"] = "FAIL"
            st["first_failing_step"] = step
            STATE.write_text(json.dumps(st, indent=1, default=str))
            finish("STOPPED", f"{step}: swap peak {swap:.2f} GiB > {SWAP_STOP} GiB (existing rule)")


# ---------------------------------------------------------------- C
def phase_c():
    mi = meminfo()
    tmp = (R / "data/interim/_preptmp")
    tmp_real = tmp.resolve() if tmp.exists() else (R / "data/interim").resolve()
    cg = {}
    for name, p in (("app.slice", APP), ("user@1000.service", APP.parent), ("user-1000.slice", APP.parent.parent)):
        cg[name] = dict(memory_max=rd(p / "memory.max", None), memory_swap_max=rd(p / "memory.swap.max", None),
                        memory_high=rd(p / "memory.high", None))
    res_cfg = rd(R / "configs/production_resources.yaml")
    pend = reboot_pending()
    pw = power_ac()
    chk = dict(
        at=now(), ac_online=ac_online(), battery=f"{rd('/sys/class/power_supply/BAT1/status')} "
                                                 f"{rd('/sys/class/power_supply/BAT1/capacity')}%",
        reboot_pending_keys=pend, host_power_ac=pw,
        MemTotal_gib=mi["MemTotal"] / GIB, MemAvailable_gib=mi["MemAvailable"] / GIB, SwapTotal_gib=mi["SwapTotal"] / GIB,
        SwapFree_gib=mi["SwapFree"] / GIB, cgroup_limits=cg,
        prep_scope_limits="configs/production_resources.yaml prep: memory_max none, memory_swap_max none (the vcc prep "
                          "process runs in its own uncapped scope); the run_pipeline runner process that launches it "
                          "sits in the driver's outer scope (MemoryMax 23G, MemorySwapMax 8G)",
        production_resources_yaml=res_cfg,
        free_space_gib={str(R): shutil.disk_usage(R).free / GIB, str(tmp_real): shutil.disk_usage(tmp_real).free / GIB},
        swap_free_required_gib=45.0)
    chk["checks"] = dict(ac_online=chk["ac_online"], no_reboot_pending=not pend,
                         host_sleep_disabled_on_ac=all(v == "0x00000000" for v in pw.values()),
                         swap_free_ge_45_gib=chk["SwapFree_gib"] >= 45.0,
                         prep_tmp_free_ge_80_gib=chk["free_space_gib"][str(tmp_real)] >= 80)
    chk["verdict"] = "PASS" if all(chk["checks"].values()) else "FAIL"
    (D / "pre_j_checks.json").write_text(json.dumps(chk, indent=1, default=str))
    rec["pre_j"] = dict(verdict=chk["verdict"], checks=chk["checks"], SwapFree_gib=chk["SwapFree_gib"],
                        MemAvailable_gib=chk["MemAvailable_gib"])
    save()
    log(f"C: pre-J checks {chk['verdict']} {chk['checks']} SwapFree {chk['SwapFree_gib']:.1f} GiB")
    if chk["verdict"] != "PASS":
        finish("STOPPED_BEFORE_J", f"pre-J checks failed: {[k for k, v in chk['checks'].items() if not v]}")


# ---------------------------------------------------------------- D
def dir_bytes(p):
    tot = 0
    if p.exists():
        for root, _, files in os.walk(p):
            for fn in files:
                try:
                    tot += os.lstat(os.path.join(root, fn)).st_size
                except OSError:
                    pass
    return tot


def progress_marker():
    out = RUN / "mock_only"
    vcc = out / "prediction.vcc"
    parts = [vcc.with_name(vcc.name + ".prep.log"), vcc.with_name(vcc.name + ".dry_run.log"), vcc]
    sizes = tuple((p.stat().st_size if p.exists() else -1) for p in parts)
    return sizes + (dir_bytes(R / "data/interim/_preptmp"),)


def journal_hits(since_epoch):
    hits, jumps = [], []
    for args in (["journalctl", "--no-pager", "-o", "short-iso", "--since", f"@{int(since_epoch)}"],
                 ["journalctl", "--user", "--no-pager", "-o", "short-iso", "--since", f"@{int(since_epoch)}"]):
        txt = subprocess.run(args, capture_output=True, text=True).stdout
        for line in txt.splitlines():
            if OOM_RE.search(line):
                hits.append(line[:300])
            if JUMP_RE.search(line):
                jumps.append(line[:300])
    return hits, jumps


def prep_scopes():
    return sorted(p for p in APP.glob("vcc-mock-def-full-prep-*.scope") if p.is_dir())


def scope_rss(sp):
    rss = 0
    for pid in rd(sp / "cgroup.procs").split():
        for line in rd(f"/proc/{pid}/status").splitlines():
            if line.startswith("VmRSS:"):
                rss += int(line.split()[1]) * 1024
    return rss


def phase_d():
    tsv = open(D / "j_watchdog.tsv", "a", buffering=1)
    tsv.write("wall\tclock_jump_s\tscopes\trss_gib\tcg_mem_current_gib\tcg_mem_peak_gib\tcg_swap_current_gib\t"
              "cg_swap_peak_gib\tmem_available_gib\tswap_used_gib\tswap_free_gib\tac_online\tprogress\tnote\n")
    t_start, m_start = time.time(), time.monotonic()
    log("D: driver --steps J (J-only memory rule: swap > 4 GiB = WARNING)")
    proc = run_driver("J")
    mi0 = meminfo()
    swap_total = mi0["SwapTotal"]
    j = dict(started=now(), triggers=[], warnings=[], peak_rss_gib=0.0, peak_cg_mem_gib=0.0, peak_cg_swap_gib=0.0,
             peak_sys_swap_used_gib=0.0, min_mem_available_gib=None, scopes_seen=[])
    prev = (time.time(), time.monotonic())
    low_mem_since = None
    ac_off_since = None
    last_prog, last_prog_t, swap_at_prog = progress_marker(), time.monotonic(), None
    swap_hist = []                     # (monotonic, swap_used)
    last_journal = last_reboot = 0.0
    stopped = False
    warned_4 = False

    def trigger(code, msg):
        nonlocal stopped
        if any(t["code"] == code for t in j["triggers"]):      # a persisting condition is recorded once
            return
        j["triggers"].append(dict(at=now(), code=code, message=msg))
        log(f"D: WATCHDOG {code}: {msg}")
        if stopped:
            return
        scopes = prep_scopes()
        targets = [s.name for s in scopes] or [p.name for p in APP.glob("vcc-mockdef-J-*.scope") if p.is_dir()]
        for u in targets:
            r = subprocess.run(["systemctl", "--user", "stop", u], capture_output=True, text=True)
            log(f"D: systemctl --user stop {u} -> rc {r.returncode} {r.stderr.strip()}")
        j["stopped_units"] = targets
        stopped = True

    while proc.poll() is None:
        wall, mono = time.time(), time.monotonic()
        jump = (wall - prev[0]) - (mono - prev[1])
        prev = (wall, mono)
        mi = meminfo()
        avail, sfree = mi["MemAvailable"], mi["SwapFree"]
        sused = mi["SwapTotal"] - sfree
        scopes = prep_scopes()
        rss = sum(scope_rss(s) for s in scopes)
        cur = sum(int(rd(s / "memory.current", "0") or 0) for s in scopes)
        pk = max([int(rd(s / "memory.peak", "0") or 0) for s in scopes] or [0])
        scur = sum(int(rd(s / "memory.swap.current", "0") or 0) for s in scopes)
        spk = max([int(rd(s / "memory.swap.peak", "0") or 0) for s in scopes] or [0])
        for s in scopes:
            if s.name not in j["scopes_seen"]:
                j["scopes_seen"].append(s.name)
        j["peak_rss_gib"] = max(j["peak_rss_gib"], rss / GIB)
        j["peak_cg_mem_gib"] = max(j["peak_cg_mem_gib"], pk / GIB)
        j["peak_cg_swap_gib"] = max(j["peak_cg_swap_gib"], spk / GIB)
        j["peak_sys_swap_used_gib"] = max(j["peak_sys_swap_used_gib"], sused / GIB)
        j["min_mem_available_gib"] = avail / GIB if j["min_mem_available_gib"] is None else min(
            j["min_mem_available_gib"], avail / GIB)
        prog = progress_marker()
        if prog != last_prog:
            last_prog, last_prog_t, swap_at_prog = prog, mono, sused
        if swap_at_prog is None:
            swap_at_prog = sused
        swap_hist.append((mono, sused))
        swap_hist = [x for x in swap_hist if mono - x[0] <= 600]
        note = ""
        if spk / GIB > SWAP_STOP and not warned_4:
            warned_4 = True
            j["warnings"].append(dict(at=now(), code="SWAP_GT_4GIB_OBSERVED", swap_peak_gib=spk / GIB))
            log(f"D: WARNING/OBSERVED prep scope swap peak {spk / GIB:.2f} GiB > 4 GiB (J rule: not a STOP)")
            note = "swap>4GiB observed"
        # stop conditions
        if abs(jump) > 10:
            trigger("H_CLOCK_JUMP", f"wall/monotonic divergence {jump:.1f} s between samples (host sleep / clock jump)")
        if sused >= 0.9 * swap_total:
            trigger("C_SWAP_90PCT", f"swap used {sused / GIB:.2f} GiB >= 90 % of SwapTotal {swap_total / GIB:.2f} GiB")
        if sfree < 8 * GIB:
            trigger("D_SWAPFREE_LT_8GIB", f"SwapFree {sfree / GIB:.2f} GiB < 8 GiB")
        if avail < GIB:
            low_mem_since = low_mem_since or mono
            if mono - low_mem_since >= 60:
                trigger("E_MEMAVAILABLE_LT_1GIB_60S", f"MemAvailable < 1 GiB for {mono - low_mem_since:.0f} s")
        else:
            low_mem_since = None
        if not ac_online():
            ac_off_since = ac_off_since or mono
            if mono - ac_off_since > 60:
                trigger("G_AC_LOST", f"AC offline for {mono - ac_off_since:.0f} s")
        else:
            ac_off_since = None
        old = [s for t, s in swap_hist if mono - t >= 290]
        growing = bool(old) and sused > old[0]
        if mono - last_prog_t >= 1800 and growing and sused > swap_at_prog + 0.25 * GIB:
            trigger("F_NO_PROGRESS_30MIN_SWAP_GROWING",
                    f"progress marker unchanged {(mono - last_prog_t) / 60:.0f} min; swap {swap_at_prog / GIB:.2f} -> "
                    f"{sused / GIB:.2f} GiB")
        if mono - last_journal >= 15:
            last_journal = mono
            hits, jumps = journal_hits(t_start)
            if hits:
                trigger("B_JOURNAL_OOM", f"{len(hits)} journal line(s): {hits[:3]}")
            if jumps:
                trigger("H_CLOCK_JUMP_JOURNAL", f"{len(jumps)} journal line(s): {jumps[:3]}")
        if mono - last_reboot >= 60:
            last_reboot = mono
            try:
                pend = reboot_pending()
            except Exception as e:  # noqa: BLE001
                pend = []
                log(f"D: reboot-pending query failed: {e}")
            if pend:
                trigger("H_REBOOT_PENDING", f"reboot pending: {pend}")
        tsv.write("\t".join(str(x) for x in (
            dt.datetime.fromtimestamp(wall).astimezone().isoformat(timespec="seconds"), f"{jump:.1f}",
            ",".join(s.name for s in scopes) or "-", f"{rss / GIB:.3f}", f"{cur / GIB:.3f}", f"{pk / GIB:.3f}",
            f"{scur / GIB:.3f}", f"{spk / GIB:.3f}", f"{avail / GIB:.3f}", f"{sused / GIB:.3f}", f"{sfree / GIB:.3f}",
            int(ac_online()), "|".join(map(str, prog)), note)) + "\n")
        rec["j_live"] = dict(at=now(), **{k: v for k, v in j.items() if k not in ("triggers",)},
                             n_triggers=len(j["triggers"]))
        save()
        time.sleep(max(0.0, 5 - (time.monotonic() - mono)))
    j["driver_rc"] = proc.returncode
    j["elapsed_wall_s"] = round(time.time() - t_start, 1)
    j["elapsed_monotonic_s"] = round(time.monotonic() - m_start, 1)
    j["finished"] = now()
    hits, jumps = journal_hits(t_start)
    j["journal_oom_lines"] = hits
    j["journal_clock_jump_lines"] = jumps
    rec["j"] = j
    save()
    tsv.close()
    log(f"D: J driver exited rc {proc.returncode}; triggers {[t['code'] for t in j['triggers']]}")
    return j


# ---------------------------------------------------------------- E
def sha256(p):
    import hashlib
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def phase_e(j):
    st = state()
    jst = st["steps"].get("J", {})
    out = RUN / "mock_only"
    vcc = out / "prediction.vcc"
    shaf, recf = Path(f"{vcc}.sha256"), Path(f"{vcc}.record.json")
    dry, plog = Path(f"{vcc}.dry_run.log"), Path(f"{vcc}.prep.log")
    res = dict(at=now(), state_J=jst, driver_rc=j["driver_rc"], watchdog_triggers=j["triggers"],
               warnings=j["warnings"])
    new = [r for r in st["resources"] if r["label"] in ("J_prep_dry_run", "J_prep")]
    scope_rows = []
    for r in new:
        for s in r.get("steps", []):
            for x in s.get("subprocess_steps", []):
                scope_rows.append(dict(invocation=r["label"], step=x.get("step"), unit=x.get("unit"), rc=x.get("rc"),
                                       seconds=x.get("seconds"), memory_peak_gib=x.get("memory_peak_gib"),
                                       swap_peak_gib=x.get("swap_peak_gib"), oom=x.get("oom")))
    res["scope_records"] = scope_rows
    res["oom_evidence"] = dict(journal_lines=j["journal_oom_lines"],
                               scope_oom=[x for x in scope_rows if x["oom"]] + [r["label"] for r in new if r.get("oom")])
    checks = dict(driver_rc_0=j["driver_rc"] == 0, state_J_PASS=jst.get("status") == "PASS",
                  gate_COMPLETE=jst.get("state") == "COMPLETE", no_watchdog_trigger=not j["triggers"],
                  no_oom_evidence=not res["oom_evidence"]["journal_lines"] and not res["oom_evidence"]["scope_oom"],
                  scope_rcs_0=bool(scope_rows) and all(x["rc"] == 0 for x in scope_rows),
                  vcc_present=vcc.exists(), sha_file_present=shaf.exists(), record_present=recf.exists())
    if vcc.exists() and shaf.exists() and recf.exists():
        actual = sha256(vcc)
        rj = json.loads(recf.read_text())
        meta = json.loads((out / "mock_metadata.json").read_text()) if (out / "mock_metadata.json").exists() else {}
        pred_sha = json.loads((RUN / "prediction.concat.json").read_text())["prediction_sha256"]
        res.update(vcc=str(vcc), vcc_sha256=actual, vcc_bytes=vcc.stat().st_size, record=rj, mock_metadata=meta)
        checks.update(
            vcc_sha_eq_sha_file=actual == shaf.read_text().strip(), vcc_sha_eq_record=actual == rj.get("vcc_sha256"),
            record_input_is_validated_prediction=rj.get("input_h5ad_sha256") == pred_sha,
            record_gene_dim_18533=rj.get("prep_gene_dim") == 18533, record_cells_400=rj.get("prep_cells_per_pert") == 400,
            mock_only_true=meta.get("mock_only") is True, submission_allowed_false=meta.get("submission_allowed") is False,
            mapping_DA_EB_FC=meta.get("source_context_mapping") == {"D": "A", "E": "B", "F": "C"},
            dry_run_exit_0="__vcc_exit_code__=0" in rd(dry),
            prep_log_complete="prep complete" in rd(plog) and bool(re.search(r"targets:.*verified", rd(plog))))
    res["checks"] = checks
    res["verdict"] = "PASS" if all(checks.values()) else "FAIL"
    res["memory"] = dict(peak_rss_gib_sampled=j["peak_rss_gib"], peak_cgroup_memory_gib_sampled=j["peak_cg_mem_gib"],
                         peak_cgroup_swap_gib_sampled=j["peak_cg_swap_gib"],
                         peak_system_swap_used_gib=j["peak_sys_swap_used_gib"],
                         min_mem_available_gib=j["min_mem_available_gib"],
                         scope_journal_peaks=[(x["step"], x["memory_peak_gib"], x["swap_peak_gib"]) for x in scope_rows])
    res["elapsed"] = dict(wall_s=j["elapsed_wall_s"], monotonic_s=j["elapsed_monotonic_s"])
    (D / "j_result.json").write_text(json.dumps(res, indent=1, default=str))
    rec["j_result"] = dict(verdict=res["verdict"], failed=[k for k, v in checks.items() if not v])
    save()
    log(f"E: J output validation {res['verdict']} failed={rec['j_result']['failed']}")
    if res["verdict"] != "PASS":
        finish("STOPPED", "J output validation did not PASS; nothing further runs")
    finish("DONE", "H2..J complete; J output validation PASS (report step L not run by the orchestrator)")


if __name__ == "__main__":
    rec["started"] = rec.get("started") or now()
    rec["pid"] = os.getpid()
    save()
    phase_a()
    phase_b()
    phase_c()
    phase_e(phase_d())
