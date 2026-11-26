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


# ================================================================ J full prep attempt 2 (user decision 2026-10-16)
# One local full-prep attempt with the corrected watchdog; the previous J attempt's dry-run is accepted.
# Rule changes vs phase_d (operator-approved, made after observing the STOP_WATCHDOG_MEMAVAILABLE stop):
#   (e) old: MemAvailable < 1 GiB for 60 s -> STOP.  new: prep cgroup memory.pressure `full avg60` >= 50.00 for 300 s
#       in a row -> STOP; MemAvailable < 1 GiB is OBSERVED only. No fallback to /proc/pressure/memory: an unreadable
#       cgroup memory.pressure is MONITOR_UNAVAILABLE (STOP).
#   (f) progress = output/temp sizes, temp file count, cgroup cpu.stat usage_usec, cgroup io.stat (unavailable here:
#       the io controller is not enabled in app.slice and enabling it is not allowed; recorded as such), and the prep
#       scope's whole process tree (rchar, wchar, read_bytes, write_bytes, CPU time, live process count). STOP only
#       if for 30 min nothing of that progressed AND swap still grows.
#   reboot pending: pre-start STOP; during the run OBSERVED only (user rule list for the run: a b c d e f g h=clock).
#   new: a sampling gap > 30 s -> STOP_MONITOR_GAP. Slow checks (journal, reboot) run in threads so they cannot
#       stall the 5 s sampling.
import threading  # noqa: E402

A2 = "j-full-prep-attempt2"
A2D = D / "j_attempt2"
A2REC = A2D / "j_attempt2_record.json"
A2_APPROVAL = A2D / "j_full_prep_attempt2.approval.json"
A2_CONSUMED = A2D / "j_full_prep_attempt2.approval.consumed.json"
EXP = dict(head="2745444872fc8f68910bd55a35364b4f925f84bf",
           prediction_sha256="e5dbf21fc0c4f2df587f14d7d3d8b27821205d2e67bceb6d621599d2a3cdfe72",
           semantic_sha256="13d1a6ae88c2383952d3de452eea6e5ec519bf5ca347baa96cbf201ac25a793b",
           resolved_spec_sha256="b99746de6238a81ffaf0a19784ebd7c55f46bd13136309c384ef76dcef757141",
           mapping={"D": "A", "E": "B", "F": "C"}, vcc_version="vcc 0.2.0",
           prep_opts="CONTEXTS=D,E,F CELLS=400 GENES=18533")
PREV_J_START = "2026-10-16 10:59:03"            # previous J attempt start (vcc tool files must be older)
F_WINDOW_S, F_CPU_S, F_IO_BYTES, F_SWAP_GROW = 1800, 60.0, 64 * 2 ** 20, 0.25 * GIB
E_PSI_FULL, E_PSI_SECONDS, GAP_S = 50.0, 300, 30.0
a2 = json.loads(A2REC.read_text()) if A2REC.exists() else {}


def a2_save():
    A2REC.write_text(json.dumps(a2, indent=1, default=str))


def a2_finish(status, msg):
    a2.update(status=status, message=msg, finished=now())
    a2_save()
    log(f"A2 {status}: {msg}")
    sys.exit(0 if status == "DONE" else 1)


def psi(path):
    out = {}
    for line in rd(path).splitlines():
        kind, *kv = line.split()
        for x in kv:
            k, v = x.split("=")
            out[f"{kind}_{k}"] = float(v)
    return out


def cpu_usage_usec(sp):
    for line in rd(sp / "cpu.stat").splitlines():
        if line.startswith("usage_usec"):
            return int(line.split()[1])
    return None


def proc_tree(sp, seen):
    """Per-pid counters of every process in the scope; `seen` keeps the last values of exited pids so the totals
    stay cumulative. Returns (totals, live count, rss bytes)."""
    live, rss = 0, 0
    for pid in rd(sp / "cgroup.procs").split():
        io = {}
        for line in rd(f"/proc/{pid}/io").splitlines():
            k, v = line.split(":")
            io[k] = int(v)
        stat = rd(f"/proc/{pid}/stat")
        if not stat:
            continue
        f = stat.rsplit(")", 1)[1].split()
        cpu = (int(f[11]) + int(f[12])) / os.sysconf("SC_CLK_TCK")
        for line in rd(f"/proc/{pid}/status").splitlines():
            if line.startswith("VmRSS:"):
                rss += int(line.split()[1]) * 1024
        seen[pid] = dict(rchar=io.get("rchar", 0), wchar=io.get("wchar", 0), read_bytes=io.get("read_bytes", 0),
                         write_bytes=io.get("write_bytes", 0), cpu_s=cpu)
        live += 1
    tot = {k: sum(v[k] for v in seen.values()) for k in ("rchar", "wchar", "read_bytes", "write_bytes", "cpu_s")}
    return tot, live, rss


def preptmp_stats():
    n = tot = 0
    p = R / "data/interim/_preptmp"
    if p.exists():
        for root, _, files in os.walk(p):
            for fn in files:
                n += 1
                try:
                    tot += os.lstat(os.path.join(root, fn)).st_size
                except OSError:
                    pass
    return tot, n


def fs_marker():
    vcc = RUN / "mock_only" / "prediction.vcc"
    sizes = [(p.stat().st_size if p.exists() else -1) for p in (vcc.with_name(vcc.name + ".prep.log"),
                                                                vcc.with_name(vcc.name + ".dry_run.log"), vcc)]
    tot, n = preptmp_stats()
    return tuple(sizes) + (tot,), n


def a2_identity_audit():
    """Everything must PASS before the approval is consumed; nothing here writes outside j_attempt2/."""
    from hashlib import sha256 as _sha
    venv = "/home/user/vcc/.venv/bin/python"
    out_dir = RUN / "mock_only"
    vcc = out_dir / "prediction.vcc"
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=R, capture_output=True, text=True).stdout.strip()
    tracked = subprocess.run(["git", "status", "--porcelain", "--untracked-files=no"], cwd=R, capture_output=True,
                             text=True).stdout.strip()
    # prediction / semantic / resolved spec / mapping / gate, in a separate process (the scan needs ~12 GB)
    code = r'''
import json, sys
from pathlib import Path
R = Path("/home/user/vcc_mock_rehearsal"); sys.path[:0] = [str(R/"src"), str(R/"scripts"), str(R/"scripts/production")]
import run_pipeline as rp
from vcc2026.production.spec import sha256_file
from vcc2026.production.output_validation import scan
RD = R/"data/interim/production_runs/mock_def_full"
r = rp.Runner(R, R/"reports/mock_def/normalized_spec.json", R/"configs/production.yaml", "mock_def_full",
              cache_root=R/"data/interim/production_cache/mock_def_full")
g = r.gate("j-attempt2-identity")
sc = scan(RD/"prediction.h5ad")
ov = json.loads((RD/"output_validation.json").read_text())
print(json.dumps(dict(gate_state=g["state"], resolved=g["resolved"], prediction_sha256=sha256_file(RD/"prediction.h5ad"),
    concat_sha256=json.loads((RD/"prediction.concat.json").read_text())["prediction_sha256"],
    semantic_sha256=sc["semantic_sha256"], validation_semantic_sha256=ov["semantic_sha256"],
    validation_prediction_sha256=ov["prediction_sha256"], validation_verdict=ov["verdict"],
    mapping=r.spec.extra.get("source_context_mapping"), mock_only=r.spec.extra.get("mock_only"),
    submit_allowed=r.spec.extra.get("submit_allowed"), spec_sha256=r.spec.spec_sha256)))
'''
    pr = subprocess.run([venv, "-c", code], cwd=R, capture_output=True, text=True)
    art = json.loads(pr.stdout.strip().splitlines()[-1]) if pr.returncode == 0 else dict(error=pr.stderr[-2000:])
    meta = json.loads((out_dir / "mock_metadata.json").read_text()) if (out_dir / "mock_metadata.json").exists() else {}
    # vcc tool unchanged since before the previous J attempt
    ver = subprocess.run(["vcc", "--version"], capture_output=True, text=True).stdout.strip().splitlines()
    tool = Path("/home/user/.local/share/uv/tools/vcc-cli")
    newer = subprocess.run(["find", str(tool), "-type", "f", "-newermt", PREV_J_START], capture_output=True,
                           text=True).stdout.split()
    h = _sha()
    for p in sorted(tool.rglob("*")):
        if p.is_file():
            h.update(str(p.relative_to(tool)).encode() + b"\0" + p.read_bytes())
    # prep command / options: tracked scripts unchanged (git) and the prep inputs regenerate byte-identically
    scratch = A2D / "prep_inputs_regen"
    shutil.rmtree(scratch, ignore_errors=True)
    po = subprocess.run([venv, "scripts/production/prep_inputs_from_spec.py", "reports/mock_def/normalized_spec.json",
                         str(scratch), "400"], cwd=R, capture_output=True, text=True)
    pin = out_dir / "prediction.vcc.prep_inputs"
    same_inputs = all((scratch / n).read_bytes() == (pin / n).read_bytes() for n in ("prep_genes.csv", "prep_targets.csv"))
    inputs_sha = {n: sha256(pin / n) for n in ("prep_genes.csv", "prep_targets.csv")}
    # previous dry-run: log unchanged vs the at_j_stop2 copy, rc 0, targets verified
    dry = out_dir / "prediction.vcc.dry_run.log"
    sums = dict(l.split()[::-1] for l in rd(D / "at_j_stop2/SHA256SUMS.txt").splitlines() if l.strip())
    st = state()
    dry_scope = [x for r_ in st["resources"] if r_["label"] == "J_prep_dry_run" for s in r_.get("steps", [])
                 for x in s.get("subprocess_steps", [])]
    mi = meminfo()
    heavy = []
    for p in Path("/proc").iterdir():
        if p.name.isdigit():
            for line in rd(p / "status").splitlines():
                if line.startswith("VmRSS:") and int(line.split()[1]) * 1024 > 2 * GIB:
                    heavy.append(rd(p / "cmdline").replace("\0", " ")[:160])
    pw = power_ac()
    pend = reboot_pending()
    # per-cgroup PSI must be readable in a user scope like the prep scope (no system-wide fallback)
    u = f"psicheck-{dt.datetime.now().strftime('%H%M%S')}"
    pc = subprocess.run(["systemd-run", "--user", "--scope", "--quiet", f"--unit={u}", "--", "bash", "-c",
                         "cat /sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup)/memory.pressure; "
                         "cat /sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup)/cpu.stat | head -1; "
                         "test -r /sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup)/io.stat && echo io.stat=yes || echo io.stat=no"],
                        capture_output=True, text=True)
    stale = [p.name for p in (vcc, Path(f"{vcc}.sha256"), Path(f"{vcc}.record.json")) if p.exists()]
    tmp_bytes, tmp_files = preptmp_stats()
    res = dict(at=now(), head=head, tracked_changes=tracked, artifacts=art, mock_metadata=meta, vcc_version=ver,
               vcc_tool_files_newer_than_prev_j=newer, vcc_tool_tree_sha256=h.hexdigest(),
               prep_opts=po.stdout.strip(), prep_inputs_regenerated_identical=same_inputs, prep_inputs_sha256=inputs_sha,
               dry_run_log_sha256=sha256(dry), dry_run_log_sha256_at_j_stop2=sums.get("prediction.vcc.dry_run.log"),
               dry_run_state=st.get("prep_dry_run", {}).get("rc"), dry_run_scope=dry_scope,
               ac_online=ac_online(), host_power_ac=pw, reboot_pending=pend, SwapFree_gib=mi["SwapFree"] / GIB,
               SwapTotal_gib=mi["SwapTotal"] / GIB, MemTotal_gib=mi["MemTotal"] / GIB,
               MemAvailable_gib=mi["MemAvailable"] / GIB, heavy_processes=heavy, psi_probe=pc.stdout,
               stale_outputs=stale, preptmp=dict(bytes=tmp_bytes, files=tmp_files),
               free_space_gib=shutil.disk_usage(R).free / GIB)
    a = art
    res["checks"] = dict(
        head=head == EXP["head"], tracked_unchanged=not tracked,
        prediction_sha=a.get("prediction_sha256") == EXP["prediction_sha256"] == a.get("concat_sha256")
        == a.get("validation_prediction_sha256"),
        semantic_sha=a.get("semantic_sha256") == EXP["semantic_sha256"] == a.get("validation_semantic_sha256"),
        output_validation_pass=a.get("validation_verdict") == "PASS",
        resolved_spec_sha=(a.get("resolved") or {}).get("ok") is True
        and (a.get("resolved") or {}).get("sha") == EXP["resolved_spec_sha256"],
        gate_ready_for_prep=a.get("gate_state") == "READY_FOR_PREP",
        mapping=a.get("mapping") == EXP["mapping"] == meta.get("source_context_mapping"),
        mock_only=a.get("mock_only") is True and meta.get("mock_only") is True,
        submission_allowed_false=a.get("submit_allowed") is False and meta.get("submission_allowed") is False,
        vcc_version=bool(ver) and ver[0] == EXP["vcc_version"], vcc_tool_unchanged=not newer,
        prep_command_unchanged=not tracked and po.returncode == 0 and po.stdout.strip() == EXP["prep_opts"]
        and same_inputs,
        dry_run_log_unchanged=res["dry_run_log_sha256"] == res["dry_run_log_sha256_at_j_stop2"],
        dry_run_rc_0="__vcc_exit_code__=0" in rd(dry) and res["dry_run_state"] == 0
        and bool(dry_scope) and all(x.get("rc") == 0 for x in dry_scope),
        dry_run_targets_verified=bool(re.search(r"targets:\s+verified against the official list", rd(dry))),
        no_reboot_pending=not pend, ac_online=res["ac_online"],
        sleep_on_ac_never=all(v == "0x00000000" for v in pw.values()),
        swap_free_ge_45_gib=res["SwapFree_gib"] >= 45.0, no_other_heavy_process=not heavy,
        cgroup_psi_available="full avg10=" in pc.stdout and "some avg10=" in pc.stdout,
        output_path_empty=not stale, preptmp_empty=tmp_files == 0)
    res["io_stat_available"] = "io.stat=yes" in pc.stdout
    res["verdict"] = "PASS" if all(res["checks"].values()) else "FAIL"
    (A2D / "j_attempt2_identity_audit.json").write_text(json.dumps(res, indent=1, default=str))
    return res


def a2_prepare():
    a2.update(attempt_id=A2, started=now(), third_local_attempt_forbidden=True,
              previous_attempt=dict(dry_run_rc=0, full_prep_rc=-15, stop_rule="e_memavailable_under_1g_for_60s", oom=0,
                                    clock_jump=False, ac_online=True, swap_free_at_stop_gib=20.8,
                                    records="reports/mock_def/attempt2_resume/at_j_stop2/"),
              previous_stop="STOP_WATCHDOG_MEMAVAILABLE", correction="operator-approved watchdog correction",
              reason="MemAvailable <1 GiB is structurally expected for this swap-backed prep and did not indicate "
                     "actual thrashing in the observed run",
              rule_change_was_made_after_observing_stop=True, model_or_data_change=False,
              dry_run_status="accepted_from_previous_j_attempt",
              rules=dict(e=f"prep cgroup memory.pressure full avg60 >= {E_PSI_FULL} for {E_PSI_SECONDS} s in a row",
                         f=f"{F_WINDOW_S} s with no fs/temp change, temp file count unchanged, cgroup CPU < {F_CPU_S} s, "
                           f"process-tree CPU < {F_CPU_S} s, process-tree I/O < {F_IO_BYTES} B (cgroup io.stat "
                           f"unavailable), and swap grew > {F_SWAP_GROW / GIB} GiB over the window and over the last 5 min",
                         unchanged="a exit/signal, b OOM, c swap >= 90 %, d SwapFree < 8 GiB, g AC off > 60 s, "
                                   "h clock jump", monitor_gap=f"> {GAP_S} s between samples -> STOP_MONITOR_GAP",
                         reboot_pending="pre-start STOP; OBSERVED during the run",
                         mem_available="< 1 GiB OBSERVED only"))
    a2_save()
    log(f"A2: {A2} identity audit")
    aud = a2_identity_audit()
    a2["identity_audit"] = dict(verdict=aud["verdict"], failed=[k for k, v in aud["checks"].items() if not v],
                                io_stat_available=aud["io_stat_available"])
    a2_save()
    log(f"A2: identity audit {aud['verdict']} failed={a2['identity_audit']['failed']}")
    if aud["verdict"] != "PASS":
        code = "MONITOR_UNAVAILABLE" if not aud["checks"]["cgroup_psi_available"] else "IDENTITY_AUDIT_FAIL"
        a2_finish("STOPPED_BEFORE_START", f"{code}: {a2['identity_audit']['failed']}")
    # consume the approval atomically: a second run of this attempt (or a third local attempt) has nothing to consume
    try:
        os.rename(A2_APPROVAL, A2_CONSUMED)
    except FileNotFoundError:
        a2_finish("STOPPED_BEFORE_START", "approval record missing or already consumed; no local attempt without approval")
    c = json.loads(A2_CONSUMED.read_text())
    c.update(consumed_at=now(), consumed_by_pid=os.getpid())
    A2_CONSUMED.write_text(json.dumps(c, indent=1))
    a2["approval_consumed"] = dict(at=c["consumed_at"], record=str(A2_CONSUMED.relative_to(R)), sha256=sha256(A2_CONSUMED))
    # the previous attempt's in-place logs would be overwritten by the identical prep command: move them aside
    # (content unchanged; byte copies are also in at_j_stop2/)
    moved = {}
    for src, name in ((RUN / "mock_only" / "prediction.vcc.prep.log", "prediction.vcc.prep.log"),
                      (RUN / "logs" / "prep.log", "prep.log")):
        if src.exists():
            dst = src.with_name(src.name + ".j_attempt1_stopped")
            s0 = sha256(src)
            os.rename(src, dst)
            moved[str(src.relative_to(R))] = dict(to=str(dst.relative_to(R)), sha256=s0,
                                                  equals_at_j_stop2_copy=s0 == sha256(D / "at_j_stop2" / name))
    a2["previous_logs_moved_aside"] = moved
    # state: STOP_WATCHDOG_MEMAVAILABLE -> READY_FOR_J_FULL_PREP_ATTEMPT2 (original J record kept)
    st = state()
    before = sha256(STATE)
    orig = dict(verdict=st.get("verdict"), first_failing_step=st.get("first_failing_step"), J=st["steps"].get("J"))
    st.setdefault("state_history", []).append(dict(
        at=now(), **{"from": "STOP_WATCHDOG_MEMAVAILABLE", "to": "READY_FOR_J_FULL_PREP_ATTEMPT2"},
        attempt_id=A2, approval_record_sha256=a2["approval_consumed"]["sha256"],
        identity_audit_sha256=sha256(A2D / "j_attempt2_identity_audit.json"),
        watchdog_correction=dict(old_e="MemAvailable < 1 GiB for 60 s", new_e=a2["rules"]["e"], new_f=a2["rules"]["f"],
                                 rule_change_was_made_after_observing_stop=True, model_or_data_change=False),
        state_file_sha256_before=before, original=orig))
    st["state_label"] = "READY_FOR_J_FULL_PREP_ATTEMPT2"
    st["verdict"] = "in_progress"
    st.pop("first_failing_step", None)
    st["steps"]["J"] = dict(status="FULL_PREP_ATTEMPT2_APPROVED", attempt_id=A2, at=now(),
                            dry_run_status="accepted_from_previous_j_attempt", original=orig["J"])
    STATE.write_text(json.dumps(st, indent=1, default=str))
    a2["state_transition"] = dict(before=before, after=sha256(STATE))
    a2_save()


def a2_watch():
    APP_ = APP
    tsv = open(A2D / "j_watchdog_attempt2.tsv", "a", buffering=1)
    cols = ["wall", "mono", "gap_s", "clock_jump_s", "scope", "live_procs", "rss_gib", "mem_current_gib", "mem_peak_gib",
            "swap_current_gib", "swap_peak_gib", "psi_some_avg10", "psi_some_avg60", "psi_some_avg300", "psi_some_total",
            "psi_full_avg10", "psi_full_avg60", "psi_full_avg300", "psi_full_total", "cpu_usage_usec", "tree_rchar",
            "tree_wchar", "tree_read_bytes", "tree_write_bytes", "tree_cpu_s", "mem_available_gib", "swap_used_gib",
            "swap_free_gib", "ac_online", "fs_marker", "tmp_files", "note"]
    tsv.write("\t".join(cols) + "\n")
    t0, m0 = time.time(), time.monotonic()
    w = dict(started=now(), stops=[], observed=[], peak_rss_gib=0.0, peak_mem_gib=0.0, peak_swap_scope_gib=0.0,
             peak_sys_swap_used_gib=0.0, min_swap_free_gib=None, min_mem_available_gib=None, psi_peak={},
             psi_full60_ge50_longest_s=0.0, mem_available_lt1_seconds=0.0, scopes_seen=[])
    venv = "/home/user/vcc/.venv/bin/python"
    log_f = open(A2D / "j_prep_only.log", "a")
    proc = subprocess.Popen([venv, str(A2D / "j_prep_only.py")], cwd=R, stdout=log_f, stderr=subprocess.STDOUT,
                            stdin=subprocess.DEVNULL)
    lock = threading.Lock()
    flags = dict(journal_oom=[], journal_jump=[], reboot=[])
    done = threading.Event()

    def journal_thread():
        while not done.wait(15):
            hits, jumps = journal_hits(t0)
            with lock:
                flags["journal_oom"], flags["journal_jump"] = hits, jumps

    def reboot_thread():
        while not done.wait(60):
            try:
                pend = reboot_pending()
            except Exception as e:  # noqa: BLE001
                pend = [f"query failed: {e}"]
            with lock:
                flags["reboot"] = pend

    for fn in (journal_thread, reboot_thread):
        threading.Thread(target=fn, daemon=True).start()
    stopped = [False]

    def stop(code, msg):
        if any(s["code"] == code for s in w["stops"]):
            return
        w["stops"].append(dict(at=now(), code=code, message=msg))
        log(f"A2 WATCHDOG STOP {code}: {msg}")
        if stopped[0]:
            return
        scopes = [p.name for p in APP_.glob("vcc-mock-def-full-prep-*.scope") if p.is_dir() and "dry-run" not in p.name]
        targets = scopes or [p.name for p in APP_.glob("vcc-mockdef-J-prep-attempt2-*.scope") if p.is_dir()]
        for u in targets:
            r = subprocess.run(["systemctl", "--user", "stop", u], capture_output=True, text=True)
            log(f"A2: systemctl --user stop {u} -> rc {r.returncode} {r.stderr.strip()}")
        w["stopped_units"] = targets
        stopped[0] = True

    def observe(code, msg):
        if not any(o["code"] == code for o in w["observed"]):
            w["observed"].append(dict(at=now(), code=code, message=msg))
            log(f"A2 OBSERVED {code}: {msg}")

    seen, hist = {}, []
    prev = (time.time(), time.monotonic())
    psi_streak0 = None
    lowmem_prev = None
    ac_off_since = None
    swap_total = meminfo()["SwapTotal"]
    while proc.poll() is None:
        wall, mono = time.time(), time.monotonic()
        gap, jump = mono - prev[1], (wall - prev[0]) - (mono - prev[1])
        prev = (wall, mono)
        mi = meminfo()
        avail, sfree = mi["MemAvailable"], mi["SwapFree"]
        sused = mi["SwapTotal"] - sfree
        scopes = [p for p in APP_.glob("vcc-mock-def-full-prep-*.scope") if p.is_dir() and "dry-run" not in p.name]
        sp = scopes[0] if scopes else None
        row = dict(wall=dt.datetime.fromtimestamp(wall).astimezone().isoformat(timespec="seconds"), mono=f"{mono:.1f}",
                   gap_s=f"{gap:.1f}", clock_jump_s=f"{jump:.1f}", scope=sp.name if sp else "-",
                   mem_available_gib=f"{avail / GIB:.3f}", swap_used_gib=f"{sused / GIB:.3f}",
                   swap_free_gib=f"{sfree / GIB:.3f}", ac_online=int(ac_online()))
        fsm, nfiles = fs_marker()
        row.update(fs_marker="|".join(map(str, fsm)), tmp_files=nfiles)
        note = []
        if sp:
            if sp.name not in w["scopes_seen"]:
                w["scopes_seen"].append(sp.name)
            p = psi(sp / "memory.pressure")
            if "full_avg60" not in p:
                if sp.exists():
                    stop("MONITOR_UNAVAILABLE", f"{sp.name}/memory.pressure unreadable")
            else:
                for k, v in p.items():
                    if not k.endswith("total"):
                        w["psi_peak"][k] = max(w["psi_peak"].get(k, 0.0), v)
                row.update({f"psi_{k}": v for k, v in p.items()})
                if p["full_avg60"] >= E_PSI_FULL:
                    psi_streak0 = psi_streak0 or mono
                    w["psi_full60_ge50_longest_s"] = max(w["psi_full60_ge50_longest_s"], mono - psi_streak0)
                    if mono - psi_streak0 >= E_PSI_SECONDS:
                        stop("E_PSI_FULL_AVG60_GE_50_300S", f"full avg60 >= {E_PSI_FULL} for {mono - psi_streak0:.0f} s")
                else:
                    psi_streak0 = None
            tot, live, rss = proc_tree(sp, seen)
            cpu = cpu_usage_usec(sp)
            mcur = int(rd(sp / "memory.current", "0") or 0)
            mpk = int(rd(sp / "memory.peak", "0") or 0)
            scur = int(rd(sp / "memory.swap.current", "0") or 0)
            spk = int(rd(sp / "memory.swap.peak", "0") or 0)
            row.update(live_procs=live, rss_gib=f"{rss / GIB:.3f}", mem_current_gib=f"{mcur / GIB:.3f}",
                       mem_peak_gib=f"{mpk / GIB:.3f}", swap_current_gib=f"{scur / GIB:.3f}",
                       swap_peak_gib=f"{spk / GIB:.3f}", cpu_usage_usec=cpu, tree_rchar=tot["rchar"],
                       tree_wchar=tot["wchar"], tree_read_bytes=tot["read_bytes"], tree_write_bytes=tot["write_bytes"],
                       tree_cpu_s=f"{tot['cpu_s']:.1f}")
            w["peak_rss_gib"] = max(w["peak_rss_gib"], rss / GIB)
            w["peak_mem_gib"] = max(w["peak_mem_gib"], mpk / GIB)
            w["peak_swap_scope_gib"] = max(w["peak_swap_scope_gib"], spk / GIB)
            if spk > SWAP_STOP * GIB:
                observe("SWAP_GT_4GIB", f"prep scope swap peak {spk / GIB:.2f} GiB (J rule: OBSERVED, not a STOP)")
            hist.append(dict(mono=mono, fs=fsm, n=nfiles, cpu=cpu or 0, io=sum(tot[k] for k in ("rchar", "wchar",
                                                                                                 "read_bytes",
                                                                                                 "write_bytes")),
                             tcpu=tot["cpu_s"], swap=sused))
            hist = [h for h in hist if mono - h["mono"] <= F_WINDOW_S + 10]
            old = [h for h in hist if mono - h["mono"] >= F_WINDOW_S]
            if old:
                h0, h5 = old[-1], [h for h in hist if mono - h["mono"] >= 300][-1]
                win = hist[hist.index(h0):]
                if (all(h["fs"] == h0["fs"] and h["n"] == h0["n"] for h in win)
                        and (cpu or 0) - h0["cpu"] < F_CPU_S * 1e6 and tot["cpu_s"] - h0["tcpu"] < F_CPU_S
                        and hist[-1]["io"] - h0["io"] < F_IO_BYTES
                        and sused - h0["swap"] > F_SWAP_GROW and sused > h5["swap"]):
                    stop("F_NO_PROGRESS_30MIN_SWAP_GROWING",
                         f"no fs/CPU/IO progress for {F_WINDOW_S} s; swap {h0['swap'] / GIB:.2f} -> {sused / GIB:.2f} GiB")
        w["peak_sys_swap_used_gib"] = max(w["peak_sys_swap_used_gib"], sused / GIB)
        w["min_swap_free_gib"] = sfree / GIB if w["min_swap_free_gib"] is None else min(w["min_swap_free_gib"], sfree / GIB)
        w["min_mem_available_gib"] = (avail / GIB if w["min_mem_available_gib"] is None
                                      else min(w["min_mem_available_gib"], avail / GIB))
        if avail < GIB:
            observe("MEMAVAILABLE_LT_1GIB", f"MemAvailable {avail / GIB:.2f} GiB (OBSERVED only)")
            if lowmem_prev is not None:
                w["mem_available_lt1_seconds"] += mono - lowmem_prev
            lowmem_prev = mono
            note.append("memavail<1")
        else:
            lowmem_prev = None
        # unchanged stop rules
        if gap > GAP_S:
            stop("STOP_MONITOR_GAP", f"{gap:.1f} s since the previous sample")
        if abs(jump) > 10:
            stop("H_CLOCK_JUMP", f"wall/monotonic divergence {jump:.1f} s")
        if sused >= 0.9 * swap_total:
            stop("C_SWAP_90PCT", f"swap used {sused / GIB:.2f} GiB >= 90 % of {swap_total / GIB:.2f} GiB")
        if sfree < 8 * GIB:
            stop("D_SWAPFREE_LT_8GIB", f"SwapFree {sfree / GIB:.2f} GiB")
        if not ac_online():
            ac_off_since = ac_off_since or mono
            if mono - ac_off_since > 60:
                stop("G_AC_LOST", f"AC offline for {mono - ac_off_since:.0f} s")
        else:
            ac_off_since = None
        with lock:
            hits, jumps, pend = list(flags["journal_oom"]), list(flags["journal_jump"]), list(flags["reboot"])
        if hits:
            stop("B_JOURNAL_OOM", f"{len(hits)} line(s): {hits[:3]}")
        if jumps:
            stop("H_CLOCK_JUMP_JOURNAL", f"{len(jumps)} line(s): {jumps[:3]}")
        if pend:
            observe("REBOOT_PENDING", f"{pend} (pre-start STOP only; OBSERVED during the run)")
        row["note"] = ",".join(note)
        tsv.write("\t".join(str(row.get(c, "")) for c in cols) + "\n")
        a2["watch_live"] = dict(at=now(), **{k: v for k, v in w.items() if k not in ("stops", "observed")},
                                n_stops=len(w["stops"]), n_observed=len(w["observed"]))
        a2_save()
        time.sleep(max(0.0, 5 - (time.monotonic() - mono)))
    done.set()
    w.update(wrapper_rc=proc.returncode, finished=now(), elapsed_wall_s=round(time.time() - t0, 1),
             elapsed_monotonic_s=round(time.monotonic() - m0, 1))
    hits, jumps = journal_hits(t0)
    w["journal_oom_lines"], w["journal_clock_jump_lines"] = hits, jumps
    w["cumulative_tree"] = {k: sum(v[k] for v in seen.values()) for k in ("rchar", "wchar", "read_bytes", "write_bytes",
                                                                          "cpu_s")} if seen else {}
    if hist:
        w["cgroup_cpu_usage_s"] = (hist[-1]["cpu"]) / 1e6
    tsv.close()
    a2["watch"] = w
    a2.pop("watch_live", None)
    a2_save()
    log(f"A2: wrapper exited rc {proc.returncode}; stops {[s['code'] for s in w['stops']]}")
    return w


def a2_judge(w):
    st = state()
    jst = st["steps"].get("J", {})
    out = RUN / "mock_only"
    vcc = out / "prediction.vcc"
    shaf, recf, plog = Path(f"{vcc}.sha256"), Path(f"{vcc}.record.json"), Path(f"{vcc}.prep.log")
    rows = []
    for r in st["resources"]:
        if r["label"] == "J_prep_attempt2":
            for s in r.get("steps", []):
                for x in s.get("subprocess_steps", []):
                    rows.append(dict(step=x.get("step"), unit=x.get("unit"), rc=x.get("rc"), seconds=x.get("seconds"),
                                     memory_peak_gib=x.get("memory_peak_gib"), swap_peak_gib=x.get("swap_peak_gib"),
                                     oom=x.get("oom"), journal=x.get("journal")))
            rows.append(dict(step="(outer runner scope)", unit=r.get("unit"), rc=r.get("rc"), seconds=r.get("seconds"),
                             memory_peak_gib=r.get("memory_peak_gib"), swap_peak_gib=r.get("swap_peak_gib"),
                             oom=r.get("oom")))
    res = dict(at=now(), attempt_id=A2, state_J=jst, wrapper_rc=w["wrapper_rc"], watchdog_stops=w["stops"],
               observed=w["observed"], scope_records=rows, dry_run_status="accepted_from_previous_j_attempt",
               dry_run=dict(log=str(out / "prediction.vcc.dry_run.log"), sha256=sha256(out / "prediction.vcc.dry_run.log"),
                            rc=0, previous_scope=a2.get("identity_audit")))
    prep_rows = [x for x in rows if x["step"] == "prep"]
    checks = dict(
        wrapper_rc_0=w["wrapper_rc"] == 0, prep_rc_0=bool(prep_rows) and prep_rows[0]["rc"] == 0,
        no_signal=bool(prep_rows) and prep_rows[0]["rc"] is not None and prep_rows[0]["rc"] >= 0,
        oom_0=not w["journal_oom_lines"] and not any(x["oom"] for x in rows), no_watchdog_stop=not w["stops"],
        state_J_PASS=jst.get("status") == "PASS", gate_COMPLETE=jst.get("state") == "COMPLETE",
        vcc_exists=vcc.exists(), vcc_nonzero=vcc.exists() and vcc.stat().st_size > 0,
        sha_file_present=shaf.exists(), record_present=recf.exists(),
        no_submit_artifact=not Path(f"{vcc}.submit.json").exists() and not Path(f"{vcc}.account_check.json").exists())
    if vcc.exists() and shaf.exists() and recf.exists():
        actual = sha256(vcc)
        rj = json.loads(recf.read_text())
        meta = json.loads((out / "mock_metadata.json").read_text())
        plt = rd(plog)
        res.update(vcc=str(vcc), vcc_sha256=actual, vcc_bytes=vcc.stat().st_size, record=rj, mock_metadata=meta,
                   prep_log_tail=[l for l in plt.splitlines() if l.strip()][-25:])
        checks.update(
            vcc_sha_eq_sha_file=actual == shaf.read_text().strip(), vcc_sha_eq_record=actual == rj.get("vcc_sha256"),
            vcc_sha_eq_state=actual == jst.get("vcc_sha256"),
            record_input_is_validated_prediction=rj.get("input_h5ad_sha256") == EXP["prediction_sha256"],
            contexts_DEF=rj.get("prep_contexts") == "D,E,F"
            and bool(re.search(r"contexts:.*D=120000,\s*E=120000,\s*F=120000", plt)),
            genes_18533=rj.get("prep_gene_dim") == 18533 and bool(re.search(r"genes:\s+18533\b", plt)),
            cells_400_per_target=rj.get("prep_cells_per_pert") == 400 and bool(re.search(r"cells:\s+360000\b", plt)),
            targets_verified=bool(re.search(r"targets:\s+verified against the official list", plt)),
            prep_complete_line="prep complete" in plt,
            mock_only_true=meta.get("mock_only") is True, submission_allowed_false=meta.get("submission_allowed") is False,
            mapping_DA_EB_FC=meta.get("source_context_mapping") == EXP["mapping"],
            prep_inputs_unchanged=all(sha256(out / "prediction.vcc.prep_inputs" / n) == s
                                      for n, s in json.loads((A2D / "j_attempt2_identity_audit.json").read_text())
                                      ["prep_inputs_sha256"].items()),
            dry_run_log_unchanged=res["dry_run"]["sha256"] == json.loads(
                (A2D / "j_attempt2_identity_audit.json").read_text())["dry_run_log_sha256"])
    res["checks"] = checks
    ok = all(checks.values())
    res["j_status"] = "YELLOW_PASS_RESOURCE_INTENSIVE" if ok else "FAIL_LOCAL_RESOURCE_LIMIT"
    res["mock_def_full_rehearsal"] = "passed_yellow" if ok else "failed_at_J"
    res["local_prep_attempts_exhausted"] = True if not ok else False
    res["third_local_attempt_forbidden"] = True
    res["memory"] = dict(peak_rss_gib=w["peak_rss_gib"], peak_cgroup_memory_gib=w["peak_mem_gib"],
                         peak_cgroup_swap_gib=w["peak_swap_scope_gib"], peak_system_swap_used_gib=w["peak_sys_swap_used_gib"],
                         min_swap_free_gib=w["min_swap_free_gib"], min_mem_available_gib=w["min_mem_available_gib"],
                         mem_available_lt1_seconds=w["mem_available_lt1_seconds"], psi_peak=w["psi_peak"],
                         psi_full_avg60_ge50_longest_s=w["psi_full60_ge50_longest_s"],
                         cgroup_cpu_usage_s=w.get("cgroup_cpu_usage_s"), process_tree=w.get("cumulative_tree"))
    res["elapsed"] = dict(wall_s=w["elapsed_wall_s"], monotonic_s=w["elapsed_monotonic_s"], started=w["started"],
                          finished=w["finished"])
    jr = A2D / "j_result_attempt2.json"
    jr.write_text(json.dumps(res, indent=1, default=str))
    a2["j_result"] = dict(path=str(jr.relative_to(R)), sha256=sha256(jr), j_status=res["j_status"],
                          failed=[k for k, v in checks.items() if not v])
    a2_save()
    st = state()                                        # the wrapper has exited; nothing else writes the state
    st["j_status"] = res["j_status"]
    st["mock_def_full_rehearsal"] = res["mock_def_full_rehearsal"]
    st["local_prep_attempts_exhausted"] = res["local_prep_attempts_exhausted"]
    st["third_local_attempt_forbidden"] = True
    st["j_attempt2_result"] = a2["j_result"]
    if ok:
        st["verdict"] = "passed_yellow"
        st["state_label"] = "COMPLETE_MOCK_ONLY"
    STATE.write_text(json.dumps(st, indent=1, default=str))
    log(f"A2: J {res['j_status']} failed={a2['j_result']['failed']}")
    a2_finish("DONE" if ok else "STOPPED", f"{res['j_status']} (no L report / commit / tag; never submitted)")


if __name__ == "__main__":
    if "--j-full-prep-attempt2" in sys.argv:
        if A2_CONSUMED.exists() or a2.get("approval_consumed"):
            print(f"refused: {A2} approval already consumed ({a2.get('status')}); no further local attempt")
            sys.exit(1)
        if a2.get("status"):                    # a pre-start stop consumed nothing; keep its record, start afresh
            prev = {k: v for k, v in a2.items() if k != "prestart_history"}
            hist_ = a2.get("prestart_history", []) + [prev]
            a2.clear()
            a2["prestart_history"] = hist_
        a2_prepare()
        a2_judge(a2_watch())
    rec["started"] = rec.get("started") or now()
    rec["pid"] = os.getpid()
    save()
    phase_a()
    phase_b()
    phase_c()
    phase_e(phase_d())
