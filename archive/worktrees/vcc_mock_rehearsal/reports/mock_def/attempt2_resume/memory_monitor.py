"""External 5-second memory monitor for the mock rehearsal resume (untracked run record; never part of a cache key).
One TSV row per active vcc-* systemd scope per sample (one row with scope '-' when none is active).
Stops when <out dir>/monitor.stop exists or after 24 h. Read-only on everything except its own output."""
import datetime as dt
import os
import sys
import time
from pathlib import Path

ROOT = Path("/home/user/vcc_mock_rehearsal")
OUT_DIR = ROOT / "reports/mock_def/attempt2_resume"
OUT = OUT_DIR / (sys.argv[1] if len(sys.argv) > 1 else "memory_monitor.tsv")
STOP = OUT_DIR / "monitor.stop"
APP = Path("/sys/fs/cgroup/user.slice/user-1000.slice/user@1000.service/app.slice")
RUN_LOGS = ROOT / "data/interim/production_runs/mock_def_full/logs"
REP_LOGS = ROOT / "reports/mock_def/logs"
GIB = 2 ** 30
COLS = ["wall", "epoch", "monotonic", "clock_jump_s", "scope", "kind", "stage", "pids", "rss_gib", "vmswap_gib",
        "cg_mem_current_gib", "cg_mem_peak_gib", "cg_swap_current_gib", "cg_swap_peak_gib", "mem_available_gib",
        "sys_swap_used_gib", "ac_online", "battery", "progress"]


def rd(p, default=""):
    try:
        return Path(p).read_text().strip()
    except OSError:
        return default


def gib(v):
    try:
        return f"{int(v) / GIB:.3f}"
    except (TypeError, ValueError):
        return ""


def meminfo():
    m = {}
    for line in rd("/proc/meminfo").splitlines():
        k, v = line.split(":", 1)
        m[k] = int(v.split()[0]) * 1024
    return m


def proc_mem(pid):
    rss = swap = 0
    for line in rd(f"/proc/{pid}/status").splitlines():
        if line.startswith("VmRSS:"):
            rss = int(line.split()[1]) * 1024
        elif line.startswith("VmSwap:"):
            swap = int(line.split()[1]) * 1024
    return rss, swap


def progress():
    logs = [p for d in (RUN_LOGS, REP_LOGS) if d.exists() for p in d.glob("*.log")]
    if not logs:
        return ""
    p = max(logs, key=lambda x: x.stat().st_mtime)
    try:
        with open(p, "rb") as f:
            f.seek(max(0, p.stat().st_size - 4096))
            lines = [l for l in f.read().decode("utf-8", "replace").splitlines() if l.strip()]
    except OSError:
        return ""
    last = lines[-1].strip() if lines else ""
    return f"{p.name}: {last}"[:160].replace("\t", " ")


def scope_info(name):
    # vcc-mockdef-<label>-HHMMSS = driver's outer pipeline scope; vcc-mock-def-full-<step>-HHMMSS = heavy step scope
    base = name[:-len(".scope")]
    kind = "outer" if base.startswith("vcc-mockdef-") else "step"
    stage = base.split("-", 2)[-1].rsplit("-", 1)[0]
    if kind == "step":
        stage = base[len("vcc-mock-def-full-"):].rsplit("-", 1)[0] if base.startswith("vcc-mock-def-full-") else stage
    return kind, stage


def main():
    new = not OUT.exists()
    f = open(OUT, "a", buffering=1)
    if new:
        f.write("\t".join(COLS) + "\n")
    t_end = time.monotonic() + 24 * 3600
    prev = None
    while not STOP.exists() and time.monotonic() < t_end:
        wall, mono = time.time(), time.monotonic()
        jump = "" if prev is None else f"{(wall - prev[0]) - (mono - prev[1]):.1f}"
        prev = (wall, mono)
        mi = meminfo()
        common = dict(wall=dt.datetime.fromtimestamp(wall).astimezone().isoformat(timespec="seconds"),
                      epoch=f"{wall:.1f}", monotonic=f"{mono:.1f}", clock_jump_s=jump,
                      mem_available_gib=gib(mi.get("MemAvailable")),
                      sys_swap_used_gib=gib(mi.get("SwapTotal", 0) - mi.get("SwapFree", 0)),
                      ac_online=rd("/sys/class/power_supply/AC1/online"),
                      battery=f"{rd('/sys/class/power_supply/BAT1/status')}:{rd('/sys/class/power_supply/BAT1/capacity')}",
                      progress=progress())
        scopes = sorted(p for p in APP.glob("vcc-*.scope") if p.is_dir()) if APP.exists() else []
        rows = []
        for sp in scopes:
            pids = [x for x in rd(sp / "cgroup.procs").split() if x]
            rss = swp = 0
            for pid in pids:
                r, s = proc_mem(pid)
                rss, swp = rss + r, swp + s
            kind, stage = scope_info(sp.name)
            rows.append(dict(common, scope=sp.name, kind=kind, stage=stage, pids=len(pids), rss_gib=gib(rss),
                             vmswap_gib=gib(swp), cg_mem_current_gib=gib(rd(sp / "memory.current")),
                             cg_mem_peak_gib=gib(rd(sp / "memory.peak")),
                             cg_swap_current_gib=gib(rd(sp / "memory.swap.current")),
                             cg_swap_peak_gib=gib(rd(sp / "memory.swap.peak"))))
        if not rows:
            rows = [dict(common, scope="-", kind="-", stage="-")]
        for r in rows:
            f.write("\t".join(str(r.get(c, "")) for c in COLS) + "\n")
        time.sleep(max(0.0, 5.0 - (time.monotonic() - mono)))
    f.close()


if __name__ == "__main__":
    os.nice(5)
    main()
