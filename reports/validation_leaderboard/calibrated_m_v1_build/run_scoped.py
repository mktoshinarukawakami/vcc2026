"""Run one heavy job in its own systemd scope and enforce the preregistered stop rules.

Meant to be launched itself as a transient systemd user service, so a Claude Code session
restart cannot kill the job. Power settings are NOT touched here (managed by the operator).

Stop rules (calibrated_m_v1_plan.yaml): SwapFree < 4 GiB; scope memory.pressure full avg60 >= 50
for 300 s; AC offline > 60 s. No automatic retry. Writes RESULT.json (create-only) when done.
"""
import argparse
import json
import re
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

APP = Path("/sys/fs/cgroup/user.slice/user-1000.slice/user@1000.service/app.slice")
GIB = 2 ** 30


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def meminfo():
    out = {}
    for line in Path("/proc/meminfo").read_text().splitlines():
        key, value = line.split(":", 1)
        out[key] = int(value.split()[0]) * 1024
    return out


def ac_online():
    paths = sorted(Path("/sys/class/power_supply").glob("AC*/online"))
    return int(paths[0].read_text().strip()) if len(paths) == 1 else -1


def read_int(path):
    try:
        text = path.read_text().strip()
        return int(text) if text.isdigit() else None
    except OSError:
        return None


def psi_full_avg60(path):
    try:
        found = re.findall(r"(?m)^full .*\bavg60=([\d.]+)", path.read_text())
        return float(found[0]) if found else None
    except OSError:
        return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--unit", required=True)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--cwd", required=True)
    ap.add_argument("--memory-max")
    ap.add_argument("--swap-max")
    ap.add_argument("--env", action="append", default=[])
    ap.add_argument("command", nargs=argparse.REMAINDER)
    args = ap.parse_args()
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    out = args.out_dir
    out.mkdir(parents=False, exist_ok=False)
    env = {"XDG_RUNTIME_DIR": "/run/user/1000", "DBUS_SESSION_BUS_ADDRESS": "unix:path=/run/user/1000/bus"}
    env.update(item.split("=", 1) for item in args.env)
    scope_cmd = ["systemd-run", "--user", "--scope", "--quiet", "--unit", args.unit, "-p", "OOMPolicy=continue"]
    if args.memory_max:
        scope_cmd += ["-p", "MemoryMax=" + args.memory_max]
    if args.swap_max:
        scope_cmd += ["-p", "MemorySwapMax=" + args.swap_max]
    scope_cmd += ["--"] + command
    result = dict(unit=args.unit, command=command, scope_command=scope_cmd, started_utc=now(), stops=[],
                  peaks=dict(scope_memory_peak=None, scope_swap_peak=None, min_swap_free=None, max_psi_full_avg60=None))
    (out / "LAUNCH.json").write_text(json.dumps(result, indent=1))
    tsv = (out / "samples.tsv").open("x", buffering=1)
    tsv.write("utc\tmem_current\tmem_peak\tswap_current\tswap_peak\tswap_free\tmem_available\tpsi_full_avg60\tac\n")
    started = time.monotonic()
    psi_since = ac_off_since = None
    stopped = False
    with (out / "job.log").open("xb") as log:
        proc = subprocess.Popen(scope_cmd, cwd=args.cwd, env=env, stdin=subprocess.DEVNULL, stdout=log,
                                stderr=subprocess.STDOUT)
        while proc.poll() is None:
            time.sleep(5)
            cg = APP / (args.unit + ".scope")
            m = meminfo()
            row = dict(mem_current=read_int(cg / "memory.current"), mem_peak=read_int(cg / "memory.peak"),
                       swap_current=read_int(cg / "memory.swap.current"), swap_peak=read_int(cg / "memory.swap.peak"),
                       swap_free=m["SwapFree"], mem_available=m["MemAvailable"], psi=psi_full_avg60(cg / "memory.pressure"),
                       ac=ac_online())
            tsv.write("\t".join([now()] + ["" if row[k] is None else str(row[k]) for k in
                      ("mem_current", "mem_peak", "swap_current", "swap_peak", "swap_free", "mem_available", "psi", "ac")]) + "\n")
            p = result["peaks"]
            for key, val in (("scope_memory_peak", row["mem_peak"]), ("scope_swap_peak", row["swap_peak"])):
                if val is not None:
                    p[key] = max(p[key] or 0, val)
            p["min_swap_free"] = row["swap_free"] if p["min_swap_free"] is None else min(p["min_swap_free"], row["swap_free"])
            if row["psi"] is not None:
                p["max_psi_full_avg60"] = max(p["max_psi_full_avg60"] or 0.0, row["psi"])
            t = time.monotonic()
            reason = None
            if row["swap_free"] < 4 * GIB:
                reason = "SWAP_FREE_BELOW_4GIB"
            if row["psi"] is not None and row["psi"] >= 50:
                psi_since = t if psi_since is None else psi_since
                if t - psi_since >= 300:
                    reason = "PSI_FULL_AVG60_GE50_FOR_300S"
            else:
                psi_since = None
            if row["ac"] != 1:
                ac_off_since = t if ac_off_since is None else ac_off_since
                if t - ac_off_since > 60:
                    reason = "AC_OFFLINE_GT60S"
            else:
                ac_off_since = None
            if reason and not stopped:
                result["stops"].append(dict(utc=now(), reason=reason, sample=row))
                subprocess.run(["systemctl", "--user", "stop", args.unit + ".scope"], capture_output=True, timeout=60)
                stopped = True
        rc = proc.returncode
    time.sleep(2)
    state = subprocess.run(["systemctl", "--user", "show", args.unit + ".scope", "--property=ActiveState",
                            "--property=LoadState"], capture_output=True, text=True).stdout
    journal = subprocess.run(["journalctl", "--user", "-u", args.unit + ".scope", "--no-pager", "-o", "cat"],
                             capture_output=True, text=True).stdout
    result.update(returncode=rc, wall_s=time.monotonic() - started, finished_utc=now(), scope_state_after=state.split(),
                  journal_consumed=[l for l in journal.splitlines() if "Consumed" in l],
                  status="PASS" if rc == 0 and not result["stops"] else "STOPPED_OR_FAILED")
    with (out / "RESULT.json").open("x") as handle:
        json.dump(result, handle, indent=1)
    return 0 if result["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
