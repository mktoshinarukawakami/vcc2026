"""Read-only, bounded 15-minute monitoring of the already-running sealed decision.

No model import, evaluation, restart, Safe write, or cache change occurs here.
Run outside the sandbox PID namespace so that absence of a job is meaningful.
"""
from pathlib import Path
import datetime
import json
import time

ROOT = Path('/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear')
OUT = Path(__file__).resolve().parent / 'DECIDE_MONITOR.jsonl'
INTERVAL = 900
MAX_CHECKS = 24
FIRST = datetime.datetime.fromisoformat('2026-10-19T05:32:49+00:00').timestamp()


def jobs():
    found = []
    for proc in Path('/proc').iterdir():
        if not proc.name.isdigit():
            continue
        try:
            argv = [v.decode(errors='replace') for v in (proc / 'cmdline').read_bytes().split(b'\0') if v]
            names = {Path(v).name for v in argv}
            if not names.intersection({'a2_sealed.py', 'run_decide.sh'}):
                continue
            row = {'pid': int(proc.name), 'executable': Path(argv[0]).name,
                   'candidate': argv[argv.index('--candidate') + 1] if '--candidate' in argv else None,
                   'scripts': sorted(names.intersection({'a2_sealed.py', 'run_decide.sh'}))}
            cgroup = (proc / 'cgroup').read_text().strip()
            row['cgroup'] = cgroup
            if row['executable'] == 'python' and '0::' in cgroup:
                base = Path('/sys/fs/cgroup') / cgroup.split('0::', 1)[1].lstrip('/')
                row['memory'] = {name: (base / name).read_text().strip()
                                 for name in ('memory.current', 'memory.peak', 'memory.swap.current', 'memory.events')
                                 if (base / name).exists()}
            found.append(row)
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue
    return found


def record(row):
    with OUT.open('a') as f:
        f.write(json.dumps(row, ensure_ascii=False) + '\n')
    print(json.dumps(row, ensure_ascii=False), flush=True)


due = FIRST
print(json.dumps({'monitor': 'started', 'first_check_utc': datetime.datetime.fromtimestamp(due, datetime.timezone.utc).isoformat(),
                  'interval_seconds': INTERVAL, 'max_checks': MAX_CHECKS}), flush=True)
for check in range(1, MAX_CHECKS + 1):
    while time.time() < due:
        time.sleep(min(60, max(0.01, due - time.time())))
    text = (ROOT / 'work/logs/decide.log').read_text()
    active = jobs()
    files = sorted((ROOT / 'work/decide').glob('*.json'))
    row = {'at_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'check': check,
           'done': 'DECIDE DONE' in text, 'log_tail': text.splitlines()[-20:], 'jobs': active,
           'outputs': [{'name': p.name, 'bytes': p.stat().st_size} for p in files]}
    if row['done']:
        row['monitor_status'] = 'DONE_MARKER_OBSERVED'
    elif not active:
        row['monitor_status'] = 'NO_PROCESS_WITHOUT_DONE_RESTART_REQUIRES_USER_APPROVAL'
    else:
        row['monitor_status'] = 'RUNNING'
    record(row)
    if row['done'] or not active:
        break
    due = time.time() + INTERVAL
else:
    record({'at_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'monitor_status': 'BOUND_REACHED'})
