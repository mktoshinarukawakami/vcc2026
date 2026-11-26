"""Evidence-bound classification of one resident VS Code control-plane process.

Only the exact observed PID/start time/user/executable and ancestry qualify.
Counters, elapsed times and low-activity evidence fail closed. No credentials,
environments or command lines are read; scientific resource rules are unchanged.
"""
from pathlib import Path
import hashlib
import json
import math
import os
import time

HERE = Path(__file__).resolve().parent
EVIDENCE = HERE / 'IDE_IDLE_OBSERVATION.json'
IDENTITY_KEYS = ('pid', 'ppid', 'uid', 'exe', 'start_ticks')
MAX_CPU_CORE_FRACTION = .50
MAX_IO_BYTES = 2**20


def read_process(pid):
    root = Path('/proc') / str(pid)
    fields = (root / 'stat').read_text().rsplit(')', 1)[1].split()
    io = dict(line.split(':', 1) for line in (root / 'io').read_text().splitlines())
    return dict(pid=pid, ppid=int(fields[1]), uid=root.stat().st_uid,
                exe=os.readlink(root / 'exe'), start_ticks=int(fields[19]),
                cpu_ticks=int(fields[11]) + int(fields[12]),
                read_bytes=int(io['read_bytes']), write_bytes=int(io['write_bytes']),
                monotonic=time.monotonic())


def ancestor_ids():
    ids, pid = set(), os.getpid()
    while pid > 0 and pid not in ids:
        ids.add(pid)
        fields = (Path('/proc') / str(pid) / 'stat').read_text().rsplit(')', 1)[1].split()
        pid = int(fields[1])
    return ids


def valid_process(record):
    integer_keys = ('pid', 'ppid', 'uid', 'start_ticks', 'cpu_ticks', 'read_bytes', 'write_bytes')
    return (isinstance(record, dict)
            and all(type(record.get(key)) is int and record[key] >= 0 for key in integer_keys)
            and record['pid'] > 0 and record['start_ticks'] > 0
            and isinstance(record.get('exe'), str)
            and type(record.get('monotonic')) in (int, float)
            and math.isfinite(record['monotonic']) and record['monotonic'] >= 0)


def identity_matches(evidence, current, ancestors, parent):
    return (valid_process(current) and valid_process(parent)
            and all(current[k] == evidence[k] for k in IDENTITY_KEYS)
            and current['ppid'] in ancestors
            and parent['pid'] == current['ppid']
            and parent['uid'] == current['uid'] == os.getuid()
            and parent['exe'] == current['exe']
            and current['exe'].startswith('/home/user/.vscode-server/bin/')
            and current['exe'].endswith('/node'))


def activity(before, after, minimum_seconds, maximum_seconds):
    if not (valid_process(before) and valid_process(after)
            and all(before[k] == after[k] for k in IDENTITY_KEYS)):
        raise ValueError('process identity or counters invalid')
    elapsed = after['monotonic'] - before['monotonic']
    ticks_per_second = os.sysconf('SC_CLK_TCK')
    if not (0 < elapsed <= maximum_seconds and elapsed >= minimum_seconds
            and type(ticks_per_second) is int and ticks_per_second > 0):
        raise ValueError('observation elapsed time or tick frequency invalid')
    deltas = {key: after[key] - before[key] for key in ('cpu_ticks', 'read_bytes', 'write_bytes')}
    if any(value < 0 for value in deltas.values()):
        raise ValueError('process counter regressed')
    cpu = deltas['cpu_ticks'] / ticks_per_second / elapsed
    if (not math.isfinite(cpu) or cpu > MAX_CPU_CORE_FRACTION
            or deltas['read_bytes'] > MAX_IO_BYTES or deltas['write_bytes'] > MAX_IO_BYTES):
        raise ValueError('process exceeds low background activity')
    return cpu, deltas


def validate_observation(observed):
    if not isinstance(observed, dict) or observed.get('status') != 'OBSERVED':
        raise ValueError('IDE observation status invalid')
    cpu, deltas = activity(observed['before'], observed['after'], 30, 60)
    recorded_cpu = observed.get('cpu_core_fraction')
    if (type(recorded_cpu) not in (int, float) or not math.isfinite(recorded_cpu)
            or not math.isclose(cpu, recorded_cpu, rel_tol=1e-9, abs_tol=1e-12)
            or type(observed.get('read_bytes_delta')) is not int
            or type(observed.get('write_bytes_delta')) is not int
            or deltas['read_bytes'] != observed['read_bytes_delta']
            or deltas['write_bytes'] != observed['write_bytes_delta']):
        raise ValueError('IDE observation summary differs from source counters')
    return observed['after']


def install(module, evidence_sha256, event):
    """Replace only the gate callback, retaining every unrelated heavy process."""
    raw = EVIDENCE.read_bytes()
    if hashlib.sha256(raw).hexdigest() != evidence_sha256:
        raise RuntimeError('IDE evidence SHA mismatch')
    try:
        pinned = validate_observation(json.loads(raw))
    except (KeyError, TypeError, ValueError) as exc:
        raise RuntimeError('IDE observation invalid') from exc
    original = module.other_heavy_processes

    def classified():
        found = original()
        if not any(row['pid'] == pinned['pid'] for row in found):
            return found
        try:
            before = read_process(pinned['pid'])
            parent_before = read_process(before['ppid'])
            if not identity_matches(pinned, before, ancestor_ids(), parent_before):
                return found
            time.sleep(1)
            after = read_process(pinned['pid'])
            parent_after = read_process(after['ppid'])
            if (not identity_matches(pinned, after, ancestor_ids(), parent_after)
                    or any(parent_before[key] != parent_after[key] for key in IDENTITY_KEYS)):
                return found
            cpu, deltas = activity(before, after, 0, 5)
            event(dict(event='RESIDENT_IDE_PROCESS_CLASSIFIED',
                       utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
                       identity={key: after[key] for key in IDENTITY_KEYS},
                       cpu_core_fraction=cpu,
                       read_bytes_delta=deltas['read_bytes'], write_bytes_delta=deltas['write_bytes'],
                       evidence_sha256=evidence_sha256,
                       reason='resident VSCode sibling with verified common own ancestor and low activity; not a scientific job'))
            return [row for row in found if row['pid'] != pinned['pid']]
        except (OSError, KeyError, TypeError, ValueError):
            return found

    module.other_heavy_processes = classified
