"""Narrow, evidence-bound classification of one resident VS Code process.

No credential, environment or command-line reads. No blanket node exemption.
The scientific-job limit and original RSS threshold remain unchanged.
"""
from pathlib import Path
import hashlib
import json
import os
import time

HERE = Path(__file__).resolve().parent
EVIDENCE = HERE / 'IDE_IDLE_OBSERVATION.json'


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


def identity_matches(evidence, current, ancestors, parent):
    keys = ('pid', 'ppid', 'uid', 'exe', 'start_ticks')
    return (all(current[k] == evidence[k] for k in keys)
            and current['ppid'] in ancestors
            and parent['pid'] == current['ppid']
            and parent['uid'] == current['uid'] == os.getuid()
            and parent['exe'] == current['exe']
            and current['exe'].startswith('/home/user/.vscode-server/bin/')
            and current['exe'].endswith('/node'))


def install(module, evidence_sha256, event):
    """Patch one callback with exact identity and low-activity checks.

    This process is classified by verified IDE identity/ancestry. CPU <= half
    of one core and <=1MiB disk I/O are additional conservative checks.
    """
    raw = EVIDENCE.read_bytes()
    if hashlib.sha256(raw).hexdigest() != evidence_sha256:
        raise RuntimeError('IDE evidence SHA mismatch')
    observed = json.loads(raw)
    if not (observed['cpu_core_fraction'] <= .50
            and observed['read_bytes_delta'] <= 2**20
            and observed['write_bytes_delta'] <= 2**20):
        raise RuntimeError('IDE observation exceeds low background activity')
    pinned = observed['after']
    original = module.other_heavy_processes

    def classified():
        found = original()
        if not any(row['pid'] == pinned['pid'] for row in found):
            return found
        try:
            a = read_process(pinned['pid'])
            parent = read_process(a['ppid'])
            if not identity_matches(pinned, a, ancestor_ids(), parent):
                return found
            time.sleep(1)
            b = read_process(pinned['pid'])
            if not identity_matches(pinned, b, ancestor_ids(), parent):
                return found
            dt = b['monotonic'] - a['monotonic']
            cpu = (b['cpu_ticks'] - a['cpu_ticks']) / os.sysconf('SC_CLK_TCK') / dt
            if (cpu > .50 or b['read_bytes'] - a['read_bytes'] > 2**20
                    or b['write_bytes'] - a['write_bytes'] > 2**20):
                return found
            event(dict(event='RESIDENT_IDE_PROCESS_CLASSIFIED', utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
                       identity={k: b[k] for k in ('pid', 'ppid', 'uid', 'exe', 'start_ticks')},
                       cpu_core_fraction=cpu, evidence_sha256=evidence_sha256,
                       reason='resident VSCode sibling with verified common own ancestor and low activity; not a scientific job'))
            return [row for row in found if row['pid'] != pinned['pid']]
        except (OSError, KeyError, ValueError):
            return found

    module.other_heavy_processes = classified
