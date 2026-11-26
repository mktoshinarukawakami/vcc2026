"""Read PID/RSS/comm/cgroup only; never read cmdline, environ or credentials."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument('--output-new', type=Path, required=True)
args = p.parse_args()
rows, seen, denied = [], 0, 0
for directory in Path('/proc').iterdir():
    if not directory.name.isdigit():
        continue
    try:
        values = {}
        for line in (directory / 'status').read_text().splitlines():
            if line.startswith(('VmRSS:', 'VmSwap:', 'PPid:')):
                key, tail = line.split(':', 1)
                values[key] = int(tail.split()[0]) * (1 if key == 'PPid' else 1024)
        seen += 1
        if values.get('VmRSS', 0) > 2**30:
            rows.append({'pid': int(directory.name), 'ppid': values.get('PPid'),
                         'rss_bytes': values['VmRSS'], 'swap_bytes': values.get('VmSwap', 0),
                         'comm': (directory / 'comm').read_text().strip(),
                         'cgroup': (directory / 'cgroup').read_text().strip()})
    except PermissionError:
        denied += 1
    except (OSError, ProcessLookupError):
        pass
body = {'utc': datetime.now(timezone.utc).isoformat(), 'pid': os.getpid(), 'uid': os.getuid(),
        'pid_namespace_inode': Path('/proc/self/ns/pid').stat().st_ino,
        'mount_namespace_inode': Path('/proc/self/ns/mnt').stat().st_ino,
        'readable_processes': seen, 'permission_denied_processes': denied,
        'rss_gt_1gib': rows, 'cmdline_or_environment_read': False,
        'processes_stopped': 0, 'model_render_started': False}
with args.output_new.open('x') as output:
    json.dump(body, output, indent=2)
    output.write('\n')
print(json.dumps(body))
