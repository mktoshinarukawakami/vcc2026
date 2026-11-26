"""Print only numeric cgroup resource limits. No memory allocation benchmark."""
import json
import resource
from pathlib import Path

entry = next(line for line in Path('/proc/self/cgroup').read_text().splitlines()
             if line.startswith('0::'))
relative = entry.split('::', 1)[1]
base = Path('/sys/fs/cgroup')
own = base / relative.lstrip('/')
assert own.is_relative_to(base)
observed = []
for directory in (own, *own.parents):
    if not directory.is_relative_to(base):
        break
    limits = {}
    for key in ('memory.max', 'memory.swap.max', 'memory.high'):
        name = directory / key
        limits[key] = name.read_text().strip() if name.exists() else 'ABSENT'
    observed.append({'cgroup': str(directory), **limits})

effective = {}
for key in ('memory.max', 'memory.swap.max'):
    finite = [int(row[key]) for row in observed if row[key].isdigit()]
    effective[key] = min(finite) if finite else 'max'
print(json.dumps({'purpose': 'LOW_MEMORY_SCOPE_OBSERVATION_ONLY',
                  'self_cgroup': relative, 'ancestors': observed,
                  'effective': effective,
                  'maxrss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  'render_or_prep_executed': False}))
