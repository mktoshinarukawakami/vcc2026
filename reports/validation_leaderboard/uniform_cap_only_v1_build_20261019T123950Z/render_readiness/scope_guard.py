#!/usr/bin/env python3
"""Verify this exact cgroup's effective approved limits before exec of sealed argv."""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from pathlib import Path
import time

MEMORY = 23 * 2**30
SWAP = 8 * 2**30


class GuardStop(RuntimeError):
    pass


def effective_limits(own: Path, base: Path):
    own, base = own.resolve(), base.resolve()
    if not own.is_relative_to(base):
        raise GuardStop('cgroup escapes cgroup filesystem')
    rows = []
    for p in (own, *own.parents):
        if not p.is_relative_to(base):
            break
        # The unified hierarchy root has no memory controller limit files.
        # It is not a memory-limited non-root cgroup; still inspect every
        # actual ancestor between this scope and the hierarchy root.
        if p == base:
            break
        row = {'cgroup': str(p)}
        for key in ('memory.max', 'memory.swap.max', 'memory.high'):
            f = p / key
            if not f.is_file():
                raise GuardStop(f'missing cgroup controller file {f}')
            value = f.read_text().strip()
            if value != 'max' and not value.isdigit():
                raise GuardStop(f'invalid cgroup limit {key}')
            row[key] = value
        rows.append(row)
    if not rows:
        raise GuardStop('guard must execute inside a non-root candidate cgroup')
    effective = {}
    for key in ('memory.max', 'memory.swap.max', 'memory.high'):
        values = [int(r[key]) for r in rows if r[key] != 'max']
        effective[key] = min(values) if values else 'max'
    return effective, rows


def require_approved_limits(effective):
    if effective.get('memory.max') != MEMORY or effective.get('memory.swap.max') != SWAP:
        raise GuardStop('STOP_RESOURCE_POLICY_REVIEW: effective limits do not equal approved 23G/8G')
    high = effective.get('memory.high')
    if high != 'max' and (not isinstance(high, int) or isinstance(high, bool) or high < MEMORY):
        raise GuardStop('STOP_RESOURCE_POLICY_REVIEW: unknown or tighter memory.high')


def main(args, executor=os.execv):
    receipt = {'status': 'STOP_BEFORE_EXEC', 'time_utc_epoch': time.time(), 'unit': args.unit,
               'render_exec_attempted': False}
    argv = None
    try:
        body = args.metadata.read_bytes()
        if hashlib.sha256(body).hexdigest() != args.metadata_sha256:
            raise GuardStop('sealed metadata SHA mismatch')
        meta = json.loads(body)
        argv = meta['render_argv']
        if not isinstance(argv, list) or not argv or not all(isinstance(x, str) for x in argv):
            raise GuardStop('invalid sealed render argv')
        if not Path(argv[0]).is_absolute() or '--fixed-m' not in argv:
            raise GuardStop('render argv must use absolute interpreter and fixed m')
        lines = Path('/proc/self/cgroup').read_text().splitlines()
        unified = [x.split('::', 1)[1] for x in lines if x.startswith('0::')]
        if len(unified) != 1:
            raise GuardStop('unified cgroup unknown')
        rel = Path(unified[0])
        if rel.name != args.unit:
            raise GuardStop('guard is outside the candidate scope')
        own = Path('/sys/fs/cgroup') / str(rel).lstrip('/')
        effective, rows = effective_limits(own, Path('/sys/fs/cgroup'))
        receipt.update(self_cgroup=str(own), effective=effective, ancestors=rows)
        require_approved_limits(effective)
        receipt['status'] = 'PASS_BEFORE_EXEC'
        receipt['render_exec_attempted'] = True
    except Exception as exc:
        receipt['failure'] = str(exc)
    with args.receipt.open('x') as f:
        json.dump(receipt, f, indent=2); f.write('\n')
    if receipt['status'] != 'PASS_BEFORE_EXEC':
        print(json.dumps({'status': receipt['status'], 'failure': receipt.get('failure')}), flush=True)
        return 12
    executor(argv[0], argv)
    return 0


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--metadata', required=True, type=Path)
    p.add_argument('--metadata-sha256', required=True)
    p.add_argument('--unit', required=True)
    p.add_argument('--receipt', required=True, type=Path)
    raise SystemExit(main(p.parse_args()))
