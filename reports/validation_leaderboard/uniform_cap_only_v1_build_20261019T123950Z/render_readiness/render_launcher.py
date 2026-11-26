#!/usr/bin/env python3
"""Candidate-only approved render launcher. Default mode never launches or changes power.

No credential/environment inspection, login, network, production edit, or prep.
The temporary_ac_sleep helper is also usable by an approved prep parent process.
"""
from __future__ import annotations

import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import time
import uuid

HERE = Path(__file__).resolve().parent
REPORT = HERE.parent
MAIN = Path('/home/user/vcc')
WORKTREE = MAIN / 'worktrees/uniform-cap-only-v1'
PLAN = MAIN / 'reports/validation_leaderboard/uniform_cap_only_v1_plan.yaml'
PLAN_SHA = '68a2aa03fdda876785e36e3e66ce6c9093ed232c795279f00284e272cfa0f162'
HEAD = '5b780a8ce50bda5f1c1053a88082d9d73ce1b00c'
CANDIDATE = 'uniform-cap-only-v1'
GIB = 2**30
POWERCFG = '/mnt/c/Windows/System32/powercfg.exe'
POWERSHELL = '/mnt/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe'


class Stop(RuntimeError):
    pass


class StopRequested(Stop):
    def __init__(self, signum):
        super().__init__(f'operator signal {signum}')
        self.signum = signum


def require(condition, reason):
    if not condition:
        raise Stop(reason)


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(8 << 20), b''):
            h.update(block)
    return h.hexdigest()


def write_new(path, body):
    with Path(path).open('x') as f:
        json.dump(body, f, indent=2); f.write('\n')


def require_authorization(doc, required_actions=('candidate_render', 'temporary_ac_sleep_change_restore')):
    """Pure check; extra approved actions (e.g. prep) are allowed, never inferred."""
    require(isinstance(doc, dict), 'resource authorization missing')
    require(doc.get('schema') == 'uniform_cap_render_authorization/1', 'resource authorization schema')
    require(doc.get('candidate') == CANDIDATE and doc.get('plan_sha256') == PLAN_SHA,
            'authorization candidate/immutable plan mismatch')
    require(doc.get('explicit_user_approval') is True, 'STOP_PENDING_EXPLICIT_RESOURCE_APPROVAL')
    actions = doc.get('approved_actions')
    require(isinstance(actions, list) and all(isinstance(x, str) for x in actions)
            and set(required_actions).issubset(actions), 'required resource/power action not approved')
    require(isinstance(doc.get('approval_evidence'), str) and bool(doc['approval_evidence'].strip()),
            'human approval evidence reference missing')
    if 'candidate_render' in required_actions:
        require(doc.get('render') == {'MemoryMax': '23G', 'MemorySwapMax': '8G', 'OOMPolicy': 'continue'},
                'approved historical render envelope must be exactly 23G/8G/continue')
    p = doc.get('power')
    require(isinstance(p, dict) and p.get('ac_sleep_minutes') == 0
            and not isinstance(p.get('ac_sleep_minutes'), bool)
            and p.get('restore_original_ac_sleep') is True
            and p.get('dc_changes') is False and p.get('lid_changes') is False,
            'temporary AC-only sleep change/restore not explicitly approved')


def load_authorization(path):
    require(Path(path).is_file() and not Path(path).is_symlink(), 'authorization must be an explicit regular file')
    require(Path(path).stat().st_mode & 0o222 == 0, 'authorization record must be immutable/read-only')
    body = json.loads(Path(path).read_text())
    require_authorization(body)
    return body


def ac_online():
    paths = sorted(Path('/sys/class/power_supply').glob('AC*/online'))
    require(len(paths) == 1, 'AC sensor missing or ambiguous')
    value = paths[0].read_text().strip()
    require(value in {'0', '1'}, 'AC sensor value UNKNOWN')
    return int(value)


class WindowsPower:
    """Only AC STANDBYIDLE is writable; DC/lid/hibernate are observed only."""
    @staticmethod
    def _run(argv):
        p = subprocess.run(argv, capture_output=True, timeout=15, cwd='/mnt/c')
        require(p.returncode == 0, f'power/readiness command failed rc={p.returncode}: {Path(argv[0]).name}')
        return p.stdout.decode('cp932', errors='replace')

    def active_guid(self):
        text = self._run([POWERCFG, '/getactivescheme'])
        ids = re.findall(r'[0-9a-fA-F]{8}(?:-[0-9a-fA-F]{4}){3}-[0-9a-fA-F]{12}', text)
        require(len(set(ids)) == 1, 'active power scheme UNKNOWN')
        return ids[0].lower()

    def query_setting(self, guid, subgroup, setting):
        text = self._run([POWERCFG, '/qh', guid, subgroup, setting])
        values = {}
        for kind in ('AC', 'DC'):
            matches = re.findall(rf'(?im)^.*\b{kind}\b.*?\b(0x[0-9a-f]{{8}})\s*$', text)
            require(len(matches) == 1, f'{setting} {kind} index UNKNOWN')
            values[kind] = int(matches[0], 16)
        return values

    def snapshot(self, guid=None):
        active = self.active_guid()
        guid = guid or active
        sleep = self.query_setting(guid, 'SUB_SLEEP', 'STANDBYIDLE')
        hibernate = self.query_setting(guid, 'SUB_SLEEP', 'HIBERNATEIDLE')
        lid = self.query_setting(guid, 'SUB_BUTTONS', 'LIDACTION')
        require(self.active_guid() == active, 'power scheme changed during snapshot')
        return {'scheme_guid': guid, 'active_guid': active,
                'sleep_ac_seconds': sleep['AC'], 'sleep_dc_seconds': sleep['DC'],
                'hibernate_ac_seconds': hibernate['AC'], 'hibernate_dc_seconds': hibernate['DC'],
                'lid_ac': lid['AC'], 'lid_dc': lid['DC']}

    def set_ac_sleep(self, guid, seconds):
        require(re.fullmatch(r'[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}', guid) is not None,
                'invalid captured power scheme GUID')
        require(isinstance(seconds, int) and not isinstance(seconds, bool) and 0 <= seconds <= 0xffffffff,
                'invalid original AC sleep index')
        self._run([POWERCFG, '/setacvalueindex', guid, 'SUB_SLEEP', 'STANDBYIDLE', str(seconds)])
        # Apply only if this remains the active scheme. Never switch a user's changed scheme.
        if self.active_guid() == guid:
            self._run([POWERCFG, '/setactive', guid])

    def restore_snapshot(self, original):
        self.set_ac_sleep(original['scheme_guid'], original['sleep_ac_seconds'])
        restored = self.snapshot(original['scheme_guid'])
        for key in ('sleep_ac_seconds', 'sleep_dc_seconds', 'hibernate_ac_seconds',
                    'hibernate_dc_seconds', 'lid_ac', 'lid_dc', 'scheme_guid'):
            require(restored[key] == original[key], f'power restoration mismatch: {key}')
        return restored


@contextmanager
def temporary_ac_sleep(power, authorization, event_sink):
    """Approved AC180s->0, with exact captured restoration on exceptions/signals.

    Prep may reuse this helper after its own prep-action/resource authorization.
    event_sink must persist the original snapshot before mutation. It receives
    only whitelisted power values, never credentials or process environments.
    """
    require_authorization(authorization, required_actions=('temporary_ac_sleep_change_restore',))
    original = power.snapshot()
    require(original['sleep_ac_seconds'] == 180, 'captured AC sleep differs from approved original 180 seconds')
    require(original['scheme_guid'] == original['active_guid'], 'original scheme is not active')
    require(original['lid_ac'] == 0 and original['hibernate_ac_seconds'] == 0,
            'lid/hibernate preflight failed; no automatic change allowed')
    event_sink({'event': 'POWER_ORIGINAL_BEFORE_MUTATION', 'utc': now(), 'snapshot': original})
    state = {'cleanup': False, 'deferred_signals': []}
    previous = {s: signal.getsignal(s) for s in (signal.SIGINT, signal.SIGTERM)}

    def stop_handler(signum, frame):
        if state['cleanup']:
            state['deferred_signals'].append(signum)
        else:
            raise StopRequested(signum)

    for s in previous:
        signal.signal(s, stop_handler)
    dirty = False
    try:
        dirty = True  # Set before the first mutating command; partial command failure still restores.
        power.set_ac_sleep(original['scheme_guid'], 0)
        current = power.snapshot(original['scheme_guid'])
        require(current['active_guid'] == original['scheme_guid'] and current['sleep_ac_seconds'] == 0,
                'temporary sleep=never not effective on captured scheme')
        for k in ('sleep_dc_seconds', 'hibernate_ac_seconds', 'hibernate_dc_seconds', 'lid_ac', 'lid_dc'):
            require(current[k] == original[k], f'non-AC-sleep setting changed: {k}')
        event_sink({'event': 'POWER_TEMPORARY_SLEEP_0_VERIFIED', 'utc': now(), 'snapshot': current})
        yield current
    finally:
        state['cleanup'] = True
        try:
            if dirty:
                try:
                    restored = power.restore_snapshot(original)
                    event_sink({'event': 'POWER_RESTORED_VERIFIED', 'utc': now(), 'snapshot': restored,
                                'deferred_signals': state['deferred_signals']})
                except BaseException as exc:
                    event_sink({'event': 'POWER_RESTORE_FAILED', 'utc': now(), 'failure': str(exc),
                                'captured_snapshot': original,
                                'manual_restore_argv': [POWERCFG, '/setacvalueindex', original['scheme_guid'],
                                                        'SUB_SLEEP', 'STANDBYIDLE', str(original['sleep_ac_seconds'])]})
                    raise
        finally:
            for s, handler in previous.items():
                signal.signal(s, handler)


def reboot_state():
    command = "$ErrorActionPreference='Stop'; [ordered]@{cbc_reboot_pending=(Test-Path 'Registry::HKEY_LOCAL_MACHINE\\SOFTWARE\\Microsoft\\Windows\\CurrentVersion\\Component Based Servicing\\RebootPending');wu_reboot_required=(Test-Path 'Registry::HKEY_LOCAL_MACHINE\\SOFTWARE\\Microsoft\\Windows\\CurrentVersion\\WindowsUpdate\\Auto Update\\RebootRequired')} | ConvertTo-Json -Compress"
    p = subprocess.run([POWERSHELL, '-NoProfile', '-NonInteractive', '-Command', command],
                       capture_output=True, timeout=15, cwd='/mnt/c')
    require(p.returncode == 0, 'Windows reboot readiness UNKNOWN')
    body = json.loads(p.stdout.decode('utf-8-sig').strip())
    require(body.get('cbc_reboot_pending') is False and body.get('wu_reboot_required') is False,
            'reboot pending or unknown')
    return body


def process_rss(pid):
    values = {}
    for line in (Path('/proc') / str(pid) / 'status').read_text().splitlines():
        if ':' in line:
            key, value = line.split(':', 1)
            if key in {'PPid', 'VmRSS', 'VmSwap'}:
                values[key] = int(value.split()[0]) * (1024 if key != 'PPid' else 1)
    return values


def other_heavy_processes():
    exempt, pid = set(), os.getpid()
    while pid > 0 and pid not in exempt:
        exempt.add(pid)
        pid = process_rss(pid).get('PPid', 0)
    found = []
    for p in Path('/proc').iterdir():
        if not p.name.isdigit() or int(p.name) in exempt:
            continue
        try:
            values = process_rss(int(p.name))
        except (FileNotFoundError, ProcessLookupError):
            continue
        if values.get('VmRSS', 0) > GIB:
            found.append({'pid': int(p.name), 'rss_bytes': values['VmRSS']})
    return found


def verify_inputs():
    require(sha(PLAN) == PLAN_SHA and PLAN.stat().st_mode & 0o222 == 0, 'frozen plan SHA/mode mismatch')
    # Read the sealed YAML's metadata SHA with an anchored scalar match; no optional YAML dependency.
    text = PLAN.read_text()
    match = re.findall(r'^input_metadata_sha256: ([a-f0-9]{64})$', text, re.M)
    require(len(match) == 1, 'plan input metadata SHA field invalid')
    meta_path = REPORT / 'CANDIDATE_METADATA.json'
    require(sha(meta_path) == match[0], 'sealed candidate metadata SHA mismatch')
    meta = json.loads(meta_path.read_text())
    require(meta['candidate'] == CANDIDATE and meta['head'] == HEAD and meta['worktree'] == str(WORKTREE),
            'candidate metadata identity mismatch')
    require(meta['frozen_legacy_m'] == {'A': 1.54, 'B': 1.595, 'C': 1.6607}
            and meta['seed_policy'] == 'legacy_toki315_v0' and meta['global_seed'] == 111101,
            'legacy m/seed mismatch')
    for kind in ('input_hash_audit', 'coordinate_audit'):
        f = Path(meta[kind + '_path'])
        require(sha(f) == meta[kind + '_sha256'], f'{kind} receipt SHA mismatch')
        require(json.loads(f.read_text()).get('status') == 'PASS', f'{kind} receipt not PASS')
    for name, expected in meta['code_sha256'].items():
        require(sha(WORKTREE / name) == expected, f'code/config SHA mismatch: {name}')
    for k in ('spec', 'rows', 'artifacts'):
        path = Path(meta[k + '_path'])
        require(sha(path) == meta[k + '_file_sha256'] and path.stat().st_mode & 0o222 == 0,
                f'frozen {k} metadata SHA/mode mismatch')
    spec = json.loads(Path(meta['spec_path']).read_text())
    art = json.loads(Path(meta['artifacts_path']).read_text())
    require(art == meta['render_inputs'], 'art.json differs from sealed inputs')
    require([c['context_id'] for c in spec['contexts']] == list('ABC'), 'validation ABC required')
    checked = []
    for c in 'ABC':
        for kind in ('d_cpm', 'd_pb'):
            path = art[c][kind]
            require(sha(path) == art[c][kind + '_sha256'], f'{c} {kind} current SHA mismatch')
            checked.append(path)
    for c in spec['contexts']:
        require(sha(c['control_file']) == c['control_sha256'], f'{c["context_id"]} control SHA mismatch')
        checked.append(c['control_file'])
    for ref in meta['input_leaf_references']:
        link = Path(ref['path'])
        require(link.is_symlink() and link.resolve() == Path(ref['source']).resolve(), 'input leaf reference changed')
        require(sha(ref['source']) == ref['source_sha256'], 'extra input reference SHA changed')
        checked.append(ref['source'])
    require(subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=WORKTREE, text=True).strip() == HEAD,
            'worktree HEAD changed')
    for args in (['git', 'diff', '--name-only'], ['git', 'diff', '--cached', '--name-only']):
        require(not subprocess.check_output(args, cwd=WORKTREE, text=True).strip(), 'unrelated tracked change')
    run = Path(meta['run_dir'])
    allowed = {'validation_spec.json', 'rows.json', 'art.json', 'prep_tmp'}
    require({p.name for p in run.iterdir()} == allowed, 'old/unexpected render output exists; do not mix or resume')
    require(not list(Path(meta['private_cache']).iterdir()) and not list(Path(meta['private_prep_tmp']).iterdir()),
            'private cache/prep tmp not empty')
    for key in ('run_dir', 'private_cache', 'private_prep_tmp'):
        p = Path(meta[key])
        require(p.resolve() == p and p.is_relative_to(WORKTREE), 'private output/cache alias')
    return meta, {'metadata_sha256': match[0], 'freshly_rehashed_input_paths': checked,
                  'code_sha_count': len(meta['code_sha256']), 'plan_sha256': PLAN_SHA}


def preflight(meta, power):
    snap = power.snapshot()
    require(ac_online() == 1, 'AC offline; rendering prohibited')
    require(snap['sleep_ac_seconds'] == 0 and snap['lid_ac'] == 0 and snap['hibernate_ac_seconds'] == 0,
            'AC sleep/lid/hibernate preflight failed')
    reboot = reboot_state()
    heavy = other_heavy_processes()
    require(not heavy, 'another process exceeds 1GiB RSS; heavy serialization gate')
    free = shutil.disk_usage(meta['run_dir']).free
    require(free >= 80 * GIB, 'disk free below 80GiB')
    return {'status': 'PASS', 'utc': now(), 'power': snap, 'ac_online': 1,
            'reboot': reboot, 'other_heavy_processes': heavy, 'disk_free_bytes': free}


def require_owned_unit(unit):
    require(re.fullmatch(r'uniform-cap-only-v1-render-[a-z0-9-]+\.scope', unit) is not None,
            'refusing to stop a noncandidate unit')


def stop_owned_scope(unit):
    require_owned_unit(unit)
    p = subprocess.run(['systemctl', '--user', 'stop', unit], capture_output=True, text=True, timeout=30)
    return {'unit': unit, 'stop_returncode': p.returncode, 'utc': now()}


def owned_unit_state(unit):
    require_owned_unit(unit)
    p = subprocess.run(['systemctl', '--user', 'show', unit, '--no-pager',
                        '--property=LoadState', '--property=ActiveState', '--property=ControlGroup'],
                       capture_output=True, text=True, timeout=15)
    state = dict(line.split('=', 1) for line in p.stdout.splitlines() if '=' in line)
    require(set(state) == {'LoadState', 'ActiveState', 'ControlGroup'}, 'owned scope state UNKNOWN')
    state['query_returncode'] = p.returncode
    return state


def require_owned_scope_empty(unit, state):
    require_owned_unit(unit)
    if state['LoadState'] == 'not-found':
        require(state['ActiveState'] == 'inactive' and state['ControlGroup'] == '',
                'collected candidate scope state inconsistent')
        return
    require(state['query_returncode'] == 0 and state['LoadState'] == 'loaded'
            and state['ActiveState'] == 'inactive', 'candidate scope is not verified inactive')
    if state['ControlGroup']:
        cg = Path('/sys/fs/cgroup') / state['ControlGroup'].lstrip('/')
        require(cg.is_relative_to('/sys/fs/cgroup') and cg.name == unit, 'unexpected owned scope cgroup path')
        if cg.exists():
            for process_file in cg.rglob('cgroup.procs'):
                require(not process_file.read_text().strip(), 'candidate cgroup still contains processes')


def stop_child_before_restore(unit, proc, receipt):
    """Stop only the owned scope before leaving the temporary-power context.

    Block repeat SIGINT/SIGTERM during scope stop, then deliver any pending
    signal through the context's handler so its finally still restores power.
    A Popen interruption before assignment also stops the already chosen unit.
    """
    if unit is None:
        return
    old_mask = signal.pthread_sigmask(signal.SIG_BLOCK, {signal.SIGINT, signal.SIGTERM})
    try:
        before = owned_unit_state(unit)
        receipt['scope_state_before_cleanup'] = before
        # An exited systemd-run client is not proof that its scope is empty.
        # Always inspect the actual named unit, and stop any still-loaded unit.
        if before['LoadState'] == 'not-found':
            require_owned_scope_empty(unit, before)
            receipt['scope_stop'] = {'unit': unit, 'stop_returncode': 0,
                                     'status': 'COLLECTED_SCOPE_ABSENCE_VERIFIED'}
        else:
            receipt['scope_stop'] = stop_owned_scope(unit)
            require(receipt['scope_stop']['stop_returncode'] == 0,
                    'candidate scope stop command failed; manual review required')
            after = owned_unit_state(unit)
            require_owned_scope_empty(unit, after)
            receipt['scope_state_after_cleanup'] = after
        if proc is not None and proc.poll() is None:
            try:
                proc.wait(timeout=30)
            except subprocess.TimeoutExpired:
                receipt['scope_stop']['driver_wait'] = 'TIMEOUT_SCOPE_STOP_NOT_VERIFIED'
                raise Stop('candidate scope stop could not be verified; manual review required')
    finally:
        signal.pthread_sigmask(signal.SIG_SETMASK, old_mask)


def sample_scope(guard_path):
    if not guard_path.exists():
        return None
    guard = json.loads(guard_path.read_text())
    if guard['status'] != 'PASS_BEFORE_EXEC':
        return {'guard_status': guard['status']}
    cg = Path(guard['self_cgroup'])
    require(cg.is_relative_to('/sys/fs/cgroup'), 'unexpected cgroup sample path')
    row = {'utc': now(), 'cgroup': str(cg)}
    for key in ('memory.current', 'memory.peak', 'memory.swap.current', 'memory.swap.peak'):
        p = cg / key
        try:
            value = p.read_text().strip()
            row[key] = int(value) if value.isdigit() else 'UNKNOWN'
        except FileNotFoundError:
            row[key] = 'UNKNOWN'
    rss, swap = 0, 0
    try:
        for pid in (cg / 'cgroup.procs').read_text().split():
            try:
                p = process_rss(int(pid))
                rss += p.get('VmRSS', 0); swap += p.get('VmSwap', 0)
            except (FileNotFoundError, ProcessLookupError):
                continue
        row.update(sampled_process_rss_sum_bytes=rss, sampled_process_swap_sum_bytes=swap)
    except FileNotFoundError:
        pass
    return row


def main(args):
    attempt = args.attempt_dir.absolute()
    require(attempt.is_relative_to(HERE) and attempt.parent.resolve() == HERE, 'attempt must be a new direct child of render_readiness')
    attempt.mkdir(exist_ok=False)
    events = attempt / 'events.jsonl'
    receipt = {'status': 'STOP_BEFORE_RENDER', 'started_utc': now(), 'render_exec_attempted': False,
               'submit': 0, 'upload': 0, 'credential_reads': 0, 'network_requests': 0,
               'safe_mutations': 0, 'execute_requested': args.execute}
    started = time.monotonic()
    def event(body):
        with events.open('a') as f:
            f.write(json.dumps(body) + '\n')
    unit, proc = None, None
    try:
        authorization = load_authorization(args.authorization)
        receipt['authorization'] = {'path': str(args.authorization), 'sha256': sha(args.authorization)}
        meta, audit = verify_inputs()
        receipt['current_input_audit'] = audit
        receipt['launcher_sha256'] = sha(__file__)
        receipt['guard_sha256'] = sha(HERE / 'scope_guard.py')
        if not args.execute:
            receipt['status'] = 'CHECK_ONLY_NO_SCOPE_OR_POWER_CHANGE'
        else:
            power = WindowsPower()
            # Required before changing power, then checked again after all Windows power queries.
            require(ac_online() == 1, 'AC offline; no power mutation or render allowed')
            reboot_state()
            require(not other_heavy_processes(), 'another process exceeds 1GiB RSS')
            require(shutil.disk_usage(meta['run_dir']).free >= 80 * GIB, 'disk free below 80GiB')
            with temporary_ac_sleep(power, authorization, event):
                receipt['preflight'] = preflight(meta, power)
                unit = 'uniform-cap-only-v1-render-' + datetime.now(timezone.utc).strftime('%Y%m%dt%H%M%S').lower() + '-' + uuid.uuid4().hex[:8] + '.scope'
                guard_path = attempt / 'SAME_SCOPE_GUARD.json'
                command = ['systemd-run', '--user', '--scope', '--quiet', '--unit', unit,
                           '-p', 'MemoryMax=23G', '-p', 'MemorySwapMax=8G', '-p', 'OOMPolicy=continue', '--',
                           sys.executable, str(HERE / 'scope_guard.py'), '--metadata', str(REPORT / 'CANDIDATE_METADATA.json'),
                           '--metadata-sha256', audit['metadata_sha256'], '--unit', unit, '--receipt', str(guard_path)]
                receipt['unit'] = unit
                receipt['scope_command'] = command
                event({'event': 'CANDIDATE_SCOPE_START', 'utc': now(), 'unit': unit})
                offline_since = None
                peaks = {}
                child_start = time.monotonic()
                try:
                    with (attempt / 'render.stdout_stderr.log').open('xb') as output:
                        proc = subprocess.Popen(command, cwd=WORKTREE, stdout=output, stderr=subprocess.STDOUT,
                                                start_new_session=True)
                        while proc.poll() is None:
                            current = time.monotonic()
                            ac = ac_online()
                            if ac == 0:
                                offline_since = current if offline_since is None else offline_since
                                if current - offline_since > 60:
                                    raise Stop('AC offline >60 seconds; stopping only this candidate scope')
                            else:
                                offline_since = None
                            sample = sample_scope(guard_path)
                            if sample:
                                event({'event': 'RESOURCE_SAMPLE', 'sample': sample})
                                for key, value in sample.items():
                                    if isinstance(value, int) and not isinstance(value, bool):
                                        peaks[key] = max(peaks.get(key, 0), value)
                            time.sleep(5)
                    receipt['render_returncode'] = proc.returncode
                    receipt['render_wall_s'] = time.monotonic() - child_start
                    receipt['resource_sample_peaks'] = peaks
                    require(guard_path.is_file(), 'same-scope guard evidence missing')
                    guard = json.loads(guard_path.read_text())
                    receipt['same_scope_guard'] = guard
                    receipt['render_exec_attempted'] = guard.get('render_exec_attempted', False)
                    require(guard['status'] == 'PASS_BEFORE_EXEC', 'same-scope resource guard stopped before exec')
                    require(proc.returncode == 0, 'render process failed; preserve partial output')
                    receipt['status'] = 'RENDER_PROCESS_EXITED_0_PENDING_OUTPUT_AUDIT'
                finally:
                    stop_child_before_restore(unit, proc, receipt)
    except BaseException as exc:
        receipt['status'] = 'STOP_RENDER_REVIEW'
        receipt['failure_type'] = type(exc).__name__
        receipt['failure'] = str(exc)
        if unit is not None and proc is not None:
            receipt['render_returncode_observed'] = proc.poll()
    finally:
        if unit is not None:
            try:
                journal = subprocess.run(['journalctl', '--user', '-u', unit, '--no-pager', '-o', 'cat'],
                                         capture_output=True, text=True, timeout=15)
                (attempt / 'scope_journal.log').write_text(journal.stdout + journal.stderr)
                receipt['journal_returncode'] = journal.returncode
                receipt['journal_memory_summary'] = [line for line in journal.stdout.splitlines()
                                                     if 'Consumed ' in line or 'memory peak' in line]
            except BaseException as exc:
                receipt['journal_status'] = 'UNKNOWN: ' + type(exc).__name__
        receipt['finished_utc'] = now()
        receipt['launcher_wall_s'] = time.monotonic() - started
        receipt['resource_labels'] = 'cgroup memory.peak is charged memory, not RSS; process RSS/swap sums are sampled lower bounds; journal summaries preserved verbatim'
        write_new(attempt / 'RENDER_RECEIPT.json', receipt)
    print(json.dumps({'status': receipt['status'], 'failure': receipt.get('failure'), 'attempt_dir': str(attempt)}))
    return 0 if receipt['status'] in {'CHECK_ONLY_NO_SCOPE_OR_POWER_CHANGE', 'RENDER_PROCESS_EXITED_0_PENDING_OUTPUT_AUDIT'} else 1


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--authorization', required=True, type=Path)
    p.add_argument('--attempt-dir', required=True, type=Path)
    p.add_argument('--execute', action='store_true', help='requires explicit per-candidate resource and temporary-power authorization')
    raise SystemExit(main(p.parse_args()))
