"""Start the already-authorized unchanged candidate after transient resources cleared.

This is a preflight restart, not a model retry: attempt01 never executed the
renderer, created a scope, or changed power. It never reads credentials.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess

BASE = Path(__file__).resolve().parent.parent
HERE = BASE / 'render_readiness'


def main(execute=False):
    stable = json.loads((BASE / 'OTHER_HEAVY_STABILITY_02.json').read_text())
    assert stable['status'] == 'PASS' and len(stable['samples']) == 7
    assert all(not row['rss_gt_1gib'] for row in stable['samples'])
    previous = json.loads((HERE / 'attempt_real_01/RENDER_RECEIPT.json').read_text())
    assert previous['render_exec_attempted'] is False and 'unit' not in previous
    source_hashes = {
        'render_launcher.py': 'e86b39584bb55f6c8e11b7aeb5e4f0d27b4df596bdca8130121ada2df1617003',
        'scope_guard.py': '02bd66d2aa6a1790aadb3c61fd00a4acff4b6d0b980add4a91ce2923ecac58b9',
    }
    for name, expected in source_hashes.items():
        assert hashlib.sha256((HERE / name).read_bytes()).hexdigest() == expected
    authorization = BASE / 'RESOURCE_AUTHORIZATION.json'
    assert hashlib.sha256(authorization.read_bytes()).hexdigest() == '08aeeb87da6b417fde0d5af126de6081dbbf3761866b438be91ddea1ed721183'
    assert json.loads(authorization.read_text())['explicit_user_approval'] is True
    attempt = HERE / 'attempt_real_02'
    output = HERE / 'attempt_real_02.launcher.log'
    record = HERE / 'DETACHED_LAUNCH_02.json'
    assert not attempt.exists() and not output.exists() and not record.exists()
    if not execute:
        print('CHECK_ONLY: unchanged approved candidate; no process started.')
        return
    # Whitelist only non-secret platform/thread variables, never read an
    # arbitrary environment, token value, saved login, or credential file.
    keys = ['WSL_INTEROP', 'WSL_DISTRO_NAME', 'OMP_NUM_THREADS',
            'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS']
    environment = {key: os.environ[key] for key in keys if key in os.environ}
    environment.update(PATH='/home/user/.local/bin:/usr/local/bin:/usr/bin:/bin',
                       XDG_RUNTIME_DIR='/run/user/1000',
                       DBUS_SESSION_BUS_ADDRESS='unix:path=/run/user/1000/bus',
                       LANG='C.UTF-8', PYTHONDONTWRITEBYTECODE='1', PYTHONUNBUFFERED='1')
    argv = ['/usr/bin/time', '-v', '-o', str(HERE / 'attempt_real_02.parent_time.resources'),
            '/usr/bin/python3', str(HERE / 'render_launcher.py'),
            '--authorization', str(authorization), '--attempt-dir', str(attempt), '--execute']
    with output.open('xb') as log:
        process = subprocess.Popen(argv, cwd='/home/user/vcc', env=environment,
                                   stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                                   start_new_session=True)
    body = {'utc': datetime.now(timezone.utc).isoformat(), 'launcher_driver_pid': process.pid,
            'argv': argv, 'attempt_dir': str(attempt), 'launcher_log': str(output),
            'source_sha256': source_hashes, 'explicit_nonsecret_environment': environment,
            'resume_reason': 'Prior preflight stopped before model/power/scope; transient other process cleared; seven60-second observations all0. Same candidate/plan/inputs/m/seeds/resource gates.',
            'submit': 0, 'upload': 0, 'safe_mutations': 0,
            'actual_model_exec_status': 'PENDING_SAME_SCOPE_GUARD_AND_FRESH_PREFLIGHT'}
    with record.open('x') as file:
        json.dump(body, file, indent=2)
        file.write('\n')
    with (BASE / 'WORK_LOG.jsonl').open('a') as file:
        file.write(json.dumps({'utc': body['utc'], 'action': 'Authorized same-candidate preflight restart after resource stability observation',
                               'pid': process.pid, 'attempt': str(attempt), 'submit': 0,
                               'upload': 0, 'safe_mutations': 0}) + '\n')
    print(json.dumps({'pid': process.pid, 'attempt': str(attempt),
                      'status': 'LAUNCHER_STARTED_PENDING_PREFLIGHT'}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--execute', action='store_true')
    main(parser.parse_args().execute)
