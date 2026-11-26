"""Attached, credential-free driver for the single authorized frozen candidate.

Compose pinned lifecycle safety and narrowly evidenced IDE classification;
the original scientific launch argv and prep watchdog are retained verbatim.
"""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import time

HERE = Path(__file__).resolve().parent
BUILD = HERE.parent
PINS = {
    'safety_v2/launch_v2.py': '08f231929cfbd78922be42e355833c391b275b40b9f3eddf6f3a830365765e11',
    'safety_v2/lifecycle_safety.py': '3ef36d1de74cfa1080344f580a83130e0bd397b88b333c5b649cd3b76f2d0e8c',
    'resume_20261020_01/ide_controlplane_v2.py': '31edaf0c3b54bd9a524dac0a4112d7d738bda75d8bac94ce749b10600fae706e',
}
EVIDENCE_SHA = '3a7bf400d33ee75057129ce6554111e9172fc83fff153428f60b1af3a8deb313'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def main():
    # Read only named nonsecret platform/thread values. Never enumerate or
    # inherit credentials, experimental model overrides or persistent login.
    if sys.argv[1:2] != ['--clean-env-child']:
        env = {'PATH': '/home/user/.local/bin:/usr/local/bin:/usr/bin:/bin',
               'XDG_RUNTIME_DIR': '/run/user/1000',
               'DBUS_SESSION_BUS_ADDRESS': 'unix:path=/run/user/1000/bus',
               'LANG': 'C.UTF-8', 'PYTHONDONTWRITEBYTECODE': '1',
               'PYTHONUNBUFFERED': '1'}
        for key in ('WSL_INTEROP', 'WSL_DISTRO_NAME', 'OMP_NUM_THREADS',
                    'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
            value = os.environ.get(key)
            if value is not None:
                env[key] = value
        os.execve('/usr/bin/python3', ['/usr/bin/python3', '-B', str(Path(__file__).resolve()),
                                      '--clean-env-child', *sys.argv[1:]], env)
    sys.argv.pop(1)
    for relative, expected in PINS.items():
        if sha(BUILD / relative) != expected:
            raise RuntimeError('operational source SHA mismatch: ' + relative)
    sys.path.insert(0, str(BUILD / 'safety_v2'))
    launch = load('uniform_cap_pinned_lifecycle_v2', BUILD / 'safety_v2/launch_v2.py')
    if sha(launch.safety.__file__) != PINS['safety_v2/lifecycle_safety.py']:
        raise RuntimeError('unexpected lifecycle import')
    classifier = load('uniform_cap_pinned_ide_v2', HERE / 'ide_controlplane_v2.py')
    args = launch.parse_args()
    start = time.monotonic()
    events = []
    def event(value):
        events.append(value)
        with event_path.open('a') as handle:
            handle.write(json.dumps(value, allow_nan=False) + '\n')
    event_path = HERE / (args.attempt_dir.name + '_classification_events.jsonl')
    with event_path.open('x') as handle:
        handle.write(json.dumps({'event': 'AUTHORIZED_CANDIDATE_DRIVER_START',
                                 'kind': args.kind, 'execute_requested': args.execute,
                                 'utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
                                 'driver_sha256': sha(__file__), 'source_pins': PINS,
                                 'process_namespace': os.readlink('/proc/self/ns/pid'),
                                 'authentication': 'NOT_PERFORMED', 'account': 'UNKNOWN',
                                 'quota': 'UNKNOWN', 'submit_count': 0, 'upload_count': 0}) + '\n')
    if args.kind == 'render':
        module = launch.load_original_render()
        classifier.install(module, EVIDENCE_SHA, event)
        execute = launch.run_render
    else:
        module = launch.load_original_prep()
        original_loader = module.load_power_helper
        def load_classified_power():
            power = original_loader()
            classifier.install(power, EVIDENCE_SHA, event)
            return power
        module.load_power_helper = load_classified_power
        execute = launch.run_prep
    rc = 1
    try:
        rc = execute(args, module=module)
        return rc
    finally:
        binding = {'driver_sha256': sha(__file__), 'source_pins': PINS,
                   'classification_evidence_sha256': EVIDENCE_SHA,
                   'classification_events': events, 'underlying_returncode': rc,
                   'kind': args.kind, 'execute_requested': args.execute,
                   'wall_s': time.monotonic() - start, 'credential_reads': 0,
                   'submit_count': 0, 'upload_count': 0, 'safe_mutations': 0,
                   'plan_changes': 0, 'scientific_threshold_changes': 0,
                   'watchdog_threshold_changes': 0, 'resource_limit_changes': 0,
                   'build_waste_risk': 'OPERATOR_ACCEPTED_RISK',
                   'account': 'UNKNOWN', 'quota': 'UNKNOWN'}
        if args.attempt_dir.is_dir():
            with (args.attempt_dir / 'EXECUTION_BINDING.json').open('x') as handle:
                json.dump(binding, handle, indent=2, allow_nan=False); handle.write('\n')


if __name__ == '__main__':
    raise SystemExit(main())
