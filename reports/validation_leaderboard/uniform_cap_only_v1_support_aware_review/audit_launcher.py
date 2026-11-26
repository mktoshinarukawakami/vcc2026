"""Manifest-bound support-aware review; unchanged6G/2G audit lifecycle."""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import uuid

HERE = Path(__file__).resolve().parent
BUILD = HERE.parent / 'uniform_cap_only_v1_build_20261019T123950Z'
RUNNER = BUILD / 'audit_execution_v1/run_audit.py'
RUNNER_SHA = '509606612144e354339fbfaa247882003a6e8ad60bd8d478df65b9876def3d21'
AUDITOR = HERE / 'support_aware_audit.py'
MANIFEST = HERE / 'SOURCE_MANIFEST.json'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def require(test, reason):
    if not test:
        raise RuntimeError(reason)


def verify(digest):
    require(len(digest) == 64 and sha(MANIFEST) == digest and MANIFEST.stat().st_mode & 0o222 == 0,
            'IMMUTABLE_REVIEW_SOURCE_MANIFEST_REQUIRED')
    body = json.loads(MANIFEST.read_text())
    require(body['schema'] == 'uniform_cap_support_aware_source_manifest/1', 'WRONG_MANIFEST_SCHEMA')
    for path, expected in body['sources'].items():
        require(sha(path) == expected, 'REVIEW_SOURCE_BYTES_CHANGED:' + path)
    require(str(Path(__file__).resolve()) in body['sources'] and str(AUDITOR) in body['sources']
            and body['sources'].get(str(RUNNER)) == RUNNER_SHA, 'REVIEW_SOURCE_SET_INCOMPLETE')
    require(sha(RUNNER) == RUNNER_SHA, 'FROZEN_AUDIT_RUNNER_CHANGED')
    return body


class ScopeProxy:
    def __init__(self, original, digest, events):
        self.original, self.digest, self.events = original, digest, events
    def __getattr__(self, name):
        return getattr(self.original, name)
    def Popen(self, command, *args, **kwargs):
        require(command[:3] == ['systemd-run', '--user', '--scope'], 'EXACT_SYSTEMD_AUDIT_SCOPE_REQUIRED')
        split = command.index('--')
        tail = command[split+1:]
        require(len(tail) == 7 and tail[:4] == ['/usr/bin/python3','-B',str(RUNNER),'--scope-child']
                and tail[5] == '--config-sha256' and Path(tail[4]).parent.parent == HERE/'audit_execution',
                'EXACT_REVIEW_CHILD_REQUIRED')
        changed = list(command)
        changed[split+3] = str(Path(__file__).resolve())
        changed.extend(['--source-manifest-sha256', self.digest])
        self.events.append({'original':command, 'actual':changed})
        return self.original.Popen(changed, *args, **kwargs)


def adapted(body, digest, events):
    spec = importlib.util.spec_from_file_location('support_review_runner_' + uuid.uuid4().hex, RUNNER)
    module = importlib.util.module_from_spec(spec); sys.modules[spec.name] = module; spec.loader.exec_module(module)
    for relative, expected in module.PINS.items():
        require(body['sources'].get(str(BUILD/relative)) == expected, 'ORIGINAL_AUDIT_DEPENDENCY_UNBOUND')
    module.HERE = HERE/'audit_execution'
    # Exact control_p uses the original render's numerical engine.
    module.PYTHON = '/home/user/vcc/.venv-ce/bin/python3'
    module.AUDITORS = dict(module.AUDITORS, output=str(AUDITOR))
    module.PINS = dict(module.PINS, **{str(AUDITOR):body['sources'][str(AUDITOR)],
                                     str(HERE/'support_math.py'):body['sources'][str(HERE/'support_math.py')]})
    expected = [module.PYTHON, '-B', str(AUDITOR), '--source-manifest-sha256', digest]
    def validate(kind, command):
        require(kind == 'output' and command == expected, 'EXACT_SUPPORT_REVIEW_COMMAND_REQUIRED')
        require(not (HERE/'AUDIT_STARTED.json').exists() and not (HERE/'SUPPORT_AWARE_AUDIT.json').exists(),
                'ONE_REVIEW_ONLY_NO_RETRY')
        return {}
    module.validate_command = validate
    module.subprocess = ScopeProxy(module.subprocess, digest, events)
    return module


def main():
    argv = sys.argv[1:]
    clean = argv[:1] == ['--clean-env-child']
    if clean: argv.pop(0)
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument('--source-manifest-sha256', required=True)
    front, rest = parser.parse_known_args(argv)
    digest = front.source_manifest_sha256
    body = verify(digest); events = []; module = adapted(body,digest,events)
    child = '--scope-child' in rest
    if not clean and not child:
        os.execve('/usr/bin/python3', ['/usr/bin/python3','-B',str(Path(__file__).resolve()),
                  '--clean-env-child','--source-manifest-sha256',digest,*rest], module.clean_environment())
    old_argv = sys.argv
    try:
        sys.argv = [str(Path(__file__).resolve()), *rest]; args = module.parse_args()
    finally:
        sys.argv = old_argv
    binding = {'schema':'support_aware_audit_execution_binding/1','source_manifest_sha256':digest,
               'original_runner_sha256':RUNNER_SHA,'scope_adaptations':events,
               'resource_limit_changes':0,'watchdog_changes':0,'credential_reads':0,
               'numerical_interpreter':'/home/user/vcc/.venv-ce/bin/python3',
               'auth_calls':0,'submit_count':0,'upload_count':0,'original_FAIL_preserved':True}
    if child:
        require(args.scope_child.parent.parent == HERE/'audit_execution', 'REVIEW_CHILD_CONFIG_OUTSIDE_OWN_ROOT')
        module.write_new(args.scope_child.parent/'REVIEW_CHILD_BINDING.json', binding)
        return module.scope_child(args.scope_child,args.config_sha256)
    require(args.kind == 'output', 'REVIEW_KIND_OUTPUT_ONLY')
    code = 1
    try:
        code = module.run(args); return code
    finally:
        if args.attempt_dir.exists():
            binding['returncode'] = code
            module.write_new(args.attempt_dir/'REVIEW_EXECUTION_BINDING.json',binding)


if __name__ == '__main__':
    raise SystemExit(main())
