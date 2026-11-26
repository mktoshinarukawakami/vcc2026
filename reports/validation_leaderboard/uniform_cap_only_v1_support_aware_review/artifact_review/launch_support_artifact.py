"""Exact support-aware artifact CLI inside the frozen6G/2G audit lifecycle."""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import sys
import uuid

HERE = Path(__file__).resolve().parent
REVIEW = HERE.parent
BUILD = REVIEW.parent / 'uniform_cap_only_v1_build_20261019T123950Z'
RUNNER = BUILD / 'audit_execution_v1/run_audit.py'
RUNNER_SHA = '509606612144e354339fbfaa247882003a6e8ad60bd8d478df65b9876def3d21'
ADAPTER = HERE / 'audit_support_artifact.py'
ADAPTER_SHA = '963184373426743a1e8ff8ec540cd9256b399d6bf8b95b047c47c2b4a7834ac5'
MANIFEST = HERE / 'LAUNCH_SOURCE_MANIFEST.json'
ARTIFACT_MANIFEST = HERE / 'SOURCE_MANIFEST.json'
PYTHON = '/home/user/vcc/.venv-ce/bin/python3'
RUN = Path('/home/user/vcc/worktrees/uniform-cap-only-v1/production_runs/validation_leaderboard/uniform_cap_only_v1')
PAIRED = ('full-prep-result', 'output-audit', 'prep-controller-receipt',
          'prep-safety-receipt', 'prep-execution-binding', 'prep-operator-binding')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def require(test, reason):
    if not test:
        raise RuntimeError(reason)


def frozen_runner():
    require(sha(RUNNER) == RUNNER_SHA, 'FROZEN_AUDIT_RUNNER_CHANGED')
    spec = importlib.util.spec_from_file_location('support_artifact_runner_'+uuid.uuid4().hex, RUNNER)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def required_launch_sources():
    module = frozen_runner()
    return {str(Path(__file__).resolve()): sha(__file__), str(ADAPTER): ADAPTER_SHA,
            str(RUNNER): RUNNER_SHA,
            **{str(BUILD/relative): digest for relative, digest in module.PINS.items()}}


def verify(digest):
    require(re.fullmatch(r'[a-f0-9]{64}', digest or '') is not None and
            not MANIFEST.is_symlink() and MANIFEST.stat().st_mode & 0o222 == 0 and
            sha(MANIFEST) == digest, 'IMMUTABLE_ARTIFACT_LAUNCH_MANIFEST_REQUIRED')
    body = json.loads(MANIFEST.read_text())
    require(body.get('schema') == 'uniform_cap_support_aware_artifact_launch_sources/1'
            and body.get('status') == 'FROZEN_SOURCE_SNAPSHOT', 'WRONG_ARTIFACT_LAUNCH_MANIFEST_SCHEMA')
    sources = body.get('sources', {})
    require(isinstance(sources, dict) and all(sources.get(p) == digest
            for p, digest in required_launch_sources().items()), 'ARTIFACT_LAUNCH_SOURCE_SET_INCOMPLETE')
    for path, expected in sources.items():
        require(sha(path) == expected, 'ARTIFACT_LAUNCH_SOURCE_BYTES_CHANGED:'+path)
    return body


def validate_command(kind, command):
    require(kind == 'artifact' and isinstance(command, list) and
            all(isinstance(v, str) for v in command) and
            command[:4] == [PYTHON, '-B', str(ADAPTER), '--execute-real-audit'],
            'EXACT_SUPPORT_ARTIFACT_COMMAND_REQUIRED')
    required = {'--vcc', '--source-manifest-sha256', '--output-dir'}
    for name in PAIRED:
        required.update({'--'+name, '--'+name+'-sha256'})
    rest = command[4:]
    require(len(rest) % 2 == 0, 'ARTIFACT_OPTIONS_REQUIRE_VALUES')
    flags = {}
    for flag, value in zip(rest[::2], rest[1::2]):
        require(flag in required and flag not in flags and value and not value.startswith('--'),
                'UNKNOWN_DUPLICATE_OR_MISSING_ARTIFACT_OPTION')
        flags[flag] = value
    require(set(flags) == required, 'ARTIFACT_REQUIRED_OPTIONS_MISMATCH')
    for flag, value in flags.items():
        if flag.endswith('-sha256'):
            require(re.fullmatch(r'[a-f0-9]{64}', value) is not None, 'INVALID_ARTIFACT_RECEIPT_SHA')
        elif flag == '--vcc':
            require(Path(value) == RUN/'uniform_cap_only_v1.vcc', 'WRONG_CANDIDATE_VCC')
        elif flag == '--full-prep-result':
            require(Path(value) == RUN/'prep_watch/full/RESULT.json', 'WRONG_FULL_PREP_RESULT')
        else:
            path = Path(value)
            require(path.is_absolute() and path.resolve() == path and
                    (path.is_relative_to(BUILD) or path.is_relative_to(REVIEW)),
                    'ARTIFACT_RECEIPT_PATH_OUTSIDE_AUTHORIZED_REPORTS')
    require(Path(flags['--output-audit']) == REVIEW/'SUPPORT_AWARE_AUDIT.json', 'WRONG_SUPPORT_AUDIT')
    operator = Path(flags['--prep-operator-binding'])
    require(operator.is_relative_to(REVIEW/'prep_integration') and
            operator.name == 'PREP_OPERATOR_EXCEPTION_BINDING.json', 'WRONG_PREP_OPERATOR_BINDING')
    output = Path(flags['--output-dir'])
    require(output.parent == HERE and not output.exists(), 'NEW_DIRECT_ARTIFACT_OUTPUT_REQUIRED')
    require(not ARTIFACT_MANIFEST.is_symlink() and ARTIFACT_MANIFEST.stat().st_mode & 0o222 == 0 and
            sha(ARTIFACT_MANIFEST) == flags['--source-manifest-sha256'],
            'EXACT_IMMUTABLE_RUNTIME_ARTIFACT_MANIFEST_REQUIRED')
    return flags


class ScopeProxy:
    def __init__(self, original, digest, events):
        self.original, self.digest, self.events = original, digest, events
    def __getattr__(self, name):
        return getattr(self.original, name)
    def Popen(self, command, *args, **kwargs):
        require(command[:3] == ['systemd-run', '--user', '--scope'], 'EXACT_SYSTEMD_ARTIFACT_SCOPE_REQUIRED')
        split = command.index('--')
        tail = command[split+1:]
        require(len(tail) == 7 and tail[:4] == ['/usr/bin/python3', '-B', str(RUNNER), '--scope-child'] and
                tail[5] == '--config-sha256' and Path(tail[4]).parent.parent == HERE/'audit_execution',
                'EXACT_SUPPORT_ARTIFACT_CHILD_REQUIRED')
        actual = list(command)
        actual[split+3] = str(Path(__file__).resolve())
        actual += ['--launch-source-manifest-sha256', self.digest]
        self.events.append({'original': command, 'actual': actual})
        return self.original.Popen(actual, *args, **kwargs)


def adapted(body, digest, events):
    module = frozen_runner()
    for relative, expected in module.PINS.items():
        require(body['sources'].get(str(BUILD/relative)) == expected, 'FROZEN_AUDIT_DEPENDENCY_UNBOUND')
    module.HERE = HERE/'audit_execution'
    module.PYTHON = PYTHON
    module.AUDITORS = dict(module.AUDITORS, artifact=str(ADAPTER))
    module.PINS = dict(module.PINS, **{str(ADAPTER): ADAPTER_SHA})
    module.validate_command = validate_command
    module.subprocess = ScopeProxy(module.subprocess, digest, events)
    return module


def main():
    argv = sys.argv[1:]
    clean = argv[:1] == ['--clean-env-child']
    if clean: argv.pop(0)
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument('--launch-source-manifest-sha256', required=True)
    front, rest = parser.parse_known_args(argv)
    digest = front.launch_source_manifest_sha256
    body = verify(digest); events = []; module = adapted(body, digest, events)
    child = '--scope-child' in rest
    if not clean and not child:
        os.execve('/usr/bin/python3', ['/usr/bin/python3', '-B', str(Path(__file__).resolve()),
            '--clean-env-child', '--launch-source-manifest-sha256', digest, *rest], module.clean_environment())
    old_argv = sys.argv
    try:
        sys.argv = [str(Path(__file__).resolve()), *rest]
        args = module.parse_args()
    finally:
        sys.argv = old_argv
    binding = {'schema': 'support_aware_artifact_execution_binding/1',
        'launch_source_manifest_sha256': digest, 'original_runner_sha256': RUNNER_SHA,
        'scope_adaptations': events, 'resource_limit_changes': 0, 'watchdog_changes': 0,
        'credential_reads': 0, 'auth_calls': 0, 'submit_count': 0, 'upload_count': 0,
        'original_preregistered_verdict': 'FAIL', 'numerical_interpreter': PYTHON}
    if child:
        require(args.scope_child.parent.parent == HERE/'audit_execution', 'ARTIFACT_CHILD_CONFIG_OUTSIDE_OWN_ROOT')
        module.write_new(args.scope_child.parent/'ARTIFACT_CHILD_BINDING.json', binding)
        return module.scope_child(args.scope_child, args.config_sha256)
    require(args.kind == 'artifact', 'SUPPORT_ARTIFACT_KIND_ONLY')
    code = 1
    try:
        code = module.run(args)
        return code
    finally:
        if args.attempt_dir.exists():
            binding['returncode'] = code
            module.write_new(args.attempt_dir/'ARTIFACT_EXECUTION_BINDING.json', binding)


if __name__ == '__main__':
    raise SystemExit(main())
