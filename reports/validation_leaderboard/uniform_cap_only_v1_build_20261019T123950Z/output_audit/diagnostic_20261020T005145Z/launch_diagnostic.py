"""Manifest-pinned diagnostic frontend; preserves the frozen audit lifecycle.

Only isolated Python module globals adapt the output-auditor path. No frozen
source, model data, thresholds, resource limits, or accepted FAIL is changed.
"""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import uuid

HERE = Path(__file__).resolve().parent
BUILD = HERE.parent.parent
FRONTEND = Path(__file__).resolve()
DIAGNOSTIC = HERE / "diagnose_blocks.py"
MANIFEST = HERE / "SOURCE_MANIFEST.json"
RUNNER = BUILD / "audit_execution_v1/run_audit.py"
RUNNER_SHA = "509606612144e354339fbfaa247882003a6e8ad60bd8d478df65b9876def3d21"
FROZEN = {
    "safety_v2/lifecycle_safety.py": "3ef36d1de74cfa1080344f580a83130e0bd397b88b333c5b649cd3b76f2d0e8c",
    "render_readiness/render_launcher.py": "e86b39584bb55f6c8e11b7aeb5e4f0d27b4df596bdca8130121ada2df1617003",
    "render_readiness/scope_guard.py": "02bd66d2aa6a1790aadb3c61fd00a4acff4b6d0b980add4a91ce2923ecac58b9",
    "resume_20261020_01/ide_controlplane_v2.py": "31edaf0c3b54bd9a524dac0a4112d7d738bda75d8bac94ce749b10600fae706e",
    "output_audit/audit_prediction.py": "bf8f9fecf24e39287cf831e75aa618f0ef32d8f9859516c9c5daf407ec7c2008",
    "artifact_audit/revision_v2/audit_vcc_v2.py": "9a31ade04ba4535405c4657e93010e30dfdc1d5932daf9f253f7c92647b84bf9",
}


def require(test, reason):
    if not test:
        raise RuntimeError(reason)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def expected_sources():
    return {str(FRONTEND), str(DIAGNOSTIC), str(RUNNER), *(str(BUILD / path) for path in FROZEN)}


def verify_manifest(digest):
    require(isinstance(digest, str) and len(digest) == 64
            and all(c in "0123456789abcdef" for c in digest), "MANIFEST_SHA_REQUIRED")
    require(MANIFEST.is_file() and not MANIFEST.is_symlink()
            and MANIFEST.stat().st_size <= 65536 and MANIFEST.stat().st_mode & 0o222 == 0,
            "IMMUTABLE_SOURCE_MANIFEST_REQUIRED")
    require(sha(MANIFEST) == digest, "SOURCE_MANIFEST_SHA_MISMATCH")
    body = json.loads(MANIFEST.read_text())
    require(isinstance(body, dict) and body.get("schema") == "uniform_cap_diagnostic_launch_source_manifest/1",
            "SOURCE_MANIFEST_SCHEMA_MISMATCH")
    sources = body.get("sources")
    require(isinstance(sources, dict) and set(sources) == expected_sources(), "SOURCE_MANIFEST_EXACT_PATH_SET_REQUIRED")
    for path, expected in sources.items():
        require(isinstance(expected, str) and len(expected) == 64 and sha(path) == expected,
                "DIAGNOSTIC_SOURCE_BYTE_MISMATCH:" + path)
    require(sources[str(RUNNER)] == RUNNER_SHA, "FROZEN_AUDIT_RUNNER_MISMATCH")
    for relative, expected in FROZEN.items():
        require(sources[str(BUILD / relative)] == expected, "FROZEN_DEPENDENCY_MISMATCH:" + relative)
    return body


class ChildFrontendProxy:
    """Change only the exact original inside-scope launcher path and add manifest SHA."""
    def __init__(self, original, digest, adaptations):
        self.original, self.digest, self.adaptations = original, digest, adaptations
    def __getattr__(self, name):
        return getattr(self.original, name)
    def Popen(self, command, *args, **kwargs):
        require(isinstance(command, list) and command[:3] == ["systemd-run", "--user", "--scope"],
                "DIAGNOSTIC_EXPECTED_EXACT_SCOPE_COMMAND")
        split = command.index("--")
        tail = command[split + 1:]
        require(len(tail) == 7 and tail[:4] == ["/usr/bin/python3", "-B", str(RUNNER), "--scope-child"]
                and tail[5] == "--config-sha256", "DIAGNOSTIC_CHILD_LAUNCH_PREFIX_MISMATCH")
        require(Path(tail[4]).resolve().is_relative_to((BUILD / "audit_execution_v1").resolve()),
                "DIAGNOSTIC_CHILD_CONFIG_OUTSIDE_AUDIT_EXECUTION")
        changed = list(command)
        changed[split + 3] = str(FRONTEND)
        changed.extend(["--source-manifest-sha256", self.digest])
        self.adaptations.append({"original_scope_command": command, "diagnostic_scope_command": changed})
        return self.original.Popen(changed, *args, **kwargs)


def adapted_runner(manifest, digest, adaptations):
    require(sha(RUNNER) == RUNNER_SHA, "FROZEN_AUDIT_RUNNER_BYTES_CHANGED")
    name = "isolated_diagnostic_audit_runner_" + uuid.uuid4().hex
    spec = importlib.util.spec_from_file_location(name, RUNNER)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    require(module.PINS == FROZEN and module.AUDITORS["output"] == "output_audit/audit_prediction.py",
            "UNEXPECTED_ORIGINAL_AUDIT_RUNNER_CONTRACT")
    relative = str(DIAGNOSTIC.relative_to(BUILD))
    module.AUDITORS = dict(module.AUDITORS, output=relative)
    module.PINS = dict(module.PINS, **{relative: manifest["sources"][str(DIAGNOSTIC)]})
    module.subprocess = ChildFrontendProxy(module.subprocess, digest, adaptations)
    return module


def parse_frontend(argv):
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--source-manifest-sha256", required=True)
    args, remaining = parser.parse_known_args(argv)
    return args.source_manifest_sha256, remaining


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    clean = argv[:1] == ["--clean-env-child"]
    if clean:
        argv.pop(0)
    digest, remaining = parse_frontend(argv)
    manifest = verify_manifest(digest)
    adaptations = []
    runner = adapted_runner(manifest, digest, adaptations)
    child = "--scope-child" in remaining
    if not clean and not child:
        os.execve("/usr/bin/python3", ["/usr/bin/python3", "-B", str(FRONTEND), "--clean-env-child",
                  "--source-manifest-sha256", digest, *remaining], runner.clean_environment())
    original_argv = sys.argv
    try:
        sys.argv = [str(FRONTEND), *remaining]
        args = runner.parse_args()
    finally:
        sys.argv = original_argv
    binding = {"schema": "uniform_cap_diagnostic_launch_binding/1", "source_manifest_sha256": digest,
               "frontend_sha256": manifest["sources"][str(FRONTEND)],
               "diagnostic_sha256": manifest["sources"][str(DIAGNOSTIC)],
               "frozen_runner_sha256": RUNNER_SHA, "frozen_source_byte_changes": 0,
               "model_or_gate_changes": 0, "submit_count": 0, "upload_count": 0,
               "adaptation": "isolated output auditor path/new source pin/exact scope-child frontend forwarding only",
               "config_launcher_sha256_semantics": "Frozen original audit runner SHA; frontend and diagnostic bound separately by manifest",
               "scope_command_adaptations": adaptations}
    if child:
        require(args.scope_child is not None and args.kind is None and not args.command,
                "UNEXPECTED_DIAGNOSTIC_SCOPE_CHILD_OPTIONS")
        require(args.scope_child.resolve().is_relative_to((BUILD / "audit_execution_v1").resolve())
                and args.scope_child.stat().st_mode & 0o222 == 0,
                "DIAGNOSTIC_CHILD_CONFIG_PATH_OR_MODE_MISMATCH")
        require(sha(args.scope_child) == args.config_sha256, "DIAGNOSTIC_CHILD_CONFIG_SHA_MISMATCH")
        config = runner.read_json(args.scope_child)
        require(config["kind"] == "output" and config["command"][:3] ==
                [runner.PYTHON, "-B", str(DIAGNOSTIC)], "DIAGNOSTIC_CHILD_COMMAND_MISMATCH")
        path = args.scope_child.parent / "DIAGNOSTIC_CHILD_SOURCE_BINDING.json"
        runner.write_new(path, binding); path.chmod(0o444)
        return runner.scope_child(args.scope_child, args.config_sha256)
    require(args.kind == "output", "DIAGNOSTIC_FRONTEND_OUTPUT_KIND_ONLY")
    result_code = 1
    try:
        result_code = runner.run(args)
        return result_code
    finally:
        if args.attempt_dir.is_dir():
            binding["underlying_returncode"] = result_code
            path = args.attempt_dir / "DIAGNOSTIC_LAUNCH_BINDING.json"
            runner.write_new(path, binding); path.chmod(0o444)


if __name__ == "__main__":
    raise SystemExit(main())
