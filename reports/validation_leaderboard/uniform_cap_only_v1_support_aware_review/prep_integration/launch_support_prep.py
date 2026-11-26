"""Admission-only frontend for an explicit support-aware prep exception.

Preserves original FAIL, then execs the exact frozen corrected prep driver.
The driver/cp scope child revalidates the same support-audit SHA. No model,
watchdog, power lifecycle, resource envelope, or original source is modified.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
REVIEW = HERE.parent
REPORTS = REVIEW.parent
BUILD = REPORTS / "uniform_cap_only_v1_build_20261019T123950Z"
RUN = Path("/home/user/vcc/worktrees/uniform-cap-only-v1/production_runs/validation_leaderboard/uniform_cap_only_v1")
SUPPORT = REVIEW / "SUPPORT_AWARE_AUDIT.json"
EXCEPTION = REVIEW / "OPERATOR_EXCEPTION_RECORD.yaml"
OLD_FAIL = BUILD / "output_audit/attempt_real_01/OUTPUT_AUDIT.json"
OLD_FAIL_SHA = "005bed007f1b57775e82bbbae92d85bb83156719bb329e662a84566ea91e025e"
PLAN_SHA = "68a2aa03fdda876785e36e3e66ce6c9093ed232c795279f00284e272cfa0f162"
PREDICTION_SHA = "bfa81530c616ed3b1f33d9d07ffc3d1c4c8c8c3d0687e13942b9558d854522a8"
META_SHA = "e7236bbcb2474df69710520d2e3b79c912a7b85180b23aa0f49c47d1e34f33ff"
DIRECTIVE = Path("/home/user/.codex/attachments/a2259247-8676-4b2d-adf0-55dbf111820c/Pasted text.txt")
DIRECTIVE_SHA = "d2a51aee400a0b2306f8d1716fb7f5a28435afd52b55b5cbbd39a5e4986f21c0"
DRIVER = BUILD / "resume_20261020_01/execute_candidate.py"
SOURCE_PINS = {
    "resume_20261020_01/execute_candidate.py": "9b5beec1ea162bd1a795d262e8b26007def253b6066cd187e53215c46fc80810",
    "safety_v2/launch_v2.py": "08f231929cfbd78922be42e355833c391b275b40b9f3eddf6f3a830365765e11",
    "safety_v2/lifecycle_safety.py": "3ef36d1de74cfa1080344f580a83130e0bd397b88b333c5b649cd3b76f2d0e8c",
    "resume_20261020_01/ide_controlplane_v2.py": "31edaf0c3b54bd9a524dac0a4112d7d738bda75d8bac94ce749b10600fae706e",
    "prep_readiness/candidate_prep.py": "1fee296ba5fc3824679779d7a3057dc2831b41762e4f35a0f0cfd320f8384df3",
    "prep_readiness/prep_controller.py": "aa4715fea9fa9fe7d1db1966908869914d06f00ebda472c33dabb6908eb579a4",
    "render_readiness/render_launcher.py": "e86b39584bb55f6c8e11b7aeb5e4f0d27b4df596bdca8130121ada2df1617003"
}


def require(test, reason):
    if not test:
        raise RuntimeError(reason)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pinned(path, digest, *, immutable=False):
    require(re.fullmatch(r"[a-f0-9]{64}", digest or "") is not None, "PINNED_SHA_REQUIRED")
    require(Path(path).is_file() and not Path(path).is_symlink() and sha(path) == digest, "PINNED_FILE_MISMATCH:" + str(path))
    if immutable:
        require(Path(path).stat().st_mode & 0o222 == 0, "IMMUTABLE_FILE_REQUIRED:" + str(path))


def read_json(path):
    require(Path(path).stat().st_size <= 16 * 2**20, "OVERSIZE_RECEIPT")
    value = json.loads(Path(path).read_text())
    require(isinstance(value, dict), "JSON_OBJECT_REQUIRED")
    return value


def verify_review(audit_sha, exception_sha):
    pinned(SUPPORT, audit_sha, immutable=True)
    pinned(EXCEPTION, exception_sha, immutable=True)
    pinned(OLD_FAIL, OLD_FAIL_SHA)
    pinned(DIRECTIVE, DIRECTIVE_SHA)
    review = read_json(SUPPORT)
    require(review.get("schema") == "support_aware_output_audit/1" and review.get("status") == "PASS"
            and review.get("candidate") == "uniform-cap-only-v1" and review.get("eligible_for_prep") is True
            and review.get("candidate_status") == "ELIGIBLE_FOR_PREP_BY_OPERATOR_EXCEPTION", "SUPPORT_AWARE_ADMISSION_NOT_PASS")
    require(review.get("original_preregistered_verdict") == "FAIL"
            and review.get("post_hoc_rule_correction") is True and review.get("score_seen") is False
            and review.get("model_or_prediction_changed") is False, "OPERATOR_EXCEPTION_FLAGS_MISMATCH")
    require(review.get("plan_sha256") == PLAN_SHA and review.get("prediction_sha256") == PREDICTION_SHA
            and review.get("input_metadata_sha256") == META_SHA, "SUPPORT_AWARE_IDENTITY_MISMATCH")
    require(review.get("original_failure_receipt") == {"path": str(OLD_FAIL), "sha256": OLD_FAIL_SHA}
            and read_json(OLD_FAIL).get("status") == "FAIL"
            and review.get("original_strict_gate_replay", {}).get("status") == "FAIL", "ORIGINAL_FAIL_NOT_PRESERVED")
    require(review.get("operator_exception_record") == {"path": str(EXCEPTION), "sha256": exception_sha},
            "OPERATOR_EXCEPTION_RECORD_BINDING_MISMATCH")
    require(review.get("submit_count") == review.get("upload_count") == 0, "CANDIDATE_ALREADY_SUBMITTED_OR_UNKNOWN")
    comparison = review.get("block_comparison", {})
    require(comparison.get("status") == "PASS" and len(comparison.get("rows", [])) == 900,
            "SUPPORT_AWARE_BLOCK_PROOF_INCOMPLETE")
    require(review.get("output", {}).get("shape") == [360000, 18533], "SUPPORT_AWARE_SHAPE_MISMATCH")
    return review


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--support-audit-sha256", required=True)
    parser.add_argument("--operator-exception-sha256", required=True)
    parser.add_argument("--binding-dir", required=True, type=Path)
    parser.add_argument("--mode", required=True, choices=("dryrun", "full"))
    parser.add_argument("--prediction", required=True, type=Path)
    parser.add_argument("--prediction-sha256", required=True)
    for key in ("render-audit", "one-variable-audit", "input-audit"):
        parser.add_argument("--" + key, required=True, type=Path)
        parser.add_argument("--" + key + "-sha256", required=True)
    parser.add_argument("--dryrun-receipt", type=Path)
    parser.add_argument("--dryrun-receipt-sha256")
    parser.add_argument("--attempt-dir", required=True, type=Path)
    parser.add_argument("--execute", action="store_true")
    return parser.parse_args(argv)


def driver_command(args):
    require(args.prediction == RUN / "prediction.h5ad" and args.prediction_sha256 == PREDICTION_SHA,
            "WRONG_FROZEN_PREDICTION")
    require(args.one_variable_audit == SUPPORT and args.one_variable_audit_sha256 == args.support_audit_sha256,
            "SUPPORT_AWARE_AUDIT_MUST_BE_ACTUAL_ONE_VARIABLE_RECEIPT")
    require(args.attempt_dir.parent.resolve() == (BUILD / "prep_readiness").resolve()
            and not args.attempt_dir.exists(), "NEW_ORIGINAL_CONTROLLER_ATTEMPT_REQUIRED")
    command = ["/usr/bin/python3", "-B", str(DRIVER), "prep", "--mode", args.mode,
               "--prediction", str(args.prediction), "--prediction-sha256", args.prediction_sha256]
    for key in ("render_audit", "one_variable_audit", "input_audit"):
        command.extend(["--" + key.replace("_", "-"), str(getattr(args, key)),
                        "--" + key.replace("_", "-") + "-sha256", getattr(args, key + "_sha256")])
    if args.mode == "full":
        require(args.dryrun_receipt == RUN / "prep_watch/dryrun/RESULT.json"
                and args.dryrun_receipt_sha256 is not None, "FULL_REQUIRES_EXACT_DRYRUN_RESULT")
        command.extend(["--dryrun-receipt", str(args.dryrun_receipt), "--dryrun-receipt-sha256", args.dryrun_receipt_sha256])
    else:
        require(args.dryrun_receipt is None and args.dryrun_receipt_sha256 is None, "DRYRUN_CANNOT_REUSE_OTHER_ATTEMPT")
    command.extend(["--attempt-dir", str(args.attempt_dir)])
    if args.execute:
        command.append("--execute")
    return command


def main(args, *, executor=os.execv):
    review = verify_review(args.support_audit_sha256, args.operator_exception_sha256)
    for relative, digest in SOURCE_PINS.items():
        pinned(BUILD / relative, digest)
    command = driver_command(args)
    binding_dir = args.binding_dir.absolute()
    require(binding_dir.parent.resolve() == HERE.resolve() and not binding_dir.exists(), "NEW_PREP_BINDING_DIRECTORY_REQUIRED")
    binding_dir.mkdir()
    binding = {"schema": "uniform_cap_support_aware_prep_binding/1", "status": "EXCEPTION_ADMISSION_VERIFIED_BEFORE_DRIVER",
        "mode": args.mode, "execute_requested": args.execute, "candidate": "uniform-cap-only-v1",
        "support_audit": {"path": str(SUPPORT), "sha256": args.support_audit_sha256},
        "operator_exception": {"path": str(EXCEPTION), "sha256": args.operator_exception_sha256},
        "original_failure": {"path": str(OLD_FAIL), "sha256": OLD_FAIL_SHA},
        "frontend_sha256": sha(__file__), "original_driver_sha256": SOURCE_PINS["resume_20261020_01/execute_candidate.py"],
        "source_pins": SOURCE_PINS, "source_attachment_sha256": DIRECTIVE_SHA,
        "prediction_sha256": PREDICTION_SHA, "plan_sha256": PLAN_SHA,
        "original_preregistered_verdict": "FAIL", "support_aware_review": "PASS",
        "post_hoc_rule_correction": True, "score_seen": False, "model_or_prediction_changed": False,
        "controller_attempt_dir": str(args.attempt_dir), "approved_driver_argv": command,
        "prep_envelope": "prior-approved uncapped memory/swap; same exact successful validation watchdog",
        "prep_execution_result": "PENDING_SEPARATE_ACTUAL_CONTROLLER_RESULT", "submit_count": 0, "upload_count": 0}
    path = binding_dir / "PREP_OPERATOR_EXCEPTION_BINDING.json"
    with path.open("x") as handle:
        json.dump(binding, handle, indent=2, allow_nan=False); handle.write("\n")
    path.chmod(0o444)
    # Original driver performs its own whitelist-only clean-environment reexec,
    # immutable source/approval checks, fresh power/resources and exact cleanup.
    executor(command[0], command)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(parse_args()))
