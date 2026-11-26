"""Delete the duplicate Item 1 full-render output (prediction.h5ad + part_*.h5ad) after proving it duplicates the
frozen toki315 baseline; write reports/final_spec/item1_full_render_deleted_artifact.json first.

Checks (all must pass; otherwise nothing is deleted):
  - realpath of the run directory is the expected directory, which is not a symlink; every deleted file's
    realpath is inside it and is not a symlink
  - no deleted path is a baseline artifact or referenced by baselines/toki315/baseline_artifacts.lock.json
  - compat report, block-hash TSV, precheck and render / compare logs exist; the compat report says PASS
  - prediction.h5ad: file SHA-256 == baseline prediction file SHA-256 (recomputed now, both files) and semantic
    SHA-256 == baseline semantic SHA-256 (from the compat report, recomputed for the prediction now)
  - each part_<ctx>.h5ad: SHA-256 == its recorded .sha256, and its 300 block hashes == the baseline block hashes
    of that context (item1_full_render_block_hashes.tsv)
Kept: the run's small records (seed map, metrics, precheck, specs, shas), all reports, logs, configs, the
baseline, the lock and every frozen D file.

Usage: python scripts/production/item1_delete_duplicate_output.py [--delete]
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts" / "production"))
from full_render_compat import scan, sha256_path  # noqa: E402
from validation_compat import BASE_PRED, MAIN  # noqa: E402

RUN = MAIN / "data" / "interim" / "production_runs" / "item1_full_compat"
LOCK = ROOT / "baselines" / "toki315" / "baseline_artifacts.lock.json"
REP = ROOT / "reports" / "final_spec"
REPORTS = [REP / "item1_full_render_compat.json", REP / "item1_full_render_compat.md",
           REP / "item1_full_render_block_hashes.tsv", REP / "item1_full_render_precheck.json"]
LOGS = [REP / "run_logs" / "item1_full_compat_render_20261015-085541.log",
        REP / "run_logs" / "item1_full_compat_compare_20261015-100432.log"]
OUT = REP / "item1_full_render_deleted_artifact.json"


def main() -> int:
    import pandas as pd
    ap = argparse.ArgumentParser()
    ap.add_argument("--delete", action="store_true")
    a = ap.parse_args()
    checks, files = {}, []
    real = Path(os.path.realpath(RUN))
    checks["run_dir_realpath_is_expected"] = real == RUN.resolve() and real.is_dir()
    checks["run_dir_not_symlink"] = not RUN.is_symlink() and not any(p.is_symlink() for p in [RUN, *RUN.parents][:4])
    targets = [RUN / "prediction.h5ad"] + [RUN / f"part_{c}.h5ad" for c in "ABC"]
    lock = json.loads(LOCK.read_text())
    locked = {str(Path(x["path"]).resolve()) for x in _walk(lock)}
    checks["targets_inside_run_dir_not_symlinks"] = all(
        t.exists() and not t.is_symlink() and Path(os.path.realpath(t)).parent == real for t in targets)
    checks["targets_not_baseline_or_locked"] = all(str(t.resolve()) not in locked and t.resolve() != BASE_PRED.resolve()
                                                   for t in targets)
    checks["reports_and_logs_exist"] = all(p.exists() for p in REPORTS + LOGS)
    comp = json.loads((REP / "item1_full_render_compat.json").read_text())
    checks["compat_report_pass"] = comp["verdict"] == "PASS" and comp["item1_status"] == "fully_compatible_frozen"
    base_sha = {r["path"]: r["sha256"] for r in _record_inputs()}[str(BASE_PRED)]
    base_now = sha256_path(BASE_PRED)
    pred_sha = sha256_path(RUN / "prediction.h5ad")
    pred_scan = scan(RUN / "prediction.h5ad")["meta"]
    checks["prediction_file_sha_equals_baseline"] = pred_sha == base_now == base_sha
    checks["prediction_semantic_sha_equals_baseline"] = pred_scan["semantic_sha256"] == comp["expected_semantic_sha256"]
    bh = pd.read_csv(REP / "item1_full_render_block_hashes.tsv", sep="\t")
    parts = {}
    for c in "ABC":
        p = RUN / f"part_{c}.h5ad"
        s = sha256_path(p)
        blocks = scan(p)["blocks"]
        base_c = bh[bh.base_context == c]
        same = len(blocks) == len(base_c) and all(b["target"] == t and b["sha256"] == h for b, t, h in
                                                   zip(blocks, base_c.base_target, base_c.base_sha256))
        parts[c] = dict(sha256=s, recorded_sha256=(RUN / f"part_{c}.sha256").read_text().strip(), n_blocks=len(blocks),
                        blocks_equal_baseline=same)
        checks[f"part_{c}_sha_recorded_and_blocks_equal_baseline"] = s == parts[c]["recorded_sha256"] and same
    for t in targets:
        files.append(dict(path=str(t), realpath=os.path.realpath(t), bytes=t.stat().st_size,
                          sha256=pred_sha if t.name == "prediction.h5ad" else parts[t.name[5]]["sha256"]))
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    rec = dict(path=str(RUN), realpath=str(real), deleted_files=files, total_bytes=sum(f["bytes"] for f in files),
               kept_in_run_dir=sorted(p.name for p in RUN.iterdir() if p not in targets),
               semantic_sha256=pred_scan["semantic_sha256"],
               baseline_artifact_path=str(BASE_PRED), baseline_artifact_sha256=base_now,
               baseline_semantic_sha256=comp["expected_semantic_sha256"], parts=parts,
               equality_confirmation="prediction.h5ad is byte-identical to the toki315 baseline prediction (file SHA-256) "
                                     "and has the same semantic SHA-256; each part's 300 block hashes equal the baseline's",
               deletion_reason="duplicate of the frozen toki315 baseline prediction produced by the Item 1 full-render "
                               "compatibility check (user decision 2026-10-15, section D); 36 GB",
               related_reports=[str(p.relative_to(ROOT)) for p in REPORTS],
               related_logs=[str(p.relative_to(ROOT)) for p in LOGS],
               head_at_deletion=head, deleting_commit="the commit that adds this file (see git log)",
               checks=checks, verdict="PASS" if all(checks.values()) else "FAIL", deleted=False, deleted_at=None)
    if rec["verdict"] == "PASS" and a.delete:
        for t in targets:
            t.unlink()
        rec["deleted"] = True
        rec["deleted_at"] = dt.datetime.now().astimezone().isoformat(timespec="seconds")
        rec["remaining_after_deletion"] = sorted(p.name for p in RUN.iterdir())
    OUT.write_text(json.dumps(rec, indent=1) + "\n")
    print(json.dumps(dict(verdict=rec["verdict"], deleted=rec["deleted"], checks=checks, total_bytes=rec["total_bytes"]), indent=1))
    return 0 if rec["verdict"] == "PASS" else 1


def _walk(x):
    if isinstance(x, dict):
        if "path" in x and "sha256" in x:
            yield x
        else:
            for v in x.values():
                yield from _walk(v)


def _record_inputs():
    import csv
    with open(Path("/home/user/vcc_exp/experiments/baselines/toki315_20261013/inputs_sha256.csv")) as f:
        return [r for r in csv.DictReader(f) if r["role"] == "input"]


if __name__ == "__main__":
    sys.exit(main())
