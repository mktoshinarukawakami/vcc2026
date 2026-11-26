"""Final input preflight CLI.

Builds (or loads) a NormalizedSubmissionSpec and runs every input check before any heavy build:
hashes, context labels / count, per-context target lists and duplicates, output cells per context-target,
gene count / order / duplicates, control file integrity, mapping status, source coverage per context-target,
neighbor pair counts, cache compatibility, RAM / disk / runtime estimates, model calibration compatibility.

Outputs (in --out, default reports/): final_input_preflight.{md,json}, final_normalized_spec.json,
final_context_targets.tsv, final_source_coverage.tsv, final_gene_mapping.tsv, final_neighbor_pairs.tsv,
final_cache_compatibility.tsv. Exit code 0 = PASS, 3 = STOP_NONCANONICAL_OUTPUT_CELL_COUNT, 1 = FAIL.

Usage:
  python scripts/final_input_preflight.py --config configs/production.yaml --adapter validation_abc
  python scripts/final_input_preflight.py --config configs/production.yaml --spec <spec.json>
  python scripts/final_input_preflight.py --config configs/production.yaml --adapter official_final
  (release dir and expectations from configs/official_final_release.yaml unless --release-dir is given)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from vcc2026.production.adapters import official_final_spec, validation_abc_spec  # noqa: E402
from vcc2026.production.preflight import run_preflight  # noqa: E402
from vcc2026.production.spec import NormalizedSubmissionSpec  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--config", type=Path, default=ROOT / "configs" / "production.yaml")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--adapter", choices=["validation_abc", "official_final"])
    g.add_argument("--spec", type=Path)
    ap.add_argument("--release-dir", default=None)
    ap.add_argument("--release-config", type=Path, default=ROOT / "configs" / "official_final_release.yaml")
    ap.add_argument("--out", type=Path, default=ROOT / "reports")
    args = ap.parse_args()
    root = args.root.resolve()
    cfg = yaml.safe_load(args.config.read_text())
    if args.spec:
        spec = NormalizedSubmissionSpec.load(args.spec)
    elif args.adapter == "validation_abc":
        spec = validation_abc_spec(root)
    else:
        rcfg = yaml.safe_load(args.release_config.read_text())
        spec = official_final_spec(root, args.release_dir or rcfg["release_dir"], expect=rcfg.get("expect"))
    res = run_preflight(root, spec, cfg, args.out)
    print(f"verdict {res['verdict']}  heavy_build_ready {res['heavy_build_ready']}  spec {spec.spec_sha256}")
    for p in res["problems"]:
        print(f"  FAIL {p['code']}: {p['message']}")
    for b in res["blockers"]:
        print(f"  BLOCKER {b}")
    return {"PASS": 0, "STOP_NONCANONICAL_OUTPUT_CELL_COUNT": 3}.get(res["verdict"], 1)


if __name__ == "__main__":
    sys.exit(main())
