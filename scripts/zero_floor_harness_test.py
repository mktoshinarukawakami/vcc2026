"""Harness test (2026-08-27) for the zero-floor + sharpening renderer, on
Jurkat's real bundle, BEFORE building the actual submission. Slots match
today's planned A/B: kappa=0.05 and kappa=0.15, Layer3 OFF (no S_p
mechanism -- the zero-floor applies to every apply_mask gene uniformly).
"""

from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from build_evaluation_bundle import score_against_bundle  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from zero_floor_renderer import render_group, sharpen  # noqa: E402

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "zero_floor"
REPORT_PATH = REPO_ROOT / "reports" / "zero_floor_harness_test.md"
JURKAT_REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad"
JURKAT_BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "bundle"
LAMBDA = 1.0


def build_prediction(real: ad.AnnData, kappa: float, seed: int):
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    ctrl_pop_mean_count = ntc_X.mean(axis=0)  # population-level, full NTC pool
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]

    delta, z, self_log2fc = compute_signals_ensembl(genes, targets)
    resolved = np.ones(len(genes), dtype=bool)

    rng_master = np.random.default_rng(seed)
    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl
    coverage_log = []

    for pert in targets:
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False
        apply_mask = resolved & non_self_mask

        d_sharp = sharpen(delta[pert])
        zg = z[pert]
        shrink = (zg**2) / (zg**2 + LAMBDA)
        downstream_log2fc = np.clip(d_sharp * shrink * kappa, *v4.DOWNSTREAM_LOG2FC_CLIP)

        final = render_group(base, downstream_log2fc, apply_mask, ctrl_pop_mean_count, rng)

        if gi is not None:
            per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
            per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
            final[:, gi] = np.maximum(np.round(base[:, gi] * (2.0 ** per_cell_log2fc)), 0.0)

        rows.append(final.astype(np.int64))
        target_col += [pert] * n
        coverage_log.append(int((final.sum(axis=0) > 0).sum()))

    X = np.vstack(rows).astype(np.int64)
    obs = pd.DataFrame({"target_gene": target_col})
    pred = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
    return pred, coverage_log


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("loading Jurkat v2 real data...")
    real = ad.read_h5ad(JURKAT_REAL_PATH)

    lines = ["# Zero-floor + sharpening renderer: Jurkat harness test\n"]
    lines.append("kappa in {0.05, 0.15}, lambda=1.0, sharpening=sign(d)*|d|^1.5, Layer3 OFF "
                 "(zero-floor applies uniformly to all apply_mask genes).\n")

    scored = {}
    for kappa, label in [(0.05, "kappa005"), (0.15, "kappa015")]:
        print(f"building kappa={kappa}...")
        pred, coverage = build_prediction(real, kappa, seed=13579)
        lines.append(f"## {label}: coverage (nonzero genes/pert)\n")
        lines.append(pd.Series(coverage).describe().to_string())
        lines.append("")
        pred_path = OUT_DIR / f"pred_{label}.h5ad"
        pred.write_h5ad(pred_path)
        print(f"scoring {label} against Jurkat's real bundle...")
        s = score_against_bundle(label, pred_path, JURKAT_REAL_PATH, JURKAT_BUNDLE_DIR, OUT_DIR)
        scored[label] = s
        pred_path.unlink()

    lines.append("## Scored (from_baseline / from_replicate)\n")
    lines.append("| metric | kappa005 fb | kappa015 fb | kappa005 fr | kappa015 fr |")
    lines.append("|---|---|---|---|---|")
    metrics = scored["kappa005"]["metric"].tolist() if "metric" in scored["kappa005"].columns else []
    for m in metrics:
        a = scored["kappa005"][scored["kappa005"]["metric"] == m].iloc[0]
        b = scored["kappa015"][scored["kappa015"]["metric"] == m].iloc[0]
        lines.append(f"| {m} | {a.get('from_baseline')} | {b.get('from_baseline')} | "
                      f"{a.get('from_replicate')} | {b.get('from_replicate')} |")
    lines.append("")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"written {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
