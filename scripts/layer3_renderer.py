"""Layer 3 renderer (2026-08-27): saturating n_pred + explicit called-gene set
S_p + within-group variance compression on S_p only. This is the mechanism
that should move de_wilcoxon_sig_jaccard/direction_fidelity/n_real without
touching pds_cosine or expr_mse (which read GROUP MEANS, unaffected by a
variance-only operation).

n_pred(||delta||) uses a Hill/saturating fit calibrated on REAL Jurkat+RPE-1
Wilcoxon DE (n=369 real (amplitude, n_real) pairs, R^2=0.776) --
reports/panel_characterization.md flagged the earlier LINEAR fit as
nonsensical outside its calibration range (orion's own ||delta|| reaches
1204 vs the calibration data's 13.5-74.7); this replaces it.

sigma=0.1 chosen from reports/layer3_calibration.md: gives ~0.70-1.0 power
across the delta=0.5-3.0 range actually seen in z-shrunk kappa-scaled
downstream deltas, without being so extreme (sigma=0.05) that predicted
cells become near-deterministic.

Compares Layer 3 ON vs OFF on Jurkat's real bundle (v2, >=200-cell panel,
the one whose self-check landed closest to spec).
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
from delta_centering_experiment import resolved_mask_for  # noqa: E402

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "layer3"
REPORT_PATH = REPO_ROOT / "reports" / "layer3_jurkat_comparison.md"
JURKAT_REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad"
JURKAT_BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "bundle"

KAPPA = 0.3
LAMBDA = 1.0
SIGMA = 0.1
SEED = 555

# Hill fit from real Jurkat+RPE-1 (amplitude, n_real), R^2=0.776 (see docstring)
HILL_NMAX = 4565.0
HILL_K = 36.3
HILL_H = 4.47


def n_pred_saturating(amplitude: float) -> int:
    if amplitude <= 0:
        return 0
    val = HILL_NMAX * (amplitude**HILL_H) / (HILL_K**HILL_H + amplitude**HILL_H)
    return int(round(val))


def build_prediction(real: ad.AnnData, layer3_on: bool, seed: int) -> ad.AnnData:
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]

    self_log2fc, delta, z = v4.compute_signals(genes, targets)
    resolved = resolved_mask_for(genes)

    rng_master = np.random.default_rng(seed)
    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl
    n_pred_log = []

    for pert in targets:
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False

        d, zg = delta[pert], z[pert]
        shrink = (zg**2) / (zg**2 + LAMBDA)
        downstream_log2fc = np.clip(d * shrink * KAPPA, *v4.DOWNSTREAM_LOG2FC_CLIP)
        apply_mask = resolved & non_self_mask

        final = base.copy()

        if layer3_on:
            amplitude = float(np.sqrt((downstream_log2fc[apply_mask] ** 2).sum()))
            n_pred = min(n_pred_saturating(amplitude), int(apply_mask.sum()))
            n_pred_log.append((pert, amplitude, n_pred))
            if n_pred > 0:
                candidate_idx = np.flatnonzero(apply_mask)
                order = candidate_idx[np.argsort(-np.abs(downstream_log2fc[candidate_idx]))]
                s_p = order[:n_pred]
                shifted = base[:, s_p] * (2.0 ** downstream_log2fc[s_p][None, :])
                mean_shifted = shifted.mean(axis=0, keepdims=True)
                compressed = mean_shifted + SIGMA * (shifted - mean_shifted)
                final[:, s_p] = np.maximum(np.round(compressed), 0.0)
            # genes not in S_p: left as plain bootstrap (base, untouched) -- per spec
        else:
            # Layer 3 OFF: today's default -- apply downstream delta to ALL resolved
            # genes via plain Poisson resample, no called-set restriction, no
            # variance compression (matches v4/h1_transfer_verification style).
            modified = base.copy()
            modified[:, apply_mask] *= 2.0 ** downstream_log2fc[apply_mask][None, :]
            final = rng.poisson(modified).astype(np.float64)

        if gi is not None:
            per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
            per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
            final[:, gi] = np.maximum(np.round(base[:, gi] * (2.0 ** per_cell_log2fc)), 0.0)

        noisy = final.astype(np.int64)
        rows.append(noisy)
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.int64)
    obs = pd.DataFrame({"target_gene": target_col})
    pred = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
    return pred, n_pred_log


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("loading Jurkat v2 real data...")
    real = ad.read_h5ad(JURKAT_REAL_PATH)
    print(real)

    lines = ["# Layer 3 (saturating n_pred + S_p variance compression) on Jurkat\n"]
    lines.append(f"kappa={KAPPA}, lambda={LAMBDA}, sigma={SIGMA}. n_pred Hill fit: "
                 f"nmax={HILL_NMAX}, k={HILL_K}, h={HILL_H} (R^2=0.776 on real Jurkat+RPE-1 data).\n")

    scored = {}
    for layer3_on, label in [(False, "layer3_OFF"), (True, "layer3_ON")]:
        print(f"building {label}...")
        pred, n_pred_log = build_prediction(real, layer3_on, SEED)
        pred_path = OUT_DIR / f"pred_{label}.h5ad"
        pred.write_h5ad(pred_path)
        if n_pred_log:
            n_preds = [n for _, _, n in n_pred_log]
            lines.append(f"## {label}: n_pred distribution across {len(n_preds)} perturbations\n")
            lines.append(pd.Series(n_preds).describe().to_string())
            lines.append("")
        print(f"scoring {label} against Jurkat's real bundle...")
        s = score_against_bundle(label, pred_path, JURKAT_REAL_PATH, JURKAT_BUNDLE_DIR, OUT_DIR)
        scored[label] = s
        pred_path.unlink()

    lines.append("## Scored: Layer 3 OFF vs ON (from_baseline / from_replicate)\n")
    lines.append("| metric | OFF from_baseline | ON from_baseline | OFF from_replicate | ON from_replicate |")
    lines.append("|---|---|---|---|---|")
    metrics = scored["layer3_OFF"]["metric"].tolist() if "metric" in scored["layer3_OFF"].columns else []
    for m in metrics:
        off_row = scored["layer3_OFF"][scored["layer3_OFF"]["metric"] == m].iloc[0]
        on_row = scored["layer3_ON"][scored["layer3_ON"]["metric"] == m].iloc[0]
        lines.append(f"| {m} | {off_row.get('from_baseline')} | {on_row.get('from_baseline')} | "
                      f"{off_row.get('from_replicate')} | {on_row.get('from_replicate')} |")
    lines.append("")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"written {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
