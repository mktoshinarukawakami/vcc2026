"""Layer 3 slots A/B (2026-08-27): mechanism validation, not signal-quality
validation. S_p is now ranked by orion's RAW (unshrunk, unscaled) delta --
using the shrink*kappa-damped magnitude for ranking was the bug that
collapsed n_pred to ~0 for all 300 targets (reports/layer3_npred_simulation.md).
The actual MEAN SHIFT applied still uses the shrink*kappa-scaled delta
(protects NMAE/MSE, per the whole session's kappa investigation) -- only
WHICH genes get called (S_p) and variance-compressed is decoupled from that
damping, per user instruction ("n_pred はハーネスに正解があるので直接最適化できる").

Slot A: S_p = top 100 genes by RAW |delta|
Slot B: S_p = top 500 genes by RAW |delta|

Both scored on Jurkat's real bundle (v2, >=200-cell panel). This measures
whether the sigma-compression CONTROL MECHANISM moves JAC/FID away from
chance and whether NMAE improves from the v4-k015 baseline of 1.398 -- not
whether the underlying orion delta is a good signal (already shown weak,
see reports/transfer_hit_rate.md).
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

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "layer3_ab"
REPORT_PATH = REPO_ROOT / "reports" / "layer3_slots_ab.md"
JURKAT_REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad"
JURKAT_BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "bundle"

KAPPA = 0.3
LAMBDA = 1.0
SIGMA = 0.1
SEED = 2468


def build_prediction(real: ad.AnnData, n_pred_fixed: int | None, seed: int) -> tuple[ad.AnnData, list]:
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]

    # genes/targets are ALREADY Ensembl IDs on the canonical axis (Jurkat/RPE-1's
    # own real.h5ad var_names/target_gene) -- v4.compute_signals expects SYMBOLS
    # (does sym2ens.get() internally) and silently degenerates to all-zero delta
    # for every target when fed Ensembl IDs directly (confirmed: this run's first
    # attempt gave n_called=0 for both slots). Use the Ensembl-native twin instead.
    delta, z, self_log2fc = compute_signals_ensembl(genes, targets)
    resolved = np.ones(len(genes), dtype=bool)  # genes IS the target axis already

    rng_master = np.random.default_rng(seed)
    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl
    n_called_log = []

    for pert in targets:
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False

        d_raw, zg = delta[pert], z[pert]  # RAW, unshrunk, unscaled -- used for ranking S_p
        shrink = (zg**2) / (zg**2 + LAMBDA)
        downstream_log2fc = np.clip(d_raw * shrink * KAPPA, *v4.DOWNSTREAM_LOG2FC_CLIP)  # mean shift (damped)
        apply_mask = resolved & non_self_mask

        if n_pred_fixed is None:
            # Layer 3 OFF: today's unchanged production renderer -- shift+Poisson
            # applied genome-wide (this IS what v4-k015 etc. actually submitted).
            modified = base.copy()
            modified[:, apply_mask] *= 2.0 ** downstream_log2fc[apply_mask][None, :]
            final = rng.poisson(modified).astype(np.float64)
        else:
            # Layer 3 ON, stage 1 (2026-08-27): delta (mean shift + variance
            # compression) applies ONLY within S_p. Non-S_p genes are the
            # bootstrapped real cells AS-IS -- no extra Poisson layer. Confirmed
            # via layer3_mechanism_check.py: an additional Poisson draw on top of
            # already-real counts (E[Poisson(x)]=x, unbiased, but still adds a
            # SECOND noise layer) was itself producing non-S_p median p=0.013
            # (should be ~0.5, uniform-null) and n_real=4956 for a |S_p|=30
            # target -- pure double-noise, not a delta-leakage bug. Removing the
            # redundant resample alone fixed it exactly (n_real=31.1, non-S_p
            # median p=0.520). PDS is expected to diverge from OFF in this stage
            # (accepted per instruction; stage 2 recovers it separately).
            final = base.copy()
            candidate_idx = np.flatnonzero(apply_mask)
            order = candidate_idx[np.argsort(-np.abs(d_raw[candidate_idx]))]  # ranked by RAW delta
            n_pred = min(n_pred_fixed, len(order))
            n_called_log.append(n_pred)
            if n_pred > 0:
                s_p = order[:n_pred]
                shifted = base[:, s_p] * (2.0 ** downstream_log2fc[s_p][None, :])
                mean_shifted = shifted.mean(axis=0, keepdims=True)
                compressed = mean_shifted + SIGMA * (shifted - mean_shifted)
                final[:, s_p] = np.maximum(np.round(compressed), 0.0)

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
    return pred, n_called_log


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("loading Jurkat v2 real data...")
    real = ad.read_h5ad(JURKAT_REAL_PATH)

    lines = ["# Layer 3 slots A/B: mechanism validation on Jurkat\n"]
    lines.append(f"kappa={KAPPA}, lambda={LAMBDA}, sigma={SIGMA}. S_p ranked by orion's RAW |delta| "
                 "(unshrunk, unscaled); mean shift still uses shrink*kappa-damped delta.\n")

    scored = {}
    for n_pred_fixed, label in [(None, "layer3_OFF"), (30, "slotA_top30"), (5, "slotB_top5")]:
        print(f"building {label}...")
        pred, n_called = build_prediction(real, n_pred_fixed, SEED)
        pred_path = OUT_DIR / f"pred_{label}.h5ad"
        pred.write_h5ad(pred_path)
        if n_called:
            lines.append(f"## {label}: n_called across {len(n_called)} perturbations: "
                         f"mean={np.mean(n_called):.1f}, median={np.median(n_called):.0f}\n")
        print(f"scoring {label} against Jurkat's real bundle...")
        s = score_against_bundle(label, pred_path, JURKAT_REAL_PATH, JURKAT_BUNDLE_DIR, OUT_DIR)
        scored[label] = s
        pred_path.unlink()

    lines.append("## Scored (from_baseline / from_replicate)\n")
    lines.append("| metric | OFF fb | A(30) fb | B(5) fb | OFF fr | A(30) fr | B(5) fr |")
    lines.append("|---|---|---|---|---|---|---|")
    metrics = scored["layer3_OFF"]["metric"].tolist() if "metric" in scored["layer3_OFF"].columns else []
    for m in metrics:
        off = scored["layer3_OFF"][scored["layer3_OFF"]["metric"] == m].iloc[0]
        a = scored["slotA_top30"][scored["slotA_top30"]["metric"] == m].iloc[0]
        b = scored["slotB_top5"][scored["slotB_top5"]["metric"] == m].iloc[0]
        lines.append(f"| {m} | {off.get('from_baseline')} | {a.get('from_baseline')} | {b.get('from_baseline')} | "
                      f"{off.get('from_replicate')} | {a.get('from_replicate')} | {b.get('from_replicate')} |")
    lines.append("")

    lines.append("## PDS_cosine cross-check\n")
    lines.append("S_p only changes WITHIN-group variance (group means follow the same delta*kappa shift in "
                 "both slots), so pds_cosine (rank-based on group means) should read nearly IDENTICAL between "
                 "A and B. A meaningful divergence here would mean the implementation is leaking a mean-level "
                 "effect through S_p size, and needs to be found before submitting.\n")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"written {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
