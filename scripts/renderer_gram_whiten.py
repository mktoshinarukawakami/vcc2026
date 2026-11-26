"""Gram-whitening test (2026-08-28), per explicit user instruction, on top of
the selected stage-2 config (lo=1, hi=2, ALPHA_HIGH=0.7, kappa=0.01).

Interpretation of "Gram whitening" (2nd place's published PDS technique, not
independently confirmed against their writeup -- this is a best-faith,
clearly-documented implementation, flagged as such): pds_cosine measures
pairwise cosine similarity among the 300 perturbations' predicted profiles.
If a shared/common noise direction (plausibly: the same weak-|z| genes,
correlated the same way across many perturbations because they all transfer
from the same orion noise model) inflates every pair's cosine similarity,
that directly hurts discrimination. Whitening the (n_perturbations x n_genes)
delta matrix D by its own Gram matrix K=D@D^T removes exactly that shared
structure:

  K_reg = D @ D.T + eps*I
  K_reg = U diag(w) U.T  (eigendecomposition)
  D_white = (U diag(1/sqrt(w)) U.T) @ D          # so D_white @ D_white.T ~= I
  D_white[i] *= ||D[i]|| / ||D_white[i]||        # rescale each row back to
                                                  # its original norm -- only
                                                  # the CORRELATION structure
                                                  # across perturbations
                                                  # changes, not each
                                                  # perturbation's own
                                                  # magnitude budget.

D is built from kappa*raw_delta (same magnitude convention as
renderer_z_branching.py, unshrunk), self-target position zeroed (handled
separately as usual). z (for the variance-branch alpha) is taken from the
ORIGINAL delta computation, unaffected by whitening.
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
from renderer_no_poisson import stochastic_round  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

OUT_DIR_JURKAT = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "gram_whiten"
OUT_DIR_RPE1 = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "gram_whiten"
REPORT_PATH = REPO_ROOT / "reports" / "renderer_gram_whiten.md"

LINES = {
    "Jurkat": {
        "real": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad",
        "bundle": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "bundle",
        "out": OUT_DIR_JURKAT,
    },
    "RPE1": {
        "real": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "real.h5ad",
        "bundle": REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "bundle",
        "out": OUT_DIR_RPE1,
    },
}
LO, HI = 1.0, 2.0
ALPHA_HIGH = 0.7
KAPPA = 0.01
CLIP = (-3.0, 3.0)
EPS_FRAC = 1e-3  # regularization epsilon as a fraction of K's mean diagonal


def gram_whiten(D: np.ndarray) -> np.ndarray:
    K = D @ D.T
    eps = EPS_FRAC * np.mean(np.diag(K))
    K_reg = K + eps * np.eye(K.shape[0])
    w, U = np.linalg.eigh(K_reg)
    w = np.clip(w, 1e-12, None)
    K_inv_sqrt = (U * (1.0 / np.sqrt(w))) @ U.T
    D_white = K_inv_sqrt @ D
    orig_norm = np.linalg.norm(D, axis=1)
    white_norm = np.linalg.norm(D_white, axis=1)
    scale = np.where(white_norm > 0, orig_norm / white_norm, 1.0)
    return D_white * scale[:, None]


def build_prediction(real: ad.AnnData, whiten: bool, seed: int) -> ad.AnnData:
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]

    delta, z, self_log2fc = compute_signals_ensembl(genes, targets)

    # build the (n_targets x n_genes) kappa-scaled delta matrix, self-position zeroed
    D = np.zeros((len(targets), len(genes)))
    for i, t in enumerate(targets):
        d = np.clip(delta[t] * KAPPA, *CLIP)
        gi = gene_pos.get(t)
        if gi is not None:
            d = d.copy()
            d[gi] = 0.0
        D[i] = d

    if whiten:
        print("    whitening delta matrix...")
        D = gram_whiten(D)

    rng_master = np.random.default_rng(seed)
    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl

    for i, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False

        downstream_log2fc = D[i]
        zg = z[pert]
        abs_z = np.abs(zg)

        natural = base.astype(np.float64).copy()
        natural[:, non_self_mask] *= 2.0 ** downstream_log2fc[non_self_mask][None, :]

        alpha = np.where(abs_z >= HI, ALPHA_HIGH, 0.0)
        alpha[~non_self_mask] = 0.0
        group_mean = natural.mean(axis=0, keepdims=True)
        modified = alpha[None, :] * group_mean + (1.0 - alpha[None, :]) * natural

        if gi is not None:
            per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
            per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
            modified[:, gi] = base[:, gi] * (2.0 ** per_cell_log2fc)

        original_total = base.sum(axis=1)
        new_total = modified.sum(axis=1)
        restore_factor = np.where(new_total > 0, original_total / np.maximum(new_total, 1e-12), 1.0)
        modified *= restore_factor[:, None]

        final = stochastic_round(modified, rng)
        rows.append(final)
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.int64)
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


SCORE_METRICS = ["de_wilcoxon_lfc_nmae", "expr_mse_unbiased_capped_norm",
                  "de_wilcoxon_direction_fidelity_yield_raw", "de_wilcoxon_direction_reach_raw",
                  "de_wilcoxon_sig_jaccard", "pds_cosine", "avg_score"]


def main() -> None:
    lines = ["# Gram whitening test: decorrelate the 300-perturbation delta matrix\n"]
    lines.append(f"On top of the selected stage-2 config (lo={LO}, hi={HI}, ALPHA_HIGH={ALPHA_HIGH}, "
                 f"kappa={KAPPA}). See module docstring for the exact whitening definition used "
                 "(a best-faith interpretation, not confirmed against the 2nd-place writeup).\n")

    results = {}
    for line_label, cfg in LINES.items():
        print(f"=== {line_label} ===")
        cfg["out"].mkdir(parents=True, exist_ok=True)
        real = ad.read_h5ad(cfg["real"])
        for cond_label, whiten in [("no_whiten", False), ("gram_whiten", True)]:
            print(f"  {cond_label}...")
            pred = build_prediction(real, whiten=whiten, seed=hash((line_label, cond_label)) % (2**31 - 1))
            pred_path = cfg["out"] / f"pred_{cond_label}.h5ad"
            pred.write_h5ad(pred_path)
            scored = score_against_bundle(cond_label, pred_path, cfg["real"], cfg["bundle"], cfg["out"])
            pred_path.unlink()
            row = {}
            for m in SCORE_METRICS:
                sub = scored[scored["metric"] == m]
                if len(sub):
                    row[f"{m}_fr"] = float(sub["from_replicate"].iloc[0])
            results[(line_label, cond_label)] = row
            print(f"    avg_score(fr)={row.get('avg_score_fr'):.4f}  pds(fr)={row.get('pds_cosine_fr'):.4f}")

    for line_label in LINES:
        lines.append(f"## {line_label}\n")
        lines.append("| condition | avg_score(fr) | nmae(fr) | fid(fr) | reach(fr) | jaccard(fr) | pds(fr) |")
        lines.append("|---|---|---|---|---|---|---|")
        for cond_label in ["no_whiten", "gram_whiten"]:
            row = results[(line_label, cond_label)]
            lines.append(f"| {cond_label} | {row.get('avg_score_fr', float('nan')):.4f} | "
                         f"{row.get('de_wilcoxon_lfc_nmae_fr', float('nan')):.4f} | "
                         f"{row.get('de_wilcoxon_direction_fidelity_yield_raw_fr', float('nan')):.4f} | "
                         f"{row.get('de_wilcoxon_direction_reach_raw_fr', float('nan')):.4f} | "
                         f"{row.get('de_wilcoxon_sig_jaccard_fr', float('nan')):.4f} | "
                         f"{row.get('pds_cosine_fr', float('nan')):.4f} |")
        lines.append("")

    REPORT_PATH.write_text("\n".join(lines))
    print(f"\nwritten {REPORT_PATH}")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
