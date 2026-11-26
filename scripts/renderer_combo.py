"""PDS-focused combo test (2026-08-28), per explicit user instruction after
reports/pert_correlation_structure.md confirmed the root cause directly:
predicted delta vectors are far MORE inter-correlated than real biology
(Jurkat mean pairwise cosine 0.620 predicted vs 0.088 real; RPE-1 0.526 vs
0.092) -- the 300 profiles look too similar to each other for a rank-based
metric to discriminate, independent of kappa/delta scale (cosine is
scale-invariant, confirmed by the user's own reasoning).

Three levers, all operating on cross-perturbation STRUCTURE (not kappa):
  whiten:      Gram-whiten the kappa-scaled delta matrix across perturbations
               (scripts/renderer_gram_whiten.py's method) -- ALREADY showed a
               real effect on RPE-1 pds (-0.057 -> 0.136, exceeds the 2*std
               noise bar). Re-measured here with multiple seeds on BOTH lines.
  sharpen:     d -> sign(d)*|d|^1.5 applied to the RAW delta (pre-kappa, where
               the value range is large enough for the exponent to matter --
               applying it post-kappa-clip would crush nearly everything
               toward zero given kappa=0.01's tiny scale).
  shared_base: use ONE shared bootstrap draw of 400 cells for ALL
               perturbations in a line (instead of each perturbation drawing
               its own 400 independently) -- removes cross-perturbation
               bootstrap-composition variance as a confound. Checked against
               BOTH pds and expr_mse (user's own caveat: this shrinks the
               replicate-variance term B, needs simultaneous MSE check).

Pipeline order per condition: raw delta -> [sharpen] -> kappa*clip ->
[whiten] -> z-branch variance compression -> self-KD -> library restore ->
stochastic round.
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
from group_alloc_round import group_alloc_round  # noqa: E402
from renderer_gram_whiten import gram_whiten  # noqa: E402
from renderer_no_poisson import stochastic_round  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402

LINE = sys.argv[1] if len(sys.argv) > 1 else "Jurkat"
COND = sys.argv[2] if len(sys.argv) > 2 else "baseline"  # baseline|whiten|sharpen|shared_base|combo
SEEDS = [int(s) for s in sys.argv[3].split(",")] if len(sys.argv) > 3 else [11]

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / f"combo_{COND}"
REPORT_PATH = REPO_ROOT / "reports" / f"renderer_combo_{LINE}_{COND}.md"
REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"

LO, HI, ALPHA_HIGH, KAPPA, CLIP = 1.0, 2.0, 0.7, 0.01, (-3.0, 3.0)
SCORE_METRICS = ["de_wilcoxon_lfc_nmae", "expr_mse_unbiased_capped_norm",
                  "de_wilcoxon_direction_fidelity_yield_raw", "de_wilcoxon_direction_reach_raw",
                  "de_wilcoxon_sig_jaccard", "pds_cosine", "avg_score"]

WHITEN = COND in ("whiten", "combo", "whiten_galloc")
SHARPEN = COND in ("sharpen", "combo")
SHARED_BASE = COND in ("shared_base", "combo")
GROUP_ALLOC = COND in ("group_alloc", "whiten_galloc")
ROUND_FN = group_alloc_round if GROUP_ALLOC else stochastic_round


def build_prediction(real: ad.AnnData, seed: int) -> ad.AnnData:
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]

    delta, z, self_log2fc = compute_signals_ensembl(genes, targets)
    rng_master = np.random.default_rng(seed)

    # build (n_targets x n_genes) kappa-scaled (+ optional sharpen, self zeroed) delta matrix
    D = np.zeros((len(targets), len(genes)))
    for i, t in enumerate(targets):
        raw = delta[t]
        if SHARPEN:
            raw = np.sign(raw) * np.abs(raw) ** 1.5
        d = np.clip(raw * KAPPA, *CLIP)
        gi = gene_pos.get(t)
        if gi is not None:
            d = d.copy()
            d[gi] = 0.0
        D[i] = d
    if WHITEN:
        D = gram_whiten(D)

    shared_idx = None
    if SHARED_BASE:
        shared_rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        # use the largest n across targets for the shared pool, subsample per-target below
        max_n = max(int((real.obs["target_gene"] == t).sum()) for t in targets)
        shared_idx = shared_rng.choice(n_ctrl, size=max(max_n, 400), replace=False)

    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl

    for i, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        if SHARED_BASE:
            idx = shared_idx[:n]
        else:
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

        final = ROUND_FN(modified, rng)
        rows.append(final)
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.int64)
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    real = ad.read_h5ad(REAL_PATH)
    print(f"[{LINE}/{COND}] whiten={WHITEN} sharpen={SHARPEN} shared_base={SHARED_BASE} seeds={SEEDS}")

    rows = []
    for seed in SEEDS:
        print(f"  seed={seed}...")
        pred = build_prediction(real, seed=seed)
        pred_path = OUT_DIR / f"pred_s{seed}.h5ad"
        pred.write_h5ad(pred_path)
        scored = score_against_bundle(f"s{seed}", pred_path, REAL_PATH, BUNDLE_DIR, OUT_DIR)
        pred_path.unlink()
        row = {"seed": seed}
        for m in SCORE_METRICS:
            sub = scored[scored["metric"] == m]
            if len(sub):
                row[m] = float(sub["from_replicate"].iloc[0])
        rows.append(row)
        print(f"    avg_score={row.get('avg_score'):.4f}  pds={row.get('pds_cosine'):.4f}  "
              f"mse={row.get('expr_mse_unbiased_capped_norm'):.4f}")

    df = pd.DataFrame(rows)
    df.to_csv(REPO_ROOT / "reports" / f"renderer_combo_{LINE}_{COND}.csv", index=False)
    lines = [f"# Combo test: {LINE} / {COND} (whiten={WHITEN}, sharpen={SHARPEN}, shared_base={SHARED_BASE})\n"]
    lines.append(df.to_string(index=False))
    lines.append("")
    lines.append("| metric | mean | std |")
    lines.append("|---|---|---|")
    for m in SCORE_METRICS:
        lines.append(f"| {m} | {df[m].mean():.4f} | {df[m].std():.4f} |")
    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")


if __name__ == "__main__":
    main()
