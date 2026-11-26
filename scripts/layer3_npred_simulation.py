"""Layer 3 n_pred via direct simulation (2026-08-27), replacing the Hill-fit
regression after it collapsed to n_pred=0 for all 184 Jurkat perturbations --
root cause: the Hill fit was calibrated against REAL (unshrunk, full-strength)
||delta|| (13.5-74.7), but the renderer's amplitude is the z-shrunk,
kappa-scaled downstream delta (kappa=0.3) -- an order of magnitude smaller,
so it never cleared the fitted k=36.3 threshold. A regression against an
externally-calibrated scale can't be trusted to transfer across scales;
simulating the actual test the real scorer runs sidesteps the problem
entirely (same units throughout, no calibration-range transfer).

Method (user spec):
  1. Per gene g, per perturbation p: draw n=400 negative-binomial samples from
     the CONTROL distribution (null side), at a FIXED 20k-UMI depth (mean_cpm,
     var_cpm from noise_model.parquet, method-of-moments NB fit, scaled to
     count space at 20k depth).
  2. Draw 400 more from the SAME control distribution x exp(delta_g) (alt
     side, mean-shifted only -- this measures what significance a mean-only
     shift, WITHOUT the Layer 3 variance compression, would achieve; Layer 3
     itself widens the achievable significance beyond this baseline via
     sigma, so this floor is a conservative n_pred estimate that Layer 3's
     variance compression can still hit exactly).
  3. Wilcoxon rank-sum (vectorized normal-approximation z, no tie correction
     -- a conservative simplification: skipping it UNDERSTATES significance
     slightly, erring toward not over-calling, acceptable for a first pass).
  4. BH-correct across the CPM>=5 gate gene set (m determined from the same
     control distribution).
  5. n_real = count(p_adj < 0.05).

Validation: run the SAME simulation on Jurkat/RPE-1 using their OWN real
measured delta and noise model, compare simulated vs their ACTUAL observed
n_real (from real Wilcoxon DE already computed in
eval_bundle_v2/{Jurkat,RPE1}/de.parquet).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from delta_centering_experiment import resolved_mask_for  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "layer3_npred_simulation.md"
DEPTH = 20000.0
N_CELLS = 400
GATE_CPM_MIN = 5.0
KAPPA = 0.3
LAMBDA = 1.0
SEED = 999


def nb_params_from_moments(mean_cpm: np.ndarray, var_cpm: np.ndarray, depth: float) -> tuple[np.ndarray, np.ndarray]:
    """Method-of-moments NB fit at `depth`, from CPM mean/var. Returns (r, p)
    for scipy.stats.nbinom(r, p) with mean=r(1-p)/p. Falls back to a
    near-Poisson (large r) when var<=mean (underdispersed/degenerate)."""
    mean_count = mean_cpm / 1e6 * depth
    var_count = var_cpm / 1e6**2 * depth**2
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(var_count > mean_count, mean_count**2 / np.maximum(var_count - mean_count, 1e-12), 1e6)
    r = np.clip(r, 1e-3, 1e6)
    p = r / (r + mean_count)
    p = np.clip(p, 1e-9, 1.0 - 1e-9)
    return r, p


def vectorized_wilcoxon_p(null_samples: np.ndarray, alt_samples: np.ndarray) -> np.ndarray:
    """(n_cells, n_genes) x2 -> per-gene two-sided normal-approx rank-sum
    p-value. No tie correction (conservative, see module docstring)."""
    n1, n2 = null_samples.shape[0], alt_samples.shape[0]
    combined = np.concatenate([null_samples, alt_samples], axis=0)
    ranks = stats.rankdata(combined, axis=0)
    R1 = ranks[:n1].sum(axis=0)
    mu = n1 * (n1 + n2 + 1) / 2.0
    sigma = np.sqrt(n1 * n2 * (n1 + n2 + 1) / 12.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        z = (R1 - mu) / sigma
    p = 2 * stats.norm.sf(np.abs(z))
    return np.nan_to_num(p, nan=1.0)


def bh_correct(p: np.ndarray) -> np.ndarray:
    m = len(p)
    order = np.argsort(p)
    ranked = p[order] * m / (np.arange(m) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    padj = np.empty(m)
    padj[order] = np.clip(ranked, 0, 1)
    return padj


def simulate_n_real(mean_cpm: np.ndarray, var_cpm: np.ndarray, delta: np.ndarray, rng: np.random.Generator) -> int:
    gate = mean_cpm >= GATE_CPM_MIN
    if gate.sum() == 0:
        return 0
    r, p = nb_params_from_moments(mean_cpm[gate], var_cpm[gate], DEPTH)
    n_gate = gate.sum()
    null_samples = rng.negative_binomial(r[None, :].repeat(N_CELLS, axis=0), p[None, :].repeat(N_CELLS, axis=0))
    alt_mean_shift = 2.0 ** delta[gate]
    r_alt = r * 1.0  # NB shape unchanged; shift the mean via p
    mean_alt = (r_alt * (1 - p) / p) * alt_mean_shift
    p_alt = r_alt / (r_alt + mean_alt)
    p_alt = np.clip(p_alt, 1e-9, 1 - 1e-9)
    alt_samples = rng.negative_binomial(r_alt[None, :].repeat(N_CELLS, axis=0), p_alt[None, :].repeat(N_CELLS, axis=0))
    pvals = vectorized_wilcoxon_p(null_samples.astype(np.float64), alt_samples.astype(np.float64))
    padj = bh_correct(pvals)
    return int((padj < 0.05).sum())


def validate_on_real(label: str, noise_model_path: Path, cell_line: str, de_path: Path, rng: np.random.Generator) -> pd.DataFrame:
    nm = pd.read_parquet(noise_model_path)
    nm = nm[nm["cell_line"] == cell_line]
    axis = resolve_active_axis()
    gene_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    mean_cpm = np.zeros(len(axis.ensembl_ids))
    var_cpm = np.zeros(len(axis.ensembl_ids))
    for r in nm.itertuples(index=False):
        pos = gene_pos.get(r.gene)
        if pos is not None:
            mean_cpm[pos] = r.mean_cpm
            var_cpm[pos] = r.var_cpm

    de = pd.read_parquet(de_path)
    real_n_real = de[de["p_adj"] < 0.05].groupby("target").size()
    all_targets = de["target"].unique()
    real_n_real = real_n_real.reindex(all_targets, fill_value=0)

    # real delta per target, aligned to axis (feature = gene, already Ensembl)
    rows = []
    for t in all_targets:
        sub = de[de["target"] == t]
        delta = np.zeros(len(axis.ensembl_ids))
        for r in sub.itertuples(index=False):
            pos = gene_pos.get(r.feature)
            if pos is not None:
                delta[pos] = r.log2_fold_change
        sim_n = simulate_n_real(mean_cpm, var_cpm, delta, rng)
        rows.append({"target": t, "real_n_real": int(real_n_real[t]), "sim_n_real": sim_n})
    return pd.DataFrame(rows)


def main() -> None:
    rng = np.random.default_rng(SEED)
    lines = ["# Layer 3 n_pred: direct simulation, validated against real Jurkat/RPE-1 DE\n"]
    lines.append(f"n_cells={N_CELLS}, depth={DEPTH}, gate CPM>={GATE_CPM_MIN}, no tie correction (conservative).\n")

    print("=== Validation: Jurkat (own real delta + own noise model) ===")
    val_jurkat = validate_on_real(
        "Jurkat", REPO_ROOT / "data" / "processed" / "nadig" / "noise_model.parquet", "Jurkat",
        REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "de.parquet", rng,
    )
    print(val_jurkat[["real_n_real", "sim_n_real"]].describe())
    corr_j = val_jurkat[["real_n_real", "sim_n_real"]].corr().iloc[0, 1]
    ratio_j = (val_jurkat["sim_n_real"].sum() / max(val_jurkat["real_n_real"].sum(), 1))

    print("=== Validation: RPE-1 (own real delta + own noise model) ===")
    val_rpe1 = validate_on_real(
        "RPE1", REPO_ROOT / "data" / "processed" / "replogle" / "noise_model.parquet", "RPE1",
        REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "de.parquet", rng,
    )
    print(val_rpe1[["real_n_real", "sim_n_real"]].describe())
    corr_r = val_rpe1[["real_n_real", "sim_n_real"]].corr().iloc[0, 1]
    ratio_r = (val_rpe1["sim_n_real"].sum() / max(val_rpe1["real_n_real"].sum(), 1))

    lines.append("## Validation: simulated vs actually-observed real n_real\n")
    lines.append(f"**Jurkat**: correlation={corr_j:.3f}, sum(sim)/sum(real)={ratio_j:.3f}\n")
    lines.append(val_jurkat.describe().to_string())
    lines.append(f"\n**RPE-1**: correlation={corr_r:.3f}, sum(sim)/sum(real)={ratio_r:.3f}\n")
    lines.append(val_rpe1.describe().to_string())
    lines.append("")

    print("\n=== Applying to the 300 official targets (orion-transferred delta, kappa=0.3) ===")
    sym2ens = load_symbol_to_ensembl_reference()
    perts = pd.read_csv(REPO_ROOT / "data" / "external" / "vcc_2026_controls" / "pert_counts.csv")["target_gene"].tolist()
    axis = resolve_active_axis()
    gene_pos_axis = {g: i for i, g in enumerate(axis.ensembl_ids)}

    # Jurkat noise model as the recipient context (context A = Jurkat)
    nm = pd.read_parquet(REPO_ROOT / "data" / "processed" / "nadig" / "noise_model.parquet")
    nm = nm[nm["cell_line"] == "Jurkat"]
    mean_cpm = np.zeros(len(axis.ensembl_ids))
    var_cpm = np.zeros(len(axis.ensembl_ids))
    for r in nm.itertuples(index=False):
        pos = gene_pos_axis.get(r.gene)
        if pos is not None:
            mean_cpm[pos] = r.mean_cpm
            var_cpm[pos] = r.var_cpm

    self_log2fc, delta, z = v4.compute_signals(axis.ensembl_ids, [p for p in perts if p in sym2ens])
    resolved = resolved_mask_for(axis.ensembl_ids)

    n_pred_rows = []
    for pert in perts:
        if pert not in sym2ens:
            n_pred_rows.append({"target": pert, "n_pred": 0})
            continue
        d, zg = delta[pert], z[pert]
        shrink = (zg**2) / (zg**2 + LAMBDA)
        downstream = np.clip(d * shrink * KAPPA, *v4.DOWNSTREAM_LOG2FC_CLIP)
        downstream = np.where(resolved, downstream, 0.0)
        n_pred = simulate_n_real(mean_cpm, var_cpm, downstream, rng)
        n_pred_rows.append({"target": pert, "n_pred": n_pred})

    n_pred_df = pd.DataFrame(n_pred_rows)
    n_pred_df.to_csv(REPO_ROOT / "reports" / "layer3_npred_300targets.csv", index=False)
    lines.append("## n_pred distribution across the 300 official targets (Jurkat/context-A recipient)\n")
    lines.append(n_pred_df["n_pred"].describe().to_string())
    lines.append("")
    n_lt10 = int((n_pred_df["n_pred"] < 10).sum())
    lines.append(f"**n_pred < 10 (effectively no response): {n_lt10}/300** "
                 f"(spec-implied expectation: 39-91/300)\n")
    lines.append(n_pred_df["n_pred"].value_counts(bins=[0, 10, 50, 100, 500, 1000, 100000]).sort_index().to_string())
    lines.append("")

    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")
    print(f"\nn_pred<10: {n_lt10}/300")
    print(n_pred_df["n_pred"].describe())


if __name__ == "__main__":
    main()
