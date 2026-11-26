"""Three verifications requested after delta-centering was ruled out
mathematically (delta_centering_exact.py): does the orion->target transfer
ITSELF explain de_wilcoxon_lfc_nmae going above 1.0 (which a merely-imprecise
but zero-mean prediction cannot do -- nmae=1.0 is exactly what lfc_pred=0
scores), using vcc2025's REAL H1 test-set ground truth (100 real held-out
targets, real measured perturbed + control cells -- unlike VCC2026's A/B/C,
where only control cells are ever downloadable).

Caveat carried over from user feedback: H1 is the 2025 challenge line, not
one of VCC2026's three (different, undisclosed) A/B/C lines. Absolute
metric values here do not transfer to A/B/C. Whether cross-line transfer
of orion's downstream signal works AT ALL, and which direction to move
kappa/lambda, does.

1. Reference-side compositional structure: log2(real target-group mean CPM /
   real NTC-group mean CPM) computed DIRECTLY from real measured cells (no
   prediction involved at all), gate-eligible (NTC CPM>=5) non-target genes,
   median/positive% -- compare to our prediction's own +0.04/63% median/
   positive found in delta_centering_exact.py's condition C.
2+3. Build v4-style renderer predictions (self_log2fc per-cell noise +
   z-shrunk kappa-scaled downstream delta + per-cell exact touched-subset
   renormalization, i.e. the mathematically-clean version from
   delta_centering_exact.py) for these same 100 real targets, using real NTC
   cells as the base and matching real cell counts (100/target), across a
   kappa grid (fixed lambda=1.0, matching what A/B/C actually used) and then
   a lambda grid (fixed kappa at a representative middle point). Score each
   via the REAL cell-eval2 vcc2026 preset against real H1 ground truth and
   read off de_wilcoxon_lfc_nmae (and the other 5 metrics) directly --
   no re-implementation of the scoring logic, no approximation.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from delta_centering_experiment import resolved_mask_for  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference  # noqa: E402

REAL_PATH = REPO_ROOT / "data" / "interim" / "local_ab_test" / "real_test_subsample.h5ad"
OUT_DIR = REPO_ROOT / "data" / "interim" / "h1_transfer_verification"
REPORT_PATH = REPO_ROOT / "reports" / "h1_transfer_verification.md"
GATE_CPM_MIN = 5.0
CELLS_PER_TARGET = 100


def verification1(real: ad.AnnData) -> dict:
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    ntc_total = ntc_X.sum(axis=1, keepdims=True)
    ntc_cpm = (ntc_X / np.maximum(ntc_total, 1.0) * 1e6).mean(axis=0)
    gate_mask = ntc_cpm >= GATE_CPM_MIN

    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    all_lfc = []
    for t in targets:
        mask = (real.obs["target_gene"] == t).to_numpy()
        X = np.asarray(real.X[mask].todense() if hasattr(real.X, "todense") else real.X[mask], dtype=np.float64)
        total = X.sum(axis=1, keepdims=True)
        cpm = (X / np.maximum(total, 1.0) * 1e6).mean(axis=0)
        lfc = np.log2((cpm + 1e-9) / (ntc_cpm + 1e-9))
        non_self = np.ones(len(genes), dtype=bool)
        if t in gene_pos:
            non_self[gene_pos[t]] = False
        m = non_self & gate_mask
        all_lfc.append(lfc[m])
    arr = np.concatenate(all_lfc)
    return {
        "n": len(arr),
        "median": float(np.median(arr)),
        "p5": float(np.percentile(arr, 5)),
        "p95": float(np.percentile(arr, 95)),
        "frac_positive": float((arr > 0).mean()),
    }


def build_v4style_prediction(real: ad.AnnData, kappa: float, lam: float, seed: int) -> ad.AnnData:
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]

    orig_lambda = v4.LAMBDA
    v4.LAMBDA = lam
    try:
        self_log2fc, delta, z = v4.compute_signals(genes, targets)
    finally:
        v4.LAMBDA = orig_lambda
    resolved = resolved_mask_for(genes)

    rng_master = np.random.default_rng(seed)
    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl

    for pert in targets:
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False

        combined = np.zeros((n, len(genes)))
        touched = np.zeros(len(genes), dtype=bool)
        if gi is not None:
            per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
            per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
            combined[:, gi] = per_cell_log2fc
            touched[gi] = True

        d, zg = delta[pert], z[pert]
        shrink = (zg**2) / (zg**2 + lam)
        downstream_log2fc = np.clip(d * shrink * kappa, *v4.DOWNSTREAM_LOG2FC_CLIP)
        apply_mask = resolved & non_self_mask
        combined[:, apply_mask] = downstream_log2fc[apply_mask][None, :]
        touched |= apply_mask

        base_t = base[:, touched]
        lin = 2.0 ** combined[:, touched]
        weighted_lin_sum = (base_t * lin).sum(axis=1)
        base_t_sum = base_t.sum(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            m_cell = np.where(base_t_sum > 0, np.log2(weighted_lin_sum / np.maximum(base_t_sum, 1e-300)), 0.0)
        final = base.copy()
        final[:, touched] = base_t * (2.0 ** (combined[:, touched] - m_cell[:, None]))

        noisy = rng.poisson(final).astype(np.int64)
        rows.append(noisy)
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.float32)
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def run_and_get_nmae(pred: ad.AnnData, real_path: Path, outdir: Path) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    pred_path = outdir / "pred.h5ad"
    pred.write_h5ad(pred_path)
    subprocess.run(
        ["uv", "run", "cell-eval2", "run", "-ap", str(pred_path), "-ar", str(real_path),
         "--preset", "vcc2026", "--pert-col", "target_gene", "--control", "non-targeting",
         "--input-type", "counts", "-o", str(outdir)],
        check=True, cwd=REPO_ROOT,
    )
    agg = pd.read_csv(outdir / "agg_results.csv")
    row = agg[agg["statistic"] == "median"].iloc[0]
    row_mean = agg[agg["statistic"] == "mean"].iloc[0]
    pred_path.unlink()
    return {
        "nmae_median": float(row["de_wilcoxon_lfc_nmae"]),
        "nmae_mean": float(row_mean["de_wilcoxon_lfc_nmae"]),
        "pds_median": float(row["pds_cosine"]),
        "fid_median": float(row["de_wilcoxon_direction_fidelity_yield_raw"]),
        "reach_median": float(row["de_wilcoxon_direction_reach_raw"]),
        "jac_median": float(row["de_wilcoxon_sig_jaccard"]),
        "mse_norm_mean": float(row_mean["expr_mse_unbiased_capped_norm"]) if not pd.isna(row_mean["expr_mse_unbiased_capped_norm"]) else None,
    }


def main() -> None:
    print("loading real H1 test-set ground truth...")
    real = ad.read_h5ad(REAL_PATH)
    print(real)

    print("\n=== Verification 1: reference-side compositional structure (real data only) ===")
    v1 = verification1(real)
    print(v1)

    lines = ["# H1 transfer verification\n"]
    lines.append("## Verification 1: real-data compositional structure (no prediction involved)\n")
    lines.append(f"gate-eligible (NTC CPM>={GATE_CPM_MIN}) non-target genes, pooled over 100 real targets: {v1}\n")
    lines.append(f"Compare to our v4-style prediction's condition-C median +0.0403 / positive 63.1% "
                 f"(A/B/C context, delta_centering_exact.py).\n")

    print("\n=== Verification 2+3: kappa sweep (lambda=1.0, matches A/B/C submission) ===")
    kappa_grid = [0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 0.75, 1.0]
    kappa_results = []
    for kappa in kappa_grid:
        pred = build_v4style_prediction(real, kappa=kappa, lam=1.0, seed=1000 + int(kappa * 1000))
        res = run_and_get_nmae(pred, REAL_PATH, OUT_DIR / f"kappa_{kappa}")
        res["kappa"] = kappa
        kappa_results.append(res)
        print(kappa, res)

    lines.append("## Verification 2+3a: kappa sweep (lambda=1.0)\n")
    lines.append("| kappa | nmae_median | nmae_mean | pds_median | fid_median | reach_median | jac_median | mse_norm_mean |")
    lines.append("|---|---|---|---|---|---|---|---|")
    for r in kappa_results:
        lines.append(f"| {r['kappa']} | {r['nmae_median']:.4f} | {r['nmae_mean']:.4f} | {r['pds_median']:.4f} | "
                      f"{r['fid_median']:.4f} | {r['reach_median']:.4f} | {r['jac_median']:.4f} | {r['mse_norm_mean']} |")
    lines.append("")

    print("\n=== Verification 3b: lambda sweep (kappa=0.3) ===")
    lambda_grid = [0.1, 0.25, 1.0, 4.0, 16.0]
    lambda_results = []
    for lam in lambda_grid:
        pred = build_v4style_prediction(real, kappa=0.3, lam=lam, seed=2000 + int(lam * 100))
        res = run_and_get_nmae(pred, REAL_PATH, OUT_DIR / f"lambda_{lam}")
        res["lambda"] = lam
        lambda_results.append(res)
        print(lam, res)

    lines.append("## Verification 3b: lambda sweep (kappa=0.3)\n")
    lines.append("| lambda | nmae_median | nmae_mean | pds_median | fid_median | reach_median | jac_median | mse_norm_mean |")
    lines.append("|---|---|---|---|---|---|---|---|")
    for r in lambda_results:
        lines.append(f"| {r['lambda']} | {r['nmae_median']:.4f} | {r['nmae_mean']:.4f} | {r['pds_median']:.4f} | "
                      f"{r['fid_median']:.4f} | {r['reach_median']:.4f} | {r['jac_median']:.4f} | {r['mse_norm_mean']} |")
    lines.append("")

    lines.append("## Also on record from an earlier session (data/interim/local_ab_test/out_*), same real H1 ground truth\n")
    lines.append("Simpler renderer (no z-shrink, no restore, kappa fixed at raw full strength):\n")
    lines.append("| strategy | nmae_median | nmae_mean | pds_median |")
    lines.append("|---|---|---|---|")
    for d in ["out_noise", "out_self_only", "out_full_profile", "out_full_profile_filtered", "out_full_profile_cpm_gated"]:
        try:
            agg = pd.read_csv(REPO_ROOT / "data" / "interim" / "local_ab_test" / d / "agg_results.csv")
            med = agg[agg["statistic"] == "median"].iloc[0]
            mean = agg[agg["statistic"] == "mean"].iloc[0]
            lines.append(f"| {d} | {med['de_wilcoxon_lfc_nmae']:.4f} | {mean['de_wilcoxon_lfc_nmae']:.4f} | {med['pds_cosine']:.4f} |")
        except Exception as e:
            lines.append(f"| {d} | ERROR: {e} | | |")
    lines.append("")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"\nwritten {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
