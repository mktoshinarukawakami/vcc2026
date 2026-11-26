"""Coverage/sigma-injection verification (2026-09-05), per external "top-team
memo" the user relayed: the FID collapse we've now seen twice (clip1.0
production -0.0736, bound_anchor qmatch -0.357 real) is diagnosed as a
COVERAGE problem, not a precision problem -- fidelity_yield_raw = k / max(n_pred,
n_conf) (confirmed exact formula in cell_eval2/metrics/direction.py:776), so if
our own n_pred (genes OUR Wilcoxon recompute calls significant) sits far below
the reference's n_conf ("confident budget", reported ~253-272), yield is capped
by coverage alone regardless of sign/magnitude accuracy.

Their proposed fix: for each target, take the genes passing the DE recipe's own
control-CPM gate (mean control CPM >= 5, matching zramp_inflation.GATE_CPM_MIN /
CLAUDE.md's de_recipe step 2) with the most-negative POST-TRANSFORM delta (top
254 of those), and inject controlled extra between-cell dispersion (sigma=1.5)
into those genes' per-cell allocation ONLY, while holding each gene's column
total exactly fixed (so pseudobulk mean, hence PDS/MSE, is untouched). sigma=0
(no touch) everywhere else.

IMPORTANT PRIOR-ART RISK (found in reports/self_best_checksums.md +
memory vcc2026_backbone_mechanism_confirmed.md, resample_mix 2026-09-01/02):
the SAME general class of mechanism (group-mean-preserving cell-level count
redistribution) was already implemented once (`sparsity_release.release_sparsity`,
uniform multinomial on a magnitude-selected called set) and REGRESSED the real
leaderboard despite an near-identical harness signal (PDS bit-identical, FID/JAC
up, REACH down -- all confirmed in the direction the harness predicted) because
NMAE got MEANINGFULLY WORSE in production in a way the harness never showed.
cell_eval2's own MSE docstring explains why a *sibling* metric can move despite
group-mean invariance: its "unbiased" correction is jackknife/per-cell-variance
based. The mechanistically identical explanation for NMAE: CLAUDE.md's DE recipe
computes log2FC from the ARITHMETIC MEAN of PER-CELL CPM (not a total-count
ratio) -- so redistributing one gene's counts across cells, even holding THAT
gene's column sum fixed, changes each touched cell's own total library size and
therefore shifts the CPM normalization denominator for every OTHER gene in that
cell. "Column total invariant" only protects the touched gene's own contribution
to the group mean; it does NOT protect other genes' CPM means from a per-cell
library-size perturbation.

This script's injection mechanism is therefore written to close BOTH loopholes:
1. touched genes get log-normal-noised multinomial reallocation (extra sigma
   dispersion on top of the render's own existing per-cell shape), each
   touched gene's OWN column total held exactly fixed (as before), AND
2. every OTHER (non-touched) gene in a cell is rescaled by a per-cell factor
   that exactly restores that cell's ORIGINAL total UMI count (summed across
   ALL genes) -- so no other gene's CPM normalization denominator moves at
   all, not just the touched genes' own means.

Verification harness: build a baseline oracle-delta prediction (real Jurkat/
RPE1 lfc at sign_accuracy=0.487, matching measured orion-transfer noise --
reuses sign_accuracy_fid_reach_simulation.py's construction) with and without
this injection, sweep n_genes_sigma in {150, 254, 400}, and check:
  - PDS bit-identical (to float64 precision)
  - MSE raw changes at float64-epsilon level only
  - NMAE raw movement (the metric that burned resample_mix -- must NOT be
    silently ignored this time)
  - FID / REACH / sig_jaccard movement
No submission slot used.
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
from build_evaluation_bundle import score_against_bundle  # noqa: E402
from sign_accuracy_fid_reach_simulation import build_oracle_delta_matrix  # noqa: E402

GATE_CPM_MIN = 5.0
SIGN_ACCURACY = 0.487  # measured orion-transfer realistic baseline
SIGMA = 1.5
N_GENES_SWEEP = [150, 254, 400]
SEED = 313131

LINES = {
    "Jurkat": dict(
        real=REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad",
        bundle=REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "bundle",
        de=REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "de.parquet",
    ),
    "RPE1": dict(
        real=REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "real.h5ad",
        bundle=REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "bundle",
        de=REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "de.parquet",
    ),
}
OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "sigma_injection"
REPORT_PATH = REPO_ROOT / "reports" / "coverage_sigma_injection.md"


def build_baseline(real: ad.AnnData, real_de: pd.DataFrame, seed: int):
    """Oracle delta at SIGN_ACCURACY, rendered plain (no injection). Returns
    (X int array, target_col list, delta dict, ntc_cpm array, gene_pos)."""
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                        dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    ntc_bulk = ntc_X.sum(0)
    ntc_cpm = ntc_bulk / max(ntc_bulk.sum(), 1.0) * 1e6
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]

    rng_master = np.random.default_rng(seed)
    delta, n_sig, n_flip = build_oracle_delta_matrix(real_de, genes, targets, SIGN_ACCURACY, rng_master)

    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl
    row_target_idx = [-1] * n_ctrl  # -1 = control, else index into `targets`
    for ti, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        d = np.clip(delta[pert], -3.0, 3.0)
        delta[pert] = d  # keep the CLIPPED (post-transform) version for ranking
        modified = base * (2.0 ** d[None, :])
        final = rng.poisson(modified).astype(np.int64)
        rows.append(final)
        target_col += [pert] * n
        row_target_idx += [ti] * n

    X = np.vstack(rows).astype(np.int64)
    return X, target_col, row_target_idx, targets, delta, ntc_cpm, gene_pos


def inject_sigma(X: np.ndarray, target_col: list[str], row_target_idx: list[int], targets: list[str],
                  delta: dict[str, np.ndarray], ntc_cpm: np.ndarray, gene_pos: dict,
                  n_genes_sigma: int, sigma: float, rng: np.random.Generator) -> np.ndarray:
    """Per target block: pick top n_genes_sigma most-negative-delta, CPM-gated
    genes; log-normal-noise their per-cell allocation (own column total fixed);
    then rescale every OTHER gene in each touched cell so that cell's TOTAL
    count (all genes) is restored exactly -- closing the per-cell CPM
    normalization loophole (see module docstring)."""
    n_genes = X.shape[1]
    gate = ntc_cpm >= GATE_CPM_MIN
    out = X.astype(np.float64).copy()
    row_target_idx = np.asarray(row_target_idx)

    for ti, pert in enumerate(targets):
        rows = np.flatnonzero(row_target_idx == ti)
        if rows.size == 0:
            continue
        d = delta[pert]
        eligible = gate.copy()
        gi = gene_pos.get(pert)
        if gi is not None:
            eligible[gi] = False
        eligible_idx = np.flatnonzero(eligible)
        if eligible_idx.size == 0:
            continue
        order = np.argsort(d[eligible_idx])  # ascending -> most negative first
        k = min(n_genes_sigma, eligible_idx.size)
        touched_idx = eligible_idx[order[:k]]
        if touched_idx.size == 0:
            continue

        block = out[rows][:, touched_idx]  # (n_cells, k)
        n_cells = block.shape[0]
        orig_cell_total = out[rows].sum(axis=1)  # (n_cells,) BEFORE any change this block

        new_block = np.empty_like(block)
        for j in range(touched_idx.size):
            col = block[:, j]
            total = int(round(col.sum()))
            if total <= 0:
                new_block[:, j] = col
                continue
            base_share = col + 1e-6
            base_share = base_share / base_share.sum()
            noise = np.exp(rng.normal(0.0, sigma, size=n_cells))
            share = base_share * noise
            share = share / share.sum()
            new_block[:, j] = rng.multinomial(total, share)

        out[np.ix_(rows, touched_idx)] = new_block
        diff_total = (new_block - block).sum(axis=1)  # (n_cells,) net change in this cell's total

        other_mask = np.ones(n_genes, dtype=bool)
        other_mask[touched_idx] = False
        other_before = out[rows][:, other_mask].sum(axis=1)  # AFTER touched-gene overwrite, others unchanged yet
        target_other_total = orig_cell_total - new_block.sum(axis=1)
        scale = np.where(other_before > 0, target_other_total / np.maximum(other_before, 1e-9), 1.0)
        block_other = out[np.ix_(rows, np.flatnonzero(other_mask))]
        out[np.ix_(rows, np.flatnonzero(other_mask))] = block_other * scale[:, None]

    return np.maximum(np.round(out), 0.0).astype(np.int64)


def run_line(line: str, cfg: dict) -> list[dict]:
    print(f"\n=== {line} ===")
    real = ad.read_h5ad(cfg["real"])
    real_de = pd.read_parquet(cfg["de"])
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    genes = list(real.var_names)

    X0, target_col, row_target_idx, targets, delta, ntc_cpm, gene_pos = build_baseline(real, real_de, seed=SEED)
    obs = pd.DataFrame({"target_gene": target_col})

    rows = []
    for label, X in [("baseline", X0)] + [
        (f"sigma_n{n}", inject_sigma(X0, target_col, row_target_idx, targets, delta, ntc_cpm, gene_pos,
                                      n, SIGMA, np.random.default_rng(SEED + n)))
        for n in N_GENES_SWEEP
    ]:
        pred = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
        pred_path = OUT_DIR / f"{line}_{label}.h5ad"
        pred.write_h5ad(pred_path)
        run_label = f"{line}_{label}"
        score_against_bundle(run_label, pred_path, cfg["real"], cfg["bundle"], OUT_DIR)
        run_dir = OUT_DIR / f"run_{run_label}"
        agg = pd.read_csv(run_dir / "agg_results.csv")
        mean_row = agg[agg["statistic"] == "mean"].iloc[0]
        row = {
            "line": line, "config": label,
            "nmae_raw": mean_row["de_wilcoxon_lfc_nmae"],
            "pds_cosine": mean_row["pds_cosine"],
            "reach_raw": mean_row["de_wilcoxon_direction_reach_raw"],
            "fid_raw": mean_row["de_wilcoxon_direction_fidelity_yield_raw"],
            "sig_jaccard_raw": mean_row["de_wilcoxon_sig_jaccard"],
        }
        for mse_col in ("expr_mse_unbiased_capped_raw", "expr_mse_unbiased_raw"):
            if mse_col in agg.columns:
                row[mse_col] = mean_row[mse_col]
        rows.append(row)
        pred_path.unlink()
        print(f"  {label}: nmae={row['nmae_raw']:.4f} pds={row['pds_cosine']:.6f} "
              f"fid={row['fid_raw']:.4f} reach={row['reach_raw']:.4f} jac={row['sig_jaccard_raw']:.4f}")

    return rows


def main() -> None:
    all_rows = []
    for line, cfg in LINES.items():
        all_rows += run_line(line, cfg)

    df = pd.DataFrame(all_rows)
    baseline = df[df["config"] == "baseline"].set_index("line")
    lines_out = ["# Coverage / sigma-injection verification (Jurkat + RPE1 harness)\n"]
    lines_out.append(f"sigma={SIGMA}, sign_accuracy={SIGN_ACCURACY} (oracle delta at measured orion-transfer noise), "
                     f"gate=control CPM>={GATE_CPM_MIN}, n_genes swept={N_GENES_SWEEP}.\n")
    lines_out.append(df.to_string(index=False))
    lines_out.append("")

    lines_out.append("\n## Invariance checks (vs baseline, same line)\n")
    for line in LINES:
        b = baseline.loc[line]
        for _, r in df[(df["line"] == line) & (df["config"] != "baseline")].iterrows():
            dpds = r["pds_cosine"] - b["pds_cosine"]
            dmse = r.get("expr_mse_unbiased_capped_raw", np.nan) - b.get("expr_mse_unbiased_capped_raw", np.nan)
            dnmae = r["nmae_raw"] - b["nmae_raw"]
            dfid = r["fid_raw"] - b["fid_raw"]
            dreach = r["reach_raw"] - b["reach_raw"]
            djac = r["sig_jaccard_raw"] - b["sig_jaccard_raw"]
            lines_out.append(f"- {line} {r['config']}: dPDS={dpds:.3e}  dMSE={dmse:.3e}  "
                             f"dNMAE={dnmae:+.4f}  dFID={dfid:+.4f}  dREACH={dreach:+.4f}  dJAC={djac:+.4f}")

    text = "\n".join(lines_out)
    REPORT_PATH.write_text(text)
    print(f"\nwritten {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
