"""Task 1 (2026-08-25): sweep a global scalar kappa on top of the v4
CPM-gated orion transfer signal, and check that pds_cosine is invariant to
kappa (cosine similarity is scale-invariant under any positive scalar
multiplication of the delta vector -- if pds_cosine moves with kappa, that's
a bug in the local prediction-building pipeline, most likely the Poisson
resampling step changing the predicted profile's SNR as kappa changes the
mean, not just a "pure" delta scaling).

kappa scales the log2fc vector BEFORE exponentiating:
    jittered *= 2 ** (kappa * log2fc_vector)
kappa=0 -> no perturbation signal (equivalent to the "noise" strategy).
kappa=1 -> the orion-measured effect as-is (equivalent to
           "full_profile_cpm_gated" from the earlier A/B/C test).

Resumable: skips any kappa already present in the output CSV.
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
from local_ab_test_kd_strategies import OUT_DIR  # noqa: E402

from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

SEED = 7
CPM_MIN = 5.0
KAPPA_VALUES = np.round(np.arange(0.0, 1.55, 0.05), 2)
RESULTS_CSV = REPO_ROOT / "reports" / "kappa_sweep.csv"
WORK_DIR = REPO_ROOT / "data" / "interim" / "kappa_sweep"


def compute_cpm_gated_vectors(genes: list[str], targets_ensembl: dict[str, str]) -> dict[str, np.ndarray]:
    pb = pd.read_parquet(REPO_ROOT / "data" / "processed" / "orion" / "pseudobulk.parquet")
    axis = resolve_active_axis()
    gene_pos_axis = {g: i for i, g in enumerate(axis.ensembl_ids)}
    sym2ens_local = load_symbol_to_ensembl_reference()

    panel_to_orion = np.full(len(genes), -1, dtype=np.int64)
    for i, g in enumerate(genes):
        ens = sym2ens_local.get(g)
        if ens is not None and ens in gene_pos_axis:
            panel_to_orion[i] = gene_pos_axis[ens]
    resolved_mask = panel_to_orion >= 0

    ntc_rows = {(r.cell_line, r.context): r for r in pb[pb["target_gene"] == "non-targeting"].itertuples(index=False)}

    vectors: dict[str, np.ndarray] = {}
    for sym, ens in targets_ensembl.items():
        rows = pb[(pb["target_gene"] == ens) & (pb["kd_quality"].isin(["pass", "fail"]))]
        if rows.empty:
            continue
        per_log2fc, per_ntc_cpm = [], []
        for r in rows.itertuples(index=False):
            ntc = ntc_rows.get((r.cell_line, r.context))
            if ntc is None:
                continue
            cpm_t = np.asarray(r.counts, dtype=np.float64) / max(r.total_umi, 1) * 1e6
            cpm_c = np.asarray(ntc.counts, dtype=np.float64) / max(ntc.total_umi, 1) * 1e6
            per_log2fc.append(np.log2((cpm_t + 1e-9) / (cpm_c + 1e-9)))
            per_ntc_cpm.append(cpm_c)
        if not per_log2fc:
            continue
        avg_log2fc = np.mean(per_log2fc, axis=0)
        avg_ntc_cpm = np.mean(per_ntc_cpm, axis=0)
        out_vec = np.zeros(len(genes), dtype=np.float64)
        gate = avg_ntc_cpm[panel_to_orion[resolved_mask]] > CPM_MIN
        vals = avg_log2fc[panel_to_orion[resolved_mask]]
        out_vec[resolved_mask] = np.where(gate, vals, 0.0)
        vectors[sym] = out_vec
    return vectors


def build_prediction_kappa(real_test: ad.AnnData, vectors: dict[str, np.ndarray], kappa: float, seed: int) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    ntc_mask = (real_test.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = real_test.X[ntc_mask]
    n_ctrl = ntc_X.shape[0]
    genes = list(real_test.var_names)

    targets = [t for t in real_test.obs["target_gene"].unique() if t != "non-targeting"]
    rows, target_col = [ntc_X], ["non-targeting"] * n_ctrl
    for t in targets:
        n = int((real_test.obs["target_gene"] == t).sum())
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].astype(np.float64)
        factors = rng.lognormal(mean=0.0, sigma=0.15, size=n)
        jittered = base * factors[:, None]
        if t in vectors:
            vec = np.clip(vectors[t], -3.0, 3.0)
            jittered *= 2.0 ** (kappa * vec)[None, :]
        noisy = rng.poisson(jittered).astype(np.int64)
        rows.append(noisy)
        target_col += [t] * n

    X = np.vstack(rows).astype(np.float32)
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def run_and_score(pred_path: Path, real_path: Path, outdir: Path) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        ["uv", "run", "cell-eval2", "run", "-ap", str(pred_path), "-ar", str(real_path),
         "--preset", "vcc2026", "--pert-col", "target_gene", "--control", "non-targeting",
         "--input-type", "counts", "-o", str(outdir)],
        check=True, cwd=REPO_ROOT, capture_output=True,
    )
    subprocess.run(
        ["uv", "run", "cell-eval2", "score", "--user-agg", str(outdir / "agg_results.csv"),
         "--scale", "low-random_high-1_v10", "-o", str(outdir / "scored.csv")],
        check=True, cwd=REPO_ROOT, capture_output=True,
    )
    scored = pd.read_csv(outdir / "scored.csv")
    return dict(zip(scored["metric"], scored["low-random_high-1_v10"]))


def main() -> None:
    WORK_DIR.mkdir(parents=True, exist_ok=True)
    real_test = ad.read_h5ad(OUT_DIR / "real_test_subsample.h5ad")
    real_path = OUT_DIR / "real_test_subsample.h5ad"
    genes = list(real_test.var_names)
    print(f"real_test: {real_test.shape}")

    sym2ens = load_symbol_to_ensembl_reference()
    test_targets = [t for t in real_test.obs["target_gene"].unique() if t != "non-targeting"]
    targets_ensembl = {t: sym2ens[t] for t in test_targets if t in sym2ens}
    vectors = compute_cpm_gated_vectors(genes, targets_ensembl)
    print(f"CPM-gated vectors ready for {len(vectors)} targets")

    done = set()
    if RESULTS_CSV.exists():
        done = set(pd.read_csv(RESULTS_CSV)["kappa"].round(2))
        print(f"resuming: {len(done)} kappa values already done")

    for kappa in KAPPA_VALUES:
        kappa = float(kappa)
        if kappa in done:
            continue
        print(f"\n--- kappa={kappa} ---", flush=True)
        pred = build_prediction_kappa(real_test, vectors, kappa, seed=SEED)
        pred_path = WORK_DIR / f"pred_k{kappa}.h5ad"
        pred.write_h5ad(pred_path)
        scored = run_and_score(pred_path, real_path, WORK_DIR / f"out_k{kappa}")
        pred_path.unlink()

        row = {"kappa": kappa, **scored}
        row_df = pd.DataFrame([row])
        row_df.to_csv(RESULTS_CSV, mode="a", header=not RESULTS_CSV.exists(), index=False)
        print(f"kappa={kappa}: pds_cosine={scored.get('pds_cosine'):.4f} "
              f"mse={scored.get('expr_mse_unbiased_capped_norm'):.4f} "
              f"nmae={scored.get('de_wilcoxon_lfc_nmae'):.4f}", flush=True)

    print("\nsweep complete")
    df = pd.read_csv(RESULTS_CSV).sort_values("kappa")
    print(df.to_string(index=False))
    pds_range = df["pds_cosine"].max() - df["pds_cosine"].min()
    print(f"\npds_cosine range across kappa sweep: {pds_range:.4f} (should be ~0 if implementation is correct)")


if __name__ == "__main__":
    main()
