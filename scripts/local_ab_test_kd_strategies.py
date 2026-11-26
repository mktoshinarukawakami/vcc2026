"""Local, quota-free A/B/C test of prediction strategies, using vcc2025's
REAL test-set ground truth (100 targets, held out from train -- same
disjoint-target situation as the actual VCC2026 challenge: orion covers all
100 test targets, exactly like it covers all 300 official VCC2026 targets).

This validates STRATEGY, not the exact VCC2026 score: different dataset,
different cell type/context, no access to the real A/B/C ground truth. But
it's the only real ground truth we can score against locally, so it's the
right tool for "does adding X kind of signal help or hurt", which is what's
actually in question after v1 (noise) beat v2 (self-KD only) on the real
leaderboard.

Three predictions, same base (resampled real NTC test cells + log-normal
jitter):
  A) noise      -- no gene-specific signal (mirrors the submitted v1)
  B) self_only  -- orion's self_log2fc applied to just the target's own gene
                   (mirrors the submitted v2)
  C) full_profile -- orion's FULL per-gene log2fc vector (a cheap
                   pseudobulk-ratio "DE table", not Wilcoxon-tested) applied
                   across all genes -- an upper-bound probe: if a real
                   multi-gene response shape were known, how much would it move
                   the score?

Scored locally via cell-eval2 (same pipeline used for the real submission,
scale=low-random_high-1_v10) against real held-out test cells.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd

from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis
from vcc2026.io.h5ad_utils import resolve_column

REPO_ROOT = Path(__file__).resolve().parents[1]
TEST_H5AD = REPO_ROOT / "data" / "raw" / "vcc2025_real" / "test" / "adata_Test.h5ad"
OUT_DIR = REPO_ROOT / "data" / "interim" / "local_ab_test"
CELLS_PER_TARGET = 100
NTC_CAP = 3000
SEED = 7
LOG2FC_CLIP_SELF = (-5.0, 2.0)
LOG2FC_CLIP_FULL = (-3.0, 3.0)  # tighter: unfiltered pseudobulk-ratio noise on off-target genes


def load_test_subsample(seed):
    """Cap cells/target for speed. Kept on the test file's OWN native gene
    symbols (its var _index) -- no axis remapping -- so var_names line up
    directly with target_gene (also symbols), which is what cell-eval2's
    target-gene resolution needs. orion's Ensembl-space signal gets mapped
    INTO this symbol space instead (see orion_full_profile_vectors)."""
    rng = np.random.default_rng(seed)
    with h5py.File(TEST_H5AD, "r") as h:
        var_symbol = resolve_column(h["var"], "_index").tolist()
        obs_target_symbol = resolve_column(h["obs"], "target_gene").tolist()

        by_target: dict[str, list[int]] = {}
        for i, t in enumerate(obs_target_symbol):
            by_target.setdefault(t, []).append(i)
        keep_rows: set[int] = set()
        for t, idxs in by_target.items():
            cap = NTC_CAP if t == "non-targeting" else CELLS_PER_TARGET
            idx_arr = np.asarray(idxs)
            if len(idx_arr) > cap:
                idx_arr = rng.choice(idx_arr, size=cap, replace=False)
            keep_rows.update(int(i) for i in idx_arr)

        x = h["X"]
        indptr = np.asarray(x["indptr"][...])
        n_genes = x.attrs["shape"][1]
        data_ds, indices_ds = x["data"], x["indices"]
        rows, targets_out = [], []
        for row in sorted(keep_rows):
            s, e = indptr[row], indptr[row + 1]
            vec = np.zeros(n_genes, dtype=np.float64)
            vec[indices_ds[s:e]] = data_ds[s:e]
            rows.append(vec)
            targets_out.append(obs_target_symbol[row])

    X = np.vstack(rows).astype(np.float32)
    obs = pd.DataFrame({"target_gene": targets_out})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=var_symbol))


def orion_full_profile_vectors(genes: list[str], targets_ensembl: dict[str, str]) -> dict[str, np.ndarray]:
    """Cheap pseudobulk-ratio 'DE' per orion target: log2((target CPM+eps)/(NTC CPM+eps))
    across every gene, NOT Wilcoxon-tested -- a fast directional proxy only.

    `genes` is the TEST PANEL's own gene symbol order (see load_test_subsample) --
    orion's Ensembl-indexed vectors get mapped INTO that order here, with 0
    (no-op) at any test-panel gene that doesn't resolve into orion's axis.
    """
    pb = pd.read_parquet(REPO_ROOT / "data" / "processed" / "orion" / "pseudobulk.parquet")
    axis = resolve_active_axis()
    gene_pos_axis = {g: i for i, g in enumerate(axis.ensembl_ids)}
    sym2ens_local = load_symbol_to_ensembl_reference()

    # test-panel position -> orion axis position, or -1 if unresolved
    panel_to_orion = np.full(len(genes), -1, dtype=np.int64)
    for i, g in enumerate(genes):
        ens = sym2ens_local.get(g)
        if ens is not None and ens in gene_pos_axis:
            panel_to_orion[i] = gene_pos_axis[ens]
    resolved_mask = panel_to_orion >= 0
    print(f"full-profile gene mapping: {resolved_mask.sum()}/{len(genes)} test-panel genes resolve into orion's axis")

    ntc_rows = {(r.cell_line, r.context): r for r in pb[pb["target_gene"] == "non-targeting"].itertuples(index=False)}

    vectors: dict[str, np.ndarray] = {}
    for sym, ens in targets_ensembl.items():
        rows = pb[(pb["target_gene"] == ens) & (pb["kd_quality"].isin(["pass", "fail"]))]
        if rows.empty:
            continue
        per_cellline_log2fc = []
        for r in rows.itertuples(index=False):
            ntc = ntc_rows.get((r.cell_line, r.context))
            if ntc is None:
                continue
            cpm_t = np.asarray(r.counts, dtype=np.float64) / max(r.total_umi, 1) * 1e6
            cpm_c = np.asarray(ntc.counts, dtype=np.float64) / max(ntc.total_umi, 1) * 1e6
            log2fc = np.log2((cpm_t + 1e-9) / (cpm_c + 1e-9))
            per_cellline_log2fc.append(log2fc)
        if not per_cellline_log2fc:
            continue
        avg = np.mean(per_cellline_log2fc, axis=0)
        out_vec = np.zeros(len(genes), dtype=np.float64)
        out_vec[resolved_mask] = avg[panel_to_orion[resolved_mask]]
        vectors[sym] = out_vec
    return vectors


def build_prediction(real_test: ad.AnnData, strategy: str, seed: int, extra=None) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    ntc_mask = (real_test.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = real_test.X[ntc_mask]
    n_ctrl = ntc_X.shape[0]
    genes = list(real_test.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}

    targets = [t for t in real_test.obs["target_gene"].unique() if t != "non-targeting"]
    rows, target_col = [ntc_X], ["non-targeting"] * n_ctrl
    for t in targets:
        n = int((real_test.obs["target_gene"] == t).sum())
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].astype(np.float64)
        factors = rng.lognormal(mean=0.0, sigma=0.15, size=n)
        jittered = base * factors[:, None]

        if strategy == "self_only" and extra is not None and t in extra:
            log2fc = float(np.clip(extra[t], *LOG2FC_CLIP_SELF))
            jittered[:, gene_pos[t]] *= 2.0**log2fc
        elif strategy == "full_profile" and extra is not None and t in extra:
            vec = np.clip(extra[t], *LOG2FC_CLIP_FULL)
            jittered *= 2.0**vec[None, :]

        noisy = rng.poisson(jittered).astype(np.int64)
        rows.append(noisy)
        target_col += [t] * n

    X = np.vstack(rows).astype(np.float32)
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def run_and_score(pred_path: Path, real_path: Path, outdir: Path, label: str) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            "uv", "run", "cell-eval2", "run",
            "-ap", str(pred_path), "-ar", str(real_path),
            "--preset", "vcc2026", "--pert-col", "target_gene", "--control", "non-targeting",
            "--input-type", "counts", "-o", str(outdir),
        ],
        check=True,
        cwd=REPO_ROOT,
    )
    subprocess.run(
        [
            "uv", "run", "cell-eval2", "score",
            "--user-agg", str(outdir / "agg_results.csv"),
            "--scale", "low-random_high-1_v10",
            "-o", str(outdir / "scored.csv"),
        ],
        check=True,
        cwd=REPO_ROOT,
    )
    scored = pd.read_csv(outdir / "scored.csv")
    print(f"\n=== {label} ===")
    print(scored.to_string(index=False))
    return dict(zip(scored["metric"], scored["low-random_high-1_v10"]))


def main() -> None:
    print("loading real test-set ground truth subsample...")
    real_test = load_test_subsample(SEED)
    print(f"real_test: {real_test.shape}")

    sym2ens = load_symbol_to_ensembl_reference()
    test_targets = [t for t in real_test.obs["target_gene"].unique() if t != "non-targeting"]
    targets_ensembl = {t: sym2ens[t] for t in test_targets if t in sym2ens}
    print(f"resolved {len(targets_ensembl)}/{len(test_targets)} test targets to Ensembl")

    orion_pb = pd.read_parquet(
        REPO_ROOT / "data" / "processed" / "orion" / "pseudobulk.parquet",
        columns=["target_gene", "kd_quality", "self_log2fc"],
    )
    orion_pb = orion_pb[orion_pb["kd_quality"].isin(["pass", "fail"])]
    avg_self = orion_pb.groupby("target_gene")["self_log2fc"].mean()
    self_signal = {t: avg_self[ens] for t, ens in targets_ensembl.items() if ens in avg_self.index}
    print(f"self_log2fc available for {len(self_signal)} targets")

    genes = list(real_test.var_names)
    print("computing orion full-profile vectors (cheap pseudobulk ratio, no Wilcoxon)...")
    full_signal = orion_full_profile_vectors(genes, targets_ensembl)
    print(f"full_profile available for {len(full_signal)} targets")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    results = {}
    for strategy, extra in [("noise", None), ("self_only", self_signal), ("full_profile", full_signal)]:
        pred = build_prediction(real_test, strategy, seed=SEED, extra=extra)
        pred_path = OUT_DIR / f"pred_{strategy}.h5ad"
        pred.write_h5ad(pred_path)
        real_path = OUT_DIR / "real_test_subsample.h5ad"
        if not real_path.exists():
            real_test.write_h5ad(real_path)
        scored = run_and_score(pred_path, real_path, OUT_DIR / f"out_{strategy}", strategy)
        results[strategy] = scored
        pred_path.unlink()  # free disk between strategies

    summary = pd.DataFrame(results).T
    summary.to_csv(REPO_ROOT / "reports" / "local_ab_test_kd_strategies.csv")
    print("\n=== SUMMARY ===")
    print(summary.to_string())


if __name__ == "__main__":
    main()
