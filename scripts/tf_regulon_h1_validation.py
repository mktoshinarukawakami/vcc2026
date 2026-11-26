"""TF regulon (DoRothEA) sign-match validation on VCC2025 H1 real data
(2026-08-27) -- Jurkat/RPE-1 had too few TF perturbations (n=1, n=3 matched
genes) to judge anything. VCC2025's full real panel (150 train + 100 test =
250 targets) has 21 DoRothEA (confidence A-C) TFs, a meaningfully larger
validation set. Uses the SAME real Wilcoxon DE machinery as the rest of this
session (compute_de_vcc2026), not the precomputed 126-target de_table (which
only covers 8 of the 21 TFs).
"""

from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))
from vcc2026.de.recompute import compute_de_vcc2026  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference  # noqa: E402
from vcc2026.io.adapters.vcc2025 import build_cell_level_adata_subsample  # noqa: E402
from vcc2026.io.h5ad_utils import resolve_column  # noqa: E402

TEST_H5AD = REPO_ROOT / "data" / "raw" / "vcc2025_real" / "test" / "adata_Test.h5ad"


def load_test_subsample_symbolspace(target_symbols: set[str], max_cells_per_target: int, max_ntc_cells: int, seed: int) -> ad.AnnData:
    """adata_Test.h5ad's var has no separate gene_id column (only train does)
    -- build_cell_level_adata_subsample (Ensembl-native) raises a KeyError on
    it. This stays in the file's OWN native gene-symbol space instead (same
    workaround as local_ab_test_kd_strategies.py's load_test_subsample),
    restricted to `target_symbols` + control to keep the read small."""
    rng = np.random.default_rng(seed)
    with h5py.File(TEST_H5AD, "r") as h:
        var_symbol = resolve_column(h["var"], "_index").tolist()
        obs_target_symbol = resolve_column(h["obs"], "target_gene").tolist()
        by_target: dict[str, list[int]] = {}
        for i, t in enumerate(obs_target_symbol):
            if t == "non-targeting" or t in target_symbols:
                by_target.setdefault(t, []).append(i)
        keep_rows: set[int] = set()
        for t, idxs in by_target.items():
            cap = max_ntc_cells if t == "non-targeting" else max_cells_per_target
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

REPORT_PATH = REPO_ROOT / "reports" / "tf_regulon_h1_validation.md"
DOROTHEA_PATH = REPO_ROOT / "data" / "external" / "dorothea" / "dorothea_omnipath.tsv"
CONFIDENCE_KEEP = {"A", "B", "C"}
MAX_CELLS_PER_TARGET = 400
MAX_NTC_CELLS = 3000
SEED = 4242
MIN_CELLS = 3


def load_regulons(sym2ens: dict) -> tuple[dict[str, dict[str, int]], dict[str, dict[str, int]]]:
    """Returns (regulons_ensembl, regulons_symbol) -- train's real DE stays in
    Ensembl space, test's (no gene_id column, see TEST_H5AD note) stays in
    the file's own symbol space, so both a target-key flavors are needed."""
    df = pd.read_csv(DOROTHEA_PATH, sep="\t")
    df = df[df["dorothea_level"].isin(CONFIDENCE_KEEP)]
    regulons_ens: dict[str, dict[str, int]] = {}
    regulons_sym: dict[str, dict[str, int]] = {}
    for r in df.itertuples(index=False):
        if r.consensus_stimulation and not r.consensus_inhibition:
            sign = -1
        elif r.consensus_inhibition and not r.consensus_stimulation:
            sign = 1
        else:
            continue
        regulons_sym.setdefault(r.source_genesymbol, {})[r.target_genesymbol] = sign
        tgt_ens = sym2ens.get(r.target_genesymbol)
        if tgt_ens is not None:
            regulons_ens.setdefault(r.source_genesymbol, {})[tgt_ens] = sign
    return regulons_ens, regulons_sym


def restrict(adata, target_keys):
    keep = (adata.obs["target_gene"].isin(target_keys)) | (adata.obs["target_gene"] == "non-targeting")
    sub = adata[keep.to_numpy()].copy()
    counts = sub.obs["target_gene"].value_counts()
    too_few = counts[(counts < MIN_CELLS) & (counts.index != "non-targeting")]
    if len(too_few):
        keep2 = set(counts[counts >= MIN_CELLS].index) | {"non-targeting"}
        sub = sub[sub.obs["target_gene"].isin(keep2)].copy()
    return sub


def main() -> None:
    sym2ens = load_symbol_to_ensembl_reference()
    ens2sym = {v: k for k, v in sym2ens.items()}
    print("loading DoRothEA regulons...")
    regulons_ens, regulons_sym = load_regulons(sym2ens)
    tf_ens = {sym2ens[tf] for tf in regulons_ens if tf in sym2ens}
    tf_syms_all = set(regulons_sym.keys())
    print(f"{len(regulons_ens)} TFs with usable regulons")

    print("loading vcc2025 train subsample (Ensembl-native)...")
    train = build_cell_level_adata_subsample(
        h5ad_path=REPO_ROOT / "data" / "raw" / "vcc2025_real" / "train" / "adata_Training.h5ad",
        max_cells_per_target=MAX_CELLS_PER_TARGET, max_ntc_cells=MAX_NTC_CELLS, seed=SEED,
    )
    print(f"train: {train.shape}")
    train_r = restrict(train, tf_ens)
    print(f"restricted train: {train_r.shape}")

    print("loading vcc2025 test subsample (symbol-native, gene_id column absent in this file)...")
    test_r = load_test_subsample_symbolspace(tf_syms_all, MAX_CELLS_PER_TARGET, MAX_NTC_CELLS, SEED)
    print(f"restricted test: {test_r.shape}")

    lines = ["# TF regulon (DoRothEA) sign-match on VCC2025 H1 real data\n"]
    lines.append(f"{len(regulons_ens)} TFs (confidence A-C). Real Wilcoxon DE computed directly (not the "
                 f"precomputed 126-target de_table, which only covers 8/21 overlapping TFs) at up to "
                 f"{MAX_CELLS_PER_TARGET} cells/target. train stays Ensembl-native, test stays symbol-native "
                 "(adata_Test.h5ad has no gene_id column).\n")

    n_correct_all, n_tested_all = 0, 0
    per_tf_rows = []
    for name, sub, regulons, feature_to_sym in [
        ("train", train_r, regulons_ens, lambda f: ens2sym.get(f, f)),
        ("test", test_r, regulons_sym, lambda f: f),
    ]:
        if sub.shape[0] == 0 or sub.obs["target_gene"].nunique() < 2:
            print(f"{name}: nothing to test, skipping")
            continue
        print(f"computing real DE for {name} ({sub.obs['target_gene'].nunique()} groups)...")
        de = compute_de_vcc2026(sub, groupby="target_gene").to_pandas()
        targets = de["target"].unique()
        for t in targets:
            sym = feature_to_sym(t) if name == "train" else t
            reg = regulons.get(sym)
            if not reg:
                continue
            tsub = de[de["target"] == t]
            sig = tsub[tsub["p_adj"] < 0.05]
            matched, correct = 0, 0
            for r in sig.itertuples(index=False):
                pred = reg.get(r.feature)
                if pred is None:
                    continue
                matched += 1
                real_sign = 1 if r.log2_fold_change > 0 else -1
                if pred == real_sign:
                    correct += 1
            if matched > 0:
                per_tf_rows.append({"tf": sym, "split": name, "n_matched": matched, "n_correct": correct,
                                    "fraction_correct": correct / matched})
                n_tested_all += matched
                n_correct_all += correct

    overall = n_correct_all / n_tested_all if n_tested_all else float("nan")
    lines.append(f"**Overall sign-match: {n_correct_all}/{n_tested_all} = {overall:.4f}** "
                 "(compare to orion transfer's 33-57% on Jurkat/RPE-1, and orion HCT116->HEK293T's "
                 "36-63% best-case)\n")
    if per_tf_rows:
        pt = pd.DataFrame(per_tf_rows).sort_values("n_matched", ascending=False)
        lines.append(pt.to_string(index=False))
        pt.to_csv(REPO_ROOT / "reports" / "tf_regulon_h1_validation.csv", index=False)
    else:
        lines.append("No TF had any regulon gene among its real-significant hits.\n")

    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")
    print(f"\noverall: {n_correct_all}/{n_tested_all} = {overall:.4f}")


if __name__ == "__main__":
    main()
