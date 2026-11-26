"""Lambda experiment (2026-10-06): DE comparison otafuku (base) vs lambda r2, one context at a time.
Reports per-target n_pred, LFC differences on common tested genes (control CPM >= 5), sign flips,
per-target cell-total change, and amplitude change for the 29 K562-missing vs 271 targets."""
from __future__ import annotations
import gc, sys
from pathlib import Path
import anndata as ad, numpy as np, pandas as pd, polars as pl, scipy.sparse as sp
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / ".venv-ce" / "lib" / "python3.11" / "site-packages")); sys.path.insert(0, str(REPO / "scripts"))
from pair_swap_full_build_and_breakdown import run_de, npred_stats, CONTEXT_ROWS  # noqa
CTX = sys.argv[1]
import os as _osb
BASE = Path(_osb.environ["BASEP"]) if "BASEP" in _osb.environ else REPO / "data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_nb50-candX-collapse100/prediction_v11_topline.h5ad"
import os as _os
NEW = Path(_os.environ["CAND"]) if "CAND" in _os.environ else REPO / "data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_lambda078-k562missing-otafuku-base-r2/prediction_v11_topline.h5ad"
CONTROLS = REPO / "data/external/vcc_2026_controls"
genes = pd.read_csv(CONTROLS / "gene_names.csv")["gene_name"].tolist()
perts = pd.read_csv(CONTROLS / "pert_counts.csv")["target_gene"].tolist()
miss = set(pd.read_csv(REPO / "reports/signal_strength_table.csv").query("sources==2").target)
ctrl = ad.read_h5ad(CONTROLS / f"context_{CTX}.h5ad"); ctrl_X = ctrl.X.tocsr()
cs = np.asarray(ctrl_X.sum(axis=0)).ravel(); tested = cs / cs.sum() * 1e6 >= 5.0
r0 = CONTEXT_ROWS[CTX][0]
def load_block(path):
    a = ad.read_h5ad(path, backed="r")
    X = a.X[r0:r0 + 300 * 400].tocsr()
    a.file.close()
    return X
def de_for(X):
    df = run_de(ctrl_X, X, perts, genes)
    return df
def cell_totals(X):
    tot = np.asarray(X.sum(axis=1)).ravel()
    return tot.reshape(300, 400).sum(axis=1), tot.reshape(300, 400)
Xb = load_block(BASE); Xn = load_block(NEW)
tb_t, tb_c = cell_totals(Xb); tn_t, tn_c = cell_totals(Xn)
db = de_for(Xb); dn = de_for(Xn)
del Xb, Xn; gc.collect()
sb, _ = npred_stats(db, perts); sn, _ = npred_stats(dn, perts); sb = pd.DataFrame({"n": sb.values}); sn = pd.DataFrame({"n": sn.values})
jb = db.select(["target", "feature", "log2_fold_change", "p_adj"]).rename({"log2_fold_change": "lfc_b", "p_adj": "padj_b"})
jn = dn.select(["target", "feature", "log2_fold_change", "p_adj"]).rename({"log2_fold_change": "lfc_n", "p_adj": "padj_n"})
j = jb.join(jn, on=["target", "feature"], how="inner").to_pandas()
j = j[j["feature"].isin([genes[i] for i in np.flatnonzero(tested)])]
j["dlfc"] = j["lfc_n"] - j["lfc_b"]
j.to_parquet(REPO / f"reports/{_os.environ.get('TAG','lambda')}_de_pergene_{CTX}.parquet", index=False)
j["flip"] = np.sign(j["lfc_n"]) != np.sign(j["lfc_b"])
qs = j["dlfc"].abs().quantile([.5, .9, .99]).round(4).tolist()
per_t = j.groupby("target").agg(max_abs=("dlfc", lambda x: x.abs().max()), flips=("flip", "sum"), n=("dlfc", "size"))
bigt = per_t.sort_values("max_abs", ascending=False).head(5)
out = {}
out["lfc_absdiff_quantiles_p50_p90_p99"] = qs
out["sign_flips_total"] = int(j["flip"].sum()); out["common_gene_calls"] = int(len(j))
out["npred_median_base_new"] = (float(sb["n"].median()), float(sn["n"].median()) if "n" in sn else None)
out["cell_total_rel_change_max_abs"] = float(np.max(np.abs(tn_t / tb_t - 1)))
out["cell_total_rel_change_median"] = float(np.median(tn_t / tb_t - 1))
out["top_targets_by_lfc_change"] = bigt.reset_index().to_dict("records")
pd.DataFrame({"target": perts, "npred_base": sb["n"].values, "npred_new": sn["n"].values,
              "cell_total_base": tb_t, "cell_total_new": tn_t, "k562_missing": [p in miss for p in perts]}).to_csv(
    REPO / f"reports/{_os.environ.get('TAG','lambda')}_de_npred_{CTX}.csv", index=False)
print(CTX, out, flush=True)
(REPO / f"reports/{_os.environ.get('TAG','lambda')}_de_compare_{CTX}.txt").write_text(repr(out))
