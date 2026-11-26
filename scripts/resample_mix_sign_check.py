"""Fast diagnostic (no render/score needed): for the current best-config D
matrix (shrink=0.6, zramp=1, 3-source equal-weight vote, donor-SVD-4,
ctrl-cov-20 -- exactly what's fed into build_prediction), rank each target's
genes by |predicted effect| and measure sign accuracy vs the real DE table
separately for the top-X% ("resample" set) and bottom-(100-X)% ("parametric,
untouched" set), restricted to real-significant (p_adj<0.05) pairs -- same
methodology as reports/zband_real_responsiveness.md /
reports/coexpression_sign_predict.md. This decouples the sign-accuracy
question from the (much more expensive) full harness render+score, which is
run separately to confirm PDS/MSE bit-identical + get NMAE/FID/REACH/JAC.

python3 scripts/resample_mix_sign_check.py <LINE>
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
os.environ.setdefault("PDS_TOPLINE_SOURCE3", "1")
os.environ.setdefault("PDS_TOPLINE_WEIGHTS", "equal")
os.environ.setdefault("PDS_TOPLINE_SHRINK", "0.6")
os.environ.setdefault("PDS_TOPLINE_ZRAMP", "1")
import renderer_pds_topline as rpt  # noqa: E402
import zramp_inflation as zr  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

FRACTIONS = [0.05, 0.10, 0.20, 0.40]


def main() -> None:
    LINE = sys.argv[1]
    REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
    DE_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "de.parquet"

    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    real = ad.read_h5ad(REAL_PATH)
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]

    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ctrl_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                        dtype=np.float64)

    source_names = rpt.SOURCE3
    weights = {s: 1.0 for s in source_names}
    sources = rpt.load_sources(source_names, targets, genes, axis_pos)
    cfg = rpt.parse_cfg("check:vote:4:20:0:none")
    D, covered, D_raw, as_diag = rpt.build_delta_matrix(cfg, targets, sources, genes, gene_pos, ctrl_X, weights)

    if rpt.ZRAMP:
        mean_c = ctrl_X.mean(0)
        var_c = ctrl_X.var(0)
        rng_zr = np.random.default_rng(rpt.ZRAMP_SEED)

        def n_pred_vec(Dmat):
            out = np.zeros(len(targets))
            ntc_bulk = ctrl_X.sum(0)
            ntc_cpm_axis = ntc_bulk / max(ntc_bulk.sum(), 1.0) * 1e6
            base_gate = ntc_cpm_axis >= zr.GATE_CPM_MIN
            for i, t in enumerate(targets):
                gi = gene_pos.get(t)
                g = base_gate.copy()
                if gi is not None:
                    g[gi] = False
                gidx = np.flatnonzero(g)
                if gidx.size == 0:
                    continue
                r_g, p_g = zr.nb_from_moments(mean_c[gidx], var_c[gidx])
                padj = zr.simulate_padj(Dmat[i, gidx], r_g, p_g, rng_zr)
                out[i] = int((padj < 0.05).sum())
            return out

        n_real_est = n_pred_vec(D_raw)
        D, zdiag = zr.zramp_delta_matrix(D, targets, gene_pos, ctrl_X, n_real_est, zr.ZRampParams(), rpt.ZRAMP_SEED)
        print(f"[{LINE}] zramp applied: n_hat_mean={zdiag['n_hat_mean']:.1f}")

    # ---- real DE table, restricted to significant pairs ----
    de = pd.read_parquet(DE_PATH)
    de_sig = de[de["p_adj"] < 0.05][["target", "feature", "log2_fold_change"]].copy()
    de_sig["real_sign"] = np.sign(de_sig["log2_fold_change"])
    de_sig = de_sig[de_sig["real_sign"] != 0]

    gi_of = {t: gene_pos.get(t) for t in targets}
    rows = []
    for frac in FRACTIONS:
        top_hits = bot_hits = top_n = bot_n = 0
        for i, t in enumerate(targets):
            sub = de_sig[de_sig["target"] == t]
            if sub.empty:
                continue
            non_self = np.ones(len(genes), dtype=bool)
            gi = gi_of[t]
            if gi is not None:
                non_self[gi] = False
            row_abs = np.abs(D[i])
            thresh = np.percentile(row_abs[non_self], 100 * (1 - frac))
            called = non_self & (row_abs >= thresh - 1e-12)
            called_gene_idx = set(np.flatnonzero(called).tolist())
            for feature, real_sign in zip(sub["feature"], sub["real_sign"]):
                g = gene_pos.get(feature)
                if g is None:
                    continue
                pred_sign = np.sign(D[i, g])
                if pred_sign == 0:
                    continue
                match = int(pred_sign == real_sign)
                if g in called_gene_idx:
                    top_hits += match
                    top_n += 1
                else:
                    bot_hits += match
                    bot_n += 1
        top_acc = top_hits / top_n if top_n else float("nan")
        bot_acc = bot_hits / bot_n if bot_n else float("nan")
        print(f"[{LINE}] frac={frac:.2f}  top acc={top_acc:.4f} (n={top_n})  "
              f"bottom acc={bot_acc:.4f} (n={bot_n})  "
              f"ratio(gain top/bottom)={((2*top_acc-1))/max(2*bot_acc-1,1e-9):.2f}")
        rows.append(dict(line=LINE, frac=frac, top_acc=top_acc, top_n=top_n,
                         bottom_acc=bot_acc, bottom_n=bot_n))

    out = pd.DataFrame(rows)
    out_path = REPO_ROOT / "reports" / f"resample_mix_sign_check_{LINE}.csv"
    out.to_csv(out_path, index=False)
    print(f"written {out_path}")


if __name__ == "__main__":
    main()
