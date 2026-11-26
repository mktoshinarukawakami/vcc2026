"""Base (otafuku) vs lambda r2: realised pseudobulk delta direction, PDS-style.
Realised pb = sum of 400 cells' counts, normalised to proportions; delta = realised - control proportions.
All 300 panel target genes excluded from the vector (PDS convention per spec). Cosine per target between
base delta and candidate delta. Also reports per-cell library change (per cell) and per-target count totals."""
from __future__ import annotations
import sys
from pathlib import Path
import anndata as ad, numpy as np, pandas as pd
REPO = Path(__file__).resolve().parents[1]
import os as _osb
BASE = Path(_osb.environ["BASEP"]) if "BASEP" in _osb.environ else REPO / "data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_nb50-candX-collapse100/prediction_v11_topline.h5ad"
import os as _os
NEW = Path(_os.environ["CAND"]) if "CAND" in _os.environ else REPO / "data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_lambda078-k562missing-otafuku-base-r2/prediction_v11_topline.h5ad"
CONTROLS = REPO / "data/external/vcc_2026_controls"
genes = pd.read_csv(CONTROLS / "gene_names.csv")["gene_name"].tolist()
perts = pd.read_csv(CONTROLS / "pert_counts.csv")["target_gene"].tolist()
panel = set(perts)
keep = np.array([g not in panel for g in genes])
miss = set(pd.read_csv(REPO / "reports/signal_strength_table.csv").query("sources==2").target)
CTR = {"A": 0, "B": 120000, "C": 240000}
rows = []
ba = ad.read_h5ad(BASE, backed="r"); na = ad.read_h5ad(NEW, backed="r")
for ctx, r0 in CTR.items():
    ctrl = ad.read_h5ad(CONTROLS / f"context_{ctx}.h5ad")
    cs = np.asarray(ctrl.X.sum(axis=0)).ravel().astype(float); cprop = cs / cs.sum()
    del ctrl
    for i, t in enumerate(perts):
        sl = slice(r0 + i * 400, r0 + (i + 1) * 400)
        Xb = ba.X[sl].toarray().astype(np.float64); Xn = na.X[sl].toarray().astype(np.float64)
        pb_b = Xb.sum(0); pb_n = Xn.sum(0)
        db = pb_b / pb_b.sum() - cprop; dn = pb_n / pb_n.sum() - cprop
        db = db[keep]; dn = dn[keep]
        c = float(db @ dn / (np.linalg.norm(db) * np.linalg.norm(dn) + 1e-30))
        lib_b = Xb.sum(1); lib_n = Xn.sum(1)
        rows.append(dict(context=ctx, target=t, k562_missing=t in miss, cos_base_vs_new=c,
                         total_base=float(lib_b.sum()), total_new=float(lib_n.sum()),
                         percell_rel_max=float(np.max(np.abs(lib_n / np.maximum(lib_b, 1) - 1))),
                         norm_base=float(np.linalg.norm(db)), norm_new=float(np.linalg.norm(dn))))
    print("done", ctx, flush=True)
df = pd.DataFrame(rows); df.to_csv(REPO / f"reports/{__import__('os').environ.get('TAG','pb')}_pb_direction_compare.csv", index=False)
for ctx in "ABC":
    d = df[df.context == ctx]
    print(ctx, "cos median %.6f p10 %.6f min %.6f" % (d.cos_base_vs_new.median(), d.cos_base_vs_new.quantile(.1), d.cos_base_vs_new.min()),
          "| total counts equal:", bool((d.total_base == d.total_new).all()),
          "| percell max rel %.4f" % d.percell_rel_max.max())
    print("   most changed:", d.nsmallest(5, "cos_base_vs_new")[["target", "cos_base_vs_new"]].values.tolist())
print("=== DONE ===")
