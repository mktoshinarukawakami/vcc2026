"""B (2026-10-04): control expression of the 300 target genes per context + C: source coverage counts."""
from __future__ import annotations
import sys
from pathlib import Path
import anndata as ad, numpy as np, pandas as pd
REPO = Path(__file__).resolve().parents[1]
CONTROLS = REPO / "data" / "external" / "vcc_2026_controls"
genes = pd.read_csv(CONTROLS / "gene_names.csv")["gene_name"].tolist()
perts = pd.read_csv(CONTROLS / "pert_counts.csv")["target_gene"].tolist()
gpos = {g: i for i, g in enumerate(genes)}
rows = {p: {} for p in perts}
per_ctx = {}
for ctx in ("A", "B", "C"):
    X = ad.read_h5ad(CONTROLS / f"context_{ctx}.h5ad").X.tocsr()
    s = np.asarray(X.sum(axis=0)).ravel().astype(np.float64)
    cpm = s / s.sum() * 1e6
    per_ctx[ctx] = cpm
    vals = []
    for p in perts:
        gi = gpos.get(p)
        vals.append(cpm[gi] if gi is not None else np.nan)
    v = np.array(vals)
    for p, x in zip(perts, v):
        rows[p][ctx] = x
    ok = v[~np.isnan(v)]
    print(f"[{ctx}] found {ok.size}/300; p10={np.percentile(ok,10):.2f} p50={np.percentile(ok,50):.2f} "
          f"p90={np.percentile(ok,90):.2f} | <1CPM {(ok<1).sum()} <5CPM {(ok<5).sum()} <20CPM {(ok<20).sum()}", flush=True)
    del X
df = pd.DataFrame([{"target": p, **{f"cpm_{c}": rows[p].get(c, np.nan) for c in "ABC"}} for p in perts])
df["ratio_max_min"] = df[["cpm_A", "cpm_B", "cpm_C"]].max(axis=1) / df[["cpm_A", "cpm_B", "cpm_C"]].min(axis=1)
df.to_csv(REPO / "reports" / "target_expr_survey.csv", index=False)
print("largest context disagreement (max/min CPM ratio):")
print(df.sort_values("ratio_max_min", ascending=False).head(12).to_string(index=False))
