#!/usr/bin/env python3
"""Match VCC control-cell contexts to DepMap/CCLE cell lines (DepMap Public 24Q4, CC BY 4.0).

Usage:
    python scripts/match_context_to_ccle.py <depmap_dir> <out_md> <ctx_id>=<control_h5ad> [...]

Cross-assay design (10x Flex probes vs bulk RNA-seq): genes are restricted to the most variable genes across
CCLE lines and every gene is centred on its CCLE mean before correlating, so housekeeping genes and per-gene assay
offsets do not dominate. Known contexts (A=Jurkat, B=RPE-1) act as positive controls for the method.
"""
import re
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

N_VAR_GENES = 3000
TOP = 15


def load_ccle(depmap: Path):
    model = pd.read_csv(depmap / "Model.csv")
    expr = pd.read_csv(depmap / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0)
    if "ModelID" in expr.columns:                     # newer layouts carry metadata columns
        if "IsDefaultEntryForModel" in expr.columns:
            expr = expr[expr["IsDefaultEntryForModel"].astype(str).str.lower().isin(["yes", "true", "1"])]
        expr = expr.set_index("ModelID")
    expr = expr.select_dtypes("number")
    expr.columns = [re.sub(r"\s*\(\d+\)$", "", c) for c in expr.columns]   # "TP53 (7157)" -> "TP53"
    expr = expr.loc[:, ~expr.columns.duplicated()]
    return model.set_index("ModelID"), expr


def query_profile(path: str) -> pd.Series:
    a = ad.read_h5ad(path)
    X = a.X.tocsr().astype(np.float64)
    tot = np.asarray(X.sum(1)).ravel()
    cpm = np.asarray(X.multiply(1e6 / tot[:, None]).sum(0)).ravel() / X.shape[0]
    return pd.Series(np.log2(cpm + 1), index=a.var_names)


def main():
    depmap, out = Path(sys.argv[1]), Path(sys.argv[2])
    queries = dict(arg.split("=", 1) for arg in sys.argv[3:])
    model, expr = load_ccle(depmap)
    lines = [f"# CCLE match (DepMap Public 24Q4, {expr.shape[0]} lines x {expr.shape[1]} genes)\n"]
    profiles = {k: query_profile(v) for k, v in queries.items()}
    common = expr.columns.intersection(next(iter(profiles.values())).index)
    var = expr[common].var().sort_values(ascending=False)
    genes = var.index[:N_VAR_GENES]
    centre = expr[genes].mean()
    ccle_c = expr[genes] - centre
    ccle_c = ccle_c.sub(ccle_c.mean(axis=1), axis=0)
    ccle_n = ccle_c.div(np.sqrt((ccle_c ** 2).sum(axis=1)), axis=0)
    lines.append(f"Genes: top {len(genes)} CCLE-variable genes shared with the panel ({len(common)} shared). "
                 "Score = Pearson of (context - mean of VCC contexts) vs (line - CCLE mean).\n")
    # Per-gene probe/assay offsets are shared by every VCC context, so centre the queries on the VCC-context mean
    # (not the CCLE mean): each context is then described by how it differs from the other VCC contexts.
    vcc = pd.DataFrame({k: p[genes] for k, p in profiles.items()})
    vcc_c = vcc.sub(vcc.mean(axis=1), axis=0)
    for ctx in profiles:
        q = vcc_c[ctx]
        q = (q - q.mean()) / np.sqrt(((q - q.mean()) ** 2).sum())
        score = ccle_n.values @ q.values
        res = pd.DataFrame({"score": score}, index=ccle_n.index).sort_values("score", ascending=False)
        meta = model.reindex(res.index)
        for col in ("CellLineName", "OncotreeLineage", "OncotreePrimaryDisease", "Sex"):
            res[col] = meta[col] if col in meta.columns else ""
        gap = res["score"].iloc[0] - res["score"].iloc[1]
        lines.append(f"\n## Context {ctx}  (top-1 minus top-2 = {gap:.3f})\n")
        lines.append("| rank | ModelID | cell line | lineage | disease | sex | score |\n|---|---|---|---|---|---|---|")
        for i, (mid, r) in enumerate(res.head(TOP).iterrows(), 1):
            lines.append(f"| {i} | {mid} | {r['CellLineName']} | {r['OncotreeLineage']} | {r['OncotreePrimaryDisease']} | "
                         f"{r['Sex']} | {r['score']:.3f} |")
    out.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
