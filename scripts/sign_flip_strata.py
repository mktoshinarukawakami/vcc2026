"""Sign flips between base and candidate DE, stratified by the base's |LFC| (and significance).

Input: reports/{TAG}_de_pergene_{A,B,C}.parquet written by scripts/de_compare_lambda.py (common tested genes,
control CPM >= 5; columns lfc_b, padj_b, lfc_n, padj_n). A "meaningful" region = |lfc_b| above a threshold
and/or significant in the base; flips there are the ones that can move DE metrics.

CLI: TAG=exprgain .venv-ce/bin/python3 scripts/sign_flip_strata.py  -> reports/{TAG}_sign_flip_strata.md
"""
from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
TAG = os.environ.get("TAG", "exprgain")
EDGES = [0.0, 0.1, 0.25, 0.5, 1.0, np.inf]

lines = [f"# Sign flips by base |LFC| stratum ({TAG})\n",
         "| context | stratum (|LFC| base) | genes | flips | flip rate | flips among base-significant (padj<0.05) | "
         "flips among significant in both |", "|---|---|---|---|---|---|---|"]
for ctx in "ABC":
    p = REPO / "reports" / f"{TAG}_de_pergene_{ctx}.parquet"
    if not p.exists():
        lines.append(f"| {ctx} | (missing {p.name}) | | | | | |")
        continue
    j = pd.read_parquet(p)
    j["flip"] = np.sign(j["lfc_n"]) != np.sign(j["lfc_b"])
    a = j["lfc_b"].abs()
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        m = (a >= lo) & (a < hi)
        sig = m & (j["padj_b"] < 0.05)
        both = sig & (j["padj_n"] < 0.05)
        lines.append(f"| {ctx} | [{lo}, {hi}) | {int(m.sum()):,} | {int(j.flip[m].sum()):,} | "
                     f"{j.flip[m].mean() if m.any() else float('nan'):.4f} | {int(j.flip[sig].sum()):,} / {int(sig.sum()):,} | "
                     f"{int(j.flip[both].sum()):,} / {int(both.sum()):,} |")
out = REPO / "reports" / f"{TAG}_sign_flip_strata.md"
out.write_text("\n".join(lines) + "\n")
print("\n".join(lines))
