"""Audit (2026-10-06): production source-path facts. Light: runs build_3source_deltas once at pc=3e5."""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np, pandas as pd
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts")); sys.path.insert(0, str(REPO / "src"))
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis
from build_vcc_submission_v9_3src_gwps import build_3source_deltas
CONTROLS = REPO / "data/external/vcc_2026_controls"
genes = pd.read_csv(CONTROLS / "gene_names.csv")["gene_name"].tolist()
perts = pd.read_csv(CONTROLS / "pert_counts.csv")["target_gene"].tolist()
sym2ens = load_symbol_to_ensembl_reference()
axis = resolve_active_axis(); axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
print(f"gene axis: {len(genes)} symbols, unique {len(set(genes))}; resolve to canonical ens: "
      f"{sum(1 for g in genes if sym2ens.get(g) in axis_pos)}; canonical axis {len(axis.ensembl_ids)} (dup ens {len(axis.ensembl_ids)-len(set(axis.ensembl_ids))})")
print(f"perts: {len(perts)}, unique {len(set(perts))}; sym->ens resolved {sum(1 for p in perts if sym2ens.get(p))}")
unres = [p for p in perts if not sym2ens.get(p)]
print("perts without ensembl:", unres)
sources = build_3source_deltas(perts, genes, sym2ens, axis_pos, pseudo_count=3e5)
cov = {s: set(sources[s].keys()) for s in sources}
for s in cov:
    d = sources[s]
    zero = sum(1 for t in d if not np.any(d[t]))
    print(f"[{s}] covered perts {len(d)}/300; all-zero rows {zero}; vector length {len(next(iter(d.values())))}")
n = {p: sum(1 for s in cov if p in cov[s]) for p in perts}
from collections import Counter
print("sources per pert:", dict(sorted(Counter(n.values()).items())))
for k in (0, 1, 2):
    lst = [p for p in perts if n[p] == k]
    print(f"pert with {k} sources: {len(lst)} {lst[:40]}")
missing_k562 = [p for p in perts if p not in cov.get("K562", set())]
print("targets missing K562:", len(missing_k562), missing_k562[:40])
