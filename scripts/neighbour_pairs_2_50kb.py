"""Count 2-50kb promoter-neighbour pairs for the 300 official targets (2026-10-05)."""
from __future__ import annotations
import gzip, re, sys
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference
gtf = REPO / "data/external/ensembl_gtf/Homo_sapiens.GRCh38.110.gtf.gz"
genes = {}
with gzip.open(gtf, "rt") as f:
    for line in f:
        if line.startswith("#"): continue
        p = line.split("\t", 8)
        if len(p) < 9 or p[2] != "gene": continue
        gid = re.search(r'gene_id "([^"]+)"', p[8]).group(1).split(".")[0]
        bt = re.search(r'gene_biotype "([^"]+)"', p[8]); nm = re.search(r'gene_name "([^"]+)"', p[8])
        if not bt or bt.group(1) != "protein_coding" or not nm: continue
        tss = int(p[3]) if p[6] == "+" else int(p[4])
        genes[gid] = dict(chrom=p[0], tss=tss, sym=nm.group(1))
sym2ens = load_symbol_to_ensembl_reference()
perts = pd.read_csv(REPO / "data/external/vcc_2026_controls/pert_counts.csv")["target_gene"].tolist()
ctrl = ad.read_h5ad(REPO / "data/external/vcc_2026_controls/context_A.h5ad")
gene_names = pd.read_csv(REPO / "data/external/vcc_2026_controls/gene_names.csv")["gene_name"].tolist()
s = np.asarray(ctrl.X.sum(axis=0)).ravel(); cpm = s / s.sum() * 1e6
measured = {g: cpm[i] >= 5.0 for i, g in enumerate(gene_names)}
by_chrom = {}
for gid, d in genes.items(): by_chrom.setdefault(d["chrom"], []).append((gid, d["tss"], d["sym"]))
rows = []
for t in perts:
    e = sym2ens.get(t)
    if e is None or e not in genes: continue
    T = genes[e]
    for gid, tss, sym in by_chrom.get(T["chrom"], []):
        if gid == e: continue
        dist = abs(tss - T["tss"])
        if 2000 < dist <= 50000:
            rows.append(dict(target=t, neighbour=sym, dist=dist,
                             band="2-10kb" if dist <= 10000 else "10-50kb",
                             neighbour_measured=measured.get(sym, False)))
df = pd.DataFrame(rows)
df.to_csv(REPO / "reports/neighbour_pairs_2_50kb.csv", index=False)
print("targets with any pair:", df["target"].nunique() if len(df) else 0)
print("pairs total:", len(df))
print(df.groupby("band").agg(n=("target", "size"), measured=("neighbour_measured", "sum")))
