"""Prepare the 2-50kb neighbour cap (2026-10-05, slot B). Gate = real Orion HCT116 & HEK293T raw
sign both <0 (same as the existing 2kb rule). Cap: D = min(D, -0.22) for 2-10kb, min(D, -0.12) for 10-50kb,
applied after the existing 2kb override. Writes CPM-side and pb-side D matrices."""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np, pandas as pd
REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts")); sys.path.insert(0, str(REPO / "src"))
import bidirectional_ridge_transfer as brt  # noqa: E402
import build_voteagree_punchnorm_and_norm13 as bv  # noqa: E402
import renderer_pds_topline as rpt  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402
CONTROLS = REPO / "data/external/vcc_2026_controls"
INTERIM = REPO / "data/interim"
TAG = "ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom"
CAP = {"2-10kb": -0.22, "10-50kb": -0.12}

perts = pd.read_csv(CONTROLS / "pert_counts.csv")["target_gene"].tolist()
t_pos = {t: i for i, t in enumerate(perts)}
genes = pd.read_csv(CONTROLS / "gene_names.csv")["gene_name"].tolist()
gpos = {g: i for i, g in enumerate(genes)}
pairs = pd.read_csv(REPO / "reports/neighbour_pairs_2_50kb.csv")
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference  # noqa: E402
sym2ens = load_symbol_to_ensembl_reference()
axis = resolve_active_axis(); axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
pairs["target_ens"] = pairs["target"].map(sym2ens.get)
pairs["neighbour_ens"] = pairs["neighbour"].map(sym2ens.get)
pairs["gene_idx"] = pairs["neighbour"].map(gpos.get)
pairs = pairs.dropna(subset=["gene_idx", "target_ens", "neighbour_ens"]).copy()
pairs["gene_idx"] = pairs["gene_idx"].astype(int)

arrs = brt.load_orion_delta_arrays(pseudo_count=1e5)
pos_hct = {t: i for i, t in enumerate(arrs["HCT116"][0])}
pos_hek = {t: i for i, t in enumerate(arrs["HEK293T"][0])}
nax = pairs["neighbour_ens"].map(axis_pos.get).to_numpy()
def lookup(line, pm):
    out = np.full(len(pairs), np.nan)
    for i, (te, ax) in enumerate(zip(pairs["target_ens"], nax)):
        ri = pm.get(te)
        if ri is None or ax is None or (isinstance(ax, float) and np.isnan(ax)): continue
        out[i] = float(line[1][ri, int(ax)])
    return out
pairs["orion_hct_raw"] = lookup(arrs["HCT116"], pos_hct)
pairs["orion_hek_raw"] = lookup(arrs["HEK293T"], pos_hek)
pairs["gate"] = pairs["orion_hct_raw"].lt(0) & pairs["orion_hek_raw"].lt(0)
print(f"pairs {len(pairs)}; orion-gate pass {int(pairs['gate'].sum())}; both-measured-in-orion {int(pairs['orion_hct_raw'].notna().sum())}", flush=True)
pairs.to_csv(REPO / "reports/neighbour_pairs_2_50kb_gated.csv", index=False)
keep = pairs[pairs["gate"]]
print(keep.groupby("band").size().to_string(), flush=True)

def apply_cap(D, rows):
    n = 0
    for r in rows.itertuples(index=False):
        ti = t_pos.get(r.target)
        if ti is None: continue
        cap = CAP[r.band]
        if D[ti, r.gene_idx] > cap:
            D[ti, r.gene_idx] = cap; n += 1
    return n

for ctx in ("A", "B", "C"):
    D = np.load(INTERIM / f"v11_D_final_{ctx}_{TAG}.npy")
    n = apply_cap(D, keep)
    np.save(INTERIM / f"v11_D_final_{ctx}_{TAG}_nb50.npy", D)
    print(f"[{ctx}] CPM side: {n} cells capped", flush=True)
    d_va = np.load(INTERIM / f"v11_D_final_{ctx}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc300000_voteagree0.5_prom.npy")
    pb, _ = rpt.anti_share(d_va, bv.ANTI_LAMBDA)
    nn = np.linalg.norm(pb, axis=1); target = 1.15 * bv.initial_d_norm(ctx)
    Dp = np.zeros_like(pb); s_ = nn > 1e-12
    Dp[s_] = (pb[s_] / nn[s_, None]) * target[s_, None]; Dp[~s_] = pb[~s_]
    m = apply_cap(Dp, keep)
    np.save(INTERIM / f"v11_D_pb_{ctx}_nb50.npy", Dp)
    print(f"[{ctx}] pb side: {m} cells capped", flush=True)
