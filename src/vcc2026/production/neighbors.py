"""Neighbor-pair construction and the D post-processing steps (promoter override, 2-50kb cap, pb-side
anti-share + norm), as functions of explicit inputs: a context's own target list, the ordered gene axis,
row-aligned D matrices and pair tables. No context labels, file names or panel sizes appear here.

Each function reproduces the corresponding step of the frozen baseline toki315_20261013:
  promoter_pairs + promoter_gate   scripts/promoter_neighbour_override.py (neighbour_pairs, 'tss' mode) +
                                   scripts/promoter_override_realsign_gate.py (orion_gate_pass)
  pairs_2_50kb                     scripts/neighbour_pairs_2_50kb.py
  gate_2_50kb                      scripts/neighbour_2_50_prepare.py (gating part)
  apply_promoter_override          scripts/apply_promoter_override.py (-1.4 within 1 kb, -0.7 for 1-2 kb)
  apply_cap / pb_final             scripts/neighbour_2_50_prepare.py (caps -0.22 / -0.12; anti-share 0.75,
                                   per-target norm = 1.15 x norm of anti-share(CPM-side promoter D))
"""
from __future__ import annotations

import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[3]
for _p in (REPO / "scripts", REPO / "src"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

GTF_PATH = REPO / "data" / "external" / "ensembl_gtf" / "Homo_sapiens.GRCh38.110.gtf.gz"
CAP = {"2-10kb": -0.22, "10-50kb": -0.12}
PROMOTER_NEAR_BP, PROMOTER_NEAR_LFC, PROMOTER_RING_LFC = 1000, -1.4, -0.7
PB_ANTI_LAMBDA, PB_NORM_MULT = 0.75, 1.15
MEASURED_CPM_MIN = 5.0
ORION_PC = 1e5


# ---------------- pair tables ----------------
def parse_gtf_all_genes(path: Path = GTF_PATH) -> dict:
    from promoter_neighbour_override import parse_gtf_genes
    return parse_gtf_genes(path)


def promoter_pairs(targets: list[str], genes: list[str], sym2ens: dict, gtf: dict) -> pd.DataFrame:
    """<= 2 kb TSS-to-TSS neighbours of each target on the gene axis (strand-aware TSS)."""
    from promoter_neighbour_override import neighbour_pairs
    panel = [(g, sym2ens.get(g), i) for i, g in enumerate(genes) if sym2ens.get(g) in gtf]
    targ_ens = {p: sym2ens[p] for p in targets if sym2ens.get(p) in gtf}
    return neighbour_pairs(targ_ens, panel, gtf, "tss")


def load_orion_arrays(pseudo_count: float = ORION_PC):
    import bidirectional_ridge_transfer as brt
    return brt.load_orion_delta_arrays(pseudo_count=pseudo_count)


def _orion_lookup(pairs: pd.DataFrame, arrs, axis_pos: dict) -> tuple[np.ndarray, np.ndarray]:
    nax = pairs["neighbour_ens"].map(axis_pos.get).to_numpy()
    out = {}
    for line in ("HCT116", "HEK293T"):
        pos = {t: i for i, t in enumerate(arrs[line][0])}
        v = np.full(len(pairs), np.nan)
        for i, (te, ax) in enumerate(zip(pairs["target_ens"], nax)):
            ri = pos.get(te)
            if ri is None or ax is None or (isinstance(ax, float) and np.isnan(ax)):
                continue
            v[i] = float(arrs[line][1][ri, int(ax)])
        out[line] = v
    return out["HCT116"], out["HEK293T"]


def promoter_gate(pairs: pd.DataFrame, arrs, axis_pos: dict) -> pd.DataFrame:
    """orion_gate_pass = both Orion HCT116 and HEK293T raw deltas measured and < 0."""
    p = pairs.copy()
    if p.empty:
        p["orion_hct_raw"], p["orion_hek_raw"], p["orion_gate_pass"] = [], [], []
        return p
    hct, hek = _orion_lookup(p, arrs, axis_pos)
    p["orion_hct_raw"], p["orion_hek_raw"] = hct, hek
    both = p["orion_hct_raw"].notna() & p["orion_hek_raw"].notna()
    p["orion_gate_pass"] = both & (p["orion_hct_raw"] < 0) & (p["orion_hek_raw"] < 0)
    return p


def parse_gtf_protein_coding(path: Path = GTF_PATH) -> dict:
    """{gene_id: dict(chrom, tss, sym)} for protein_coding genes with a gene_name (2-50 kb pair source)."""
    genes = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 8)
            if len(p) < 9 or p[2] != "gene":
                continue
            gid = re.search(r'gene_id "([^"]+)"', p[8]).group(1).split(".")[0]
            bt = re.search(r'gene_biotype "([^"]+)"', p[8])
            nm = re.search(r'gene_name "([^"]+)"', p[8])
            if not bt or bt.group(1) != "protein_coding" or not nm:
                continue
            tss = int(p[3]) if p[6] == "+" else int(p[4])
            genes[gid] = dict(chrom=p[0], tss=tss, sym=nm.group(1))
    return genes


def measured_by_control(ctrl_X, genes: list[str]) -> dict:
    s = np.asarray(ctrl_X.sum(axis=0)).ravel()
    cpm = s / s.sum() * 1e6
    return {g: cpm[i] >= MEASURED_CPM_MIN for i, g in enumerate(genes)}


def pairs_2_50kb(targets: list[str], sym2ens: dict, gtf_pc: dict, measured: dict) -> pd.DataFrame:
    by_chrom = {}
    for gid, d in gtf_pc.items():
        by_chrom.setdefault(d["chrom"], []).append((gid, d["tss"], d["sym"]))
    rows = []
    for t in targets:
        e = sym2ens.get(t)
        if e is None or e not in gtf_pc:
            continue
        T = gtf_pc[e]
        for gid, tss, sym in by_chrom.get(T["chrom"], []):
            if gid == e:
                continue
            dist = abs(tss - T["tss"])
            if 2000 < dist <= 50000:
                rows.append(dict(target=t, neighbour=sym, dist=dist, band="2-10kb" if dist <= 10000 else "10-50kb",
                                 neighbour_measured=measured.get(sym, False)))
    return pd.DataFrame(rows, columns=["target", "neighbour", "dist", "band", "neighbour_measured"])


def gate_2_50kb(pairs: pd.DataFrame, genes: list[str], sym2ens: dict, arrs, axis_pos: dict) -> pd.DataFrame:
    gpos = {g: i for i, g in enumerate(genes)}
    p = pairs.copy()
    p["target_ens"] = p["target"].map(sym2ens.get)
    p["neighbour_ens"] = p["neighbour"].map(sym2ens.get)
    p["gene_idx"] = p["neighbour"].map(gpos.get)
    p = p.dropna(subset=["gene_idx", "target_ens", "neighbour_ens"]).copy()
    p["gene_idx"] = p["gene_idx"].astype(int)
    hct, hek = _orion_lookup(p, arrs, axis_pos)
    p["orion_hct_raw"], p["orion_hek_raw"] = hct, hek
    p["gate"] = p["orion_hct_raw"].lt(0) & p["orion_hek_raw"].lt(0)
    return p


# ---------------- D post-processing (row-aligned to an explicit target list) ----------------
def apply_promoter_override(D: np.ndarray, row_targets: list[str], gated: pd.DataFrame) -> tuple[np.ndarray, int]:
    D = D.copy()
    t_pos = {t: i for i, t in enumerate(row_targets)}
    n = 0
    for r in gated[gated["orion_gate_pass"].astype(bool)].itertuples(index=False):
        ti = t_pos.get(r.target)
        if ti is None:
            continue
        D[ti, r.gene_idx] = PROMOTER_NEAR_LFC if r.dist <= PROMOTER_NEAR_BP else PROMOTER_RING_LFC
        n += 1
    return D, n


def apply_cap(D: np.ndarray, row_targets: list[str], gated: pd.DataFrame) -> tuple[np.ndarray, int]:
    D = D.copy()
    t_pos = {t: i for i, t in enumerate(row_targets)}
    n = 0
    for r in gated[gated["gate"].astype(bool)].itertuples(index=False):
        ti = t_pos.get(r.target)
        if ti is None:
            continue
        cap = CAP[r.band]
        if D[ti, r.gene_idx] > cap:
            D[ti, r.gene_idx] = cap
            n += 1
    return D, n


def pb_final(d_pb_prom: np.ndarray, d_cpm_prom: np.ndarray, row_targets: list[str], gated_2_50: pd.DataFrame
             ) -> tuple[np.ndarray, int]:
    """pb-side D: anti-share(pb promoter D, 0.75), rescaled per target to 1.15 x the norm of anti-share(CPM-side
    promoter D, 0.75), then the 2-50 kb cap."""
    import renderer_pds_topline as rpt
    pb, _ = rpt.anti_share(d_pb_prom, PB_ANTI_LAMBDA)
    ref, _ = rpt.anti_share(d_cpm_prom, PB_ANTI_LAMBDA)
    nn = np.linalg.norm(pb, axis=1)
    target = PB_NORM_MULT * np.linalg.norm(ref, axis=1)
    Dp = np.zeros_like(pb)
    s_ = nn > 1e-12
    Dp[s_] = (pb[s_] / nn[s_, None]) * target[s_, None]
    Dp[~s_] = pb[~s_]
    return apply_cap(Dp, row_targets, gated_2_50)
