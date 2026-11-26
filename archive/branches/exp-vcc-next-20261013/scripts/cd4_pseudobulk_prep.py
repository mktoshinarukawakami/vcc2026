"""CD4+ T pseudobulk -> per-target CPM + total_t on the active axis, with the SAME rules as the K562 bulk prep
(scripts/gwps_bulk_shrinkage_prep.py), so the pseudocount shrinkage can be applied at load time exactly as for
K562 (`pseudocount_shrinkage.shrink_cpm_toward_control`).

Rules (mirroring the K562 prep):
  - row CPM = summed counts / row total_counts x 1e6 (total over all 18,129 measured features)
  - target CPM = n_cells-weighted mean of its rows' CPM (rows: Rest, keep_for_DE)
  - total_t = n_cells-weighted mean per-cell UMI x pooled n_cells (= sum of the rows' total_counts)
  - control = n_cells-weighted mean CPM over the non-targeting rows (Rest, keep_for_DE)
  - source genes -> active axis through experiments/cd4_bulk_w05/pseudobulk_axis_map.csv (unique mappings only);
    axis genes CD4 does not measure stay 0 in cpm_axis and False in detected_axis (never treated as observed 0)
  - targets with the authors' distal_offtarget_flag (DE-stats obs, Rest) are excluded; neighboring_gene_KD is kept
The DE table's log_fc / lfcSE are not used.

Outputs: data/interim/marson_cd4t_pseudobulk_shrinkable.parquet (target_gene [Ensembl], n_cells, total_t,
cpm_axis), data/interim/marson_cd4t_pseudobulk_ntc_cpm_axis.npy, ..._detected_axis.npy, a JSON summary.

CLI: .venv-ce/bin/python3 scripts/cd4_pseudobulk_prep.py
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
SUB = REPO / "data" / "raw" / "marson_cd4t" / "pseudobulk_rest_subset"
MAP = REPO / "experiments" / "cd4_bulk_w05" / "pseudobulk_axis_map.csv"
DE_STATS = REPO / "data" / "raw" / "marson_cd4t" / "GWCD4i.DE_stats.h5ad"
INT = REPO / "data" / "interim"
OUT_PQ = INT / "marson_cd4t_pseudobulk_shrinkable.parquet"
OUT_NTC = INT / "marson_cd4t_pseudobulk_ntc_cpm_axis.npy"
OUT_DET = INT / "marson_cd4t_pseudobulk_detected_axis.npy"
OUT_JSON = REPO / "experiments" / "cd4_bulk_w05" / "cd4_prep_summary.json"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 22), b""):
            h.update(c)
    return h.hexdigest()


def distal_flagged() -> set:
    f = h5py.File(DE_STATS, "r")
    obs = f["obs"]

    def col(k):
        g = obs[k]
        if isinstance(g, h5py.Group):
            cats = np.array([c.decode() if isinstance(c, bytes) else c for c in g["categories"][:]], dtype=object)
            return cats[g["codes"][:]]
        return g[:]
    d = pd.DataFrame({k: col(k) for k in ("target_contrast", "culture_condition", "distal_offtarget_flag")})
    d = d[d.culture_condition == "Rest"]
    return set(d.loc[d.distal_offtarget_flag.astype(bool), "target_contrast"])


def main():
    from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference
    axis = resolve_active_axis()
    s2e = load_symbol_to_ensembl_reference()
    # active axis is symbol-keyed (official 18,533) or Ensembl-keyed; map official symbol -> axis index
    ax_ids = list(axis.ensembl_ids)
    ax_pos = {g: i for i, g in enumerate(ax_ids)}
    X = sp.load_npz(SUB / "counts.npz").tocsr()
    obs = pd.read_parquet(SUB / "obs.parquet")
    var = pd.read_parquet(SUB / "var.parquet")
    amap = pd.read_csv(MAP)
    amap = amap[amap.route.isin(["ensembl", "symbol_only"])]
    src_idx = {g: i for i, g in enumerate(var["gene_ids"])}
    cols, axis_idx = [], []
    for r in amap.itertuples():
        e = s2e.get(r.official)
        j = ax_pos.get(e) if e is not None else None
        if j is None:
            j = ax_pos.get(r.official)
        if j is not None and r.gene_ids in src_idx:
            cols.append(src_idx[r.gene_ids])
            axis_idx.append(j)
    cols, axis_idx = np.array(cols), np.array(axis_idx)
    assert len(set(axis_idx)) == len(axis_idx), "two source genes on one axis gene"
    n_axis = len(ax_ids)
    detected = np.zeros(n_axis, bool)
    detected[axis_idx] = True

    tot = obs["total_counts"].to_numpy(dtype=float)
    ncell = obs["n_cells"].to_numpy(dtype=float)
    cpm = X.multiply(1e6 / np.maximum(tot, 1.0)[:, None]).tocsr()  # row CPM over all measured features
    is_ntc = (obs["guide_type"] == "non-targeting").to_numpy()
    w_ok = ncell > 0
    ntc_rows = np.flatnonzero(is_ntc & w_ok)
    ntc_local = np.asarray(cpm[ntc_rows].multiply(ncell[ntc_rows][:, None]).sum(axis=0)).ravel() / ncell[ntc_rows].sum()
    ntc_axis = np.zeros(n_axis)
    ntc_axis[axis_idx] = ntc_local[cols]

    flagged = distal_flagged()
    rows_out, excluded = [], []
    tg = obs["perturbed_gene_id"].astype(str).to_numpy()
    for t in sorted(set(tg[~is_ntc])):
        if t in flagged:
            excluded.append(t)
            continue
        idx = np.flatnonzero((tg == t) & ~is_ntc & w_ok)
        if len(idx) == 0:
            continue
        w = ncell[idx]
        tcpm = np.asarray(cpm[idx].multiply(w[:, None]).sum(axis=0)).ravel() / w.sum()
        umi_per_cell = tot[idx] / w
        total_t = float(np.average(umi_per_cell, weights=w) * w.sum())
        cpm_axis = np.zeros(n_axis)
        cpm_axis[axis_idx] = tcpm[cols]
        rows_out.append(dict(target_gene=t, n_cells=float(w.sum()), total_t=total_t, n_rows=int(len(idx)),
                             cpm_axis=cpm_axis.tolist()))
    df = pd.DataFrame(rows_out)
    df.to_parquet(OUT_PQ, index=False)
    np.save(OUT_NTC, ntc_axis)
    np.save(OUT_DET, detected)
    summ = {"targets": int(len(df)), "excluded_distal_offtarget": excluded, "ntc_rows": int(len(ntc_rows)),
            "ntc_cells": float(ncell[ntc_rows].sum()), "axis_genes_detected": int(detected.sum()), "axis_len": n_axis,
            "n_cells_median": float(df.n_cells.median()), "total_t_median": float(df.total_t.median()),
            "sha256": {p.name: sha(p) for p in (OUT_PQ, OUT_NTC, OUT_DET)}}
    OUT_JSON.write_text(json.dumps(summ, indent=1))
    print(json.dumps({k: v for k, v in summ.items() if k != "excluded_distal_offtarget"}, indent=1))


if __name__ == "__main__":
    main()
