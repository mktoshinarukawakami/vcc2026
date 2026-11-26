"""Selective fetch of CD4+ T (GSE314342) pseudobulk rows by HTTP range reads (no 41.5 GB download).

Source: s3://genome-scale-tcell-perturb-seq/marson2025_data/GWCD4i.pseudobulk_merged.h5ad (Virtual Cells
Platform dataset card `genome-scale-tcell-perturb-seq` v1.0, MIT). The file is an AnnData with CSR counts
(278,684 pseudobulks = guide x donor x condition x run; 18,129 genes; uncompressed HDF5 chunks of 42,464 entries,
so a range read transfers only the requested entries).

Rows fetched (culture_condition == Rest):
  - targeting rows with keep_for_DE, whose perturbed_gene_id is a VCC panel target or a harness target
    (data/interim/eval_bundle_v2/{Jurkat,RPE1}/real.h5ad)
  - non-targeting rows with keep_for_DE (the pooled control)
Every fetched row keeps all 18,129 genes (no DE-axis restriction).

Output (data/raw/marson_cd4t/pseudobulk_rest_subset/): counts.npz (scipy CSR, float64 summed counts),
obs.parquet (row metadata incl. n_cells, total_counts, keep flags), var.parquet, fetch_manifest.json (row
indices, remote shape, sha256 of each output file). Re-running skips the fetch if counts.npz exists.

CLI: .venv/bin/python scripts/cd4_pseudobulk_fetch.py [--shards 8]
Rows are split into N shards fetched by N parallel worker processes (the transfer is latency-bound), then merged
in row order; the merged result is identical to a single-process fetch.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

import h5py
import fsspec
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
URL = "https://genome-scale-tcell-perturb-seq.s3.amazonaws.com/marson2025_data/GWCD4i.pseudobulk_merged.h5ad"
OUT = REPO / "data" / "raw" / "marson_cd4t" / "pseudobulk_rest_subset"


def sha(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 22), b""):
            h.update(c)
    return h.hexdigest()


def col(g):
    if isinstance(g, h5py.Group):
        cats = np.array([c.decode() if isinstance(c, bytes) else c for c in g["categories"][:]], dtype=object)
        return cats[g["codes"][:]]
    v = g[:]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in v], dtype=object) if v.dtype.kind in "OS" else v


def wanted_targets() -> set:
    from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference
    s2e = load_symbol_to_ensembl_reference()
    perts = pd.read_csv(REPO / "data/external/vcc_2026_controls/pert_counts.csv")["target_gene"].tolist()
    want = {s2e.get(p) for p in perts}
    for line in ("Jurkat", "RPE1"):
        f = h5py.File(REPO / f"data/interim/eval_bundle_v2/{line}/real.h5ad", "r")
        o = f["obs"]["target_gene"]
        for c in o["categories"][:]:
            c = c.decode() if isinstance(c, bytes) else c
            if c != "non-targeting":
                want.add(c.split(".")[0] if c.startswith("ENSG") else s2e.get(c))
    want.discard(None)
    return want


def _open():
    f = h5py.File(fsspec.filesystem("https", block_size=1 << 20).open(URL, "rb"), "r")
    return f, f["X"]["data"], f["X"]["indices"]


def fetch_rows(rows: np.ndarray, indptr: np.ndarray, out_path: Path, retries: int = 6) -> None:
    if out_path.exists():
        z = np.load(out_path)
        if np.array_equal(z["rows"], rows):
            return  # shard already fetched (resume)
    f, data_ds, ind_ds = _open()
    datas, inds, lens = [], [], []
    for blk in np.split(rows, np.flatnonzero(np.diff(rows) != 1) + 1):
        a, b = int(indptr[blk[0]]), int(indptr[blk[-1] + 1])
        for attempt in range(retries):
            try:
                d = data_ds[a:b]
                ix = ind_ds[a:b].astype(np.int32)
                break
            except Exception as e:  # HTTP timeouts: reopen and retry the same block
                print(f"    retry {attempt + 1} rows {blk[0]}-{blk[-1]}: {type(e).__name__}", flush=True)
                time.sleep(5 * (attempt + 1))
                f, data_ds, ind_ds = _open()
        else:
            raise RuntimeError(f"block rows {blk[0]}-{blk[-1]} failed after {retries} retries")
        off = indptr[blk[0]:blk[-1] + 2] - a
        for k in range(len(blk)):
            datas.append(d[off[k]:off[k + 1]])
            inds.append(ix[off[k]:off[k + 1]])
            lens.append(int(off[k + 1] - off[k]))
    np.savez(out_path, data=np.concatenate(datas), indices=np.concatenate(inds), lens=np.array(lens, np.int64), rows=rows)


def main() -> None:
    import argparse
    from concurrent.futures import ProcessPoolExecutor
    ap = argparse.ArgumentParser()
    ap.add_argument("--shards", type=int, default=8)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if (OUT / "counts.npz").exists():
        print("already fetched:", OUT)
        return
    t0 = time.time()
    f = h5py.File(fsspec.filesystem("https", block_size=1 << 20).open(URL, "rb"), "r")
    shape = tuple(int(x) for x in f["X"].attrs["shape"])
    obs = pd.DataFrame({k: col(f["obs"][k]) for k in f["obs"].keys()})
    var = pd.DataFrame({k: col(f["var"][k]) for k in f["var"].keys()})
    indptr = f["X"]["indptr"][:]
    f.close()
    want = wanted_targets()
    rest = obs["culture_condition"] == "Rest"
    keep = obs["keep_for_DE"].astype(bool)
    sel = (rest & keep & obs["perturbed_gene_id"].isin(want)) | (rest & keep & (obs["guide_type"] == "non-targeting"))
    rows = np.flatnonzero(sel.to_numpy())
    print(f"remote shape {shape}; rows selected {len(rows)} (targets {obs.loc[sel & (obs.guide_type != 'non-targeting'), 'perturbed_gene_id'].nunique()}, "
          f"NTC rows {int((sel & (obs.guide_type == 'non-targeting')).sum())}); metadata {time.time() - t0:.0f}s", flush=True)
    shards = np.array_split(rows, args.shards)
    parts = [OUT / f"_shard_{i}.npz" for i in range(len(shards))]
    with ProcessPoolExecutor(max_workers=len(shards)) as ex:
        futs = [ex.submit(fetch_rows, sh, indptr, pp) for sh, pp in zip(shards, parts)]
        for i, fu in enumerate(futs):
            fu.result()
            print(f"  shard {i + 1}/{len(futs)} done, {time.time() - t0:.0f}s", flush=True)
    datas, inds, lens = [], [], []
    for pp in parts:
        z = np.load(pp)
        datas.append(z["data"]); inds.append(z["indices"]); lens.append(z["lens"])
    lens = np.concatenate(lens)
    ptr = np.concatenate([[0], np.cumsum(lens)])
    X = sp.csr_matrix((np.concatenate(datas), np.concatenate(inds), ptr), shape=(len(rows), shape[1]))
    sp.save_npz(OUT / "counts.npz", X, compressed=False)
    for pp in parts:
        pp.unlink()
    o = obs.iloc[rows].copy()
    o.insert(0, "remote_row", rows)
    for c in o.columns:
        if o[c].dtype == object:
            o[c] = o[c].astype(str)
    o.to_parquet(OUT / "obs.parquet", index=False)
    var.astype(str).to_parquet(OUT / "var.parquet", index=False)
    tot = np.asarray(X.sum(axis=1)).ravel()
    rel = np.abs(tot / np.maximum(o["total_counts"].to_numpy(dtype=float), 1) - 1)
    nnz_expected = int((indptr[rows + 1] - indptr[rows]).sum())
    manifest = {"source": URL, "remote_shape": shape, "rows": int(len(rows)), "nnz": int(X.nnz),
                "nnz_expected_from_indptr": nnz_expected,
                "row_total_vs_obs_total_counts_max_rel_diff": float(rel.max()),
                "seconds": round(time.time() - t0, 1), "shards": len(shards),
                "sha256": {n: sha(OUT / n) for n in ("counts.npz", "obs.parquet", "var.parquet")}}
    (OUT / "fetch_manifest.json").write_text(json.dumps(manifest, indent=1))
    print(json.dumps(manifest, indent=1), flush=True)


if __name__ == "__main__":
    main()
