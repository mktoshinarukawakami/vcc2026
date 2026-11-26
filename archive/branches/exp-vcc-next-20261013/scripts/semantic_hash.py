"""Semantic hash of a prediction h5ad: content-only, independent of the file container.

Streams the matrix in row chunks (backed mode, low memory) and hashes, in this order:
  var names (gene axis), obs `target_gene` and `context` per row, then for every row the canonical CSR form
  (column indices sorted ascending, int32; values as int64 after an exact-integer check).
Two files with the same cells, genes and counts in the same order give the same hash even if the h5ad
encoding, compression or chunking differ. Also reports the checks `vcc prep` enforces (shape, cells per
target per context, raw non-negative integers, max counts per cell, stored entries).

CLI: python scripts/semantic_hash.py <prediction.h5ad> [--json out.json]
"""
from __future__ import annotations

import argparse
import hashlib
import json
from collections import Counter

import anndata as ad
import numpy as np
import scipy.sparse as sp

CHUNK = 6000


def semantic_hash(path: str) -> dict:
    a = ad.read_h5ad(path, backed="r")
    h = hashlib.sha256()
    var = [str(v) for v in a.var_names]
    h.update(("\n".join(var)).encode())
    tg = a.obs["target_gene"].astype(str).to_numpy()
    cx = a.obs["context"].astype(str).to_numpy()
    h.update(("\n".join(f"{t}\t{c}" for t, c in zip(tg, cx))).encode())
    n, g = a.shape
    nnz, max_cell, neg, nonint = 0, 0, 0, 0
    for s in range(0, n, CHUNK):
        X = a.X[s:min(n, s + CHUNK)]
        X = sp.csr_matrix(X)
        X.sort_indices()
        d = X.data
        nonint += int(np.count_nonzero(d != np.round(d)))
        neg += int(np.count_nonzero(d < 0))
        di = d.astype(np.int64)
        h.update(np.diff(X.indptr).astype(np.int64).tobytes())
        h.update(X.indices.astype(np.int32).tobytes())
        h.update(di.tobytes())
        nnz += X.nnz
        if X.shape[0]:
            max_cell = max(max_cell, int(np.asarray(X.sum(axis=1)).max()))
    a.file.close()
    per = Counter(zip(cx, tg))
    cells_per = Counter(per.values())
    return {"semantic_sha256": h.hexdigest(), "n_cells": int(n), "n_genes": int(g),
            "contexts": dict(Counter(cx)), "n_targets_per_context": {c: len({t for (cc, t) in per if cc == c}) for c in set(cx)},
            "cells_per_target_context_histogram": {str(k): v for k, v in cells_per.items()},
            "stored_entries": int(nnz), "max_counts_per_cell": max_cell, "negative_values": neg,
            "non_integer_values": nonint}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("h5ad")
    ap.add_argument("--json")
    args = ap.parse_args()
    out = semantic_hash(args.h5ad)
    out["file"] = args.h5ad
    print(json.dumps(out, indent=1))
    if args.json:
        open(args.json, "w").write(json.dumps(out, indent=1))
