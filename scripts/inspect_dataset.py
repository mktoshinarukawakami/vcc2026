#!/usr/bin/env python3
"""R1: inspect the real .obs/.var structure of an h5ad before writing an adapter.

Never guess column names — run this first and write the output into
`docs/dataset_notes/<id>.md`.

Reads in backed / streamed mode only (R5): never loads `.X` into memory.
Accepts a local path OR an http(s) URL (via fsspec) so a dataset's structure
can be inspected without downloading it in full — useful when a single file
is tens of GB (e.g. GEO supplementary h5ad files).

Usage:
    uv run python scripts/inspect_dataset.py <path-or-url> [--n-genes-sample 20]
"""

from __future__ import annotations

import argparse
import sys

import h5py
import numpy as np

from vcc2026.io.h5ad_utils import open_h5ad as _open
from vcc2026.io.h5ad_utils import resolve_column as _resolve_column


def describe_axis(h5: h5py.File, axis: str, n_top: int = 10) -> None:
    group = h5[axis]
    print(f"\n--- .{axis} ---")
    if isinstance(group, h5py.Group):
        keys = [k for k in group.keys() if k not in ("__categories",)]
    else:
        keys = []
    for key in keys:
        try:
            values = _resolve_column(group, key)
        except Exception as exc:  # pragma: no cover - diagnostic path
            print(f"  {key}: <failed to resolve: {exc}>")
            continue
        n_unique = len(np.unique(values))
        dtype = values.dtype
        print(f"  {key}: dtype={dtype} n_unique={n_unique}")
        if n_unique <= n_top * 3:
            uniq, counts = np.unique(values, return_counts=True)
            order = np.argsort(-counts)
            top = ", ".join(f"{uniq[i]!r}={counts[i]}" for i in order[:n_top])
            print(f"    values: {top}")
        else:
            sample = values[: min(5, len(values))]
            print(f"    sample: {list(sample)}")
        lower_key = key.lower()
        if any(tag in lower_key for tag in ("gene", "target", "pert")):
            candidates = [v for v in np.unique(values) if any(
                tag in str(v).lower() for tag in ("non-targeting", "ntc", "control", "neg", "non_targeting")
            )]
            if candidates:
                print(f"    NTC-like values in {key!r}: {candidates}")
        if "guide" in lower_key or "sg" in lower_key:
            print(f"    (candidate guide column: {key!r}, n_unique={n_unique})")


def describe_X(h5: h5py.File) -> None:
    print("\n--- .X ---")
    x = h5["X"]
    if isinstance(x, h5py.Group):
        print(f"  encoding: sparse (group), keys={list(x.keys())}")
        attrs = dict(x.attrs)
        print(f"  attrs: {attrs}")
        data = x["data"]
        shape = attrs.get("shape")
        if shape is None:
            shape = attrs.get("h5sparse_shape")
        print(f"  data dtype={data.dtype} nnz={data.shape[0]} shape={shape}")
        sample = data[: min(2000, data.shape[0])]
    else:
        print(f"  encoding: dense, shape={x.shape} dtype={x.dtype}")
        sample = x[: min(50, x.shape[0]), : min(2000, x.shape[1])].ravel()
    sample = np.asarray(sample)
    is_int = np.allclose(sample, np.round(sample))
    print(f"  sample min={sample.min():.4g} max={sample.max():.4g} looks_integer={is_int}")
    for other in ("raw", "layers"):
        if other in h5:
            node = h5[other]
            print(f"  .{other} present: keys={list(node.keys()) if isinstance(node, h5py.Group) else node}")


def umi_and_gene_stats(h5: h5py.File, n_cells_sample: int = 20000) -> None:
    print("\n--- per-cell UMI / detected-gene stats (sampled) ---")
    x = h5["X"]
    if isinstance(x, h5py.Group):
        indptr = np.asarray(x["indptr"][...])
        n_cells = len(indptr) - 1
        attrs = dict(x.attrs)
        encoding = attrs.get("encoding-type", "")
        is_csr = "csr" in str(encoding).lower() or "csr" in str(attrs.get("h5sparse_format", "")).lower()
        if not is_csr:
            print("  sparse but not CSR-encoded — skipping per-cell sampling (would need column slicing)")
            return
        rng = np.random.default_rng(0)
        idx = rng.choice(n_cells, size=min(n_cells_sample, n_cells), replace=False)
        idx.sort()
        data = x["data"]
        umi = np.empty(len(idx), dtype=np.float64)
        n_detected = np.empty(len(idx), dtype=np.int64)
        for i, c in enumerate(idx):
            row = data[indptr[c] : indptr[c + 1]]
            umi[i] = row.sum()
            n_detected[i] = (row > 0).sum()
    else:
        n_cells = x.shape[0]
        rng = np.random.default_rng(0)
        idx = rng.choice(n_cells, size=min(n_cells_sample, n_cells), replace=False)
        idx.sort()
        umi = np.empty(len(idx), dtype=np.float64)
        n_detected = np.empty(len(idx), dtype=np.int64)
        chunk = 500
        for start in range(0, len(idx), chunk):
            batch_idx = idx[start : start + chunk]
            rows = x[batch_idx.min() : batch_idx.max() + 1, :]
            offsets = batch_idx - batch_idx.min()
            for j, off in enumerate(offsets):
                r = rows[off]
                umi[start + j] = r.sum()
                n_detected[start + j] = (r > 0).sum()

    print(f"  n_cells_total={n_cells} n_sampled={len(idx)}")
    print(f"  median UMI/cell = {np.median(umi):.1f}")
    print(f"  median detected genes/cell = {np.median(n_detected):.1f}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", help="local path or http(s) URL to an .h5ad file")
    parser.add_argument("--skip-umi-stats", action="store_true", help="skip per-cell UMI sampling (slow on huge remote files)")
    args = parser.parse_args()

    h5, fh = _open(args.path)
    try:
        print(f"=== {args.path} ===")
        print(f"top-level keys: {list(h5.keys())}")
        describe_X(h5)
        for axis in ("obs", "var"):
            if axis in h5:
                describe_axis(h5, axis)
        if "uns" in h5:
            print(f"\n--- .uns keys --- {list(h5['uns'].keys())}")
        if not args.skip_umi_stats:
            umi_and_gene_stats(h5)
    finally:
        h5.close()
        if fh is not None:
            fh.close()


if __name__ == "__main__":
    sys.exit(main())
