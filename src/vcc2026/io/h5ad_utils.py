"""Shared h5ad on-disk decoding helpers (R5: backed/chunked access only).

Used by both `scripts/inspect_dataset.py` (R1 structure inspection) and the
adapters — the anndata categorical/nullable encodings are the same problem
in both places.
"""

from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np


def open_h5ad(path_or_url: str | Path):
    """Open a local path or an http(s) URL (via fsspec) as an h5py.File.

    Returns (h5py.File, extra_handle_to_close_or_None). Used when a source
    file is too large to justify downloading in full just to build a
    validation-scale sanity-check subsample (R5) — see docs/dataset_notes/nadig.md.
    """
    path_or_url = str(path_or_url)
    if path_or_url.startswith("http://") or path_or_url.startswith("https://"):
        import fsspec

        fs = fsspec.filesystem(path_or_url.split("://", 1)[0])
        f = fs.open(path_or_url, "rb")
        return h5py.File(f, "r"), f
    return h5py.File(path_or_url, "r"), None


def decode(arr) -> np.ndarray:
    out = np.asarray(arr)
    if out.dtype.kind in ("S", "O"):
        out = np.array([x.decode() if isinstance(x, bytes) else x for x in out])
    return out


def resolve_column(group: h5py.Group, key: str) -> np.ndarray:
    """Resolve one .obs/.var column to its actual values.

    Handles the anndata on-disk encodings seen across these datasets:
    - plain array
    - modern categorical: h5py.Group, encoding-type 'categorical' ('categories' + 'codes')
    - nullable string/int/bool array: h5py.Group, encoding-type 'nullable-*' ('values' + 'mask')
    - legacy categorical: parent-level '__categories' group + integer code array
    """
    node = group[key]
    if isinstance(node, h5py.Group):
        encoding = node.attrs.get("encoding-type", "")
        if encoding == "categorical" or ("categories" in node and "codes" in node):
            cats = decode(node["categories"][...])
            codes = np.asarray(node["codes"][...])
            return np.where(codes < 0, "NaN", cats[np.clip(codes, 0, len(cats) - 1)])
        if "values" in node:
            values = decode(node["values"][...])
            if "mask" in node:
                mask = np.asarray(node["mask"][...])
                values = values.astype(object)
                values[mask] = "NaN"
            return values
        raise ValueError(f"unrecognized group encoding {encoding!r} for {key!r}: keys={list(node.keys())}")
    codes_or_values = np.asarray(node[...])
    legacy_cats_group = group.get("__categories")
    if legacy_cats_group is not None and key in legacy_cats_group and np.issubdtype(codes_or_values.dtype, np.integer):
        cats = decode(legacy_cats_group[key][...])
        return cats[np.clip(codes_or_values, 0, len(cats) - 1)]
    return decode(codes_or_values)
