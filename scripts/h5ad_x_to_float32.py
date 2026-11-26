"""Stream-convert an h5ad's CSR X/data array from int -> float32, writing a
fresh sibling file, chunked via h5py so peak RSS stays ~1GB rather than
loading the whole ~16GB matrix. Needed before `vcc prep`, whose
`.astype(float32, copy=copy)` allocates a full second copy (~35GB, OOMs this
25GB box) whenever the source dtype differs -- feeding it an already-float32
X makes that a true no-op.

Usage:
  uv run --no-sync python scripts/h5ad_x_to_float32.py IN.h5ad OUT.h5ad
"""
from __future__ import annotations

import sys
import time

import h5py
import numpy as np

B = 1 << 25  # 32Mi elements per chunk (~128MB float32)


def main() -> None:
    src, dst = sys.argv[1], sys.argv[2]
    t0 = time.time()
    with h5py.File(src, "r") as fi, h5py.File(dst, "w") as fo:
        fo.attrs.update(fi.attrs)
        for k in fi.keys():
            if k != "X":
                fi.copy(k, fo)
        gX = fo.create_group("X")
        gX.attrs.update(fi["X"].attrs)
        fi.copy("X/indices", gX)
        fi.copy("X/indptr", gX)
        din = fi["X/data"]
        n = din.shape[0]
        print(f"X/data: {n} nnz, {din.dtype} -> float32", flush=True)
        dout = gX.create_dataset("data", shape=(n,), dtype=np.float32,
                                 chunks=din.chunks or True)
        for s in range(0, n, B):
            e = min(s + B, n)
            dout[s:e] = din[s:e].astype(np.float32)
            if s % (B * 16) == 0:
                print(f"  {s}/{n}  ({time.time() - t0:.0f}s)", flush=True)
    print(f"done -> {dst}  ({time.time() - t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
