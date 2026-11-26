"""Backed-mode check: candidate prediction obs/var equal the parent's (only X may differ). Writes OBS_VAR_CHECK.json."""
import hashlib
import json
import sys
from pathlib import Path

import anndata as ad
import pandas as pd

parent, cand, out = map(Path, sys.argv[1:4])
a = ad.read_h5ad(parent, backed="r")
b = ad.read_h5ad(cand, backed="r")


def frame_sha(df: pd.DataFrame) -> str:
    h = hashlib.sha256()
    h.update("\x1f".join(map(str, df.index)).encode())
    for col in df.columns:
        h.update(col.encode())
        h.update("\x1f".join(map(str, df[col].tolist())).encode())
    return h.hexdigest()


res = dict(parent=str(parent), candidate=str(cand), shape_parent=list(a.shape), shape_candidate=list(b.shape),
           obs_columns_equal=list(a.obs.columns) == list(b.obs.columns),
           var_columns_equal=list(a.var.columns) == list(b.var.columns),
           obs_sha_parent=frame_sha(a.obs), obs_sha_candidate=frame_sha(b.obs),
           var_sha_parent=frame_sha(a.var), var_sha_candidate=frame_sha(b.var),
           x_dtype_parent=str(a.X.dtype), x_dtype_candidate=str(b.X.dtype))
res["status"] = "PASS" if (res["shape_parent"] == res["shape_candidate"] == [360000, 18533]
                           and res["obs_sha_parent"] == res["obs_sha_candidate"]
                           and res["var_sha_parent"] == res["var_sha_candidate"]
                           and res["x_dtype_parent"] == res["x_dtype_candidate"]) else "FAIL"
with out.open("x") as handle:
    json.dump(res, handle, indent=1)
print(json.dumps({k: res[k] for k in ("status", "shape_candidate", "obs_columns_equal", "var_columns_equal", "x_dtype_candidate")}))
sys.exit(0 if res["status"] == "PASS" else 1)
