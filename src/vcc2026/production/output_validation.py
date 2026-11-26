"""Output validation of a rendered prediction against its spec (item 2c; the READY_FOR_PREP gate).

One streaming pass (backed mode) gives the semantic SHA-256 (same definition as the Item 1 compat harness:
var names, then target\\tcontext per row, then per row the canonical CSR form), a SHA-256 and count totals per
(context, target) block, and the value checks. Checks:
  shape = (sum of output cells, gene count); per-context cells and target counts as in the spec; block order
  and cells per block as in the spec; no missing / extra / duplicate blocks or contexts; obs index
  deterministic (<context>_<row within context>); var names = the spec gene axis, in order; integer raw counts,
  no negative values, no NaN / Inf; max total counts per cell and stored entries within config output_limits;
  for calibrate_b_claim runs, every context's final B/claim inside the accepted window.
Writes <run_dir>/output_validation.json, output_validation.md and block_hashes.tsv.
"""
from __future__ import annotations

import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np

SEMANTIC_CHUNK_ROWS = 6000  # part of the semantic hash definition (vcc_exp/scripts/semantic_hash.py CHUNK)


def scan(path: Path, chunk_rows: int = SEMANTIC_CHUNK_ROWS) -> dict:
    import anndata as ad
    import scipy.sparse as sp
    a = ad.read_h5ad(path, backed="r")
    h = hashlib.sha256()
    var = [str(v) for v in a.var_names]
    h.update("\n".join(var).encode())
    tg = a.obs["target_gene"].astype(str).to_numpy()
    cx = a.obs["context"].astype(str).to_numpy()
    h.update("\n".join(f"{t}\t{c}" for t, c in zip(tg, cx)).encode())
    obs_names = [str(v) for v in a.obs_names]
    blocks, s0 = [], 0
    for i in range(1, len(cx) + 1):
        if i == len(cx) or cx[i] != cx[s0] or tg[i] != tg[s0]:
            blocks.append((cx[s0], tg[s0], s0, i))
            s0 = i
    n, g = a.shape
    x_dtype = str(a.X.dtype)
    nnz = max_cell = neg = nonint = nan = inf = 0
    out, bi, pend = [], 0, {}
    for s in range(0, n, chunk_rows):
        e = min(n, s + chunk_rows)
        X = sp.csr_matrix(a.X[s:e])
        X.sort_indices()
        d = X.data
        if np.issubdtype(d.dtype, np.floating):
            nan += int(np.isnan(d).sum())
            inf += int(np.isinf(d).sum())
            fin = np.isfinite(d)
            nonint += int((d[fin] != np.round(d[fin])).sum())
        neg += int((d < 0).sum())
        di = d.astype(np.int64)
        lens = np.diff(X.indptr).astype(np.int64)
        idx = X.indices.astype(np.int32)
        h.update(lens.tobytes())
        h.update(idx.tobytes())
        h.update(di.tobytes())
        nnz += X.nnz
        if X.shape[0]:
            max_cell = max(max_cell, int(np.asarray(X.sum(axis=1)).max()))
        while bi < len(blocks) and blocks[bi][2] < e:      # per-block hashes; a block may span chunks
            c, t, b0, b1 = blocks[bi]
            r0, r1 = max(b0, s) - s, min(b1, e) - s
            hb = pend.setdefault(bi, dict(lens=[], idx=[], di=[]))
            p0, p1 = X.indptr[r0], X.indptr[r1]
            hb["lens"].append(lens[r0:r1])
            hb["idx"].append(idx[p0:p1])
            hb["di"].append(di[p0:p1])
            if b1 <= e:                 # hash the whole block at once: independent of the chunking
                bl, bx, bd = (np.concatenate(hb[k]) for k in ("lens", "idx", "di"))
                hh = hashlib.sha256()
                hh.update(bl.tobytes())
                hh.update(bx.tobytes())
                hh.update(bd.tobytes())
                out.append(dict(block=bi, context=c, target=t, rows=b1 - b0, sha256=hh.hexdigest(),
                                total=int(bd.sum()), nnz=int(bd.size)))
                del pend[bi]
                bi += 1
            else:
                break
    a.file.close()
    return dict(semantic_sha256=h.hexdigest(), shape=[int(n), int(g)], var_names=var, obs_names=obs_names,
                contexts=cx, targets=tg, blocks=out, x_dtype=x_dtype, stored_entries=int(nnz), max_counts_per_cell=max_cell,
                negative_values=neg, non_integer_values=nonint, nan_values=nan, inf_values=inf)


def validate(pred_path: Path, spec, cfg: dict, run_dir: Path, prediction_sha256: str,
             final_ratios: dict | None = None, accepted: tuple | None = None) -> dict:
    import pandas as pd
    lim = cfg["output_limits"]
    sc = scan(pred_path)
    exp_blocks = [(cs.context_id, t, cs.output_cells[t]) for cs in spec.contexts for t in cs.targets]
    got_blocks = [(b["context"], b["target"], b["rows"]) for b in sc["blocks"]]
    exp_obs = [f"{cs.context_id}_{j}" for cs in spec.contexts for j in range(sum(cs.output_cells.values()))]
    per_ctx_cells = dict(Counter(sc["contexts"]))
    per_ctx_targets = {c: len({b[1] for b in got_blocks if b[0] == c}) for c in per_ctx_cells}
    keys = [(c, t) for c, t, _ in got_blocks]
    checks = dict(
        shape=sc["shape"] == [len(exp_obs), len(spec.genes)],
        contexts_exact=sorted(per_ctx_cells) == sorted(spec.context_ids),
        cells_per_context={cs.context_id: per_ctx_cells.get(cs.context_id) == sum(cs.output_cells.values())
                           for cs in spec.contexts},
        targets_per_context={cs.context_id: per_ctx_targets.get(cs.context_id) == len(cs.targets) for cs in spec.contexts},
        block_order_and_cells_equal_spec=got_blocks == exp_blocks,
        no_duplicate_blocks=len(keys) == len(set(keys)),
        no_missing_or_extra_targets=set(keys) == {(c, t) for c, t, _ in exp_blocks},
        obs_index_deterministic=sc["obs_names"] == exp_obs,
        var_names_equal_gene_axis=sc["var_names"] == spec.genes,
        integer_dtype=np.issubdtype(np.dtype(sc["x_dtype"]), np.integer),
        integer_values=sc["non_integer_values"] == 0, nonnegative=sc["negative_values"] == 0,
        no_nan=sc["nan_values"] == 0, no_inf=sc["inf_values"] == 0,
        max_counts_per_cell_within_limit=sc["max_counts_per_cell"] <= int(lim["max_counts_per_cell"]),
        stored_entries_within_limit=sc["stored_entries"] <= float(lim["max_stored_entries"]))
    if final_ratios is not None:
        lo, hi = accepted
        checks["final_b_over_claim_in_window"] = {c: (r is not None and lo <= r <= hi) for c, r in final_ratios.items()}
    flat = [v if isinstance(v, bool) else all(v.values()) for v in checks.values()]
    run_dir = Path(run_dir)
    bdf = pd.DataFrame(sc["blocks"])
    bdf.to_csv(run_dir / "block_hashes.tsv", sep="\t", index=False)
    totals_ctx = bdf.groupby("context", sort=False)["total"].sum().astype(int).to_dict()
    res = dict(prediction=str(pred_path), prediction_sha256=prediction_sha256, spec_sha256=spec.spec_sha256,
               semantic_sha256=sc["semantic_sha256"], shape=sc["shape"], n_blocks=len(sc["blocks"]),
               cells_per_context=per_ctx_cells, targets_per_context=per_ctx_targets, x_dtype=sc["x_dtype"],
               stored_entries=sc["stored_entries"], max_counts_per_cell=sc["max_counts_per_cell"],
               negative_values=sc["negative_values"], non_integer_values=sc["non_integer_values"],
               nan_values=sc["nan_values"], inf_values=sc["inf_values"], total_counts_per_context=totals_ctx,
               total_counts=int(bdf["total"].sum()), limits=lim, final_b_over_claim=final_ratios,
               block_hashes_sha256=hashlib.sha256((run_dir / "block_hashes.tsv").read_bytes()).hexdigest(),
               checks=checks, verdict="PASS" if all(flat) else "FAIL")
    (run_dir / "output_validation.json").write_text(json.dumps(res, indent=1, default=str))
    L = [f"# Output validation: {res['verdict']}", "", f"- prediction `{pred_path}` sha256 `{prediction_sha256}`",
         f"- spec `{spec.spec_sha256}`; semantic `{res['semantic_sha256']}`; shape {res['shape']}; blocks {res['n_blocks']}",
         f"- cells per context {per_ctx_cells}; targets per context {per_ctx_targets}",
         f"- stored entries {res['stored_entries']} (limit {lim['max_stored_entries']}); max counts per cell "
         f"{res['max_counts_per_cell']} (limit {lim['max_counts_per_cell']}); dtype {res['x_dtype']}",
         f"- negative {res['negative_values']}, non-integer {res['non_integer_values']}, NaN {res['nan_values']}, Inf {res['inf_values']}",
         f"- total counts per context {totals_ctx}; final B/claim {final_ratios}", "", "## Checks", ""]
    L += [f"- {'PASS' if (v if isinstance(v, bool) else all(v.values())) else 'FAIL'} {k}: {v}" for k, v in checks.items()]
    (run_dir / "output_validation.md").write_text("\n".join(L) + "\n")
    return res
