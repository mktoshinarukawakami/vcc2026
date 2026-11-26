"""H1 (vcc2025) as a 3rd harness evaluation line (2026-09-16 user spec,
top priority).

Diagnosis for why this is needed now: SVD deflation, REACH call-budget, and
v4 (K562-primary) all split Jurkat vs RPE1 in OPPOSITE directions this
session -- with only 2 lines, a 1-1 split can't be adjudicated, and
production averages 3 contexts, so a 2-line-split finding is genuinely
unreadable for production. H1 (VCC2025's own H1 hESC data) adds a 3rd,
biologically distant line (pluripotent stem cell vs Jurkat's suspension
T-cell and RPE1's retinal epithelium) -- lets these splits resolve 2-1
either way, AND (since H1 is the only harness line built on the SAME 10x
Flex assay as the real submission contexts A/B/C) gives a 3rd, differently
-positioned anchor point for line-distance-based metric extrapolation.

Mirrors build_evaluation_bundle.py's Jurkat(nadig)/RPE1(replogle) pattern
exactly (same build_bundle_for_line contract -> the SAME b-anchor/r-anchor
machinery via `prep-real-bundle --anchor-splits 5 --anchor-base-seed 0`:
b-anchor = mean response across all perturbations, r-anchor = 5 seeded
200+200 cell splits -- both computed identically to Jurkat/RPE1, no new
logic needed here). Pools all 3 real vcc2025 partitions (train+validation+
test, 300 targets total, scripts/merge_vcc2025_partitions.py) since NONE of
them are used as a vote source (H1 was evaluated and explicitly NOT adopted
as a source -- see memory/vcc2025-h1-full-ingestion.md) -- no circularity
concern the way Jurkat/RPE1 avoid using their own line as a source.

Memory-safe rewrite (2026-09-16): the first attempt OOM'd (RSS ~24GB) by
densifying and vstacking three ~18102-gene float64 arrays in memory at
once (~17.5GB+ for the arrays alone, more during the vstack). This version
stays sparse throughout (remap columns via COO index rewrite, never
densify) and writes each partition straight to its own small h5ad, then
uses anndata's concat_on_disk (same memory-safe pattern as
build_v11_dualmoment_render.py) to join them -- peak RSS is one
partition's sparse matrix, not all three combined.

adata_Validation.h5ad / adata_Test.h5ad lack a var/gene_id column (see
src/vcc2026/io/adapters/vcc2025.py's 2026-09-15 fix) -- same fallback here.

CLI: uv run --no-sync python scripts/build_h1_harness_bundle.py
Writes data/interim/eval_bundle_v2/H1/{real.h5ad,bundle/}
"""
from __future__ import annotations

import gc
import sys
from collections import defaultdict
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
from vcc2026.harmonize.genes import build_column_map, load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402
from vcc2026.io.h5ad_utils import resolve_column  # noqa: E402
from build_evaluation_bundle import build_bundle_for_line, drop_too_few_cells, MAX_CELLS_PER_TARGET, MAX_NTC_CELLS  # noqa: E402
from vcc2026.io.adapters.vcc2025 import _resolve_target_symbols  # noqa: E402

RAW_PATHS = [
    REPO / "data" / "raw" / "vcc2025_real" / "train" / "adata_Training.h5ad",
    REPO / "data" / "raw" / "vcc2025_real" / "validation" / "adata_Validation.h5ad",
    REPO / "data" / "raw" / "vcc2025_real" / "test" / "adata_Test.h5ad",
]
SEED = 111101
WORK = REPO / "data" / "interim" / "eval_bundle_v2" / "H1"
TMP = WORK / "_parts"
ROW_CHUNK = 5000


def scan_partition(h5ad_path: Path, axis, broad_ref) -> dict:
    """Cheap obs/var-only pass (no X read): resolves target_gene to Ensembl
    IDs and groups row indices by target. Returns everything
    extract_partition_rows needs, plus the raw by_target dict so main() can
    do a GLOBAL (pool-then-cap) NTC selection across all 3 partitions --
    2026-09-16 user finding: capping MAX_NTC_CELLS independently per
    partition before pooling inflates H1's NTC to 3x Jurkat/RPE1's (9000 vs
    3000), which is an implementation artifact (all 3 partitions are the
    same H1 cell line), not a real scale difference -- unlike the target
    count (300 vs Jurkat/RPE1's coverage-subset 184/185) and gene panel
    width (17681 vs ~8100), which ARE real properties of the richer vcc2025
    source and must NOT be trimmed to "match" Jurkat/RPE1.
    """
    with h5py.File(h5ad_path, "r") as h5:
        var_symbol = resolve_column(h5["var"], "_index").tolist()
        try:
            var_gene_id = resolve_column(h5["var"], "gene_id").tolist()
        except KeyError:
            var_gene_id = [broad_ref.get(s, "") for s in var_symbol]
        cmap = build_column_map(axis, var_gene_id)

        obs_target_symbol = resolve_column(h5["obs"], "target_gene").tolist()
        var_symbol_to_ensembl = dict(zip(var_symbol, var_gene_id))
        obs_target, unresolved = _resolve_target_symbols(obs_target_symbol, var_symbol_to_ensembl)
        if unresolved:
            print(f"  {h5ad_path.parent.name}: {len(unresolved)} target symbols unresolved to Ensembl "
                  f"(kept as raw symbol, R2): {unresolved[:5]}{'...' if len(unresolved) > 5 else ''}", flush=True)
        by_target: dict[str, list[int]] = defaultdict(list)
        for i, t in enumerate(obs_target):
            by_target[t].append(i)

    return {
        "h5ad_path": h5ad_path, "var_symbol": var_symbol, "cmap": cmap,
        "obs_target": obs_target, "by_target": by_target,
    }


def extract_partition_rows(h5ad_path: Path, selected_idx: np.ndarray, obs_target: list[str],
                            var_symbol: list[str], cmap, detected_idx, axis) -> tuple[Path, int]:
    """Given the FINAL selected row set (already NTC-global-capped and
    per-target-capped by the caller), remaps columns onto the canonical axis
    restricted to detected_idx, entirely in sparse form, and writes the
    result to its own small h5ad. Returns (part_path, n_targets_in_partition).

    2026-09-16 second rewrite: `ad.read_h5ad(..., backed="r").X[selected_idx, :]`
    OOM'd (RSS ~16GB+ and climbing, never even reached write_h5ad) on the
    221k-row train partition -- anndata's backed sparse fancy-row-indexing
    does not scale to an arbitrary large row-index array. This version reads
    the raw h5py CSR group directly in bounded ROW_CHUNK-row blocks (indptr
    fully -- cheap, it's 1 int per row -- then only the indices/data slice
    for that block's row range), extracts just the selected rows within each
    block, and discards the block immediately -- peak memory is one chunk's
    nnz, never the full matrix. Same style as
    src/vcc2026/io/adapters/vcc2025.py's _iter_row_chunks (CLAUDE.md R5).
    """
    n_targets = len({obs_target[i] for i in selected_idx} - {"non-targeting"})
    print(f"  {h5ad_path.parent.name}: {n_targets} targets, {len(selected_idx)} cells selected", flush=True)

    # canonical-axis position for detected_idx columns only, -1 elsewhere
    # (local var column -> position within the FINAL detected-gene panel)
    detected_pos = {ax_i: j for j, ax_i in enumerate(detected_idx)}
    col_to_final = np.full(len(var_symbol), -1, dtype=np.int64)
    for local_col, ax_i in enumerate(cmap.col_to_axis):
        if ax_i >= 0 and ax_i in detected_pos:
            col_to_final[local_col] = detected_pos[ax_i]

    with h5py.File(h5ad_path, "r") as h5:
        x = h5["X"]
        indptr = np.asarray(x["indptr"][...])
        n_source_cells = len(indptr) - 1
        data_ds, indices_ds = x["data"], x["indices"]

        row_blocks = []
        n_sel = len(selected_idx)
        pos = 0
        for start in range(0, n_source_cells, ROW_CHUNK):
            end = min(start + ROW_CHUNK, n_source_cells)
            block_rows = []
            while pos < n_sel and selected_idx[pos] < end:
                block_rows.append(int(selected_idx[pos]))
                pos += 1
            if not block_rows:
                continue
            data_start, data_end = int(indptr[start]), int(indptr[end])
            chunk_indices = indices_ds[data_start:data_end]
            chunk_data = data_ds[data_start:data_end]
            local_indptr = indptr[start:end + 1] - data_start

            rows_out, cols_out, data_out = [], [], []
            for i, row in enumerate(block_rows):
                local_row = row - start
                s, e = int(local_indptr[local_row]), int(local_indptr[local_row + 1])
                if e == s:
                    continue
                cols = chunk_indices[s:e]
                vals = chunk_data[s:e]
                final_cols = col_to_final[cols]
                keep = final_cols >= 0
                if not keep.any():
                    continue
                rows_out.append(np.full(int(keep.sum()), i, dtype=np.int64))
                cols_out.append(final_cols[keep])
                data_out.append(vals[keep])
            del chunk_indices, chunk_data

            if rows_out:
                block_csr = sp.csr_matrix(
                    (np.concatenate(data_out), (np.concatenate(rows_out), np.concatenate(cols_out))),
                    shape=(len(block_rows), len(detected_idx)), dtype=np.int32,
                )
            else:
                block_csr = sp.csr_matrix((len(block_rows), len(detected_idx)), dtype=np.int32)
            row_blocks.append(block_csr)

    remapped = sp.vstack(row_blocks, format="csr") if row_blocks else sp.csr_matrix(
        (0, len(detected_idx)), dtype=np.int32)
    del row_blocks
    gc.collect()

    # explicit globally-unique obs_names (partition-prefixed source row index)
    # -- without this, AnnData assigns each partition file its own default
    # "0","1","2",... RangeIndex, which collides across all 3 partitions
    # after concat_on_disk. That collision is EXACTLY what broke
    # prep-real-bundle's anchor-split independence check (2026-09-17 finding:
    # "the two halves share 24 control cell(s)" -- cells from different
    # partitions with the same numeric-string name were misidentified as the
    # same physical cell).
    part_name = h5ad_path.parent.name
    obs = pd.DataFrame({"target_gene": [obs_target[i] for i in selected_idx]},
                        index=[f"{part_name}_{i}" for i in selected_idx])
    var = pd.DataFrame(index=[axis.ensembl_ids[i] for i in detected_idx])
    part_path = TMP / f"{part_name}.h5ad"
    ad.AnnData(X=remapped, obs=obs, var=var).write_h5ad(part_path)
    del remapped
    gc.collect()
    return part_path, n_targets


def main() -> None:
    TMP.mkdir(parents=True, exist_ok=True)
    axis = resolve_active_axis()
    broad_ref = load_symbol_to_ensembl_reference()
    rng = np.random.default_rng(SEED)

    # detected_idx (which canonical genes this data actually covers) only
    # needs computing once -- all 3 partitions share the identical gene
    # panel/order (verified in docs/dataset_notes/vcc2025.md).
    with h5py.File(RAW_PATHS[0], "r") as h5:
        var_symbol = resolve_column(h5["var"], "_index").tolist()
        var_gene_id = resolve_column(h5["var"], "gene_id").tolist()
    cmap0 = build_column_map(axis, var_gene_id)
    detected_idx = np.flatnonzero(cmap0.detected_mask)
    print(f"canonical axis: {len(axis.ensembl_ids)} genes, {len(detected_idx)} detected in vcc2025's panel",
          flush=True)

    print("scanning obs/var for all 3 partitions (cheap, no X read)...", flush=True)
    scans = [scan_partition(h5ad_path, axis, broad_ref) for h5ad_path in RAW_PATHS]

    # non-NTC targets never cross partitions (train/validation/test cover
    # disjoint target sets), so the existing per-partition 400/target cap is
    # already correct -- cap it here now that all 3 scans are in hand.
    non_ntc_selected: list[list[int]] = []
    for s in scans:
        sel = []
        for target, idx_list in s["by_target"].items():
            if target == "non-targeting":
                continue
            idx_arr = np.asarray(idx_list)
            if len(idx_arr) > MAX_CELLS_PER_TARGET:
                idx_arr = rng.choice(idx_arr, size=MAX_CELLS_PER_TARGET, replace=False)
            sel.append(idx_arr)
        non_ntc_selected.append(np.concatenate(sel) if sel else np.array([], dtype=np.int64))

    # GLOBAL (pool-then-cap) NTC selection across all 3 partitions, matching
    # Jurkat/RPE1's single-cap design (2026-09-16 user finding: per-partition
    # capping before pooling was an implementation artifact inflating H1's
    # NTC to 3x theirs -- 9000 vs 3000 -- not a real data-scale difference).
    ntc_global = []  # (partition_idx, local_row)
    for pi, s in enumerate(scans):
        for local_row in s["by_target"].get("non-targeting", []):
            ntc_global.append((pi, local_row))
    if len(ntc_global) > MAX_NTC_CELLS:
        chosen = rng.choice(len(ntc_global), size=MAX_NTC_CELLS, replace=False)
        ntc_global = [ntc_global[i] for i in chosen]
    ntc_selected: list[list[int]] = [[] for _ in scans]
    for pi, local_row in ntc_global:
        ntc_selected[pi].append(local_row)
    print(f"  global NTC pool: {sum(len(s['by_target'].get('non-targeting', [])) for s in scans)} available "
          f"-> {len(ntc_global)} selected (cap {MAX_NTC_CELLS}), split across partitions as "
          f"{[len(x) for x in ntc_selected]}", flush=True)

    print("loading real vcc2025 cells (train+validation+test, sparse, one partition at a time)...", flush=True)
    part_paths, n_targets_total = [], 0
    for s, non_ntc, ntc in zip(scans, non_ntc_selected, ntc_selected):
        selected_idx = np.sort(np.concatenate([non_ntc, np.asarray(ntc, dtype=np.int64)]))
        p, n_t = extract_partition_rows(s["h5ad_path"], selected_idx, s["obs_target"], s["var_symbol"],
                                         s["cmap"], detected_idx, axis)
        part_paths.append(p)
        n_targets_total += n_t

    print(f"\nconcatenating {len(part_paths)} partitions on disk (memory-safe)...", flush=True)
    out_path = WORK / "real.h5ad"
    WORK.mkdir(parents=True, exist_ok=True)
    if out_path.exists():
        out_path.unlink()
    from anndata.experimental import concat_on_disk
    concat_on_disk([str(p) for p in part_paths], str(out_path), axis=0)
    for p in part_paths:
        p.unlink()
    TMP.rmdir()
    print(f"written {out_path}", flush=True)

    real_adata = ad.read_h5ad(out_path)
    n_targets = real_adata.obs["target_gene"].nunique() - 1
    print(f"pooled: {real_adata.shape[0]} cells, {real_adata.shape[1]} genes, {n_targets} targets "
          f"(sum of per-partition targets: {n_targets_total})", flush=True)

    real_adata = drop_too_few_cells(real_adata, "H1")
    n_targets_kept = real_adata.obs["target_gene"].nunique() - 1
    print(f"after MIN_CELLS_PER_TARGET filter: {n_targets_kept} targets, {real_adata.shape[0]} cells", flush=True)

    # build_bundle_for_line re-derives b-anchor (mean response across all
    # perturbations) and r-anchor (5 seeded 200+200 cell splits) via the
    # SAME `prep-real-bundle --anchor-splits 5 --anchor-base-seed 0` call
    # Jurkat/RPE1 use -- no separate anchor logic needed here.
    bundle_dir = build_bundle_for_line("H1", real_adata, WORK)
    print(f"\nbuilt bundle: {bundle_dir}", flush=True)
    print(f"real.h5ad: {WORK / 'real.h5ad'}", flush=True)
    print("\nH1 is NOT used as a vote/transcription source in production or any harness sweep this "
          "session (confirmed: not adopted, see memory/vcc2025-h1-full-ingestion.md) -- no circularity.",
          flush=True)


if __name__ == "__main__":
    main()
