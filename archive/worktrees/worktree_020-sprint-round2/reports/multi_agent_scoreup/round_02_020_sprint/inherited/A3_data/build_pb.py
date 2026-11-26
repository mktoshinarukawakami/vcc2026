"""A3 (Round 2, 0.2-sprint): build shared PB npz matrices per ROUND2_BRIEF.md data contract.

Read-only on /home/user/vcc (inputs + project gene-axis code); writes only into this directory.
Run under: systemd-run --user --scope --quiet -p MemoryMax=10G -p MemorySwapMax=2G -- \
           /home/user/vcc/.venv/bin/python build_pb.py

Contract per context (pb/<context_id>.npz):
  targets  str[n_t]  gene symbols (VCC axis symbol if the target's Ensembl ID is on the axis,
                     else the reference symbol, else the raw label; collisions recorded)
  genes    str[18533] exactly gene_names.csv order (header dropped)
  lfc      f32[n_t,18533] log2((CPM_t+1)/(CPM_ntc+1))
  dcpm     f32[n_t,18533] CPM_t - CPM_ntc
  ctrl_cpm f32[18533] NTC CPM
  detected bool[18533] gene present in the source var (R2); NaN in lfc/dcpm/ctrl_cpm only where False
  n_cells  int64[n_t]
CPM = counts / total_umi * 1e6 (project convention: qc.checks.pseudobulk_kd_quality, scripts/source_delta.py).
Required by A4 (Coordinator addendum 2026-10-17): total_umi int64[n_t], ctrl_total_umi int64 scalar,
  ctrl_n_cells int64 scalar. Extras (optional keys): target_ensembl, target_symbol_source, kd_self_lfc,
  axis_umi_fraction, context_id, cpm_basis.
"""
from __future__ import annotations

import hashlib
import json
import resource
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

VCC = Path("/home/user/vcc")
sys.path.insert(0, str(VCC / "src"))
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

OUT = Path(__file__).resolve().parent
PB = OUT / "pb"
PB.mkdir(exist_ok=True)
NTC = "non-targeting"
NCELL_X = 20  # stated threshold for "n_targets_with_n_cells>=X"
R3_THRESHOLD = -0.5  # project threshold (qc.checks.pseudobulk_kd_quality, jiang notes); context PASS iff median < this
LOG = []


def log(msg: str) -> None:
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    line = f"[{time.strftime('%H:%M:%S')}] (maxrss {rss:.0f} MB) {msg}"
    print(line, flush=True)
    LOG.append(line)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 24), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------- gene axis
genes18533 = pd.read_csv(VCC / "data/external/vcc_2026_controls/gene_names.csv")["gene_name"].astype(str).tolist()
assert len(genes18533) == 18533 and len(set(genes18533)) == 18533
axis = resolve_active_axis()  # vcc2026_18533 -> 18102 resolved Ensembl IDs, in gene_names.csv order
assert axis.name == "vcc2026_18533"
sym2ens = load_symbol_to_ensembl_reference()
# position of each resolved axis gene in the 18533 symbol list (verify order == gene_names.csv minus unresolved)
pos18533 = []
ax_iter = iter(axis.ensembl_ids)
unres = set(axis.unresolved_symbols)
for j, s in enumerate(genes18533):
    if s in unres:
        continue
    e = next(ax_iter)
    assert sym2ens[s] == e
    pos18533.append(j)
pos18533 = np.asarray(pos18533, dtype=np.int64)
assert len(pos18533) == len(axis.ensembl_ids) == 18102
ens2sym_axis = {e: genes18533[p] for e, p in zip(axis.ensembl_ids, pos18533)}
sym2pos = {s: j for j, s in enumerate(genes18533)}
ref = pd.read_parquet(VCC / "data/raw/orion/metadata/gene_metadata.parquet", columns=["ensembl_id", "gene_name"])
ref["ensembl_id"] = ref["ensembl_id"].str.split(".").str[0]
ens2sym_ref = dict(zip(ref["ensembl_id"], ref["gene_name"].astype(str)))
log(f"axis: 18533 symbols, {len(pos18533)} resolved to Ensembl, {len(unres)} unresolved (always detected=False)")


def target_symbols(labels: list[str]) -> tuple[np.ndarray, np.ndarray, list[str]]:
    syms, src = [], []
    for t in labels:
        if t in ens2sym_axis:
            syms.append(ens2sym_axis[t]); src.append("vcc_axis")
        elif t.startswith("ENSG") and t in ens2sym_ref:
            syms.append(ens2sym_ref[t]); src.append("reference_off_axis")
        else:
            syms.append(t); src.append("raw_label")
    syms = np.asarray(syms, dtype=object)
    # collisions: keep first-seen axis-mapped symbol; rename others to their raw label (Ensembl)
    seen, collisions = {}, []
    order = sorted(range(len(syms)), key=lambda i: (src[i] != "vcc_axis", i))
    for i in order:
        s = syms[i]
        if s in seen:
            collisions.append(f"{labels[i]}->{s} (kept {labels[seen[s]]})")
            syms[i] = labels[i]
            src[i] = "collision_renamed_to_label"
        else:
            seen[s] = i
    return syms.astype(str), np.asarray(src, dtype=str), collisions


def finalize_context(ctx: dict, cpm: np.ndarray, ntc_cpm18533: np.ndarray, detected: np.ndarray) -> dict:
    """cpm: (n_t,18533) float32 target CPM (NaN where axis-unresolved). Turns it into dcpm in place."""
    det = detected
    ntc = ntc_cpm18533.astype(np.float32)
    ntc[~det] = np.nan
    cpm[:, ~det] = np.nan
    lfc = np.empty_like(cpm)
    l_ntc = np.log2(ntc + np.float32(1.0))
    step = 1024
    nan_col = np.zeros(18533, dtype=np.int64)
    inf_count = int(np.isinf(ntc).sum())
    for a in range(0, cpm.shape[0], step):
        blk = cpm[a:a + step]
        lb = np.log2(blk + np.float32(1.0)) - l_ntc
        lfc[a:a + step] = lb
        blk -= ntc  # dcpm in place
        nan_col += np.isnan(lb).sum(0) + np.isnan(blk).sum(0)
        inf_count += int(np.isinf(lb).sum() + np.isinf(blk).sum())
    dcpm = cpm
    # self-KD (R3) on the brief's lfc
    t_ens = ctx["target_ensembl"]
    self_lfc = np.full(len(t_ens), np.nan, dtype=np.float32)
    self_ctrl = np.full(len(t_ens), np.nan, dtype=np.float32)
    for i, (e, s) in enumerate(zip(t_ens, ctx["targets"])):
        j = None
        if e in ens2sym_axis:
            j = sym2pos[ens2sym_axis[e]]
        if j is not None and det[j]:
            self_lfc[i] = lfc[i, j]
            self_ctrl[i] = ntc[j]
    ok = np.isfinite(self_lfc)
    expr = ok & (self_ctrl >= 5)
    med = float(np.median(self_lfc[ok])) if ok.any() else float("nan")
    med_expr = float(np.median(self_lfc[expr])) if expr.any() else float("nan")
    r3 = {
        "n_targets_evaluable": int(ok.sum()),
        "median_self_lfc": round(med, 4),
        "frac_self_lfc_lt0": round(float((self_lfc[ok] < 0).mean()), 4) if ok.any() else None,
        "frac_self_lfc_lt_minus0.5": round(float((self_lfc[ok] < -0.5).mean()), 4) if ok.any() else None,
        "n_targets_evaluable_ctrl_cpm_ge5": int(expr.sum()),
        "median_self_lfc_ctrl_cpm_ge5": round(med_expr, 4),
        "threshold": R3_THRESHOLD,
        "status": "PASS" if (ok.any() and med < R3_THRESHOLD) else "FAIL",
    }
    # exactness checks
    nan_det = int(nan_col[det].sum()) + int(np.isnan(ntc[det]).sum())
    undet_nonnan = int((2 * cpm.shape[0] - nan_col[~det]).sum()) + int((~np.isnan(ntc[~det])).sum())
    out_path = PB / f"{ctx['context_id']}.npz"
    np.savez_compressed(
        out_path,
        targets=ctx["targets"], genes=np.asarray(genes18533, dtype=str),
        lfc=lfc, dcpm=dcpm, ctrl_cpm=ntc, detected=det, n_cells=ctx["n_cells"].astype(np.int64),
        target_ensembl=np.asarray(t_ens, dtype=str), target_symbol_source=ctx["target_src"],
        kd_self_lfc=self_lfc, total_umi=np.rint(ctx["total_umi"]).astype(np.int64),
        ctrl_n_cells=np.int64(ctx["ctrl_n_cells"]), ctrl_total_umi=np.int64(round(ctx["ctrl_total_umi"])),
        axis_umi_fraction=np.float64(ctx["axis_umi_fraction"]),
        context_id=np.asarray(ctx["context_id"]), cpm_basis=np.asarray(ctx["cpm_basis"]),
    )
    nc = ctx["n_cells"]
    stats = {
        "context_id": ctx["context_id"], "dataset_id": ctx["dataset_id"], "cell_line": ctx["cell_line"],
        "n_targets": int(len(t_ens)), f"n_targets_n_cells_ge{NCELL_X}": int((nc >= NCELL_X).sum()),
        "n_targets_n_cells_ge50": int((nc >= 50).sum()), "median_n_cells": float(np.median(nc)),
        "n_genes_detected_of_18533": int(det.sum()), "ctrl_n_cells": int(ctx["ctrl_n_cells"]),
        "ctrl_total_umi": float(ctx["ctrl_total_umi"]), "axis_umi_fraction": round(float(ctx["axis_umi_fraction"]), 4),
        "ctrl_cpm_sum_detected": round(float(np.nansum(ntc)), 1),
        "nan_in_detected_cols": nan_det, "inf_count": inf_count,
        "non_nan_in_undetected_cols": undet_nonnan, "r3_kd": r3,
        "target_symbol_source_counts": pd.Series(ctx["target_src"]).value_counts().to_dict(),
        "target_symbol_collisions": ctx["collisions"], "mask_mismatch_rows": ctx.get("mask_mismatch_rows", 0),
        "n_genes_mask_disagree_set_undetected": ctx.get("n_genes_mask_disagree", 0),
        "n_genes_removed_by_own_var_panel": ctx.get("n_genes_removed_by_own_var_panel", 0),
        "npz": str(out_path), "npz_bytes": out_path.stat().st_size,
        "lfc_abs_p99": round(float(np.nanpercentile(np.abs(lfc[: min(2000, len(lfc))]), 99)), 4),
    }
    log(f"{ctx['context_id']}: n_t={stats['n_targets']} det={stats['n_genes_detected_of_18533']} "
        f"R3 median={r3['median_self_lfc']} ({r3['status']}) nanDet={stats['nan_in_detected_cols']} "
        f"inf={inf_count} undetNonNaN={undet_nonnan} -> {out_path.name} {stats['npz_bytes']/1e6:.0f} MB")
    del lfc
    return stats


def nadig_var_masks() -> dict[str, np.ndarray]:
    """processed/nadig/pseudobulk.parquet stores the UNION of the Jurkat and HepG2 var panels as every
    row's detected_mask (src/vcc2026/io/adapters/nadig.py line ~264). R2 needs the per-line panel:
    rebuild it from each raw h5ad's var/gene_id exactly as the adapter does (build_column_map)."""
    import h5py
    from vcc2026.harmonize.genes import build_column_map
    from vcc2026.io.h5ad_utils import resolve_column
    out = {}
    for cl, fn in {"Jurkat": "jurkat_raw_singlecell_01.h5ad", "HepG2": "hepg2_raw_singlecell_01.h5ad"}.items():
        with h5py.File(VCC / "data/raw/nadig" / fn, "r") as h5:
            var_gene_id = resolve_column(h5["var"], "gene_id").tolist()
        out[cl] = build_column_map(axis, var_gene_id).detected_mask.astype(bool)
        log(f"nadig {cl}: own var panel {len(var_gene_id)} genes -> {int(out[cl].sum())} on axis")
    return out


def run_pseudobulk(dataset: str, cell_lines: dict[str, str], mask_override: dict | None = None) -> list[dict]:
    """cell_lines: {cell_line_in_parquet: context_id}. One streaming pass over the counts column."""
    path = VCC / f"data/processed/{dataset}/pseudobulk.parquet"
    meta = pq.read_table(path, columns=["cell_line", "context", "target_gene", "n_cells", "total_umi"]).to_pandas()
    meta["row"] = np.arange(len(meta))
    ctxs = {}
    for cl, cid in cell_lines.items():
        sub = meta[(meta.cell_line == cl) & (meta.context == "none")]
        ntc_rows = sub[sub.target_gene == NTC]
        assert len(ntc_rows) == 1, (dataset, cl, len(ntc_rows))
        tg = sub[sub.target_gene != NTC]
        assert tg.target_gene.is_unique
        syms, src, coll = target_symbols(tg.target_gene.tolist())
        ctxs[cl] = dict(
            context_id=cid, dataset_id=dataset, cell_line=cl, target_ensembl=tg.target_gene.tolist(),
            targets=syms, target_src=src, collisions=coll, n_cells=tg.n_cells.to_numpy(),
            total_umi=tg.total_umi.to_numpy().astype(np.float64), rows=tg.row.to_numpy(),
            ntc_row=int(ntc_rows.row.iloc[0]), ctrl_n_cells=int(ntc_rows.n_cells.iloc[0]),
            ctrl_total_umi=float(ntc_rows.total_umi.iloc[0]),
            cpm=np.full((len(tg), 18533), np.nan, dtype=np.float32),
            mask_and=None, mask_or=None, mask_first=None, mask_mismatch_rows=0,
        )
        log(f"{dataset}/{cl}: {len(tg)} targets, NTC n_cells={ctxs[cl]['ctrl_n_cells']}, symbol collisions={len(coll)}")
    row2 = {}
    for cl, c in ctxs.items():
        for k, r in enumerate(c["rows"]):
            row2[int(r)] = (cl, k)
        row2[c["ntc_row"]] = (cl, -1)
    pf = pq.ParquetFile(path, pre_buffer=False, buffer_size=1 << 22)
    off = 0
    for batch in pf.iter_batches(batch_size=256, columns=["counts", "detected_mask"]):
        n = batch.num_rows
        cnt = batch.column(0).flatten().to_numpy(zero_copy_only=False).reshape(n, 18102).astype(np.float64)
        msk = batch.column(1).flatten().to_numpy(zero_copy_only=False).reshape(n, 18102)
        for i in range(n):
            key = row2.get(off + i)
            if key is None:
                continue
            cl, k = key
            c = ctxs[cl]
            if c["mask_and"] is None:
                c["mask_and"] = msk[i].copy(); c["mask_or"] = msk[i].copy(); c["mask_first"] = msk[i].copy()
            else:
                if not np.array_equal(c["mask_first"], msk[i]):
                    c["mask_mismatch_rows"] += 1
                c["mask_and"] &= msk[i]; c["mask_or"] |= msk[i]
            if k == -1:
                c["ntc_cnt"] = cnt[i].copy()
            else:
                c["cpm"][k, pos18533] = (cnt[i] / max(c["total_umi"][k], 1.0) * 1e6).astype(np.float32)
        off += n
    stats = []
    for cl, c in ctxs.items():
        # R2: a gene counts as detected only if present in EVERY row's source var (AND);
        # genes present in some rows only are set undetected (NaN) and counted here.
        c["n_genes_mask_disagree"] = int((c["mask_or"] & ~c["mask_and"]).sum())
        m = c["mask_and"]
        if mask_override is not None:
            c["n_genes_removed_by_own_var_panel"] = int((m & ~mask_override[cl]).sum())
            log(f"{dataset}/{cl}: own-panel override removes {c['n_genes_removed_by_own_var_panel']} union-only genes")
            m = m & mask_override[cl]
        det = np.zeros(18533, dtype=bool)
        det[pos18533] = m
        ntc18533 = np.full(18533, np.nan)
        ntc18533[pos18533] = c["ntc_cnt"] / max(c["ctrl_total_umi"], 1.0) * 1e6
        c["axis_umi_fraction"] = float(c["ntc_cnt"].sum() / c["ctrl_total_umi"])
        c["cpm_basis"] = {
            "orion": "obs total_counts per cell (all 38,606 source genes)",
            "replogle": "obs UMI_count per cell (author total UMI; X has only the expressed-gene subset)",
            "nadig": "obs UMI_count per cell (author total UMI; X has only the expressed-gene subset)",
            "vcc2025": "sum of counts on the 18,102-gene resolved axis per cell",
        }[dataset]
        cpm = c.pop("cpm")
        stats.append(finalize_context(c, cpm, ntc18533, det))
        del cpm
    return stats


def run_gwps() -> dict:
    sp = VCC / "data/interim/replogle_k562_gwps_bulk_shrinkable.parquet"
    ntc_axis = np.load(VCC / "data/interim/replogle_k562_gwps_bulk_ntc_cpm_axis.npy")
    assert ntc_axis.shape == (18102,)
    import h5py
    with h5py.File(VCC / "data/raw/replogle/K562_gwps_raw_bulk_01.h5ad", "r") as f:
        var_ids = np.asarray(f["var"]["gene_id"]).astype(str)
        core = np.asarray(f["obs"]["core_control"]).astype(bool)
        ncu = np.asarray(f["obs"]["num_cells_unfiltered"], dtype=np.float64)
        umi = np.asarray(f["obs"]["UMI_count_unfiltered"], dtype=np.float64)
    var_set = set(s.split(".")[0] for s in var_ids)
    mask18102 = np.array([e in var_set for e in axis.ensembl_ids])
    det = np.zeros(18533, dtype=bool)
    det[pos18533] = mask18102
    w = np.where(np.isfinite(ncu) & (ncu > 0), ncu, 0.0)
    ntc_w = core & (w > 0)
    meta = pq.read_table(sp, columns=["target_gene", "n_cells", "total_t"]).to_pandas()
    nf = pq.read_table(VCC / "data/interim/replogle_k562_gwps_bulk_delta.parquet", columns=["target_gene", "n_cells"]).to_pandas()
    nf_map = dict(zip(nf.target_gene, nf.n_cells))
    syms, src, coll = target_symbols(meta.target_gene.tolist())
    cpm = np.full((len(meta), 18533), np.nan, dtype=np.float32)
    pf = pq.ParquetFile(sp, pre_buffer=False, buffer_size=1 << 22)
    off = 0
    for batch in pf.iter_batches(batch_size=512, columns=["cpm_axis"]):
        n = batch.num_rows
        v = batch.column(0).flatten().to_numpy(zero_copy_only=False).reshape(n, 18102)
        cpm[off:off + n][:, pos18533] = v.astype(np.float32)
        off += n
    assert off == len(meta)
    ntc18533 = np.full(18533, np.nan)
    ntc18533[pos18533] = ntc_axis
    ctx = dict(
        context_id="K562_gwps", dataset_id="replogle_k562_gwps_bulk", cell_line="K562",
        target_ensembl=meta.target_gene.tolist(), targets=syms, target_src=src, collisions=coll,
        n_cells=np.rint(meta.n_cells.to_numpy()).astype(np.int64), total_umi=meta.total_t.to_numpy(),
        ctrl_n_cells=int(round(w[ntc_w].sum())), ctrl_total_umi=float((umi[ntc_w] * w[ntc_w]).sum()),
        axis_umi_fraction=float(ntc_axis.sum() / 1e6),
        cpm_basis="condition-level bulk: per-condition mean counts / mean UMI_count_unfiltered * 1e6, "
                  "num_cells_unfiltered-weighted over guide-pair rows (scripts/gwps_bulk_shrinkage_prep.py)",
    )
    log(f"K562_gwps: {len(meta)} targets, {int(mask18102.sum())} axis genes in source var, collisions={len(coll)}; "
        f"n_cells(unfiltered) vs filtered (delta parquet) median {np.median(ctx['n_cells'])} vs "
        f"{np.median([nf_map.get(t, np.nan) for t in meta.target_gene])}")
    st = finalize_context(ctx, cpm, ntc18533, det)
    st["n_cells_definition"] = "rounded sum of num_cells_unfiltered over the target's guide-pair rows (CPM weights)"
    st["median_n_cells_filtered"] = float(np.nanmedian([nf_map.get(t, np.nan) for t in meta.target_gene]))
    return st


def main() -> None:
    only = set(sys.argv[1:])  # optional: rebuild only these datasets and merge into build_stats.json
    jobs = {
        "vcc2025": lambda: run_pseudobulk("vcc2025", {"H1": "H1"}),
        "replogle": lambda: run_pseudobulk("replogle", {"K562": "K562_essential", "RPE1": "RPE1"}),
        "nadig": lambda: run_pseudobulk("nadig", {"Jurkat": "Jurkat", "HepG2": "HepG2"}, mask_override=nadig_var_masks()),
        "gwps": lambda: [run_gwps()],
        "orion": lambda: run_pseudobulk("orion", {"HCT116": "HCT116", "HEK293T": "HEK293T"}),
    }
    stats_path = OUT / "build_stats.json"
    old = {s["context_id"]: s for s in json.loads(stats_path.read_text())} if (only and stats_path.exists()) else {}
    for name, job in jobs.items():
        if only and name not in only:
            continue
        for s in job():
            s["npz_sha256"] = sha256(Path(s["npz"]))
            old[s["context_id"]] = s
    stats_path.write_text(json.dumps(list(old.values()), indent=1, default=str))
    with open(OUT / "build_log.txt", "a") as f:
        f.write("\n".join(LOG) + "\n")
    log("done")


if __name__ == "__main__":
    main()
