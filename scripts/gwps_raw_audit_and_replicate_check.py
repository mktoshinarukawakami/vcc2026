"""2026-10-01 user spec (Step 3, K562-GWPS reconstruction quality check,
in lieu of downloading the 65.8GB raw single-cell file -- held off per
explicit user instruction this round).

(a) Computation audit of data/raw/replogle/K562_gwps_raw_bulk_01.h5ad ->
    data/interim/replogle_k562_gwps_bulk_delta.parquet
    (scripts/replogle_gwps_bulk_investigate.py), read from source, not
    re-derived from memory:
    - library-size normalization: cpm = X / UMI_count_unfiltered * 1e6
      (X and UMI_count_unfiltered both per-condition MEANS -- empirically
      verified below, not assumed, via the post-normalization CPM-sum
      check).
    - NTC reference: ALL 514 core_control rows pooled together (cell-count-
      weighted mean CPM), NOT per-gemgroup.
    - pseudocount: absolute 1e-9 on both sides of the log2 ratio.
    - guide-pair -> gene aggregation: cell-count-weighted mean of CPM
      across all non-control rows matching a target's ENSG.
    - gene axis: 8248 file genes -> 18,102/18,533 canonical axis; genes
      NOT in this file's var are left at an unmasked 0 (quantified below --
      this is the exact "fill missing with 0, no detected_mask" pattern
      CLAUDE.md R2 flags).
    - 5 random targets recomputed from the raw bulk file independently of
      replogle_gwps_bulk_investigate.py's own code, diffed against the
      saved parquet.

(b) Independent replicate comparison: GWPS-bulk-derived delta vs a delta
    built FRESH from data/raw/replogle/k562_essential_control_de.h5ad
    (true single-cell, 310,385 cells, CZI-reprocessed k562_essential,
    already on disk -- no download needed), same processing (pooled-NTC
    CPM, pseudocount 1e-9) for a fair comparison. Per-target cosine (all
    genes / top-2000-variable) and CENTERED cosine (per the standing
    2026-09-29 rule: subtract the across-target mean at each gene, within
    the shared evaluation set, from BOTH sides before cosine), quartiled
    by the essential-side delta's L2 norm (effect strength).

(c) Orion concordance redone centered + quartiled (extends the 2026-09-11
    "0.0036" raw-cosine finding, reports/k562_gwps_health.md): same GWPS
    delta vs Orion HCT116 (rpt.load_sources), raw cosine (sanity-check
    reproduction of ~0.0036) + centered cosine, quartiled separately by
    GWPS-side and Orion-side delta norm.

CLI: uv run --no-sync python scripts/gwps_raw_audit_and_replicate_check.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402
import renderer_pds_topline as rpt  # noqa: E402

GWPS_BULK_H5AD = REPO / "data" / "raw" / "replogle" / "K562_gwps_raw_bulk_01.h5ad"
GWPS_DELTA_PARQUET = REPO / "data" / "interim" / "replogle_k562_gwps_bulk_delta.parquet"
ESSENTIAL_H5AD = REPO / "data" / "raw" / "replogle" / "k562_essential_control_de.h5ad"
PSEUDO = 1e-9
OUT_MD = REPO / "reports" / "gwps_raw_audit_and_replicate_check.md"


def log(lines, s):
    print(s, flush=True)
    lines.append(s)


def part_a(lines):
    log(lines, "\n## (a) Computation audit\n")
    with h5py.File(GWPS_BULK_H5AD, "r") as f:
        X = np.asarray(f["X"], dtype=np.float64)
        gene_transcript = np.asarray(f["obs"]["gene_transcript"]).astype(str)
        core_control = np.asarray(f["obs"]["core_control"]).astype(bool)
        num_cells_filtered = np.asarray(f["obs"]["num_cells_filtered"], dtype=np.float64)
        umi_count_unfiltered = np.asarray(f["obs"]["UMI_count_unfiltered"], dtype=np.float64)
        gene_id = np.asarray(f["var"]["gene_id"]).astype(str)

    # --- empirical check: is UMI_count_unfiltered a per-condition MEAN (so
    # cpm = X / UMI * 1e6 is true CPM, row-sums ~ 1e6) or a SUM (row-sums
    # would be off by a huge, non-constant factor)?
    cpm = X / np.maximum(umi_count_unfiltered, 1.0)[:, None] * 1e6
    row_sum = cpm.sum(axis=1)
    log(lines, f"UMI_count_unfiltered mean/sum check: median(UMI_count_unfiltered)={np.median(umi_count_unfiltered):.1f} "
        f"(this is per-CONDITION, i.e. already averaged over num_cells_filtered -- typical single-cell UMI "
        f"depths are O(1e4), a raw SUM over ~100+ pooled cells would be O(1e6+)); "
        f"median(cpm.sum(axis=1)) after X/UMI*1e6 = {np.median(row_sum):.1f} "
        f"({'CONFIRMS per-cell-mean basis -- lands near the expected 1e6 CPM total' if 0.5e6 < np.median(row_sum) < 2e6 else 'DOES NOT land near 1e6 -- basis assumption may be WRONG, needs a look'}).")

    log(lines, "NTC reference: ALL `core_control` rows pooled as one cell-count-weighted mean CPM "
        "(NOT per-gemgroup -- this file's obs has no gemgroup column at all, so per-gemgroup NTC "
        "matching is not even possible from this source).")
    log(lines, f"Pseudocount: absolute 1e-9 added to both numerator and denominator of the log2 ratio "
        f"(`log2((target_cpm+1e-9)/(ntc_cpm+1e-9))`) -- negligible relative to CPM scale (O(1)-O(1e4)), "
        f"so near-zero-expression genes are effectively UNregularized (their log-ratio is dominated by "
        f"whichever side happens to be nonzero).")
    log(lines, "Guide-pair -> gene aggregation: cell-count-weighted mean of LINEAR CPM across all "
        "non-control rows sharing a target's ENSG id (one lfc computed AFTER averaging CPM, not an "
        "average of per-guide-pair lfc's).")

    axis = resolve_active_axis()
    axis_set = set(axis.ensembl_ids)
    file_gene_set = set(gene_id)
    covered = axis_set & file_gene_set
    uncovered = axis_set - file_gene_set
    log(lines, f"\n**Gene-axis fill check:** {len(covered)}/{len(axis.ensembl_ids)} canonical-axis genes "
        f"are covered by this file's 8,248-gene var (match the earlier 7,541/8,248 = 91.4% FROM THE FILE's "
        f"side -- this is the axis's side: {100*len(covered)/len(axis.ensembl_ids):.1f}%). "
        f"**{len(uncovered)}/{len(axis.ensembl_ids)} canonical genes ({100*len(uncovered)/len(axis.ensembl_ids):.1f}%) "
        f"are NEVER covered by this source and are silently set to exactly 0.0 in every target's delta "
        f"vector (`d_axis = np.zeros(...)`, only covered positions get filled) -- there is NO detected_mask "
        f"distinguishing 'this source doesn't speak on this gene' from 'this source measured zero change'. "
        f"This is the exact fill-pattern CLAUDE.md R2 requires a separate mask for, and there isn't one here.**")

    # --- manual recompute of 5 random targets, independent of
    # replogle_gwps_bulk_investigate.py, diffed against the saved parquet
    log(lines, "\n**5-target manual recompute vs saved parquet:**")
    GENE_TRANSCRIPT_RE = __import__("re").compile(r"^\d+_(.+)_([^_]+)_([^_]+)$")

    def parse_ensg(gt):
        if "non-targeting" in gt:
            return None
        m = GENE_TRANSCRIPT_RE.match(gt)
        return m.group(3) if m else None

    targets_ensembl = np.array([parse_ensg(gt) for gt in gene_transcript], dtype=object)
    ntc_cpm = np.average(cpm[core_control], axis=0, weights=num_cells_filtered[core_control])
    gene_pos_in_axis = {g: i for i, g in enumerate(axis.ensembl_ids)}
    local_to_axis = np.array([gene_pos_in_axis.get(g, -1) for g in gene_id])
    valid_gene = local_to_axis >= 0

    delta_df = pd.read_parquet(GWPS_DELTA_PARQUET).set_index("target_gene")
    rng = np.random.default_rng(20261001)
    candidates = [t for t in delta_df.index if t in set(targets_ensembl)]
    sample = rng.choice(candidates, size=5, replace=False)
    for t in sample:
        rows = np.where((targets_ensembl == t) & ~core_control)[0]
        w = num_cells_filtered[rows]
        target_cpm = np.average(cpm[rows], axis=0, weights=w)
        d_local = np.log2((target_cpm + PSEUDO) / (ntc_cpm + PSEUDO))
        d_axis = np.zeros(len(axis.ensembl_ids))
        d_axis[local_to_axis[valid_gene]] = d_local[valid_gene]
        saved = np.asarray(delta_df.loc[t, "delta"], dtype=np.float64)
        max_abs_diff = float(np.max(np.abs(d_axis - saved)))
        log(lines, f"  {t}: n_rows={len(rows)} n_cells={int(w.sum())} max_abs_diff vs parquet = {max_abs_diff:.3e} "
            f"({'MATCH' if max_abs_diff < 1e-8 else 'MISMATCH -- bug'})")

    return axis, delta_df, gene_pos_in_axis


def centered_cosine(a: np.ndarray, b: np.ndarray, mean_a: np.ndarray, mean_b: np.ndarray) -> float:
    ac, bc = a - mean_a, b - mean_b
    return float(np.dot(ac, bc) / (np.linalg.norm(ac) * np.linalg.norm(bc) + 1e-30))


def raw_cosine(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-30))


def quartile_report(lines, label, norm_key_vals, raw_cos, cen_cos, top2000_cen_cos=None):
    order = np.argsort(norm_key_vals)
    q = np.array_split(order, 4)
    log(lines, f"\n**{label}** (quartiles by effect-strength norm, weakest -> strongest):")
    for qi, idx in enumerate(q):
        extra = f" top2000-centered median={np.median(top2000_cen_cos[idx]):.4f}" if top2000_cen_cos is not None else ""
        log(lines, f"  Q{qi+1} (n={len(idx)}, norm {norm_key_vals[idx].min():.3f}-{norm_key_vals[idx].max():.3f}): "
            f"raw cosine median={np.median(raw_cos[idx]):.4f}  centered cosine median={np.median(cen_cos[idx]):.4f}{extra}")


def part_b(lines, axis, delta_df, gene_pos_in_axis):
    log(lines, "\n## (b) Independent replicate comparison: GWPS-bulk vs k562_essential (true single-cell)\n")
    n_genes = len(axis.ensembl_ids)

    a = __import__("anndata").read_h5ad(ESSENTIAL_H5AD, backed="r")
    var_gene_id = list(a.var_names)
    local_to_axis = np.array([gene_pos_in_axis.get(g, -1) for g in var_gene_id])
    valid_gene = local_to_axis >= 0
    log(lines, f"k562_essential: {a.shape[0]} cells x {a.shape[1]} genes, "
        f"{int(valid_gene.sum())}/{a.shape[1]} genes map onto the canonical axis.")

    obs = a.obs
    conditions = obs["condition"].astype(str).to_numpy()
    ntc_mask = conditions == "non-targeting"
    n_cells = a.shape[0]
    CHUNK = 20000
    ntc_sum = np.zeros(a.shape[1])
    ntc_n = 0
    target_sum: dict[str, np.ndarray] = {}
    target_n: dict[str, int] = {}
    unique_targets = sorted(set(conditions) - {"non-targeting"})
    for t in unique_targets:
        target_sum[t] = np.zeros(a.shape[1])
        target_n[t] = 0

    for start in range(0, n_cells, CHUNK):
        end = min(start + CHUNK, n_cells)
        block = np.asarray(a.X[start:end], dtype=np.float64)
        lib = block.sum(axis=1)
        lib = np.maximum(lib, 1.0)
        cpm_block = block / lib[:, None] * 1e6
        conds_block = conditions[start:end]
        for t in set(conds_block):
            mask = conds_block == t
            if t == "non-targeting":
                ntc_sum += cpm_block[mask].sum(axis=0)
                ntc_n += int(mask.sum())
            else:
                target_sum[t] += cpm_block[mask].sum(axis=0)
                target_n[t] += int(mask.sum())
        print(f"  essential pseudobulk: {end}/{n_cells} cells", flush=True)

    ntc_cpm_local = ntc_sum / max(ntc_n, 1)
    essential_delta: dict[str, np.ndarray] = {}
    for t in unique_targets:
        if target_n[t] == 0:
            continue
        t_cpm_local = target_sum[t] / target_n[t]
        d_local = np.log2((t_cpm_local + PSEUDO) / (ntc_cpm_local + PSEUDO))
        d_axis = np.zeros(n_genes)
        d_axis[local_to_axis[valid_gene]] = d_local[valid_gene]
        essential_delta[t] = d_axis

    shared = sorted(set(essential_delta) & set(delta_df.index))
    log(lines, f"\nShared targets (GWPS-bulk AND k562_essential, both resolve on canonical axis): {len(shared)}")

    gwps_mat = np.stack([np.asarray(delta_df.loc[t, "delta"], dtype=np.float64) for t in shared])
    ess_mat = np.stack([essential_delta[t] for t in shared])

    # top-2000-variable genes, by variance of the GWPS-side delta across the shared set
    var_g = gwps_mat.var(axis=0)
    top2000 = np.argsort(var_g)[-2000:]

    mean_gwps_full = gwps_mat.mean(axis=0)
    mean_ess_full = ess_mat.mean(axis=0)
    mean_gwps_top = gwps_mat[:, top2000].mean(axis=0)
    mean_ess_top = ess_mat[:, top2000].mean(axis=0)

    raw_cos = np.array([raw_cosine(gwps_mat[i], ess_mat[i]) for i in range(len(shared))])
    cen_cos = np.array([centered_cosine(gwps_mat[i], ess_mat[i], mean_gwps_full, mean_ess_full) for i in range(len(shared))])
    top_cen_cos = np.array([centered_cosine(gwps_mat[i, top2000], ess_mat[i, top2000], mean_gwps_top, mean_ess_top) for i in range(len(shared))])
    ess_norm = np.linalg.norm(ess_mat, axis=1)

    log(lines, f"\nOverall (n={len(shared)}): raw cosine median={np.median(raw_cos):.4f}, "
        f"centered cosine median={np.median(cen_cos):.4f}, top-2000-var centered median={np.median(top_cen_cos):.4f}")
    quartile_report(lines, "GWPS-bulk vs k562_essential, quartiled by essential-side delta norm",
                    ess_norm, raw_cos, cen_cos, top_cen_cos)

    top_q_median = np.median(cen_cos[np.argsort(ess_norm)[-len(shared) // 4:]])
    log(lines, f"\n**Decision threshold check: top-quartile median centered cosine = {top_q_median:.4f} "
        f"-- {'>=0.7: reconstruction looks HEALTHY' if top_q_median >= 0.7 else '<0.4: BUG SUSPECTED' if top_q_median < 0.4 else 'in between -- inconclusive by the stated thresholds'}**")

    return shared, gwps_mat


def part_c(lines, axis, delta_df, gene_pos_in_axis, shared_be, gwps_mat_be):
    log(lines, "\n## (c) Orion concordance, centered + quartiled (extends the 2026-09-11 ~0.0036 finding)\n")
    genes = axis.ensembl_ids
    perts_sym = pd.read_csv(REPO / "data" / "external" / "vcc_2026_controls" / "pert_counts.csv")["target_gene"].tolist()
    sym2ens = load_symbol_to_ensembl_reference()
    gene_pos = gene_pos_in_axis

    all_gwps_targets = list(delta_df.index)
    srcs = rpt.load_sources(["orion_HCT116"], all_gwps_targets, genes, gene_pos, pseudo_count=1e5)
    hct_by_t = srcs["orion_HCT116"]
    shared = sorted(set(hct_by_t) & set(delta_df.index))
    log(lines, f"Shared targets (GWPS-bulk AND Orion HCT116, dataset-wide): {len(shared)}")

    gwps_mat = np.stack([np.asarray(delta_df.loc[t, "delta"], dtype=np.float64) for t in shared])
    hct_mat = np.stack([hct_by_t[t] for t in shared])

    mean_gwps = gwps_mat.mean(axis=0)
    mean_hct = hct_mat.mean(axis=0)
    raw_cos = np.array([raw_cosine(gwps_mat[i], hct_mat[i]) for i in range(len(shared))])
    cen_cos = np.array([centered_cosine(gwps_mat[i], hct_mat[i], mean_gwps, mean_hct) for i in range(len(shared))])
    gwps_norm = np.linalg.norm(gwps_mat, axis=1)
    hct_norm = np.linalg.norm(hct_mat, axis=1)

    log(lines, f"\nOverall (n={len(shared)}): raw cosine median={np.median(raw_cos):.4f} "
        f"(sanity check vs the 2026-09-11 finding of ~0.0036 on a similar/larger shared set), "
        f"centered cosine median={np.median(cen_cos):.4f}")
    quartile_report(lines, "GWPS vs Orion HCT116, quartiled by GWPS-side delta norm", gwps_norm, raw_cos, cen_cos)
    quartile_report(lines, "GWPS vs Orion HCT116, quartiled by Orion-side delta norm", hct_norm, raw_cos, cen_cos)

    both_strong = (gwps_norm >= np.percentile(gwps_norm, 75)) & (hct_norm >= np.percentile(hct_norm, 75))
    log(lines, f"\n**Both-strong subset (top quartile on BOTH sides simultaneously), n={int(both_strong.sum())}: "
        f"raw cosine median={np.median(raw_cos[both_strong]) if both_strong.any() else float('nan'):.4f}, "
        f"centered cosine median={np.median(cen_cos[both_strong]) if both_strong.any() else float('nan'):.4f} "
        f"-- {'>=0.3: the 0.0036 finding was mostly weak-target noise dilution' if both_strong.any() and np.median(cen_cos[both_strong]) >= 0.3 else 'near 0 even here: the near-zero concordance looks like a real SOURCE problem, not noise dilution'}**")


def main() -> None:
    lines = [f"# K562-GWPS reconstruction quality check (2026-10-01, no 65.8GB download)\n"]
    axis, delta_df, gene_pos_in_axis = part_a(lines)
    shared_be, gwps_mat_be = part_b(lines, axis, delta_df, gene_pos_in_axis)
    part_c(lines, axis, delta_df, gene_pos_in_axis, shared_be, gwps_mat_be)
    OUT_MD.write_text("\n".join(lines))
    print(f"\nwritten {OUT_MD}", flush=True)


if __name__ == "__main__":
    main()
