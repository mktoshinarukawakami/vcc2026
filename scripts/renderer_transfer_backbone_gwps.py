"""3-source harness test using the K562-GWPS BULK-reconstructed delta (2026-08-29)
instead of the K562-essential pseudobulk delta, per user instruction: test the
374MB bulk file's effect before deciding on the 65.8GB singlecell download.

Reuses renderer_transfer_backbone's combine_and_decompose/build_prediction/
disk-guard/cleanup machinery unchanged -- only the K562 source loader differs
(reads data/interim/replogle_k562_gwps_bulk_delta.parquet, built by
scripts/replogle_gwps_bulk_investigate.py, already on the canonical axis).
"""

from __future__ import annotations

import shutil
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
import renderer_transfer_backbone as rtb  # noqa: E402
from build_evaluation_bundle import score_against_bundle  # noqa: E402
from pseudocount_shrinkage import shrink_cpm_toward_control  # noqa: E402
from source_delta import load_source_delta  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

GWPS_BULK_DELTA_PATH = REPO_ROOT / "data" / "interim" / "replogle_k562_gwps_bulk_delta.parquet"
# 2026-09-06 (absolute reference shrinkage): ingredients needed to apply
# shrink_cpm_toward_control at LOAD time without re-reading the 374MB raw
# h5ad -- built once by gwps_bulk_shrinkage_prep.py (`total_t`, per-target CPM,
# and the canonical-axis NTC CPM, all using the same weighted-mean-per-cell
# reconstruction as replogle_gwps_bulk_investigate.py's original delta).
GWPS_BULK_SHRINKABLE_PATH = REPO_ROOT / "data" / "interim" / "replogle_k562_gwps_bulk_shrinkable.parquet"
GWPS_BULK_NTC_CPM_PATH = REPO_ROOT / "data" / "interim" / "replogle_k562_gwps_bulk_ntc_cpm_axis.npy"
# LINE/SEEDS/CONFIG_ARGS/OUT_ROOT/REAL_PATH/BUNDLE_DIR are set inside main() from sys.argv,
# guarded by __main__ (2026-08-29 fix, same reason as renderer_transfer_backbone.py: this
# module is now also imported as a library, e.g. by noise_floor_decomposition.py).


def load_gwps_bulk_k562(targets: list[str], local_genes: list[str], axis_pos: dict,
                        pseudo_count: float = 0.0) -> dict[str, np.ndarray]:
    """{target_ensembl: delta_on_LOCAL_gene_axis}, remapped from the bulk
    delta table's canonical-axis vectors -- mirrors build_three_source_deltas'
    remap() convention exactly.

    `pseudo_count` (2026-09-06, absolute reference shrinkage, see
    pseudocount_shrinkage.py): reads the augmented `_shrinkable` parquet
    (per-target CPM + total_t) instead of the plain `_delta` one, blends each
    target's CPM toward the canonical-axis NTC CPM by this many ABSOLUTE
    pseudo-counts, then recomputes the log2FC delta before remapping. 0.0
    (default) uses the plain pre-computed delta table unchanged -- an exact
    no-op, every existing caller is unaffected."""
    canon = resolve_active_axis()
    canon_pos = {g: i for i, g in enumerate(canon.ensembl_ids)}
    local_to_canon = np.array([canon_pos.get(g, -1) for g in local_genes])
    valid = local_to_canon >= 0

    if pseudo_count > 0:
        df = pd.read_parquet(GWPS_BULK_SHRINKABLE_PATH)
        ntc_cpm_axis = np.load(GWPS_BULK_NTC_CPM_PATH)
        by_target = {}
        for r in df.itertuples(index=False):
            cpm_t = np.asarray(r.cpm_axis, dtype=np.float64)
            cpm_t = shrink_cpm_toward_control(cpm_t, r.total_t, ntc_cpm_axis, pseudo_count)
            by_target[r.target_gene] = np.log2((cpm_t + 1e-9) / (ntc_cpm_axis + 1e-9))
    else:
        df = pd.read_parquet(GWPS_BULK_DELTA_PATH)
        by_target = {r.target_gene: np.asarray(r.delta, dtype=np.float64) for r in df.itertuples(index=False)}

    out: dict[str, np.ndarray] = {}
    for t in targets:
        arr = by_target.get(t)
        if arr is None:
            continue
        local_arr = np.zeros(len(local_genes))
        local_arr[valid] = arr[local_to_canon[valid]]
        out[t] = local_arr
    return out


def main() -> None:
    LINE = sys.argv[1]
    SEEDS = [int(s) for s in sys.argv[2].split(",")]
    CONFIG_ARGS = sys.argv[3:]
    OUT_ROOT = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "backbone_gwps"
    REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
    BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"

    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    real = ad.read_h5ad(REAL_PATH)
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    _, _z_unused, self_log2fc = compute_signals_ensembl(genes, targets)

    print(f"[{LINE}] building 3-source deltas (HCT116, HEK293T, K562-GWPS-bulk) for {len(targets)} targets...")
    hct116 = rtb.build_three_source_deltas(targets, genes, axis_pos)["HCT116"]
    hek293t = rtb.build_three_source_deltas(targets, genes, axis_pos)["HEK293T"]
    k562_gwps = load_gwps_bulk_k562(targets, genes, axis_pos)
    sources = {"HCT116": hct116, "HEK293T": hek293t, "K562": k562_gwps}
    cov = rtb.report_coverage(targets, sources)
    print(f"[{LINE}] coverage (K562=GWPS-bulk): {cov}")

    all_rows = []
    for cfg_str in CONFIG_ARGS:
        cfg = rtb.parse_config(cfg_str)
        out_dir = OUT_ROOT / cfg["name"]
        out_dir.mkdir(parents=True, exist_ok=True)
        print(f"[{LINE}/{cfg['name']}] {cfg}")
        D, covered = rtb.combine_and_decompose(targets, sources, len(genes), cfg["n_sources"],
                                                cfg["template_weight"], cfg["conserved_alpha"],
                                                cfg["shrinkage"], cfg["cons_def"])
        print(f"  {int((~covered).sum())}/{len(targets)} targets fell back to panel-mean")
        for seed in SEEDS:
            rtb.check_disk(f"{LINE}/{cfg['name']}/seed{seed}")
            pred = rtb.build_prediction(real, targets, genes, gene_pos, D, self_log2fc, seed)
            pred_path = out_dir / f"pred_s{seed}.h5ad"
            pred.write_h5ad(pred_path)
            scored = score_against_bundle(f"s{seed}", pred_path, REAL_PATH, BUNDLE_DIR, out_dir)
            pred_path.unlink()
            run_dir = out_dir / f"run_s{seed}"
            raw_mse = rtb.read_raw_mse(run_dir)  # MUST run before the rmtree below deletes agg_results.csv
            if run_dir.exists():
                shutil.rmtree(run_dir)
            row = {"line": LINE, "config": cfg["name"], "seed": seed, **cfg, **raw_mse}
            for m in rtb.SCORE_METRICS:
                sub = scored[scored["metric"] == m]
                if len(sub):
                    row[m] = float(sub["from_replicate"].iloc[0])
            all_rows.append(row)
            print(f"  seed={seed} avg={row.get('avg_score'):.4f} pds={row.get('pds_cosine'):.4f} "
                  f"nmae={row.get('de_wilcoxon_lfc_nmae'):.4f} fid={row.get('de_wilcoxon_direction_fidelity_yield_raw'):.4f} "
                  f"mse_capped_norm_raw={row.get('expr_mse_unbiased_capped_norm_raw'):.4f}",
                  flush=True)

    df = pd.DataFrame(all_rows)
    tag = "_".join(c.split(":")[0] for c in CONFIG_ARGS)
    out_csv = REPO_ROOT / "reports" / f"backbone_gwps_{LINE}_{tag}.csv"
    df.to_csv(out_csv, index=False)
    print(f"written {out_csv}", flush=True)


if __name__ == "__main__":
    main()
