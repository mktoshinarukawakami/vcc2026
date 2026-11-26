"""Build the CD4-source (GSE314342/marson) 4-source equal-weight pseudobulk
D matrix for CONTEXT A ONLY, at production scale (2026-09-28 user spec,
slot B of today's 2 candidates).

Mirrors `marson_source_sweep.build_D`'s "4src_equal" config exactly
(K562-GWPS + Orion HCT116 + Orion HEK293T + marson_cd4t, equal weight 1.0
each), but on the real 300-target official panel + real context_A.h5ad
controls, then the SAME z-ramp/clip/promoter-override pipeline used for
every other production D matrix this session. Saves
`v11_D_final_A_cd4src_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000.npy`
(pre-promoter-override) and, via apply_promoter_override.py-equivalent
inline logic, the `_prom` suffixed final version.

CLI: uv run --no-sync python scripts/build_cd4_source_D_contextA.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import zramp_inflation as zr  # noqa: E402
from zramp_fast import zramp_delta_matrix_fast  # noqa: E402
from amplitude_mse_sweep import n_pred_vec  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from marson_source_sweep import build_D as build_D_4src  # noqa: E402

TAG_OUT = "cd4src_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000"
CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
PAIRS_CSV = REPO / "reports" / "promoter_neighbour_pairs.csv"


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    cfg = rpt.parse_cfg("pc:vote:4:20:0:none")
    rpt.SHRINKAGE = 0.6
    rpt.SVD_V8, rpt.SVD_COEF = None, 0.0
    sym2ens = load_symbol_to_ensembl_reference()

    def to_ens(t):
        return t.split(".")[0] if str(t).startswith("ENSG") else sym2ens.get(t)

    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    target_ens = [to_ens(t) for t in perts]
    t_pos = {t: i for i, t in enumerate(perts)}

    ctrl = ad.read_h5ad(CONTROLS_DIR / "context_A.h5ad")
    assert list(ctrl.var_names) == genes
    ctrl_X = np.asarray(ctrl.X.todense(), dtype=np.float64)
    mean_c, var_c = ctrl_X.mean(0), ctrl_X.var(0)
    base_gate = (ctrl_X.sum(0) / max(ctrl_X.sum(), 1.0) * 1e6) >= zr.GATE_CPM_MIN
    # 2026-09-28: production (build_vcc_submission_v11_topline.py) uses
    # ZRAMP_SEED+199 for this bound, NOT the harness scripts' +99 -- using
    # +99 here gave bound=0.4970 instead of the established 0.4893 for
    # context A, which every other production D matrix this session uses.
    lfc_bound = zr.ntc_interguide_lfc_bound(ctrl_X, base_gate, np.random.default_rng(rpt.ZRAMP_SEED + 199))
    print(f"context A: {ctrl_X.shape}, lfc_bound={lfc_bound:.4f}", flush=True)

    print("building 4-source (K562-GWPS+Orion HCT116+Orion HEK293T+marson CD4) equal-weight D...", flush=True)
    D4, D4_raw = build_D_4src(perts, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg, use_marson=True, lam=0.0)
    n_real_est4 = n_pred_vec(D4_raw, perts, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
    zp = zr.ZRampParams()
    D4_z, diag4 = zramp_delta_matrix_fast(D4.copy(), perts, gene_pos, ctrl_X, n_real_est4, zp, rpt.ZRAMP_SEED)
    D_final_4src = np.clip(D4_z, -lfc_bound, lfc_bound)
    print(f"z-ramp: n_hat_mean={diag4['n_hat_mean']:.1f}, |D| p99 pre-clip -> "
          f"{np.percentile(np.abs(D_final_4src), 99):.4f} post-clip", flush=True)

    out_path = REPO / "data" / "interim" / f"v11_D_final_A_{TAG_OUT}.npy"
    np.save(out_path, D_final_4src)
    print(f"saved {out_path}", flush=True)

    # gated (orion_gate_pass) promoter override -- EXACT same logic as
    # apply_promoter_override.py, reusing its precomputed pairs CSV
    # (columns: target, gene_idx, dist, orion_gate_pass) rather than
    # recomputing the TSS-neighbour/gate calculation independently.
    pairs = pd.read_csv(PAIRS_CSV)
    n_before = len(pairs)
    if "orion_gate_pass" in pairs.columns:
        pairs = pairs[pairs["orion_gate_pass"]]
    print(f"orion_gate_pass filter: {len(pairs)}/{n_before} pairs kept", flush=True)
    n_over = 0
    for r in pairs.itertuples(index=False):
        ti = t_pos.get(r.target)
        if ti is None:
            continue
        D_final_4src[ti, r.gene_idx] = -1.4 if r.dist <= 1000 else -0.7
        n_over += 1
    print(f"promoter override (gated): {n_over} cells overridden, |D| p99={np.percentile(np.abs(D_final_4src), 99):.4f}",
          flush=True)

    out_prom = REPO / "data" / "interim" / f"v11_D_final_A_{TAG_OUT}_prom.npy"
    np.save(out_prom, D_final_4src)
    print(f"saved {out_prom}", flush=True)


if __name__ == "__main__":
    main()
