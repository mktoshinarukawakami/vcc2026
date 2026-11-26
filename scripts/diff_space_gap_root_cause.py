"""Follow-up to diff_space_moment_check.py: isolate WHY the fixed
exact-moment emitter (repair_bulk_totals) still trails IPF in difference
-space bulk cosine (min 0.90 vs IPF's 0.95, median 0.98 vs 0.9996) even
though mult_negative_frac is negligible. Hypothesis: a subset of genes hit
the closed-form 2x2 solve's near-singular fallback (|det|<=1e-12 ->
alpha=1,beta=0, i.e. "no change" for that gene, silently ignoring its
delta target) -- and this needs isolating from any residual introduced by
the row-preserving-round + repair_bulk_totals step itself (pre- vs
post-round cosine, per target).

CLI: uv run --no-sync python scripts/diff_space_gap_root_cause.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import numpy.linalg as la
import anndata as ad

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))

import renderer_pds_topline as rpt  # noqa: E402
import zramp_inflation as zr  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
from zramp_fast import zramp_delta_matrix_fast  # noqa: E402
from amplitude_mse_sweep import n_pred_vec  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402
from vote_weight_sweep import build_D_variant  # noqa: E402
from dual_moment_emitter import desired_profile, seed_for  # noqa: E402
from exact_moment_emitter import exact_moment_counts, emit_integer_counts  # noqa: E402

LINE = "Jurkat"
FUSION_CFG = "v5_k562w3"
SEED = 111101
PB_RATIO = 0.2 / 0.6
CPM_AMP = 1.0


def todense(x):
    return np.asarray(x.todense() if hasattr(x, "todense") else x)


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    cfg = rpt.parse_cfg("pc:vote:4:20:0:none")
    rpt.SHRINKAGE = 0.6
    rpt.SVD_V8, rpt.SVD_COEF = None, 0.0
    sym2ens = load_symbol_to_ensembl_reference()
    gtf = parse_gtf_genes(GTF)

    def to_ens(t):
        return t.split(".")[0] if str(t).startswith("ENSG") else sym2ens.get(t)

    real = ad.read_h5ad(REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad")
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    target_ens = [to_ens(t) for t in targets]
    t_pos = {t: i for i, t in enumerate(targets)}
    self_log2fc = brt.load_orion_self_log2fc(targets)
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ctrl_X = todense(real.X[ntc_mask]).astype(np.float64)
    mean_c, var_c = ctrl_X.mean(0), ctrl_X.var(0)
    base_gate = (ctrl_X.sum(0) / max(ctrl_X.sum(), 1.0) * 1e6) >= zr.GATE_CPM_MIN
    lfc_bound = zr.ntc_interguide_lfc_bound(ctrl_X, base_gate, np.random.default_rng(rpt.ZRAMP_SEED + 99))
    pairs_df = neighbour_pairs({t: to_ens(t) for t in targets},
                               [(g, g, i) for i, g in enumerate(genes)], gtf, mode="tss")
    prom = [(t_pos[r["target"]], gene_pos[r["neighbour_ens"]], r["dist"])
            for r in pairs_df.to_dict("records")
            if r["target"] in t_pos and r["neighbour_ens"] in gene_pos]
    D, D_raw = build_D_variant(FUSION_CFG, targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg)
    n_real_est = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
    zp = zr.ZRampParams()
    D_z, diag = zramp_delta_matrix_fast(D.copy(), targets, gene_pos, ctrl_X, n_real_est, zp, rpt.ZRAMP_SEED)
    D_final = np.clip(D_z, -lfc_bound, lfc_bound)
    for ti, gi, dist in prom:
        D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7
    print("D_final ready", flush=True)

    ntc_X = todense(real.X[ntc_mask]).astype(np.int64)
    lib_all = ntc_X.sum(1).astype(np.float64)
    n_ctrl = ntc_X.shape[0]
    mean_p = (ntc_X / np.maximum(lib_all[:, None], 1)).mean(0)
    mean_p /= mean_p.sum()
    bulk = ntc_X.sum(0).astype(np.float64)
    bulk_p = bulk / bulk.sum()

    rows = []
    for i, t in enumerate(targets):
        gi = gene_pos.get(t)
        d_row = D_final[i].copy()
        if gi is not None:
            d_row[gi] = self_log2fc.get(t, 0.0)
        d_cpm, d_pb = CPM_AMP * d_row, PB_RATIO * d_row
        clip_cpm = float(np.max(np.abs(d_cpm))) + 1e-6 if np.any(d_cpm != 0) else 1.0
        clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
        P = desired_profile(mean_p, d_cpm, clip=clip_cpm)
        Bt = desired_profile(bulk_p, d_pb, clip=clip_pb)
        rng = np.random.default_rng(seed_for(t, SEED))
        idx = rng.choice(n_ctrl, size=400, replace=True)
        c0 = ntc_X[idx].astype(np.float64)
        lib = lib_all[idx]
        c, dgi = exact_moment_counts(c0, lib, P, Bt, return_diag=True)
        z = lib / lib.mean()
        S10 = c0.sum(0)
        S11 = (c0 * z[:, None]).sum(0)
        S00 = (c0 * (1.0 / lib)[:, None]).sum(0)
        S01 = (c0 * (z / lib)[:, None]).sum(0)
        det = S00 * S11 - S01 * S10
        unsafe = np.abs(det) <= 1e-12
        realized_pb_pre = c.sum(0) / max(c.sum(), 1.0)
        a = realized_pb_pre - bulk_p
        b = Bt - bulk_p
        cos_pre = float(np.dot(a, b) / (la.norm(a) * la.norm(b) + 1e-30))
        integer = emit_integer_counts(c, seed_for(t, SEED + 1))
        realized_pb_post = integer.sum(0) / max(integer.sum(), 1.0)
        a2 = realized_pb_post - bulk_p
        cos_post = float(np.dot(a2, b) / (la.norm(a2) * la.norm(b) + 1e-30))
        # unsafe-gene contribution to |delta| mass: how much of b's L2 norm sits on unsafe genes
        unsafe_mass_frac = float(np.linalg.norm(b[unsafe]) / (np.linalg.norm(b) + 1e-30))
        rows.append((t, float(unsafe.mean()), float(dgi["mult_negative_frac"]), cos_pre, cos_post, unsafe_mass_frac))
        if (i + 1) % 50 == 0:
            print(f"  {i + 1}/{len(targets)}", flush=True)

    arr = np.array([(r[1], r[2], r[3], r[4], r[5]) for r in rows])
    print(f"unsafe_frac: mean={arr[:,0].mean():.6f} max={arr[:,0].max():.6f}", flush=True)
    print(f"cos_pre (before rounding): median={np.median(arr[:,2]):.4f} min={arr[:,2].min():.4f}", flush=True)
    print(f"cos_post (after rounding): median={np.median(arr[:,3]):.4f} min={arr[:,3].min():.4f}", flush=True)
    print(f"unsafe_mass_frac (fraction of ||target delta|| sitting on near-singular genes): "
          f"median={np.median(arr[:,4]):.4f} max={arr[:,4].max():.4f}", flush=True)
    rows_sorted = sorted(rows, key=lambda r: r[4])[:8]
    print("worst 8 targets by post-round cosine:", flush=True)
    for r in rows_sorted:
        print(f"  {r[0]:14s} unsafe_frac={r[1]:.5f} negfrac={r[2]:.5f} cos_pre={r[3]:.4f} "
              f"cos_post={r[4]:.4f} unsafe_mass_frac={r[5]:.4f}", flush=True)

    out = REPO / "reports" / "diff_space_gap_root_cause.md"
    out.write_text(
        f"# Root-cause of remaining exact-moment vs IPF diff-space gap ({LINE}, 2026-09-26)\n\n"
        f"unsafe_frac (near-singular 2x2 solve, alpha=1/beta=0 fallback): "
        f"mean={arr[:,0].mean():.6f} max={arr[:,0].max():.6f}\n"
        f"cos_pre (before integer rounding): median={np.median(arr[:,2]):.4f} min={arr[:,2].min():.4f}\n"
        f"cos_post (after row-preserving round + repair_bulk_totals): "
        f"median={np.median(arr[:,3]):.4f} min={arr[:,3].min():.4f}\n"
        f"unsafe_mass_frac (share of ||target delta|| on near-singular genes): "
        f"median={np.median(arr[:,4]):.4f} max={arr[:,4].max():.4f}\n\n"
        f"Worst 8 targets by post-round cosine:\n" +
        "\n".join(f"- {r[0]}: unsafe_frac={r[1]:.5f} negfrac={r[2]:.5f} cos_pre={r[3]:.4f} "
                  f"cos_post={r[4]:.4f} unsafe_mass_frac={r[5]:.4f}" for r in rows_sorted) + "\n"
    )
    print(f"\nwritten {out}", flush=True)


if __name__ == "__main__":
    main()
