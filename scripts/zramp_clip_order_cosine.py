"""Diagnostic (2026-09-10): WHY does clip-before-zramp drop the PDS proxy?

Two hypotheses:
  (a) over-calling -- n_pred at 1.26x n_real, the 26% extra calls are noise that
      dirties the perturbation profiles.
  (b) flattening  -- clip-pre rounds every large |delta| to the bound (~0.58),
      then z-ramp only lifts the SMALL-delta genes (they need the amplification
      to cross BH), so the delta distribution flattens and targets become
      less distinguishable -> mean pairwise cosine RISES.

Test: mean pairwise cosine of the panel target rows, current (zramp->clip) vs
clip-pre (clip->zramp, m_cap 3.5), in delta space and PDS-bulk space.
  cosine rises  -> (b) flattening   (ramp_mult won't fix it; need |delta|-
                                     proportional amplification)
  cosine flat   -> (a) over-calling (ramp_mult 1.75->1.4 should help)

CLI: CELLEVAL2_CMD unused (no scoring). ~4 min (build_D dominates).
  OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 uv run --no-sync python scripts/zramp_clip_order_cosine.py
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

os.environ.setdefault("PDS_TOPLINE_SOURCE3", "1")
os.environ.setdefault("PDS_TOPLINE_WEIGHTS", "equal")
os.environ.setdefault("PDS_TOPLINE_ZRAMP", "1")
os.environ.setdefault("PDS_TOPLINE_SHRINK", "0.6")
os.environ.setdefault("RENDERER_CTRLCOV_SOLVER", "svds")

import numpy as np  # noqa: E402
import anndata as ad  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import zramp_inflation as zr  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
from amplitude_mse_sweep import n_pred_vec  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402
from zramp_fast import zramp_delta_matrix_fast  # noqa: E402
from zramp_fid_sweep import build_D  # noqa: E402

PC = 1e5
LINES = os.environ.get("ZFID_LINES", "Jurkat,RPE1").split(",")


def mpc(M: np.ndarray) -> float:
    n = np.linalg.norm(M, axis=1)
    keep = n > 0
    Mn = M[keep] / n[keep, None]
    G = Mn @ Mn.T
    iu = np.triu_indices(Mn.shape[0], k=1)
    return float(G[iu].mean())


def main() -> None:
    import gc
    from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference
    s2e = load_symbol_to_ensembl_reference()

    def to_ens(t):
        return t.split(".")[0] if str(t).startswith("ENSG") else s2e.get(t)

    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    cfg = rpt.parse_cfg("pc:vote:4:20:0:none")
    weights = {s: 1.0 for s in rpt.SOURCE3}
    rpt.SHRINKAGE = 0.6

    print(f"{'line':7s} {'space':10s} {'cur(zr->clip)':>14s} {'clippre_mc3.5':>14s} {'Δcos':>9s}  verdict")
    for LINE in LINES:
        REAL = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        real = ad.read_h5ad(REAL)
        genes = list(real.var_names)
        gene_pos = {g: i for i, g in enumerate(genes)}
        targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
        target_ens = [to_ens(t) for t in targets]
        ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
        ctrl_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                            dtype=np.float64)
        mean_c, var_c = ctrl_X.mean(0), ctrl_X.var(0)
        base_gate = (ctrl_X.sum(0) / max(ctrl_X.sum(), 1.0) * 1e6) >= zr.GATE_CPM_MIN
        lfc_bound = zr.ntc_interguide_lfc_bound(ctrl_X, base_gate, np.random.default_rng(rpt.ZRAMP_SEED + 99))
        clip_val = lfc_bound

        D, D_raw = build_D(targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg, weights)
        n_real = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
        del D_raw
        gc.collect()

        # current: zramp -> clip
        Dz_cur, _ = zramp_delta_matrix_fast(D.copy(), targets, gene_pos, ctrl_X, n_real,
                                            zr.ZRampParams(), rpt.ZRAMP_SEED)
        Dcur = np.clip(Dz_cur, -clip_val, clip_val)
        # clip-pre mcap3.5: clip -> zramp
        Dnew, _ = zramp_delta_matrix_fast(np.clip(D, -clip_val, clip_val).copy(), targets, gene_pos,
                                          ctrl_X, n_real, zr.ZRampParams(m_cap=3.5), rpt.ZRAMP_SEED)

        bulk = ctrl_X.sum(0)
        bulk_cpm = bulk / bulk.sum() * 1e6
        ctrl_prof = np.log1p(bulk / bulk.sum() * 5e4)
        g = base_gate

        def pdsdir(Dm):
            pert = bulk_cpm[None, :] * (2.0 ** Dm)
            pert = pert / pert.sum(1, keepdims=True) * 5e4
            return np.log1p(pert) - ctrl_prof[None, :]

        rows = [
            ("delta", mpc(Dcur[:, g]), mpc(Dnew[:, g])),
            ("pdsdir", mpc(pdsdir(Dcur)[:, g]), mpc(pdsdir(Dnew)[:, g])),
        ]
        for space, a, b in rows:
            d = b - a
            verdict = "FLATTENING" if d > 0.005 else ("over-calling" if abs(d) <= 0.005 else "cur worse?")
            print(f"{LINE:7s} {space:10s} {a:14.5f} {b:14.5f} {d:+9.5f}  {verdict}")
        del D, Dz_cur, Dcur, Dnew, real
        gc.collect()


if __name__ == "__main__":
    main()
