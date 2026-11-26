"""Production render using the dual-moment IPF emitter (2026-09-15), for
submission as a SINGLE-VARIABLE change on top of the current self-best
("sukiyaki", v5 K562:HCT:HEK=3:1:1 + gated promoter override) --
per [[single-variable-submissions-required]]: D is loaded UNCHANGED from
the already-built, already-submitted "sukiyaki" D-matrices; only the
emission step changes (render_context's per-cell uniform-multiplicative
delta scaling -> scripts/dual_moment_emitter.py's IPF). Harness-confirmed
(scripts/dual_moment_sweep.py, reports/dual_moment_emitter.md).

Mirrors build_v11_resume_render.py's contract exactly (RNG draw order,
memory-safe per-context streaming write) except for what happens inside
each target's cell block. `rng.choice(n_ctrl, size=CELLS_PER_PERT*POOL_K,
replace=False)` (vs render_context's `size=CELLS_PER_PERT`) is the one
RNG-order difference this requires -- the two renderers are NOT expected to
draw byte-identical cell sets even with the same seed, only to draw from
the same master RNG stream in the same per-target order.

CLI:
  V11_TAG_IN=ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom \
    uv run --no-sync python scripts/build_v11_dualmoment_render.py
"""
from __future__ import annotations

import gc
import os
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from build_vcc_submission_v7 import validate_submission  # noqa: E402
from dual_moment_emitter import desired_profile, dual_moment_counts, seed_for  # noqa: E402
import renderer_pds_topline as rpt  # noqa: E402

TAG_IN = os.environ["V11_TAG_IN"]
SEED = 111101
CELLS_PER_PERT = 400
POOL_K = 4
IPF_ITERATIONS = 100
CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"
# 2026-09-21 user spec: single-variable pseudobulk-amplitude submission --
# CPM amplitude always stays at 1.0 (today, unchanged); pseudobulk
# amplitude is given as an ABSOLUTE value (matching the user's own
# convention, e.g. "0.3") and converted to a ratio relative to today's
# baked-in shrink=0.6 (ratio 1.0 = today, unchanged). Default reproduces
# today's build exactly.
PB_AMPLITUDE_ABS = float(os.environ.get("V11_PB_AMPLITUDE_ABS", "0.6"))
PB_AMPLITUDE_RATIO = PB_AMPLITUDE_ABS / 0.6
CPM_AMPLITUDE_ABS = float(os.environ.get("V11_CPM_AMPLITUDE_ABS", "0.6"))
CPM_AMPLITUDE_RATIO = CPM_AMPLITUDE_ABS / 0.6
_PB_TAG = "" if PB_AMPLITUDE_ABS == 0.6 else f"_pbamp{PB_AMPLITUDE_ABS:g}"
_CPM_TAG = "" if CPM_AMPLITUDE_ABS == 0.6 else f"_cpmamp{CPM_AMPLITUDE_ABS:g}"
# 2026-09-29 user spec: PER-CONTEXT pseudobulk amplitude (V11_PB_AMPLITUDE_ABS_A/_B/_C)
# -- the MSE correction-cap rho (issue #348) has a different kink point per
# context (measured via reports/mse_correction_rho_check.csv), so hitting
# rho~=1.0-1.05 everywhere needs a different amplitude per context. Falls
# back to PB_AMPLITUDE_ABS per context when the context-specific var is unset.
PB_AMPLITUDE_ABS_BY_CTX = {
    c: float(os.environ.get(f"V11_PB_AMPLITUDE_ABS_{c}", str(PB_AMPLITUDE_ABS))) for c in ("A", "B", "C")
}
PB_AMPLITUDE_RATIO_BY_CTX = {c: v / 0.6 for c, v in PB_AMPLITUDE_ABS_BY_CTX.items()}
if len(set(PB_AMPLITUDE_ABS_BY_CTX.values())) == 1:
    _PBAMP_CTX_TAG = ""
else:
    _PBAMP_CTX_TAG = "_pbamp-" + "-".join(f"{c}{PB_AMPLITUDE_ABS_BY_CTX[c]:g}" for c in ("A", "B", "C"))
# 2026-09-26 user spec: pseudobulk-only common-response subtraction
# (anti_share applied ONLY to D_pseudobulk, D_cpm/D_final for the CPM
# target stays completely untouched) -- single-variable slot on top of
# self-best "yakisoba" (CPM=0.6/pb=0.2). lambda=0 (default) reproduces
# every prior build exactly (D_pseudobulk=None).
ANTI_SHARE_LAMBDA = float(os.environ.get("V11_ANTI_SHARE_LAMBDA", "0.0"))
_LAM_TAG = "" if ANTI_SHARE_LAMBDA == 0.0 else f"_pbanti{ANTI_SHARE_LAMBDA:g}"
# 2026-09-27 user spec: Tikhonov whitening (rpt.tikhonov_whiten) stacked ON
# TOP of anti_share (applied to whatever D_pseudobulk anti_share already
# produced, not a substitute) -- still pseudobulk-only, D_final/CPM target
# untouched. lambda=0 (default) is a no-op, reproduces every prior build.
TIKHONOV_LAMBDA = float(os.environ.get("V11_TIKHONOV_LAMBDA", "0.0"))
_TIK_TAG = "" if TIKHONOV_LAMBDA == 0.0 else f"_pbtik{TIKHONOV_LAMBDA:g}"
# 2026-09-28 user spec: pseudobulk target built from a COMPLETELY SEPARATE
# D-matrix tag (e.g. a different reference pseudo-count) instead of being
# derived from the CPM target's own D_final via anti_share/tikhonov --
# anti_share/tikhonov (if requested) are then applied ON TOP of THIS
# separate D, not on D_final. None (default) reproduces every prior
# build exactly (pseudobulk derived from D_final as before).
PB_TAG_IN = os.environ.get("V11_PB_TAG_IN") or None
# 2026-09-28 user spec: PER-CONTEXT pseudobulk source override
# (V11_PB_TAG_IN_A/_B/_C) -- e.g. context A gets a CD4-augmented source
# while B/C keep the same source as the rest of the self-best. Falls back
# to PB_TAG_IN (or D_final itself) per context when not set for that
# specific context.
PB_TAG_IN_BY_CTX = {c: (os.environ.get(f"V11_PB_TAG_IN_{c}") or PB_TAG_IN) for c in ("A", "B", "C")}
if all(v is None for v in PB_TAG_IN_BY_CTX.values()):
    _PBSRC_TAG = ""
elif len(set(PB_TAG_IN_BY_CTX.values())) == 1:
    _PBSRC_TAG = f"_pbsrc-{PB_TAG_IN_BY_CTX['A']}"
else:
    # per-context tags differ -- full concatenation can exceed filesystem
    # path-component limits (hit in practice with a cd4src+pc300000 mix),
    # so hash the per-context mapping into a short, still-reproducible tag.
    import hashlib
    _mix_key = "|".join(f"{c}={PB_TAG_IN_BY_CTX[c] or 'base'}" for c in ("A", "B", "C"))
    _PBSRC_TAG = f"_pbmix-{hashlib.sha256(_mix_key.encode()).hexdigest()[:10]}"
    print(f"per-context pseudobulk source mix: {_mix_key} -> tag {_PBSRC_TAG}", flush=True)
OUT_ROOT = (REPO_ROOT / "data" / "interim" /
           f"vcc_submission_v11_topline_{TAG_IN}_dualmoment{_PB_TAG}{_CPM_TAG}{_LAM_TAG}{_TIK_TAG}{_PBSRC_TAG}{_PBAMP_CTX_TAG}")


def control_moments(ntc_dense: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(mean_cpm_prob, bulk_prob), computed once per context from ALL control
    cells -- see dual_moment_emitter.control_moments_from_ntc docstring for
    what these represent."""
    library = ntc_dense.sum(axis=1)
    mean = np.zeros(ntc_dense.shape[1])
    for left in range(0, len(library), 256):
        block = ntc_dense[left:left + 256] / library[left:left + 256, None]
        mean += block.sum(axis=0)
    mean /= len(library)
    bulk = ntc_dense.sum(axis=0)
    bulk = bulk / bulk.sum()
    return mean.astype(np.float64), bulk.astype(np.float64)


def render_target(ctx_label, ntc_dense, mean_p_base, bulk_p_base, n_genes, gi, self_lfc, d_row, d_row_pb, n_out,
                  cell_seed, ipf_seed, cpm_amplitude=1.0, pseudobulk_amplitude=1.0, tilt_scale=1.0, floor_coef=0.001):
    """One target's cell block: n_out cells from POOL_K-pooled control templates (cells drawn with
    default_rng(cell_seed)), dual-moment IPF towards the CPM-mean and pseudobulk profiles (seed ipf_seed).
    Every size and seed is explicit. Returns (int counts (n_out x n_genes), control indices used)."""
    n_ctrl = ntc_dense.shape[0]
    rng = np.random.default_rng(cell_seed)
    idx = rng.choice(n_ctrl, size=n_out * POOL_K, replace=False)
    lib = ntc_dense[idx].sum(axis=1)
    order = np.argsort(lib, kind="stable")
    idx_sorted = idx[order]
    template = ntc_dense[idx_sorted].astype(np.float64) / np.maximum(lib[order], 1)[:, None]
    template = template.reshape(n_out, POOL_K, n_genes).mean(axis=1)
    depths = np.rint(lib[order].reshape(n_out, POOL_K).mean(axis=1)).astype(np.int64)
    depths = np.clip(depths, 1, 1_000_000)
    d_row = d_row.copy()
    d_row_pb = d_row_pb.copy()
    if gi is not None:
        d_row[gi] = self_lfc
        d_row_pb[gi] = self_lfc
    d_cpm = cpm_amplitude * d_row
    d_pb = pseudobulk_amplitude * d_row_pb
    clip_cpm = float(np.max(np.abs(d_cpm))) + 1e-6 if np.any(d_cpm != 0) else 1.0
    clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
    p_i = desired_profile(mean_p_base, d_cpm, clip=clip_cpm)
    b_i = desired_profile(bulk_p_base, d_pb, clip=clip_pb)
    counts = dual_moment_counts(template, p_i, b_i, depths=depths, seed=ipf_seed, iterations=IPF_ITERATIONS,
                                tilt_scale=tilt_scale, floor_coef=floor_coef)
    return counts, idx


def render_context(ctx, ctrl_X_sparse, D, perts, genes, gene_pos, self_log2fc, rng_master, tilt_scale=1.0,
                   floor_coef=0.001, cpm_amplitude=1.0, pseudobulk_amplitude=1.0, D_pseudobulk=None,
                   cells_per_target=None, cell_seed_fn=None, ipf_seed_fn=None):
    """Research / legacy entry point (one shared target list, CELLS_PER_PERT cells, rng_master draws) built on
    render_target. cells_per_target / cell_seed_fn / ipf_seed_fn override those defaults; all None reproduces
    the previous behavior exactly. The production render calls render_target directly."""
    ntc_dense = np.asarray(ctrl_X_sparse.todense(), dtype=np.int64)
    n_ctrl = ntc_dense.shape[0]
    mean_p_base, bulk_p_base = control_moments(ntc_dense)
    cell_use = np.zeros(n_ctrl, dtype=np.int64)
    pieces = []

    for i, pert in enumerate(perts):
        n_out = CELLS_PER_PERT if cells_per_target is None else int(cells_per_target[pert])
        cell_seed = rng_master.integers(0, 2**31 - 1) if cell_seed_fn is None else cell_seed_fn(pert)
        ipf_seed = seed_for(f"{ctx}:{pert}", SEED) if ipf_seed_fn is None else ipf_seed_fn(pert)
        d_row_pb = D_pseudobulk[i] if D_pseudobulk is not None else D[i]
        counts, idx = render_target(ctx, ntc_dense, mean_p_base, bulk_p_base, len(genes), gene_pos.get(pert),
                                    self_log2fc.get(pert, 0.0), D[i], d_row_pb, n_out, cell_seed, ipf_seed,
                                    cpm_amplitude, pseudobulk_amplitude, tilt_scale, floor_coef)
        cell_use[idx] += 1
        pieces.append(sp.csr_matrix(counts.astype(np.int32)))
        if (i + 1) % 50 == 0:
            print(f"  [{ctx}] {i + 1}/{len(perts)}", flush=True)

    X = sp.vstack(pieces, format="csr")
    pieces.clear()
    gc.collect()
    reuse = {"n_ctrl": int(n_ctrl), "total_draws": int(cell_use.sum()),
             "cells_used_gt1x": int((cell_use > 1).sum()), "max_reuse": int(cell_use.max())}
    return X, reuse


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    print(f"{len(genes)} genes, {len(perts)} targets; D tag(unchanged)={TAG_IN}", flush=True)
    print(f"pseudobulk_amplitude(by ctx)={PB_AMPLITUDE_ABS_BY_CTX}, "
          f"cpm_amplitude={CPM_AMPLITUDE_ABS} (ratio {CPM_AMPLITUDE_RATIO:.4f})",
          flush=True)

    D_by_ctx = {}
    D_pb_by_ctx = {}
    for c in ("A", "B", "C"):
        p = REPO_ROOT / "data" / "interim" / f"v11_D_final_{c}_{TAG_IN}.npy"
        D_by_ctx[c] = np.load(p)
        print(f"  loaded {p.name}: {D_by_ctx[c].shape}  |D| p99={np.percentile(np.abs(D_by_ctx[c]), 99):.4f}",
              flush=True)
        pb_tag_c = PB_TAG_IN_BY_CTX[c]
        if pb_tag_c is not None:
            pp_src = REPO_ROOT / "data" / "interim" / f"v11_D_final_{c}_{pb_tag_c}.npy"
            pb_base = np.load(pp_src)
            print(f"  pseudobulk source (SEPARATE tag) {pp_src.name}: {pb_base.shape} "
                  f"|D| p99={np.percentile(np.abs(pb_base), 99):.4f}", flush=True)
        else:
            pb_base = D_by_ctx[c]
        if ANTI_SHARE_LAMBDA != 0.0:
            D_pb_by_ctx[c], ashare_diag = rpt.anti_share(pb_base, ANTI_SHARE_LAMBDA)
            print(f"  anti_share(lambda={ANTI_SHARE_LAMBDA}) on context {c}: "
                  f"norm_drift_median={ashare_diag['norm_drift_median']:.6f} "
                  f"norm_drift_p99={ashare_diag['norm_drift_p99']:.6f}", flush=True)
        elif pb_tag_c is not None:
            D_pb_by_ctx[c] = pb_base
        else:
            D_pb_by_ctx[c] = None
        if TIKHONOV_LAMBDA != 0.0:
            base_pb = D_pb_by_ctx[c] if D_pb_by_ctx[c] is not None else D_by_ctx[c]
            D_pb_by_ctx[c], tik_diag = rpt.tikhonov_whiten(base_pb, TIKHONOV_LAMBDA)
            print(f"  tikhonov_whiten(lambda={TIKHONOV_LAMBDA}) on context {c}: "
                  f"mean_s2={tik_diag['mean_s2']:.4f} "
                  f"row_norm_ratio_median={tik_diag['row_norm_ratio_median']:.6f}", flush=True)
    if ANTI_SHARE_LAMBDA != 0.0 or TIKHONOV_LAMBDA != 0.0 or any(PB_TAG_IN_BY_CTX.values()):
        print(f"pseudobulk-only: source_tags={PB_TAG_IN_BY_CTX} + "
              f"anti_share(lambda={ANTI_SHARE_LAMBDA}) + tikhonov_whiten(lambda={TIKHONOV_LAMBDA}) "
              f"-- D_final (CPM target) UNCHANGED", flush=True)

    print("computing self_log2fc (orion-pooled)...", flush=True)
    self_log2fc, _d, _z = v4.compute_signals(genes, perts)

    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    var = pd.DataFrame(index=genes)
    tgt_col = [p for p in perts for _ in range(CELLS_PER_PERT)]
    rng_master = np.random.default_rng(SEED)
    part_paths, reuse_stats = [], {}
    contexts_data = {}

    for ctx in ("A", "B", "C"):
        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(a.var_names) == genes
        ctrl_X = a.X.tocsr()
        contexts_data[ctx] = ctrl_X
        print(f"context {ctx}: rendering ({a.shape} controls)...", flush=True)
        X, reuse = render_context(ctx, ctrl_X, D_by_ctx[ctx], perts, genes, gene_pos, self_log2fc, rng_master,
                                  cpm_amplitude=CPM_AMPLITUDE_RATIO,
                                  pseudobulk_amplitude=PB_AMPLITUDE_RATIO_BY_CTX[ctx],
                                  D_pseudobulk=D_pb_by_ctx[ctx])
        reuse_stats[ctx] = reuse
        print(f"context {ctx} done. reuse: {reuse}  X={X.shape} nnz={X.nnz} "
              f"({X.data.nbytes / 1e9:.1f}GB data)", flush=True)
        obs = pd.DataFrame({"target_gene": tgt_col, "context": ctx},
                           index=[f"{ctx}_{j}" for j in range(X.shape[0])])
        pp = OUT_ROOT / f"_part_{ctx}.h5ad"
        ad.AnnData(X=X, obs=obs, var=var).write_h5ad(pp)
        part_paths.append(pp)
        del X, a, ctrl_X
        gc.collect()
        print(f"  wrote {pp.name} ({pp.stat().st_size / 1e9:.1f}GB)", flush=True)

    out_path = OUT_ROOT / "prediction_v11_topline.h5ad"
    print(f"\nconcat_on_disk -> {out_path.name} ...", flush=True)
    from anndata.experimental import concat_on_disk
    concat_on_disk([str(p) for p in part_paths], str(out_path), axis=0)
    for p in part_paths:
        p.unlink()
    print(f"written {out_path}  ({out_path.stat().st_size / 1e9:.1f}GB)", flush=True)

    print("\n=== validating ===", flush=True)
    pred = ad.read_h5ad(out_path)
    problems = validate_submission(pred, genes, perts, reuse_stats, contexts_data)
    for pb in problems:
        print(f"  PROBLEM: {pb}", flush=True)
    if not problems:
        print("  no problems found", flush=True)


if __name__ == "__main__":
    main()
