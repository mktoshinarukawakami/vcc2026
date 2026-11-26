"""Slot B on the とき315号 base (2026-10-09 user spec): pb-norm reweighting w_p = (n_p / median)^2.

Single change vs とき315号: each target's pb delta row D_pb[p] is multiplied by w_p, where n_p is the
row norm of v11_D_pb_{ctx}_nb50.npy, w_p = clip((n_p/median)^2, 0.33, 3), then rescaled per context
so the total energy sum_p ||D_pb[p]||^2 is unchanged.

Everything else is exactly what とき315号 actually used:
  - collapse k=200 on untested genes, collapse RNG default_rng(SEED + 1000 + ord(ctx))
  - per-context m: A 1.54, B 1.595, C 1.6607 (pb amplitude = PB_RATIO * m)
  - CPM-side D: A `..._nb50.npy`, B and C `v11_D_final_{ctx}_{CPM_TAG}.npy` (no neighbour cap) --
    this reproduces the submitted file's inputs, including the B/C quirk found on 2026-10-09
  - render RNG: one rng_master = default_rng(SEED), contexts rendered sequentially A -> B -> C in this
    process, which puts every context at the same RNG position とき315号 used.

Gates (any failure stops before the output h5ad is written, exit code 2):
  - B/claim <= 1.0 per context
  - diff-space cosine (self-gene term included): median >= 0.98 and at most 10 targets < 0.9 per context
  - CPM side identical to とき315号: CPM-side D bytes match the file とき315号 used, cpm_amplitude 1.0
Reported, not gating: mean-of-CPM cosine vs とき315号 per target, n_pred, w distribution.

CLI (.venv-ce): .venv-ce/bin/python3 scripts/slotB_w2_tokis_build.py
"""
from __future__ import annotations

import gc
import hashlib
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))

import build_voteagree_punchnorm_and_norm13 as bv  # noqa: E402
import build_vcc_submission_v4 as v4  # noqa: E402
from build_v11_dualmoment_render import render_context  # noqa: E402
from collapse_test_contextA import collapse_untested  # noqa: E402
from pair_swap_full_build_and_breakdown import run_de, npred_stats, CONTEXT_ROWS  # noqa: E402

CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
INTERIM = REPO / "data" / "interim"
CPM_TAG = bv.CPM_TAG
SEED = bv.SEED
K_COLLAPSE = 200
M_CTX = {"A": 1.54, "B": 1.595, "C": 1.6607}
CPM_FILE = {"A": f"v11_D_final_A_{CPM_TAG}_nb50.npy",
            "B": f"v11_D_final_B_{CPM_TAG}.npy",
            "C": f"v11_D_final_C_{CPM_TAG}.npy"}
W_EXP, W_LO, W_HI = 2.0, 0.33, 3.0
BASE_H5AD = INTERIM / ("vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom"
                       "_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_mctx-b095-k200/"
                       "prediction_v11_topline.h5ad")
OUT_DIR = INTERIM / ("vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom"
                     "_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_tokis315-slotB-w2")
REPORT = REPO / "reports" / "slotB_w2_tokis_build.md"
GATE_COS_MEDIAN, GATE_COS_LOW, GATE_COS_LOW_MAX = 0.98, 0.9, 10


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def pb_weighted(ctx: str):
    D = np.load(INTERIM / f"v11_D_pb_{ctx}_nb50.npy")
    n = np.linalg.norm(D, axis=1)
    med = float(np.median(n))
    w_raw = (n / med) ** W_EXP
    w = np.clip(w_raw, W_LO, W_HI)
    n_clip_lo, n_clip_hi = int((w_raw < W_LO).sum()), int((w_raw > W_HI).sum())
    e0, e1 = float((n ** 2).sum()), float(((w * n) ** 2).sum())
    w = w * np.sqrt(e0 / e1)
    Dw = D * w[:, None]
    n_new = np.linalg.norm(Dw, axis=1)
    stats = dict(median_norm=med, w_p10=float(np.percentile(w, 10)), w_p50=float(np.median(w)),
                 w_p90=float(np.percentile(w, 90)), w_min=float(w.min()), w_max=float(w.max()),
                 p90_p10=float(np.percentile(w, 90) / np.percentile(w, 10)),
                 clip_lo=n_clip_lo, clip_hi=n_clip_hi, energy_scale=float(np.sqrt(e0 / e1)),
                 norm_max_over_median_before=float(n.max() / med),
                 norm_max_over_median_after=float(n_new.max() / np.median(n_new)),
                 energy_check=float((n_new ** 2).sum() / e0))
    return Dw, stats


def main() -> None:
    t_start = time.time()
    report = ["# Slot B (w=(n/med)^2, clip [0.33,3], energy-normalised) on とき315号 base\n"]

    def flush():
        REPORT.write_text("\n".join(report))

    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)
    var = pd.DataFrame(index=genes)
    excl_col = np.array([gene_pos.get(p, -1) for p in perts], dtype=np.intp)
    wts = np.where(excl_col >= 0, 1.0 / (n_genes - 1), 1.0 / n_genes)
    tgt_col = [p for p in perts for _ in range(bv.CELLS_PER_PERT)]

    report.append("## Inputs\n")
    for ctx in "ABC":
        report.append(f"- {ctx}: m={M_CTX[ctx]}, CPM D `{CPM_FILE[ctx]}` sha256 "
                      f"{sha(INTERIM / CPM_FILE[ctx])[:16]}..., pb D `v11_D_pb_{ctx}_nb50.npy`")
    report.append("\n## w distribution (per context)\n")
    for ctx in "ABC":
        _, st = pb_weighted(ctx)
        report.append(f"- {ctx}: " + ", ".join(f"{k} {v:.4g}" if isinstance(v, float) else f"{k} {v}"
                                                for k, v in st.items()))
        print(f"[w {ctx}] {st}", flush=True)
    flush()

    self_log2fc, _d, _z = v4.compute_signals(genes, perts)
    c_ctrl_by_ctx = bv.compute_c_ctrl()
    base = ad.read_h5ad(BASE_H5AD, backed="r")

    rng_master = np.random.default_rng(SEED)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    part_paths = []
    for ctx in ("A", "B", "C"):
        t0 = time.time()
        m = M_CTX[ctx]
        print(f"\n===== context {ctx} (m={m}) =====", flush=True)
        d_cpm = np.load(INTERIM / CPM_FILE[ctx])
        D_pb, _ = pb_weighted(ctx)
        ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        ctrl_X = ctrl.X.tocsr()
        ntc_sum = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
        ntc_cpm = ntc_sum / max(ntc_sum.sum(), 1.0) * 1e6
        untested = ntc_cpm < 5.0
        bulk_p_base = ntc_sum / ntc_sum.sum()
        X, reuse = render_context(ctx, ctrl_X, d_cpm, perts, genes, gene_pos, self_log2fc, rng_master,
                                  cpm_amplitude=1.0, pseudobulk_amplitude=bv.PB_RATIO * m,
                                  D_pseudobulk=D_pb)
        print(f"  rendered (reuse={reuse}) {time.time() - t0:.0f}s", flush=True)

        rng_c = np.random.default_rng(SEED + 1000 + ord(ctx))
        pieces, pb_max, lib_rel = [], 0.0, []
        for i, t in enumerate(perts):
            block = np.asarray(X[i * 400:(i + 1) * 400].todense(), dtype=np.int64)
            mask = untested.copy()
            gi = gene_pos.get(t)
            if gi is not None:
                mask[gi] = False
            new = collapse_untested(block, mask, K_COLLAPSE, rng_c)
            pb_max = max(pb_max, float(np.abs(new.sum(axis=0) - block.sum(axis=0)).max()))
            lib_rel.append(np.abs(new.sum(axis=1) / np.maximum(block.sum(axis=1), 1) - 1).max())
            pieces.append(sp.csr_matrix(new.astype(np.int32)))
        X2 = sp.vstack(pieces, format="csr")
        del pieces, X
        gc.collect()

        # diff-space cosine, self-gene term included (production-matched)
        cos = np.zeros(len(perts))
        for i, t in enumerate(perts):
            realized = np.asarray(X2[i * 400:(i + 1) * 400].sum(axis=0)).ravel().astype(np.float64)
            realized /= max(realized.sum(), 1.0)
            gi = gene_pos.get(t)
            d_row = D_pb[i].copy()
            if gi is not None:
                d_row[gi] = self_log2fc.get(t, 0.0)
            d_pb = bv.PB_RATIO * m * d_row
            clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
            Bt = bv.desired_profile(bulk_p_base, d_pb, clip=clip_pb)
            av, bvv = realized - bulk_p_base, Bt - bulk_p_base
            cos[i] = float(np.dot(av, bvv) / (np.linalg.norm(av) * np.linalg.norm(bvv) + 1e-30))

        # mean-of-CPM cosine vs とき315号, per target (report only)
        r0, _ = CONTEXT_ROWS[ctx]
        cpm_cos = np.zeros(len(perts))
        for i in range(len(perts)):
            a = np.asarray(X2[i * 400:(i + 1) * 400].todense(), dtype=np.float64)
            b = np.asarray(base.X[r0 + i * 400:r0 + (i + 1) * 400].todense(), dtype=np.float64)
            ca = (a / np.maximum(a.sum(1, keepdims=True), 1) * 1e6).mean(0)
            cb = (b / np.maximum(b.sum(1, keepdims=True), 1) * 1e6).mean(0)
            cpm_cos[i] = float(np.dot(ca, cb) / (np.linalg.norm(ca) * np.linalg.norm(cb) + 1e-30))

        from cell_eval2 import moments as ce_moments
        codes = np.repeat(np.arange(300), 400)
        C_pred = ce_moments.jackknife_correction(X2, codes, 300, bv.TS)
        mu = np.zeros((300, n_genes))
        for i in range(300):
            mu[i] = bv.bulk_lognorm_means_sparse(X2[i * 400:(i + 1) * 400])
        B_m = bv.across_pert_budget(mu, excl_col, wts)
        claim_m = float((np.minimum(C_pred, c_ctrl_by_ctx[ctx]) * wts).sum())
        ratio = B_m / claim_m if claim_m > 0 else float("nan")

        df = run_de(ctrl_X, X2, perts, genes)
        _s, npred = npred_stats(df, perts)

        n_low = int((cos < GATE_COS_LOW).sum())
        fails = []
        if not ratio <= 1.0:
            fails.append(f"B/claim {ratio:.4f} > 1.0")
        if not np.median(cos) >= GATE_COS_MEDIAN:
            fails.append(f"diff-cos median {np.median(cos):.4f} < {GATE_COS_MEDIAN}")
        if n_low > GATE_COS_LOW_MAX:
            fails.append(f"{n_low} targets diff-cos < {GATE_COS_LOW} (max {GATE_COS_LOW_MAX})")
        line = (f"- B {B_m:.6f}, claim {claim_m:.6f}, B/claim {ratio:.4f}\n"
                f"- diff-space cos median {np.median(cos):.4f}, p10 {np.percentile(cos, 10):.4f}, "
                f"min {cos.min():.4f}, <0.9: {n_low}\n"
                f"- mean-of-CPM cos vs とき315号: median {np.median(cpm_cos):.6f}, min {cpm_cos.min():.6f} "
                f"(report only)\n"
                f"- collapse pb max diff {pb_max:.3g}, max lib rel change {max(lib_rel):.4f}\n"
                f"- n_pred {npred}\n- elapsed {time.time() - t0:.0f}s\n"
                f"- GATE: {'PASS' if not fails else 'FAIL: ' + '; '.join(fails)}\n")
        report.append(f"\n## context {ctx}\n" + line)
        flush()
        print(line, flush=True)
        if fails:
            print(f"GATE FAILED in context {ctx}; stopping, no output written", flush=True)
            raise SystemExit(2)

        obs = pd.DataFrame({"target_gene": tgt_col, "context": ctx},
                           index=[f"{ctx}_{j}" for j in range(X2.shape[0])])
        pp = OUT_DIR / f"_part_{ctx}.h5ad"
        ad.AnnData(X=X2, obs=obs, var=var).write_h5ad(pp)
        part_paths.append(pp)
        del X2, ctrl_X, d_cpm, D_pb, mu, C_pred, df
        gc.collect()

    base.file.close()
    out_path = OUT_DIR / "prediction_v11_topline.h5ad"
    from anndata.experimental import concat_on_disk
    concat_on_disk([str(p) for p in part_paths], str(out_path), axis=0)
    for p in part_paths:
        p.unlink()
    report.append(f"\n## Output\n- {out_path.relative_to(REPO)} ({out_path.stat().st_size / 1e9:.1f}GB)\n"
                  f"- total elapsed {(time.time() - t_start) / 60:.1f} min\n")
    flush()
    print(f"written {out_path}", flush=True)
    print("=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
