"""Target-expression gain on the とき315号 base (2026-10-10 user spec, item 4).

Single change vs とき315号: target p's pb delta row in context c is multiplied by
    w[p,c] = clip((CPM[p,c] / geomean_{A,B,C} CPM[p,.])^0.5, 0.33, 3),
CPM = target's pseudobulk CPM in that context's official control cells, floored at 0.5 (reports/expr_gain_diag.md,
reference 'geo'). No input-norm renormalisation: the energy is matched afterwards on the scoring spec's B --
Render 1 at とき315号's pb amplitude, measure B, then if |B / B_parent - 1| > 1% Render 2 with the pb amplitude
multiplied by sqrt(B_parent / B) (single scalar per context), from the same RNG state as Render 1.

Everything else = the inputs とき315号 actually used (identical to scripts/slotB_w2_tokis_build.py): k=200 collapse,
m A 1.54 / B 1.595 / C 1.6607, CPM D A `_nb50` / B,C without cap, one rng_master = default_rng(SEED) consumed
A -> B -> C (render 2 restores the context's starting RNG state, so later contexts keep their positions),
collapse RNG default_rng(SEED + 1000 + ord(ctx)).

Gates (fail -> exit 2, nothing written): final B within 1% of parent; B/claim <= 1.0; diff-space cosine (self-gene
term included) median >= 0.98 and <= 10 targets < 0.9. Reported: claim, B/claim, mean-of-CPM cosine vs とき315号,
n_pred, weight distribution, renders used.

CLI: .venv-ce/bin/python3 scripts/exprgain_tokis_build.py
"""
from __future__ import annotations

import copy
import gc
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
from slotB_w2_tokis_build import CPM_FILE, M_CTX, BASE_H5AD, sha  # noqa: E402  (same とき315号 inputs)

CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
INTERIM = REPO / "data" / "interim"
SEED = bv.SEED
K_COLLAPSE = 200
B_PARENT = {"A": 0.222632, "B": 0.225805, "C": 0.250743}  # とき315号 per-context B (build logs)
ALPHA, LO, HI, CPM_FLOOR = 0.5, 0.33, 3.0, 0.5
B_TOL = 0.01
OUT_DIR = INTERIM / ("vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom"
                     "_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_tokis315-exprgain-a05")
REPORT = REPO / "reports" / "exprgain_tokis_build.md"


def target_cpm(perts, genes):
    gpos = {g: i for i, g in enumerate(genes)}
    idx = np.array([gpos.get(p, -1) for p in perts])
    out = {}
    for c in "ABC":
        X = ad.read_h5ad(CONTROLS_DIR / f"context_{c}.h5ad").X
        s = np.asarray(X.sum(axis=0)).ravel().astype(np.float64)
        cpm = s / s.sum() * 1e6
        out[c] = np.where(idx >= 0, cpm[np.clip(idx, 0, None)], np.nan)
    return pd.DataFrame(out, index=perts)


def weights(cpm: pd.DataFrame):
    cf = cpm.clip(lower=CPM_FLOOR)
    geo = np.exp(np.log(cf).mean(axis=1))
    w_raw = cf.div(geo, axis=0) ** ALPHA
    w = w_raw.clip(LO, HI)
    w[cpm.isna().any(axis=1)] = 1.0  # target absent from the gene axis in some context -> weight 1 by rule
    return w, w_raw


def main() -> None:
    t_start = time.time()
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)
    var = pd.DataFrame(index=genes)
    excl_col = np.array([gene_pos.get(p, -1) for p in perts], dtype=np.intp)
    wts = np.where(excl_col >= 0, 1.0 / (n_genes - 1), 1.0 / n_genes)
    tgt_col = [p for p in perts for _ in range(bv.CELLS_PER_PERT)]

    cpm = target_cpm(perts, genes)
    W, W_raw = weights(cpm)
    rep = ["# Target-expression gain (alpha 0.5, geo reference) on the とき315号 base\n", "## Inputs"]
    for c in "ABC":
        rep.append(f"- {c}: m={M_CTX[c]}, CPM D `{CPM_FILE[c]}` sha256 {sha(INTERIM / CPM_FILE[c])[:16]}..., "
                   f"pb D `v11_D_pb_{c}_nb50.npy`, parent B {B_PARENT[c]}")
    rep.append("\n## Weights")
    for c in "ABC":
        w, wr = W[c].to_numpy(), W_raw[c].to_numpy()
        rep.append(f"- {c}: w p1/p10/p50/p90/p99 " + " / ".join(f"{v:.2f}" for v in np.percentile(w, [1, 10, 50, 90, 99]))
                   + f"; at lower clip {(wr < LO).sum()}, at upper clip {(wr > HI).sum()}")
    REPORT.write_text("\n".join(rep))

    self_log2fc, _d, _z = v4.compute_signals(genes, perts)
    c_ctrl_by_ctx = bv.compute_c_ctrl()
    base = ad.read_h5ad(BASE_H5AD, backed="r")
    rng_master = np.random.default_rng(SEED)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    parts = []

    for ctx in ("A", "B", "C"):
        t0 = time.time()
        d_cpm = np.load(INTERIM / CPM_FILE[ctx])
        D_pb = np.load(INTERIM / f"v11_D_pb_{ctx}_nb50.npy") * W[ctx].to_numpy()[:, None]
        ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        ctrl_X = ctrl.X.tocsr()
        ntc_sum = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
        untested = ntc_sum / max(ntc_sum.sum(), 1.0) * 1e6 < 5.0
        bulk_p_base = ntc_sum / ntc_sum.sum()
        start_state = copy.deepcopy(rng_master.bit_generator.state)

        def render(amp):
            rng_master.bit_generator.state = copy.deepcopy(start_state)
            X, _reuse = render_context(ctx, ctrl_X, d_cpm, perts, genes, gene_pos, self_log2fc, rng_master,
                                       cpm_amplitude=1.0, pseudobulk_amplitude=amp, D_pseudobulk=D_pb)
            rng_c = np.random.default_rng(SEED + 1000 + ord(ctx))
            pieces, pb_max = [], 0.0
            for i, t in enumerate(perts):
                block = np.asarray(X[i * 400:(i + 1) * 400].todense(), dtype=np.int64)
                mask = untested.copy()
                gi = gene_pos.get(t)
                if gi is not None:
                    mask[gi] = False
                new = collapse_untested(block, mask, K_COLLAPSE, rng_c)
                pb_max = max(pb_max, float(np.abs(new.sum(axis=0) - block.sum(axis=0)).max()))
                pieces.append(sp.csr_matrix(new.astype(np.int32)))
            X2 = sp.vstack(pieces, format="csr")
            from cell_eval2 import moments as ce_moments
            codes = np.repeat(np.arange(300), 400)
            C_pred = ce_moments.jackknife_correction(X2, codes, 300, bv.TS)
            mu = np.zeros((300, n_genes))
            for i in range(300):
                mu[i] = bv.bulk_lognorm_means_sparse(X2[i * 400:(i + 1) * 400])
            B_m = float(bv.across_pert_budget(mu, excl_col, wts))
            claim = float((np.minimum(C_pred, c_ctrl_by_ctx[ctx]) * wts).sum())
            return X2, B_m, claim, pb_max

        amp1 = bv.PB_RATIO * M_CTX[ctx]
        X2, B_m, claim, pb_max = render(amp1)
        hist = [(1, amp1, B_m, claim)]
        amp = amp1
        if abs(B_m / B_PARENT[ctx] - 1) > B_TOL:
            amp = amp1 * float(np.sqrt(B_PARENT[ctx] / B_m))
            del X2
            gc.collect()
            X2, B_m, claim, pb_max = render(amp)
            hist.append((2, amp, B_m, claim))

        cos = np.zeros(len(perts))
        for i, t in enumerate(perts):
            realized = np.asarray(X2[i * 400:(i + 1) * 400].sum(axis=0)).ravel().astype(np.float64)
            realized /= max(realized.sum(), 1.0)
            gi = gene_pos.get(t)
            d_row = D_pb[i].copy()
            if gi is not None:
                d_row[gi] = self_log2fc.get(t, 0.0)
            d_pb = amp * d_row
            clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
            Bt = bv.desired_profile(bulk_p_base, d_pb, clip=clip_pb)
            av, bvv = realized - bulk_p_base, Bt - bulk_p_base
            cos[i] = float(np.dot(av, bvv) / (np.linalg.norm(av) * np.linalg.norm(bvv) + 1e-30))
        r0, _ = CONTEXT_ROWS[ctx]
        cpm_cos = np.zeros(len(perts))
        for i in range(len(perts)):
            a = np.asarray(X2[i * 400:(i + 1) * 400].todense(), dtype=np.float64)
            b = np.asarray(base.X[r0 + i * 400:r0 + (i + 1) * 400].todense(), dtype=np.float64)
            ca = (a / np.maximum(a.sum(1, keepdims=True), 1) * 1e6).mean(0)
            cb = (b / np.maximum(b.sum(1, keepdims=True), 1) * 1e6).mean(0)
            cpm_cos[i] = float(np.dot(ca, cb) / (np.linalg.norm(ca) * np.linalg.norm(cb) + 1e-30))
        df = run_de(ctrl_X, X2, perts, genes)
        _s, npred = npred_stats(df, perts)

        ratio = B_m / claim
        n_low = int((cos < 0.9).sum())
        fails = []
        if abs(B_m / B_PARENT[ctx] - 1) > B_TOL:
            fails.append(f"B {B_m:.6f} not within 1% of parent {B_PARENT[ctx]} after {len(hist)} renders")
        if not ratio <= 1.0:
            fails.append(f"B/claim {ratio:.4f} > 1")
        if not np.median(cos) >= 0.98:
            fails.append(f"diff-cos median {np.median(cos):.4f}")
        if n_low > 10:
            fails.append(f"{n_low} targets diff-cos < 0.9")
        hist_s = "; ".join(f"render {k}: pb amp {a:.4f} (= PB_RATIO x {a / bv.PB_RATIO:.4f}), B {b:.6f} "
                           f"({b / B_PARENT[ctx] - 1:+.2%} vs parent), claim {cl:.6f}" for k, a, b, cl in hist)
        line = (f"- {hist_s}\n- final B/claim {ratio:.4f} (parent: A 0.9524 / B 0.9506 / C 0.9501)\n"
                f"- diff-space cos median {np.median(cos):.4f}, p10 {np.percentile(cos, 10):.4f}, min {cos.min():.4f}, "
                f"<0.9: {n_low}\n- mean-of-CPM cos vs とき315号: median {np.median(cpm_cos):.6f}, min "
                f"{cpm_cos.min():.6f}\n- collapse pb max diff {pb_max:.3g}\n- n_pred {npred}\n"
                f"- elapsed {time.time() - t0:.0f}s\n- GATE: {'PASS' if not fails else 'FAIL: ' + '; '.join(fails)}\n")
        rep.append(f"\n## context {ctx}\n" + line)
        REPORT.write_text("\n".join(rep))
        print(line, flush=True)
        if fails:
            print(f"GATE FAILED in {ctx}", flush=True)
            raise SystemExit(2)
        obs = pd.DataFrame({"target_gene": tgt_col, "context": ctx}, index=[f"{ctx}_{j}" for j in range(X2.shape[0])])
        pp = OUT_DIR / f"_part_{ctx}.h5ad"
        ad.AnnData(X=X2, obs=obs, var=var).write_h5ad(pp)
        parts.append(pp)
        del X2, ctrl_X, d_cpm, D_pb, df
        gc.collect()

    base.file.close()
    out = OUT_DIR / "prediction_v11_topline.h5ad"
    from anndata.experimental import concat_on_disk
    concat_on_disk([str(p) for p in parts], str(out), axis=0)
    for p in parts:
        p.unlink()
    rep.append(f"\n## Output\n- {out.relative_to(REPO)} ({out.stat().st_size / 1e9:.1f}GB), sha256 {sha(out)}\n"
               f"- total elapsed {(time.time() - t_start) / 60:.1f} min\n")
    REPORT.write_text("\n".join(rep))
    print("=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
