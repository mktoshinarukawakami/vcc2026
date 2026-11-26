"""2026-10-02 user spec, item 2 (tomorrow's Slot B): weight fire oneday
black's pseudobulk amplitude per target by source-agreement.

Per target p: A_p = mean pairwise CENTERED cosine among the vote sources
(Orion HCT116, Orion HEK293T, K562-GWPS-bulk) that cover p (centering:
subtract each source's own across-covered-target mean before computing
cosine, matching the standing 2026-09-29 centered-evaluation rule).
Single-source targets get A_p = the panel median over multi-source
targets. w_p = clip(renorm(max(A_p,0.02)^0.75), [0.5,2]) where renorm
rescales so Sum_p (w_p*||pb_p||)^2 == Sum_p ||pb_p||^2 (total pb energy
unchanged) BEFORE the final clip. Multiply fire oneday black's own
per-target pb norm by w_p; direction and CPM side untouched.

CLI (needs .venv-ce for pdex -- actually no pdex needed here, just the
main render pipeline; run under the regular locked env):
  uv run --no-sync python scripts/source_agreement_pb_weight.py
"""
from __future__ import annotations

import gc
import os
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
import renderer_pds_topline as rpt  # noqa: E402
from dual_moment_emitter import desired_profile  # noqa: E402

CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
CPM_TAG = "ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom"
ANTI_LAMBDA = 0.75
PB_RATIO = 0.2 / 0.6
CELLS_PER_PERT = 400
SEED = 111101

os.environ.setdefault("V11_TAG_IN", CPM_TAG)
from build_v11_dualmoment_render import render_context  # noqa: E402
sys.path.insert(0, str(REPO / "scripts"))
from build_voteagree_punchnorm_and_norm13 import build_D_pb_voteagree_punchnorm  # noqa: E402

try:
    import cell_eval2.moments as ce_moments
except ImportError:
    sys.path.insert(0, str(REPO / ".venv-ce" / "lib" / "python3.11" / "site-packages"))
    import cell_eval2.moments as ce_moments

TS = 5e4


def compute_A_p(perts: list[str], genes: list[str], gene_pos: dict) -> dict[str, float]:
    # BUG FIX (2026-10-02): rpt.load_sources/load_gwps_bulk_k562 key their
    # output by ENSEMBL id; `perts` (pert_counts.csv's target_gene) is
    # SYMBOL-keyed -- the same recurring mismatch class from earlier this
    # session (marson_source_sweep.py, build_cd4_source_D_contextA.py).
    # Confirmed: without this fix, load_sources returns EMPTY dicts for
    # every source against a symbol-keyed targets list, so every target
    # falls back to the "single-source" median branch and A_p/w_p come
    # out as a flat, uninformative constant. Look up via Ensembl, remap
    # results back to symbol keys for everything downstream.
    from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis
    sym2ens = load_symbol_to_ensembl_reference()
    ens2sym = {}
    perts_ens = []
    for t in perts:
        e = sym2ens.get(t)
        if e is not None:
            ens2sym[e] = t
            perts_ens.append(e)
    # SECOND bug caught on the first retry: axis_pos must be the CANONICAL
    # (18,102-gene, ENSEMBL) axis's own position dict -- the source deltas
    # are stored on that axis and remap_to_local indexes into them with it.
    # THIRD bug, caught after that still returned all-zero vectors:
    # gene_names.csv's own 18,533-gene axis (`genes`) is SYMBOL-keyed
    # (confirmed: zero overlap with resolve_active_axis()'s ensembl_ids),
    # so passing `genes` as `local_genes` directly means
    # `axis_pos.get(symbol)` never matches an Ensembl-keyed axis_pos ->
    # every local position stays invalid -> an all-zero output vector that
    # LOOKS like real coverage (the key exists) but carries no signal.
    # Fix: convert `genes` itself to Ensembl (same length/order, so the
    # output vector's positions still line up with `genes`/D_cpm's own
    # convention), passing THAT as local_genes instead of the raw symbols.
    genes_ens = [sym2ens.get(g) or "" for g in genes]
    n_gene_mapped = sum(1 for g in genes_ens if g)
    print(f"  gene axis: {n_gene_mapped}/{len(genes)} symbols resolve to Ensembl for this remap", flush=True)
    canon_axis = resolve_active_axis()
    canon_pos = {g: i for i, g in enumerate(canon_axis.ensembl_ids)}
    srcs_ens = rpt.load_sources(["orion_HCT116", "orion_HEK293T", "replogle_K562gwps"],
                                perts_ens, genes_ens, canon_pos, pseudo_count=1e5)
    srcs = {name: {ens2sym[e]: v for e, v in d.items() if e in ens2sym}
            for name, d in srcs_ens.items()}
    print(f"  source coverage (symbol-keyed, after fix): " +
          ", ".join(f"{name}={len(d)}/300" for name, d in srcs.items()), flush=True)
    centered = {}
    for name, d in srcs.items():
        covered = list(d.keys())
        if not covered:
            centered[name] = {}
            continue
        M = np.stack([d[t] for t in covered])
        mean = M.mean(axis=0)
        centered[name] = {t: d[t] - mean for t in covered}

    A_p = {}
    multi_source_vals = []
    for t in perts:
        covering = [name for name in srcs if t in srcs[name]]
        if len(covering) >= 2:
            cos_list = []
            for i in range(len(covering)):
                for j in range(i + 1, len(covering)):
                    a = centered[covering[i]][t]
                    b = centered[covering[j]][t]
                    cos_list.append(float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-30)))
            A_p[t] = float(np.mean(cos_list))
            multi_source_vals.append(A_p[t])
        else:
            A_p[t] = None  # fill with median after
    median_multi = float(np.median(multi_source_vals)) if multi_source_vals else 0.3
    for t in perts:
        if A_p[t] is None:
            A_p[t] = median_multi
    return A_p, median_multi


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)

    print("computing source-agreement A_p...", flush=True)
    A_p, median_multi = compute_A_p(perts, genes, gene_pos)
    A_arr = np.array([A_p[t] for t in perts])
    n_single = sum(1 for t in perts if A_p[t] == median_multi)  # approx, includes rare coincidental matches
    print(f"A_p: median_multi_source={median_multi:.4f}  n_targets_filled_with_median(single-source)~={n_single}", flush=True)
    print(f"A_p distribution: p10={np.percentile(A_arr,10):.4f} p50={np.percentile(A_arr,50):.4f} "
          f"p90={np.percentile(A_arr,90):.4f}", flush=True)

    raw_w = np.maximum(A_arr, 0.02) ** 0.75

    print("computing self_log2fc (orion-pooled)...", flush=True)
    self_log2fc, _d, _z = v4.compute_signals(genes, perts)

    out_dir = REPO / "data" / "interim" / \
        "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_agreeweight"
    out_dir.mkdir(parents=True, exist_ok=True)
    var = pd.DataFrame(index=genes)
    tgt_col = [p for p in perts for _ in range(CELLS_PER_PERT)]
    rng_master = np.random.default_rng(SEED)
    part_paths = []
    report = ["# source-agreement pb-amplitude weighting (2026-10-02)\n",
             f"A_p: median_multi_source={median_multi:.4f}\n"]

    w_clipped_count = 0
    w_dist_rows = []

    for ctx in ("A", "B", "C"):
        d_cpm = np.load(REPO / "data" / "interim" / f"v11_D_final_{ctx}_{CPM_TAG}.npy")
        D_pb_fire, pb_norms = build_D_pb_voteagree_punchnorm(ctx)

        # renormalize raw_w so total pb energy is unchanged, THEN clip
        energy_before = float(np.sum(pb_norms ** 2))
        energy_raw_w = float(np.sum((raw_w * pb_norms) ** 2))
        c = np.sqrt(energy_before / energy_raw_w) if energy_raw_w > 0 else 1.0
        w = np.clip(c * raw_w, 0.5, 2.0)
        n_clip = int(((c * raw_w < 0.5) | (c * raw_w > 2.0)).sum())
        w_clipped_count = max(w_clipped_count, n_clip)
        w_dist_rows.append(dict(context=ctx, p10=float(np.percentile(w, 10)), p50=float(np.percentile(w, 50)),
                                p90=float(np.percentile(w, 90)), n_clipped=n_clip))
        print(f"[{ctx}] renorm factor c={c:.4f}  w distribution p10/50/90={np.percentile(w,10):.3f}/"
              f"{np.percentile(w,50):.3f}/{np.percentile(w,90):.3f}  n_clipped={n_clip}", flush=True)

        D_pb_new = D_pb_fire * w[:, None]
        new_norms = np.linalg.norm(D_pb_new, axis=1)

        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(a.var_names) == genes
        ctrl_X = a.X.tocsr()
        print(f"[{ctx}] rendering...", flush=True)
        X, reuse = render_context(ctx, ctrl_X, d_cpm, perts, genes, gene_pos, self_log2fc, rng_master,
                                  cpm_amplitude=1.0, pseudobulk_amplitude=PB_RATIO,
                                  D_pseudobulk=D_pb_new)
        print(f"[{ctx}] done reuse={reuse}", flush=True)

        bulk_p_base = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
        bulk_p_base /= bulk_p_base.sum()
        cos_list = []
        for i, t in enumerate(perts):
            block = X[i * 400:(i + 1) * 400]
            realized_pb = np.asarray(block.sum(axis=0)).ravel().astype(np.float64)
            realized_pb /= max(realized_pb.sum(), 1.0)
            gi = gene_pos.get(t)
            d_row_pb = D_pb_new[i].copy()
            if gi is not None:
                d_row_pb[gi] = self_log2fc.get(t, 0.0)
            d_pb = PB_RATIO * d_row_pb
            clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
            Bt = desired_profile(bulk_p_base, d_pb, clip=clip_pb)
            av, bv = realized_pb - bulk_p_base, Bt - bulk_p_base
            cos_list.append(float(np.dot(av, bv) / (np.linalg.norm(av) * np.linalg.norm(bv) + 1e-30)))
        cos = np.array(cos_list)
        print(f"[{ctx}] diff-space cosine: min={cos.min():.6f} median={np.median(cos):.6f}", flush=True)

        # rho
        ctrl_X_groups = ctrl_X.shape[0] // 400
        ctrl_codes = np.repeat(np.arange(ctrl_X_groups), 400)[:ctrl_X_groups * 400]
        C_ctrl_vec = ce_moments.jackknife_correction(ctrl_X[:ctrl_X_groups * 400], ctrl_codes, ctrl_X_groups, TS)
        C_ctrl = float(np.median(C_ctrl_vec[np.isfinite(C_ctrl_vec) & (C_ctrl_vec > 0)]))
        codes = np.repeat(np.arange(300), 400)
        C_pred = ce_moments.jackknife_correction(X, codes, 300, TS)

        def bulk_lognorm_means(Xb):
            P = np.asarray(Xb.sum(axis=0)).ravel().astype(np.float64)
            S = P.sum()
            return np.log1p(TS * P / max(S, 1.0))

        mu = np.zeros((300, n_genes))
        for i in range(300):
            mu[i] = bulk_lognorm_means(X[i * 400:(i + 1) * 400])
        excl_col = np.array([gene_pos.get(p, -1) for p in perts], dtype=np.intp)
        w_bh = np.where(excl_col >= 0, 1.0 / (n_genes - 1), 1.0 / n_genes)
        dev = mu - mu.mean(axis=0)
        s1 = np.einsum("ij,i->j", dev, w_bh)
        s2 = np.einsum("ij,ij,i->j", dev, dev, w_bh)
        wsum = np.full(n_genes, float(w_bh.sum()))
        cnt = np.full(n_genes, 300.0)
        for k, col in enumerate(excl_col):
            if col < 0:
                continue
            v = dev[k, col]
            s1[col] -= w_bh[k] * v
            s2[col] -= w_bh[k] * v * v
            wsum[col] -= w_bh[k]
            cnt[col] -= 1.0
        ok = (cnt >= 2.0) & (wsum > 0.0)
        ss_g = s2[ok] - s1[ok] ** 2 / wsum[ok]
        B = float(np.maximum(ss_g, 0.0).sum())
        pred_term = np.minimum(C_pred, C_ctrl)
        claim = float((pred_term * w_bh).sum())
        rho = min(1.0, B / claim) if claim > 0 else float("nan")
        print(f"[{ctx}] rho={rho:.6f} (B={B:.6f} claim={claim:.6f})  pb-norm median={np.median(new_norms):.4f} "
              f"(was {np.median(pb_norms):.4f})", flush=True)

        report.append(f"\n## context {ctx}\n\nrenorm c={c:.4f}, w p10/50/90={np.percentile(w,10):.3f}/"
                      f"{np.percentile(w,50):.3f}/{np.percentile(w,90):.3f}, n_clipped={n_clip}\n\n"
                      f"diff-space cosine min={cos.min():.6f} median={np.median(cos):.6f}\n\n"
                      f"rho={rho:.6f} (B={B:.6f}, claim={claim:.6f})\n\n"
                      f"pb-norm median: {np.median(pb_norms):.4f} -> {np.median(new_norms):.4f}\n")
        out_md = REPO / "reports" / "source_agreement_pb_weight.md"
        out_md.write_text("\n".join(report))

        obs = pd.DataFrame({"target_gene": tgt_col, "context": ctx},
                           index=[f"{ctx}_{j}" for j in range(X.shape[0])])
        pp = out_dir / f"_part_{ctx}.h5ad"
        ad.AnnData(X=X, obs=obs, var=var).write_h5ad(pp)
        part_paths.append(pp)
        del X, a, ctrl_X, d_cpm, D_pb_fire, D_pb_new, mu, C_pred
        gc.collect()

    out_path = out_dir / "prediction_v11_topline.h5ad"
    print(f"\nconcat_on_disk -> {out_path.name} ...", flush=True)
    from anndata.experimental import concat_on_disk
    concat_on_disk([str(p) for p in part_paths], str(out_path), axis=0)
    for p in part_paths:
        p.unlink()
    print(f"written {out_path} ({out_path.stat().st_size / 1e9:.1f}GB)", flush=True)
    report.append(f"\nBuild written: `{out_path.relative_to(REPO)}`\n")
    (REPO / "reports" / "source_agreement_pb_weight.md").write_text("\n".join(report))
    print("\n=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
