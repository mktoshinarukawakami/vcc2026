"""2026-10-02 user spec: (1) full per-target n_pred distribution (p10/50/90,
min, max, #targets<300) for the ALREADY-BUILT, ALREADY-SUBMITTED K=500
build ("nametake") -- reuses its h5ad straight from disk, no rebuild. (2)
build K=2000 (gentler suppression, today's 2nd slot candidate) fresh from
fire oneday black's base, same invariant checks + breakdown as before, plus
the same full distribution.

Reuses pair_swap_full_build_and_breakdown.py's functions (pair_swap_target,
build_touch_mask, run_de, same batching fix for memory).

CLI (must run under .venv-ce for pdex):
  .venv-ce/bin/python3 scripts/pair_swap_k500dist_and_k2000.py
"""
from __future__ import annotations

import gc
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from pair_swap_full_build_and_breakdown import (  # noqa: E402
    pair_swap_target, build_touch_mask, run_de, GATE_CPM_MIN, SEED_BASE, CONTEXT_ROWS,
)

CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
FIRE_H5AD = REPO / "data" / "interim" / \
    "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15" / \
    "prediction_v11_topline.h5ad"
K500_H5AD = REPO / "data" / "interim" / \
    "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_pairswapK500" / \
    "prediction_v11_topline.h5ad"


def full_stats(s: np.ndarray) -> dict:
    return dict(p10=float(np.percentile(s, 10)), p50=float(np.percentile(s, 50)),
                p90=float(np.percentile(s, 90)), min=float(s.min()), max=float(s.max()),
                n_under_300=int((s < 300).sum()))


def breakdown(df_after: pl.DataFrame, touch_masks: dict, D_cpm: np.ndarray, pert_pos: dict,
             gene_pos: dict, ntc_cpm: np.ndarray, base_gate: np.ndarray) -> dict:
    sig_after = df_after.filter(pl.col("p_adj") < 0.05)
    n_topk_sig = n_touched_sig = sign_match = sign_mismatch = 0
    tertile_counts = {"low": 0, "mid": 0, "high": 0}
    gated_cpm = ntc_cpm[base_gate]
    t1, t2 = np.percentile(gated_cpm, [33.33, 66.67])
    for r in sig_after.select(["target", "feature", "log2_fold_change"]).to_dicts():
        t, feat, lfc = r["target"], r["feature"], r["log2_fold_change"]
        gi_feat = gene_pos.get(feat)
        if gi_feat is None:
            continue
        tm = touch_masks.get(t)
        if tm is None or not tm[gi_feat]:
            n_topk_sig += 1
            continue
        n_touched_sig += 1
        ti = pert_pos.get(t)
        pred_sign = np.sign(D_cpm[ti, gi_feat]) if ti is not None else 0
        de_sign = np.sign(lfc)
        if pred_sign != 0:
            if de_sign == pred_sign:
                sign_match += 1
            else:
                sign_mismatch += 1
        cpm_g = ntc_cpm[gi_feat]
        if cpm_g < t1:
            tertile_counts["low"] += 1
        elif cpm_g < t2:
            tertile_counts["mid"] += 1
        else:
            tertile_counts["high"] += 1
    return dict(top_untouched_sig=n_topk_sig, touched_sig=n_touched_sig,
               sign_match=sign_match, sign_mismatch=sign_mismatch, tertiles=tertile_counts)


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    pert_pos = {p: i for i, p in enumerate(perts)}
    var = pd.DataFrame(index=genes)
    tgt_col_300 = [p for p in perts for _ in range(400)]

    report_lines = ["# K=500 full distribution + K=2000 build (2026-10-02)\n"]
    out_md = REPO / "reports" / "pair_swap_k500dist_and_k2000.md"
    out_md.write_text("\n".join(report_lines))

    pred_fire = ad.read_h5ad(FIRE_H5AD, backed="r")
    pred_k500 = ad.read_h5ad(K500_H5AD, backed="r")

    out_dir_k2000 = REPO / "data" / "interim" / \
        "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_pairswapK2000"
    out_dir_k2000.mkdir(parents=True, exist_ok=True)
    k2000_parts = []

    for ctx in ("A", "B", "C"):
        print(f"\n===== context {ctx} =====", flush=True)
        D_cpm = np.load(REPO / "data" / "interim" / f"v11_D_final_{ctx}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy")
        ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        ctrl_X = ctrl.X.tocsr()
        del ctrl
        ntc_sum = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
        ntc_cpm = ntc_sum / max(ntc_sum.sum(), 1.0) * 1e6
        base_gate = ntc_cpm >= GATE_CPM_MIN
        r0, r1 = CONTEXT_ROWS[ctx]

        # --- K=500: reuse existing h5ad, just run DE + distribution + breakdown
        print(f"  [K=500:{ctx}] running DE on existing build...", flush=True)
        touch_masks_500 = {}
        for i, t in enumerate(perts):
            gi = gene_pos.get(t)
            gate = base_gate.copy()
            if gi is not None:
                gate[gi] = False
            touch_masks_500[t] = build_touch_mask(D_cpm[i], gate, 500)
        X_k500 = pred_k500.X[r0:r1].tocsr()
        df_k500 = run_de(ctrl_X, X_k500, perts, genes)
        sig = df_k500.filter(pl.col("p_adj") < 0.05).group_by("target").len().rename({"len": "n"})
        all_t = pl.DataFrame({"target": perts})
        sig = all_t.join(sig, on="target", how="left").fill_null(0)
        s500 = sig["n"].to_pandas().to_numpy()
        stats500 = full_stats(s500)
        bd500 = breakdown(df_k500, touch_masks_500, D_cpm, pert_pos, gene_pos, ntc_cpm, base_gate)
        print(f"  [K=500:{ctx}] n_pred dist: {stats500}  breakdown: {bd500}", flush=True)
        report_lines.append(f"\n## K=500, context {ctx}\n\nn_pred: {stats500}\n\nbreakdown: {bd500}\n")
        out_md.write_text("\n".join(report_lines))
        del X_k500, df_k500, sig
        gc.collect()

        # --- K=2000: build fresh from fire-oneday-black's base
        print(f"  [K=2000:{ctx}] pair-swap...", flush=True)
        X_before = pred_fire.X[r0:r1].tocsr()
        rng = np.random.default_rng(SEED_BASE + 2000 + hash(ctx) % 1000)
        pieces = []
        touch_masks_2000 = {}
        max_pb_diff = 0.0
        for i, t in enumerate(perts):
            gi = gene_pos.get(t)
            gate = base_gate.copy()
            if gi is not None:
                gate[gi] = False
            touch_mask = build_touch_mask(D_cpm[i], gate, 2000)
            touch_masks_2000[t] = touch_mask
            block = np.asarray(X_before[i * 400:(i + 1) * 400].todense(), dtype=np.int64)
            block_after = pair_swap_target(block, touch_mask, rng)
            if touch_mask.any():
                d = float(np.max(np.abs(block[:, touch_mask].sum(axis=0) - block_after[:, touch_mask].sum(axis=0))))
                max_pb_diff = max(max_pb_diff, d)
            pieces.append(sp.csr_matrix(block_after.astype(np.int32)))
            if (i + 1) % 100 == 0:
                print(f"    {i + 1}/300", flush=True)
        X_k2000 = sp.vstack(pieces, format="csr")
        del pieces
        gc.collect()

        cos_list = []
        for i in range(300):
            pb_b = np.asarray(X_before[i * 400:(i + 1) * 400].sum(axis=0)).ravel().astype(np.float64)
            pb_a = np.asarray(X_k2000[i * 400:(i + 1) * 400].sum(axis=0)).ravel().astype(np.float64)
            pb_b = pb_b / max(pb_b.sum(), 1.0)
            pb_a = pb_a / max(pb_a.sum(), 1.0)
            cos_list.append(float(np.dot(pb_b, pb_a) / (np.linalg.norm(pb_b) * np.linalg.norm(pb_a) + 1e-30)))
        cos = np.array(cos_list)
        print(f"  [K=2000:{ctx}] max_pb_diff={max_pb_diff:.6e} cosine min={cos.min():.8f} median={np.median(cos):.8f}", flush=True)

        print(f"  [K=2000:{ctx}] running DE...", flush=True)
        df_k2000 = run_de(ctrl_X, X_k2000, perts, genes)
        sig = df_k2000.filter(pl.col("p_adj") < 0.05).group_by("target").len().rename({"len": "n"})
        sig = all_t.join(sig, on="target", how="left").fill_null(0)
        s2000 = sig["n"].to_pandas().to_numpy()
        stats2000 = full_stats(s2000)
        bd2000 = breakdown(df_k2000, touch_masks_2000, D_cpm, pert_pos, gene_pos, ntc_cpm, base_gate)
        print(f"  [K=2000:{ctx}] n_pred dist: {stats2000}  breakdown: {bd2000}", flush=True)
        report_lines.append(f"\n## K=2000, context {ctx}\n\nmax_pb_diff={max_pb_diff:.6e}, "
                            f"cosine min={cos.min():.8f} median={np.median(cos):.8f}\n\n"
                            f"n_pred: {stats2000}\n\nbreakdown: {bd2000}\n")
        out_md.write_text("\n".join(report_lines))

        obs = pd.DataFrame({"target_gene": tgt_col_300, "context": ctx},
                           index=[f"{ctx}_{j}" for j in range(X_k2000.shape[0])])
        pp = out_dir_k2000 / f"_part_{ctx}.h5ad"
        ad.AnnData(X=X_k2000, obs=obs, var=var).write_h5ad(pp)
        k2000_parts.append(pp)

        del X_before, X_k2000, df_k2000, sig, ctrl_X, D_cpm
        gc.collect()

    out_path = out_dir_k2000 / "prediction_v11_topline.h5ad"
    print(f"\nconcat_on_disk -> {out_path.name} ...", flush=True)
    from anndata.experimental import concat_on_disk
    concat_on_disk([str(p) for p in k2000_parts], str(out_path), axis=0)
    for p in k2000_parts:
        p.unlink()
    print(f"written {out_path} ({out_path.stat().st_size / 1e9:.1f}GB)", flush=True)
    report_lines.append(f"\nK=2000 build written: `{out_path.relative_to(REPO)}`\n")
    out_md.write_text("\n".join(report_lines))
    print("\n=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
