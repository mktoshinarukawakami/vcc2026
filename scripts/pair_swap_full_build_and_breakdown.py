"""2026-10-01 user spec, follow-up to pair_swap_variance_injection_check.py
(context A only, K=500). This extends to:

  - Both K=500 (slot A) and K=250 (slot B candidate), SAME base (fire
    oneday black / voteagree_punchnorm), all 3 contexts (A/B/C), building
    full submission-ready h5ads for both.
  - Per-context n_pred distribution (median/p90/max), not just median.
  - Breakdown of AFTER-significant calls: top-K-untouched vs touched,
    sign concordance (DE's measured log2FC sign vs the production CPM
    D-matrix's delta sign) and expression-tertile breakdown (by NTC CPM,
    among GATED genes) for the touched-significant calls specifically.
  - pb (column-sum) exact-match check + mean-of-CPM cosine, both vs the
    unmodified fire-oneday-black render, per context per K.

"before" DE (the unmodified render) is computed ONCE per context and
reused for both K values (it doesn't depend on K).

CLI (must run under .venv-ce for pdex):
  .venv-ce/bin/python3 scripts/pair_swap_full_build_and_breakdown.py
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
CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
FIRE_H5AD = REPO / "data" / "interim" / \
    "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15" / \
    "prediction_v11_topline.h5ad"
GATE_CPM_MIN = 5.0
SEED_BASE = 20261001
CONTEXT_ROWS = {"A": (0, 120000), "B": (120000, 240000), "C": (240000, 360000)}
K_VALUES = [500, 250]

import cell_eval2.moments as ce_moments
from cell_eval2.de_compute import compute_de


def pair_swap_target(block: np.ndarray, touch_mask: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    n_cells = block.shape[0]
    out = block.copy()
    perm = rng.permutation(n_cells)
    pairs = perm.reshape(n_cells // 2, 2)
    touched_genes = np.flatnonzero(touch_mask)
    if touched_genes.size == 0:
        return out
    sub = block[:, touched_genes].astype(np.int64)
    total_pair = sub[pairs[:, 0]] + sub[pairs[:, 1]]
    coin = rng.integers(0, 2, size=total_pair.shape)
    new0 = np.where(coin == 0, total_pair, 0)
    new1 = np.where(coin == 1, total_pair, 0)
    out_sub = out[:, touched_genes]
    out_sub[pairs[:, 0]] = new0
    out_sub[pairs[:, 1]] = new1
    out[:, touched_genes] = out_sub
    return out


def build_touch_mask(D_cpm_row: np.ndarray, gate: np.ndarray, k: int) -> np.ndarray:
    gidx = np.flatnonzero(gate)
    d = np.abs(D_cpm_row)
    order = gidx[np.argsort(-d[gidx], kind="stable")]
    top_k = set(order[:k].tolist())
    touch_mask = np.zeros(len(gate), dtype=bool)
    for g in gidx:
        if g not in top_k:
            touch_mask[g] = True
    return touch_mask


BATCH_TARGETS = 60  # a single 300-target x (18400 ctrl + 120000 pred) call pushed this
# 25GB box into swap (peak ~25GB+); batching keeps the full NTC reference in
# every call (production-faithful) but caps each call's total cell count at
# ctrl_n + BATCH_TARGETS*400 (~42,400 cells at 60), well inside RAM. fdr_scope
# ="per_pert" means BH is computed independently per target already, so
# splitting the TARGET axis across calls changes nothing about any one
# target's own result -- only cosmetic (one tidy table either way).


def run_de(ctrl_X, X_pred, perts, genes) -> pl.DataFrame:
    var = pd.DataFrame(index=genes)
    n_ctrl = ctrl_X.shape[0]
    frames = []
    for start in range(0, len(perts), BATCH_TARGETS):
        batch_perts = perts[start:start + BATCH_TARGETS]
        r0, r1 = start * 400, (start + len(batch_perts)) * 400
        tgt_col = ["non-targeting"] * n_ctrl + [p for p in batch_perts for _ in range(400)]
        obs = pd.DataFrame({"target_gene": pd.Categorical(tgt_col)})
        Xfull = sp.vstack([ctrl_X, X_pred[r0:r1]], format="csr")
        a = ad.AnnData(X=Xfull, obs=obs, var=var)
        df = compute_de(
            a, backend="pdex", groupby="target_gene", reference="non-targeting",
            mean_calc="arithmetic", epsilon=1e-9, input_type="counts", target_sum=1e6,
            clip_value=None, filter_gene_min_cpm_cell=5.0, fdr_scope="per_pert", threads=16,
        )
        frames.append(df)
        del a, Xfull
        gc.collect()
    return pl.concat(frames, how="vertical")


def npred_stats(df: pl.DataFrame, perts: list[str]) -> tuple[pd.Series, dict]:
    sig = df.filter(pl.col("p_adj") < 0.05).group_by("target").len().rename({"len": "n"})
    all_t = pl.DataFrame({"target": perts})
    sig = all_t.join(sig, on="target", how="left").fill_null(0)
    s = sig["n"].to_pandas()
    return s, dict(median=float(s.median()), p90=float(s.quantile(0.9)), max=float(s.max()),
                   n_over_2000=int((s > 2000).sum()))


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    pert_pos = {p: i for i, p in enumerate(perts)}
    n_genes = len(genes)

    pred = ad.read_h5ad(FIRE_H5AD, backed="r")
    var = pd.DataFrame(index=genes)
    tgt_col_300 = [p for p in perts for _ in range(400)]

    out_md = REPO / "reports" / "pair_swap_full_build_and_breakdown.md"
    report_lines = ["# Pair-swap full build + breakdown (2026-10-01)\n",
                    f"Base: fire oneday black (voteagree_punchnorm). K values: {K_VALUES}.\n"]
    out_md.write_text("\n".join(report_lines))

    out_dirs = {K: REPO / "data" / "interim" /
                f"vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_pairswapK{K}"
                for K in K_VALUES}
    for d in out_dirs.values():
        d.mkdir(parents=True, exist_ok=True)
    part_paths = {K: [] for K in K_VALUES}

    # process ONE context fully (before-DE, then both K's after-DE) before moving
    # on -- avoids caching all 3 contexts' before-state simultaneously (that
    # design pushed this box into 23GB swap on the first attempt).
    for ctx in ("A", "B", "C"):
        print(f"\n===== context {ctx}: loading + before-DE =====", flush=True)
        D_cpm = np.load(REPO / "data" / "interim" / f"v11_D_final_{ctx}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy")
        ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        ctrl_X = ctrl.X.tocsr()
        del ctrl
        ntc_sum = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
        ntc_cpm = ntc_sum / max(ntc_sum.sum(), 1.0) * 1e6
        base_gate = ntc_cpm >= GATE_CPM_MIN

        r0, r1 = CONTEXT_ROWS[ctx]
        X_before = pred.X[r0:r1].tocsr()
        df_before = run_de(ctrl_X, X_before, perts, genes)
        _, stats_before = npred_stats(df_before, perts)
        print(f"  [{ctx}] n_pred BEFORE: {stats_before}", flush=True)
        report_lines.append(f"\n## Context {ctx}\n\nn_pred BEFORE: {stats_before}\n")
        out_md.write_text("\n".join(report_lines))
        del df_before
        gc.collect()

        for K in K_VALUES:
            print(f"\n########## K={K}, context {ctx} ##########", flush=True)
            out_dir = out_dirs[K]

            rng = np.random.default_rng(SEED_BASE + K + hash(ctx) % 1000)
            pieces = []
            touch_masks = {}
            max_pb_diff = 0.0
            for i, t in enumerate(perts):
                gi = gene_pos.get(t)
                gate = base_gate.copy()
                if gi is not None:
                    gate[gi] = False
                touch_mask = build_touch_mask(D_cpm[i], gate, K)
                touch_masks[t] = touch_mask
                block = np.asarray(X_before[i * 400:(i + 1) * 400].todense(), dtype=np.int64)
                block_after = pair_swap_target(block, touch_mask, rng)
                if touch_mask.any():
                    d = float(np.max(np.abs(block[:, touch_mask].sum(axis=0) - block_after[:, touch_mask].sum(axis=0))))
                    max_pb_diff = max(max_pb_diff, d)
                pieces.append(sp.csr_matrix(block_after.astype(np.int32)))
                if (i + 1) % 100 == 0:
                    print(f"  [K={K}:{ctx}] pair-swap {i + 1}/300", flush=True)

            X_after = sp.vstack(pieces, format="csr")
            del pieces
            gc.collect()

            # pb invariant + mean-of-CPM cosine
            cos_list = []
            for i in range(300):
                pb_b = np.asarray(X_before[i * 400:(i + 1) * 400].sum(axis=0)).ravel().astype(np.float64)
                pb_a = np.asarray(X_after[i * 400:(i + 1) * 400].sum(axis=0)).ravel().astype(np.float64)
                pb_b = pb_b / max(pb_b.sum(), 1.0)
                pb_a = pb_a / max(pb_a.sum(), 1.0)
                cos_list.append(float(np.dot(pb_b, pb_a) / (np.linalg.norm(pb_b) * np.linalg.norm(pb_a) + 1e-30)))
            cos = np.array(cos_list)
            print(f"  [K={K}:{ctx}] max_pb_diff={max_pb_diff:.6e}  mean-of-CPM cosine min={cos.min():.8f} "
                  f"median={np.median(cos):.8f}", flush=True)

            # DE after
            df_after = run_de(ctrl_X, X_after, perts, genes)
            s_after, stats_after = npred_stats(df_after, perts)
            print(f"  [K={K}:{ctx}] n_pred AFTER: {stats_after}", flush=True)

            # breakdown: significant-after calls, split top-K-untouched vs touched
            sig_after = df_after.filter(pl.col("p_adj") < 0.05)
            touched_lookup = {}  # (target, feature) -> touched bool, via gene_pos
            n_topk_sig = 0
            n_touched_sig = 0
            sign_match = 0
            sign_mismatch = 0
            tertile_counts = {"low": 0, "mid": 0, "high": 0}
            # tertile boundaries among gated genes (CPM>=5), this context
            gated_cpm = ntc_cpm[base_gate]
            t1, t2 = np.percentile(gated_cpm, [33.33, 66.67])

            rows = sig_after.select(["target", "feature", "log2_fold_change"]).to_dicts()
            for r in rows:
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

            total_sign = sign_match + sign_mismatch
            sign_frac = sign_match / total_sign if total_sign else float("nan")
            print(f"  [K={K}:{ctx}] breakdown: top500-untouched-sig={n_topk_sig}  touched-sig={n_touched_sig}  "
                  f"sign_match_frac={sign_frac:.4f} ({sign_match}/{total_sign})  tertiles={tertile_counts}", flush=True)

            report_lines.append(
                f"\n### K={K}, context {ctx}\n\n"
                f"max_pb_diff={max_pb_diff:.6e}, mean-of-CPM cosine min={cos.min():.8f} median={np.median(cos):.8f}\n\n"
                f"n_pred AFTER: {stats_after}\n\n"
                f"breakdown (AFTER-significant calls): top-K-untouched={n_topk_sig}, touched={n_touched_sig}, "
                f"sign_match={sign_match}/{total_sign} ({sign_frac:.4f}), tertiles={tertile_counts}\n")

            obs = pd.DataFrame({"target_gene": tgt_col_300, "context": ctx},
                               index=[f"{ctx}_{j}" for j in range(X_after.shape[0])])
            pp = out_dir / f"_part_{ctx}.h5ad"
            ad.AnnData(X=X_after, obs=obs, var=var).write_h5ad(pp)
            part_paths[K].append(pp)
            out_md.write_text("\n".join(report_lines))
            del X_after, df_after
            gc.collect()

        del ctrl_X, X_before, D_cpm, ntc_cpm, base_gate
        gc.collect()

    for K in K_VALUES:
        out_dir = out_dirs[K]
        out_path = out_dir / "prediction_v11_topline.h5ad"
        print(f"  concat_on_disk -> {out_path.name} ...", flush=True)
        from anndata.experimental import concat_on_disk
        concat_on_disk([str(p) for p in part_paths[K]], str(out_path), axis=0)
        for p in part_paths[K]:
            p.unlink()
        print(f"  written {out_path} ({out_path.stat().st_size / 1e9:.1f}GB)", flush=True)
        report_lines.append(f"\nBuild (K={K}) written: `{out_path.relative_to(REPO)}`\n")

    out_md.write_text("\n".join(report_lines))
    print(f"\nwritten {out_md}", flush=True)
    print("\n=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
