"""2026-10-02 user spec (restated after the first version compacted out of
context): "weak dispersion" f-sweep. Extends Step 1's pair-swap (K fixed
at 500, base = fire oneday black) with a new intensity knob f in [0,1]:
of the 200 random pairs for a touched gene, only a FRACTION f are
actually swapped (independently per gene, per pair -- a Bernoulli(f) mask,
not a literal round(f*200) subset, chosen for vectorized speed; f=1.0
recovers the exact Step-1 mechanism, f=0.0 is a pure no-op). Goal: stop
scattering a gene "until not significant" and instead widen its p-value
while it STAYS significant (protects n_pred/FID) while the true top-K
genes still float to the FRONT of REACH's own ordering (significant
first -> adj_p asc -> p asc -> |lfc| desc).

Sweep f = 0, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0, context A only, a FIXED
60-target random sample (seeded) per the user's own offered shortcut for
time. Per f:
  (a) n_pred p10/p50/p90/min (pdex, same procedure)
  (b) REACH-order top-500 vs confidence-top-500 (|predicted lfc| rank)
      overlap fraction, median across the 60 targets
  (c) pb max diff (must be 0 regardless of f) + mean-of-CPM cosine

Also reports (at f=0): median per-target count of genes with p_value
exactly 0 (tied at the floor) -- affects how much the ranking is actually
decided by the |lfc| tiebreak. And states the confidence-rank basis in
one line (already established: |predicted CPM lfc|, the production
D-matrix's own delta magnitude -- an approximation of z-ramp's own score
ranking, not z-ramp's full NB/Wilcoxon simulation).

Selection rule (user's own words): among f where n_pred's p10 stays
>=4000, pick the f maximizing (b)'s median. If none qualifies, or (b)
barely rises anywhere over f=0, STOP here -- report the table, no build.

CLI (needs .venv-ce for pdex):
  .venv-ce/bin/python3 scripts/pairswap_f_sweep.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from pair_swap_full_build_and_breakdown import build_touch_mask, run_de, GATE_CPM_MIN  # noqa: E402

CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
FIRE_H5AD = REPO / "data" / "interim" / \
    "vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15" / \
    "prediction_v11_topline.h5ad"
K = 500
F_VALUES = [0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0]
SAMPLE_SEED = 20261002
N_SAMPLE = 60


def pair_swap_f(block: np.ndarray, touch_mask: np.ndarray, rng: np.random.Generator, f: float) -> np.ndarray:
    n_cells = block.shape[0]
    out = block.copy()
    perm = rng.permutation(n_cells)
    pairs = perm.reshape(n_cells // 2, 2)
    touched_genes = np.flatnonzero(touch_mask)
    if touched_genes.size == 0 or f <= 0.0:
        return out
    sub = block[:, touched_genes].astype(np.int64)
    total_pair = sub[pairs[:, 0]] + sub[pairs[:, 1]]
    coin = rng.integers(0, 2, size=total_pair.shape)
    new0 = np.where(coin == 0, total_pair, 0)
    new1 = np.where(coin == 1, total_pair, 0)
    if f >= 1.0:
        swap_mask = np.ones(total_pair.shape, dtype=bool)
    else:
        swap_mask = rng.random(total_pair.shape) < f
    out_sub0 = np.where(swap_mask, new0, sub[pairs[:, 0]])
    out_sub1 = np.where(swap_mask, new1, sub[pairs[:, 1]])
    out_sub = out[:, touched_genes]
    out_sub[pairs[:, 0]] = out_sub0
    out_sub[pairs[:, 1]] = out_sub1
    out[:, touched_genes] = out_sub
    return out


def reach_order_top500(sub_df: pl.DataFrame) -> set[str]:
    """sub_df: one target's rows (feature, p_value, p_adj, abs_log2_fold_change).
    REACH order: significant first, adj_p asc, p asc, |lfc| desc. Top 500 features."""
    d = sub_df.with_columns((pl.col("p_adj") < 0.05).alias("_sig"))
    d = d.sort(by=["_sig", "p_adj", "p_value", "abs_log2_fold_change"],
              descending=[True, False, False, True])
    return set(d["feature"].to_list()[:500])


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}

    rng_sample = np.random.default_rng(SAMPLE_SEED)
    sample_idx = rng_sample.choice(300, size=N_SAMPLE, replace=False)
    sample_perts = [perts[i] for i in sample_idx]
    print(f"sample targets (n={N_SAMPLE}): {sample_perts[:10]}...", flush=True)

    D_cpm = np.load(REPO / "data" / "interim" / "v11_D_final_A_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy")
    ctrl = ad.read_h5ad(CONTROLS_DIR / "context_A.h5ad")
    ctrl_X = ctrl.X.tocsr()
    ntc_sum = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
    ntc_cpm = ntc_sum / max(ntc_sum.sum(), 1.0) * 1e6
    base_gate = ntc_cpm >= GATE_CPM_MIN

    pred = ad.read_h5ad(FIRE_H5AD, backed="r")

    # confidence top-500 (= NOT touched) per sampled target
    conf_top500 = {}
    touch_masks = {}
    for i in sample_idx:
        t = perts[i]
        gi = gene_pos.get(t)
        gate = base_gate.copy()
        if gi is not None:
            gate[gi] = False
        tm = build_touch_mask(D_cpm[i], gate, K)
        touch_masks[t] = tm
        conf_idx = np.flatnonzero(gate & ~tm)
        conf_top500[t] = set(genes[g] for g in conf_idx)

    report = ["# pairswap f-sweep (2026-10-02), context A, 60-target sample\n"]
    rows_summary = []

    for f in F_VALUES:
        print(f"\n########## f={f} ##########", flush=True)
        rng = np.random.default_rng(20261002000 + int(f * 1000))
        X_pred_pieces = []
        max_pb_diff = 0.0
        for i in sample_idx:
            t = perts[i]
            tm = touch_masks[t]
            block = np.asarray(pred.X[i * 400:(i + 1) * 400].todense(), dtype=np.int64)
            block_after = pair_swap_f(block, tm, rng, f)
            if tm.any():
                d = float(np.max(np.abs(block[:, tm].sum(axis=0) - block_after[:, tm].sum(axis=0))))
                max_pb_diff = max(max_pb_diff, d)
            X_pred_pieces.append(sp.csr_matrix(block_after.astype(np.int32)))
        X_pred = sp.vstack(X_pred_pieces, format="csr")

        cos_list = []
        for j, i in enumerate(sample_idx):
            pb_b = np.asarray(pred.X[i * 400:(i + 1) * 400].sum(axis=0)).ravel().astype(np.float64)
            pb_a = np.asarray(X_pred_pieces[j].sum(axis=0)).ravel().astype(np.float64)
            pb_b = pb_b / max(pb_b.sum(), 1.0)
            pb_a = pb_a / max(pb_a.sum(), 1.0)
            cos_list.append(float(np.dot(pb_b, pb_a) / (np.linalg.norm(pb_b) * np.linalg.norm(pb_a) + 1e-30)))
        cos = np.array(cos_list)
        print(f"  max_pb_diff={max_pb_diff:.6e}  cosine min={cos.min():.8f} median={np.median(cos):.8f}", flush=True)

        df = run_de(ctrl_X, X_pred, sample_perts, genes)

        sig = df.filter(pl.col("p_adj") < 0.05).group_by("target").len().rename({"len": "n"})
        all_t = pl.DataFrame({"target": sample_perts})
        sig = all_t.join(sig, on="target", how="left").fill_null(0)
        s = sig["n"].to_numpy()
        npred_stats = dict(p10=float(np.percentile(s, 10)), p50=float(np.percentile(s, 50)),
                           p90=float(np.percentile(s, 90)), min=float(s.min()))

        overlaps = []
        if f == 0.0:
            zero_p_counts = []
        for t in sample_perts:
            sub_df = df.filter(pl.col("target") == t)
            top500_reach = reach_order_top500(sub_df)
            inter = len(top500_reach & conf_top500[t])
            overlaps.append(inter / min(500, len(top500_reach)) if top500_reach else 0.0)
            if f == 0.0:
                zero_p_counts.append(int((sub_df["p_value"] == 0.0).sum()))
        overlap_med = float(np.median(overlaps))

        print(f"  n_pred: {npred_stats}  REACH-overlap median={overlap_med:.4f}", flush=True)
        report.append(f"\n## f={f}\n\nmax_pb_diff={max_pb_diff:.6e}, cosine min={cos.min():.8f} "
                      f"median={np.median(cos):.8f}\n\nn_pred: {npred_stats}\n\n"
                      f"REACH-order-top500 vs confidence-top500 overlap, median={overlap_med:.4f}\n")
        rows_summary.append(dict(f=f, p10=npred_stats["p10"], p50=npred_stats["p50"],
                                 p90=npred_stats["p90"], min=npred_stats["min"], overlap=overlap_med))
        if f == 0.0:
            zp_med = float(np.median(zero_p_counts))
            print(f"  [f=0 only] median per-target count of p_value==0 (tied at floor): {zp_med:.1f}", flush=True)
            report.append(f"\n[f=0 only] median per-target count of p_value==0 (tied at floor): {zp_med:.1f}\n")

    print("\n=== SUMMARY ===", flush=True)
    summary_df = pd.DataFrame(rows_summary)
    print(summary_df.to_string(index=False), flush=True)
    report.append("\n## Summary\n\n" + summary_df.to_string(index=False) + "\n")

    qualifying = summary_df[summary_df.p10 >= 4000]
    if len(qualifying) == 0:
        verdict = "No f keeps p10>=4000 -- STOPPING, no build. Showing table only, per the user's own rule."
    else:
        best = qualifying.loc[qualifying.overlap.idxmax()]
        base_overlap = summary_df[summary_df.f == 0.0].overlap.iloc[0]
        if best.overlap - base_overlap < 0.02:  # "barely rises" threshold, flagged as a judgment call
            verdict = (f"Best qualifying f={best.f} overlap={best.overlap:.4f} barely above f=0's "
                      f"{base_overlap:.4f} (delta={best.overlap-base_overlap:.4f} < 0.02) -- "
                      f"STOPPING, no build. Showing table only, per the user's own rule.")
        else:
            verdict = f"SELECTED f={best.f} (p10={best.p10:.0f}, overlap={best.overlap:.4f}) -- proceeding to full build."
    print(f"\nVERDICT: {verdict}", flush=True)
    report.append(f"\n## Verdict\n\n{verdict}\n")
    report.append("\nConfidence-rank basis (one line): |predicted lfc| from the production CPM "
                  "D-matrix (same source used for touch_mask/top-K selection throughout this "
                  "mechanism's design) -- an approximation of z-ramp's own score ranking, not a "
                  "re-derivation of its full NB/Wilcoxon simulation.\n")

    out = REPO / "reports" / "pairswap_f_sweep.md"
    out.write_text("\n".join(report))
    print(f"\nwritten {out}", flush=True)
    print("=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
