"""Exact production n_pred check (2026-09-18 user spec, item 3 groundwork).

User's concern: our own predicted significant-gene call count (n_pred) may
be orders of magnitude above the real reference's ("n_conf"), diluting FID/
JAC -- an external top-team memo claims inverting their own leaderboard JAC
implies the real reference calls only ~50-240 genes/perturbation, and that
cutting their call budget 2400->600 gained +0.041 across the 4 DE metrics
and PDS 0.7247->0.7623. Our own 2026-09-05 note already flagged a similar
discrepancy using an ANALYTIC PROXY (`zr.n_pred_per_target`, not a literal
Wilcoxon+BH recount): median n_pred/target 538/519/496 (A/B/C) vs an
external ~136-253 framing (reports/self_best_checksums.md).

This script replaces the proxy with the EXACT number: decompresses our
actual submitted "nikujaga" prediction (real-LB 0.1310, JAC 0.031,
data/interim/.../pred_dualmoment.vcc), recombines each context's 120,000
predicted cells with that context's real control cells
(data/external/vcc_2026_controls/context_{A,B,C}.h5ad, 18,400 NTC cells
each -- the ACTUAL official reference cell-eval2 scores against), and runs
the real vcc2026-preset Wilcoxon (via the new
`compute_de_vcc2026_batched`, 3 batches of 100 targets -- first real use of
that utility, also validates it) to get the EXACT per-target n_pred
(p_adj<0.05 count) cell-eval2 would have recomputed at scoring time.

Does NOT need the real reference DE table (context_X.h5ad has no
perturbed cells -- that's held out server-side), so this only ever answers
the n_pred (b) side, not n_real (a) directly. The JAC-inversion for n_real
happens in a follow-up step once this is in hand.

CLI: uv run --no-sync python scripts/production_npred_check.py
"""
from __future__ import annotations

import gc
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
from vcc2026.de.recompute import compute_de_vcc2026_batched  # noqa: E402

PRED_PATH = REPO / "data" / "interim" / "npred_check" / "pred.h5ad"
CONTROLS = REPO / "data" / "external" / "vcc_2026_controls"
OUT_DIR = REPO / "data" / "interim" / "npred_check"
ALPHA = 0.05
N_BATCHES = 3
CONTEXTS = ["A", "B", "C"]
CONTEXT_ROWS = {"A": (0, 120_000), "B": (120_000, 240_000), "C": (240_000, 360_000)}


def main() -> None:
    rows_out = []
    for ctx in CONTEXTS:
        start, end = CONTEXT_ROWS[ctx]
        de_out = OUT_DIR / f"de_pred_{ctx}.parquet"
        if de_out.exists():
            print(f"[{ctx}] de_pred already cached, loading...", flush=True)
            de_df = pd.read_parquet(de_out)
        else:
            print(f"[{ctx}] loading pred rows [{start}:{end}) (backed, contiguous slice)...", flush=True)
            pred_backed = ad.read_h5ad(PRED_PATH, backed="r")
            pred_ctx = pred_backed[start:end].to_memory()
            del pred_backed
            gc.collect()
            print(f"[{ctx}] pred_ctx: {pred_ctx.shape}, loading control cells...", flush=True)
            ctrl = ad.read_h5ad(CONTROLS / f"context_{ctx}.h5ad")
            assert list(pred_ctx.var_names) == list(ctrl.var_names), f"[{ctx}] gene axis mismatch pred vs control"
            ctrl.obs["target_gene"] = "non-targeting"
            combined = ad.concat([pred_ctx, ctrl], join="outer", index_unique="-")
            del pred_ctx, ctrl
            gc.collect()
            print(f"[{ctx}] combined: {combined.shape}, computing DE ({N_BATCHES} batches)...", flush=True)
            de_pl = compute_de_vcc2026_batched(combined, groupby="target_gene", control="non-targeting",
                                               n_batches=N_BATCHES, seed=0)
            de_df = de_pl.to_pandas()
            del combined
            gc.collect()
            OUT_DIR.mkdir(parents=True, exist_ok=True)
            de_df.to_parquet(de_out)

        sig = de_df[de_df["p_adj"] < ALPHA]
        n_pred_per_target = sig.groupby("target").size()
        # own-gene-excluded version, matching de_sig_jaccard's convention (issue #172)
        sig_excl = sig[sig["target"] != sig["feature"]]
        n_pred_per_target_excl = sig_excl.groupby("target").size()
        print(f"[{ctx}] n_pred/target: median={n_pred_per_target.median():.1f} "
              f"mean={n_pred_per_target.mean():.1f} (own-gene-excluded: "
              f"median={n_pred_per_target_excl.median():.1f})", flush=True)
        rows_out.append(dict(context=ctx, n_targets=de_df["target"].nunique(),
                              n_pred_median=float(n_pred_per_target.median()),
                              n_pred_mean=float(n_pred_per_target.mean()),
                              n_pred_median_excl_own=float(n_pred_per_target_excl.median()),
                              n_pred_mean_excl_own=float(n_pred_per_target_excl.mean())))

    df = pd.DataFrame(rows_out)
    out_csv = REPO / "reports" / "production_npred_check.csv"
    df.to_csv(out_csv, index=False)
    print(f"\nwritten {out_csv}", flush=True)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
