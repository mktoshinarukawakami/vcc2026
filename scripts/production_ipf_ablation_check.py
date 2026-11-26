"""Production-scale IPF ablation check (2026-09-21 user spec, hypothesis 3).

Root-cause candidates for production's 62% calling rate
(reports/npred_harness_vs_production_discrepancy.md):
  1. production's D |delta| is larger than the harness's
  2. official control assay differs (10x Flex vs the harness datasets' own)
  3. the dual-moment IPF emitter itself over-significantly renders

(3) is the prime suspect: adopting IPF raised n_modelsig 2,825->22,513 (8x)
in the harness (reports/dual_moment_emitter.md). Test: render context A
from the EXACT self-best "nikujaga" D matrix
(v11_D_final_A_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy)
TWICE -- once with the IPF emitter (build_v11_dualmoment_render.render_context,
what was actually submitted), once with the pre-IPF uniform-multiplicative
emitter (build_v11_resume_render.render_context, resample_frac=0, "sukiyaki"'s
own mechanism) -- same D, same official context_A.h5ad control, same RNG
seed/consumption order (so any n_pred difference is attributable to the
emitter alone, not sampling noise). Re-score both against the SAME real
official control cells and measure n_pred directly (own-gene-excluded
median across 300 targets) -- no held-out reference needed for n_pred, so
this doesn't require a real-LB submission.

Context A only (not all 3) -- a single-context ablation is sufficient to
isolate the emitter's own contribution; if (3) is confirmed here it very
likely generalizes to B/C (same mechanism, same D-construction recipe).

Note (explicit, per user instruction): this measures n_pred only. Whether
any IPF-intensity reduction actually IMPROVES FID at production scale can
only be confirmed via a real-LB submission -- this script's job is only to
tell us whether adjusting IPF intensity is even a viable lever (i.e.,
whether it moves n_pred at all), not to predict the FID outcome.

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/production_ipf_ablation_check.py
"""
from __future__ import annotations

import gc
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from build_v11_dualmoment_render import render_context as render_ipf  # noqa: E402
from build_v11_resume_render import render_context as render_noipf  # noqa: E402
from vcc2026.de.recompute import compute_de_vcc2026_batched  # noqa: E402

TAG = "ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom"
SEED = 111101
CTX = "A"
CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
D_PATH = REPO / "data" / "interim" / f"v11_D_final_{CTX}_{TAG}.npy"
OUT_DIR = REPO / "data" / "interim" / "npred_check"
ALPHA_SIG = 0.05


def n_pred_from_de(de_df: pd.DataFrame) -> dict:
    sig = de_df[de_df["p_adj"] < ALPHA_SIG]
    sig = sig[sig["target"] != sig["feature"]]
    per_t = sig.groupby("target").size()
    return dict(median=float(per_t.median()) if len(per_t) else 0.0,
               mean=float(per_t.mean()) if len(per_t) else 0.0,
               min=float(per_t.min()) if len(per_t) else 0.0,
               max=float(per_t.max()) if len(per_t) else 0.0,
               n_targets=int(len(per_t)))


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    D = np.load(D_PATH)
    print(f"D {D_PATH.name}: {D.shape}, |D| p99={np.percentile(np.abs(D), 99):.4f}", flush=True)

    print("computing self_log2fc (orion-pooled)...", flush=True)
    self_log2fc, _d, _z = v4.compute_signals(genes, perts)

    ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{CTX}.h5ad")
    assert list(ctrl.var_names) == genes
    ctrl_X = ctrl.X.tocsr()

    results = {}
    for label, render_fn, kwargs in [
        ("ipf", render_ipf, {}),
        ("noipf", render_noipf, {"resample_frac": 0.0}),
    ]:
        de_out = OUT_DIR / f"de_pred_ablation_{label}_{CTX}.parquet"
        if de_out.exists():
            print(f"[{label}] de_pred already cached, loading...", flush=True)
            de_df = pd.read_parquet(de_out)
        else:
            print(f"[{label}] rendering context {CTX}...", flush=True)
            rng_master = np.random.default_rng(SEED)
            X, reuse = render_fn(CTX, ctrl_X, D, perts, genes, gene_pos, self_log2fc, rng_master, **kwargs)
            print(f"[{label}] rendered {X.shape}, nnz={X.nnz}, reuse={reuse}", flush=True)
            tgt_col = [p for p in perts for _ in range(400)]
            pred = ad.AnnData(X=X, obs=pd.DataFrame({"target_gene": tgt_col}), var=pd.DataFrame(index=genes))
            del X
            gc.collect()
            combined = ad.concat([pred, ad.AnnData(X=ctrl_X, obs=pd.DataFrame({"target_gene": "non-targeting"},
                                                                              index=ctrl.obs_names),
                                                    var=pd.DataFrame(index=genes))],
                                 join="outer", index_unique="-")
            del pred
            gc.collect()
            print(f"[{label}] combined {combined.shape}, computing DE (3 batches)...", flush=True)
            de_pl = compute_de_vcc2026_batched(combined, groupby="target_gene", control="non-targeting",
                                               n_batches=3, seed=0)
            de_df = de_pl.to_pandas()
            del combined
            gc.collect()
            OUT_DIR.mkdir(parents=True, exist_ok=True)
            de_df.to_parquet(de_out)

        stats = n_pred_from_de(de_df)
        results[label] = stats
        print(f"[{label}] n_pred: median={stats['median']:.1f} mean={stats['mean']:.1f} "
              f"min={stats['min']:.0f} max={stats['max']:.0f} (n_targets={stats['n_targets']})", flush=True)
        del de_df
        gc.collect()

    df = pd.DataFrame(results).T
    df.index.name = "emitter"
    out_csv = REPO / "reports" / "production_ipf_ablation_check.csv"
    df.to_csv(out_csv)
    print(f"\nwritten {out_csv}")
    print(df.to_string())
    ipf_med, noipf_med = results["ipf"]["median"], results["noipf"]["median"]
    print(f"\nIPF vs no-IPF median n_pred: {ipf_med:.1f} vs {noipf_med:.1f} "
          f"(ratio {ipf_med / max(noipf_med, 1e-9):.2f}x)")


if __name__ == "__main__":
    main()
