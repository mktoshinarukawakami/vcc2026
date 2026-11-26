"""Common-response subtraction applied ONLY to the pseudobulk moment target
(2026-09-24 user spec).

Rationale: top teams' MSE jumped to become the dominant scoring axis
(scaled 0.24-0.44, raw 0.57-0.76). MSE's floor is set by pseudobulk
DIRECTION accuracy (min ~= 1 - cos^2); amplitude is already optimized
(pseudobulk_amplitude=0.2, "yakisoba" self-best), so the remaining gap is
direction -- which ALSO determines PDS (literally the same cosine).

`renderer_pds_topline.anti_share(D, lam)` (memo: "common-response
subtraction 0.75", "95.9% of the truth's energy is target-specific") IS the
common-response-removal mechanism, already implemented -- it was rejected
before (production lambda=0, a no-op) because it hurt the DE metrics, which
read mean-of-CPM. Now that the two IPF moments are decoupled
(`dual_moment_emitter.render_dual_moment`'s new `D_pseudobulk` param,
2026-09-24), applying anti_share ONLY to the pseudobulk-target D leaves the
CPM-target D (hence FID/NMAE/REACH/JAC) completely untouched -- so this
sweep can be judged on PDS/MSE alone, per instruction.

Baseline = "yakisoba" (pseudobulk_amplitude=0.2, cpm_amplitude=1.0,
lambda=0/no deflection) -- the two threads (CPM-side call-budget work,
this pseudobulk-direction work) are independent per user, so CPM stays at
1.0 here (not the still-unconfirmed 1.2) to isolate this axis cleanly.

Sweeps lambda in {0(baseline), 0.5, 0.75, 1.0}. Checks: mean-of-CPM
realized profile invariance (confirms DE metrics untouched), MSE change
(the decision-primary metric -- user's explicit instruction: MSE has a
confirmed harness/production directional match via the amplitude sweep;
PDS locally improving has NOT always transferred, so PDS is secondary
here), PDS change, IPF convergence (should be easy -- lambda only reshapes
D_pseudobulk BEFORE the IPF loop, doesn't touch the fitting procedure
itself).

Jurkat + RPE1, 1 seed pilot (extend to 3 seeds for whichever lambda looks
best before considering a real-LB slot).

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/pseudobulk_common_response_sweep.py
"""
from __future__ import annotations

import gc
import os
import shutil
import sys
from pathlib import Path

os.environ.setdefault("PDS_TOPLINE_SOURCE3", "1")
os.environ.setdefault("PDS_TOPLINE_WEIGHTS", "equal")
os.environ.setdefault("PDS_TOPLINE_ZRAMP", "1")
os.environ.setdefault("PDS_TOPLINE_SHRINK", "0.6")
os.environ.setdefault("RENDERER_CTRLCOV_SOLVER", "svds")

import numpy as np  # noqa: E402
import polars as pl  # noqa: E402
import pandas as pd  # noqa: E402
import anndata as ad  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import renderer_transfer_backbone as rtb  # noqa: E402
import zramp_inflation as zr  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
import build_evaluation_bundle as beb  # noqa: E402
from zramp_fast import zramp_delta_matrix_fast  # noqa: E402
from amplitude_mse_sweep import n_pred_vec  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402
from dual_moment_emitter import render_dual_moment  # noqa: E402
from vote_weight_sweep import build_D_variant  # noqa: E402

PC = 1e5
ALPHA_SIG = 0.05
SEEDS = [int(s) for s in os.environ.get("PCR_SEEDS", "111101").split(",")]
LINES = os.environ.get("PCR_LINES", "Jurkat,RPE1").split(",")
FUSION_CFG = "v5_k562w3"
CPM_AMPLITUDE = 1.0   # unconfirmed 1.2 kept OUT of this test, per user (independent axes)
PB_AMPLITUDE_ABS = 0.2
PB_AMPLITUDE_RATIO = PB_AMPLITUDE_ABS / 0.6
LAMBDAS = [0.0, 0.5, 0.75, 1.0]
OUT_CSV = REPO / "reports" / "pseudobulk_common_response_sweep.csv"


def sign_acc_and_npred(run_dir: Path, to_ens) -> dict:
    dp = pl.read_parquet(run_dir / "de_pred.parquet")
    dr = pl.read_parquet(run_dir / "de_real.parquet")
    pred_sig = dp.filter(pl.col("p_adj") < ALPHA_SIG).with_columns(
        tens=pl.col("target").map_elements(to_ens, return_dtype=pl.String))
    pred_sig = pred_sig.filter(pl.col("feature") != pl.col("tens"))
    n_pred_per_t = pred_sig.group_by("target").len()["len"].to_numpy()
    return dict(n_pred_median=float(np.median(n_pred_per_t)) if n_pred_per_t.size else 0.0)


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    cfg = rpt.parse_cfg("pc:vote:4:20:0:none")
    rpt.SHRINKAGE = 0.6
    rpt.SVD_V8, rpt.SVD_COEF = None, 0.0
    sym2ens = load_symbol_to_ensembl_reference()
    gtf = parse_gtf_genes(GTF)

    def to_ens(t):
        return t.split(".")[0] if str(t).startswith("ENSG") else sym2ens.get(t)

    rows = []
    done = set()
    if OUT_CSV.exists():
        rows = pd.read_csv(OUT_CSV).to_dict("records")
        done = {(r["line"], r["lambda"], int(r["seed"])) for r in rows}
        print(f"resuming: {len(done)} done", flush=True)

    for LINE in LINES:
        if all((LINE, lam, s) in done for lam in LAMBDAS for s in SEEDS):
            continue
        REAL = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "pb_common_response_sweep"
        WORK.mkdir(parents=True, exist_ok=True)
        real = ad.read_h5ad(REAL)
        genes = list(real.var_names)
        gene_pos = {g: i for i, g in enumerate(genes)}
        targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
        target_ens = [to_ens(t) for t in targets]
        t_pos = {t: i for i, t in enumerate(targets)}
        self_log2fc = brt.load_orion_self_log2fc(targets)
        ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
        ctrl_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                            dtype=np.float64)
        mean_c, var_c = ctrl_X.mean(0), ctrl_X.var(0)
        base_gate = (ctrl_X.sum(0) / max(ctrl_X.sum(), 1.0) * 1e6) >= zr.GATE_CPM_MIN
        lfc_bound = zr.ntc_interguide_lfc_bound(ctrl_X, base_gate, np.random.default_rng(rpt.ZRAMP_SEED + 99))

        pairs_df = neighbour_pairs({t: to_ens(t) for t in targets},
                                   [(g, g, i) for i, g in enumerate(genes)], gtf, mode="tss")
        prom = [(t_pos[r["target"]], gene_pos[r["neighbour_ens"]], r["dist"])
                for r in pairs_df.to_dict("records")
                if r["target"] in t_pos and r["neighbour_ens"] in gene_pos]
        print(f"[{LINE}] {len(targets)} targets, bound {lfc_bound:.4f}, promoter cells {len(prom)}", flush=True)

        D, D_raw = build_D_variant(FUSION_CFG, targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg)
        n_real_est = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
        del D_raw
        gc.collect()
        zp = zr.ZRampParams()
        D_z, diag = zramp_delta_matrix_fast(D.copy(), targets, gene_pos, ctrl_X, n_real_est, zp, rpt.ZRAMP_SEED)
        D_final = np.clip(D_z, -lfc_bound, lfc_bound)
        del D_z, D, n_real_est
        for ti, gi, dist in prom:
            D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7
        print(f"[{LINE}] D_final ready (CPM-target D, shared/unchanged across all lambda), "
              f"n_hat_mean={diag['n_hat_mean']:.1f}", flush=True)

        for lam in LAMBDAS:
            if all((LINE, lam, s) in done for s in SEEDS):
                continue
            if lam == 0.0:
                D_pb, ashare_diag = D_final, {"norm_drift_median": 0.0, "norm_drift_p99": 0.0}
            else:
                D_pb, ashare_diag = rpt.anti_share(D_final, lam)
            print(f"  [{LINE}] lambda={lam}: norm_drift_median={ashare_diag['norm_drift_median']:.4f} "
                  f"norm_drift_p99={ashare_diag['norm_drift_p99']:.4f}", flush=True)

            for seed in SEEDS:
                if (LINE, lam, seed) in done:
                    continue
                pred = render_dual_moment(real, targets, genes, gene_pos, D_final, self_log2fc, seed,
                                          cpm_amplitude=CPM_AMPLITUDE, pseudobulk_amplitude=PB_AMPLITUDE_RATIO,
                                          D_pseudobulk=D_pb)
                pp = WORK / f"pred_lam{lam:g}_s{seed}.h5ad"
                pred.write_h5ad(pp)
                del pred
                gc.collect()
                try:
                    import ctypes
                    ctypes.CDLL("libc.so.6").malloc_trim(0)
                except Exception:
                    pass
                run_dir = WORK / f"run_lam{lam:g}_s{seed}"
                beb.run_cli(["run", "-ap", str(pp), "-ar", str(REAL), "-o", str(run_dir),
                             "--preset", "vcc2026", "--pert-col", "target_gene",
                             "--control", "non-targeting", "--input-type", "counts", "--write-degenes"])
                npred = sign_acc_and_npred(run_dir, to_ens)
                scored = beb.score_against_bundle(f"lam{lam:g}_s{seed}", pp, REAL, BUNDLE, WORK)
                raw = rtb.read_raw_mse(run_dir)
                raw.update(rpt.read_raw_extra(run_dir))
                pp.unlink()
                shutil.rmtree(run_dir, ignore_errors=True)

                def sv(m):
                    s = scored[scored["metric"] == m]
                    return float(s["from_replicate"].iloc[0]) if len(s) else np.nan

                row = dict(line=LINE, lambda_=lam, seed=seed,
                           avg_score=sv("avg_score"), pds_cosine=sv("pds_cosine"),
                           nmae=sv("de_wilcoxon_lfc_nmae"),
                           mse_raw=raw.get("expr_mse_unbiased_raw"),
                           mse_capped_raw=raw.get("expr_mse_unbiased_capped_raw"),
                           fid_raw=raw.get("de_wilcoxon_direction_fidelity_yield_raw_rawagg"),
                           reach_raw=raw.get("de_wilcoxon_direction_reach_raw_rawagg"),
                           jac_raw=raw.get("de_wilcoxon_sig_jaccard_rawagg"),
                           norm_drift_median=ashare_diag["norm_drift_median"], **npred)
                row["lambda"] = row.pop("lambda_")
                rows.append(row)
                pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
                print(f"    [{LINE}] lambda={lam} s{seed}: avg={row['avg_score']:.4f} pds={row['pds_cosine']:.4f} "
                      f"nmae={row['nmae']:.4f} mse_raw={row['mse_raw']} fid={row['fid_raw']:.4f} "
                      f"n_pred={row['n_pred_median']:.1f}", flush=True)
        del D_final
        gc.collect()
        del real, ctrl_X
        gc.collect()

    df = pd.DataFrame(rows)
    print("\n=== mean over seeds, Delta vs lambda=0 same line ===", flush=True)
    for LINE in LINES:
        d = df[df.line == LINE]
        if d.empty:
            continue
        b = d[d["lambda"] == 0.0].mean(numeric_only=True)
        print(f"\n[{LINE}] lambda=0: pds={b.pds_cosine:.4f} mse_raw={b.mse_raw:.4f} nmae={b.nmae:.4f}")
        for lam in LAMBDAS:
            if lam == 0.0:
                continue
            g = d[d["lambda"] == lam].mean(numeric_only=True)
            if g.isna().all():
                continue
            print(f"  lambda={lam}  dPDS={g.pds_cosine-b.pds_cosine:+.4f}  dMSE_raw={g.mse_raw-b.mse_raw:+.4f}  "
                  f"dNMAE={g.nmae-b.nmae:+.4f}  dFID={g.fid_raw-b.fid_raw:+.4f}")


if __name__ == "__main__":
    main()
