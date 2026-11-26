"""Hard-cap call-budget x fusion-mechanism joint sweep (2026-09-19 user spec).

Diagnosis from `budget_fusion_joint_sweep.py`: z-ramp's `ramp_mult`/`n_hat` is
an AMPLIFICATION knob, not a SUPPRESSION knob -- it only boosts marginal
genes toward significance and never zeros/suppresses genes the BASE delta
matrix already pushes past the line on its own. Cutting n_hat 25x barely
moved actual re-scored n_pred (Jurkat ~590-646 regardless of n_hat=119 vs
4.8; RPE1 ~389-440 regardless of n_hat=109 vs 10.9) -- the wrong lever.

This implements the user's exact 4-step design instead:
  1. rank ALL gated genes by score = |delta|^alpha * control_cpm^(1-alpha)
     (descending) -- alpha in {0.3, 0.5, 0.7}, mixing predicted effect size
     and control expression, per the external memo's "ranking exponent"
     framing
  2. keep only the top N (N in {400, 250, 150, 100} -- from near n_real
     (Jurkat 209 / RPE1 161) down to about half)
  3. ZERO (not shrink) delta for every other gene -- copying control exactly
     makes that gene's Wilcoxon p-value uniform, guaranteeing
     non-significance. (The 2026-08-31 |z|<1-copy attempt hurt FID, but
     n_pred < n_real then; now n_pred > n_real by ~3x, the opposite
     regime, so the same mechanism is expected to help, not hurt --
     matches the top team's own reported PDS gain 0.7247->0.7623 from the
     same style of change: removing noise columns sharpens discriminative
     power, same principle as our existing amplitude clip.)
  4. z-ramp (unchanged defaults, ramp_mult=1.75) applied only to the
     survivors -- zeroed genes automatically fall out of z-ramp's own
     candidate pool (|delta|=0 fails `cand_delta_min`), so no separate gate
     plumbing is needed.

Crossed with fusion mechanism (vote v5_k562w3 vs wmean v10_weightedmean_w312,
per the user's "must test jointly, they interact" instruction: wmean
shrinks |delta| amplitude, which changes each gene's rank under this same
scoring function). 2 fusion x 4 N x 3 alpha = 24 capped configs + 2 "nocap"
baselines (one per fusion, = budget_fusion_joint_sweep.py's b1 config,
recomputed here for a same-script comparison) = 26 configs.

1 SEED pilot (26 configs x 2 lines = 52 runs) given the grid size -- extend
the winning candidate(s) to 3 seeds as a confirmation pass once a region is
identified, rather than 3 seeds on the full grid up front.

PDS is tracked on every row (required check: if PDS drops, the ranking
criterion is wrong per the user's own diagnostic).

Jurkat + RPE1 only (H1 excluded, see reports/h1_harness_validation.md).

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/hard_cap_sweep.py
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
SEEDS = [int(s) for s in os.environ.get("HCS_SEEDS", "111101").split(",")]
LINES = os.environ.get("HCS_LINES", "Jurkat,RPE1").split(",")
FUSIONS = [("vote", "v5_k562w3"), ("wmean", "v10_weightedmean_w312")]
NS = [400, 250, 150, 100]
RANK_ALPHAS = [0.3, 0.5, 0.7]
OUT_CSV = REPO / "reports" / "hard_cap_sweep.csv"


def hard_cap_top_n(D: np.ndarray, D_raw: np.ndarray, targets: list[str], gene_pos: dict,
                   base_gate: np.ndarray, ctrl_cpm: np.ndarray, alpha: float, N: int) -> tuple[np.ndarray, np.ndarray]:
    """Zero (not shrink) every gene outside the per-target top-N by
    score = |delta|^alpha * ctrl_cpm^(1-alpha), restricted to base_gate
    (excluding the target's own gene). Applied identically to D and D_raw
    (same mask) so n_pred_vec's own downstream estimate reflects the cap too."""
    Dc, Dc_raw = D.copy(), D_raw.copy()
    for i, t in enumerate(targets):
        gate = base_gate.copy()
        gi = gene_pos.get(t)
        if gi is not None:
            gate[gi] = False
        gidx = np.flatnonzero(gate)
        if gidx.size <= N:
            continue
        delta_g = np.abs(D[i, gidx])
        cpm_g = np.maximum(ctrl_cpm[gidx], 1e-9)
        score = (delta_g ** alpha) * (cpm_g ** (1.0 - alpha))
        top = np.argpartition(-score, N - 1)[:N]
        keep = np.zeros(gidx.size, dtype=bool)
        keep[top] = True
        drop_idx = gidx[~keep]
        Dc[i, drop_idx] = 0.0
        Dc_raw[i, drop_idx] = 0.0
    return Dc, Dc_raw


def sign_acc_and_npred(run_dir: Path, to_ens) -> dict:
    dp = pl.read_parquet(run_dir / "de_pred.parquet")
    dr = pl.read_parquet(run_dir / "de_real.parquet")
    pred_sig = dp.filter(pl.col("p_adj") < ALPHA_SIG).with_columns(
        tens=pl.col("target").map_elements(to_ens, return_dtype=pl.String))
    pred_sig = pred_sig.filter(pl.col("feature") != pl.col("tens"))
    n_pred_per_t = pred_sig.group_by("target").len()["len"].to_numpy()
    real_sig = dr.filter(pl.col("p_adj") < ALPHA_SIG).with_columns(
        tens=pl.col("target").map_elements(to_ens, return_dtype=pl.String))
    real_sig = real_sig.filter(pl.col("feature") != pl.col("tens"))
    n_real_per_t = real_sig.group_by("target").len()["len"].to_numpy()

    j = (dp.select(["target", "feature", "log2_fold_change", "p_adj"])
         .rename({"log2_fold_change": "lp", "p_adj": "pap"})
         .join(dr.select(["target", "feature", "log2_fold_change", "p_adj"])
               .rename({"log2_fold_change": "lr", "p_adj": "par"}),
               on=["target", "feature"], how="inner")
         .filter(pl.col("par") < ALPHA_SIG))
    j = j.filter(pl.col("lp").is_not_null() & pl.col("lp").is_not_nan() & (pl.col("lp") != 0)
                 & pl.col("lr").is_not_null() & pl.col("lr").is_not_nan() & (pl.col("lr") != 0))
    j = j.with_columns(tens=pl.col("target").map_elements(to_ens, return_dtype=pl.String))
    j = j.filter(pl.col("feature") != pl.col("tens"))
    corr = (np.sign(j["lp"].to_numpy()) == np.sign(j["lr"].to_numpy()))
    sig = (j["pap"] < ALPHA_SIG).to_numpy()
    return dict(sign_acc_modelsig=float(corr[sig].mean()) if sig.any() else float("nan"),
                n_modelsig=int(sig.sum()),
                n_pred_median=float(np.median(n_pred_per_t)) if n_pred_per_t.size else 0.0,
                n_real_median=float(np.median(n_real_per_t)) if n_real_per_t.size else 0.0)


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

    configs = [(f"{fname}_nocap", fname, None, None) for fname, _ in FUSIONS]
    configs += [(f"{fname}_N{N}_a{a:g}", fname, N, a) for fname, _ in FUSIONS for N in NS for a in RANK_ALPHAS]

    rows = []
    done = set()
    if OUT_CSV.exists():
        rows = pd.read_csv(OUT_CSV).to_dict("records")
        done = {(r["line"], r["config"], int(r["seed"])) for r in rows}
        print(f"resuming: {len(done)} done", flush=True)

    for LINE in LINES:
        if all((LINE, cn, s) in done for cn, _, _, _ in configs for s in SEEDS):
            continue
        REAL = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "hard_cap_sweep"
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
        ntc_bulk = ctrl_X.sum(0)
        ctrl_cpm = ntc_bulk / max(ntc_bulk.sum(), 1.0) * 1e6
        base_gate = ctrl_cpm >= zr.GATE_CPM_MIN
        lfc_bound = zr.ntc_interguide_lfc_bound(ctrl_X, base_gate, np.random.default_rng(rpt.ZRAMP_SEED + 99))

        pairs_df = neighbour_pairs({t: to_ens(t) for t in targets},
                                   [(g, g, i) for i, g in enumerate(genes)], gtf, mode="tss")
        prom = [(t_pos[r["target"]], gene_pos[r["neighbour_ens"]], r["dist"])
                for r in pairs_df.to_dict("records")
                if r["target"] in t_pos and r["neighbour_ens"] in gene_pos]
        print(f"[{LINE}] {len(targets)} targets, bound {lfc_bound:.4f}, promoter cells {len(prom)}", flush=True)

        for fname, fcfg in FUSIONS:
            f_configs = [c for c in configs if c[1] == fname]
            if all((LINE, cn, s) in done for cn, _, _, _ in f_configs for s in SEEDS):
                continue
            D0, D0_raw = build_D_variant(fcfg, targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg)

            for cname, _, N, a in f_configs:
                if all((LINE, cname, s) in done for s in SEEDS):
                    continue
                if N is None:
                    D, D_raw = D0, D0_raw
                else:
                    D, D_raw = hard_cap_top_n(D0, D0_raw, targets, gene_pos, base_gate, ctrl_cpm, a, N)
                n_real_est = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
                zp = zr.ZRampParams()
                D_z, diag = zramp_delta_matrix_fast(D.copy(), targets, gene_pos, ctrl_X, n_real_est, zp,
                                                    rpt.ZRAMP_SEED)
                D_final = np.clip(D_z, -lfc_bound, lfc_bound)
                del D_z
                for ti, gi, dist in prom:
                    D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7
                print(f"  [{LINE}] {cname}: n_hat_mean={diag['n_hat_mean']:.1f} "
                      f"lfc_p99_ratio={diag['lfc_p99_ratio']:.4f}", flush=True)

                for seed in SEEDS:
                    if (LINE, cname, seed) in done:
                        continue
                    pred = render_dual_moment(real, targets, genes, gene_pos, D_final, self_log2fc, seed)
                    pp = WORK / f"pred_{cname}_s{seed}.h5ad"
                    pred.write_h5ad(pp)
                    del pred
                    gc.collect()
                    try:
                        import ctypes
                        ctypes.CDLL("libc.so.6").malloc_trim(0)
                    except Exception:
                        pass
                    run_dir = WORK / f"run_{cname}_s{seed}"
                    beb.run_cli(["run", "-ap", str(pp), "-ar", str(REAL), "-o", str(run_dir),
                                 "--preset", "vcc2026", "--pert-col", "target_gene",
                                 "--control", "non-targeting", "--input-type", "counts", "--write-degenes"])
                    sa = sign_acc_and_npred(run_dir, to_ens)
                    scored = beb.score_against_bundle(f"{cname}_s{seed}", pp, REAL, BUNDLE, WORK)
                    raw = rtb.read_raw_mse(run_dir)
                    raw.update(rpt.read_raw_extra(run_dir))
                    pp.unlink()
                    shutil.rmtree(run_dir, ignore_errors=True)

                    def sv(m):
                        s = scored[scored["metric"] == m]
                        return float(s["from_replicate"].iloc[0]) if len(s) else np.nan

                    row = dict(line=LINE, config=cname, fusion=fname, N=N if N is not None else -1,
                               rank_alpha=a if a is not None else -1.0, seed=seed,
                               avg_score=sv("avg_score"), pds_cosine=sv("pds_cosine"),
                               nmae=sv("de_wilcoxon_lfc_nmae"),
                               fid_raw=raw.get("de_wilcoxon_direction_fidelity_yield_raw_rawagg"),
                               reach_raw=raw.get("de_wilcoxon_direction_reach_raw_rawagg"),
                               jac_raw=raw.get("de_wilcoxon_sig_jaccard_rawagg"),
                               n_hat_mean=diag["n_hat_mean"],
                               **sa)
                    rows.append(row)
                    pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
                    print(f"    [{LINE}] {cname} s{seed}: avg={row['avg_score']:.4f} pds={row['pds_cosine']:.4f} "
                          f"nmae={row['nmae']:.4f} fid={row['fid_raw']:.4f} reach={row['reach_raw']:.4f} "
                          f"jac={row['jac_raw']:.4f} n_pred={row['n_pred_median']:.1f} "
                          f"n_real={row['n_real_median']:.1f}", flush=True)
                del D_final, n_real_est
                if N is not None:
                    del D, D_raw
                gc.collect()
            del D0, D0_raw
            gc.collect()
        del real, ctrl_X
        gc.collect()

    df = pd.DataFrame(rows)
    print("\n=== mean over seeds, Delta vs same-fusion nocap ===", flush=True)
    for LINE in LINES:
        d = df[df.line == LINE]
        if d.empty:
            continue
        print(f"\n[{LINE}]")
        for fname, _ in FUSIONS:
            b = d[(d.config == f"{fname}_nocap")].mean(numeric_only=True)
            if b.isna().all():
                continue
            print(f"  {fname}_nocap: avg={b.avg_score:.4f} pds={b.pds_cosine:.4f} nmae={b.nmae:.4f} "
                  f"fid={b.fid_raw:.4f} reach={b.reach_raw:.4f} jac={b.jac_raw:.4f} "
                  f"n_pred={b.n_pred_median:.1f}")
            for N in NS:
                for a in RANK_ALPHAS:
                    cn = f"{fname}_N{N}_a{a:g}"
                    g = d[d.config == cn].mean(numeric_only=True)
                    if g.isna().all():
                        continue
                    print(f"    {cn:20s} avg{g.avg_score-b.avg_score:+.4f} pds{g.pds_cosine-b.pds_cosine:+.4f} "
                          f"nmae{g.nmae-b.nmae:+.4f} fid{g.fid_raw-b.fid_raw:+.4f} "
                          f"reach{g.reach_raw-b.reach_raw:+.4f} jac{g.jac_raw-b.jac_raw:+.4f} "
                          f"n_pred={g.n_pred_median:.1f}")


if __name__ == "__main__":
    main()
