"""Render-free sign-accuracy judgment for H1 (2026-09-18 user spec).

User's policy-type split: policies that only change how the delta matrix D
is CONSTRUCTED (vote weights, v4 K562-primary, SVD deflation) can be judged
by sign accuracy against the line's own real DE table alone -- no rendering,
no cell-eval2 CLI round trip, no FID/REACH/PDS-against-bundle scoring needed.
(Policies that change how MANY calls are made, e.g. REACH call-budget, or
that change RENDERING itself, e.g. dual-moment IPF, are NOT judgeable this
way -- REACH budget's own harness result showed sign-accuracy climbing while
the real FID/REACH tradeoff was still a net loss, so sign_acc alone would
have given the wrong answer there. Those still need the full harness.)

Mirrors scripts/ridge_sign_accuracy_check.py / scripts/k562_solo_sign_acc.py's
render-free pattern, and scripts/vote_weight_sweep.py's build_D_variant +
zramp + promoter-override pipeline (so D_final here is the SAME final delta
that would have been rendered, just never actually rendered).

H1 has no de.parquet yet (Jurkat/RPE1 got theirs from
build_evaluation_bundle_v2.py) -- computed once here via the same
cell-eval2 vcc2026-preset Wilcoxon (vcc2026.de.recompute.compute_de_vcc2026)
used everywhere else in this repo, then cached to
data/interim/eval_bundle_v2/H1/de.parquet for all future render-free H1
judgments (no need to ever recompute it).

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=4 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/h1_sign_acc_check.py
"""
from __future__ import annotations

import gc
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import zramp_inflation as zr  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
from zramp_fast import zramp_delta_matrix_fast  # noqa: E402
from amplitude_mse_sweep import n_pred_vec  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402
from vote_weight_sweep import build_D_variant  # noqa: E402
from vcc2026.de.recompute import compute_de_vcc2026  # noqa: E402

LINE = "H1"
CONFIGS = ["v1_equal", "v4_k562primary"]
ALPHA = 0.05
WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE
DE_PATH = WORK / "de.parquet"
OUT = REPO / "reports" / "h1_sign_acc_check.md"


def real_signs(de_path: Path, sym2ens: dict) -> dict[str, dict[str, float]]:
    d = pd.read_parquet(de_path)
    sig = d[d["p_adj"] < ALPHA]
    out: dict[str, dict[str, float]] = {}
    for t_sym, g in sig.groupby("target"):
        ens_t = sym2ens.get(t_sym, t_sym)
        out[ens_t] = dict(zip(g["feature"], np.sign(g["log2_fold_change"])))
    return out


def sign_acc(D: np.ndarray, targets: list[str], genes: list[str], truth: dict) -> tuple[float, float, int]:
    gpos = {gn: i for i, gn in enumerate(genes)}
    hit = tot = cov_genes = 0
    n_eval_t = 0
    for i, t in enumerate(targets):
        tr = truth.get(t)
        if not tr:
            continue
        n_eval_t += 1
        row = D[i]
        for gn, s in tr.items():
            j = gpos.get(gn)
            if j is None:
                continue
            tot += 1
            pj = np.sign(row[j])
            if pj == 0:
                continue
            cov_genes += 1
            if pj == s:
                hit += 1
    acc = hit / max(cov_genes, 1)
    coverage = cov_genes / max(tot, 1)
    return acc, coverage, n_eval_t


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    cfg = rpt.parse_cfg("pc:vote:4:20:0:none")
    rpt.SHRINKAGE = 0.6
    sym2ens = load_symbol_to_ensembl_reference()
    gtf = parse_gtf_genes(GTF)

    def to_ens(t):
        return t.split(".")[0] if str(t).startswith("ENSG") else sym2ens.get(t)

    real = ad.read_h5ad(WORK / "real.h5ad")
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    target_ens = [to_ens(t) for t in targets]
    t_pos = {t: i for i, t in enumerate(targets)}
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

    if DE_PATH.exists():
        print(f"[{LINE}] de.parquet already cached, loading...", flush=True)
    else:
        print(f"[{LINE}] computing real Wilcoxon DE (one-time, cached to {DE_PATH})...", flush=True)
        de_df = compute_de_vcc2026(real, groupby="target_gene").to_pandas()
        DE_PATH.parent.mkdir(parents=True, exist_ok=True)
        de_df.to_parquet(DE_PATH)
        del de_df
        gc.collect()

    truth = real_signs(DE_PATH, sym2ens)
    n_truth = sum(1 for t in targets if t in truth)
    print(f"[{LINE}] {n_truth}/{len(targets)} targets have real significant DE genes", flush=True)

    del real
    gc.collect()

    rows = []
    for cname in CONFIGS:
        D, D_raw = build_D_variant(cname, targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg)
        n_real = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
        del D_raw
        gc.collect()
        D_z, _ = zramp_delta_matrix_fast(D.copy(), targets, gene_pos, ctrl_X, n_real, zr.ZRampParams(), rpt.ZRAMP_SEED)
        D_final = np.clip(D_z, -lfc_bound, lfc_bound)
        del D_z, D
        for ti, gi, dist in prom:
            D_final[ti, gi] = -1.4 if dist <= 1000 else -0.7

        acc, coverage, n_eval_t = sign_acc(D_final, targets, genes, truth)
        print(f"  [{LINE}] {cname}: sign_acc={acc:.4f} coverage={coverage:.4f} n_eval_targets={n_eval_t}", flush=True)
        rows.append(dict(line=LINE, config=cname, sign_acc=acc, coverage=coverage, n_eval_targets=n_eval_t))
        del D_final
        gc.collect()

    df = pd.DataFrame(rows)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    lines_out = ["# H1 render-free sign-accuracy check: v1_equal vs v4_k562primary (2026-09-18)\n",
                 "No rendering, no cell-eval2 CLI round trip -- D_final compared directly against H1's own "
                 "real DE table (p_adj<0.05 genes). Valid for delta-construction policies only (see module "
                 "docstring for why this does NOT generalize to REACH call-budget or rendering changes).\n",
                 df.to_csv(index=False)]
    OUT.write_text("\n".join(lines_out))
    print(f"\nwritten {OUT}", flush=True)
    v1 = df[df.config == "v1_equal"].iloc[0]
    v4 = df[df.config == "v4_k562primary"].iloc[0]
    print(f"\nDelta (v4 - v1_equal): sign_acc {v4.sign_acc - v1.sign_acc:+.4f}", flush=True)


if __name__ == "__main__":
    main()
