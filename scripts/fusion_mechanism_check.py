"""Render-free A/B: sign-vote (combine_vote) vs coverage-weighted average
(combine_weighted_mean, ported from kaipengm2's fuse_source_centered) --
2026-09-18 user spec.

reports/kaipengm2_repo_review.md item 3: LB #82 (0.1546) fuses sources with a
coverage-weighted AVERAGE, not our discrete sign vote (0.1310 self-best) --
"the largest not-yet-attempted policy," changes the core of the fusion step.
This is a delta-CONSTRUCTION policy (only how sources combine into D changes,
nothing about call count or rendering), so per the user's policy-type split
(reports/h1_harness_validation.md) it's judgeable by render-free sign
accuracy against each line's own real DE table -- no rendering, no
cell-eval2 CLI, no OOM risk (all 3 lines' de.parquet are already cached).

Two matched-weight A/Bs per line, isolating ONLY the fusion mechanism:
  v1_equal            (combine_vote,          w=1:1:1) vs
  v9_weightedmean     (combine_weighted_mean, w=1:1:1)
  v5_k562w3           (combine_vote,          w=1:1:3, current production)  vs
  v10_weightedmean_w312 (combine_weighted_mean, w=1:1:3)

CLI: uv run --no-sync python scripts/fusion_mechanism_check.py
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
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402
from vote_weight_sweep import build_D_variant  # noqa: E402

LINES = ["Jurkat", "RPE1", "H1"]
PAIRS = [("v1_equal", "v9_weightedmean"), ("v5_k562w3", "v10_weightedmean_w312")]
ALPHA = 0.05
OUT = REPO / "reports" / "fusion_mechanism_check.md"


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

    all_configs = sorted({c for pair in PAIRS for c in pair})
    rows = []
    for LINE in LINES:
        real_path = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        de_path = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "de.parquet"
        real = ad.read_h5ad(real_path)
        genes = list(real.var_names)
        gene_pos = {g: i for i, g in enumerate(genes)}
        targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
        target_ens = [to_ens(t) for t in targets]
        t_pos = {t: i for i, t in enumerate(targets)}
        ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
        ctrl_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                            dtype=np.float64)
        del real
        gc.collect()
        base_gate = (ctrl_X.sum(0) / max(ctrl_X.sum(), 1.0) * 1e6) >= zr.GATE_CPM_MIN
        lfc_bound = zr.ntc_interguide_lfc_bound(ctrl_X, base_gate, np.random.default_rng(rpt.ZRAMP_SEED + 99))

        pairs_df = neighbour_pairs({t: to_ens(t) for t in targets},
                                   [(g, g, i) for i, g in enumerate(genes)], gtf, mode="tss")
        prom = [(t_pos[r["target"]], gene_pos[r["neighbour_ens"]], r["dist"])
                for r in pairs_df.to_dict("records")
                if r["target"] in t_pos and r["neighbour_ens"] in gene_pos]

        truth = real_signs(de_path, sym2ens)
        n_truth = sum(1 for t in targets if t in truth)
        print(f"[{LINE}] {len(targets)} targets, {n_truth} with real sig DE, bound {lfc_bound:.4f}", flush=True)

        for cname in all_configs:
            D, _ = build_D_variant(cname, targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg)
            D_clip = np.clip(D, -lfc_bound, lfc_bound)
            for ti, gi, dist in prom:
                D_clip[ti, gi] = -1.4 if dist <= 1000 else -0.7
            acc, coverage, n_eval_t = sign_acc(D_clip, targets, genes, truth)
            print(f"  [{LINE}] {cname}: sign_acc={acc:.4f} coverage={coverage:.4f} n_eval_targets={n_eval_t}",
                  flush=True)
            rows.append(dict(line=LINE, config=cname, sign_acc=acc, coverage=coverage, n_eval_targets=n_eval_t))
            del D, D_clip
            gc.collect()

    df = pd.DataFrame(rows)
    lines_out = ["# Fusion mechanism check: sign-vote vs coverage-weighted average (2026-09-18)\n",
                 "Render-free, all 3 lines. kaipengm2 LB #82 fuses sources with a coverage-weighted "
                 "AVERAGE (`fuse_source_centered`) instead of our sign-vote (`combine_vote`). "
                 "v9/v10 = combine_weighted_mean at matched weights vs v1/v5's combine_vote.\n",
                 df.to_csv(index=False), ""]
    for a, b in PAIRS:
        lines_out.append(f"\n## {a} (vote) vs {b} (weighted mean)\n")
        for LINE in LINES:
            ra = df[(df.line == LINE) & (df.config == a)]
            rb = df[(df.line == LINE) & (df.config == b)]
            if ra.empty or rb.empty:
                continue
            d = rb.iloc[0].sign_acc - ra.iloc[0].sign_acc
            lines_out.append(f"- {LINE}: {a}={ra.iloc[0].sign_acc:.4f} -> {b}={rb.iloc[0].sign_acc:.4f} "
                              f"(delta {d:+.4f})")
    OUT.write_text("\n".join(lines_out) + "\n")
    print(f"\nwritten {OUT}", flush=True)


if __name__ == "__main__":
    main()
