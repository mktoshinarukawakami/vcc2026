"""Lightweight pre-build diagnostic for the target-expression gain (2026-10-10 user spec, item 3).

Candidate rule under test (one test level, alpha = 0.5): multiply target p's pb delta row in context c
by g[p,c] = (CPM[p,c] / ref[p])^alpha, clipped to [0.33, 3]. Parent = とき315号's pb rows
(v11_D_pb_{ctx}_nb50.npy). No rendering here: the production candidate matches post-render B to the
parent per context (render 1 -> measure -> render 2); this script only shows what the weights do to
the input rows, with an input-energy normalisation as a proxy for that scalar.

Reports per context and per reference choice:
  - CPM definition and zero / very-low handling (pseudobulk CPM = target counts summed over all control
    cells / all counts x 1e6; also mean per-cell CPM and detection rate for comparison)
  - effective multiplier after renormalisation: distribution, targets at the clip bounds
  - energy concentration: share of total sum ||d_p||^2 in the top 10 / top 30 targets, parent vs candidate
  - energy share of targets with CPM < 5, parent vs candidate
References compared:
  geo   ref[p] = geometric mean of CPM[p,c] over the panel's contexts (needs all contexts together)
  med   ref = median CPM over the panel's targets within the same context (each context on its own)

CLI: .venv-ce/bin/python3 scripts/expr_gain_diag.py
"""
from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
CONTROLS = REPO / "data" / "external" / "vcc_2026_controls"
INTERIM = REPO / "data" / "interim"
OUT = REPO / "reports" / "expr_gain_diag.md"
ALPHA, LO, HI = 0.5, 0.33, 3.0
CPM_FLOOR = 0.5  # floor before ratios/logs; CPM 0 would otherwise give w=0 (geo) or log(0)


def control_stats(ctx, genes, perts):
    X = ad.read_h5ad(CONTROLS / f"context_{ctx}.h5ad").X.tocsr()
    gpos = {g: i for i, g in enumerate(genes)}
    idx = np.array([gpos.get(p, -1) for p in perts])
    tot = np.asarray(X.sum(axis=1)).ravel().astype(np.float64)
    colsum = np.asarray(X.sum(axis=0)).ravel().astype(np.float64)
    pb_cpm = colsum / colsum.sum() * 1e6
    sub = X[:, idx[idx >= 0]].toarray().astype(np.float64)
    pc_cpm = (sub / tot[:, None] * 1e6).mean(axis=0)
    det = (sub > 0).mean(axis=0)
    out = pd.DataFrame(index=perts, columns=["pb_cpm", "mean_cell_cpm", "detect_rate"], dtype=float)
    ok = [p for p, i in zip(perts, idx) if i >= 0]
    out.loc[ok, "pb_cpm"] = pb_cpm[idx[idx >= 0]]
    out.loc[ok, "mean_cell_cpm"] = pc_cpm
    out.loc[ok, "detect_rate"] = det
    return out, X.shape[0]


def energy_stats(norms, cpm):
    e = norms ** 2
    tot = e.sum()
    srt = np.sort(e)[::-1]
    return dict(top10=srt[:10].sum() / tot, top30=srt[:30].sum() / tot,
                low5=e[cpm < 5].sum() / tot, low20=e[cpm < 20].sum() / tot)


def main():
    genes = pd.read_csv(CONTROLS / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS / "pert_counts.csv")["target_gene"].tolist()
    stats, ncell = {}, {}
    for c in "ABC":
        stats[c], ncell[c] = control_stats(c, genes, perts)
    cpm = pd.DataFrame({c: stats[c]["pb_cpm"].astype(float) for c in "ABC"})
    missing = cpm.isna().any(axis=1)
    lines = ["# Target-expression gain: pre-build diagnostic (alpha=0.5, clip [0.33, 3])\n",
             "Parent pb rows: とき315号's `v11_D_pb_{ctx}_nb50.npy`. Nothing rendered here.\n",
             "## 1. CPM definition and low/zero expression\n",
             "- CPM = target's counts summed over all control cells of the context / all counts of those "
             "cells x 1e6 (pseudobulk CPM; same as reports/target_expr_survey.csv).",
             f"- Control cells: " + ", ".join(f"{c} {ncell[c]}" for c in "ABC") + ".",
             f"- Targets absent from the gene axis: {int(missing.sum())}.",
             f"- Floor: CPM is floored at {CPM_FLOOR} before any ratio (a CPM of 0 would give weight 0 under the "
             "geometric-mean rule and an undefined log). Effect of the floor is listed below.\n",
             "| context | CPM=0 | <0.5 | <1 | <5 | <20 | median CPM | min CPM | detect-rate median | "
             "corr(pb CPM, mean per-cell CPM) |", "|---|---|---|---|---|---|---|---|---|---|"]
    for c in "ABC":
        x = cpm[c]
        corr = np.corrcoef(np.log1p(stats[c]["pb_cpm"].astype(float)), np.log1p(stats[c]["mean_cell_cpm"].astype(float)))[0, 1]
        lines.append(f"| {c} | {(x == 0).sum()} | {(x < 0.5).sum()} | {(x < 1).sum()} | {(x < 5).sum()} | "
                     f"{(x < 20).sum()} | {x.median():.1f} | {x.min():.3f} | "
                     f"{stats[c]['detect_rate'].astype(float).median():.3f} | {corr:.4f} |")
    low = cpm[(cpm < 1).any(axis=1)]
    if len(low):
        lines.append("\nTargets with CPM < 1 in some context:\n")
        lines.append("| target | A | B | C |\n|---|---|---|---|")
        for t, r in low.iterrows():
            lines.append(f"| {t} | {r['A']:.3f} | {r['B']:.3f} | {r['C']:.3f} |")

    cf = cpm.clip(lower=CPM_FLOOR)
    refs = {"geo": np.exp(np.log(cf).mean(axis=1)),
            "med": None}
    for refname in ("geo", "med"):
        lines.append(f"\n## 2-4. reference = {refname} "
                     + ("(geometric mean of the target's CPM across A/B/C)" if refname == "geo"
                        else "(median target CPM within the same context)") + "\n")
        lines.append("| context | w_raw p1 / p10 / p50 / p90 / p99 | at lower clip | at upper clip | "
                     "effective multiplier after renorm p1 / p10 / p50 / p90 / p99 (min-max) | "
                     "top10 energy parent -> cand | top30 parent -> cand | CPM<5 energy parent -> cand | "
                     "CPM<20 energy parent -> cand | Spearman(parent norm, cand norm) |")
        lines.append("|---|---|---|---|---|---|---|---|---|---|")
        for c in "ABC":
            D = np.load(INTERIM / f"v11_D_pb_{c}_nb50.npy")
            n = np.linalg.norm(D, axis=1)
            ref = refs["geo"] if refname == "geo" else pd.Series(cf[c].median(), index=cf.index)
            w_raw = (cf[c] / ref).pow(ALPHA).to_numpy()
            w = np.clip(w_raw, LO, HI)
            s = np.sqrt((n ** 2).sum() / ((w * n) ** 2).sum())
            eff = w * s
            n2 = eff * n
            ep, ec = energy_stats(n, cpm[c].to_numpy()), energy_stats(n2, cpm[c].to_numpy())
            q = lambda a: " / ".join(f"{v:.2f}" for v in np.percentile(a, [1, 10, 50, 90, 99]))
            rho = pd.Series(n).rank().corr(pd.Series(n2).rank())
            lines.append(f"| {c} | {q(w_raw)} | {(w_raw < LO).sum()} | {(w_raw > HI).sum()} | {q(eff)} "
                         f"({eff.min():.2f}-{eff.max():.2f}) | {ep['top10']:.3f} -> {ec['top10']:.3f} | "
                         f"{ep['top30']:.3f} -> {ec['top30']:.3f} | {ep['low5']:.4f} -> {ec['low5']:.4f} | "
                         f"{ep['low20']:.3f} -> {ec['low20']:.3f} | {rho:.3f} |")
            if refname == "geo":
                hit = cpm.index[(w_raw < LO) | (w_raw > HI)].tolist()
                if hit:
                    lines.append(f"| {c} clip-hit targets | " + ", ".join(hit[:20]) + (" ..." if len(hit) > 20 else "")
                                 + " | | | | | | | | |")

    lines += ["\n## 5. Rule for a different set of contexts (e.g. D/E/F in the final panel)\n",
              "- **geo**: ref[p] = geometric mean of CPM[p,c] over *the contexts of that panel* (D/E/F), each "
              "context's own control cells, floor 0.5 CPM, same alpha and clip. Consequence: a target's weight in "
              "context D depends on its expression in E and F too, so the rule needs every context's controls "
              "before any context can be rendered, and it needs the same target in all contexts (a target present "
              "in only some contexts has no defined reference -> weight 1 by rule).",
              "- **med**: ref = median CPM of the panel's targets in the same context only. Each context stands "
              "alone (no cross-context dependency; a target in one context only is handled the same way), but it "
              "also changes the between-target ordering inside a context, not only the per-target A/B/C split.",
              "- Either way the post-render B is matched to the parent per context (1% tolerance), so the rule "
              "redistributes amplitude; it does not change the context's total B."]
    OUT.write_text("\n".join(lines) + "\n")
    print(OUT.read_text())


if __name__ == "__main__":
    main()
