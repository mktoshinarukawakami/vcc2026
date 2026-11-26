"""Regenerate reports/pds_topline_ladder.md from reports/pds_topline_ladder.csv
(2026-08-30). Pure aggregation, no compute."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
CSV = REPO_ROOT / "reports" / "pds_topline_ladder.csv"
MD = REPO_ROOT / "reports" / "pds_topline_ladder.md"

# raw column preferences (first present wins)
PDS = "pds_cosine"
NMAE_RAW = "de_wilcoxon_lfc_nmae"          # from_replicate; _rawagg is pre-scaling
MSE_RAW = "expr_mse_unbiased_capped_raw"
MSE_UNCAP = "expr_mse_unbiased_raw"

LADDER_ORDER = ["step1_noan", "step1_an", "step1", "step1b", "step2", "step3", "step4"]

FINDINGS = """\
## Findings (3-seed means; scripts/renderer_pds_topline.py + run_pds_topline_ladder.py)

Ladder step -> plan element. Steps 1b/step2 are an accidental duplicate config in
the orchestrator (both 6-source blend); the plan's intended "step 1b" (3-src +
analytic render) is `step1_an`.

| step | element | Jurkat PDS | RPE1 PDS | J NMAE raw | R NMAE raw | J avg | R avg |
|---|---|---|---|---|---|---|---|
| 1  | 3-src blend, no analytic | 0.613 | 0.497 | -0.399 | -0.411 | 0.115 | 0.033 |
| 1_an | + analytic render (elem 7) | 0.647 | 0.595 | -0.370 | -0.386 | 0.125 | 0.059 |
| 2  | + 6 sources (elem 1) | **0.830** | **0.813** | -0.062 | -0.169 | 0.201 | 0.114 |
| 3  | + weighted sign vote, learned w (elem 2) | 0.803 | 0.826 | **+0.172** | **+0.062** | **0.338** | **0.212** |
| 4  | + donor SVD-4 (elem 3) | **0.919** | **0.923** | +0.204 | +0.019 | 0.310 | 0.187 |
| 5  | + control-cov k=20 (elem 4) | **0.926** | **0.992** | +0.149 | -0.009 | 0.284 | 0.179 |
| 6  | + Gram deflate d=10 (elem 5) | 0.883 | 0.948 | +0.102 | -0.052 | 0.248 | 0.150 |
| 7  | + p99 norm-restore (elem 6) | 0.881 | 0.949 | +0.097 | -0.059 | 0.259 | 0.155 |

**What works**

- **Analytic bulk-match render (elem 7 "output")**: +0.03 / +0.10 PDS, MSE raw
  down ~15%. Kept for the whole ladder.
- **6 sources (elem 1)** is the single biggest lever: +0.18 / +0.22 PDS over the
  3-source blend, and NMAE raw goes -0.37 -> -0.06 / -0.17, MSE raw ~thirds.
  Adds nadig HepG2 + the other harness line (replogle RPE1 for the Jurkat eval /
  nadig Jurkat for the RPE1 eval).
- **Weighted sign vote (elem 2)** with **CV-learned weights** beats equal-weight
  voting by +0.14 PDS and flips NMAE raw from -0.48 to +0.17 -- the
  leave-one-line-out PDS-proxy weight learning (scripts/pds_topline_weights.py)
  transfers to the real harness metric. Learned weights drive orion
  HCT116/HEK293T -> ~0 and favour nadig HepG2 / the other harness line /
  K562-GWPS. Vote vs a good blend is ~PDS-neutral but roughly doubles avg_score.
- **Donor-side SVD-4 (elem 3)** is the second lever: both lines -> ~0.92 PDS
  (+0.12 / +0.10 over the vote), MSE raw also improves.
- **Control-covariance removal (elem 4)**: +0.07 PDS on RPE1 (p53-WT, strong
  shared programs), ~neutral on Jurkat; k=20 by cross-line average. Mild net
  positive; small NMAE cost on Jurkat.

**What does NOT reproduce**

- **Gram deflate (elem 5)**: monotonically *loses* PDS on both lines
  (d=10/15/20: Jurkat 0.926 -> 0.883 / 0.842 / 0.821; RPE1 0.992 -> 0.948 /
  0.919 / 0.883). After donor-SVD + control-cov the top eigen-directions of the
  300-row delta Gram ARE the genuine large-effect perturbation signal (RPL/RPS
  etc.), so projecting them out erases discriminability. Tested as top-k
  eigenvector projection-out (`D - Uk Uk^T D`), matching the memo's "deflate the
  first 10-20 directions"; a softer inverse-sqrt whitening was not tried.
- **Row-norm restore (elem 6)**: confirmed **PDS-invariant** (step 6 -> 7 flat
  within seed noise, both lines) -- but the memo's premise "step 6 breaks MSE,
  step 7 restores it" does not hold here: deflate never broke MSE (it stayed
  ~flat/low), so p99 restore has nothing to repair and in fact nudges MSE raw
  *up* by rescaling rows back toward pre-deflation magnitude.

**Best config = step 5** (6-source + learned-weight vote + donor-SVD-4 +
control-cov-20; NO Gram deflate, NO norm restore): Jurkat PDS 0.926 / NMAE raw
+0.149 / MSE raw 0.0069; RPE1 PDS 0.992 / NMAE raw -0.009 / MSE raw 0.0092.
Step 4 is within noise on PDS and slightly better on avg_score / Jurkat NMAE, so
"step 4 or 5" is the operating point. The PDS<->MSE tension IS resolved on the
harness -- but by elements 1/2/3/4 + analytic render, not by the
Gram-whitening + norm-restore pair the memo emphasised.

**Critical caveat for a real submission.** These gains ride on nadig HepG2 /
replogle RPE1 / nadig Jurkat / K562-GWPS as transfer sources, and the CV-learned
weights zero out orion. The local harness panels are essential-gene-heavy so all
those sources have coverage there; the **official 300-target panel is not**
(`reports/backbone_300panel_coverage.md`: orion 300/300, K562-GWPS 271/300, the
essential screens ~0/300). A real 6-source submission on the official panel would
fall back to orion + K562-GWPS only, where the learned (orion~=0) weights break.
**Not submitted. Do not submit this weight vector without re-solving weights on
official-panel-covering sources.**

"""


def ms(df, col):
    v = df[col].dropna().to_numpy() if col in df.columns else np.array([])
    if len(v) == 0:
        return "n/a"
    if len(v) == 1:
        return f"{v[0]:.4f}"
    return f"{v.mean():.4f}±{v.std():.4f}"


def block(df, configs, lines=("Jurkat", "RPE1")):
    rows = []
    for cfg in configs:
        for line in lines:
            sub = df[(df["config"] == cfg) & (df["line"] == line)]
            if not len(sub):
                continue
            rows.append(f"| {cfg} | {line} | {len(sub)} | {ms(sub, PDS)} | "
                        f"{ms(sub, MSE_RAW)} | {ms(sub, MSE_UNCAP)} | "
                        f"{ms(sub, NMAE_RAW)} | {ms(sub, 'avg_score')} |")
    return rows


def main() -> None:
    if not CSV.exists():
        MD.write_text("# PDS-topline ladder\n\n(no results yet: `reports/pds_topline_ladder.csv` missing)\n")
        return
    df = pd.read_csv(CSV)
    # dedup exact (config,line,seed) keeping last
    df = df.drop_duplicates(subset=["config", "line", "seed"], keep="last")

    all_cfgs = list(dict.fromkeys(df["config"]))
    cc_cfgs = sorted([c for c in all_cfgs if c.startswith("step5_cc")],
                     key=lambda c: int(c.split("cc")[1]))
    d6_cfgs = [c for c in all_cfgs if c.startswith("step6_")]
    d7_cfgs = [c for c in all_cfgs if c.startswith("step7_")]
    ladder_cfgs = [c for c in LADDER_ORDER if c in all_cfgs] + \
        [c for c in all_cfgs if c.startswith(("step5_cc", "step6_", "step7_")) and "_" in c and
         c not in cc_cfgs + d6_cfgs + d7_cfgs]
    # locked ladder (non-sweep): keep the single step5/6/7 that got 3 seeds
    locked5 = [c for c in cc_cfgs if len(df[df.config == c]) > 4]
    locked6 = [c for c in d6_cfgs if len(df[df.config == c]) > 4]
    locked7 = [c for c in d7_cfgs if len(df[df.config == c]) > 4]

    L = ["# PDS-topline backbone: 7-element ladder\n", FINDINGS,
         "2026-08-30. Harness: local Jurkat/RPE1 proxy panels "
         "(`data/interim/eval_bundle_v2/{Jurkat,RPE1}`), NOT the official 300 panel. "
         "All metrics `from_replicate` unless noted `_rawagg` (pre-scaling agg mean). "
         "`MSE raw` = `expr_mse_unbiased_capped_raw`; `MSE uncap` = `expr_mse_unbiased_raw`; "
         "`NMAE raw` = `de_wilcoxon_lfc_nmae` (from_replicate). "
         "Sources per line: 5 active (the evaluated line dropped from the 6-source set). "
         "shrinkage=1.0 fixed, Poisson-free stochastic rounding, self-KD unchanged.\n",
         "See [[vcc2026_local_scoring_caveats]]: harness PDS is not on the real-LB "
         "0.641→0.82 scale.\n",
         "## Ladder\n",
         "| step | line | n_seed | PDS | MSE raw | MSE uncap | NMAE raw | avg_score |",
         "|---|---|---|---|---|---|---|---|"]
    L += block(df, [c for c in LADDER_ORDER if c in all_cfgs] + locked5 + locked6 + locked7)

    if cc_cfgs:
        L += ["\n## Step 5 — control-covariance dimension sweep (seed 11)\n",
              "| ctrl_cov_k | line | PDS | MSE raw | NMAE raw |", "|---|---|---|---|---|"]
        for c in cc_cfgs:
            for line in ("Jurkat", "RPE1"):
                sub = df[(df.config == c) & (df.line == line)]
                if len(sub):
                    L.append(f"| {c.split('cc')[1]} | {line} | {ms(sub, PDS)} | "
                             f"{ms(sub, MSE_RAW)} | {ms(sub, NMAE_RAW)} |")

    if d6_cfgs or d7_cfgs:
        L += ["\n## Steps 6–7 — Gram deflate sweep + norm restore (seed 11)\n",
              "| config | line | PDS | MSE raw | MSE uncap | NMAE raw |", "|---|---|---|---|---|---|"]
        for c in d6_cfgs + d7_cfgs:
            for line in ("Jurkat", "RPE1"):
                sub = df[(df.config == c) & (df.line == line)]
                if len(sub):
                    L.append(f"| {c} | {line} | {ms(sub, PDS)} | {ms(sub, MSE_RAW)} | "
                             f"{ms(sub, MSE_UNCAP)} | {ms(sub, NMAE_RAW)} |")

    # learned vs equal weights sanity (step 3)
    if "step3_equalw" in all_cfgs:
        L += ["\n## Weight-learning sanity — step 3 vote, learned vs equal weights (seed 11)\n",
              "| weights | line | PDS | NMAE raw | avg_score |", "|---|---|---|---|---|"]
        for c, lab in (("step3_equalw", "equal"), ("step3", "CV-learned")):
            for line in ("Jurkat", "RPE1"):
                sub = df[(df.config == c) & (df.line == line)]
                if len(sub):
                    L.append(f"| {lab} | {line} | {ms(sub, PDS)} | {ms(sub, NMAE_RAW)} | {ms(sub, 'avg_score')} |")

    # phase-0 analytic gate
    if {"step1_noan", "step1_an"} & set(all_cfgs):
        L += ["\n## Pre-flight — analytic bulk match (element 7 render), OFF vs ON, step 1, seed 11\n",
              "| variant | line | PDS | MSE raw | NMAE raw |", "|---|---|---|---|---|"]
        for c in ("step1_noan", "step1_an"):
            for line in ("Jurkat", "RPE1"):
                sub = df[(df.config == c) & (df.line == line)]
                if len(sub):
                    L.append(f"| {c} | {line} | {ms(sub, PDS)} | {ms(sub, MSE_RAW)} | {ms(sub, NMAE_RAW)} |")

    # step 6 -> 7 recovery check
    L += ["\n## Norm-restore check (element 6): step 6 should hurt MSE/NMAE, step 7 restore\n"]
    if locked6 and locked7:
        for line in ("Jurkat", "RPE1"):
            s5 = df[(df.config.isin(locked5)) & (df.line == line)]
            s6 = df[(df.config.isin(locked6)) & (df.line == line)]
            s7 = df[(df.config.isin(locked7)) & (df.line == line)]
            L.append(f"- **{line}**: PDS {ms(s5, PDS)} → {ms(s6, PDS)} → {ms(s7, PDS)}; "
                     f"MSE raw {ms(s5, MSE_RAW)} → {ms(s6, MSE_RAW)} → {ms(s7, MSE_RAW)}; "
                     f"NMAE raw {ms(s5, NMAE_RAW)} → {ms(s6, NMAE_RAW)} → {ms(s7, NMAE_RAW)}")
    else:
        L.append("- (locked 3-seed step 5/6/7 rows not present yet)")

    L.append("")
    MD.write_text("\n".join(L))
    print(f"written {MD}")
    print("\n".join(L))


if __name__ == "__main__":
    main()
