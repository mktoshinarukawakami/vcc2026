# K562's marginal contribution: 2-source vs 3-source(essential) vs 3-source(GWPS-bulk)

2026-08-29. Harness (Jurkat 184 / RPE-1 185 targets, 3 seeds each), all at the
same operating point: `template_weight=0, conserved_alpha=1.30, shrinkage=1.0,
cons_def=abs_sum_n`, bare backbone (no z-branch/whitening/|r| tiering),
denominator of `abs_sum_n` = number of active sources (2 or 3).

| config | K562 source | official-300-panel coverage | Jurkat PDS | Jurkat NMAE | Jurkat avg | RPE1 PDS | RPE1 NMAE | RPE1 avg |
|---|---|---|---|---|---|---|---|---|
| 2-source | none (HCT116+HEK293T only) | -- | 0.431±0.015 | -0.648±0.011 | 0.043±0.008 | 0.362±0.004 | -0.595±0.006 | -0.001±0.002 |
| 3-source | K562-essential (2,058 genes) | 0/300 | 0.504±0.013 | -0.476±0.010 | 0.074±0.005 | 0.450±0.020 | -0.484±0.016 | 0.015±0.007 |
| 3-source | K562-GWPS-bulk (9,853 genes, mean-reconstructed) | 271/300 | 0.633±0.018 | -0.392±0.007 | 0.118±0.003 | 0.505±0.011 | -0.398±0.011 | 0.041±0.007 |

**K562's marginal contribution is real, large, and consistent across both
lines**, and scales with coverage as expected:

- essential-K562 (harness-only relevant; 0/300 on the real submission panel):
  Jurkat ΔPDS=+0.073, ΔNMAE improves by 0.172, Δavg=+0.031. RPE-1
  ΔPDS=+0.088, ΔNMAE improves by 0.111, Δavg=+0.016.
- GWPS-bulk-K562 (271/300 on the real submission panel, see
  `reports/replogle_gwps_bulk_investigation.md`): Jurkat ΔPDS=+0.202, ΔNMAE
  improves by 0.256, Δavg=+0.075. RPE-1 ΔPDS=+0.143, ΔNMAE improves by 0.197,
  Δavg=+0.042.

Both K562 additions improve PDS AND NMAE AND avg_score simultaneously on
both lines -- not a tradeoff, a straightforward win, and the higher-coverage
GWPS version wins by roughly 2-3x more than the essential version. This is
the clearest evidence yet that pursuing K562 genome-wide data is worthwhile:
even the crude 374MB bulk-file reconstruction (mean-per-cell approximation,
no true count sums, no batch-matched kd_efficiency) captures most of the
expected benefit.

**Caveat**: this is the harness's own proxy panel (~184/185 targets), not
the official 300. The GWPS-bulk row's *coverage* (271/300) is measured on
the real panel and is a reliable number; its *effect size* above is measured
on the harness and should transfer in the same direction but not necessarily
the same magnitude to a real submission -- see
[[vcc2026_local_scoring_caveats]] and `reports/backbone_ladder_and_mechanism.md`'s
scale caveat.
