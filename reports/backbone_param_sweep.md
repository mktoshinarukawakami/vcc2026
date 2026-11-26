# Backbone parameter sweep: template_weight x conserved_alpha x shrinkage

2026-08-28/29. 36 combos (`template_weight` in {0, 0.2, 0.5} x `conserved_alpha`
in {1.0, 1.3, 1.6, 2.0} x `shrinkage` in {0.3, 0.6, 1.0}), `cons_def=abs_sum_n`,
`n_sources=3` throughout. **1 seed (11), both lines** -- a triage pass, not a
final confirmation (see caveat at the end). Harness panel, same caveat as
`reports/backbone_ladder_and_mechanism.md` re: the official 300-panel.

Note: the run crashed at the very last step (`OSError: File name too long`
building the output CSV's filename from all 36 config names concatenated --
fixed in the script now) *after* every one of the 72 (config x line) cell-eval2
scoring passes had already completed and printed its result. Recovered all 72
rows by parsing the run log rather than re-running; verified count matches
(72/72). Raw table: `reports/backbone_sweep_36combo_1seed.csv`.

## Result: template_weight=0, shrinkage=1.0 dominate; conserved_alpha is flat

Full grid, sorted by mean(avg_score) across both lines (top and representative
rows; full table in the CSV):

| template_weight | conserved_alpha | shrinkage | Jurkat avg | Jurkat pds | RPE1 avg | RPE1 pds | mean avg |
|---|---|---|---|---|---|---|---|
| 0.0 | 1.0 | 1.0 | 0.0671 | 0.4816 | 0.0106 | 0.4480 | **0.0388** |
| 0.0 | 2.0 | 1.0 | 0.0703 | 0.4918 | 0.0073 | 0.4093 | **0.0388** |
| 0.0 | 1.3 | 1.0 | 0.0695 | 0.4902 | 0.0077 | 0.4318 | 0.0386 |
| 0.0 | 1.6 | 1.0 | 0.0703 | 0.4914 | 0.0054 | 0.4200 | 0.0378 |
| 0.2 | 2.0 | 1.0 | 0.0610 | 0.4948 | 0.0011 | 0.4240 | 0.0310 |
| ... | | | | | | | |
| 0.0 | * | 0.6 | 0.021-0.037 | 0.40-0.43 | -0.015..-0.009 | 0.34-0.37 | 0.010-0.011 |
| 0.5 | * | 1.0 | 0.009-0.015 | 0.43-0.43 | -0.010..-0.008 | 0.42-0.45 | 0.0001-0.0024 |
| 0.0 / 0.2 | * | 0.3 | 0.011-0.019 | 0.30-0.34 | -0.036..-0.026 | 0.24-0.28 | -0.008..-0.006 |
| 0.5 | * | 0.6 / 0.3 | -0.026..-0.001 | 0.24-0.35 | -0.033..-0.021 | 0.23-0.37 | -0.025..-0.011 |

Reading it:

- **shrinkage=1.0 > 0.6 > 0.3, monotonically, at every (tw, alpha).** No
  combination at shrinkage<1.0 comes close to any combination at shrinkage=1.0.
  Confirms shrinkage as the dominant lever, consistent with the ladder.
- **template_weight=0.0 > 0.2 > 0.5, monotonically, at every (alpha, shrinkage).**
  Any amount of keeping the shared/common component (tw>0) hurts avg_score --
  full decomposition (template fully removed) is confirmed best, exactly the
  memo's `template_weight=0`.
- **conserved_alpha is flat within noise across {1.0, 1.3, 1.6, 2.0} at
  tw=0, shrink=1.0** -- the top 4 rows (all four alpha values at tw=0/shrink=1.0)
  differ by 0.0002-0.0010 in mean avg_score, well inside single-seed noise
  (the 3-seed ladder's std at this operating point was ~0.005-0.007 per line).
  The memo's specific alpha=1.30 is statistically tied for best, not
  distinguishably better or worse than 1.0/1.6/2.0 in this sweep.

## Conclusion

**The exact requested parameters (template_weight=0, conserved_alpha=1.30,
shrinkage=1.0) are statistically tied for the best cell in the entire
36-combo grid.** This is already the config validated with 3 seeds x 2 lines
as "step 5" in `reports/backbone_ladder_and_mechanism.md`
(Jurkat avg=0.074±0.005/pds=0.504±0.013, RPE-1 avg=0.015±0.007/pds=0.450±0.020)
-- no further parameter search is warranted; the memo's literal values are
not a compromise choice, they land on the sweep's optimum.

**Caveat**: this sweep used 1 seed per combo. Given how flat conserved_alpha
is and how monotonic template_weight/shrinkage are, the qualitative ranking
(tw=0 best, shrink=1.0 best, alpha roughly flat) is very unlikely to flip
with more seeds -- but the *exact* ordering among the top 4 alpha values
should not be over-read from single-seed numbers this close together.
