# Shrinkage sweep: PDS / MSE raw / NMAE raw / avg_score (3-source, K562=GWPS-bulk)

2026-08-29. 3 seeds x 2 lines, `template_weight=0, conserved_alpha=1.30,
n_sources=3 (K562=GWPS-bulk), cons_def=abs_sum_n`, shrinkage swept over
{1.0, 0.7, 0.5, 0.3, 0.2, 0.1}. `expr_mse_unbiased_capped_norm_raw` is the
pre-clamp ratio-of-sums value read directly from cell-eval2's `agg_results.csv`
before our own cleanup deleted it (previously silently discarded all
session -- see note at the end). Per cell-eval2's own doc comments
(`catalog.py`): on this metric's native scale, **0 = perfect, 1.0 =
"predicting the control" (no-skill), and it is allowed to exceed 1** for a
submission worse than doing nothing.

| shrinkage | Jurkat PDS | Jurkat MSE raw | Jurkat NMAE | Jurkat avg | RPE-1 PDS | RPE-1 MSE raw | RPE-1 NMAE | RPE-1 avg |
|---|---|---|---|---|---|---|---|---|
| 1.0 | 0.633 | 4.700 | -0.392 | 0.118 | 0.505 | 2.559 | -0.398 | 0.041 |
| 0.7 | 0.588 | 3.570 | -0.336 | 0.100 | 0.444 | 2.077 | -0.356 | 0.022 |
| 0.5 | 0.541 | 2.736 | -0.296 | 0.085 | 0.388 | 1.690 | -0.317 | 0.005 |
| 0.3 | 0.465 | 1.851 | -0.240 | 0.066 | 0.301 | 1.311 | -0.271 | -0.020 |
| 0.2 | 0.391 | 1.455 | -0.213 | 0.048 | 0.236 | 1.167 | -0.252 | -0.040 |
| 0.1 | 0.261 | 1.171 | -0.197 | 0.008 | 0.139 | 1.073 | -0.243 | -0.084 |

(std across seeds omitted for space -- PDS std ~0.02, MSE std ~0.003-0.01,
NMAE std ~0.005-0.012, avg std ~0.003-0.009, all tight relative to the
between-shrinkage differences.)

## Answering the three questions

**1. Is PDS scale-invariant?** No -- confirmed, matching your prior
noise-ratio experience. It falls monotonically and substantially with
shrinkage on both lines (Jurkat 0.633->0.261, RPE-1 0.505->0.139 across the
full sweep). Cosine similarity is scale-invariant for a pure signal, but the
renderer adds signal to a fixed noise floor (stochastic rounding, self-target
injection) that does NOT shrink with the downstream delta -- so shrinking the
delta lowers the effective SNR and rotates the vector's direction, not just
its magnitude. This breaks the "PDS is free" assumption the whole shrinkage
strategy rests on.

**2. Is there a shrinkage where MSE raw drops below 1.0?** **No, not within
the tested range (down to 0.1).** MSE raw falls monotonically as shrinkage
decreases but is still 1.171 (Jurkat) / 1.073 (RPE-1) at shrinkage=0.1 --
both still above 1.0, i.e. **our downstream delta signal is worse than
literally predicting the control, at every magnitude tested, on both
lines.** The decay is slowing (0.3->0.2 Jurkat: -0.396; 0.2->0.1: -0.284) but
has not visibly floored yet either -- it's plausible crossing 1.0 needs
shrinkage below 0.1, but that's extrapolation past what was measured, not a
result.

**3. Which shrinkage maximizes avg_score?** On the harness, avg_score is
**monotonically increasing with shrinkage on both lines** -- shrinkage=1.0
"wins" by this measure. **This is likely a false answer, not a real one --
important caveat below.**

## Why avg_score's answer here should not be trusted

`expr_mse_unbiased_capped_norm` is clamped to [0,1] before it contributes to
avg_score, and since its raw value is **above 1.0 at every single shrinkage
value we tested**, its contribution to avg_score is pinned at the same
floored value across the ENTIRE sweep -- it never resolves any difference
between shrinkage=1.0 and shrinkage=0.1 on this metric. So avg_score's
shrinkage-dependence here is being driven entirely by PDS/NMAE/fidelity/
jaccard, with MSE contributing nothing to differentiate them, on either line.
**The harness's "shrinkage=1.0 is best" signal is an artifact of MSE never
resolving in this range, not genuine evidence that full shrinkage is right
for the real leaderboard**, whose real MSE=22.204 (vs top performers'
0.827-0.918) is exactly the problem this sweep was meant to fix. This is
consistent with the known "`score --scale` != real leaderboard Overall"
caveat (see [[vcc2026_local_scoring_caveats]]) -- another instance of the
harness/production gap, this time specific to the MSE axis.

## What this means for "find the optimum and submit"

I can't respond to that instruction the way it was asked: **the harness did
not find a shrinkage where MSE raw crosses below 1.0, and its avg_score
signal is not trustworthy for choosing among the values tested** (it says
"more shrinkage is always better," which we already know is wrong on the
metric this sweep was specifically about). Concretely:

- Interpolating the competitor memo's SUB_UNSHRINK=0.60 between our 0.5 and
  0.7 points: PDS ~0.57 (Jurkat) / ~0.42 (RPE-1), MSE raw ~3.1 (Jurkat) /
  ~1.9 (RPE-1) -- still well above 1.0 on the harness. If the real
  leaderboard's MSE scale behaves similarly, 0.60 alone would likely not be
  enough to fix MSE, though it would still reduce the raw magnitude
  substantially from 22.204.
- I do not have a harness-verified shrinkage value where MSE raw is good AND
  avg_score is trustworthy. Picking one now (0.6, or anything else) would be
  a guess dressed up as a finding.

Options, none of which I should pick unilaterally: (a) submit a real
leaderboard probe at a specific shrinkage (0.6, matching the competitor
hint, or something lower) purely to get a REAL MSE data point, since the
harness can't resolve this; (b) investigate why the delta consistently makes
raw expression reconstruction worse than no-op even at very low magnitude
(possibly not a shrinkage problem at all -- e.g. compositional/total-restore
renormalization spreading error across genes, or the control-cell-reuse
degeneracy `cell_eval2`'s own code comments warn about, both independent of
shrinkage); (c) extend the sweep below 0.1 to see if/where MSE actually
crosses 1.0 on the harness, accepting more compute time.

## Process note: this data was being thrown away all session until now

`agg_results.csv` (written by cell-eval2's `run` step, before the final
`score` step floors/clamps to the officially-scored [0,1] range) has the raw
pre-clamp values for `expr_mse_unbiased`, `expr_mse_unbiased_capped`, and
`expr_mse_unbiased_capped_norm`. Every harness run this session deleted this
file (via our own disk-hygiene auto-cleanup) right after extracting only the
final scored/clamped metrics -- so `expr_mse_unbiased_capped_norm` read
0.0000 in literally every prior config's report this session, which we
(wrongly, until now) read as "MSE is fine," when it actually meant "MSE is
floored at its worst end and cell-eval2 can't tell us anything more without
the raw ratio." Fixed in `scripts/renderer_transfer_backbone.py`'s
`read_raw_mse()`, now called before the per-seed `run_sXX/` cleanup in both
`renderer_transfer_backbone.py` and `renderer_transfer_backbone_gwps.py`.
