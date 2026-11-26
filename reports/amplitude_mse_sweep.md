# Amplitude sweep on clip1.0 (2026-09-05/06) -- MSE-focused, per explicit user instruction

Context: an external leaderboard-structure memo claimed top-10 teams cluster at
MSE raw 0.730-0.855 (scaled 0.140-0.271) while our production submissions
clamp this metric to 0 -- a ~0.20 gap, 4x the ~0.05 gap on FID (leader -0.060
raw 0.494, everyone else ~0). The memo also claimed one specific operating
point ("alpha_in 0.5, SCALE 1/3") scored MSE positive (0.1254) AND the highest
PDS (0.6898) for them, i.e. post-clip, lowering amplitude might no longer cost
PDS the way pre-clip amplitude sweeps did in this session's own history
(memory: vcc2026_backbone_mechanism_confirmed.md).

## Method

Reused `renderer_pds_topline.py`'s exact pipeline -- the same one used to
validate clip1.0 pre-submission (`lfc_clip_mechanism_check.py`) -- with the
harness-equivalent of the current self-best config:
`PDS_TOPLINE_SOURCE3=1 PDS_TOPLINE_WEIGHTS=equal PDS_TOPLINE_ZRAMP=1`, combine
`vote`, donor_svd=4, ctrl_cov=20, no gram deflate. Swept amplitude (a
multiplicative scale on the final delta, ON TOP OF the production
`SHRINK=0.6`) at {1.0, 0.5, 0.33, 0.2, 0.1} (`shrink_effective = 0.6 *
amplitude`), holding the |lfc| bound-clip mult FIXED at 1.0 (clip1.0), 3 seeds
x {Jurkat, RPE1} harness lines (`scripts/amplitude_mse_sweep.py`).

"MSE raw" is `expr_mse_unbiased_capped_norm` read directly from
`agg_results.csv`'s mean row, BEFORE the scoring CLI's `[0,1]` clamp (per
`renderer_transfer_backbone.read_raw_mse`'s own docstring: this ratio "floors
at 0 once it exceeds ~1" once scored) -- confirmed against a real
prediction-vs-real agg_results.csv (kappa_sweep, k=1.0) giving 7.19, an order
consistent with the memo's 0.73-0.855 top-10 range and our being clamped to 0.
This is DISTINCT from `expr_mse_unbiased` (a much smaller absolute-scale
per-perturbation-mean MSE, ~0.003-0.009 here) which was initially mis-recorded
as "MSE raw" in this script's first pass and corrected before the sweep
completed.

Dispersion ratio = median C_pred/C_real via cell_eval2's own delete-1
jackknife (`measure_dispersion_ratio.py`'s method), one representative seed
per (line, amplitude).

## Results (mean over 3 seeds; dispersion_ratio from seed 111101 only)

| line | amplitude | shrink_eff | PDS | MSE raw (capped_norm) | MSE raw (unbiased, abs) | NMAE raw | FID raw | disp ratio Cpred/Creal |
|---|---|---|---|---|---|---|---|---|
| Jurkat | 1.00 | 0.600 | 0.8288 | **0.9843** | 0.00570 | 0.9416 | 0.3123 | 1.0663 |
| Jurkat | 0.50 | 0.300 | 0.8208 | 1.0077 | 0.00378 | 0.9710 | 0.2280 | 1.0485 |
| Jurkat | 0.33 | 0.198 | 0.8128 | 1.0277 | 0.00340 | 0.9823 | 0.2119 | 1.0419 |
| Jurkat | 0.20 | 0.120 | 0.7864 | 1.0391 | 0.00310 | 0.9903 | 0.1992 | 1.0366 |
| Jurkat | 0.10 | 0.060 | 0.7487 | 1.0465 | 0.00273 | 0.9955 | 0.1692 | 1.0316 |
| RPE1 | 1.00 | 0.600 | 0.7736 | **0.9485** | 0.00909 | 0.9637 | 0.3086 | 1.1229 |
| RPE1 | 0.50 | 0.300 | 0.7727 | 0.9950 | 0.00767 | 0.9824 | 0.2347 | 1.1082 |
| RPE1 | 0.33 | 0.198 | 0.7588 | 1.0084 | 0.00739 | 0.9899 | 0.1955 | 1.1013 |
| RPE1 | 0.20 | 0.120 | 0.7397 | 1.0169 | 0.00717 | 0.9945 | 0.1669 | 1.0951 |
| RPE1 | 0.10 | 0.060 | 0.7048 | 1.0253 | 0.00691 | 0.9976 | 0.1110 | 1.0893 |

(amplitude=1.00 is the current production point -- `V11_SHRINK=0.6
V11_LFC_CLIP_MULT=1.0`, self-best, entry `curLl0YetSBWwXc8NuXA`.)

## Findings

1. **Monotonic, not a bathtub.** On BOTH lines, EVERY metric measured (PDS,
   MSE raw, NMAE raw, FID raw) gets monotonically WORSE as amplitude
   decreases from 1.0 to 0.1. There is no amplitude=0.5 (or any other)
   interior optimum in this sweep -- amplitude=1.0 (current production,
   unchanged) is the best point measured, on every axis, on both lines.
   **The memo's specific claimed operating point does not reproduce here.**
2. **Target not reached anywhere in the sweep.** The user's target was MSE
   raw < 0.9 while preserving PDS. The lowest (best) MSE raw achieved is at
   amplitude=1.0: RPE1 0.9485, Jurkat 0.9843 -- both already the best
   available and both still above 0.9. Every other amplitude point is
   further from the target, not closer. Reducing amplitude does not open the
   claimed +0.20 opportunity via this lever.
3. **Dispersion ratio contradicts the relayed external number.** The memo
   claimed "our emitted cells are 0.67x as dispersed as the reference's."
   Measured here (clip1.0 harness config): Jurkat 1.032-1.066, RPE1
   1.089-1.123 -- BOTH lines are mildly OVER-dispersed (ratio > 1), the
   opposite direction from 0.67x. Lowering amplitude nudges the ratio only
   slightly toward 1 (e.g. RPE1 1.123 -> 1.089) but this produces no
   corresponding improvement in any scored metric -- if anything the
   opposite. This is a second, independent measurement (after the earlier
   n_pred coverage mismatch: measured ~500 vs the memo's ~136) where a
   specific external numeric claim did not reproduce on our own
   construction.
4. **Caveat.** This uses the Jurkat/RPE1 HARNESS lines (this session's
   standard pre-submission proxy, exact same construction as clip1.0
   production) with real ground truth, not the actual official A/B/C panel
   (no ground truth available there). The metric-name identification
   (`expr_mse_unbiased_capped_norm` = the memo's "MSE raw") is inferred from
   scale-matching against one real run, not confirmed against the external
   team's own code.

## Conclusion

**No amplitude change recommended.** Within this construction (3-source vote
+ donor-SVD-4 + ctrl-cov-20 + zramp + bound-clip mult=1.0), amplitude=1.0 (=
current self-best, unchanged) is already the best point on every metric this
sweep measured, and MSE raw stays above the 0.9 target everywhere in the
range tested. The claimed "amplitude=0.5 sweet spot" and the "0.67x
under-dispersion" numbers from the external memo both failed to reproduce on
our own construction and lines.
