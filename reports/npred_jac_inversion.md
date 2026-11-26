# n_pred / JAC inversion check (2026-09-18)

External memo: inverting the leaderboard's own published significant-set
Jaccard implies the real reference calls ~50-240 significant genes per
perturbation; a top team cut their call budget 2400->600 and gained +0.041
across the 4 DE metrics, PDS 0.7247->0.7623.

## ① Is our n_modelsig a sum or a per-target figure?

`n_modelsig=int(sig.sum())` (`vote_weight_sweep.py:223`, `svd_deflation_sweep.py:82`)
-- confirmed a **raw sum across the whole evaluated panel**, not per-target.

## ② Per-target conversion (local harness, full-panel-average lower bound)

| line | n_modelsig (sum, dual-moment "off") | panel targets | per-target avg |
|---|---|---|---|
| Jurkat | 22,513 | 184 | ~122 |
| RPE1 | 28,848 | 185 | ~156 |
| H1 | 280,814 | 300 | ~936 |

Jurkat/RPE1 land inside the memo's 50-240 range; H1 sits ~6-8x above it.
Caveat: this is against our *local harness's* own real DE (small-N,
already flagged as noise-inflated in `build_evaluation_bundle_v2.py`), and
`n_modelsig` is a real-AND-model-significant intersection count, not the
model's full call volume -- it lower-bounds `n_pred`, doesn't equal it.

## ③ Exact production n_pred + JAC inversion

`scripts/production_npred_check.py`: decompressed the actual submitted
"nikujaga" prediction (real-LB 0.1310, JAC 0.031), recombined each
context's 120,000 predicted cells with that context's real control cells
(`data/external/vcc_2026_controls/context_{A,B,C}.h5ad`), and ran the
real vcc2026-preset Wilcoxon (via the new `compute_de_vcc2026_batched`,
3x100-target batches -- validated end-to-end here) to get the EXACT
per-target call count cell-eval2 would have recomputed at scoring time.

| context | n_pred/target (median) |
|---|---|
| A | **6,137.5** |
| B | **5,139.5** |
| C | **5,736.5** |

This supersedes the 2026-09-05 note's analytic proxy (538/519/496,
`zr.n_pred_per_target`, explicitly flagged there as "NOT a literal
Wilcoxon+BH recount") -- the real number is **~10-12x higher than even
that already-flagged-as-too-high proxy**, and **~25-100x the memo's
inferred 50-240 real-reference range.**

`cell_eval2.metrics.de.de_sig_jaccard`'s exact formula (source-verified,
`de.py:239-249`): per target, `JAC = tp / (a + b - tp)` where
`a = |real significant|`, `b = |pred significant|`, `tp = |intersection|`
(own-gene excluded from both sides, issue #172); aggregate is the mean
over targets. This is the same quantity the memo says it inverted.

Inverting with our own known `b` (exact, above) and measured `JAC=0.031`,
under the assumption that our call set is a superset containing essentially
all real hits (`tp ~= a`, i.e. near-complete recall, terrible precision --
the plausible regime for a ranking-based over-call, and the simplest
one-equation solution): `JAC = a/(a+b-a) = a/b` => `a = JAC * b`.

| context | implied a (n_real) |
|---|---|
| A | 0.031 x 6,137.5 = **190.3** |
| B | 0.031 x 5,139.5 = **159.3** |
| C | 0.031 x 5,736.5 = **177.8** |

**All three land inside the memo's 50-240 range, centered near its upper
half (~160-190).** Sensitivity check under the opposite, more pessimistic
assumption (tp from pure chance overlap, `tp ~= a*b/G` with gene universe
G~18,533): solving the same equation gives `a ~= 618` -- above the range,
but only ~2.5x, not an order of magnitude, so the qualitative conclusion
(our n_pred is drastically oversized) holds under either assumption; the
recall-superset assumption is the one that reproduces the memo's own range
cleanly and is the more mechanistically plausible one for our ranking-based
selection.

## Conclusion

**Confirmed: our n_pred is ~25-100x too large relative to the implied real
reference call count.** This is very likely the dominant reason our FID/JAC
sit well below top-team values despite matched calibration on pc/weights
(see companion "2nd memo" note) -- our large call set drowns real signal in
noise on both the fidelity-yield and Jaccard denominators. A budget cut
(the top team went 2400->600, ~4x) is the directly implicated lever;
separate from -- and likely larger-impact than -- the z-ramp ranking
-exponent sweep in `reports/zramp_alpha_sweep.md`, which holds budget fixed
and only reorders WHICH genes fill it. Per single-variable-submission
discipline, budget-size is its own future harness item, not bundled here.
