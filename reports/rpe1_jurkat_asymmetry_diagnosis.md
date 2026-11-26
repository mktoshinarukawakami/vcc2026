# Why RPE-1's avg_score stays negative while Jurkat's is positive (z-branch lo=1,hi=2, kappa=0.01)

Per-metric breakdown (from_replicate, already-measured
data/interim/eval_bundle_v2/{Jurkat,RPE1}/z_branching/scored_lo1.0_hi2.0.csv
-- no new harness run needed for this comparison):

| metric | Jurkat | RPE1 | gap (Jurkat-RPE1) |
|---|---|---|---|
| nmae | -0.2649 | -0.2528 | -0.0121 (RPE1 slightly better) |
| mse | 0.0000 | 0.0000 | 0 |
| **fid** (direction_fidelity) | **0.4392** | **0.2006** | **+0.2386 (largest driver)** |
| **reach** (direction_reach) | -0.1203 | -0.2076 | **+0.0873 (2nd driver)** |
| jaccard | 0.0576 | 0.0718 | -0.0142 (RPE1 slightly better) |
| pds | 0.0233 | 0.0212 | +0.0021 (~even) |
| **avg_score** | **0.0225** | **-0.0278** | **+0.0503** |

The gap is almost entirely `fid` + `reach` (both direction-correctness
metrics on the significant-gene subset); `nmae`/`jaccard`/`pds` are a wash or
slightly favor RPE-1. Three independent, already-measured factors point the
same direction, none newly discovered here:

1. **Lower raw orion sign accuracy on RPE-1**: 59.8% vs Jurkat's 63.4%
   (reports/sign_multisource_agreement.md, verification 1). A directly lower
   base rate of getting the sign right mechanically caps fid/reach.
2. **Slightly worse orion target coverage on RPE-1**: 29/185 targets have no
   orion pseudobulk row at all vs 22/184 for Jurkat (84.3% vs 88.0%
   covered) -- fewer targets contribute any correctly-signed calls.
3. **RPE-1's real ground truth is intrinsically much richer**
   (reports/context_response_profiles.md): median real-significant genes per
   perturbation is 425 for RPE-1 vs 71 for Jurkat (mean 716.9 vs 666.9,
   RPE-1's is heavier-tailed too), and median response amplitude ||delta||
   is 67.8 vs 40.6. `reach` = (correctly-called genes) / (all real-significant
   genes) -- with our high-|z| "confidently significant" gene budget roughly
   similar in absolute count across lines, a ~6x larger real-significant
   denominator for RPE-1 mechanically dilutes reach even with equal absolute
   hit counts.

**This is not a per-context config bug** -- it reflects a real, already-
documented asymmetry (RPE-1 is p53 wild-type with a much larger, richer
transcriptional response to CRISPRi knockdown; orion's own transfer signal is
measurably weaker for it). It does mean the OFFICIAL submission's context B
(if it is in fact RPE-1-like, per the earlier A=Jurkat/B=RPE-1 identification)
should be expected to underperform context A on these metrics with the
CURRENT uniform-kappa, uniform-threshold design -- a per-context threshold or
kappa would need its own harness sweep to confirm any specific fix, not done
here (flagged as a possible follow-up, out of scope for this round given the
already-large task queue).
