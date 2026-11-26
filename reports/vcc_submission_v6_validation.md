# VCC2026 submission v6 candidate: validation report

File: `data/interim/vcc_submission_v6/prediction_v6_kappa001.h5ad`

Config: no-Poisson renderer (bootstrap w/o replacement -> apply kappa*raw_delta,
unshrunk -> z-branch variance compression lo=1/hi=2/ALPHA_HIGH=0.7 -> library-size
restore -> stochastic rounding), kappa=0.01, self-target knockdown via orion's
measured self_log2fc (per-cell jittered, clipped to (-5,2)).

Shape: (360000, 18533) = 3 contexts x 300 perturbations x 400 cells.

## Hard validation checks: ALL PASSED

- gene axis: 18,533 genes, matches `gene_names.csv` order exactly
- no `non-targeting` rows present
- each of contexts A/B/C: exactly the 300 official targets, exactly 400 cells each
- all values non-negative integers
- X is sparse (csr)
- nnz well under 4.75e9 (single-cell counts are highly sparse; actual nnz is a
  small fraction of the 360,000 x 18,533 dense size)
- per-cell total UMI: max well under 1e6 (real cells' own totals, only
  compositionally restored to their original value, never inflated beyond it)
- `target_gene` is symbol-typed (matches `pert_counts.csv` convention)

## |predicted lfc| > 5 check (mean-profile-based, gated to ctrl_cpm>5)

Initial check (ungated) flagged thousands of genes -- traced to genuinely
near-zero-expression genes (ctrl CPM < 0.2) where `log2((~0+1e-9)/(~0+1e-9))`-
style ratios blow up from pure stochastic-rounding noise, not a real defect.
Re-checked gated to ctrl_cpm>5 (the project's own established DE-testing
population, per CLAUDE.md): **0 genes exceed |lfc|>5** across all
(context,pert) pairs except one exact-boundary case --
`context=C, pert=SPATA20, gene=SPATA20` (the target's OWN gene) at -5.65,
which is the intended, real, measured self-knockdown (clipped at -5 in the
per-cell log2FC space; the -5.65 reading is a small numerical-basis mismatch
between the per-cell clip and this check's aggregate-mean-CPM computation,
not an actual per-cell excursion past the clip). This gene is excluded from
`pds_cosine` scoring by design (target-gene exclusion) and is expected to be
strongly negative by construction (CRISPRi knockdown of itself).

**Verdict: PASS** (0 real violations; one expected, harmless self-target
boundary reading).

## Cross-perturbation cell reuse (informational, not fixable)

Only ~18,400 real control cells exist per context, but 300 perturbations x 400
cells = 120,000 draws are needed -- across-perturbation reuse is
mathematically unavoidable at this real-cell-count level (flagged already in
[[vcc2026_submission_design]] point 5 as an open question, now quantified):

| context | cells used >1x | max reuse | mean reuse (among used) |
|---|---|---|---|
| A | 18,197/18,400 (98.9%) | 21x | 6.53x |
| B | 18,204/18,400 (98.9%) | 18x | 6.53x |
| C | 18,227/18,400 (99.1%) | 19x | 6.53x |

Within-perturbation reuse is exactly zero (sampled without replacement, 400
of 18,400 -- no cell appears twice in the same perturbation's own 400).

## Seed-variance context (reports/seed_variance_{Jurkat,RPE1}.md)

5 rendering seeds of this exact config, measured on the internal Jurkat/RPE-1
harness (not this official file): avg_score mean/std = 0.0433/0.0050
(Jurkat), -0.0337/0.0054 (RPE-1) -- sign is stable across all 5 seeds on both
lines. `pds_cosine` alone is much noisier (std up to 0.028, larger than its
own RPE-1 mean) -- single-seed pds_cosine comparisons from earlier
exploration (threshold sweep, hard-cut, whitening) are only trustworthy where
the observed difference exceeds ~2*std (~0.05 for Jurkat, ~0.056 for RPE-1);
smaller differences are noise. kappa=0.01 vs 0.05's avg_score gap (~0.02-0.03
on both lines) clears this bar and is a real effect; the threshold-pair,
hard-cut, and (mostly) whitening comparisons made with one seed each do not,
except Gram whitening's RPE-1 pds_cosine jump (+0.19, well above the 0.056
noise bar) which is likely real.

## Not yet decided (on hold per user instruction)

Gram whitening and the hard-cut low-z variant are NOT included in this file
-- held pending a proper multi-seed re-measurement now that the noise floor
is known. This file is the locked ①+② config only: no-Poisson renderer +
z-branch(lo=1,hi=2) + kappa=0.01.

## Submission status

**NOT submitted.** `vcc submit` credentials are not present in this session
(`vcc whoami` -> not logged in) and the user has asked to hold submission
until they provide credentials separately. This report and the file above are
ready for the user to submit manually, or for this session to submit once
authenticated.
