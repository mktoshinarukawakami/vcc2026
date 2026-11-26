# Light audit: K562 norm vs n_cells (rho=-0.96) -- transform-only mechanism check (2026-10-07)

Scope per the user's instruction: transform-consistency only, no new large downloads, no model
correction. All findings below are TRANSFORM-level; none of them establish whether the real
correlation reflects sampling noise or genuine biology.

## 1. Existing audit on file
`reports/gwps_raw_audit_and_replicate_check.md` (section (c)) already found GWPS-vs-Orion HCT116
cosine agreement near zero (median 0.002-0.005) even in the "both-strong" effect-size quartile
subset (n=427), concluding this "looks like a real source problem, not noise dilution." This is
independent evidence (from a different angle -- cross-source agreement, not within-source scale)
that the K562-GWPS reconstruction's delta vectors are not well explained as scaled-up real signal.

## 2. What raw X is (evidence, not assumption)
`reports/replogle_gwps_bulk_investigation.md`: corr(column-mean(X), var['mean']) = 0.999994.
This confirms X's rows are **per-cell MEAN raw counts** (matching the "raw_bulk" filename), NOT a
sum and NOT CPM-normalized. A sibling "normalized_bulk" file exists but was not downloaded.

## 3. Where n_cells enters, from X to the final delta
Direction uses pseudo_count=3e5 (the vote-source pc); the per-target norm (used for the pb-D
rescale, `build_D_pb_voteagree_punchnorm`) comes from the SEPARATE pc=1e5 D (`initial_d_norm`,
CPM_TAG pc100000). Both paths share the SAME upstream formula below, differing only in the pc
value plugged into step 4.

1. `gwps_bulk_shrinkage_prep.py`: `cpm[row,gene] = X[row,gene] / UMI_count_unfiltered[row] * 1e6`
   -- a per-condition-ROW CPM (X and UMI are both per-cell means, so this is mean/mean, not the
   usual sum/sum CPM).
2. For each target, rows across its guide-pairs are averaged: `target_cpm = weighted_mean(cpm[idx],
   weights=n_cells_per_row)`, and `n_cells = sum(n_cells_per_row)`,
   `total_t = weighted_mean(UMI_per_cell) * n_cells`. **n_cells enters directly here, as the
   averaging weight across guide-pairs**, and indirectly via total_t.
3. `renderer_transfer_backbone_gwps.load_gwps_bulk_k562(..., pseudo_count=pc)` reads this table and
   calls `pseudocount_shrinkage.shrink_cpm_toward_control(cpm, total_t, ntc_cpm, pc)`:
   `cpm_shrunk = (cpm*total_t + pc*ntc_cpm) / (total_t + pc)`. **n_cells enters a SECOND time here**,
   via total_t, controlling how much the target is pulled toward the NTC composition.
4. `delta = log2((cpm_shrunk + 1e-9) / (ntc_cpm + 1e-9))`.

## 4. Does the shrinkage step explain the low-n -> large-norm pattern? NO on its own.
Real total_t / n_cells (median ~11,300 UMI/cell, IQR ~11,000-11,800): at n_cells=13 (near the
official-panel minimum), total_t is already ~147,000 -- comparable to pc=1e5 and about half of
pc=3e5. Shrink weight (fraction pulled toward NTC) at n_cells=13: ~40% at pc=1e5, ~67% at pc=3e5.
This IS real, substantial shrinkage -- but the measured K562 norms for low-n official-panel
targets stay large even after it (e.g. this session's earlier direct trace: C5orf22-scale targets
retain norms in the tens even post-shrinkage). So the shrinkage, while real, is not strong enough
on its own to flatten the pattern; the RAW (pre-shrink) values for low-n targets must be very
large.

## 5. Synthetic-bulk null check (scripts/k562_synthetic_bulk_check.py)
Simulated a target with the SAME expected composition as the real K562 NTC axis (true effect = 0
by construction), varying only the pooled cell count (13 to 1000), through the exact real formula
(multinomial per-cell counts at ~15,000 UMI/cell, per-cell MEAN X, same CPM and shrinkage steps,
gated at control CPM>=5):

| n_cells | delta-norm median, pc=1e5 | delta-norm median, pc=3e5 |
|---|---|---|
| 13 | 46.0 | 29.2 |
| 30 | 46.2 | 35.8 |
| 74 | 46.8 | 41.2 |
| 150 | 47.1 | 44.0 |
| 290 | 47.3 | 45.6 |
| 1000 | 47.5 | 47.0 |

**Result: under this null, delta-norm INCREASES with n_cells (same sign at both pseudocounts) --
the OPPOSITE sign from the real K562 data's rho=-0.96 (where LOW n_cells gives the LARGE norm).**
A simple multinomial/Poisson sampling-noise mechanism, run through this exact transform, does not
reproduce the real pattern's direction. (The magnitude here, ~30-48, is itself large because the
null composition includes thousands of very-low-probability genes whose per-cell Poisson noise is
large relative to their mean at this UMI depth; that is a separate observation from the sign
question above.)

**This check has a real limitation, by design (kept minimal per the no-large-download
instruction): it simulates ONE homogeneous cell population per target. It does NOT model the
real cross-guide-pair weighted-averaging structure (step 2 above), where a target's n_cells comes
from combining multiple guide-pairs that may differ in composition. That untested layer, or
negative-binomial overdispersion (real scRNA-seq is more dispersed than Poisson), could still
produce the observed sign and was not ruled out here.**

## 6. What remains unexplained / open
- The transform's shrinkage step (section 4) is real but insufficient alone to explain the pattern's size.
- The simple within-population sampling-noise mechanism (section 5) gives the WRONG sign, so it is
  not the explanation either, at least not alone.
- Two untested candidate mechanisms: (a) cross-guide-pair averaging heterogeneity (not simulated);
  (b) a genuine biological effect, where knockdowns with a larger true transcriptional effect also
  reduce cell viability/recovery in the screen, producing low n_cells AND large real delta
  together without any artifact. This session's existing cross-source finding (section 1: GWPS
  barely agrees with Orion even on strong-effect targets) argues against (b) being the whole
  story, but does not rule it out for the specific low-n_cells subset.
- No conclusion is drawn here on whether the real correlation is sampling noise or biology. The
  user's own framing is kept: passing or failing a synthetic check does not resolve that question.
- **Decision (user, 2026-10-09): the guide-pair heterogeneity follow-up is ON HOLD.** The audit
  rejected "cell-count sampling noise inflates the K562 values"; the remaining question
  (heterogeneity vs biology) would not map directly onto the next submission candidate either way.

## 7. What was NOT done (per scope)
No new large single-cell data was downloaded (the 65.8 GB single-cell GWPS file remains
un-fetched). No cell-count-based correction to the production model was implemented or proposed
as a fix here.

---
(Appended, unrelated to the K562 audit above -- a reuse-validation finding from the k=200 build.)

## Addendum 2026-10-10: what "the synthetic null had the opposite sign" means, and status

- **Sign of what:** the direction of the association between a target's delta norm and its cell count. Real K562
  (production loader, pc=1e5 and pc=3e5): Spearman(n_cells, norm) = -0.96 (fewer cells -> larger norm). Synthetic
  null: norm rose with n_cells (pc=1e5: 46.0 -> 47.5 from 13 to 1,000 cells; pc=3e5: 29.2 -> 47.0).
- **Implementation:** scripts/k562_synthetic_bulk_check.py -- one homogeneous population per target with the K562
  NTC composition (true effect 0), multinomial counts at 15,000 UMI/cell, per-cell MEAN X, CPM = X/UMI x 1e6,
  `shrink_cpm_toward_control` with pc = 1e5 and 3e5 (total_t = mean UMI x n_cells), log2 ratio vs NTC with a
  1e-9 floor, genes gated at control CPM >= 5. 30 replicates per cell count.
- **Resolved? Partly.** The Nadig DESeq2 standard errors (negative binomial, so they include overdispersion)
  give a direct, non-correlational noise measure: per target, Spearman(n_cells, SE norm) = -0.995 and
  Spearman(SE norm, LFC norm) = 0.966 (panel), while the fraction of genes at |z| > 3 RISES with n_cells
  (+0.29). So the real low-n -> large-norm pattern is what the estimator's own noise model predicts; the
  Poisson/multinomial null does not reproduce it because the pc shrinkage over-suppresses a Poisson-only noise
  at low n. Not re-run with negative-binomial noise or cross-guide-pair heterogeneity, so the null's sign itself
  is explained, not re-tested. No cell-count-based correction is introduced on this basis.
