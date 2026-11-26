# v10 shrinkage sweep (ready for tomorrow) + sparsity release harness result

2026-08-29. Two deliverables built this round.

## v10: two real-leaderboard probes, built and validated, NOT yet submitted

Per explicit user pivot: harness MSE raw (4.70 Jurkat / 2.56 RPE-1 at
shrinkage=1.0) diverged from the real val-LB MSE raw (22.204, v9's actual
scored result) by 5-8x, so harness-optimal shrinkage isn't trustworthy for
picking the real value. Direct real-LB measurement instead, using the 2
daily submission slots.

| slot | file | shrinkage | status |
|---|---|---|---|
| A | `data/interim/vcc_submission_v10_slotA_shrink0.5/prediction_v10_slotA_shrink0.5.h5ad` | 0.5 | built, all hard validation checks PASSED |
| B | `data/interim/vcc_submission_v10_slotB_shrink0.25/prediction_v10_slotB_shrink0.25.h5ad` | 0.25 | built, all hard validation checks PASSED |

Both are byte-for-byte identical to v9 except `shrinkage` -- 3-source
(HCT116+HEK293T+K562-GWPS-bulk), template_weight=0, conserved_alpha=1.30,
cons_def=abs_sum_n, no z-branch/whitening/|r| tiering, Poisson-free
stochastic rounding, same self_log2fc. Combined with v9's already-real point
(shrinkage=1.0: MSE raw=22.204, PDS=0.641 (scaled per user's own reading),
Overall=0.0091), this gives 3 points once submitted to locate where MSE raw
crosses 1.0, the PDS cost there, and where Overall peaks -- per the 10th
place reference point the user cited (MSE raw 0.910, PDS raw 0.833
simultaneously), a coexistence point is known to exist.

**Submission command for tomorrow** (needs a fresh VCC_TOKEN each time, never
stored -- see [[vcc2026_backbone_mechanism_confirmed]]):

```
vcc submit data/interim/vcc_submission_v10_slotA_shrink0.5/prediction_v10_slotA_shrink0.5.h5ad \
  -m "Kagero-v10-shrink0.5" -g data/external/vcc_2026_controls/gene_names.csv \
  --perts data/external/vcc_2026_controls/pert_counts.csv

vcc submit data/interim/vcc_submission_v10_slotB_shrink0.25/prediction_v10_slotB_shrink0.25.h5ad \
  -m "Kagero-v10-shrink0.25" -g data/external/vcc_2026_controls/gene_names.csv \
  --perts data/external/vcc_2026_controls/pert_counts.csv
```

**Disk note**: both h5ad files (24G each, 48G total) are on disk now and
must stay until submitted -- disk is at 22G free (below the session's 30G
warn line). Do not start any other large build before these are submitted
and can be cleaned up. If more headroom is needed before tomorrow, ask
before deleting either file.

## Sparsity release ("memo 3"): implemented, harness-tested, confirms the claim's direction

`scripts/sparsity_release.py` -- redistributes each "called set" gene's
EXISTING group total across more cells (including previously-zero ones) via
uniform multinomial, leaving other genes untouched. **Flagged assumption**:
called set = genes where downstream |log2FC| >= log2(1.5) (~0.585) -- not
specified by the user, a reasonable default, adjustable.

Harness test (Jurkat, shrinkage=1.0, seed=11), `reports/sparsity_release_test_Jurkat_shrink1.0.csv`:

| | PDS | MSE raw | FID | REACH | avg_score |
|---|---|---|---|---|---|
| without | 0.6127 | 4.7053 | 0.4343 | 0.0273 | 0.1150 |
| with | **0.6127** | 4.7100 | 0.4715 | 0.0282 | 0.1320 |

- **PDS: bit-for-bit identical** (0.6127 = 0.6127) -- exactly matches the
  claim.
- **Column-sum invariance: confirmed exactly** (max |after-before| = 0
  across every perturbation and gene, asserted in-code, not just observed).
- MSE raw: +0.0047 (~0.1%), negligible -- close to the claimed "near zero."
- FID: +0.037, REACH: +0.0009 -- both improve, same DIRECTION as the user's
  cited numbers (0.4817->0.4970, 0.1636->0.1713), though the harness
  magnitudes are smaller and should not be read as predicting the real-LB
  magnitude (same harness/production gap caveat as everywhere else this
  session).
- avg_score: +0.017 (~15% relative) on this one harness operating point.

**Not yet combined with v10 slotA/B** -- per explicit instruction, held
until tomorrow's shrinkage sweep locates the real optimum, then layered on
top as a follow-up submission.
