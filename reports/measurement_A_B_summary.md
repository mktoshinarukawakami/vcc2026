# Measurement A + B summary (2026-08-28)

No implementation changes made -- pure measurement, per user instruction.

## Measurement A: cross-line (HCT116->HEK293T) sign agreement, official 300-panel vs nadig essential panel

Full detail: reports/hct116_hek293t_crossline_zband.md. Pseudobulk-only,
no DE needed -- both orion cell lines are independent real measurements, so
their mutual sign agreement (as a function of HCT116's own |z| confidence)
is a ground-truth-free proxy for whether the transfer signal's reliability
generalizes from essential genes (where real ground truth exists) to the
actual competition panel (TF/chromatin factors, where it doesn't).

| |z_HCT116| band | n gene-pairs (300-panel) | agreement (300-panel) | n gene-pairs (nadig) | agreement (nadig) |
|---|---|---|---|---|
| <1 | 1,917,839 | 0.5233 | 12,655,992 | 0.5327 |
| 1-2 | 1,368,852 | 0.5442 | 9,307,440 | 0.5585 |
| 2-3 | 669,969 | 0.5889 | 4,791,211 | 0.6049 |
| >3 | 1,273,336 | 0.6575 | 9,454,262 | 0.6600 |

Coverage: 300/300 official targets present in both HCT116 and HEK293T;
2,077/2,397 nadig targets present in both (320 missing from one or both).

**The official 300-panel tracks the nadig essential-gene panel almost
exactly at every z band** (within 0.5-1.6 points, closest at the highest
band: 0.6575 vs 0.6600). This is reassuring: **the z-confidence gating
relationship is not specific to essential genes -- it generalizes to the
TF/chromatin-factor composition of the actual competition panel.** Note this
66% figure (orion-vs-orion cross-line agreement) is a different quantity
from the earlier 77% (orion-vs-REAL-DE agreement on Jurkat/RPE-1 at
|z|>3-5) -- not directly comparable in magnitude, but the fact that BOTH
panels show the same monotonic z-band pattern here is the generalization
check that was asked for, and it holds.

## Measurement B: SNR by control-CPM expression band (current submitted config, kappa=0.01)

Full detail: reports/snr_expression_band_check.md (already measured in the
prior turn against the exact locked/submitted config -- reproduced here for
convenience, not rerun).

| CPM band | n_genes (Jurkat) | SNR (Jurkat) | n_genes (RPE1) | SNR (RPE1) |
|---|---|---|---|---|
| <10 | 3 | 0.0289 | 42 | 0.1096 |
| 10-50 | 3,999 | 0.1461 | 4,222 | 0.1116 |
| 50-200 | 3,087 | 0.2282 | 2,915 | 0.1594 |
| 200-1000 | 957 | 0.4216 | 852 | 0.3267 |
| >1000 | 79 | 0.6543 | 85 | 0.5365 |

SNR rises monotonically with expression (consistent with the quantization
hypothesis contributing), but even the highest band caps at ~0.54-0.65 --
not close to 1. A follow-up check (group-level controlled rounding, largest-
remainder allocation instead of independent per-cell stochastic rounding --
implemented but NOT yet submitted, see scripts/group_alloc_round.py) gave
only a ~8% SNR improvement across bands, indicating quantization explains
PART but not most of the gap -- the dominant noise source is most likely the
intrinsic bootstrap/single-cell sampling variance itself, not rounding.
Gene-count-weighted: the 10-50 and 50-200 bands together hold >75% of all
genes and sit at the lowest SNR (0.11-0.23), so they dominate the aggregate.

No stratification thresholds or implementation decisions have been made yet
-- reporting both measurements for review before deciding next steps.
