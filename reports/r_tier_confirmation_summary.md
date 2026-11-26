# |r|-tier confirmation summary (2026-08-28), before harness verification

## 1. Tier1 (|r|>0.10 AND orion agree) gene counts per perturbation

Computed over ALL genes (not just the real-significant evaluation subset --
this is the actual production-relevant count):

| line | mean genes/perturbation |
|---|---|
| Jurkat | 109.1 |
| RPE1 | 66.9 |

## 2. Finer |r| bands (reports/coexpr_r_band_detail.md)

| |r| threshold | Jurkat coexpr acc (n) | Jurkat combo acc (n) | RPE1 coexpr acc (n) | RPE1 combo acc (n) |
|---|---|---|---|---|
| >0.05 | 0.729 (44,201) | 0.820 (26,655) | 0.668 (27,317) | 0.757 (14,277) |
| >0.10 | 0.761 (3,579) | 0.831 (2,398) | 0.891 (4,486) | 0.936 (2,744) |
| >0.15 | 0.706 (303) | 0.794 (214) | **0.956** (1,560) | **0.978** (1,035) |
| >0.20 | 0.630 (46) | 0.758 (33) | **0.977** (753) | **0.988** (505) |

**Asymmetric pattern confirmed**: RPE-1's accuracy climbs monotonically and
dramatically with stricter |r| (up to 97.7%/98.8% at >0.20). Jurkat's
accuracy PEAKS around |r|>0.10 (76-83%) then declines at stricter
thresholds (though n gets small there, 303/46 pairs -- may be sample-size
noise, not a real reversal). The chosen 0.10 threshold is a reasonable
single cutoff for both lines given this.

## 3. Control-cell-count sensitivity (reports/coexpr_ncells_sensitivity.md)

| n_cells | Jurkat \|r\|>0.10 acc | RPE1 \|r\|>0.10 acc |
|---|---|---|
| 3,000 (current validation) | 0.7648 | 0.8780 |
| 5,000 | 0.7589 | 0.8998 |
| 10,000 | 0.7769 | 0.9175 |
| max available (12,013 / 11,485) | 0.7775 | 0.9150 |

**Stable to slightly IMPROVING with more cells on both lines** -- accuracy
does not degrade, and the qualifying gene count converges to a smaller,
cleaner set as sample size grows (fewer spurious high-|r| false positives
from small-sample noise). Neither raw dataset reaches the official
18,400 cells/context (capped at 12,013 Jurkat / 11,485 RPE-1), but the
trend gives no reason to expect degradation at the larger production count
-- if anything, mild further improvement is plausible.

## Harness verification (in progress)

Conditions #2/#3/#4 (TOP_KAPPA=0.10/0.20/0.30 for tier1, |r|>0.10 &
orion-agree; tier2 |r|>0.10 or |z|>3 at kappa=0.05; tier3 (everything else)
at kappa=0.01, NOT copied), 3 seeds/line, running in background --
scripts/renderer_r_tiered.py. Condition #1 (baseline) reuses the existing
5-seed measurement (Jurkat avg=0.0433±0.0050 pds=0.1286±0.0247; RPE1
avg=-0.0337±0.0054 pds=0.0054±0.0282), not rerun.
