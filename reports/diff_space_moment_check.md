# Problem 1 diagnosis: pseudobulk difference-space cosine (2026-09-26, Jurkat)

cos(realized_pseudobulk - control, target_pseudobulk - control), no reference needed.
pseudobulk_amplitude=0.2 (ratio 0.3333), matches "station hotel"/"yakisoba".

| emitter | min cosine | median cosine |
|---|---|---|
| IPF (dual-moment) | 0.9518 | 0.9996 |
| exact-moment OLD (as submitted, "station hotel") | 0.2595 | 0.9539 |
| exact-moment NEW (repair_bulk_totals fix) | 0.9019 | 0.9825 |

mult_negative_frac (exact-moment closed-form tilt, fraction of (cell,gene) entries where the unclipped alpha+beta*z multiplier was negative): median=0.0007 p90=0.0013 max=0.0025
