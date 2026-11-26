# Harness-vs-production dispersion measurement calibration (Jurkat, 2026-09-26)

honest = dispersion_ratio(pred, real, targets) -- pred vs REAL PERTURBED reference cells (only possible at harness scale).
proxy = same jackknife statistic, pred vs REAL CONTROL cells chunked into 400-cell pseudo-groups (the only option at production scale, mirrors exact_moment_production_check.py exactly).

| disp_shrink | honest | proxy | proxy/honest |
|---|---|---|---|
| 1.0 | 1.0681 | 1.1189 | 1.0476 |
| 0.85 | 0.8884 | 0.9310 | 1.0480 |
| 0.7 | 0.7418 | 0.7817 | 1.0539 |

Mean calibration factor: 1.0498 (std 0.0029).
Production proxy measured 1.4065 at disp_shrink=1.0 (reports/exact_moment_production_check.md). If this calibration factor transfers to production scale, the equivalent HONEST production dispersion at disp_shrink=1.0 would be approximately 1.3397.
