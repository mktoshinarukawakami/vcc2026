# Gram whitening test: decorrelate the 300-perturbation delta matrix

On top of the selected stage-2 config (lo=1.0, hi=2.0, ALPHA_HIGH=0.7, kappa=0.01). See module docstring for the exact whitening definition used (a best-faith interpretation, not confirmed against the 2nd-place writeup).

## Jurkat

| condition | avg_score(fr) | nmae(fr) | fid(fr) | reach(fr) | jaccard(fr) | pds(fr) |
|---|---|---|---|---|---|---|
| no_whiten | 0.0429 | -0.2526 | 0.4425 | -0.1575 | 0.0572 | 0.1677 |
| gram_whiten | 0.0460 | -0.2448 | 0.4478 | -0.1079 | 0.0584 | 0.1225 |

## RPE1

| condition | avg_score(fr) | nmae(fr) | fid(fr) | reach(fr) | jaccard(fr) | pds(fr) |
|---|---|---|---|---|---|---|
| no_whiten | -0.0394 | -0.2438 | 0.2010 | -0.2067 | 0.0703 | -0.0568 |
| gram_whiten | -0.0030 | -0.2313 | 0.2129 | -0.2088 | 0.0734 | 0.1362 |
