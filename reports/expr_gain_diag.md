# Target-expression gain: pre-build diagnostic (alpha=0.5, clip [0.33, 3])

Parent pb rows: とき315号's `v11_D_pb_{ctx}_nb50.npy`. Nothing rendered here.

## 1. CPM definition and low/zero expression

- CPM = target's counts summed over all control cells of the context / all counts of those cells x 1e6 (pseudobulk CPM; same as reports/target_expr_survey.csv).
- Control cells: A 18400, B 18400, C 18400.
- Targets absent from the gene axis: 0.
- Floor: CPM is floored at 0.5 before any ratio (a CPM of 0 would give weight 0 under the geometric-mean rule and an undefined log). Effect of the floor is listed below.

| context | CPM=0 | <0.5 | <1 | <5 | <20 | median CPM | min CPM | detect-rate median | corr(pb CPM, mean per-cell CPM) |
|---|---|---|---|---|---|---|---|---|---|
| A | 0 | 1 | 1 | 1 | 32 | 58.3 | 0.121 | 0.644 | 0.9998 |
| B | 0 | 1 | 2 | 5 | 72 | 43.1 | 0.223 | 0.535 | 0.9998 |
| C | 0 | 0 | 0 | 6 | 70 | 44.3 | 2.001 | 0.558 | 0.9998 |

Targets with CPM < 1 in some context:

| target | A | B | C |
|---|---|---|---|
| KIF21B | 106.947 | 0.223 | 2.001 |
| PSMB9 | 200.616 | 0.802 | 223.559 |
| S100A11 | 0.121 | 525.289 | 2353.284 |

## 2-4. reference = geo (geometric mean of the target's CPM across A/B/C)

| context | w_raw p1 / p10 / p50 / p90 / p99 | at lower clip | at upper clip | effective multiplier after renorm p1 / p10 / p50 / p90 / p99 (min-max) | top10 energy parent -> cand | top30 parent -> cand | CPM<5 energy parent -> cand | CPM<20 energy parent -> cand | Spearman(parent norm, cand norm) |
|---|---|---|---|---|---|---|---|---|---|
| A | 0.62 / 0.80 / 1.11 / 1.62 / 2.30 | 1 | 1 | 0.50 / 0.65 / 0.91 / 1.32 / 1.88 (0.27-2.44) | 0.054 -> 0.131 | 0.153 -> 0.260 | 0.0028 -> 0.0002 | 0.124 -> 0.083 | 0.370 |
| A clip-hit targets | KIF21B, S100A11 | | | | | | | | |
| B | 0.45 / 0.70 / 0.94 / 1.28 / 1.86 | 2 | 1 | 0.45 / 0.69 / 0.93 / 1.28 / 1.85 (0.33-2.99) | 0.056 -> 0.131 | 0.159 -> 0.260 | 0.0227 -> 0.0044 | 0.261 -> 0.163 | 0.333 |
| B clip-hit targets | KIF21B, PSMB9, VIM | | | | | | | | |
| C | 0.56 / 0.69 / 0.95 / 1.37 / 2.10 | 1 | 1 | 0.53 / 0.65 / 0.90 / 1.30 / 1.99 (0.31-2.85) | 0.056 -> 0.145 | 0.159 -> 0.295 | 0.0238 -> 0.0098 | 0.249 -> 0.153 | 0.319 |
| C clip-hit targets | S100A11, VIM | | | | | | | | |

## 2-4. reference = med (median target CPM within the same context)

| context | w_raw p1 / p10 / p50 / p90 / p99 | at lower clip | at upper clip | effective multiplier after renorm p1 / p10 / p50 / p90 / p99 (min-max) | top10 energy parent -> cand | top30 parent -> cand | CPM<5 energy parent -> cand | CPM<20 energy parent -> cand | Spearman(parent norm, cand norm) |
|---|---|---|---|---|---|---|---|---|---|
| A | 0.38 / 0.58 / 1.00 / 1.93 / 2.76 | 2 | 3 | 0.30 / 0.46 / 0.80 / 1.53 / 2.20 (0.26-2.39) | 0.054 -> 0.156 | 0.153 -> 0.344 | 0.0028 -> 0.0002 | 0.124 -> 0.019 | 0.073 |
| B | 0.25 / 0.48 / 1.00 / 2.14 / 3.58 | 5 | 9 | 0.25 / 0.36 / 0.77 / 1.64 / 2.30 (0.25-2.30) | 0.056 -> 0.176 | 0.159 -> 0.391 | 0.0227 -> 0.0015 | 0.261 -> 0.037 | 0.022 |
| C | 0.32 / 0.49 / 1.00 / 2.00 / 3.39 | 5 | 6 | 0.26 / 0.38 / 0.79 / 1.57 / 2.36 (0.26-2.36) | 0.056 -> 0.154 | 0.159 -> 0.351 | 0.0238 -> 0.0016 | 0.249 -> 0.040 | 0.046 |

## 5. Rule for a different set of contexts (e.g. D/E/F in the final panel)

- **geo**: ref[p] = geometric mean of CPM[p,c] over *the contexts of that panel* (D/E/F), each context's own control cells, floor 0.5 CPM, same alpha and clip. Consequence: a target's weight in context D depends on its expression in E and F too, so the rule needs every context's controls before any context can be rendered, and it needs the same target in all contexts (a target present in only some contexts has no defined reference -> weight 1 by rule).
- **med**: ref = median CPM of the panel's targets in the same context only. Each context stands alone (no cross-context dependency; a target in one context only is handled the same way), but it also changes the between-target ordering inside a context, not only the per-target A/B/C split.
- Either way the post-render B is matched to the parent per context (1% tolerance), so the rule redistributes amplitude; it does not change the context's total B.
