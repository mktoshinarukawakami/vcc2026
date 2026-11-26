# Expression-binned prior vs current K562 delta (fixed design; second eval look)

## Eval-usage history (this split is a development check, not an untouched test)
- Before the split existed, Essential was viewed in aggregate (reports/nadig_replicate_check.md, 10/10).
- Eval look 1 (10/10): reports/shrink_partial_eval.md -- SE-bin partial shrinkage; outcome: SE-bin dropped as a production candidate.
- Eval look 2 (this report): expression-binned prior. Rules for bins, alpha selection and verdict were fixed in the script docstring before running.

## Design (unchanged from look 1 except the prior's strata)
- Targets F 1993 (dev 999, eval 994); genes G 7501; own gene excluded; identification rank removes the own genes of ALL targets in the comparison set (the whole split) at once -- this was already the case in look 1 (shrink_partial_eval.py, `drop`/`keep_g`).
- Prior population: 66,476,406 GW entries (all GW perturbations except eval targets).
- SE-bin tau2 [0.0023, 0.0024, 0.0, 0.0, 0.0] (edges [0.009, 0.121, 0.172, 0.227, 0.304, 3.103]).
- Expr-bin tau2 [0.0, 0.0, 0.0, 0.0, 0.006] (K562 control CPM edges [8.73, 16.39, 27.15, 45.06, 89.39, 27841.44]).
- Dev alpha choice (norm-matched aggregate RSE): SE-bin {0.25: np.float64(1.4106), 0.5: np.float64(1.4078), 1.0: np.float64(1.6492)} -> 0.5; expr-bin {0.25: np.float64(1.4094), 0.5: np.float64(1.4049), 1.0: np.float64(1.6629)} -> 0.5. Uniform c (dev) 0.2668.

## dev: paired differences vs ours (pc=1e5), per target, identical target set (n all 999, GW-Q4 255, non-Q4 744)

| candidate | zeroed | subset | norm-matched RSE: ours / cand / mean diff (improved %) | centered ident. rank: ours / cand / mean diff (improved %) | raw ident. rank mean diff |
|---|---|---|---|---|---|
| nadig (unshrunk) | 0 | all | 1.511 / 1.439 / -0.0721 (81%) | 0.0681 / 0.0892 / +0.0211 (25%) | +0.0217 |
| nadig (unshrunk) | 0 | GW-Q4 | 1.317 / 1.256 / -0.0611 (71%) | 0.0133 / 0.0142 / +0.0009 (21%) | +0.0013 |
| nadig (unshrunk) | 0 | non-Q4 | 1.577 / 1.501 / -0.0759 (85%) | 0.0869 / 0.1149 / +0.0280 (26%) | +0.0287 |
| uniform c=0.267 | 0 | all | 1.511 / 1.439 / -0.0721 (81%) | 0.0681 / 0.0892 / +0.0211 (25%) | +0.0217 |
| uniform c=0.267 | 0 | GW-Q4 | 1.317 / 1.256 / -0.0611 (71%) | 0.0133 / 0.0142 / +0.0009 (21%) | +0.0013 |
| uniform c=0.267 | 0 | non-Q4 | 1.577 / 1.501 / -0.0759 (85%) | 0.0869 / 0.1149 / +0.0280 (26%) | +0.0287 |
| SE-bin a=0.5 | 0 | all | 1.511 / 1.452 / -0.0591 (81%) | 0.0681 / 0.0872 / +0.0191 (26%) | +0.0210 |
| SE-bin a=0.5 | 0 | GW-Q4 | 1.317 / 1.281 / -0.0357 (69%) | 0.0133 / 0.0141 / +0.0008 (23%) | +0.0010 |
| SE-bin a=0.5 | 0 | non-Q4 | 1.577 / 1.510 / -0.0671 (86%) | 0.0869 / 0.1123 / +0.0254 (27%) | +0.0279 |
| expr-bin a=0.25 | 0 | all | 1.511 / 1.439 / -0.0719 (82%) | 0.0681 / 0.0884 / +0.0203 (26%) | +0.0210 |
| expr-bin a=0.25 | 0 | GW-Q4 | 1.317 / 1.262 / -0.0545 (71%) | 0.0133 / 0.0141 / +0.0008 (22%) | +0.0010 |
| expr-bin a=0.25 | 0 | non-Q4 | 1.577 / 1.499 / -0.0779 (86%) | 0.0869 / 0.1139 / +0.0270 (27%) | +0.0279 |
| expr-bin a=0.5 (dev-selected) | 0 | all | 1.511 / 1.442 / -0.0684 (82%) | 0.0681 / 0.0869 / +0.0188 (27%) | +0.0198 |
| expr-bin a=0.5 (dev-selected) | 0 | GW-Q4 | 1.317 / 1.283 / -0.0332 (68%) | 0.0133 / 0.0139 / +0.0006 (24%) | +0.0007 |
| expr-bin a=0.5 (dev-selected) | 0 | non-Q4 | 1.577 / 1.497 / -0.0805 (86%) | 0.0869 / 0.1119 / +0.0250 (28%) | +0.0263 |
| expr-bin a=1.0 | 0 | all | 1.511 / 2.102 / +0.5911 (36%) | 0.0681 / 0.0775 / +0.0094 (36%) | +0.0015 |
| expr-bin a=1.0 | 0 | GW-Q4 | 1.317 / 3.139 / +1.8224 (8%) | 0.0133 / 0.0138 / +0.0005 (27%) | -0.0049 |
| expr-bin a=1.0 | 0 | non-Q4 | 1.577 / 1.746 / +0.1691 (45%) | 0.0869 / 0.0994 / +0.0125 (38%) | +0.0036 |
## eval: paired differences vs ours (pc=1e5), per target, identical target set (n all 994, GW-Q4 244, non-Q4 750)

| candidate | zeroed | subset | norm-matched RSE: ours / cand / mean diff (improved %) | centered ident. rank: ours / cand / mean diff (improved %) | raw ident. rank mean diff |
|---|---|---|---|---|---|
| nadig (unshrunk) | 0 | all | 1.541 / 1.470 / -0.0715 (81%) | 0.0817 / 0.1042 / +0.0225 (29%) | +0.0145 |
| nadig (unshrunk) | 0 | GW-Q4 | 1.347 / 1.292 / -0.0552 (74%) | 0.0178 / 0.0190 / +0.0011 (27%) | +0.0009 |
| nadig (unshrunk) | 0 | non-Q4 | 1.605 / 1.528 / -0.0768 (84%) | 0.1024 / 0.1319 / +0.0294 (30%) | +0.0189 |
| uniform c=0.267 | 0 | all | 1.541 / 1.470 / -0.0715 (81%) | 0.0817 / 0.1042 / +0.0225 (29%) | +0.0145 |
| uniform c=0.267 | 0 | GW-Q4 | 1.347 / 1.292 / -0.0552 (74%) | 0.0178 / 0.0190 / +0.0011 (27%) | +0.0009 |
| uniform c=0.267 | 0 | non-Q4 | 1.605 / 1.528 / -0.0768 (84%) | 0.1024 / 0.1319 / +0.0294 (30%) | +0.0189 |
| SE-bin a=0.5 | 0 | all | 1.541 / 1.485 / -0.0563 (80%) | 0.0817 / 0.1015 / +0.0198 (30%) | +0.0130 |
| SE-bin a=0.5 | 0 | GW-Q4 | 1.347 / 1.316 / -0.0305 (70%) | 0.0178 / 0.0187 / +0.0009 (26%) | +0.0005 |
| SE-bin a=0.5 | 0 | non-Q4 | 1.605 / 1.540 / -0.0647 (83%) | 0.1024 / 0.1284 / +0.0260 (31%) | +0.0171 |
| expr-bin a=0.25 | 0 | all | 1.541 / 1.470 / -0.0712 (82%) | 0.0817 / 0.1031 / +0.0215 (30%) | +0.0136 |
| expr-bin a=0.25 | 0 | GW-Q4 | 1.347 / 1.298 / -0.0487 (73%) | 0.0178 / 0.0188 / +0.0010 (27%) | +0.0006 |
| expr-bin a=0.25 | 0 | non-Q4 | 1.605 / 1.526 / -0.0785 (84%) | 0.1024 / 0.1306 / +0.0281 (31%) | +0.0178 |
| expr-bin a=0.5 (dev-selected) | 0 | all | 1.541 / 1.474 / -0.0675 (81%) | 0.0817 / 0.1012 / +0.0196 (30%) | +0.0121 |
| expr-bin a=0.5 (dev-selected) | 0 | GW-Q4 | 1.347 / 1.319 / -0.0280 (70%) | 0.0178 / 0.0185 / +0.0007 (27%) | +0.0002 |
| expr-bin a=0.5 (dev-selected) | 0 | non-Q4 | 1.605 / 1.524 / -0.0804 (85%) | 0.1024 / 0.1281 / +0.0257 (32%) | +0.0160 |
| expr-bin a=1.0 | 0 | all | 1.541 / 2.137 / +0.5954 (32%) | 0.0817 / 0.0744 / -0.0073 (42%) | -0.0149 |
| expr-bin a=1.0 | 0 | GW-Q4 | 1.347 / 3.113 / +1.7658 (9%) | 0.0178 / 0.0197 / +0.0019 (32%) | -0.0051 |
| expr-bin a=1.0 | 0 | non-Q4 | 1.605 / 1.819 / +0.2146 (40%) | 0.1024 / 0.0922 / -0.0103 (45%) | -0.0181 |

**Pre-registered verdict for expr-bin a=0.5 on eval (all targets): TRADE-OFF (only one of RSE / rank better)** (RSE better: True; centered rank better: False).

Notes: lower is better for both RSE and rank; 'improved %' = share of targets where the candidate is lower than ours. Norm matching = one scalar per split to unshrunk Nadig's total squared norm (diagnostic, separate from production B matching); ranks are scale-invariant.

## Reading (added after the run)
- The pre-registered verdict is a trade-off, and the RSE side is not the prior's doing: unshrunk Nadig and the
  uniform-scaled Nadig get the same or better equal-energy RSE vs ours (eval -0.0715) than expr-bin a=0.5
  (-0.0675). Expr-bin a=0.5 does not beat unshrunk Nadig on RSE (1.474 vs 1.470) and stays worse than ours on
  centered identification rank (+0.0196; better for only 30% of targets), in dev and eval alike.
- Expr-bin tau2 is positive only in the top-expression bin, so a=1 keeps only the most-expressed fifth of genes:
  RSE explodes (2.14) and the rank effect flips sign between dev (+0.0094) and eval (-0.0073) -- not a stable
  signal.
- Per the user's rule (2026-10-10), the prior-design search stops here; no production-path diff check is proposed.
  What remains is a property of the estimates themselves: at equal energy Nadig's DESeq2 LFC has lower RSE than
  our pc=1e5 delta (~-0.07) but identifies targets worse (~+0.02 normalized rank).
