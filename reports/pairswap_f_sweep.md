# pairswap f-sweep (2026-10-02), context A, 60-target sample


## f=0.0

max_pb_diff=0.000000e+00, cosine min=1.00000000 median=1.00000000

n_pred: {'p10': 5868.3, 'p50': 6113.5, 'p90': 6436.9, 'min': 5727.0}

REACH-order-top500 vs confidence-top500 overlap, median=0.4550


[f=0 only] median per-target count of p_value==0 (tied at floor): 0.0


## f=0.05

max_pb_diff=0.000000e+00, cosine min=1.00000000 median=1.00000000

n_pred: {'p10': 4914.7, 'p50': 5274.0, 'p90': 5670.7, 'min': 4477.0}

REACH-order-top500 vs confidence-top500 overlap, median=0.4860


## f=0.1

max_pb_diff=0.000000e+00, cosine min=1.00000000 median=1.00000000

n_pred: {'p10': 3800.5, 'p50': 4340.0, 'p90': 4819.5, 'min': 3443.0}

REACH-order-top500 vs confidence-top500 overlap, median=0.5160


## f=0.2

max_pb_diff=0.000000e+00, cosine min=1.00000000 median=1.00000000

n_pred: {'p10': 1630.6, 'p50': 2453.0, 'p90': 3304.3, 'min': 1233.0}

REACH-order-top500 vs confidence-top500 overlap, median=0.5670


## f=0.3

max_pb_diff=0.000000e+00, cosine min=1.00000000 median=1.00000000

n_pred: {'p10': 652.2, 'p50': 1192.5, 'p90': 2050.1, 'min': 468.0}

REACH-order-top500 vs confidence-top500 overlap, median=0.6020


## f=0.5

max_pb_diff=0.000000e+00, cosine min=1.00000000 median=1.00000000

n_pred: {'p10': 338.7, 'p50': 523.0, 'p90': 874.7, 'min': 265.0}

REACH-order-top500 vs confidence-top500 overlap, median=0.6470


## f=1.0

max_pb_diff=0.000000e+00, cosine min=1.00000000 median=1.00000000

n_pred: {'p10': 481.6, 'p50': 722.0, 'p90': 1155.0, 'min': 404.0}

REACH-order-top500 vs confidence-top500 overlap, median=0.5810


## Summary

   f    p10    p50    p90    min  overlap
0.00 5868.3 6113.5 6436.9 5727.0    0.455
0.05 4914.7 5274.0 5670.7 4477.0    0.486
0.10 3800.5 4340.0 4819.5 3443.0    0.516
0.20 1630.6 2453.0 3304.3 1233.0    0.567
0.30  652.2 1192.5 2050.1  468.0    0.602
0.50  338.7  523.0  874.7  265.0    0.647
1.00  481.6  722.0 1155.0  404.0    0.581


## Verdict

**User override (2026-10-02): builds at f=0.2, not the script's auto-selected
f=0.05.** The script's own p10>=4000 gate was judged too strict -- nalgene's
real-LB (n_pred ~1,200-1,550, K=2000) cost FID only 0.007 vs fire oneday
black's baseline, so f=0.2's n_pred (~2,453 median) should cost roughly
0.004, while its overlap gain (0.455->0.567, +0.112 raw, ~+0.027 translated
to an expected REACH gain) nets out better than f=0.05's smaller, safer
move. The user explicitly did not want the f=1.0 reversal re-investigated;
see the interpretation below instead.

**Interpretation of the f=0.5 -> f=1.0 reversal (user, 2026-10-02):** f=0.5
has LOWER n_pred than f=1.0 (523 vs 722 median) despite swapping fewer
pairs, because at f=1.0 every touched gene's 400 cells split into an exact
two-mode distribution (every cell is either 0 or a 2-cell sum, no
in-between values survive), and Wilcoxon's rank-sum statistic picks up a
rank-location bias from that bimodal shape specifically in high-expression
genes (where the "2-cell sum" mode sits at a materially different rank
than the control group's own unimodal distribution) -- an artifact of the
discretization's shape, not of how much total variance was injected. f=0.5
leaves most pairs unswapped (closer to the original unimodal shape, mixed
with some bimodal contamination), which apparently suppresses significance
MORE effectively than the fully bimodal f=1.0 case for this reason. Not
re-verified empirically; recorded as the working explanation per explicit
instruction not to spend further sweep time on it.


Confidence-rank basis (one line): |predicted lfc| from the production CPM D-matrix (same source used for touch_mask/top-K selection throughout this mechanism's design) -- an approximation of z-ramp's own score ranking, not a re-derivation of its full NB/Wilcoxon simulation.
