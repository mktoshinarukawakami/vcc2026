# Source-library SVD common-direction deflation (2026-09-16)

Top-8 right-singular vectors of the row-normalized, stacked full source-library response matrices (HCT116 17373, HEK293T 17391, K562-GWPS 9853 targets, pc=100000).


## Leave-one-source-out validation

Build V8 from 2 of 3 sources, measure how much of the THIRD (held-out) source's own variation lies in that foreign V8's subspace, vs a random rank-8 orthonormal basis. If the real V8 captures a genuine cross-platform common direction (not just curve-fitting to whichever sources built it), held-out sources should show meaningfully more shared energy in V8 than in a random basis of the same rank.

- held out **HCT116**: real-V8 shared energy = 0.4858, random-basis = 0.0003 (chance level ~0.0004) -> real/random ratio = 1574.70x
- held out **HEK293T**: real-V8 shared energy = 0.4343, random-basis = 0.0004 (chance level ~0.0004) -> real/random ratio = 1112.08x
- held out **K562gwps**: real-V8 shared energy = 0.0039, random-basis = 0.0004 (chance level ~0.0004) -> real/random ratio = 8.75x

## Verdict

If every held-out ratio above is well above 1x, V8 captures a real cross-source common direction (not source-specific fitting) and is safe to test on the harness. `reports/svd_deflation_sweep.md` (pending) will carry the coef x rank harness sweep and the |lfc| -median / realized-calls stability check the user asked to confirm (the memo reports emission is unaffected -- if ours shifts noticeably, the implementation differs from theirs).
