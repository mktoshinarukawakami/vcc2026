# Production-scale IPF ablation: hypothesis ③ confirmed (2026-09-21)

Root-cause candidates for production's 62% calling rate
(`reports/npred_harness_vs_production_discrepancy.md`):
1. production's D |delta| larger than harness's
2. official control assay differs (10x Flex vs harness datasets)
3. the dual-moment IPF emitter itself over-significantly renders

Test: rendered context A TWICE from the EXACT self-best "nikujaga" D matrix
(`v11_D_final_A_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy`,
|D| p99=0.4893) against the real official `context_A.h5ad` control (18,400
cells) -- once with the dual-moment IPF emitter (what was actually
submitted), once with the pre-IPF uniform-multiplicative emitter
("sukiyaki"'s own mechanism), same seed/RNG-consumption order so the two
renders draw identical cell subsets and differ ONLY in the emission
mechanism. Re-scored both against the same real control cells.

## Result

| emitter | n_pred median | mean | min | max |
|---|---|---|---|---|
| IPF (dual-moment) | 6,136.5 | 6,148.6 | 5,292 | 7,336 |
| no-IPF (uniform-multiplicative) | **521.5** | 618.7 | 73 | 2,197 |

**Ratio: 11.8x.** This decisively confirms hypothesis ③. (1) and (2) are
ruled out: same D, same official 10x Flex control -- the ONLY thing that
changed was the emitter, and n_pred moved by an order of magnitude. The
no-IPF number (521.5) also lands close to what the Jurkat/RPE1 harness
itself shows under "current production" settings (~590-622), and much
closer to the memo-inferred real range (50-240, ~2-10x over instead of
~25-100x) -- consistent with IPF, not a harness/production scale
difference, being the primary driver.

## Why this makes mechanistic sense

IPF matches TWO real moments (CPM mean + depth-covariance) via iterative
proportional fitting, actively reshaping each gene's per-cell distribution
so it never has a hard structural zero (the `0.999*x + 0.001*p` floor). The
old uniform-multiplicative emitter just rescales counts by `2**delta` per
cell -- it can't move a zero-count cell, so genes near the detection floor
stay `n_pred`-invisible regardless of delta. IPF's whole design point was
to fix that (this is exactly what raised local n_modelsig ~8x on the
harness when adopted, `reports/dual_moment_emitter.md`, and what raised
production FID 0.478->0.504) -- but the SAME mechanism that fills in real
low-CPM signal apparently also manufactures spurious significance far more
aggressively than intended, on genes where delta is small/near-zero.

## Next step (not yet done)

Per user instruction: don't remove IPF outright (it's the confirmed FID
-raising mechanism) -- look for a way to REDUCE ITS INTENSITY instead,
targeting a smaller n_pred while retaining more of its dropout-filling
benefit than the no-IPF baseline. Whether any such reduction actually
improves FID at production scale can only be confirmed via a real-LB
submission -- this ablation only established that IPF intensity is a
viable, large-effect lever (moves n_pred ~12x), not what the FID payoff of
partially dialing it back would be.
