# Tiered-kappa harness results (3 seeds/line): avg_score REGRESSES badly, NMAE is the killer

Locked config comparison, all from_replicate, 2*std noise bars from the
5-seed baseline (Jurkat pds std=0.0247, RPE1 pds std=0.0282; avg_score std
0.0050/0.0054).

## Jurkat

| condition | avg_score | pds_cosine | nmae | fid | reach | jaccard |
|---|---|---|---|---|---|---|
| **#1 baseline (kappa=0.01 uniform, 5 seeds)** | **0.0433±0.0050** | 0.1286±0.0247 | -0.2497±0.0048 | 0.4407±0.0012 | -0.1166±0.0095 | 0.0569±0.0008 |
| #2 tiered (0.30/0.15/0.05/copy) | -0.0747±0.0083 | 0.1309±0.0236 | **-0.9245±0.0258** | 0.4186±0.0004 | -0.1113±0.0093 | 0.0382±0.0004 |
| #3 tiered + group_alloc | -0.0905±0.0069 | 0.1312±0.0240 | **-1.0193±0.0060** | 0.4122±0.0006 | -0.1047±0.0127 | 0.0378±0.0003 |
| #4 tiered_high (0.50 top tier) | pending | pending | pending | pending | pending | pending |

## RPE1

| condition | avg_score | pds_cosine | nmae | fid | reach | jaccard |
|---|---|---|---|---|---|---|
| **#1 baseline (kappa=0.01 uniform, 5 seeds)** | **-0.0337±0.0054** | 0.0054±0.0282 | -0.2575±0.0100 | 0.1995±0.0019 | -0.2198±0.0109 | 0.0705±0.0003 |
| #2 tiered (0.30/0.15/0.05/copy) | -0.0949±0.0040 | **0.0776±0.0036** | **-0.7175±0.0138** | 0.1918±0.0009 | -0.1773±0.0150 | 0.0563±0.0001 |
| #3 tiered + group_alloc | -0.0985±0.0034 | 0.0764±0.0062 | **-0.7348±0.0181** | 0.1870±0.0013 | -0.1746±0.0086 | 0.0553±0.0002 |
| #4 tiered_high (0.50 top tier) | pending | pending | pending | pending | pending | pending |

## Verdict on #2/#3: REJECT -- avg_score regresses by ~10-16x the noise bar

**avg_score gets dramatically worse on both lines** (Jurkat +0.043 ->
-0.075/-0.091; RPE1 -0.034 -> -0.095/-0.099) -- differences of 0.12-0.13,
roughly 15-25x the baseline's own 2*std bar (0.010/0.011). Not noise, a real
and large regression.

**NMAE is the entire story**: it collapses from ~-0.22/-0.25 (baseline) to
**-0.72 to -1.02** with tiered kappa -- far worse than the SNR/PDS
diagnostics predicted. The "sign accuracy 0.658 at |z|>3 should limit the
damage" assumption did not hold: NMAE penalizes wrong-signed predictions in
proportion to their MAGNITUDE, and kappa=0.30 makes magnitudes at that tier
large enough (comparable to real effect sizes, not negligible like at
kappa=0.01) that the 34% wrong-signed fraction now contributes large errors
instead of near-zero ones. This is the same mechanism as
reports/nmae_focus_sign_diagnosis.md's original finding, now deliberately
triggered at scale by design.

**PDS**: real gain on RPE1 (0.005->0.078, clears the 2*std=0.056 bar
comfortably) but Jurkat's PDS did NOT move (0.129->0.131, within noise)
despite the |z|>3 tier's SNR jumping from ~0.17 to ~11.3 on both lines --
SNR fixing the tier's own fidelity did not translate into a Jurkat PDS gain.
Not yet explained.

**group_alloc (#3 vs #2) makes things slightly worse, not better**, on both
avg_score and NMAE -- counter to the "harmless" expectation. Plausible
explanation (not confirmed): stochastic rounding's independent per-cell
noise may have been accidentally partially cancelling wrong-signed magnitude
at the group-mean level; group_alloc's higher-fidelity allocation transmits
the wrong-signed 34% just as faithfully as the correct-signed 66%, so
higher fidelity cuts both ways here.

## Conclusion

kappa=0.30 (and almost certainly 0.50) at |z|>3 is far too aggressive --
NMAE dominates avg_score and the net effect is a large regression versus
the current baseline, not an improvement. **Do not submit this config.**
The PDS gain (real on RPE1) is not worth the NMAE cost at this kappa level.
Recommend a proper kappa sweep for the top tier (e.g. 0.02-0.15) to find
where avg_score is actually maximized, rather than the 0.01->0.30 jump
tested here -- not yet done.
