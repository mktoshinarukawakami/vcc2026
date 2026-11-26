# delta centering: fixing condition C's compositional bias

kappa=0.15, floor_mean=0.01 (applied to gate-eligible genes pre-restore), 40-pert subsample (seed 777).

## baseline (no centering, no floor) -- reproduces nmae_diagnosis_b.py

| condition | median | p5 | p95 | positive% |
|---|---|---|---|---|
| A: self OFF/delta OFF (no floor, uncentered) | -0.00472 | -0.2774 | 0.2407 | 48.23% |
| C-uncentered: self OFF/delta ON | 0.04051 | -0.5682 | 0.2823 | 63.19% |
| D-uncentered: self ON/delta ON | 0.04061 | -0.5686 | 0.2826 | 63.22% |

## centering variants WITHOUT floor (isolates centering's own effect, no floor confound)

| variant | median | p5 | p95 | positive% | cos median (before->after) | cos mean (before->after) |
|---|---|---|---|---|---|---|
| weighted_all | 0.04165 | -0.5669 | 0.2824 | 63.44% | 0.8457 -> 0.8321 | 0.8380 -> 0.8234 |
| weighted_cpm5+gate | 0.04166 | -0.5693 | 0.2821 | 63.46% | 0.8457 -> 0.8323 | 0.8380 -> 0.8236 |
| median | 0.04096 | -0.5674 | 0.2816 | 63.38% | 0.8457 -> 0.8451 | 0.8380 -> 0.8374 |
| linear | 0.04130 | -0.5671 | 0.2822 | 63.42% | 0.8457 -> 0.8387 | 0.8380 -> 0.8304 |
| linear+gate | 0.04122 | -0.5669 | 0.2825 | 63.42% | 0.8457 -> 0.8388 | 0.8380 -> 0.8305 |

## centering variants WITH floor (floor_mean=0.01, recalibrated) -- v5 candidate config

| variant | median | p5 | p95 | positive% | cos median (before->after) | cos mean (before->after) |
|---|---|---|---|---|---|---|
| weighted_all | 0.04879 | -0.4649 | 0.3194 | 66.12% | 0.8457 -> 0.8321 | 0.8380 -> 0.8234 |
| weighted_cpm5+gate | 0.04871 | -0.4646 | 0.3192 | 66.09% | 0.8457 -> 0.8323 | 0.8380 -> 0.8236 |
| median | 0.04852 | -0.4557 | 0.3206 | 66.22% | 0.8457 -> 0.8451 | 0.8380 -> 0.8374 |
| linear | 0.04858 | -0.4588 | 0.3201 | 66.14% | 0.8457 -> 0.8387 | 0.8380 -> 0.8304 |
| linear+gate | 0.04855 | -0.4595 | 0.3202 | 66.13% | 0.8457 -> 0.8388 | 0.8380 -> 0.8305 |

## floor-only, no centering (isolates the recalibrated floor_mean=0.01's own contribution)

| floor only (m=0) | 0.04817 | -0.4556 | 0.3215 | 66.03% |

## same, with self ON too (condition D-equivalent, chosen variant should confirm)

| variant | median | p5 | p95 | positive% |
|---|---|---|---|---|
| weighted_all | 0.04843 | -0.4642 | 0.3171 | 65.97% |
| weighted_cpm5+gate | 0.04836 | -0.4642 | 0.3172 | 65.96% |
| median | 0.04819 | -0.4563 | 0.3193 | 66.14% |
| linear | 0.04822 | -0.4587 | 0.3177 | 66.07% |
| linear+gate | 0.04823 | -0.4592 | 0.3175 | 66.10% |

## judgment

- **weighted_all**: median=0.04879, positive=66.12% -> does not meet target
- **weighted_cpm5+gate**: median=0.04871, positive=66.09% -> does not meet target
- **median**: median=0.04852, positive=66.22% -> does not meet target
- **linear**: median=0.04858, positive=66.14% -> does not meet target
- **linear+gate**: median=0.04855, positive=66.13% -> does not meet target