# Orion HCT116 -> HEK293T transfer hit-rate (closest-case upper bound)

150 targets simulated (NB simulation using each target's own orion delta as ground truth mean-shift + orion's own noise_model, at n=400/20k depth -- validated methodology, not independently validated for orion specifically; see module docstring).

| k | mean precision@k | mean direction_match@k |
|---|---|---|
| 10 | 0.0387 | 0.3583 |
| 30 | 0.0382 | 0.4627 |
| 100 | 0.0332 | 0.4946 |
| 300 | 0.0338 | 0.6068 |
| 1000 | 0.0318 | 0.6343 |

Compare to orion->Jurkat/RPE-1 (real ground truth): precision 7-17%, direction_match 33-57%.
