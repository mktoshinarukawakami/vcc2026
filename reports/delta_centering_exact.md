# Exact per-cell, touched-subset-only renormalization

kappa=0.15, floor_mean=0.01, 40-pert subsample (seed 777).

| condition | median | p5 | p95 | positive% |
|---|---|---|---|---|
| A: self OFF/delta OFF, no floor | -0.004315 | -0.2781 | 0.2389 | 48.37% | **PASS**
| C: self OFF/delta ON, no floor | 0.040321 | -0.5714 | 0.2808 | 63.07% |
| D: self ON/delta ON, no floor | 0.040590 | -0.5714 | 0.2817 | 63.19% |
| C: self OFF/delta ON, with floor | 0.047803 | -0.4596 | 0.3186 | 65.84% |
| D: self ON/delta ON, with floor | 0.047935 | -0.4622 | 0.3193 | 65.97% |