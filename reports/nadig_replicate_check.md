# Same-estimator replicate check: Nadig K562-GenomeWide vs K562-Essential

Shared perturbations: 2053; shared measured genes: 8202; valid (both LFC and SE finite, own gene excluded) entries: 99.8%. Strength quartiles = Essential-side RMS z per target (the held-out side), so GW noise does not choose the bins.

## 1. Per-target agreement (cosine, median)

| GW estimate | quartile | raw cosine | centered cosine | raw cosine, non-zero targets only (n) | relative squared error vs Essential, median |
|---|---|---|---|---|---|
| Nadig GW LFC (unshrunk) | all | 0.158 | 0.172 | 0.158 (2053/2053) | 1.419 |
| Nadig GW LFC (unshrunk) | Q1 | 0.035 | 0.098 | 0.035 (514/514) | 1.453 |
| Nadig GW LFC (unshrunk) | Q2 | 0.108 | 0.135 | 0.108 (513/513) | 1.459 |
| Nadig GW LFC (unshrunk) | Q3 | 0.245 | 0.219 | 0.245 (513/513) | 1.446 |
| Nadig GW LFC (unshrunk) | Q4 | 0.477 | 0.424 | 0.477 (513/513) | 1.079 |
| Nadig GW, SE-shrunk (per-target tau2) | all | 0.088 | 0.209 | 0.310 (1086/2053) | 1.000 |
| Nadig GW, SE-shrunk (per-target tau2) | Q1 | 0.000 | 0.189 | 0.051 (37/514) | 1.000 |
| Nadig GW, SE-shrunk (per-target tau2) | Q2 | 0.053 | 0.165 | 0.146 (261/513) | 1.000 |
| Nadig GW, SE-shrunk (per-target tau2) | Q3 | 0.250 | 0.230 | 0.294 (379/513) | 0.958 |
| Nadig GW, SE-shrunk (per-target tau2) | Q4 | 0.488 | 0.435 | 0.530 (409/513) | 0.817 |
| Nadig GW, SE-shrunk (tau2 per SE quintile, pooled) | all | 0.154 | 0.141 | 0.154 (2053/2053) | 0.991 |
| Nadig GW, SE-shrunk (tau2 per SE quintile, pooled) | Q1 | 0.029 | 0.064 | 0.029 (514/514) | 1.045 |
| Nadig GW, SE-shrunk (tau2 per SE quintile, pooled) | Q2 | 0.107 | 0.113 | 0.107 (513/513) | 1.014 |
| Nadig GW, SE-shrunk (tau2 per SE quintile, pooled) | Q3 | 0.242 | 0.218 | 0.242 (513/513) | 0.949 |
| Nadig GW, SE-shrunk (tau2 per SE quintile, pooled) | Q4 | 0.438 | 0.390 | 0.438 (513/513) | 0.834 |

Pooled tau2 by SE quintile (Q1 = most precise): 0.0115, 0.0191, 0.0238, 0.0305, 0.0000; median shrink factor 0.370. Paired centered-cosine change vs unshrunk: median -0.021, improved for 31.7% of targets.

Per-target-tau2 variant: beta * tau2/(tau2+SE^2), tau2 per target by method of moments on that target's own GW genes (Essential never used). tau2 median 0.0009; median shrink factor over valid entries 0.024; targets with tau2=0 (shrunk to 0 entirely): 967.
Paired change in centered cosine (shrunk - unshrunk): median +0.023, improved for 68.3% of targets.


### Same 1993 targets: our production K562 delta vs Nadig GW, both against Nadig Essential

| estimate | quartile | raw cosine | centered cosine | raw cosine, non-zero (n) | relative squared error |
|---|---|---|---|---|---|
| ours (GWPS-bulk recon, pc=1e5) | all | 0.151 | 0.162 | 0.151 (1993/1993) | 1.393 |
| ours (GWPS-bulk recon, pc=1e5) | Q1 | 0.030 | 0.086 | 0.030 (491/491) | 1.451 |
| ours (GWPS-bulk recon, pc=1e5) | Q2 | 0.102 | 0.128 | 0.102 (502/502) | 1.463 |
| ours (GWPS-bulk recon, pc=1e5) | Q3 | 0.239 | 0.216 | 0.239 (501/501) | 1.394 |
| ours (GWPS-bulk recon, pc=1e5) | Q4 | 0.464 | 0.413 | 0.464 (499/499) | 1.037 |
| Nadig GW LFC | all | 0.154 | 0.166 | 0.154 (1993/1993) | 1.426 |
| Nadig GW LFC | Q1 | 0.035 | 0.094 | 0.035 (491/491) | 1.458 |
| Nadig GW LFC | Q2 | 0.104 | 0.130 | 0.104 (502/502) | 1.462 |
| Nadig GW LFC | Q3 | 0.237 | 0.215 | 0.237 (501/501) | 1.454 |
| Nadig GW LFC | Q4 | 0.468 | 0.413 | 0.468 (499/499) | 1.113 |

## 2. SE calibration across screens

z_diff = (LFC_gw - LFC_ess)/sqrt(SE_gw^2+SE_ess^2) over valid entries: sd 1.023, robust sd (1.4826*MAD) 0.980, |z_diff|>3 0.0068 (N(0,1): 0.0027).
Robust sd by combined-SE quintile (Q1 = most precise): Q1 1.10, Q2 1.00, Q3 0.96, Q4 0.93, Q5 0.90
sd > 1 mixes real between-screen differences (different experiment/timepoint) with SE miscalibration; it is an upper bound on miscalibration, not a measurement of it.
