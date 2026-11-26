# Partial SE-shrinkage vs held-out K562-Essential (dev/eval split fixed)

Targets F = 1993 (dev 999, eval 994); genes G = 7501; valid entries 99.8% (own gene excluded). GW-Q4 = top quartile of GW RMS z (n=499).
Prior: SE-quintile edges [0.009, 0.121, 0.172, 0.227, 0.304, 3.103], tau2 = [0.0023, 0.0024, 0.0, 0.0, 0.0] (from 66,476,406 GW entries of all GW perturbations except eval targets; Essential not used).
Uniform c fitted on dev: 0.2668. Own-gene KD QC over F: median -1.94, <0 for 99.3% (QC only, excluded from accuracy).

## Why the earlier baseline cosines differed (0.172 vs 0.166)

0.172 = Nadig GW vs Essential over 2,053 shared targets and 8,202 shared genes; 0.166 = the same estimate over the 1,993 targets that also have our K562 delta and only genes on our canonical axis. Different target sets, gene masks, and (because centering subtracts the across-target mean) different centering means. Below, everything uses one F, one G and one centering rule.


## dev / all (n=999)

| candidate | zeroed targets | RSE median | RSE aggregate | RSE agg, norm-matched | raw cos median | paired d raw cos vs nadig (n) | centered cos median | paired d centered cos vs nadig (n) | ident. rank raw (top1) | ident. rank centered (top1) |
|---|---|---|---|---|---|---|---|---|---|---|
| zero | 999 | 1.000 | 1.000 | n/a | n/a | n/a | n/a | n/a | 0.500 (chance) | 0.500 (chance) |
| ours (pc=1e5) | 0 | 1.379 | 1.279 | 1.403 | 0.159 | -0.0040 (999) | 0.175 | -0.0011 (999) | 0.103 (19.0%) | 0.068 (23.6%) |
| nadig (a=0) | 0 | 1.421 | 1.412 | 1.412 | 0.158 | +0.0000 (999) | 0.175 | +0.0000 (999) | 0.125 (19.4%) | 0.089 (18.8%) |
| a=0.25 | 0 | 1.196 | 1.146 | 1.411 | 0.159 | +0.0006 (999) | 0.175 | +0.0004 (999) | 0.124 (19.3%) | 0.089 (19.0%) |
| a=0.5 | 0 | 1.051 | 0.987 | 1.408 | 0.161 | +0.0016 (999) | 0.176 | +0.0010 (999) | 0.124 (19.1%) | 0.087 (19.4%) |
| a=1.0 | 0 | 0.994 | 0.990 | 1.649 | 0.097 | -0.0474 (999) | 0.082 | -0.0810 (999) | 0.119 (15.5%) | 0.137 (16.9%) |
| uniform c=0.267 | 0 | 0.980 | 0.937 | 1.412 | 0.158 | +0.0000 (999) | 0.175 | +0.0000 (999) | 0.125 (19.4%) | 0.089 (18.8%) |

## dev / GW-Q4 (n=255)

| candidate | zeroed targets | RSE median | RSE aggregate | RSE agg, norm-matched | raw cos median | paired d raw cos vs nadig (n) | centered cos median | paired d centered cos vs nadig (n) | ident. rank raw (top1) | ident. rank centered (top1) |
|---|---|---|---|---|---|---|---|---|---|---|
| zero | 255 | 1.000 | 1.000 | n/a | n/a | n/a | n/a | n/a | 0.500 (chance) | 0.500 (chance) |
| ours (pc=1e5) | 0 | 1.134 | 1.050 | 1.188 | 0.461 | -0.0047 (255) | 0.419 | -0.0001 (255) | 0.020 (36.9%) | 0.013 (42.0%) |
| nadig (a=0) | 0 | 1.214 | 1.161 | 1.161 | 0.464 | +0.0000 (255) | 0.422 | +0.0000 (255) | 0.021 (35.3%) | 0.014 (39.2%) |
| a=0.25 | 0 | 0.950 | 0.889 | 1.163 | 0.465 | +0.0011 (255) | 0.423 | +0.0009 (255) | 0.021 (35.3%) | 0.014 (39.6%) |
| a=0.5 | 0 | 0.814 | 0.767 | 1.168 | 0.468 | +0.0029 (255) | 0.426 | +0.0023 (255) | 0.021 (34.9%) | 0.014 (40.0%) |
| a=1.0 | 0 | 0.972 | 0.972 | 2.240 | 0.238 | -0.2030 (255) | 0.209 | -0.1939 (255) | 0.016 (31.0%) | 0.048 (31.8%) |
| uniform c=0.267 | 0 | 0.819 | 0.797 | 1.161 | 0.464 | +0.0000 (255) | 0.422 | +0.0000 (255) | 0.021 (35.3%) | 0.014 (39.2%) |

## eval / all (n=994)

| candidate | zeroed targets | RSE median | RSE aggregate | RSE agg, norm-matched | raw cos median | paired d raw cos vs nadig (n) | centered cos median | paired d centered cos vs nadig (n) | ident. rank raw (top1) | ident. rank centered (top1) |
|---|---|---|---|---|---|---|---|---|---|---|
| zero | 994 | 1.000 | 1.000 | n/a | n/a | n/a | n/a | n/a | 0.500 (chance) | 0.500 (chance) |
| ours (pc=1e5) | 0 | 1.403 | 1.306 | 1.430 | 0.148 | -0.0043 (994) | 0.154 | -0.0012 (994) | 0.116 (16.3%) | 0.082 (19.1%) |
| nadig (a=0) | 0 | 1.436 | 1.449 | 1.449 | 0.147 | +0.0000 (994) | 0.156 | +0.0000 (994) | 0.131 (15.5%) | 0.104 (16.6%) |
| a=0.25 | 0 | 1.213 | 1.170 | 1.447 | 0.148 | +0.0007 (994) | 0.157 | +0.0004 (994) | 0.130 (15.6%) | 0.103 (16.8%) |
| a=0.5 | 0 | 1.066 | 1.001 | 1.444 | 0.150 | +0.0019 (994) | 0.157 | +0.0010 (994) | 0.130 (15.7%) | 0.101 (17.0%) |
| a=1.0 | 1 | 0.994 | 0.990 | 1.674 | 0.093 | -0.0372 (993) | 0.078 | -0.0741 (993) | 0.115 (13.5%) | 0.126 (14.4%) |
| uniform c=0.267 | 0 | 0.985 | 0.943 | 1.449 | 0.147 | +0.0000 (994) | 0.156 | +0.0000 (994) | 0.131 (15.5%) | 0.104 (16.6%) |

## eval / GW-Q4 (n=244)

| candidate | zeroed targets | RSE median | RSE aggregate | RSE agg, norm-matched | raw cos median | paired d raw cos vs nadig (n) | centered cos median | paired d centered cos vs nadig (n) | ident. rank raw (top1) | ident. rank centered (top1) |
|---|---|---|---|---|---|---|---|---|---|---|
| zero | 244 | 1.000 | 1.000 | n/a | n/a | n/a | n/a | n/a | 0.500 (chance) | 0.500 (chance) |
| ours (pc=1e5) | 0 | 1.151 | 1.093 | 1.230 | 0.430 | +0.0006 (244) | 0.397 | +0.0034 (244) | 0.026 (29.5%) | 0.018 (31.6%) |
| nadig (a=0) | 0 | 1.284 | 1.228 | 1.228 | 0.430 | +0.0000 (244) | 0.392 | +0.0000 (244) | 0.027 (27.0%) | 0.019 (31.1%) |
| a=0.25 | 0 | 0.976 | 0.939 | 1.228 | 0.431 | +0.0011 (244) | 0.395 | +0.0009 (244) | 0.027 (27.0%) | 0.019 (31.1%) |
| a=0.5 | 0 | 0.842 | 0.800 | 1.232 | 0.432 | +0.0029 (244) | 0.397 | +0.0023 (244) | 0.027 (27.0%) | 0.019 (30.7%) |
| a=1.0 | 0 | 0.974 | 0.975 | 2.174 | 0.214 | -0.1798 (244) | 0.191 | -0.1731 (244) | 0.022 (25.4%) | 0.046 (27.9%) |
| uniform c=0.267 | 0 | 0.836 | 0.815 | 1.228 | 0.430 | +0.0000 (244) | 0.392 | +0.0000 (244) | 0.027 (27.0%) | 0.019 (31.1%) |

Notes: RSE 1.0 = as good as predicting zero. Norm-matched = one scalar per split so the candidate's total squared norm equals unshrunk Nadig's (diagnostic; cosine and ranks are scale-invariant so only RSE changes). Identification rank: mean normalized rank of the true target among all targets of the split, 0 best, 0.5 chance; an LFC-space proxy, not the production PDS. Eval rows were not used for any choice (prior, alpha, c).
