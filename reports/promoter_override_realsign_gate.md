# Promoter-override real-sign gate (2026-09-15)

66 official-panel (target, gene) pairs. Gate = real Orion HCT116 AND HEK293T raw delta (pc=100000, pre-vote/clip/shrink) both < 0.

- 66/66 pairs have both Orion HCT116 and HEK293T real coverage
- **gate PASS: 47/66** (71.2%)
- **gate FAIL: 19/66** (28.8%) -- these would be DROPPED from the override under the gate

## Dropped pairs (fail the gate)

  - C5orf22 -> DROSHA  dist=91bp  HCT116=+0.043  HEK293T=-0.839
  - CLCN6 -> MTHFR  dist=359bp  HCT116=-0.047  HEK293T=+0.149
  - DNTTIP1 -> WFDC3  dist=22bp  HCT116=-1.853  HEK293T=+1.010
  - GLYR1 -> UBN1  dist=623bp  HCT116=-0.101  HEK293T=+0.125
  - HOMEZ -> BCL2L2  dist=1006bp  HCT116=+0.063  HEK293T=-0.119
  - MLLT10 -> SKIDA1  dist=1722bp  HCT116=+0.463  HEK293T=-1.272
  - PSMB9 -> PSMB8  dist=543bp  HCT116=-6.063  HEK293T=+0.082
  - RAB5A -> EFHB  dist=72bp  HCT116=-2.483  HEK293T=+0.209
  - RNF10 -> COQ5  dist=954bp  HCT116=-0.080  HEK293T=+0.158
  - SLC39A1 -> CREB3L4  dist=650bp  HCT116=-0.509  HEK293T=+0.024
  - STK3 -> OSR2  dist=1576bp  HCT116=+0.891  HEK293T=-0.149
  - TRIM35 -> PTK2B  dist=210bp  HCT116=-0.303  HEK293T=+0.166
  - TRMT1 -> NACC1  dist=705bp  HCT116=-0.130  HEK293T=+0.058
  - TWF2 -> PPM1M  dist=1029bp  HCT116=+0.459  HEK293T=-1.029
  - ZC3HAV1 -> TTC26  dist=1622bp  HCT116=+0.125  HEK293T=-0.085
  - ZNF514 -> ZNF2  dist=236bp  HCT116=+0.203  HEK293T=-0.188
  - ZNF526 -> DEDD2  dist=152bp  HCT116=-0.026  HEK293T=+0.057
  - ZNF627 -> ELOF1  dist=144bp  HCT116=+0.001  HEK293T=+0.028
  - ZRANB3 -> R3HDM1  dist=237bp  HCT116=-0.744  HEK293T=+0.003

## Independent validation: K562-GWPS raw sign (uncorrelated real source)

K562-GWPS/Orion same-target cosine is ~0 dataset-wide (reports/k562_gwps_health.md) -- an independent check, not circular.

- **gate PASS** (n=40): K562-GWPS also negative for 60.0% of pairs, median K562 delta -0.463
- **gate FAIL** (n=17): K562-GWPS also negative for 35.3% of pairs, median K562 delta +0.000

## Verdict

Gate drops 19/66 pairs (28.8%) from the current 66-pair override. Independent K562-GWPS validation confirms it: gate-PASS pairs are K562-negative 60.0% of the time vs gate-FAIL only 35.3% -- a real, substantial gap on a source uncorrelated with Orion (same-target cosine ~0). **Recommend applying the gate to production**: filter promoter_neighbour_pairs.csv on orion_gate_pass before scripts/apply_promoter_override.py, dropping the 19 TSS-distance-only false positives.
