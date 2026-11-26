# LOCO c_agg measuring stick + items 2-6 (2026-10-03)


## Baseline (pc1e5, combine_vote+anti_share(0.75), no donor_svd)


| held | n_shared | c_agg | a |
|---|---|---|---|

| K562 | 2008 | 0.1508 | 0.5983 |

| HCT116 | 18289 | 0.0420 | 0.7784 |

| HEK293T | 18286 | 0.0343 | 1.2168 |

| H1 | 300 | 0.0814 | 0.8776 |


## Item 1: c_agg validation against real-LB-backed-out facts


| held | pc1e6-alone | pc1e5-alone(baseline) | hybrid(dir=pc1e6,mag=pc1e5) | agreement-weighted | (A)hybrid>pc1e6? | (B)agreement<baseline? | (C)pc1e5>pc1e6? |
|---|---|---|---|---|---|---|---|

| K562 | 0.1641 | 0.1508 | 0.1479 | 0.1673 | False | False | False |

| HCT116 | 0.0391 | 0.0420 | 0.0417 | 0.0539 | True | False | True |

| HEK293T | 0.0323 | 0.0343 | 0.0330 | 0.0445 | True | False | True |

| H1 | 0.0871 | 0.0814 | 0.0810 | 0.1024 | False | False | False |


## donor_svd(4) stratified-2000 sanity check


| held | no-svd (full) | no-svd (stratified-2000 only) | +donor_svd (stratified-2000) |
|---|---|---|---|

| K562 | 0.1508 | 0.1509 | 0.1006 |

| HCT116 | 0.0420 | 0.0376 | 0.0097 |

| HEK293T | 0.0343 | 0.0220 | 0.0045 |

| H1 | 0.0814 | 0.0814 | 0.0778 |


## Item 4: leave-one-mechanism-out ablation (c_agg) -- MOST IMPORTANT TABLE


ctrl_cov_deflate(k=20) and z-ramp are not in this LOCO recipe to begin with (need real per-cell data / actual rendering) -- their rows report baseline==ablated (N/A), not a real test.


| held | current recipe | no clip | no pc-shrink | no anti_share | ctrl_cov_deflate(N/A) | z-ramp(N/A) | +donor_svd(strat) | simple average |
|---|---|---|---|---|---|---|---|---|

| K562 | 0.1508 | 0.1508 | 0.1156 | 0.1500 | N/A | N/A | 0.1006 | 0.1504 |

| HCT116 | 0.0420 | 0.0420 | 0.0449 | 0.0423 | N/A | N/A | 0.0097 | 0.0433 |
