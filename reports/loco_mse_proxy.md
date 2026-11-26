# LOCO MSE-proxy measuring stick (2026-10-03)


## Item 1: baseline (current recipe: combine_vote(equal) + anti_share(0.75); donor_svd(4) SKIPPED here -- an O(T^3)-scale full SVD over genome-wide union target sets (tens of thousands of targets, per the explicit 'not just the 300 panel' instruction) is computationally intractable on this box and donor_svd is not what items 2(i)/(ii)/(iii) test; flagged rather than silently applied)


| held | n_shared | mse_proxy | c_agg | a |
|---|---|---|---|---|

| K562 | 2008 | 1.1626 | 0.1508 | 0.5983 |

| HCT116 | 18289 | 1.5382 | 0.0420 | 0.7784 |

| HEK293T | 18286 | 2.3823 | 0.0343 | 1.2168 |

| H1 | 300 | 1.5930 | 0.0814 | 0.8776 |


## Item 2(i): magnitude-scale sweep (real-LB fact: monotonic improvement up to 1.15x)


| held | scale | mse_proxy | c_agg | a |
|---|---|---|---|---|

| K562 | 0.65 | 1.0291 | 0.1504 | 0.3906 |

| K562 | 0.9 | 1.1162 | 0.1507 | 0.5392 |

| K562 | 1.0 | 1.1626 | 0.1508 | 0.5983 |

| K562 | 1.15 | 1.2445 | 0.1509 | 0.6868 |

| HCT116 | 0.65 | 1.2153 | 0.0418 | 0.5091 |

| HCT116 | 0.9 | 1.4316 | 0.0419 | 0.7018 |

| HCT116 | 1.0 | 1.5382 | 0.0420 | 0.7784 |

| HCT116 | 1.15 | 1.7193 | 0.0420 | 0.8928 |

| HEK293T | 0.65 | 1.5767 | 0.0341 | 0.7990 |

| HEK293T | 0.9 | 2.1185 | 0.0343 | 1.0983 |

| HEK293T | 1.0 | 2.3823 | 0.0343 | 1.2168 |

| HEK293T | 1.15 | 2.8270 | 0.0344 | 1.3932 |

| H1 | 0.65 | 1.2224 | 0.0813 | 0.5736 |

| H1 | 0.9 | 1.4697 | 0.0814 | 0.7911 |

| H1 | 1.0 | 1.5930 | 0.0814 | 0.8776 |

| H1 | 1.15 | 1.8038 | 0.0815 | 1.0069 |


monotonic non-increasing (0.65->1.15) per line: {'K562': False, 'HCT116': False, 'HEK293T': False, 'H1': False}


## Item 2(ii): source-agreement weighting (potato gratin's mechanism) -- real-LB fact: WORSE than baseline


| held | baseline mse_proxy | agreement-weighted mse_proxy | worse? |
|---|---|---|---|

| K562 | 1.1626 | 1.1704 | True |

| HCT116 | 1.5382 | 1.5477 | True |

| HEK293T | 2.3823 | 2.3995 | True |

| H1 | 1.5930 | 1.5832 | False |


## Item 2(iii): pc1e6-direction + pc1e5-magnitude hybrid vs pc1e5 alone


| held | pc1e5-alone mse_proxy | hybrid mse_proxy | better? |
|---|---|---|---|

| K562 | 1.1626 | 1.1853 | False |

| HCT116 | 1.5382 | 1.5799 | False |

| HEK293T | 2.3823 | 2.5244 | False |

| H1 | 1.5930 | 1.6267 | False |


## Validation summary

(i) monotonic 0.65->1.15: {'K562': False, 'HCT116': False, 'HEK293T': False, 'H1': False}

(ii) agreement-weighting worse: {'K562': True, 'HCT116': True, 'HEK293T': True, 'H1': False}

(iii) hybrid beats pc1e5-alone: {'K562': False, 'HCT116': False, 'HEK293T': False, 'H1': False}
