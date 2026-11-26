# Control-only co-expression sign prediction vs orion delta

predicted_sign(g) = -sign(r(target, g)) where r is Pearson correlation across the recipient's OWN control (NTC) cells, log1p(CPM). No perturbation data used for this signal -- production-usable for contexts A-F.

## Jurkat (122571 real-significant pairs)

- OVERALL orion: acc=0.6335, n=101012
- OVERALL coexpr: acc=0.6733, n=99497
- OVERALL combo (agree): acc=0.7661, n=57292

### By orion |z| band

| band | n | orion acc (n) | coexpr acc (n) | combo acc (n) |
|---|---|---|---|---|
| <1 | 65157 | 0.5434 (43598) | 0.6634 (43399) | 0.7057 (21915) |
| 1-2 | 28001 | 0.6413 (28001) | 0.6710 (27391) | 0.7831 (15067) |
| 2-3 | 13404 | 0.7360 (13404) | 0.6928 (13092) | 0.8371 (8319) |
| >3 | 16009 | 0.7793 (16009) | 0.6886 (15615) | 0.8058 (11991) |

### By |r| (co-expression strength) band

| band | n | orion acc (n) | coexpr acc (n) | combo acc (n) |
|---|---|---|---|---|
| <0.02 | 38380 | 0.6015 (17368) | 0.5607 (15306) | 0.6441 (8211) |
| 0.02-0.05 | 39990 | 0.6214 (39606) | 0.6546 (39990) | 0.7468 (22426) |
| 0.05-0.10 | 40622 | 0.6545 (40479) | 0.7265 (40622) | 0.8188 (24257) |
| >0.10 | 3579 | 0.6859 (3559) | 0.7608 (3579) | 0.8307 (2398) |

**KEY: |z|<1 band -- orion=0.5434 (n=43598) vs coexpr=0.6634 (n=43399)**

## RPE1 (132497 real-significant pairs)

- OVERALL orion: acc=0.5978, n=106409
- OVERALL coexpr: acc=0.5568, n=101241
- OVERALL combo (agree): acc=0.6507, n=50097

### By orion |z| band

| band | n | orion acc (n) | coexpr acc (n) | combo acc (n) |
|---|---|---|---|---|
| <1 | 73306 | 0.5367 (47218) | 0.5456 (47219) | 0.5824 (21191) |
| 1-2 | 30505 | 0.6115 (30505) | 0.5520 (27654) | 0.6661 (13726) |
| 2-3 | 14075 | 0.6677 (14075) | 0.5725 (12925) | 0.7297 (6759) |
| >3 | 14611 | 0.6995 (14611) | 0.5908 (13443) | 0.7344 (8421) |

### By |r| (co-expression strength) band

| band | n | orion acc (n) | coexpr acc (n) | combo acc (n) |
|---|---|---|---|---|
| <0.02 | 60650 | 0.5831 (37630) | 0.5014 (29394) | 0.5875 (14091) |
| 0.02-0.05 | 44530 | 0.5998 (42415) | 0.5251 (44530) | 0.6217 (21729) |
| 0.05-0.10 | 22831 | 0.6094 (21904) | 0.6243 (22831) | 0.7150 (11533) |
| >0.10 | 4486 | 0.6453 (4460) | 0.8910 (4486) | 0.9355 (2744) |

**KEY: |z|<1 band -- orion=0.5367 (n=47218) vs coexpr=0.5456 (n=47219)**

## Interpretation

**Asymmetric between lines, as hypothesized**: co-expression clearly BEATS
orion overall for Jurkat (0.673 vs 0.634) and specifically rescues the
|z|<1 band (0.543 -> 0.663, +12pt, on 43,399 pairs -- 44% of Jurkat's whole
real-significant population). For RPE-1, co-expression is WORSE than orion
overall (0.557 vs 0.598) and barely moves the |z|<1 band (+0.9pt) --
consistent with orion (epithelial HCT116/HEK293T) already transferring
reasonably to RPE-1 (also epithelial-derived) while Jurkat (suspension
T-cell) needs its own line-native signal instead of cross-line transfer.

**Bigger finding: |r| magnitude, not orion's |z|, may be the better
universal stratification variable, and it clears the 80% ceiling orion's
|z| never reached**:

| line | \|r\| band | coexpr acc | combo acc (orion+coexpr agree) | n |
|---|---|---|---|---|
| Jurkat | >0.10 | 0.7608 | **0.8307** | 3,579 / 2,398 |
| RPE1 | >0.10 | **0.8910** | **0.9355** | 4,486 / 2,744 |

RPE-1's |r|>0.10 band reaches **89.1% alone, 93.6% combined with orion
agreement** -- clearing 80% where NO orion-|z|-based stratification ever
did (best orion-|z| result across all of measurement A/B/high-z-ceiling-
search was ~78%, and it DECLINED past |z|>5-7). Jurkat's |r|>0.10 combo
also clears 80% (83.1%). **This is a new, actionable lever**: gate/weight
by |r| (control co-expression strength) instead of or alongside orion's
|z| -- worth its own tiered-kappa-style harness test, not yet done.

Coverage caveat: the >0.10 band is small (2.7-3.4% of pairs), computed here
on only 3,000 NTC cells (the eval panel's subsample) -- production has
18,400 control cells/context, so |r| estimates there should be less noisy,
if anything strengthening this signal further.
