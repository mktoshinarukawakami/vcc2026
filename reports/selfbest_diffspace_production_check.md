# Self-best (IPF) difference-space pseudobulk cosine, production scale (context A, 2026-09-28)

Recipe: D_final (3-source ratio-weighted, z-ramp+clip+promoter-override) + anti_share(lambda=0.75) for pseudobulk target -- the actual "initial d" self-best recipe, CPM=0.6, pseudobulk=0.2.

diff-space pseudobulk cosine (n=300): min=0.989778 p10=0.999422 median=0.999960

corr(cosine, |D_pb| post-anti_share) = -0.3334
corr(cosine, |D_final| pre-anti_share/CPM) = -0.3322

### Cosine by |D_pb| quartile (weakest -> strongest)
  Q1 (|D_pb| 0.593-1.103): cosine min=0.9999 median=1.0000
  Q2 (|D_pb| 1.103-1.453): cosine min=0.9995 median=1.0000
  Q3 (|D_pb| 1.454-1.688): cosine min=0.9958 median=0.9999
  Q4 (|D_pb| 1.691-5.000): cosine min=0.9898 median=0.9998

### Worst 15 targets
  MARCKSL1       cosine=0.989778 |D_pb|=1.8850 |D_final|=1.8850
  TWF2           cosine=0.990816 |D_pb|=2.6114 |D_final|=2.6114
  FXYD5          cosine=0.992450 |D_pb|=2.2031 |D_final|=2.2031
  ZNF32          cosine=0.992543 |D_pb|=2.9012 |D_final|=2.9012
  TAF15          cosine=0.994376 |D_pb|=2.3161 |D_final|=2.3161
  BRD1           cosine=0.995564 |D_pb|=3.1562 |D_final|=3.1562
  MTA1           cosine=0.995615 |D_pb|=1.7836 |D_final|=1.7836
  HDAC1          cosine=0.995818 |D_pb|=1.5418 |D_final|=1.5418
  ZNF22          cosine=0.995898 |D_pb|=1.8283 |D_final|=1.8283
  MAP2K2         cosine=0.997199 |D_pb|=1.7928 |D_final|=1.7928
  SSR4           cosine=0.997656 |D_pb|=2.0492 |D_final|=2.0492
  ANKRD52        cosine=0.998041 |D_pb|=3.0656 |D_final|=3.0656
  C5orf22        cosine=0.998401 |D_pb|=3.7244 |D_final|=3.7244
  KHSRP          cosine=0.998404 |D_pb|=1.8405 |D_final|=1.8405
  SMARCA5        cosine=0.998610 |D_pb|=1.4980 |D_final|=1.4980
