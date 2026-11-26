# Donor SVD-4 removal: source-level pre-build report (2026-10-04)


Production (build_vcc_submission_v11_topline.py line 348): `donor_svd({s: dict(d)}, perts, DONOR_SVD_K=4)` -- per source, on the matrix of that source's own covered rows among the 300 official perturbations, columns = 18533 official symbol axis, NOT centered, top-4 right singular vectors projected out.


## HCT116
- matrix donor_svd acts on: 300 targets x 18533 genes
- per-target cosine SVD-on vs SVD-off: median 0.558164, p10 0.526864, min 0.303105
- share of Frobenius energy removed by the 4 components: 69.49%


## HEK293T
- matrix donor_svd acts on: 300 targets x 18533 genes
- per-target cosine SVD-on vs SVD-off: median 0.562637, p10 0.538450, min 0.342298
- share of Frobenius energy removed by the 4 components: 68.33%


## K562
- matrix donor_svd acts on: 271 targets x 18533 genes
- per-target cosine SVD-on vs SVD-off: median 0.971542, p10 0.928387, min 0.641716
- share of Frobenius energy removed by the 4 components: 9.55%
