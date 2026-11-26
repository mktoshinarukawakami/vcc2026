# Bidirectional ridge-transfer blend -- sign-accuracy validation (no render)

pc=100000, shrink=0.6, clip x1.0, k_proj=512, rank sweep at best w.
Truth = each held-out line's own real DE (`de.parquet`), p_adj<0.05 genes.


## Jurkat  (153 panel targets have real DE; fit on 17203 shared)

| rank | w | sign acc | coverage | (2·acc−1)·cov |
|---|---|---|---|---|
| 128 | 0.0 | 0.5815 | 1.0000 | 0.1629 |
| 128 | 0.25 | 0.5821 | 1.0000 | 0.1643 |
| 128 | 0.5 | 0.5814 | 1.0000 | 0.1629 |
| 128 | 0.75 | 0.5796 | 1.0000 | 0.1591 |
| 64 | 0.25 | 0.5819 | 1.0000 | 0.1638 |
| 256 | 0.25 | 0.5822 | 1.0000 | 0.1645 |

## RPE1  (152 panel targets have real DE; fit on 17209 shared)

| rank | w | sign acc | coverage | (2·acc−1)·cov |
|---|---|---|---|---|
| 128 | 0.0 | 0.5709 | 1.0000 | 0.1417 |
| 128 | 0.25 | 0.5714 | 1.0000 | 0.1427 |
| 128 | 0.5 | 0.5717 | 1.0000 | 0.1434 |
| 128 | 0.75 | 0.5714 | 1.0000 | 0.1429 |
| 64 | 0.5 | 0.5717 | 1.0000 | 0.1434 |
| 256 | 0.5 | 0.5719 | 1.0000 | 0.1437 |

## Verdict

**The blend produces no meaningful sign-accuracy improvement.** Best case is
+0.0008 (RPE1, w=0.5) -- ~1 gene in 1250, within noise. rank 64/128/256 differ
by <0.0003 (map signal is low-rank, as the held-out R^2 already showed:
0.23-0.34 flat across rank).

There is a faint, *consistent* shape: w=0.25-0.5 >= w=0 on both lines, and
w=0.75 is clearly worst on both (Jurkat -0.0019, RPE1 -0.0003 vs its own
w=0.5). "A little blend neutral-to-slightly-positive, too much blend hurts" --
directionally an interior optimum, but the magnitude is negligible.

**Does NOT reproduce the external memo's +0.0059-0.0080 avg_score gain.**
Caveats on why the proxy might miss it:
1. Sign accuracy is one component; the memo's gain could sit entirely in PDS
   (does the blend make the 300 profiles more mutually distinguishable?) or in
   FID/coverage -- neither measured here.
2. Our pipeline runs donor-SVD-4 + 3-source vote (K562 equal weight) +
   ctrl-cov-deflate-20 before the sign is read. Donor-SVD already denoises each
   source; the ridge map (held-out R^2 ~0.3) is likely partly redundant with it
   and diluted by K562's vote.
3. The memo blends into its own (possibly 2-source / differently weighted)
   pipeline and recomputes confidence bins there.

**Not adopted on this evidence.** The full-harness avg_score confirmation
(which would catch a PDS/coverage benefit) is blocked by this box: scanpy
scoring is ~20 min/run; the pdex-accelerated path (`.venv-ce`, ready) needs the
eval bundles rebuilt with pdex first (bundle enforces DE-backend consistency).
Next cheap step if pursued: measure pairwise-cosine of the 300 blended profiles
per w (the PDS proxy from `pc_collapse_cosine.py`).
