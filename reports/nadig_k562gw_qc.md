# Nadig et al. 2025 K562-GenomeWide DE summary statistics: extraction + QC

Source: figshare 10.6084/m9.figshare.29498366 (CC BY 4.0), files 56075999 (Log2FoldChange) and 56075993 (lfcSE), md5-verified on download. Estimator: DESeq2 on pseudobulk (authors' TRADEtools vignette: example objects are `results_pseudobulk` DESeq2 outputs; SE calibration checked by the authors with a non-parametric bootstrap). Pseudobulk unit, covariates, gene filtering and whether LFC shrinkage was applied are in the paper's Methods (paywalled; not confirmed here).

## 1. Dimensions and IDs

- 8248 measured genes x 9866 perturbations; LFC and SE files have identical row and column order (asserted).
- Row IDs: 8248/8248 start with ENSG, 0 carry a version suffix, 0 duplicates. Columns: gene symbols, 0 duplicates.
- Stored as float32 parquet in data/interim/nadig_de/ (897 MB for the pair); raw gz 1.27 GB.

## 2. Overlap

- Measured genes on the official 18,533 axis (via symbol->Ensembl): 7541/18102 (41.7%); the remaining official genes have no estimate (must be masked, not zero-filled -- CLAUDE.md R2).
- Panel targets with a perturbation column: 272/300. Missing: ABCD1, CAPRIN2, EPHB2, HEATR6, KIF21B, MAPK7, MLKL, NICN1, PARP3, PBLD, PDK3, PHF11, PSMB9, RAB11FIP5, SEMA4F, SLC44A1, SNN, SOCS5, SPATA20, TAF4, TBC1D19, TDRD7, TESK2, TMEM104, TMEM79, TTBK2, TXNDC16, ZC2HC1A

## 3. Missingness

- LFC NA: 0.1020% of entries; SE NA: 0.1020%; LFC-NA and SE-NA coincide in 100.0000% of entries.
- Per perturbation NA fraction: median 0.0000, p90 0.0001, max 1.0000; perturbations with >10% NA: 17.
- Genes NA in every perturbation: 0.

## 4. SE and z

- SE: median 0.199, p10 0.088, p90 0.389, p99 0.787; SE<=0: 0.
- |z|>3 among valid entries: 0.0113 (null expectation 0.0027); |z|>5: 0.00187.
- |LFC| p99 0.903, max 5.62.

## 5. CRISPRi knockdown check (target's own gene, panel targets)

- Own gene measured for 220/272 panel targets. Self LFC median -2.512 (p10 -3.619, p90 -1.334); self z median -4.9; self LFC < 0 for 99.5%; < -0.5 for 97.3%. **PASS** (CLAUDE.md R3: median must be strongly negative).

## 6. Agreement with our current K562 delta (production loader, pc=1e5)

- 271 panel targets in both; 7541 shared genes (own gene excluded per target).
- Per-target cosine: raw median 0.931 (p10 0.842, p90 0.949); across-target-centered median 0.943 (p10 0.872, p90 0.956).
- Spearman of per-target vector norms (ours vs Nadig LFC): 0.996.
- Same underlying screen (Replogle 2022 GW), different estimators: this measures how much our bulk-file reconstruction agrees with a DESeq2 estimate of the same thing; it is not an independent replicate.

## 7. Follow-up: is each target's LFC norm signal or noise? (reports/nadig_k562gw_signal_share.csv)

- Per target, sum(LFC^2) vs sum(SE^2) over its measured genes (own gene excluded): sum(SE^2) >= sum(LFC^2) for
  81% of all perturbations and 84% of panel targets.
- That is NOT evidence that SEs are badly wrong: over 12.4M entries of 1,500 random perturbations, median |z| is
  0.661 (null 0.674) and mean z^2 is 1.161 (1.034 trimmed at |z|<4). By SE quintile, median |z| goes 0.738 (most
  precise) -> 0.619 (least precise): SEs run ~8% conservative at low expression, slightly anti-conservative (or
  signal-enriched) at high expression. The SE^2-weighted sum is dominated by the low-expression, high-SE genes,
  which is why the per-target "signal share" comes out negative; it is not usable as a per-target noise metric.
- Panel targets: Spearman(LFC norm, SE norm) = 0.966; Spearman(LFC norm, fraction |z|>3) = -0.088. Per-target
  norm ordering is set by the noise level (SE), not by how many genes respond. Norm quartiles Q1-Q4 all have
  ~0.4% of genes at |z|>3.
- Consequence for shrinkage: a per-target method-of-moments prior (mean(LFC^2 - SE^2)) collapses to ~0 for most
  targets; any SE-based shrinkage needs a prior pooled across targets (e.g. by SE/expression bin) and a check of
  SE calibration on a held-out replicate before use (scripts/nadig_replicate_check.py).
