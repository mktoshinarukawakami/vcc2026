# Official 300-target panel coverage per source (PDS-topline 6-source design)

2026-08-30. Measured directly: for each source, `target_gene` set with
`kd_quality in {pass, fail}` (or, for K562-GWPS, the reconstructed delta
table's target set), intersected with the 300 official targets
(`data/external/vcc_2026_controls/pert_counts.csv`, all 300 symbols resolve to
Ensembl via `load_symbol_to_ensembl_reference()`).

## "measured as a perturbation" on the official 300 panel

| source | ingested screen | measured / 300 |
|---|---|---|
| Orion HEK293T | CRISPRi genome-wide (17,391 targets) | **300 / 300** |
| Orion HCT116 | CRISPRi genome-wide (17,373 targets) | **300 / 300** |
| Replogle K562 (GWPS-bulk reconstruction) | genome-wide bulk (9,853 targets) | **271 / 300** |
| Replogle K562 (essential h5ad) | essential only (1,806) | 0 / 300 |
| Replogle RPE1 | essential only (2,123) | **0 / 300** |
| Nadig Jurkat | essential only (2,126) | **0 / 300** |
| Nadig HepG2 | essential only (2,126) | **0 / 300** |
| (Jiang, any line) | ~219-gene stimulus panel | ≤ 9 / 300 |
| (vcc2025 H1) | 300-gene 10x-Flex panel | 13 / 300 |

## Genome-wide versions — do they exist?

Checked each paper's Data availability / screen design:

- **Replogle et al. 2022 (Cell, `10.1016/j.cell.2022.05.013`)** ran genome-scale
  Perturb-seq only in **K562** (genome-wide n≈9,866 + essential n≈2,057). The
  **RPE1 screen is essential-gene-only** (n≈2,393) by design — there is **no
  genome-wide RPE1 Perturb-seq dataset**. figshare+ 20029387 confirms: the only
  RPE1 file is `rpe1_raw_singlecell_01.h5ad` (essential).
- **Nadig et al. 2025 (Nature Genetics, `10.1038/s41588-025-02169-3`, GSE264667)**
  ran **"Jurkat-Essential" and "HepG2-Essential"** — 2,393 common-essential-gene
  perturbations each. Both are **essential-only**; there is **no genome-wide
  Nadig screen**. (The paper's whole point — TRADE — is transcriptome-wide
  *effect-size* estimation on essential-gene screens, not panel breadth.)

**Conclusion: 3 of the 6 sources (Replogle RPE1, Nadig Jurkat, Nadig HepG2)
supply zero delta on the official panel and cannot be fixed by ingesting a
different file — no genome-wide version was ever produced.** Only Orion×2 +
K562-GWPS supply delta. This is the same source set as submission v9.

## Design consequence (per user instruction for the 0/300 case)

The 3 essential-only lines switch from **delta supply** to **structure
estimation only**:

- **donor-side SVD (element 3)**: each essential source's own
  (≈2,300 target × gene) delta matrix contributes its top-4 gene-space
  singular directions to the set of directions projected out of the final
  300×gene delta — i.e. they estimate the "generic / shared response
  subspace" to remove, from a cell-type-diverse pool, even though they name
  none of the 300 targets.
- they do **not** enter the weighted sign vote (element 2) or the
  panel-mean fallback for any of the 300 targets.
- sign-verification (element 2, "auxiliary lines agree" clause): inapplicable
  on the official panel — the essential lines share no target with it.

**Weights are re-learned over the 3 delta-supplying sources only**
(Orion HCT116, Orion HEK293T, K562-GWPS), by leave-one-line-out CV on the
official 300 targets' genes — the harness (essential-panel) weights are not
transferable and are discarded for the real submission.

## Caveat carried forward

The harness ladder's headline gain (PDS 0.65→0.83 at "step 2, 6 sources") came
almost entirely from adding HepG2 + RPE1 as **delta suppliers** on the
essential-heavy harness panels. That specific gain **does not transfer** to the
official panel. The real submission is closer to "v9 (3-source blend) + weighted
vote + donor-SVD-4 + control-cov-20 + analytic render"; the marginal effect of
those four elements in a 3-delta-source context is not harness-validated.
