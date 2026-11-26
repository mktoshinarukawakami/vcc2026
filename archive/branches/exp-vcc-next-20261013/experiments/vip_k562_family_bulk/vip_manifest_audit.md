# VIPerturb-seq K562 — manifest / provenance audit (no RDS fetched), 2026-10-13

## Source

- Zenodo record 10.5281/zenodo.18460279, "Genome-wide single-cell perturbation screens with VIPerturb-seq",
  Bradu, Blair, Grabski, Mascio, Lee, McCormick, **Satija** (published 2026-02-02). Licence **CC BY 4.0**.
- Files (sizes from the Zenodo API; md5 published per file). **Total 16.11 GiB (≈ 17.3 GB)**. The "5.2 TB" seen on
  the page is download/usage volume, not data size (API stats: 4,095 downloads).

| file | size | md5 | content (record description) |
|---|---|---|---|
| genome_wide_binA.RDS | 3.314 GiB | 31d690848cb1d93e04c9bce0c0ad3726 | Seurat: transcriptome + guide barcodes, **all non-targeting cells** + a random subset of perturbations |
| genome_wide_binB.RDS | 3.522 GiB | 0b24448645231da466b9059dcc7f3c43 | same, another subset |
| genome_wide_binC.RDS | 2.688 GiB | af9e5908510f6765863d728f5ef18595 | same, another subset |
| genome_wide_filtered.rds | 3.363 GiB | ac52c41233fc7a5a5c3810e0a075007f | 6,724 perturbations with fingerprints passing filtering |
| genome_wide_manifest.txt | 399 KB | c095c8f2d16136753c22ef5d9b30a22b | which perturbation is in which object |
| vimentin_screen.rds, multimodal_cell_line_mixing_pilot.rds | 1.75 / 1.47 GiB | — | other experiments, not needed |

Fetched so far: **only** `genome_wide_manifest.txt` (md5 verified; sha256
`753a9215bfd693e8b5af47e4312bf53c5c7bae1f6625e463bd61dffb6354417b`), to `data/raw/vip_k562/`.

## Manifest content

- Columns: `gene, cell_count, file, is_in_filtered_obj`. 18,888 rows; target names are **gene-level symbols**
  (not guides). One special row `NO-TARGET`: 7,949 cells, present in partA, partB and partC and in the filtered
  object.
- Cells per bin (perturbed): partA 321,022 (5,667 targets, median 54), partB 341,182 (6,610, median 49),
  partC 260,531 (6,611, median 36). Filtered object: 6,727 entries flagged.
- **VCC 300 overlap: 300/300 in the manifest** (partA 110, partB 96, partC 94); **284 with ≥ 20 cells**
  (median 47). <20 cells: AKIRIN1, DHX35, EPC2, GPATCH8, HMGN3, LENG1, PAPOLA, PATL1, PDK3, POR, TFCP2, TMEM209,
  TRIM35, UNK, ZHX3, ZNF410. Only 124 of the 300 are in the filtered object.
- All 29 VCC targets that Replogle K562 GW lacks are in the manifest (any bin).

## Gates (download-start gates of the experiment)

| gate | status |
|---|---|
| VCC target overlap ≥ 180 | **PASS** for the bin objects (300); FAIL for the filtered object alone (124) |
| quality/cell-count pass ≥ 150 | **PASS** (284 with ≥ 20 cells; guide-quality filter not yet checked — needs the objects) |
| official genes ≥ 90% (or DE-test genes ≥ 95%) measured | likely PASS: the export's gene list (19,068 symbols, from the filtered object) covers 18,111/18,533 official symbols (97.7%); to be confirmed on the bin objects |
| only the needed files can be fetched | partly: the 3 bins (9.5 GiB) are needed for all 300 targets + NTC; an RDS cannot be read partially, each object must be loaded whole |
| estimated peak RSS ≤ 22 GB | **uncertain / likely FAIL**: each bin holds ~270–350k cells × 19,068 genes (filtered object: 326,247 cells per the export log). At ~4–5k detected genes per cell that is ~1.2–1.6e9 non-zeros ≈ 15–20 GB as a dgCMatrix in R, before R's copy overhead. Needs a measured test (load one bin, watch RSS) |
| fits on disk | PASS (9.5 GiB; 648 GB free) |
| tooling | **R is not installed now** (it was installed via apt on 8/23 for the jiang RDS and is gone). Reading needs `r-base-core` + `SeuratObject` → `sudo apt-get` (needs your OK) |
| licence | CC BY 4.0, citation: Bradu et al., "Genome-wide single-cell perturbation screens with VIPerturb-seq" (preprint), Zenodo 10.5281/zenodo.18460279 |
| contains hidden/held-out VCC data | no indication: a K562 screen from the Satija lab, published 2026-02-02, unrelated to the VCC contexts |

## Next step (not started)

1. Your OK to install R + SeuratObject (sudo apt).
2. Fetch **one** bin (partA, 3.3 GiB, md5-checked), load it in R once, record peak RSS. If > 22 GB, stop: VIP is
   not usable on this machine. If ≤ 22 GB, export per-target pseudobulk counts (sum over cells) + NTC pseudobulk to
   mtx/parquet and drop the RDS from memory; repeat for B and C.
3. Only then compute the Replogle comparison (centered cosine, top-quartile, top-100 sign agreement, norm vs
   cell count) on raw-count pseudobulks processed exactly like Replogle (CPM + pseudocount).
