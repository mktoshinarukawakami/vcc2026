# GSE314342 — genome-scale CRISPRi Perturb-seq in primary human CD4+ T cells

Zhu / Dann / Pritchard / Marson, *Cell* 2026. bioRxiv 2025.12.23.696273.
License **MIT** (permissive — no R5 concern). Suspension lineage, genome-scale
CRISPRi — the missing non-adherent genome-wide source (closest analogue to
context A = Jurkat).

## Panel coverage — 291 / 300 ✅

| condition | panel targets covered |
|---|---|
| any of the 3 conditions | **291 / 300** |
| Rest | 283 / 300 |
| Stim8hr | 287 / 300 |
| Stim48hr | 284 / 300 |

9 panel genes absent (not expressed in CD4+ T cells → not in the library):
`ABCD1, C5orf22, EEF1A2, EPHB2, FZD2, KIF21B, LENG1, NICN1, REV1`.

~11,500 unique target genes total. median 539 cells/target, median 2 guides/target.

## Data format / size (S3: `s3://genome-scale-tcell-perturb-seq/marson2025_data/`, anon access OK)

| file | size | use |
|---|---|---|
| **`GWCD4i.DE_stats.h5ad`** | **16.8 GB** | 33,983 (target×condition) × **10,282 readout genes**; layers: log2FC, p, p_adj, **z-score, SE**. Pre-computed DE — directly ingestible, no cell reprocessing. |
| `GWCD4i.pseudobulk_merged.h5ad` | 44.6 GB | by guide/donor/condition, 18,129 genes — only if we want our own DE recipe |
| `GWCD4i.DE_stats.by_guide.h5mu` | 29.4 GB | per-guide DE |
| `suppl_tables/DE_stats.suppl_table.csv` | 7.3 MB | **already downloaded** (`data/raw/marson_cd4t/`) — the `.obs` (target list, n_cells, n_guides, on-target effect, neighbouring-gene-KD flag) |
| `suppl_tables/sgrna_library_metadata.suppl_table.csv` | ~? | guide sequences + genomic positions + nearby genes at 2/10/20/30 kb (promoter-override fuel) |
| `D{1-4}_{Rest,Stim8hr,Stim48hr}.assigned_guide.h5ad` | ~120–170 GB **each** | raw cells — do NOT download (1.7 TB) |

Disk: `DE_stats.h5ad` (16.8 GB) → `data/` ~175 GB, under the 200 GB stop-line.

## Assessment

- **Coverage is excellent (291/300)** — clears the "decide after coverage" gate.
- Readout axis is 10,282 genes (~55% of our 18,533). For the ~8k untested genes
  it contributes nothing, but those are low-expression in T cells and mostly
  below our 5-CPM gate anyway.
- Vehicle: `GWCD4i.DE_stats.h5ad` — has log2FC + **SE** per (target, condition),
  so it also feeds the shelved precision-shrinkage idea (`D/(1+lam·SE²)`).
- Condition choice: "Rest" is the cleanest unstimulated analogue; could also
  blend all 3 or pick per-context.
- As a 4th vote source it changes `combine_vote` from 3→4 sources — unanimous
  tiers rebalance; needs a fresh weight/vote check.

**Recommendation: ingest.** Download `DE_stats.h5ad` (16.8 GB) + the sgRNA
metadata csv, adapt to the `de_tables` schema at the "Rest" condition first,
run the R3 sanity checks (KD sign, p53 module — K562 comparison table is
provided for the cross-dataset cosine check), then wire as a 4th source behind
a flag and sweep the vote weights.

## Ingestion — in progress (2026-09-11)

- **Step 4 (panel overlap, BY ENSEMBL) confirmed: 291/300.** By-symbol also
  291/300 — the K562 "essential-only → 0/300" failure does not recur (this is
  the full genome-scale screen). Missing 9 = the T-cell-unexpressed genes.
- **R3 KD-sign (pre-check on `DE_stats.suppl_table.csv`): PASSES.**
  `ontarget_effect_size` for CRISPRi targets is strongly negative (sig examples
  −40 to −58; even the least-negative "most-positive" targets are −0.07 to
  −0.23). Standard direction, no flip needed.
- Panel targets in "Rest" (283): median 5 DE genes, 145/283 have ≥5 — about
  half the panel has a real transcriptional signature in resting CD4 T cells.
- `neighboring_gene_KD` pre-flagged for 874 targets — cross-check for the
  promoter override.
- Download: `aws s3 cp --no-sign-request` at ~3 MB/s → `data/raw/marson_cd4t/`.
- Scripts ready: `scripts/marson_cd4t_de_prep.py` (prep → canonical-axis delta +
  SE table), `scripts/marson_cd4t_source.py` (`load_marson_cd4t` loader, with
  optional `delta/(1+lam·SE²)` precision-shrink), `scripts/marson_source_sweep.py`
  (3src vs 4src harness verification: 6 metrics + model-sig sign-accuracy,
  Jurkat-gain vs RPE1-gain, equal weights only).

