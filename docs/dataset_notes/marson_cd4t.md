# marson_cd4t (GSE314342) — dataset notes

R1 compliance record. Genome-scale CRISPRi Perturb-seq in primary human CD4+
T cells (Zhu/Dann/Pritchard/Marson, *Cell* 2026; bioRxiv 2025.12.23.696273).
MIT license. S3: `s3://genome-scale-tcell-perturb-seq/marson2025_data/`
(anonymous access OK).

We ingest the **pre-computed DE table** (`GWCD4i.DE_stats.h5ad`, 16.8 GB), not
raw counts — no reprocessing, no depth/downsample axis for this source.

## `.obs` (33,983 rows = target × culture_condition pairs)

Confirmed via `h5py` inspection (no guessing):

| column | dtype | notes |
|---|---|---|
| `target_contrast` | categorical, Ensembl (no version), e.g. `ENSG00000121410` | the perturbation target |
| `target_contrast_gene_name` | categorical, symbol, e.g. `A1BG` | same target, symbol form |
| `culture_condition` | categorical: `Rest` / `Stim8hr` / `Stim48hr` | 3 conditions |
| `ontarget_effect_size`, `ontarget_significant` | float / bool | on-target KD magnitude + call |
| `n_cells_target`, `n_guides`, `n_total_de_genes`, `n_up_genes`, `n_down_genes` | | |
| `neighboring_gene_KD` | bool | pre-flagged promoter co-repression (874/11287 in Rest) |
| `low_target_gex`, `distal_offtarget_flag` | bool | QC flags |
| `donor_correlation_*`, `guide_correlation_*` | float | replicate/guide-agreement stats |

`Rest` condition: 11,287 target rows (~11,287 unique targets — genome-scale).

## `.var` (10,282 rows = readout genes)

| column | notes |
|---|---|
| `gene_ids` | Ensembl, no version, e.g. `ENSG00000000419` — used for axis mapping |
| `gene_name` | symbol |
| `_index` | row index |

**10,111/10,282 (98.3%) map onto our canonical 18,102-gene Ensembl axis** — a
clean match, unlike the K562-essential-only source (which needed care to avoid
a 0/300 panel-overlap failure from a subset/symbol mismatch). Genes outside the
10,282-gene readout set are **not tested** here — recorded via `detected=False`
in the output parquet (R2: distinct from "tested, no effect").

## `.layers` (all `(33983, 10282)` float64, dense)

| layer | content |
|---|---|
| `log_fc` | log2 fold-change, perturbed vs control |
| `lfcSE` | standard error of `log_fc` |
| `p_value`, `adj_p_value` | Wald/DESeq2-style significance |
| `zscore` | `log_fc / lfcSE` (not independently verified, standard convention) |
| `baseMean` | control-side mean expression |

`.X` is null (`encoding-type: "null"`) — all data lives in `.layers`.

## R3 sanity — KD-sign check: **PASSES**

On-target `log_fc` (Rest condition, n=9199 targets with a mapped on-target
readout gene): **median = −2.49, 99.0% negative.** Textbook CRISPRi knockdown
— strong, unambiguous, standard direction convention (no flip needed).

(p53-module check and cross-dataset cosine vs K562 — TODO, see
`suppl_tables/K562_comparison.suppl_table.csv` which the authors provide for
exactly this comparison. CD4+ T cells are p53-wild-type primary cells, so the
RPL/RPS → CDKN1A/MDM2/GADD45A/SESN1/ZMAT3 pattern is expected to fire, same as
RPE1/HCT116/HepG2/A549/MCF7.)

## Panel coverage

**291/300 across any of the 3 conditions; 283/300 in `Rest` specifically**
(by Ensembl ID — matches by-symbol exactly, so no hidden subset mismatch).
Missing 9 in Rest: T-cell-unexpressed genes (`ABCD1, C5orf22, EEF1A2, EPHB2,
FZD2, KIF21B, LENG1, NICN1, REV1`).

## Ingestion artifact

`scripts/marson_cd4t_de_prep.py Rest` → `data/interim/marson_cd4t_rest_delta.parquet`:
one row per target, columns `target_gene` (Ensembl), `delta` (float[18102],
canonical axis, 0 where not tested), `se` (float[18102], NaN where not
tested), `detected` (bool[18102]).

Loader: `scripts/marson_cd4t_source.py::load_marson_cd4t` — same contract as
`load_gwps_bulk_k562`, with an optional `delta / (1 + lam·SE²)` precision
shrink (SE is available here, unlike the other 3 sources, which needed
`scripts/precision_se_feasibility.py` to reconstruct it).
