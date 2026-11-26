# cd4_bulk_w05 — matched local-PDS veto test (weight 0.5 only), 2026-10-13

**Verdict: FAIL → cd4_bulk_w05 closed_rejected.** No D matrix, render, prep or submission was made.

## Setup
- Harness: `data/interim/eval_bundle_v2/{Jurkat,RPE1}` (185 / 186 targets, real held-out cells + bundle), cell-eval2
  `vcc2026` preset, pdex backend. Code: `scripts/cd4_matched_veto.py` (copied from the 2026-09-27
  `pb_cd4_source_gate_check.py`; only the CD4 addition differs).
- Parent = the 9/27 baseline path: CPM D = `build_D_variant('v5_k562w3')` (K562 3 : HCT116 1 : HEK293T 1, pc 1e5),
  z-ramp (fast), clip, promoter override; pb = anti_share(0.75) of the same D. Seed 111101.
- Candidate = the parent with **one change**: the CD4 source added to the pb-side vote at weight 0.5. CPM D identical.
- CD4 processing identical to the other sources: Rest keep_for_DE pseudobulk rows → cell-weighted CPM, total_t,
  pooled non-targeting control → pseudocount shrinkage (pc 1e5, the harness PC) → log2 ratio → local axis → donor
  SVD-4 → vote → own-gene zero → ctrl-cov k=20 → anti_share → clip → ×0.6 → z-ramp → clip → promoter override →
  anti_share 0.75. The DE table's log_fc/lfcSE were not used.

## CD4 input (prep)
- Fetch (`scripts/cd4_pseudobulk_fetch.py`, HTTP range reads, 8 shards): 6,200 rows (446 targets + 3,387
  non-targeting rows), all 18,129 genes; nnz 63,706,364 = expected from the remote indptr; row totals = obs
  `total_counts` (max rel diff 0). sha256: counts.npz `33f485e7ce3d00ecf6a488381b27baea0402b0d1957ac4119ce4292debfb5031`,
  obs.parquet `cd20d5a5c986c4be7c057ed4423d17f632ae4c7a564c91231a83ae947ff9214d`, var.parquet
  `2da5cb5c6676ab08868ac58517564a65f7227b08bed5402896912f4f9ecb4e30`.
- Prep (`scripts/cd4_pseudobulk_prep.py`): 436 targets (10 excluded for distal_offtarget_flag; neighboring_gene_KD
  kept), 3,387 NTC rows / 313,409 cells, 17,767 axis genes measured; n_cells median 444; total_t median 4.05e6.
  CRISPRi KD check: own-gene log2FC median −2.36 at pc 1e5 (99.0% negative, n=415) → PASS.

## Gates
| step | result |
|---|---|
| parent reproduction (±0.0002 vs 9/27) | Jurkat 0.847160 (err 3.97e-5), RPE1 0.915693 (err 7.0e-6) → **PASS** |
| builder equivalence (CD4 off vs parent path) | Jurkat 8.1e-14 vs the parent builder run twice 6.6e-14; RPE1 7.6e-15 vs 2.2e-15 → float noise, **equivalent** (run 1 stopped on an exact-zero check I had set; record kept in `matched_veto_run1_stopped.json`) |
| **ΔPDS Jurkat** | 0.835574 − 0.847160 = **−0.01159** (limit −0.0005) → **FAIL** |
| ΔPDS RPE1 | 0.919134 − 0.915693 = +0.00344 |
| mean ΔPDS | **−0.0041** (needs ≥ 0) → FAIL |

## Diagnostics (recorded; not used to change the verdict)
| | Jurkat | RPE1 |
|---|---|---|
| targets covered by CD4 | 110 / 185 | 118 / 186 |
| K562-uncovered targets (of which CD4-covered) | 4 (0) | 2 (0) |
| pb delta_ratio = ‖D_cd4 − D_parent‖_F / ‖D_parent‖_F | 0.359 | 0.482 |
| per-target pb cosine parent vs candidate: median / p10 | 0.924 / 0.875 | 0.876 / 0.804 |
| same, K562-uncovered targets (median) | 0.851 | 0.811 |
| HCT116/HEK293T ties on K562-unmeasured genes decided by CD4 | 60,375 | 71,291 |
| sign changes on genes K562 does not measure | 35,667 | 47,103 |

- The real change to the pb D is far larger than the pre-build proxy (14%): with weight 0.5 CD4 never overrides
  K562's sign, but K562 measures only ~42% of genes, and on the rest CD4 breaks every HCT116/HEK293T disagreement.
- The PDS effect splits by line (Jurkat −0.012, RPE1 +0.003), the reverse of the 9/27 non-matched check (Jurkat
  +0.001, RPE1 −0.026): the direction of the effect is not stable across constructions, and a lineage match
  (CD4 T vs Jurkat) did not help Jurkat.
- Not computable on the harness: the 15 VCC targets K562 lacks and the 33 neighboring_gene_KD VCC targets (the harness
  targets are different genes); no K562-uncovered harness target is covered by CD4.

Per the instruction, no derived CD4 experiment (gap-fill only, other weights) is started.
