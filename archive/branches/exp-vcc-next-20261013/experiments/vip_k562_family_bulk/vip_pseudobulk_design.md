# VIP K562 filtered bridge — pseudobulk design and metadata-only preflight

Status: **design complete, preflight STOP** on one gate: feature unique-mapping yield 0.9498 < 0.95. No real
pseudobulk aggregation (x.bin / i.bin) has been run; nothing below is a biological result.
Machine-readable version: `vip_pseudobulk_design.yaml`; preflight details: `vip_metadata_preflight.md`.

## Inputs
- Bridge `data/interim/vip_k562_filtered_bridge/`, read-only. All 36 file hashes re-verified against
  `vip_bridge_matrix_audit.json` (36/36 match). The original RDS is never read again.
- The design phase read only metadata, `p.bin`, `dim.bin` and the name files. x.bin and i.bin were hashed, not parsed.

## Metadata preflight (all expected values matched)
| item | expected | observed |
|---|---|---|
| cells | 326,247 | 326,247 |
| samples | 48 | 48 |
| NO-TARGET | 7,949 | 7,949 (471 guides, all `NO-TARGETg*`, used by no other label; = manifest) |
| CTRL | 66 | 66 (CTRLg1 36, CTRLg2 30) — excluded from control and perturbation |
| VCC exact targets | 124 | 124 (n≥20: 118, n≥40: 79) |

gene / guide / sample missingness: 0 / 0 / 0. Target cells: 5,970 (per target median 44.5, range 8–99), guides per
target median 3 (345 guides, 315 with ≥5 cells), samples per target median 29.

## Scope of the first real extraction
124 VCC exact targets + the 7,949 NO-TARGET cells. Not included: CTRL, alias-expanded labels, non-VCC
perturbations, bins, the third-party light export.

## Feature axis (gate FAIL)
19,068 RNA features → official 18,533: exact symbol 18,111, unique Ensembl 0, unique alias 0 (no alias table
locally), ambiguous 5, unmapped 952, many-to-one 0. **Yield 0.9498**, 4 features short of 95 %.
Cause: VIP uses current HGNC symbols (SARS1, KARS1, MARCHF2, TAFAZZIN, ATOSB …), while the official list uses
older ones (SARS, KARS, MARCH2, TAZ, FAM214B …). 417 of the 422 official genes VIP does not measure are symbols
the pipeline itself cannot resolve, so they are off the internal 18,102-gene axis for every source. **On that
internal axis VIP measures 18,097 / 18,102 (99.97 %).**

## Primary pseudobulk (gene / target pooled)
- T_t = 1e6 · Σ raw counts(t cells) / Σ nCount_RNA(t cells)
- C_s = CPM of the pooled NO-TARGET raw counts of sample s
- w_ts = Σ nCount_RNA(t cells in s) / Σ nCount_RNA(t cells); C_t = Σ_s w_ts C_s
- delta = existing `shrink_cpm_toward_control(T_t, total_t, C_t, 3e5)` + the repository's
  `log2((x + 1e-9)/(C_t + 1e-9))`. This is the GWPS pseudobulk-side transform; only the control vector becomes
  sample-matched. The synthetic test shows `pb_delta` equals `load_gwps_bulk_k562` bit-for-bit on real GWPS rows.
- Unmeasured official genes are NaN in deltas (counts 0 + measured=False), never an observed 0.

Sample control gate: PASS. Every sample has NO-TARGET (min 36, median 173.5), no sample has fewer than 20,
and 0 % of target cells sit in low-NTC samples.

## Guide-balanced secondary
Guides with ≥5 cells are usable. Each usable guide gets its own matched control and delta; the target value is
the equal-weight mean (guides in sorted order). It is evaluated for targets with ≥2 usable guides (118). Not a
primary replacement.

## Split-half (finding: specified rule is unbalanced)
Five fixed seeds, sha256(seed:barcode) order, alternating within (gene, guide, sample) / (NTC guide, sample),
with per-half weights and controls and no shared NTC. The strata are almost all singletons (median size 1), so
"start each stratum with A" sends every singleton to A:
**target A 4,824 / B 1,146, NO-TARGET A 6,513 / B 1,436**, the same for all five seeds. Only 27 targets meet
n ≥ 40 and halves ≥ 15, and the smallest NO-TARGET half per sample is 2 cells.
Candidate fix (not adopted): continuous alternation across strata ordered by sha256(seed:stratum). Each stratum
stays within ±1, and for seed 2026101401 it gives target 2,985 / 2,985, NO-TARGET 3,975 / 3,974, 77 eligible
targets and at least 15 NTC per sample half.

## Replogle comparison (pre-registered, not computed)
Comparator: the Replogle K562 GWPS bulk reconstruction (current production K562 source). Shared with the VIP VCC
targets: 114, with VIP n≥20: 108 (gate ≥80 met), with both n≥20: 106. The K562 Essential screens share **0** of
the 124 targets (the VCC panel is non-essential), so "Essential" can only refer to the existing comparison
definitions, not the comparator data. The 29 VCC targets K562 GWPS does not cover include 10 present in VIP, all
with n≥20: KIF21B, MLKL, PHF11, PSMB9, RAB11FIP5, SEMA4F, SLC44A1, TAF4, TESK2, TMEM79.

## I/O and memory (projected for the real extraction)
13,919 selected cells, 72,722,172 entries (4.3 % of the bridge), 0.81 GiB read, forward-only over 11,152
contiguous column runs. Peak RAM 1.51 GiB (gate ≤4), temporary disk 0.36 GiB (gate ≤5), uint64 counts, float64
CPM. No full or selected-cell CSC copy, no whole-memmap array, no bridge duplication.

## Synthetic tests: 21/21 PASS
These cover:
- target, guide, NTC and split raw sums equal a dense reference exactly
- batch-boundary invariance and cell-order mapping
- CTRL exclusion (with a leakage detector)
- many-to-one feature sum, missing-feature mask, NaN for unmeasured genes
- sample CPM, UMI-weighted matched control, primary and guide-balanced deltas vs dense formulas (maximum
  absolute difference ≤ 3.2e-16 on the log2 scale)
- deterministic five-seed split, within-stratum balance and independent NTC halves
- float-exactness, non-integer and uint64 guards
- `pb_delta` == `load_gwps_bulk_k562` bit-for-bit

## Decisions needed before any real extraction
1. Feature gate: how to treat the 0.9498 yield (see the report).
2. Split-half rule: keep the specified rule (27 eligible targets, unbalanced) or adopt the continuous alternation.
3. Confirm that the comparator dataset is K562 GWPS (Essential has no overlap).
