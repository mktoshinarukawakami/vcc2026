# Item 1 full-panel full-render compatibility vs toki315 (frozen downstream D)

verdict: **PASS** -> item1_status: `fully_compatible_frozen`

Code under test: commit 9d4ec68 (HEAD 9d4ec6895bbe9dcb4878eb9105810572b2c5b150; tracked src/scripts/configs diff vs 9d4ec68: none). Spec 24913fc71bd6e69d49964325d5080a4b73b9e5b8f478b3a8e3208b0a7dd7fc37; legacy_toki315_v0 seeds; fixed m = toki315's explicit m; render rc 0 in 2152.2 s.

Inputs: frozen CPM render D (A `_prom_nb50`, B/C `_prom`) and frozen downstream PB render D (`v11_D_pb_{A,B,C}_nb50`), all checked against the baseline record before the render. Raw PB D (rebuilt 2026-10-03) used: False.

## Semantic hash

- new prediction: `00cdb4f6bfd497c5ecc1e87c243a71ca9384dfe0fd196aba4d8a91fb4e5d054d`
- expected (toki315): `00cdb4f6bfd497c5ecc1e87c243a71ca9384dfe0fd196aba4d8a91fb4e5d054d` -> equal: **True**
- baseline re-scanned with this harness: `00cdb4f6bfd497c5ecc1e87c243a71ca9384dfe0fd196aba4d8a91fb4e5d054d` (reproduces the recorded value: True)
- file SHA-256 of the new prediction `d02e64934c77ca6340ca725ba1d4ef7fe0196b7b3ea730f33ed155503be001b2`, baseline file `d02e64934c77ca6340ca725ba1d4ef7fe0196b7b3ea730f33ed155503be001b2`: byte-identical True (container bytes; recorded, not a criterion)

## Context-target blocks

- blocks: new 900, baseline 900, expected 900
- key (context, target, rows) equal: 900; block SHA-256 equal: **900**; block count totals equal: 900

| context | blocks | sha equal | total counts new | total counts baseline | first differing |
|---|---|---|---|---|---|
| A | 300 | 300 | 2537035037 | 2537035037 | - |
| B | 300 | 300 | 2399405005 | 2399405005 | - |
| C | 300 | 300 | 2537980481 | 2537980481 | - |

Overall total counts: new 7474420523, baseline 7474420523.

Per-block table: `reports/final_spec/item1_full_render_block_hashes.tsv`.

## obs / var / layout

| field | new | baseline | equal |
|---|---|---|---|
| shape | `[360000, 18533]` | `[360000, 18533]` | True |
| obs_columns | `['target_gene', 'context']` | `['target_gene', 'context']` | True |
| var_columns | `[]` | `[]` | True |
| x_dtype | `int32` | `int32` | True |
| x_format | `_CSRDataset` | `_CSRDataset` | True |
| var_names_sha256 | `e7f9a3f37c34fac61d98d2478eceec0806e2dffd19df49c7b9eb2f258fa42529` | `e7f9a3f37c34fac61d98d2478eceec0806e2dffd19df49c7b9eb2f258fa42529` | True |
| obs_names_sha256 | `3d9e89c5481f57c9db5691bdc6eb4c5ca50c2eae202f6987b66e9333d58af046` | `3d9e89c5481f57c9db5691bdc6eb4c5ca50c2eae202f6987b66e9333d58af046` | True |
| obs_layout_sha256 | `62ffae5a7937fde65a53ac39a5f174d650f4bad265d1903a669a7ab51370793c` | `62ffae5a7937fde65a53ac39a5f174d650f4bad265d1903a669a7ab51370793c` | True |
| stored_entries | `2397494479` | `2397494479` | True |
| max_counts_per_cell | `52219` | `52219` | True |
| negative_values | `0` | `0` | True |
| non_integer_values | `0` | `0` | True |
| contexts | `{'A': 120000, 'B': 120000, 'C': 120000}` | `{'A': 120000, 'B': 120000, 'C': 120000}` | True |
| n_targets_per_context | `{'A': 300, 'B': 300, 'C': 300}` | `{'A': 300, 'B': 300, 'C': 300}` | True |
| cells_per_target_context_histogram | `{'400': 900}` | `{'400': 900}` | True |

Layout vs spec (target_gene, context per row): new True, baseline True.

Recorded only (container metadata, outside the semantic hash):

- obs_dtypes: new `{'target_gene': 'category', 'context': 'category'}` / baseline `{'target_gene': 'category', 'context': 'category'}`
- obs_target_categories_sha256: new `dbfa8a38ccb7ff1f1a84e0384905b87309986df0abb07e9c7d422d3c038e63fb` / baseline `dbfa8a38ccb7ff1f1a84e0384905b87309986df0abb07e9c7d422d3c038e63fb`
- obs_names_head: new `['A_0', 'A_1']` / baseline `['A_0', 'A_1']`
- obs_names_context_breaks: new `['B_0', 'C_0']` / baseline `['B_0', 'C_0']`

## Seed map

- rows 2700 ({'render_cells': 900, 'ipf': 900, 'collapse': 900}); sha256 `42e029b827f82782ed00b60d04575d9a4b4c9b86ffb951eb726aa9d722ad9ced`
- render_cells equal to the original `default_rng(111101)` draws, in spec order: True
- ipf equal to `seed_for(ctx:target, 111101)`: True
- collapse: one call per target on `default_rng(111101+1000+ord(ctx))`, in order: True

## Frozen baseline artifacts

- 25 files of the baseline record: equal before render True, after compare True; changed: none

## Checks

- PASS render_rc_0
- PASS raw_pb_d_not_used
- PASS baseline_rescan_reproduces_recorded_semantic
- PASS semantic_sha_equal
- PASS n_cells_360000
- PASS n_genes_18533
- PASS all_blocks_sha_equal
- PASS all_block_totals_equal
- PASS per_context_totals_equal
- PASS overall_total_equal
- PASS layout_all_equal
- PASS layout_equals_spec
- PASS seed_map_render_cells
- PASS seed_map_ipf
- PASS seed_map_collapse
- PASS frozen_baseline_unchanged
- PASS code_unchanged_vs_commit

## Render metrics (fixed m, gates)

| context | m | B | claim | B/claim | diff-cos median |
|---|---|---|---|---|---|
| A | 1.54 | 0.222632 | 0.233762 | 0.9524 | 1.0000 |
| B | 1.595 | 0.225805 | 0.237551 | 0.9506 | 1.0000 |
| C | 1.6607 | 0.250743 | 0.263920 | 0.9501 | 1.0000 |
