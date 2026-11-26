# Item 2a: neighbor policy uniform_cis_cap_v1 vs legacy_toki315_v0 (D-level, frozen inputs)

verdict: **PASS**

Specs: legacy `e7786be085a7bf89a8fd2899f27abc02abfd49a57a1d8e1a92c5799293421255`, uniform `4ad1b3285159abe48e3e702ec5acf240b8f31eeb6361cf681e17e78253b46873`; profile keys that differ: ['legacy_cpm_cap_contexts', 'neighbor_policy']; all other spec fields identical: True. Lock `948448d88aa3b7672a1698ba9a37bd995b7aae3bd78afff9b40642f1b92ea0fc` (inputs verified: True).

CPM-side cap applies: legacy {'A': True, 'B': False, 'C': False}, uniform {'A': True, 'B': True, 'C': True}.

## Pair tables (recomputed from each context's target list)

| context | promoter pairs | promoter gate pass | = toki315 | 2-50 kb candidates | on axis | gated | gated in toki315 table | table = toki315 | own-control gate set identical |
|---|---|---|---|---|---|---|---|---|---|
| A | 66 | 47 | True | 526 | 489 | 227 | 227 | True | True |
| B | 66 | 47 | True | 526 | 489 | 227 | 227 | True | True |
| C | 66 | 47 | True | 526 | 489 | 227 | 227 | True | True |

## CPM render D per context

| context | cap legacy / uniform | legacy = frozen | uniform vs frozen render (entries) | changed vs promoter D | targets | genes | gated coords | outside gated | at promoter | non-neighbor | = min(D, cap) | rel. Frobenius | energy before | energy after | PB unchanged |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | True / True | True | 0 | 134 | 92 | 132 | 227 | 0 | 0 | 0 | True | 3.945e-03 | 140272.0360 | 140273.7565 | True |
| B | False / True | True | 135 | 135 | 91 | 134 | 227 | 0 | 0 | 0 | True | 3.871e-03 | 147232.8623 | 147234.5189 | True |
| C | False / True | True | 135 | 135 | 94 | 134 | 227 | 0 | 0 | 0 | True | 3.698e-03 | 145551.5348 | 145553.3215 | True |

Relative Frobenius difference and energy are measured against the uncapped CPM promoter D (the frozen toki315 render D for B and C). For A the uniform D equals the frozen capped render D.

Hashes:

- A: uniform CPM render D `8a15e73e2b433430b5f8e993c34364c2cfe2d326759c5819a7d7f491161a539e`; frozen render D `8a15e73e2b433430b5f8e993c34364c2cfe2d326759c5819a7d7f491161a539e`; PB render D before `ef35834d2963f32753e3b514fc0e39a33679c0c179a46aced75816a0b739c70c` after `ef35834d2963f32753e3b514fc0e39a33679c0c179a46aced75816a0b739c70c`; equals the unused 2026-10-05 capped file: None
- B: uniform CPM render D `73d57992041609a07692ac46e37b51054b08cf4f00159445506a2e95edea6d7a`; frozen render D `c0d640e574e1618b9d1ccf0daecfff357c9300913000afa36cded0d2e754cef8`; PB render D before `35d1dfe58625fb5ee599083cc527599e72972cc04a62341326a652c7be41128c` after `35d1dfe58625fb5ee599083cc527599e72972cc04a62341326a652c7be41128c`; equals the unused 2026-10-05 capped file: True
- C: uniform CPM render D `3328385886ad526b2a267e55218502b20d00b9723f0d7caf4f017b9c45a3ae9a`; frozen render D `2fd6a74e188f828025046a7ac845f32aee8f2e106df0af5990ae8604f5b3d142`; PB render D before `49fa6d78f29b3240f19904d38a7783f1b9269302af0b83505dd844f409ce7e8d` after `49fa6d78f29b3240f19904d38a7783f1b9269302af0b83505dd844f409ce7e8d`; equals the unused 2026-10-05 capped file: True

## Invariants

- source coverage unchanged: True; context-target table unchanged: True
- seed map unchanged: True (`f6aefbe871452be5a9ea516c2c9107317f20202f997f9f69bcb30578889bf7d9`)
- target list unchanged: True; gene axis unchanged: True
- preflight: legacy_toki315_v0 PASS (heavy_build_ready True); uniform_cis_cap_v1 PASS (heavy_build_ready True)

## Cache

- cache nodes reusable under uniform: 0 of 18; every key differs from the legacy key: True

## Entries

`reports/item2_neighbor_cap_entries.tsv`: 1776 rows (every 2-50 kb candidate pair and every promoter pair per context), 404 changed.

- A/2-50kb: 526 rows, gate pass 227, changed 134
- A/promoter<=2kb: 66 rows, gate pass 47, changed 0
- B/2-50kb: 526 rows, gate pass 227, changed 135
- B/promoter<=2kb: 66 rows, gate pass 47, changed 0
- C/2-50kb: 526 rows, gate pass 227, changed 135
- C/promoter<=2kb: 66 rows, gate pass 47, changed 0

## Checks

- PASS locked_inputs_verified
- PASS specs_identical_except_policy
- PASS uniform_cap_all_contexts
- PASS pairs_promoter_equal_toki315
- PASS pairs_gated_table_equal_toki315
- PASS gated_count_equals_toki315_table
- PASS legacy_reproduces_frozen_cpm_render
- PASS pb_render_unchanged
- PASS no_nan_inf
- PASS source_coverage_unchanged
- PASS seed_map_unchanged
- PASS target_list_unchanged
- PASS gene_axis_unchanged
- PASS preflight_pass_both
- PASS no_cache_reusable_across_policy
- PASS E1_A_bytewise_equal_frozen
- PASS E2_B_changes_only_gated
- PASS E2_B_no_promoter_change
- PASS E2_B_values_equal_cap_rule
- PASS E2_B_no_renormalization
- PASS E2_C_changes_only_gated
- PASS E2_C_no_promoter_change
- PASS E2_C_values_equal_cap_rule
- PASS E2_C_no_renormalization
