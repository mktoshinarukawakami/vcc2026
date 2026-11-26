# Root-cause of remaining exact-moment vs IPF diff-space gap (Jurkat, 2026-09-26)

unsafe_frac (near-singular 2x2 solve, alpha=1/beta=0 fallback): mean=0.000000 max=0.000000
cos_pre (before integer rounding): median=0.9836 min=0.9374
cos_post (after row-preserving round + repair_bulk_totals): median=0.9831 min=0.9373
unsafe_mass_frac (share of ||target delta|| on near-singular genes): median=0.0000 max=0.0000

Worst 8 targets by post-round cosine:
- ENSG00000100813: unsafe_frac=0.00000 negfrac=0.00047 cos_pre=0.9374 cos_post=0.9373 unsafe_mass_frac=0.0000
- ENSG00000205795: unsafe_frac=0.00000 negfrac=0.00039 cos_pre=0.9493 cos_post=0.9493 unsafe_mass_frac=0.0000
- ENSG00000152601: unsafe_frac=0.00000 negfrac=0.00063 cos_pre=0.9496 cos_post=0.9496 unsafe_mass_frac=0.0000
- ENSG00000169750: unsafe_frac=0.00000 negfrac=0.00061 cos_pre=0.9500 cos_post=0.9499 unsafe_mass_frac=0.0000
- ENSG00000108312: unsafe_frac=0.00000 negfrac=0.00045 cos_pre=0.9549 cos_post=0.9547 unsafe_mass_frac=0.0000
- ENSG00000169564: unsafe_frac=0.00000 negfrac=0.00073 cos_pre=0.9550 cos_post=0.9549 unsafe_mass_frac=0.0000
- ENSG00000149084: unsafe_frac=0.00000 negfrac=0.00075 cos_pre=0.9569 cos_post=0.9568 unsafe_mass_frac=0.0000
- ENSG00000067225: unsafe_frac=0.00000 negfrac=0.00030 cos_pre=0.9588 cos_post=0.9587 unsafe_mass_frac=0.0000
