# VIP pseudobulk — responses (target-pooled, guide-balanced, split-half bookkeeping)

- KD sanity (own-gene delta, primary, pc 3e5): measured 124/124, median -0.853, negative 100.0%, < -0.5 77.4%
- guide-balanced targets 118; pooled vs guide-balanced centered cosine median 0.881; between-guide cosine median -0.008; between-guide top-100 sign agreement median 0.420; Spearman(between-guide cos, min guide cells) 0.280, (.., n_cells) -0.234
- NaN/Inf in measured primary entries: 0
- split-half: distinct assignment hashes target 5/5, NTC 5/5; eligible by seed {2026101401: 77, 2026101402: 79, 2026101403: 79, 2026101404: 78, 2026101405: 79}; all seeds 76
- n>=40 targets excluded in some seed: [{'seed': 2026101401, 'target': 'BCL7C', 'reason': 'half < 15 (A 14, B 26)'}, {'seed': 2026101401, 'target': 'ZNF526', 'reason': 'half < 15 (A 12, B 28)'}, {'seed': 2026101404, 'target': 'DCP2', 'reason': 'half < 15 (A 27, B 13)'}]
- assignment checks: {"2026101401": {"target_overlap": 0, "ntc_overlap": 0, "target_union_full": true, "ntc_union_full": true, "ntc_shared_with_targets": 0}, "2026101402": {"target_overlap": 0, "ntc_overlap": 0, "target_union_full": true, "ntc_union_full": true, "ntc_shared_with_targets": 0}, "2026101403": {"target_overlap": 0, "ntc_overlap": 0, "target_union_full": true, "ntc_union_full": true, "ntc_shared_with_targets": 0}, "2026101404": {"target_overlap": 0, "ntc_overlap": 0, "target_union_full": true, "ntc_union_full": true, "ntc_shared_with_targets": 0}, "2026101405": {"target_overlap": 0, "ntc_overlap": 0, "target_union_full": true, "ntc_union_full": true, "ntc_shared_with_targets": 0}}
- outputs: /home/user/vcc_exp/data/interim/vip_k562_filtered_pseudobulk (532.7 MiB), 48.6 s
