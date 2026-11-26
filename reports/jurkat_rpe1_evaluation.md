# Jurkat (Context A) / RPE-1 (Context B) direct evaluation via real cell-eval2 bundles

300-perturbation stratified sample (5 quintiles x 60 by pseudobulk-ratio ||delta||, RPL*/RPS* force-included within their natural quintile), matching the official 300-target panel size. The DE table computed here is reused directly for reports/context_response_profiles.md's responsiveness/amplitude/n_real stats -- one DE pass per line, not two.

## Jurkat: self-check (reference scored against its own bundle)

metric,from_baseline,from_replicate,anchor_source,anchor_digest,real_bundle_id,real_bundle_digest
de_wilcoxon_lfc_nmae,1.0,3.0337497317203432,real_bundle,f76f9f8004e675530e78a547a36a36f0a0f69d84794b8f45a876dc17af3f5fab,bundle,3db51559891cf16276c4e886673ae58619a53b8a8fc02441f45b8f4c3799b1bc
expr_mse_unbiased_capped_norm,1.0,1.0,real_bundle,f76f9f8004e675530e78a547a36a36f0a0f69d84794b8f45a876dc17af3f5fab,bundle,3db51559891cf16276c4e886673ae58619a53b8a8fc02441f45b8f4c3799b1bc
de_wilcoxon_direction_fidelity_yield_raw,1.0,1.5877357625105557,real_bundle,f76f9f8004e675530e78a547a36a36f0a0f69d84794b8f45a876dc17af3f5fab,bundle,3db51559891cf16276c4e886673ae58619a53b8a8fc02441f45b8f4c3799b1bc
de_wilcoxon_direction_reach_raw,1.0,1.1507719839653527,real_bundle,f76f9f8004e675530e78a547a36a36f0a0f69d84794b8f45a876dc17af3f5fab,bundle,3db51559891cf16276c4e886673ae58619a53b8a8fc02441f45b8f4c3799b1bc
de_wilcoxon_sig_jaccard,1.0,4.109861534426933,real_bundle,f76f9f8004e675530e78a547a36a36f0a0f69d84794b8f45a876dc17af3f5fab,bundle,3db51559891cf16276c4e886673ae58619a53b8a8fc02441f45b8f4c3799b1bc
pds_cosine,1.0,1.2237744518395892,real_bundle,f76f9f8004e675530e78a547a36a36f0a0f69d84794b8f45a876dc17af3f5fab,bundle,3db51559891cf16276c4e886673ae58619a53b8a8fc02441f45b8f4c3799b1bc
avg_score,,2.017648910743796,real_bundle,f76f9f8004e675530e78a547a36a36f0a0f69d84794b8f45a876dc17af3f5fab,bundle,3db51559891cf16276c4e886673ae58619a53b8a8fc02441f45b8f4c3799b1bc


Expected ranges (per user-supplied spec):

- de_wilcoxon_sig_jaccard: expected [2.48, 2.85], got row: [{'metric': 'de_wilcoxon_sig_jaccard', 'from_baseline': 1.0, 'from_replicate': 4.109861534426933, 'anchor_source': 'real_bundle', 'anchor_digest': 'f76f9f8004e675530e78a547a36a36f0a0f69d84794b8f45a876dc17af3f5fab', 'real_bundle_id': 'bundle', 'real_bundle_digest': '3db51559891cf16276c4e886673ae58619a53b8a8fc02441f45b8f4c3799b1bc'}]
- de_wilcoxon_lfc_nmae: expected [1.58, 1.75], got row: [{'metric': 'de_wilcoxon_lfc_nmae', 'from_baseline': 1.0, 'from_replicate': 3.0337497317203432, 'anchor_source': 'real_bundle', 'anchor_digest': 'f76f9f8004e675530e78a547a36a36f0a0f69d84794b8f45a876dc17af3f5fab', 'real_bundle_id': 'bundle', 'real_bundle_digest': '3db51559891cf16276c4e886673ae58619a53b8a8fc02441f45b8f4c3799b1bc'}]
- de_wilcoxon_direction_fidelity_yield_raw: expected [1.51, 1.72], got row: [{'metric': 'de_wilcoxon_direction_fidelity_yield_raw', 'from_baseline': 1.0, 'from_replicate': 1.5877357625105557, 'anchor_source': 'real_bundle', 'anchor_digest': 'f76f9f8004e675530e78a547a36a36f0a0f69d84794b8f45a876dc17af3f5fab', 'real_bundle_id': 'bundle', 'real_bundle_digest': '3db51559891cf16276c4e886673ae58619a53b8a8fc02441f45b8f4c3799b1bc'}]
- pds_cosine: expected [1.03, 1.17], got row: [{'metric': 'pds_cosine', 'from_baseline': 1.0, 'from_replicate': 1.2237744518395892, 'anchor_source': 'real_bundle', 'anchor_digest': 'f76f9f8004e675530e78a547a36a36f0a0f69d84794b8f45a876dc17af3f5fab', 'real_bundle_id': 'bundle', 'real_bundle_digest': '3db51559891cf16276c4e886673ae58619a53b8a8fc02441f45b8f4c3799b1bc'}]
- expr_mse_unbiased_capped_norm: expected [1.0, 1.0], got row: [{'metric': 'expr_mse_unbiased_capped_norm', 'from_baseline': 1.0, 'from_replicate': 1.0, 'anchor_source': 'real_bundle', 'anchor_digest': 'f76f9f8004e675530e78a547a36a36f0a0f69d84794b8f45a876dc17af3f5fab', 'real_bundle_id': 'bundle', 'real_bundle_digest': '3db51559891cf16276c4e886673ae58619a53b8a8fc02441f45b8f4c3799b1bc'}]
## RPE1: self-check (reference scored against its own bundle)

metric,from_baseline,from_replicate,anchor_source,anchor_digest,real_bundle_id,real_bundle_digest
de_wilcoxon_lfc_nmae,1.0,7.710515384222639,real_bundle,6af8c47e6d36f56dcb99a01705fb2b0ee5242831aaf8f0d6f91d25e76b3cdf7a,bundle,d27d87d934d4f120f13d285fad10c951760892a385c920e1fef700fbf8e39911
expr_mse_unbiased_capped_norm,1.0,1.0,real_bundle,6af8c47e6d36f56dcb99a01705fb2b0ee5242831aaf8f0d6f91d25e76b3cdf7a,bundle,d27d87d934d4f120f13d285fad10c951760892a385c920e1fef700fbf8e39911
de_wilcoxon_direction_fidelity_yield_raw,1.0,1.5981672616356786,real_bundle,6af8c47e6d36f56dcb99a01705fb2b0ee5242831aaf8f0d6f91d25e76b3cdf7a,bundle,d27d87d934d4f120f13d285fad10c951760892a385c920e1fef700fbf8e39911
de_wilcoxon_direction_reach_raw,1.0,1.1462087152221712,real_bundle,6af8c47e6d36f56dcb99a01705fb2b0ee5242831aaf8f0d6f91d25e76b3cdf7a,bundle,d27d87d934d4f120f13d285fad10c951760892a385c920e1fef700fbf8e39911
de_wilcoxon_sig_jaccard,1.0,3.8702141768702503,real_bundle,6af8c47e6d36f56dcb99a01705fb2b0ee5242831aaf8f0d6f91d25e76b3cdf7a,bundle,d27d87d934d4f120f13d285fad10c951760892a385c920e1fef700fbf8e39911
pds_cosine,1.0,1.4422958969558055,real_bundle,6af8c47e6d36f56dcb99a01705fb2b0ee5242831aaf8f0d6f91d25e76b3cdf7a,bundle,d27d87d934d4f120f13d285fad10c951760892a385c920e1fef700fbf8e39911
avg_score,,2.794566905817758,real_bundle,6af8c47e6d36f56dcb99a01705fb2b0ee5242831aaf8f0d6f91d25e76b3cdf7a,bundle,d27d87d934d4f120f13d285fad10c951760892a385c920e1fef700fbf8e39911


Expected ranges (per user-supplied spec):

- de_wilcoxon_sig_jaccard: expected [2.48, 2.85], got row: [{'metric': 'de_wilcoxon_sig_jaccard', 'from_baseline': 1.0, 'from_replicate': 3.8702141768702503, 'anchor_source': 'real_bundle', 'anchor_digest': '6af8c47e6d36f56dcb99a01705fb2b0ee5242831aaf8f0d6f91d25e76b3cdf7a', 'real_bundle_id': 'bundle', 'real_bundle_digest': 'd27d87d934d4f120f13d285fad10c951760892a385c920e1fef700fbf8e39911'}]
- de_wilcoxon_lfc_nmae: expected [1.58, 1.75], got row: [{'metric': 'de_wilcoxon_lfc_nmae', 'from_baseline': 1.0, 'from_replicate': 7.710515384222639, 'anchor_source': 'real_bundle', 'anchor_digest': '6af8c47e6d36f56dcb99a01705fb2b0ee5242831aaf8f0d6f91d25e76b3cdf7a', 'real_bundle_id': 'bundle', 'real_bundle_digest': 'd27d87d934d4f120f13d285fad10c951760892a385c920e1fef700fbf8e39911'}]
- de_wilcoxon_direction_fidelity_yield_raw: expected [1.51, 1.72], got row: [{'metric': 'de_wilcoxon_direction_fidelity_yield_raw', 'from_baseline': 1.0, 'from_replicate': 1.5981672616356786, 'anchor_source': 'real_bundle', 'anchor_digest': '6af8c47e6d36f56dcb99a01705fb2b0ee5242831aaf8f0d6f91d25e76b3cdf7a', 'real_bundle_id': 'bundle', 'real_bundle_digest': 'd27d87d934d4f120f13d285fad10c951760892a385c920e1fef700fbf8e39911'}]
- pds_cosine: expected [1.03, 1.17], got row: [{'metric': 'pds_cosine', 'from_baseline': 1.0, 'from_replicate': 1.4422958969558055, 'anchor_source': 'real_bundle', 'anchor_digest': '6af8c47e6d36f56dcb99a01705fb2b0ee5242831aaf8f0d6f91d25e76b3cdf7a', 'real_bundle_id': 'bundle', 'real_bundle_digest': 'd27d87d934d4f120f13d285fad10c951760892a385c920e1fef700fbf8e39911'}]
- expr_mse_unbiased_capped_norm: expected [1.0, 1.0], got row: [{'metric': 'expr_mse_unbiased_capped_norm', 'from_baseline': 1.0, 'from_replicate': 1.0, 'anchor_source': 'real_bundle', 'anchor_digest': '6af8c47e6d36f56dcb99a01705fb2b0ee5242831aaf8f0d6f91d25e76b3cdf7a', 'real_bundle_id': 'bundle', 'real_bundle_digest': 'd27d87d934d4f120f13d285fad10c951760892a385c920e1fef700fbf8e39911'}]