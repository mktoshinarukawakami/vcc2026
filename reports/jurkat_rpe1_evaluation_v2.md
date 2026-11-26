# Jurkat / RPE-1 evaluation v2: >=200-cell panel (fixes the self-check mismatch)

Root cause of v1's self-check mismatch: too few cells/perturbation (72-121 median) made the replicate-split noise floor much worse than the official-scale spec assumed -- confirmed via raw anchor values, not guessed (control-splitting itself was verified correct in cell_eval2 source, not the cause). Fix: use every perturbation with >=200 cells rather than forcing a fixed panel size.

## Jurkat: panel composition

184 targets (>=200 cells each), 3/80 RPL/RPS targets included.

  quintile 0: n=144, of which RPL/RPS=2, ||delta|| range=[6.91, 24.27]
  quintile 1: n=26, of which RPL/RPS=0, ||delta|| range=[24.58, 30.33]
  quintile 2: n=12, of which RPL/RPS=1, ||delta|| range=[30.90, 40.14]
  quintile 3: n=2, of which RPL/RPS=0, ||delta|| range=[46.87, 52.43]
  quintile 4: n=0, of which RPL/RPS=0, ||delta|| range=[nan, nan]

## Jurkat: self-check v2 (>= 200 cells)

metric,from_baseline,from_replicate,anchor_source,anchor_digest,real_bundle_id,real_bundle_digest
de_wilcoxon_lfc_nmae,1.0,2.2498095678729184,real_bundle,89a6ebfc0fe000dd8b0d8a2b8ce1d1992576cd9c3ecff0b6bc75571739aa2dda,bundle,1ab1a88f8a0f3e91eae847bc325a296ec8809f98ac43933465d92740aafa9b71
expr_mse_unbiased_capped_norm,1.0,1.0,real_bundle,89a6ebfc0fe000dd8b0d8a2b8ce1d1992576cd9c3ecff0b6bc75571739aa2dda,bundle,1ab1a88f8a0f3e91eae847bc325a296ec8809f98ac43933465d92740aafa9b71
de_wilcoxon_direction_fidelity_yield_raw,1.0,1.3593953246608077,real_bundle,89a6ebfc0fe000dd8b0d8a2b8ce1d1992576cd9c3ecff0b6bc75571739aa2dda,bundle,1ab1a88f8a0f3e91eae847bc325a296ec8809f98ac43933465d92740aafa9b71
de_wilcoxon_direction_reach_raw,1.0,1.057472069803619,real_bundle,89a6ebfc0fe000dd8b0d8a2b8ce1d1992576cd9c3ecff0b6bc75571739aa2dda,bundle,1ab1a88f8a0f3e91eae847bc325a296ec8809f98ac43933465d92740aafa9b71
de_wilcoxon_sig_jaccard,1.0,2.928913350134763,real_bundle,89a6ebfc0fe000dd8b0d8a2b8ce1d1992576cd9c3ecff0b6bc75571739aa2dda,bundle,1ab1a88f8a0f3e91eae847bc325a296ec8809f98ac43933465d92740aafa9b71
pds_cosine,1.0,1.1074409791570647,real_bundle,89a6ebfc0fe000dd8b0d8a2b8ce1d1992576cd9c3ecff0b6bc75571739aa2dda,bundle,1ab1a88f8a0f3e91eae847bc325a296ec8809f98ac43933465d92740aafa9b71
avg_score,,1.6171718819381955,real_bundle,89a6ebfc0fe000dd8b0d8a2b8ce1d1992576cd9c3ecff0b6bc75571739aa2dda,bundle,1ab1a88f8a0f3e91eae847bc325a296ec8809f98ac43933465d92740aafa9b71


Expected ranges (spec) vs got:

- de_wilcoxon_sig_jaccard: expected [2.48, 2.85], got 2.9289 -> still off
- de_wilcoxon_lfc_nmae: expected [1.58, 1.75], got 2.2498 -> still off
- de_wilcoxon_direction_fidelity_yield_raw: expected [1.51, 1.72], got 1.3594 -> still off
- pds_cosine: expected [1.03, 1.17], got 1.1074 -> OK
- expr_mse_unbiased_capped_norm: expected [1.0, 1.0], got 1.0000 -> OK

## RPE1: panel composition

185 targets (>=200 cells each), 0/80 RPL/RPS targets included.

  quintile 0: n=154, of which RPL/RPS=0, ||delta|| range=[7.75, 26.99]
  quintile 1: n=17, of which RPL/RPS=0, ||delta|| range=[27.96, 45.32]
  quintile 2: n=14, of which RPL/RPS=0, ||delta|| range=[47.35, 69.30]
  quintile 3: n=0, of which RPL/RPS=0, ||delta|| range=[nan, nan]
  quintile 4: n=0, of which RPL/RPS=0, ||delta|| range=[nan, nan]

## RPE1: self-check v2 (>= 200 cells)

metric,from_baseline,from_replicate,anchor_source,anchor_digest,real_bundle_id,real_bundle_digest
de_wilcoxon_lfc_nmae,1.0,1.902394389767083,real_bundle,a3dc2df1003057f811dbe20a3e9f1eadb5e3bd3e2da6f06e63401b8b58f00cda,bundle,ca2a8667581d99a9323f663755549da20766668acfd0a19d53ba81a079566c64
expr_mse_unbiased_capped_norm,1.0,1.0,real_bundle,a3dc2df1003057f811dbe20a3e9f1eadb5e3bd3e2da6f06e63401b8b58f00cda,bundle,ca2a8667581d99a9323f663755549da20766668acfd0a19d53ba81a079566c64
de_wilcoxon_direction_fidelity_yield_raw,1.0,1.349068400620587,real_bundle,a3dc2df1003057f811dbe20a3e9f1eadb5e3bd3e2da6f06e63401b8b58f00cda,bundle,ca2a8667581d99a9323f663755549da20766668acfd0a19d53ba81a079566c64
de_wilcoxon_direction_reach_raw,1.0,1.041696825459131,real_bundle,a3dc2df1003057f811dbe20a3e9f1eadb5e3bd3e2da6f06e63401b8b58f00cda,bundle,ca2a8667581d99a9323f663755549da20766668acfd0a19d53ba81a079566c64
de_wilcoxon_sig_jaccard,1.0,2.545029186836979,real_bundle,a3dc2df1003057f811dbe20a3e9f1eadb5e3bd3e2da6f06e63401b8b58f00cda,bundle,ca2a8667581d99a9323f663755549da20766668acfd0a19d53ba81a079566c64
pds_cosine,1.0,1.237957187618964,real_bundle,a3dc2df1003057f811dbe20a3e9f1eadb5e3bd3e2da6f06e63401b8b58f00cda,bundle,ca2a8667581d99a9323f663755549da20766668acfd0a19d53ba81a079566c64
avg_score,,1.5126909983837908,real_bundle,a3dc2df1003057f811dbe20a3e9f1eadb5e3bd3e2da6f06e63401b8b58f00cda,bundle,ca2a8667581d99a9323f663755549da20766668acfd0a19d53ba81a079566c64


Expected ranges (spec) vs got:

- de_wilcoxon_sig_jaccard: expected [2.48, 2.85], got 2.5450 -> OK
- de_wilcoxon_lfc_nmae: expected [1.58, 1.75], got 1.9024 -> still off
- de_wilcoxon_direction_fidelity_yield_raw: expected [1.51, 1.72], got 1.3491 -> still off
- pds_cosine: expected [1.03, 1.17], got 1.2380 -> still off
- expr_mse_unbiased_capped_norm: expected [1.0, 1.0], got 1.0000 -> OK
