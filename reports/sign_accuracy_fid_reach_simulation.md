# Sign-accuracy -> FID/REACH oracle simulation (Jurkat real bundle)

Synthetic delta built directly from Jurkat's own real DE table (oracle magnitude); sign of a controlled fraction of significant (target,gene) pairs is flipped to hit each target accuracy. 0.487 = measured orion-transfer sign accuracy (anchor); 1.0 = perfect oracle (upper bound).

 sign_accuracy  n_sig_pairs  n_flipped  nmae_raw  pds_cosine  reach_raw  fid_raw  sig_jaccard_raw
         0.487       122702      62946  1.166317    0.995575   0.097418 0.690828         0.078327
         0.600       122702      49081  0.972395    1.000000   0.152060 0.701791         0.082730
         0.700       122702      36811  0.822437    1.000000   0.248267 0.711054         0.084607
         0.800       122702      24540  0.653167    1.000000   0.395731 0.719204         0.088783
         0.900       122702      12270  0.474366    1.000000   0.768880 0.727982         0.091073
         1.000       122702          0  0.288927    1.000000   0.975129 0.737990         0.095074
