# Fusion mechanism check: sign-vote vs coverage-weighted average (2026-09-18)

Render-free, all 3 lines. kaipengm2 LB #82 fuses sources with a coverage-weighted AVERAGE (`fuse_source_centered`) instead of our sign-vote (`combine_vote`). v9/v10 = combine_weighted_mean at matched weights vs v1/v5's combine_vote.

line,config,sign_acc,coverage,n_eval_targets
Jurkat,v10_weightedmean_w312,0.579689002624244,1.0,175
Jurkat,v1_equal,0.5814330654757054,1.0,175
Jurkat,v5_k562w3,0.5697706638848593,1.0,175
Jurkat,v9_weightedmean,0.5816449609623315,1.0,175
RPE1,v10_weightedmean_w312,0.5731068232029618,1.0,179
RPE1,v1_equal,0.5707844157410968,1.0,179
RPE1,v5_k562w3,0.5603712835825397,1.0,179
RPE1,v9_weightedmean,0.5733179511540405,1.0,179
H1,v10_weightedmean_w312,0.5531698175517196,1.0,300
H1,v1_equal,0.5502513612499826,1.0,300
H1,v5_k562w3,0.5444124592420767,1.0,300
H1,v9_weightedmean,0.5545902523161641,1.0,300



## v1_equal (vote) vs v9_weightedmean (weighted mean)

- Jurkat: v1_equal=0.5814 -> v9_weightedmean=0.5816 (delta +0.0002)
- RPE1: v1_equal=0.5708 -> v9_weightedmean=0.5733 (delta +0.0025)
- H1: v1_equal=0.5503 -> v9_weightedmean=0.5546 (delta +0.0043)

## v5_k562w3 (vote) vs v10_weightedmean_w312 (weighted mean)

- Jurkat: v5_k562w3=0.5698 -> v10_weightedmean_w312=0.5797 (delta +0.0099)
- RPE1: v5_k562w3=0.5604 -> v10_weightedmean_w312=0.5731 (delta +0.0127)
- H1: v5_k562w3=0.5444 -> v10_weightedmean_w312=0.5532 (delta +0.0088)
