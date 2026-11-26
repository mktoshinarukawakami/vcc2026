# H1 render-free sign-accuracy check: v1_equal vs v4_k562primary (2026-09-18)

No rendering, no cell-eval2 CLI round trip -- D_final compared directly against H1's own real DE table (p_adj<0.05 genes). Valid for delta-construction policies only (see module docstring for why this does NOT generalize to REACH call-budget or rendering changes).

line,config,sign_acc,coverage,n_eval_targets
H1,v1_equal,0.5501558698372468,1.0,300
H1,v4_k562primary,0.5295794597971205,1.0,300
