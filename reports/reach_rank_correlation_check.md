# REACH rank-correlation check: p-value rank vs |lfc| rank (2026-09-24)

Jurkat, v5_k562w3, same D_final, same seed. Spearman rho(p_adj, -|lfc|) per target, restricted to genes both real AND pred call significant (p_adj<0.05, own-gene excluded).


## pre_ipf_render_light

n_targets=97, median rho=0.1545, mean rho=0.1470, mean purity=0.7454

## ipf_dual_moment

n_targets=125, median rho=0.4699, mean rho=0.4452, mean purity=0.5849


**Delta (IPF - pre-IPF) median rho: +0.3154**
