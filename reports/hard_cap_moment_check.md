# Hard-cap (bulk-only) single-condition check (2026-09-21)

Jurkat, vote fusion, N=250, alpha=0.5. D UNCHANGED; only the IPF's bulk/tilt target differs for non-kept genes (group mean preserved).

config,avg_score,pds_cosine,nmae,fid_raw,reach_raw,jac_raw,n_pred_median,n_real_median
nocap,0.2406390933224323,0.8373662108874894,-0.0257065564069611,0.4457004136229774,0.1803084969181194,0.0550546438498857,621.5,209.0
cap_N250_a0.5_bulkonly,0.1983435715187927,0.6144056946791624,-0.0320040460942991,0.4482342877022212,0.1570764405021766,0.0554230276918838,666.5,209.0


**PDS delta (capped - nocap): -0.222961** (FAIL: PDS moved -- group mean was touched somewhere)

**n_pred: nocap=621.5 -> capped=666.5** (target N=250, n_real=209.0) (DID NOT DROP -- mean-shift-alone significance concern is real, see module docstring)
