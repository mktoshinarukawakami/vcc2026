# K=500 context-A deep dive (2026-10-02)


(a) untouched top-500, NOT significant: n=57866
  by expression tertile: {'low': 32412, 'mid': 21920, 'high': 3534}
  by predicted |lfc| tertile: {'low': 19287, 'mid': 13713, 'high': 24866}


(b) touched, SIGNIFICANT (marginals): n=153159
  by expression tertile: {'low': 5592, 'mid': 19251, 'high': 128316}
  by predicted |lfc| tertile: {'low': 51048, 'mid': 51063, 'high': 51048}


(b) 2D grid, fraction significant among ALL touched genes (rows=expression tertile, cols=predicted |lfc| tertile):

  expr=low  : lfc=low:0.005(n=388843)  lfc=mid:0.006(n=237617)  lfc=high:0.007(n=315580)

  expr=mid  : lfc=low:0.000(n=264152)  lfc=mid:0.001(n=324230)  lfc=high:0.054(n=353885)

  expr=high : lfc=low:0.064(n=289111)  lfc=mid:0.073(n=380542)  lfc=high:0.300(n=272641)


(c) median per-target Spearman(confidence_rank, p_value) = 0.1555 (n_targets=300)
