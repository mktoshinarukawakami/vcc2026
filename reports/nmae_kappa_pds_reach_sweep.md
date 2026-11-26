# Kappa / PDS / REACH sweep (Jurkat real bundle)

Goal: raw NMAE < 1.02 (near scaled-0 floor) while maximizing PDS.

 kappa  nmae_raw  pds_cosine  reach_raw  fid_raw  sig_jaccard_raw
  0.01  1.018878    0.519571   0.094206 0.491698         0.064665
  0.02  1.023704    0.534658   0.098428 0.492595         0.064781
  0.05  1.075381    0.531450   0.089330 0.492419         0.064462
  0.10  1.185386    0.531747   0.079842 0.492743         0.064033
  0.15  1.273268    0.534183   0.092544 0.493461         0.063842

**Selected: kappa=0.01, raw NMAE=1.0189, PDS=0.5196, REACH=0.0942, FID=0.4917**
