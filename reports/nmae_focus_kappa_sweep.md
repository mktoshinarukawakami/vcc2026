# NMAE-focused investigation: reference vs predicted lfc, kappa sweep, clip sweep

## 1. Reference vs predicted |lfc| distribution (real-significant genes, kappa=0.15)

real |lfc|: {0.5: 0.34589706430974787, 0.9: 0.8021818737333192, 0.99: 1.532213735979424}
pred |lfc|: {0.5: 0.10676480746610656, 0.9: 0.40476898238011744, 0.99: 2.9226979473972703}
pred/real |lfc| ratio: median=0.305, p90=1.584
genes where |pred_lfc| > 2x|real_lfc|: 9963/122702 (8.1%)

## 2. Kappa sweep (clip=[-3,3]), raw NMAE via real Jurkat bundle

 kappa  nmae_raw
  0.02  1.017885
  0.05  1.068688
  0.10  1.181965
  0.15  1.270043
  0.20  1.325089
  0.30  1.366807

**Best: kappa=0.02, raw NMAE=1.0179**

## 3. Clip sweep at kappa=0.02

       clip  nmae_raw
(-1.0, 1.0)  1.026976
(-2.0, 2.0)  1.026976
(-3.0, 3.0)  1.026976

## Verdict

Overall best raw NMAE found: 1.0179 (still ABOVE the 0.95 target)
