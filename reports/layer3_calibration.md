# Layer 3 sigma calibration: variance compression -> Wilcoxon significance rate

n_cells/group=400, n_sims=60, 15 representative real Jurkat control genes (CPM>=5 gate), real bootstrap base (not synthetic Poisson).

## Power (fraction p<0.05) by sigma x delta

delta_log2fc       0.5       1.0       1.5       2.0       3.0
sigma                                                         
0.05          0.943333  0.914444  0.837778  0.866667  1.000000
0.10          0.895556  0.795556  0.698889  0.835556  1.000000
0.20          0.730000  0.516667  0.628889  0.771111  0.997778
0.30          0.363333  0.451111  0.576667  0.730000  0.990000
0.50          0.282222  0.362222  0.531111  0.597778  0.883333
0.70          0.234444  0.491111  0.486667  0.541111  0.644444
1.00          0.221111  0.495556  0.547778  0.533333  0.548889

Read as: for a given predicted |delta|, pick sigma to land near a desired power (e.g. ~0.8-0.9 for genes meant to be reliably called significant).
