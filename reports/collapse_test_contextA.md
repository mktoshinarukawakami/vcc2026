# Collapse-k small test (context A, 20 targets, untested genes only)


C_p stand-in (context A median C_ctrl) = 14.4402


## orig
- median C_hat = 7.0128 (orig 7.0128); median C_hat/C_p = 0.4856
- claim ratio (sum min(C_hat,C_p), 20 targets) vs orig = 1.0000
- untested-gene share of C_hat: median 0.1281 (orig 0.1281)
- pb max abs diff: 0
- per-cell library rel change: max 0.0000, median per-target std 0.0000
- mean-of-CPM cosine vs orig: median 1.000000, min 1.000000
- n_pred: median 6118.0 (orig 6118.0), max |change| 0


## pair2
- median C_hat = 7.0680 (orig 7.0128); median C_hat/C_p = 0.4895
- claim ratio (sum min(C_hat,C_p), 20 targets) vs orig = 1.0081
- untested-gene share of C_hat: median 0.1351 (orig 0.1281)
- pb max abs diff: 0
- per-cell library rel change: max 0.0153, median per-target std 0.0019
- mean-of-CPM cosine vs orig: median 0.999999, min 0.999999
- n_pred: median 6106.5 (orig 6118.0), max |change| 28


## k20
- median C_hat = 7.9320 (orig 7.0128); median C_hat/C_p = 0.5493
- claim ratio (sum min(C_hat,C_p), 20 targets) vs orig = 1.1334
- untested-gene share of C_hat: median 0.2294 (orig 0.1281)
- pb max abs diff: 0
- per-cell library rel change: max 0.0327, median per-target std 0.0028
- mean-of-CPM cosine vs orig: median 0.999998, min 0.999998
- n_pred: median 6109.0 (orig 6118.0), max |change| 35


## k100
- median C_hat = 11.9184 (orig 7.0128); median C_hat/C_p = 0.8254
- claim ratio (sum min(C_hat,C_p), 20 targets) vs orig = 1.7052
- untested-gene share of C_hat: median 0.4871 (orig 0.1281)
- pb max abs diff: 0
- per-cell library rel change: max 0.0353, median per-target std 0.0032
- mean-of-CPM cosine vs orig: median 0.999996, min 0.999995
- n_pred: median 6106.0 (orig 6118.0), max |change| 41
