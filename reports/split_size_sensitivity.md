# n_real sensitivity to cells/target (split-size proxy)

Downsampling Jurkat/RPE-1's v2 real data (>=200 cells/target) to smaller caps and recomputing real Wilcoxon DE at each -- tests whether the 667-717 mean n_real reported earlier is an artifact of having more cells/target than a 400-cell/200+200-split production scenario would give.

## Jurkat

 cap  n_targets  mean_n_real  median_n_real  max_n_real
  20        184    12.021739            1.0         308
  40        184    55.119565            3.0         859
  72        184   143.755435            9.0        2150
 100        184   230.614130           17.0        3220
 150        184   365.614130           52.0        3980
 200        184   494.407609           87.5        4581

## RPE1

 cap  n_targets  mean_n_real  median_n_real  max_n_real
  20        185    43.005405            2.0         918
  40        185   120.572973            6.0        2382
  72        185   228.135135           12.0        2872
 100        185   319.621622           16.0        3510
 150        185   446.670270           34.0        4293
 200        185   553.054054           59.0        4858
