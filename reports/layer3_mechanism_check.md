# Layer 3 mechanism check: does S_p actually control significance?

kappa=0.3, lambda=1.0, sigma=0.1, |S_p|=30, 20 sampled Jurkat perturbations.

Expected if the mechanism works: n_real close to 30, high overlap between the significant set and S_p, S_p p-values skewed low, non-S_p p-values ~uniform.

## Per-perturbation n_real vs S_p overlap

         target  n_real  |S_p|  overlap(sig, S_p)  overlap_frac_of_Sp
ENSG00000130312      27     30                 25            0.833333
ENSG00000156603      33     30                 30            1.000000
ENSG00000111361      33     30                 30            1.000000
ENSG00000105568      31     30                 30            1.000000
ENSG00000186395      31     30                 30            1.000000
ENSG00000261236      30     30                 30            1.000000
ENSG00000197111      33     30                 30            1.000000
ENSG00000171823      26     30                 25            0.833333
ENSG00000221983      32     30                 30            1.000000
ENSG00000033327      30     30                 30            1.000000
ENSG00000133059      32     30                 30            1.000000
ENSG00000109920      34     30                 30            1.000000
ENSG00000119777      31     30                 30            1.000000
ENSG00000100033      31     30                 30            1.000000
ENSG00000108784      32     30                 30            1.000000
ENSG00000146457      31     30                 30            1.000000
ENSG00000105732      30     30                 30            1.000000
ENSG00000101003      31     30                 30            1.000000
ENSG00000116754      31     30                 30            1.000000
ENSG00000108064      33     30                 30            1.000000

mean n_real = 31.1 (target: ~30)
mean overlap fraction of S_p that IS significant = 0.983

## p-value distributions

S_p genes (n=600): median p=0.0000, fraction p<0.05 = 0.9867
non-S_p genes (n=161900): median p=0.5201, fraction p<0.05 = 0.0395
(non-S_p should be close to a uniform[0,1] null: median~0.5, fraction p<0.05~0.05)
