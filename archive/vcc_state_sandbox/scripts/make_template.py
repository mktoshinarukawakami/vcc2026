"""Template for `state tx infer`: control cells of the held-out context (ctC) only, from the preprocessed file."""
import sys, anndata as ad
a = ad.read_h5ad(sys.argv[1])
m = (a.obs["cell_type"] == "ctC") & (a.obs["target_gene"] == "non-targeting")
t = a[m.values].copy()
t.write_h5ad(sys.argv[2]); print(t.shape, t.obs["target_gene"].unique().tolist())
