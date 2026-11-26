"""Tiny SYNTHETIC Perturb-seq AnnData for the STATE smoke test (no real data)."""
import sys, json
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

out = sys.argv[1]
seed = 20261017
rng = np.random.default_rng(seed)
n_genes, n_perts = 400, 15
cell_types = {"ctA": 1.0, "ctB": 0.8, "ctC": 0.6}   # effect scale per context
cells_per_pert, n_ctrl = 40, 150
genes = [f"SG{i:04d}" for i in range(n_genes)]
targets = genes[:n_perts]
base = rng.normal(0.0, 1.5, n_genes)                       # shared log-abundance
ct_dev = {ct: rng.normal(0, 0.5, n_genes) for ct in cell_types}
prog = np.zeros((n_perts, n_genes))
for p in range(n_perts):
    idx = rng.choice(np.arange(n_perts, n_genes), 20, replace=False)
    prog[p, idx] = rng.choice([-0.7, 0.7], 20)
    prog[p, p] = -2.3                                       # CRISPRi knockdown of the target itself
X_blocks, obs = [], []
for ct, scale in cell_types.items():
    for label, n, eff in [("non-targeting", n_ctrl, np.zeros(n_genes))] + [
            (t, cells_per_pert, prog[i]) for i, t in enumerate(targets)]:
        e = eff.copy()
        if label != "non-targeting":
            e = e * scale
            e[targets.index(label)] = -2.3                  # knockdown not scaled
        logmu = base + ct_dev[ct] + e
        p_ = np.exp(logmu) / np.exp(logmu).sum()
        lib = rng.lognormal(np.log(3000), 0.3, n).astype(int)
        mu = lib[:, None] * p_[None, :]
        r = 5.0                                              # NB dispersion
        lam = rng.gamma(r, mu / r)
        X_blocks.append(rng.poisson(lam).astype(np.float32))
        for _ in range(n):
            obs.append((label, ct, f"{ct}_b{rng.integers(2)}"))
X = sp.csr_matrix(np.vstack(X_blocks))
obs = pd.DataFrame(obs, columns=["target_gene", "cell_type", "batch_var"])
for c in obs: obs[c] = obs[c].astype("category")
obs.index = [f"cell{i:05d}" for i in range(len(obs))]
a = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
a.write_h5ad(out)
print(json.dumps({"n_cells": a.n_obs, "n_genes": a.n_vars, "n_perts": n_perts, "cell_types": list(cell_types),
                  "is_integer": bool(np.all(X.data == np.round(X.data))), "median_umi": float(np.median(np.asarray(X.sum(1)).ravel())),
                  "seed": seed}))
