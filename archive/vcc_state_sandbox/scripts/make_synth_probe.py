"""SYNTHETIC VCC-scale gene axis (18,533 genes) for a CPU throughput probe only."""
import sys, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
rng = np.random.default_rng(7)
G, perts, cts, n_pc, n_ctrl = 18533, [f"PG{i:05d}" for i in range(8)], ["ctA", "ctB"], 128, 256
genes = [f"PG{i:05d}" for i in range(G)]
base = rng.normal(-1.0, 1.8, G)
blocks, obs = [], []
for ct in cts:
    dev = rng.normal(0, 0.4, G)
    for lab, n in [("non-targeting", n_ctrl)] + [(p, n_pc) for p in perts]:
        lm = base + dev
        if lab != "non-targeting": lm = lm.copy(); lm[genes.index(lab)] -= 2.3
        pr = np.exp(lm) / np.exp(lm).sum()
        lib = rng.lognormal(np.log(8000), 0.3, n)
        blocks.append(sp.csr_matrix(rng.poisson(lib[:, None] * pr[None, :]).astype(np.float32)))
        obs += [(lab, ct, f"{ct}_b{rng.integers(2)}") for _ in range(n)]
X = sp.vstack(blocks).tocsr()
o = pd.DataFrame(obs, columns=["target_gene", "cell_type", "batch_var"]).astype("category")
o.index = [f"c{i:05d}" for i in range(len(o))]
ad.AnnData(X=X, obs=o, var=pd.DataFrame(index=genes)).write_h5ad(sys.argv[1])
print(X.shape, X.nnz, float(np.median(np.asarray(X.sum(1)).ravel())))
