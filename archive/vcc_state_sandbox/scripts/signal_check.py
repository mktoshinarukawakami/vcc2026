"""Pseudobulk delta agreement of STATE predictions vs SYNTHETIC truth (informational; toy data)."""
import sys, json, numpy as np, anndata as ad, scipy.sparse as sp
proc = ad.read_h5ad("/home/user/vcc_state_sandbox/smoke/data/processed/synth.h5ad"); genes = list(proc.var_names)
d = lambda x: x.toarray() if sp.issparse(x) else np.asarray(x)
targets = [f"SG{i:04d}" for i in range(15)]
def pb(a, X):
    lab = a.obs["target_gene"].astype(str).values; c = X[lab == "non-targeting"].mean(0)
    return np.stack([X[lab == t].mean(0) - c for t in targets])
cosf = lambda A, B: [float(A[i] @ B[i] / (np.linalg.norm(A[i]) * np.linalg.norm(B[i]) + 1e-12)) for i in range(len(A))]
res = {}
for ct, f in zip(sys.argv[1::2], sys.argv[2::2]):
    m = (proc.obs.cell_type == ct).values
    R = pb(proc[m], d(proc[m].X)); p = ad.read_h5ad(f); P = pb(p, d(p.X))
    res[ct] = {"median_cosine": float(np.median(cosf(R, P))),
               "median_centered_cosine": float(np.median(cosf(R - R.mean(0), P - P.mean(0)))),
               "pred_kd_median": float(np.median([P[i, genes.index(t)] for i, t in enumerate(targets)])),
               "real_kd_median": float(np.median([R[i, genes.index(t)] for i, t in enumerate(targets)])),
               "n_kd_negative": int(sum(P[i, genes.index(t)] < 0 for i, t in enumerate(targets)))}
print(json.dumps(res, indent=1))
