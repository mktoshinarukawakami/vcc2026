"""Verify STATE smoke outputs: determinism, gene axis/order, labels, split leakage, checkpoint reload. SYNTHETIC data only."""
import json, sys, numpy as np, anndata as ad, torch, scipy.sparse as sp
SB = "/home/user/vcc_state_sandbox/smoke"
out = {}
proc = ad.read_h5ad(f"{SB}/data/processed/synth.h5ad")
genes = list(proc.var_names)
targets = sorted(t for t in proc.obs["target_gene"].unique() if t != "non-targeting")

def dense(x): return x.toarray() if sp.issparse(x) else np.asarray(x)

# 1) infer outputs
P = {k: ad.read_h5ad(f"{SB}/infer_out/pred_{k}.h5ad") for k in ["a1", "a2", "b1", "c1"]}
Xa1 = dense(P["a1"].X)
out["infer"] = {
    "shape": list(P["a1"].shape),
    "gene_axis_equals_input_order": list(P["a1"].var_names) == genes,
    "n_genes_out": int(P["a1"].n_vars),
    "labels": {str(k): int(v) for k, v in P["a1"].obs["target_gene"].value_counts().sort_index().items()},
    "cell_types": sorted(map(str, P["a1"].obs["cell_type"].unique())),
    "all_targets_present": sorted(set(P["a1"].obs["target_gene"].astype(str)) - {"non-targeting"}) == targets,
    "nan_inf": int((~np.isfinite(Xa1)).sum()),
    "min_max": [float(Xa1.min()), float(Xa1.max())],
    "same_ckpt_same_seed_bitwise_equal(a1,a2)": bool(np.array_equal(Xa1, dense(P["a2"].X))),
    "same_seed_retrained_bitwise_equal(a1,b1)": bool(np.array_equal(Xa1, dense(P["b1"].X))),
    "diff_seed_max_abs_diff(a1,c1)": float(np.abs(Xa1 - dense(P["c1"].X)).max()),
    "obs_order_equal(a1,b1)": bool((P["a1"].obs["target_gene"].astype(str).values == P["b1"].obs["target_gene"].astype(str).values).all()),
}

# synthetic-truth sanity (informational only; 300 steps on toy data): pseudobulk deltas in held-out ctC
def pb_delta(a, X):
    lab = a.obs["target_gene"].astype(str).values
    ctrl = X[lab == "non-targeting"].mean(0)
    return {t: X[lab == t].mean(0) - ctrl for t in targets}
m = (proc.obs["cell_type"] == "ctC").values
real = pb_delta(proc[m], dense(proc[m].X))
pred = pb_delta(P["a1"], Xa1)
cos = [float(np.dot(real[t], pred[t]) / (np.linalg.norm(real[t]) * np.linalg.norm(pred[t]) + 1e-12)) for t in targets]
R = np.stack([real[t] for t in targets]); Pm = np.stack([pred[t] for t in targets])
Rc, Pc = R - R.mean(0), Pm - Pm.mean(0)
ccos = [float(np.dot(Rc[i], Pc[i]) / (np.linalg.norm(Rc[i]) * np.linalg.norm(Pc[i]) + 1e-12)) for i in range(len(targets))]
kd = [float(pred[t][genes.index(t)]) for t in targets]
out["synthetic_truth_sanity_ctC"] = {"median_cosine_delta": float(np.median(cos)), "median_centered_cosine": float(np.median(ccos)),
                                      "median_pred_target_gene_delta_log1p": float(np.median(kd)),
                                      "n_targets_pred_kd_negative": int(sum(k < 0 for k in kd)), "n_targets": len(targets)}

# 2) predict outputs (official test split)
pp = ad.read_h5ad(f"{SB}/runs/runA/eval_final.ckpt/adata_pred.h5ad")
pr = ad.read_h5ad(f"{SB}/runs/runA/eval_final.ckpt/adata_real.h5ad")
out["predict"] = {"shape": list(pp.shape), "gene_axis_equals_input_order": list(pp.var_names) == genes,
                  "pred_real_same_axis": list(pp.var_names) == list(pr.var_names),
                  "cell_types": sorted(map(str, pp.obs["cell_type"].unique())),
                  "labels": {str(k): int(v) for k, v in pp.obs["target_gene"].value_counts().sort_index().items()},
                  "obs_columns": list(map(str, pp.obs.columns))}

# 3) split leakage: rebuild the data module exactly as saved by `state tx train`
from cell_load.data_modules import PerturbationDataModule
dm = PerturbationDataModule.load_state(f"{SB}/runs/runA/data_module.torch")
dm.setup(stage="fit")
def subset_cells(subsets):
    rows = []
    for s in subsets:
        idx = np.asarray(s.indices)
        rows.extend(idx.tolist())
    return np.array(sorted(set(rows)))
obs = proc.obs.reset_index(drop=True)
res = {}
for name, subs in [("train", dm.train_datasets), ("val", dm.val_datasets), ("test", dm.test_datasets)]:
    ix = subset_cells(subs)
    o = obs.iloc[ix]
    res[name] = {"n_cells": int(len(ix)),
                 "by_celltype_pert_vs_ctrl": {ct: {"pert": int(((o.cell_type == ct) & (o.target_gene != "non-targeting")).sum()),
                                                   "ctrl": int(((o.cell_type == ct) & (o.target_gene == "non-targeting")).sum())}
                                              for ct in ["ctA", "ctB", "ctC"]}}
tr = obs.iloc[subset_cells(dm.train_datasets)]
res["leak_heldout_context_perturbed_cells_in_train"] = int(((tr.cell_type == "ctC") & (tr.target_gene != "non-targeting")).sum())
res["heldout_context_control_cells_in_train"] = int(((tr.cell_type == "ctC") & (tr.target_gene == "non-targeting")).sum())
res["leak_fewshot_val_perts_ctA_in_train"] = int(((tr.cell_type == "ctA") & tr.target_gene.isin(["SG0013", "SG0014"])).sum())
res["val_targets_still_trained_in_other_contexts"] = int(((tr.cell_type != "ctA") & tr.target_gene.isin(["SG0013", "SG0014"])).sum())
res["test_index_overlap_train"] = int(len(np.intersect1d(subset_cells(dm.test_datasets), subset_cells(dm.train_datasets))))
out["split"] = res

# 4) checkpoint reload: official model class, compare with saved tensors
from state.tx.models.state_transition import StateTransitionPerturbationModel
ck = f"{SB}/runs/runA/checkpoints/final.ckpt"
m1 = StateTransitionPerturbationModel.load_from_checkpoint(ck, weights_only=False, map_location="cpu")
sd = torch.load(ck, map_location="cpu", weights_only=False)["state_dict"]
out["reload"] = {"official_class_load_ok": True,
                 "state_dict_identical_after_reload": all(torch.equal(m1.state_dict()[k], sd[k]) for k in sd),
                 "resume_global_steps": {f: int(torch.load(f"{SB}/runs/runB_resume/checkpoints/{f}.ckpt", map_location="cpu", weights_only=False)["global_step"])
                                         for f in ["final", "last", "best", "last-v1", "best-v1"]}}
json.dump(out, open(sys.argv[1], "w"), indent=1)
print(json.dumps(out, indent=1))
