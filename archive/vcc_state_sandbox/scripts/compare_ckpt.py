"""Compare state_dicts / hparams / loss curves of two of OUR OWN smoke-test checkpoints."""
import sys, json, csv, torch
a, b = sys.argv[1], sys.argv[2]
ca = torch.load(f"{a}/checkpoints/final.ckpt", map_location="cpu", weights_only=False)
cb = torch.load(f"{b}/checkpoints/final.ckpt", map_location="cpu", weights_only=False)
sa, sb = ca["state_dict"], cb["state_dict"]
assert sa.keys() == sb.keys()
maxdiff = max(float((sa[k].float() - sb[k].float()).abs().max()) for k in sa if sa[k].numel())
n_exact = sum(torch.equal(sa[k], sb[k]) for k in sa)
la = [r["train_loss"] for r in csv.DictReader(open(f"{a}/version_0/metrics.csv")) if r["train_loss"]]
lb = [r["train_loss"] for r in csv.DictReader(open(f"{b}/version_0/metrics.csv")) if r["train_loss"]]
hp_diff = sorted(k for k in set(ca["hyper_parameters"]) | set(cb["hyper_parameters"])
                 if str(ca["hyper_parameters"].get(k)) != str(cb["hyper_parameters"].get(k)))
print(json.dumps({"n_tensors": len(sa), "n_tensors_bitwise_equal": n_exact, "max_abs_param_diff": maxdiff,
                  "loss_curve_equal": la == lb, "loss_a_last": la[-1], "loss_b_last": lb[-1],
                  "global_step": [ca.get("global_step"), cb.get("global_step")],
                  "ckpt_top_keys": sorted(ca.keys()), "hparam_keys_differing": hp_diff,
                  "n_params": int(sum(v.numel() for v in sa.values()))}, indent=1))
