"""Assemble A1 smoke_report.json from measured artifacts (no invented numbers)."""
import json, re, glob, os, sys
A1 = sys.argv[1]; R = f"{A1}/smoke_artifacts/results"
def tv(f):
    t = open(f).read()
    el = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", t).group(1)
    parts = [float(x) for x in el.split(":")]; sec = sum(p * 60 ** i for i, p in enumerate(reversed(parts)))
    rss = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", t).group(1))
    ex = int(re.search(r"Exit status: (\d+)", t).group(1))
    return {"wall_s": round(sec, 2), "peak_rss_gib": round(rss / 1048576, 3), "exit": ex}
times = {os.path.basename(f)[:-4]: tv(f) for f in sorted(glob.glob(f"{R}/*time_*.txt"))}
times["install"] = tv(f"{R}/install_time.log")
J = lambda n: json.load(open(f"{R}/{n}"))
ws = json.load(open(f"{A1}/smoke_artifacts/wheel_sizes.json"))
rep = {
 "schema": "A1_state smoke_report v1", "date": "2026-10-17", "data": "SYNTHETIC only (no production / challenge data used)",
 "verdict": {"smoke_mechanics": "PASS (with 1 env workaround for infer/resume)",
             "perturbation_signal_learned_in_budget": "NO (300-500 steps toy model; not a quality claim)",
             "local_full_training": "INFEASIBLE (CPU)"},
 "package": {"name": "arc-state", "version_installed": "0.11.1 (PyPI latest; tag v0.11.1 = cc22e694f9d16b2a817fc91d115d58650b69c745)",
             "repo_main_commit": "9bbfe78a434a55205e4de834e1ea99f85f7a3add (pyproject 0.11.3, unreleased on PyPI)",
             "python": "3.11.16", "torch": "2.14.1+cpu", "lightning": "2.6.6", "cell-load": "0.10.4", "cell-eval": "0.8.2",
             "transformers": "5.20.1", "anndata": "0.12.19", "numpy": "2.4.6", "n_packages": ws["n_packages"]},
 "install_footprint": {"download_bytes_wheels_VERIFIED_from_index": ws["total_bytes"], "download_mb": round(ws["total_bytes"] / 1e6, 1),
                       "torch_cpu_wheel_mb": 196.2, "venv_on_disk_gib_VERIFIED_du": 2.2, "uv_cache_mb": 60,
                       "under_3GB_cap": True, "install_wall_s": times["install"]["wall_s"],
                       "pretrained_weights_downloaded": False},
 "synthetic_dataset": {"cells": 2250, "genes": 400, "cell_types": ["ctA", "ctB", "ctC"], "perturbations": 15, "control_label": "non-targeting",
                       "cells_per_pert_per_ct": 40, "controls_per_ct": 150, "integer_counts": True, "median_umi": 2994.5, "seed": 20261017,
                       "obs_columns": {"pert_col": "target_gene", "cell_type_key": "cell_type", "batch_col": "batch_var"},
                       "sha256_raw_h5ad": "e972c3ab4f9bdba5463bb77d18ad48143e984f1b2fb14951c21e1ac17f312b40"},
 "split_toml": {"zeroshot": {"synth.ctC": "test"}, "fewshot": {"synth.ctA": {"val": ["SG0013", "SG0014"]}}},
 "train_config": {"model": "state_sm + overrides (hidden_dim 64, cell_set_len 16, 2 layers, 4 heads, intermediate 128)",
                  "output_space": "all", "embed_key": None, "batch_size": 4, "max_steps": 300, "lr": "1e-4 (default)", "threads": 4,
                  "num_workers": 0, "n_params": J("cmp_AB.json")["n_params"]},
 "steps": {
   "preprocess_train": times["smoke_time_preprocess"],
   "train_runA_seed42_300": times["smoke_time_trainA"], "train_runB_seed42_300": times["smoke_time_train_runB"],
   "train_runC_seed7_300": times["smoke_time_train_runC"], "train_runD_seed42_500_lr1e-3": times["smoke_time_train_runD"],
   "train_resume_from_last_300_to_400": times["smoke_time_train_resume"],
   "predict_test_split": times["smoke_time_predictA"],
   "infer_runA_1": times["smoke_time_infer_a1"], "infer_runA_2": times["smoke_time_infer_a2"],
   "infer_runB": times["smoke_time_infer_b1"], "infer_runC": times["smoke_time_infer_c1"]},
 "loss_runA": {"train_step49": 17.23, "train_step299": 7.43, "val_step99": 12.27, "val_step299": 8.72},
 "loss_runD_lr1e-3": {"train_step49": 7.18, "train_step499": 2.31, "val_step99": 4.97, "val_step499": 2.43},
 "determinism": {"same_seed_weights": J("cmp_AB.json"), "different_seed_weights": J("cmp_AC.json"),
                 "infer_same_ckpt_same_seed_bitwise_equal": J("verify.json")["infer"]["same_ckpt_same_seed_bitwise_equal(a1,a2)"],
                 "infer_retrained_same_seed_bitwise_equal": J("verify.json")["infer"]["same_seed_retrained_bitwise_equal(a1,b1)"],
                 "infer_diff_seed_max_abs_diff": J("verify.json")["infer"]["diff_seed_max_abs_diff(a1,c1)"],
                 "scope": "CPU, 4 threads, num_workers=0; GPU determinism UNVERIFIED",
                 "note": "checkpoint FILE sha256 differs between same-seed runs (embedded run paths/names); all 42 weight tensors bitwise equal"},
 "outputs": {"infer": {k: v for k, v in J("verify.json")["infer"].items() if not k.startswith(("same_", "diff_"))},
             "predict": J("verify.json")["predict"],
             "predict_gene_axis_note": "adata_pred/adata_real written WITHOUT gene names (var index '0'..'399'); column order = var_dims.pkl['gene_names'] = input order; X clipped to [0,14]"},
 "split_leakage": J("verify.json")["split"],
 "split_leakage_note": "zeroshot context: all its CONTROL cells go to train by design (context embedding); its perturbed cells are test only. fewshot: listed perts removed from that context's train only; controls shared across train/val/test (test_index_overlap_train=150 are ctC controls). If no val split exists, cell-load validates on TEST and best.ckpt is chosen by val_loss.",
 "checkpoint_reload": J("verify.json")["reload"],
 "checkpoint_reload_issues": [
   "state tx infer (0.11.1, and main 9bbfe78) calls load_from_checkpoint without weights_only -> torch 2.14 default weights_only=True -> UnpicklingError (numpy scalar global) on its OWN checkpoint. Workaround used: TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1 (own checkpoints only). state tx predict passes weights_only=False and works.",
   "state tx train resume from last.ckpt hits the same error; with the env workaround it resumes, but Lightning writes last-v1.ckpt/best-v1.ckpt (step 400) while final.ckpt and last.ckpt stay at step 300 (stale)."],
 "synthetic_signal_check_informational": {"runA_300_steps": J("signal_runA.json"), "runD_500_steps_lr1e-3": J("signal_runD.json"),
   "interpretation": "loss decreases but per-perturbation effects are NOT recovered within 300-500 toy steps (median cosine ~0, KD not reproduced). Mechanics only; learnability on real data UNVERIFIED."},
 "cpu_throughput_probe": {"what": "VCC-tutorial-size model (model=state_sm: hidden 672, cell_set_len 128, 4 layers; 163M params, 142M trainable) on SYNTHETIC 2,560 cells x 18,533 genes, batch 16, output_space all, 8 threads; NOT training",
   "probe1_30_steps": {**times["probe_time_probe_sm"], "progress_bar_rate_it_s": 0.35, "load_avg_1min_range": "6-12"},
   "probe2_20_steps": {**times["probe_time_probe_sm2"], "progress_bar_rate_it_s": 0.07, "load_avg_1min_range": "14-21"},
   "flops_per_step_VERIFIED": 1.747e12, "official_tutorial_flops_per_batch_VERIFIED": 1.727e12,
   "checkpoint_size_bytes_with_optimizer": 1795459491, "probe_checkpoints_deleted": True},
 "disk": {"sandbox_total_gib_after_cleanup": 2.6, "smoke_runs_mb": 176},
 "resource_rule": "every job ran under systemd-run --user --scope -p MemoryMax=6G -p MemorySwapMax=2G",
}
json.dump(rep, open(f"{A1}/smoke_report.json", "w"), indent=1)
print("ok", len(json.dumps(rep)))
