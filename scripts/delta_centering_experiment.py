"""Test delta-centering as the fix for the compositional bias condition C
isolated (nmae_diagnosis_b.py): the downstream delta vector's own aggregate
mass isn't zero, so the single renormalization pass (algebraically identical
whether described as "restore total" or "relative-abundance renormalize")
smears a net +0.041-median bias across all gate-eligible non-target genes.

Fix (per-pert, per-context): before applying the shrink*kappa-scaled downstream
log2fc vector, subtract its control-abundance-weighted mean so the applied
vector has ~zero weighted mass -- the renormalization pass then has nothing
systematic left to redistribute.

    m = sum_g w_g * downstream_log2fc_g          (w_g: control relative abundance, sums to 1)
    downstream_log2fc_centered_g = downstream_log2fc_g - m

Three variants of w_g / the centering statistic:
  1. weighted_all:  w_g = ctrl_cpm[ctx]_g / sum(ctrl_cpm[ctx]) over all orion-resolved,
     non-self genes.
  2. weighted_cpm5: same, but restricted to control CPM>=5 (gate-eligible) genes only
     (renormalized to sum 1 over that subset) -- matches the population the metric
     actually scores over.
  3. median: unweighted median of downstream_log2fc_g over the same resolved,
     non-self gene set.

Also adds the small floor fix (separately requested, not part of the centering
test): after computing `modified` (post self+downstream multiply, pre-restore),
floor gate-eligible genes' per-cell mean at FLOOR_MEAN so Poisson can't land all
400 cells at exactly 0 for a gene the NMAE gate could include (P(all 400 zero)
at mean=FLOOR_MEAN is ~1e-6, decided from e^{-400*mean}<1e-6 => mean>0.0345,
FLOOR_MEAN=0.05 for margin).
"""

from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from nmae_diagnosis import (  # noqa: E402
    CONTROLS_DIR, GATE_CPM_MIN, CELLS_PER_PERT, N_SUBSAMPLE_PERTS,
    real_control_cpm_mean, group_cpm_mean,
)
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "delta_centering.md"
KAPPA = 0.15  # same magnitude as the condition C/D that exposed the bias
# FLOOR_MEAN=0.05 was miscalibrated: gate-eligible (CPM>=5) genes' natural per-cell
# mean is itself only ~0.1 (CPM=5 at a ~20k-UMI library), so a 0.05 floor bound on a
# large chunk of the SAME population being measured and directly inflated it (measured:
# floor-only with m=0 centering alone reproduced ~all of the "worse" result, median
# 0.0709 vs the floorless uncentered baseline's 0.0405). 0.01 sits 10x below the
# natural baseline so it essentially never binds on an unsuppressed gene, only on ones
# actually driven far below their own baseline.
FLOOR_MEAN = 0.01


def resolved_mask_for(genes: list[str]) -> np.ndarray:
    axis = resolve_active_axis()
    gene_pos_axis = {g: i for i, g in enumerate(axis.ensembl_ids)}
    sym2ens = load_symbol_to_ensembl_reference()
    panel_to_orion = np.full(len(genes), -1, dtype=np.int64)
    for i, g in enumerate(genes):
        ens = sym2ens.get(g)
        if ens is not None and ens in gene_pos_axis:
            panel_to_orion[i] = gene_pos_axis[ens]
    return panel_to_orion >= 0


def centering_stat(vec: np.ndarray, weights: np.ndarray, mask: np.ndarray, method: str) -> float:
    """m such that subtracting it from vec[mask] removes the systematic bias the
    restore/renormalize step introduces. NOTE: a plain weighted ARITHMETIC mean of
    log2fc (method="weighted_all"/"weighted_cpm5") does NOT actually zero that bias
    -- restore_factor depends on the LINEAR-space weighted mean of 2**vec, and by
    Jensen's inequality (2**x is convex) E[2**X] > 2**E[X] whenever X has spread,
    so a log-space-zero-mean vector still leaves E[2**X] > 1 (measured: for a
    typical pert here E[2**downstream]=0.960 before centering but 1.037 AFTER
    log-space centering -- centering in log-space alone moved it further from 1,
    not closer). method="linear" fixes this by solving in linear space directly:
    m = log2( sum_g w_g * 2**vec_g / sum_g w_g ), which guarantees the weighted
    LINEAR mean of 2**(vec-m) is exactly 1 -- the actual restore-invariance
    condition."""
    v = vec[mask]
    if method == "median":
        return float(np.median(v)) if v.size else 0.0
    w = weights[mask]
    wsum = w.sum()
    if wsum <= 0:
        return 0.0
    if method == "linear":
        lin_mean = (w * (2.0 ** v)).sum() / wsum
        return float(np.log2(lin_mean)) if lin_mean > 0 else 0.0
    return float((v * w).sum() / wsum)


def build_scored_condition(genes, perts, contexts, self_on, delta_on, self_log2fc, delta, z,
                            resolved, ctrl_cpm, centering_method, gate_only_weight, apply_floor, seed_master):
    gene_pos = {g: i for i, g in enumerate(genes)}
    rng_master = np.random.default_rng(seed_master)
    non_target_gate_lfc = []
    centered_vectors = {}  # pert -> (raw, centered) downstream_log2fc (context A only, for cosine check)

    for ctx in contexts:
        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(a.var_names) == genes
        ctrl_X = a.X.tocsr()
        n_ctrl = ctrl_X.shape[0]
        gate_mask_ctx = ctrl_cpm[ctx] >= GATE_CPM_MIN
        for pert in perts:
            seed = rng_master.integers(0, 2**31 - 1)
            rng = np.random.default_rng(seed)
            idx = rng.integers(0, n_ctrl, size=CELLS_PER_PERT)
            base = ctrl_X[idx].toarray().astype(np.float64)
            original_total = base.sum(axis=1)
            modified = base.copy()
            gi = gene_pos.get(pert)
            non_self_mask = np.ones(len(genes), dtype=bool)
            if gi is not None:
                non_self_mask[gi] = False

            if self_on and gi is not None:
                per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=CELLS_PER_PERT)
                per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
                modified[:, gi] *= 2.0 ** per_cell_log2fc

            if delta_on:
                d, zg = delta[pert], z[pert]
                shrink = (zg**2) / (zg**2 + v4.LAMBDA)
                downstream_log2fc = np.clip(d * shrink * KAPPA, *v4.DOWNSTREAM_LOG2FC_CLIP)

                apply_mask = resolved & non_self_mask  # the only genes carrying real orion signal
                if centering_method is None:
                    m = 0.0
                else:
                    weight_mask = apply_mask & gate_mask_ctx if gate_only_weight else apply_mask
                    m = centering_stat(downstream_log2fc, ctrl_cpm[ctx], weight_mask, centering_method)
                # subtract m ONLY where there is real signal to correct -- unresolved genes
                # (no orion mapping, delta=0 by construction) and the target's own gene must
                # stay exactly untouched, or centering itself injects a spurious uniform bump
                # on genes that were never part of the signal (the same bug class as condition C).
                centered = downstream_log2fc.copy()
                centered[apply_mask] = downstream_log2fc[apply_mask] - m
                if ctx == contexts[0]:
                    centered_vectors.setdefault(pert, (downstream_log2fc.copy(), centered.copy()))
                downstream_log2fc = centered
                modified *= 2.0 ** downstream_log2fc[None, :]

            if apply_floor:
                modified[:, gate_mask_ctx] = np.maximum(modified[:, gate_mask_ctx], FLOOR_MEAN)

            new_total = modified.sum(axis=1)
            with np.errstate(divide="ignore", invalid="ignore"):
                restore_factor = np.where(new_total > 0, original_total / new_total, 1.0)
            modified *= restore_factor[:, None]

            noisy = rng.poisson(modified).astype(np.float64)
            pred_cpm, _ = group_cpm_mean(noisy)
            lfc = np.log2((pred_cpm + 1e-9) / (ctrl_cpm[ctx] + 1e-9))
            gate_mask = non_self_mask & gate_mask_ctx
            non_target_gate_lfc.append(lfc[gate_mask])

    arr = np.concatenate(non_target_gate_lfc)
    summary = {
        "n": len(arr),
        "median": float(np.median(arr)),
        "p5": float(np.percentile(arr, 5)),
        "p95": float(np.percentile(arr, 95)),
        "frac_positive": float((arr > 0).mean()),
    }

    # cosine similarity structure: pairwise cosine among perts' downstream vectors
    # (resolved dims only), before vs after centering -- only meaningful when delta
    # was actually applied (centered_vectors stays empty otherwise).
    cos_summary = None
    perts_with_vec = list(centered_vectors.keys())
    if delta_on and len(perts_with_vec) > 1:
        before_mat = np.stack([centered_vectors[p][0][resolved] for p in perts_with_vec])
        after_mat = np.stack([centered_vectors[p][1][resolved] for p in perts_with_vec])

        def pairwise_cos_summary(mat):
            norms = np.linalg.norm(mat, axis=1, keepdims=True)
            norms[norms == 0] = 1.0
            unit = mat / norms
            sim = unit @ unit.T
            iu = np.triu_indices(len(mat), k=1)
            vals = sim[iu]
            return float(np.median(vals)), float(np.mean(vals))

        med_before, mean_before = pairwise_cos_summary(before_mat)
        med_after, mean_after = pairwise_cos_summary(after_mat)
        cos_summary = {
            "median_before": med_before, "mean_before": mean_before,
            "median_after": med_after, "mean_after": mean_after,
        }

    return summary, cos_summary


def main() -> None:
    genes_ctrl = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    all_perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    contexts = ["A", "B", "C"]

    print("loading real control CPM means per context...")
    ctrl_cpm = {}
    for ctx in contexts:
        m, genes_c, _ = real_control_cpm_mean(ctx)
        assert genes_c == genes_ctrl
        ctrl_cpm[ctx] = m

    print("computing orion transfer signals...")
    self_log2fc, delta, z = v4.compute_signals(genes_ctrl, all_perts)
    resolved = resolved_mask_for(genes_ctrl)
    print(f"resolved (orion-mapped) genes: {resolved.sum()}/{len(genes_ctrl)}")

    rng = np.random.default_rng(777)
    sub_perts = list(rng.choice(all_perts, size=N_SUBSAMPLE_PERTS, replace=False))

    variants = [
        ("weighted_all", False),
        ("weighted_cpm5", True),
        ("median", False),
        ("linear", False),   # corrected: log of the weighted LINEAR mean of 2**delta
        ("linear", True),    # same, gate-restricted weights
    ]

    lines = ["# delta centering: fixing condition C's compositional bias\n"]
    lines.append(f"kappa={KAPPA}, floor_mean={FLOOR_MEAN} (applied to gate-eligible genes pre-restore), "
                 f"{N_SUBSAMPLE_PERTS}-pert subsample (seed 777).\n")

    baseline_results = {}
    for label, self_on, delta_on in [("A: self OFF/delta OFF (no floor, uncentered)", False, False),
                                      ("C-uncentered: self OFF/delta ON", False, True),
                                      ("D-uncentered: self ON/delta ON", True, True)]:
        summary, cos = build_scored_condition(
            genes_ctrl, sub_perts, contexts, self_on, delta_on, self_log2fc, delta, z,
            resolved, ctrl_cpm, centering_method="median", gate_only_weight=False,
            apply_floor=False, seed_master=8001,
        )
        baseline_results[label] = (summary, cos)
        print(label, summary, cos)

    lines.append("## baseline (no centering, no floor) -- reproduces nmae_diagnosis_b.py\n")
    lines.append("| condition | median | p5 | p95 | positive% |")
    lines.append("|---|---|---|---|---|")
    for label, (s, _) in baseline_results.items():
        lines.append(f"| {label} | {s['median']:.5f} | {s['p5']:.4f} | {s['p95']:.4f} | {s['frac_positive']*100:.2f}% |")
    lines.append("")

    def vlabel(method, gate_only):
        return f"{method}{'+gate' if gate_only else ''}"

    lines.append("## centering variants WITHOUT floor (isolates centering's own effect, no floor confound)\n")
    lines.append("| variant | median | p5 | p95 | positive% | cos median (before->after) | cos mean (before->after) |")
    lines.append("|---|---|---|---|---|---|---|")
    variant_results_nofloor = {}
    for method, gate_only in variants:
        label = vlabel(method, gate_only)
        summary, cos = build_scored_condition(
            genes_ctrl, sub_perts, contexts, False, True, self_log2fc, delta, z,
            resolved, ctrl_cpm, centering_method=method, gate_only_weight=gate_only,
            apply_floor=False, seed_master=8002,
        )
        variant_results_nofloor[label] = (summary, cos)
        cos_str = f"{cos['median_before']:.4f} -> {cos['median_after']:.4f}" if cos else "n/a"
        cos_mean_str = f"{cos['mean_before']:.4f} -> {cos['mean_after']:.4f}" if cos else "n/a"
        lines.append(f"| {label} | {summary['median']:.5f} | {summary['p5']:.4f} | {summary['p95']:.4f} | "
                      f"{summary['frac_positive']*100:.2f}% | {cos_str} | {cos_mean_str} |")
        print("nofloor", label, summary, cos)
    lines.append("")

    lines.append(f"## centering variants WITH floor (floor_mean={FLOOR_MEAN}, recalibrated) -- v5 candidate config\n")
    lines.append("| variant | median | p5 | p95 | positive% | cos median (before->after) | cos mean (before->after) |")
    lines.append("|---|---|---|---|---|---|---|")
    variant_results = {}
    for method, gate_only in variants:
        label = vlabel(method, gate_only)
        summary, cos = build_scored_condition(
            genes_ctrl, sub_perts, contexts, False, True, self_log2fc, delta, z,
            resolved, ctrl_cpm, centering_method=method, gate_only_weight=gate_only,
            apply_floor=True, seed_master=8002,
        )
        variant_results[label] = (summary, cos)
        cos_str = f"{cos['median_before']:.4f} -> {cos['median_after']:.4f}" if cos else "n/a"
        cos_mean_str = f"{cos['mean_before']:.4f} -> {cos['mean_after']:.4f}" if cos else "n/a"
        lines.append(f"| {label} | {summary['median']:.5f} | {summary['p5']:.4f} | {summary['p95']:.4f} | "
                      f"{summary['frac_positive']*100:.2f}% | {cos_str} | {cos_mean_str} |")
        print("withfloor", label, summary, cos)
    lines.append("")

    lines.append(f"## floor-only, no centering (isolates the recalibrated floor_mean={FLOOR_MEAN}'s own contribution)\n")
    floor_only_summary, _ = build_scored_condition(
        genes_ctrl, sub_perts, contexts, False, True, self_log2fc, delta, z,
        resolved, ctrl_cpm, centering_method=None, gate_only_weight=False,
        apply_floor=True, seed_master=8001,
    )
    lines.append(f"| floor only (m=0) | {floor_only_summary['median']:.5f} | {floor_only_summary['p5']:.4f} | "
                 f"{floor_only_summary['p95']:.4f} | {floor_only_summary['frac_positive']*100:.2f}% |")
    print("floor-only (m=0):", floor_only_summary)
    lines.append("")

    lines.append("## same, with self ON too (condition D-equivalent, chosen variant should confirm)\n")
    lines.append("| variant | median | p5 | p95 | positive% |")
    lines.append("|---|---|---|---|---|")
    variant_results_d = {}
    for method, gate_only in variants:
        label = vlabel(method, gate_only)
        summary, _ = build_scored_condition(
            genes_ctrl, sub_perts, contexts, True, True, self_log2fc, delta, z,
            resolved, ctrl_cpm, centering_method=method, gate_only_weight=gate_only,
            apply_floor=True, seed_master=8003,
        )
        variant_results_d[label] = summary
        lines.append(f"| {label} | {summary['median']:.5f} | {summary['p5']:.4f} | {summary['p95']:.4f} | {summary['frac_positive']*100:.2f}% |")
    lines.append("")

    lines.append("## judgment\n")
    for method, gate_only in variants:
        label = vlabel(method, gate_only)
        s = variant_results[label][0]
        ok = abs(s["median"]) < 0.005 and 0.45 < s["frac_positive"] < 0.55
        lines.append(f"- **{label}**: median={s['median']:.5f}, positive={s['frac_positive']*100:.2f}% -> "
                      f"{'PASS (|median|<0.005 and positive in [45,55]%)' if ok else 'does not meet target'}")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"written {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
