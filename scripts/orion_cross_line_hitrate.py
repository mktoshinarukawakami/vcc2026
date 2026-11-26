"""Diagnostic item 1 (2026-08-27): orion HCT116 -> HEK293T transfer hit-rate
-- the closest-possible transfer scenario (same screen, same assay, both
cell lines profiled together), establishing an upper bound: if precision
here is still ~10%, the pseudobulk-ratio METHOD itself is the limit; if it's
closer to ~50%, the earlier Jurkat/RPE-1 result was substantially a
cell-line-DISTANCE problem rather than a method problem.

Caveat, stated plainly: orion has no usable real per-cell data locally (only
2 of ~322 batches remain, ~1.6-1.85 cells/target -- confirmed insufficient
for real Wilcoxon DE). This reuses the SAME NB-simulation methodology
already validated against REAL Jurkat/RPE-1 DE (correlation 0.90/0.976, see
reports/layer3_npred_simulation.md) as a stand-in "real DE" for HCT116,
using HCT116's own measured pseudobulk-ratio delta as the ground-truth mean
shift and its own noise_model for realistic NB variance at n=400/20k depth.
This is NOT independently validated for orion itself (only for
Jurkat/RPE-1) -- treat it as the best available approximation, not a
gold-standard measurement.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
from layer3_npred_simulation import (  # noqa: E402
    DEPTH, GATE_CPM_MIN, N_CELLS, bh_correct, nb_params_from_moments, vectorized_wilcoxon_p,
)
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "orion_cross_line_hitrate.md"
K_GRID = [10, 30, 100, 300, 1000]
N_TARGETS_SAMPLE = 150
SEED = 3141


def orion_raw_delta_and_noise(cell_line: str, targets: list[str], axis_len: int, gene_pos: dict):
    pb = pd.read_parquet(REPO_ROOT / "data" / "processed" / "orion" / "pseudobulk.parquet")
    nm = pd.read_parquet(REPO_ROOT / "data" / "processed" / "orion" / "noise_model.parquet")
    nm = nm[nm["cell_line"] == cell_line]
    mean_cpm = np.zeros(axis_len)
    var_cpm = np.zeros(axis_len)
    for r in nm.itertuples(index=False):
        pos = gene_pos.get(r.gene)
        if pos is not None:
            mean_cpm[pos] = r.mean_cpm
            var_cpm[pos] = r.var_cpm

    sub = pb[pb["cell_line"] == cell_line]
    ntc = sub[sub["target_gene"] == "non-targeting"].iloc[0]
    ntc_counts = np.asarray(ntc.counts, dtype=np.float64)
    ntc_cpm = ntc_counts / max(ntc.total_umi, 1) * 1e6

    rows = sub[(sub["target_gene"].isin(targets)) & (sub["kd_quality"].isin(["pass", "fail"]))]
    delta = {}
    for r in rows.itertuples(index=False):
        counts = np.asarray(r.counts, dtype=np.float64)
        mask = np.asarray(r.detected_mask, dtype=bool)
        cpm = counts / max(r.total_umi, 1) * 1e6
        d = np.zeros(axis_len)
        valid = mask & (ntc_cpm > 0)
        d[valid] = np.log2((cpm[valid] + 1e-9) / (ntc_cpm[valid] + 1e-9))
        delta[r.target_gene] = d
    return delta, mean_cpm, var_cpm


def simulate_real_de(mean_cpm, var_cpm, delta_true, gate, rng):
    """Simulate a 'real' DE call set for one perturbation at production scale,
    using delta_true as the ground-truth mean shift. Returns (padj, real_sign)
    over the gate positions."""
    r, p = nb_params_from_moments(mean_cpm[gate], var_cpm[gate], DEPTH)
    null_samples = rng.negative_binomial(r[None, :].repeat(N_CELLS, axis=0), p[None, :].repeat(N_CELLS, axis=0))
    mean_alt = (r * (1 - p) / p) * (2.0 ** delta_true[gate])
    p_alt = np.clip(r / (r + mean_alt), 1e-9, 1 - 1e-9)
    alt_samples = rng.negative_binomial(r[None, :].repeat(N_CELLS, axis=0), p_alt[None, :].repeat(N_CELLS, axis=0))
    pvals = vectorized_wilcoxon_p(null_samples.astype(np.float64), alt_samples.astype(np.float64))
    padj = bh_correct(pvals)
    observed_shift = alt_samples.mean(axis=0) - null_samples.mean(axis=0)
    return padj, np.sign(observed_shift)


def main() -> None:
    axis = resolve_active_axis()
    gene_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    axis_len = len(axis.ensembl_ids)
    rng = np.random.default_rng(SEED)

    pb = pd.read_parquet(REPO_ROOT / "data" / "processed" / "orion" / "pseudobulk.parquet")
    hct_targets = set(pb[(pb["cell_line"] == "HCT116") & (pb["kd_quality"].isin(["pass", "fail"]))]["target_gene"])
    hek_targets = set(pb[(pb["cell_line"] == "HEK293T") & (pb["kd_quality"].isin(["pass", "fail"]))]["target_gene"])
    common = sorted(hct_targets & hek_targets)
    print(f"{len(common)} targets covered (pass/fail) in BOTH HCT116 and HEK293T")
    sample = list(rng.choice(common, size=min(N_TARGETS_SAMPLE, len(common)), replace=False))
    print(f"sampling {len(sample)} targets for this diagnostic")

    delta_hct, mean_hct, var_hct = orion_raw_delta_and_noise("HCT116", sample, axis_len, gene_pos)
    delta_hek, mean_hek, var_hek = orion_raw_delta_and_noise("HEK293T", sample, axis_len, gene_pos)

    rows = []
    for i, t in enumerate(sample):
        if t not in delta_hct or t not in delta_hek:
            continue
        gate = mean_hct >= GATE_CPM_MIN
        gi = gene_pos.get(t)
        if gi is not None:
            gate = gate.copy()
            gate[gi] = False
        if gate.sum() < 10:
            continue
        padj, real_sign = simulate_real_de(mean_hct, var_hct, delta_hct[t], gate, rng)
        gate_idx = np.flatnonzero(gate)
        d_transfer = delta_hek[t][gate_idx]
        order = np.argsort(-np.abs(d_transfer))

        row = {"target": t}
        sig_mask_full = padj < 0.05
        for k in K_GRID:
            top_k = order[:k]
            if len(top_k) == 0:
                row[f"precision@{k}"] = np.nan
                row[f"direction_match@{k}"] = np.nan
                continue
            sig_topk = sig_mask_full[top_k]
            row[f"precision@{k}"] = float(sig_topk.mean())
            if sig_topk.sum() > 0:
                match = np.sign(d_transfer[top_k][sig_topk]) == real_sign[top_k][sig_topk]
                row[f"direction_match@{k}"] = float(match.mean())
            else:
                row[f"direction_match@{k}"] = np.nan
        rows.append(row)
        if (i + 1) % 30 == 0:
            print(f"  {i+1}/{len(sample)} done")

    df = pd.DataFrame(rows)
    df.to_csv(REPO_ROOT / "reports" / "orion_cross_line_hitrate.csv", index=False)

    lines = ["# Orion HCT116 -> HEK293T transfer hit-rate (closest-case upper bound)\n"]
    lines.append(f"{len(df)} targets simulated (NB simulation using each target's own orion delta as ground "
                 "truth mean-shift + orion's own noise_model, at n=400/20k depth -- validated methodology, "
                 "not independently validated for orion specifically; see module docstring).\n")
    lines.append("| k | mean precision@k | mean direction_match@k |")
    lines.append("|---|---|---|")
    for k in K_GRID:
        lines.append(f"| {k} | {df[f'precision@{k}'].mean():.4f} | {df[f'direction_match@{k}'].mean():.4f} |")
    lines.append("")
    lines.append("Compare to orion->Jurkat/RPE-1 (real ground truth): precision 7-17%, direction_match 33-57%.\n")

    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")
    print(df[[f"precision@{k}" for k in K_GRID]].mean())


if __name__ == "__main__":
    main()
