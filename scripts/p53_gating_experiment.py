"""p53 gating experiment (2026-08-27): does explicitly modeling p53-dependent
downstream response, using orion's OWN internal HCT116(p53 WT)/HEK293T
(p53 attenuated) contrast, improve DE-family metrics on RPE-1 (p53 WT)
relative to today's default (pooled HCT116+HEK293T average, no p53
awareness)?

Design, chosen to avoid leakage: RPE-1's OWN real p53 response (measured in
context_response_profiles.md) is NEVER used to build the prediction -- only
(a) orion's internal HCT116-vs-HEK293T contrast and (b) RPE-1's cell-line
IDENTITY (p53 WT, a prior fact from context_identification.md, not a
per-gene measurement) inform the "gate ON" variant. This is a fair test of
whether p53-status-aware transfer helps, not a test that can only pass by
copying ground truth.

  gate OFF (baseline): v4-style transfer, self_log2fc + POOLED
    (HCT116+HEK293T averaged) downstream delta -- today's default.
  gate ON: identical EXCEPT for RPL*/RPS* target perturbations, the 12 p53
    target genes' downstream delta is taken from HCT116 ONLY (the p53-WT
    orion cell line) instead of the pooled average -- appropriate for a
    p53-WT recipient (RPE-1).

Both scored against RPE-1's v2 (>=200-cell) real bundle
(build_evaluation_bundle_v2.py) via the real from_baseline/from_replicate
machinery, not the --scale proxy.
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
from build_evaluation_bundle import score_against_bundle  # noqa: E402
from delta_centering_experiment import resolved_mask_for  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

# v1 (300-target stratified panel), NOT v2: v2's >=200-cell filter excludes
# 80/80 of RPE-1's RPL*/RPS* perturbations (confirmed: 0 remain), which would
# make gate ON/OFF byte-identical -- v1's stratified sampling force-included
# all 80, so it's the only panel where this comparison can show anything.
# v1's self-check absolute scale is off (see jurkat_rpe1_evaluation.md), but
# that doesn't invalidate a same-bundle relative (gate ON vs OFF) comparison.
OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle" / "RPE1" / "p53_gating"
REPORT_PATH = REPO_ROOT / "reports" / "p53_gating_experiment.md"
RPE1_REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle" / "RPE1" / "real.h5ad"
RPE1_BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle" / "RPE1" / "bundle"

P53_TARGETS = ["CDKN1A", "MDM2", "GADD45A", "SESN1", "SESN2", "ZMAT3", "BTG2",
               "PHLDA3", "TP53I3", "RRM2B", "AEN", "TNFRSF10B"]
KAPPA = 0.3
LAMBDA = 1.0
SEED = 777


def per_cell_line_p53_delta(cell_line: str, ribo_targets_ens: set[str], p53_ens: dict[str, str]) -> dict:
    """log2 CPM-ratio delta for the 12 p53 target genes, upon each RPL*/RPS*
    perturbation, in ONE orion cell line only (no averaging across lines)."""
    pb = pd.read_parquet(REPO_ROOT / "data" / "processed" / "orion" / "pseudobulk.parquet")
    sub = pb[pb["cell_line"] == cell_line]
    ntc = sub[sub["target_gene"] == "non-targeting"].iloc[0]
    ntc_counts = np.asarray(ntc.counts, dtype=np.float64)
    ntc_cpm = ntc_counts / max(ntc.total_umi, 1) * 1e6

    axis = resolve_active_axis()
    pos = {e: i for i, e in enumerate(axis.ensembl_ids)}
    rows = sub[(sub["target_gene"].isin(ribo_targets_ens)) & (sub["kd_quality"].isin(["pass", "fail"]))]
    out: dict[str, dict[str, float]] = {}
    for r in rows.itertuples(index=False):
        counts = np.asarray(r.counts, dtype=np.float64)
        mask = np.asarray(r.detected_mask, dtype=bool)
        cpm = counts / max(r.total_umi, 1) * 1e6
        vals = {}
        for g, ens in p53_ens.items():
            p = pos.get(ens)
            if p is not None and mask[p]:
                vals[g] = float(np.log2((cpm[p] + 1e-9) / (ntc_cpm[p] + 1e-9)))
        out[r.target_gene] = vals
    return out


def build_prediction(real: ad.AnnData, gate_on: bool, seed: int, hct116_p53: dict, sym2ens: dict) -> ad.AnnData:
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]

    self_log2fc, delta, z = v4.compute_signals(genes, targets)
    resolved = resolved_mask_for(genes)
    p53_ens_to_sym = {sym2ens[g]: g for g in P53_TARGETS if g in sym2ens}

    rng_master = np.random.default_rng(seed)
    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl

    for pert in targets:
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False

        combined = np.zeros((n, len(genes)))
        touched = np.zeros(len(genes), dtype=bool)
        if gi is not None:
            per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
            per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
            combined[:, gi] = per_cell_log2fc
            touched[gi] = True

        d, zg = delta[pert].copy(), z[pert]
        shrink = (zg**2) / (zg**2 + LAMBDA)
        downstream_log2fc = np.clip(d * shrink * KAPPA, *v4.DOWNSTREAM_LOG2FC_CLIP)

        if gate_on and pert in hct116_p53:
            for ens, sym in p53_ens_to_sym.items():
                pgi = gene_pos.get(ens)
                if pgi is not None and sym in hct116_p53[pert]:
                    hct_val = np.clip(hct116_p53[pert][sym] * KAPPA, *v4.DOWNSTREAM_LOG2FC_CLIP)
                    downstream_log2fc[pgi] = hct_val

        apply_mask = resolved & non_self_mask
        combined[:, apply_mask] = downstream_log2fc[apply_mask][None, :]
        touched |= apply_mask

        base_t = base[:, touched]
        lin = 2.0 ** combined[:, touched]
        weighted_lin_sum = (base_t * lin).sum(axis=1)
        base_t_sum = base_t.sum(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            m_cell = np.where(base_t_sum > 0, np.log2(weighted_lin_sum / np.maximum(base_t_sum, 1e-300)), 0.0)
        final = base.copy()
        final[:, touched] = base_t * (2.0 ** (combined[:, touched] - m_cell[:, None]))

        noisy = rng.poisson(final).astype(np.int64)
        rows.append(noisy)
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.int64)
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    sym2ens = load_symbol_to_ensembl_reference()
    ens2sym = {v: k for k, v in sym2ens.items()}
    p53_ens = {g: sym2ens[g] for g in P53_TARGETS if g in sym2ens}

    print("loading RPE-1 v2 real data (evaluation panel)...")
    real = ad.read_h5ad(RPE1_REAL_PATH)
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    ribo_targets = {t for t in targets if ens2sym.get(t, "").startswith(("RPL", "RPS"))}
    print(f"{len(targets)} targets in panel, {len(ribo_targets)} RPL/RPS")

    print("computing orion HCT116-only and HEK293T-only p53 delta for RPL/RPS perturbations...")
    hct116_p53 = per_cell_line_p53_delta("HCT116", ribo_targets, p53_ens)
    hek293t_p53 = per_cell_line_p53_delta("HEK293T", ribo_targets, p53_ens)

    lines = ["# p53 gating experiment: RPE-1, orion HCT116-only vs pooled downstream delta\n"]
    lines.append(f"kappa={KAPPA}, lambda={LAMBDA}. gate ON replaces the 12 p53-target genes' downstream delta "
                 "with orion's HCT116-only (p53 WT) value for RPL*/RPS* perturbations, appropriate for RPE-1 "
                 "(p53 WT recipient) -- RPE-1's own real p53 response is never used to build either prediction.\n")

    lines.append("## Sanity check: orion's own internal p53-dependence contrast (HCT116 vs HEK293T)\n")
    lines.append("Median log2fc across RPL*/RPS* perturbations, per p53-target gene:\n")
    lines.append("| gene | HCT116 (p53 WT) | HEK293T (p53 attenuated) |")
    lines.append("|---|---|---|")
    for g in P53_TARGETS:
        hct_vals = [v[g] for v in hct116_p53.values() if g in v]
        hek_vals = [v[g] for v in hek293t_p53.values() if g in v]
        hct_med = np.median(hct_vals) if hct_vals else float("nan")
        hek_med = np.median(hek_vals) if hek_vals else float("nan")
        lines.append(f"| {g} | {hct_med:.3f} (n={len(hct_vals)}) | {hek_med:.3f} (n={len(hek_vals)}) |")
    lines.append("")

    scored = {}
    for gate_on, label in [(False, "gate_OFF"), (True, "gate_ON")]:
        print(f"building {label} prediction...")
        pred = build_prediction(real, gate_on, SEED, hct116_p53, sym2ens)
        pred_path = OUT_DIR / f"pred_{label}.h5ad"
        pred.write_h5ad(pred_path)
        print(f"scoring {label} against RPE-1's real bundle...")
        s = score_against_bundle(label, pred_path, RPE1_REAL_PATH, RPE1_BUNDLE_DIR, OUT_DIR)
        scored[label] = s
        pred_path.unlink()

    lines.append("## Scored: gate OFF vs gate ON (from_baseline / from_replicate)\n")
    lines.append("| metric | OFF from_baseline | ON from_baseline | OFF from_replicate | ON from_replicate |")
    lines.append("|---|---|---|---|---|")
    metrics = scored["gate_OFF"]["metric"].tolist() if "metric" in scored["gate_OFF"].columns else []
    for m in metrics:
        off_row = scored["gate_OFF"][scored["gate_OFF"]["metric"] == m].iloc[0]
        on_row = scored["gate_ON"][scored["gate_ON"]["metric"] == m].iloc[0]
        lines.append(f"| {m} | {off_row.get('from_baseline')} | {on_row.get('from_baseline')} | "
                      f"{off_row.get('from_replicate')} | {on_row.get('from_replicate')} |")
    lines.append("")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"written {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
