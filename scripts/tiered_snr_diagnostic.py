"""Fast (no cell-eval2) diagnostics for the tiered-kappa design (2026-08-28):
per-tier gene counts, SNR overall/by-CPM-band, and the critical |z|>3-tier-
alone SNR (user: "この層でSNRが1.0を超えればPDSが動くはず"). Uses
group_alloc_round (the production-candidate combo) and TOP_KAPPA=0.30.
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
from group_alloc_round import group_alloc_round  # noqa: E402
from renderer_tiered_kappa import TIERS, ALPHA_HIGH, tiered_downstream_and_mask  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402

TIER_LABELS = [">3 (kappa=0.30)", "2-3 (kappa=0.15)", "1-2 (kappa=0.05)", "<1 (copy)"]
CPM_BANDS = [(0, 10), (10, 50), (50, 200), (200, 1000), (1000, np.inf)]
CPM_LABELS = ["<10", "10-50", "50-200", "200-1000", ">1000"]
SEED = 424242


def render_tiered_and_recover(real, targets, genes, delta, z, self_log2fc, seed):
    gene_pos = {g: i for i, g in enumerate(genes)}
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    ctrl_total = ntc_X.sum(axis=1).mean()
    ctrl_cpm = ntc_X.mean(axis=0) / max(ctrl_total, 1.0) * 1e6

    rng_master = np.random.default_rng(seed)
    injected = np.zeros((len(targets), len(genes)))
    recovered = np.zeros((len(targets), len(genes)))
    top_masks = np.zeros((len(targets), len(genes)), dtype=bool)

    for i, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False

        downstream, apply_mask, top_mask = tiered_downstream_and_mask(delta[pert], z[pert])
        apply_mask &= non_self_mask
        top_mask &= non_self_mask
        top_masks[i] = top_mask
        injected[i] = np.where(apply_mask, downstream, 0.0)

        natural = base.astype(np.float64).copy()
        natural[:, apply_mask] *= 2.0 ** downstream[apply_mask][None, :]

        alpha = np.where(top_mask, ALPHA_HIGH, 0.0)
        group_mean = natural.mean(axis=0, keepdims=True)
        modified = alpha[None, :] * group_mean + (1.0 - alpha[None, :]) * natural

        if gi is not None:
            per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
            per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
            modified[:, gi] = base[:, gi] * (2.0 ** per_cell_log2fc)

        original_total = base.sum(axis=1)
        new_total = modified.sum(axis=1)
        restore_factor = np.where(new_total > 0, original_total / np.maximum(new_total, 1e-12), 1.0)
        modified *= restore_factor[:, None]

        final = group_alloc_round(modified, rng)
        pert_total = final.sum(axis=1).mean()
        pert_cpm = final.mean(axis=0) / max(float(pert_total), 1.0) * 1e6
        recovered[i] = np.log2((pert_cpm + 1e-9) / (ctrl_cpm + 1e-9))

    return injected, recovered, top_masks, ctrl_cpm


def snr_and_cos(injected_sub, recovered_sub):
    snrs, coss = [], []
    for i in range(injected_sub.shape[0]):
        inj, rec = injected_sub[i], recovered_sub[i]
        n_inj, n_rec = np.linalg.norm(inj), np.linalg.norm(rec)
        noise = rec - inj
        n_noise = np.linalg.norm(noise)
        if n_noise > 0:
            snrs.append(n_inj / n_noise)
        if n_inj > 0 and n_rec > 0:
            coss.append(float(np.dot(inj, rec) / (n_inj * n_rec)))
    return np.array(snrs), np.array(coss)


def main() -> None:
    lines_report = ["# Tiered-kappa diagnostics: gene counts, SNR overall/by-band, |z|>3-tier SNR\n"]
    lines_report.append(f"TOP_KAPPA=0.30, group_alloc_round, tiers={TIERS}\n")

    for label, real_path in [
        ("Jurkat", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad"),
        ("RPE1", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "real.h5ad"),
    ]:
        print(f"=== {label} ===")
        real = ad.read_h5ad(real_path)
        genes = list(real.var_names)
        targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
        delta, z, self_log2fc = compute_signals_ensembl(genes, targets)

        # gene counts per tier (per perturbation, averaged)
        tier_counts = {lbl: [] for lbl in TIER_LABELS}
        for t in targets:
            abs_z = np.abs(z[t])
            for (lo, hi, kappa), lbl in zip(TIERS, TIER_LABELS):
                tier_counts[lbl].append(int(((abs_z >= lo) & (abs_z < hi)).sum()))
        print("  mean genes/perturbation per tier:")
        lines_report.append(f"## {label}\n")
        lines_report.append("### Gene counts per |z| tier (mean per perturbation)\n")
        lines_report.append("| tier | mean n_genes | of 18,533 |")
        lines_report.append("|---|---|---|")
        for lbl in TIER_LABELS:
            m = np.mean(tier_counts[lbl])
            print(f"    {lbl}: {m:.1f}")
            lines_report.append(f"| {lbl} | {m:.1f} | {100*m/len(genes):.2f}% |")
        lines_report.append("")

        print("  rendering tiered+group_alloc for SNR...")
        injected, recovered, top_masks, ctrl_cpm = render_tiered_and_recover(
            real, targets, genes, delta, z, self_log2fc, seed=SEED)

        # overall SNR (all genes)
        snrs_all, coss_all = snr_and_cos(injected, recovered)
        print(f"  OVERALL: SNR mean={snrs_all.mean():.4f} median={np.median(snrs_all):.4f}, "
             f"cos mean={coss_all.mean():.4f}")
        lines_report.append("### Overall SNR (all genes, post-tiering)\n")
        lines_report.append(f"- SNR mean={snrs_all.mean():.4f}, median={np.median(snrs_all):.4f}")
        lines_report.append(f"- recovered-vs-injected cosine mean={coss_all.mean():.4f}\n")

        # SNR by CPM band
        lines_report.append("### SNR by control-CPM band (post-tiering)\n")
        lines_report.append("| CPM band | n_genes | SNR mean | SNR median | cosine mean |")
        lines_report.append("|---|---|---|---|---|")
        for (lo, hi), blabel in zip(CPM_BANDS, CPM_LABELS):
            band_idx = np.flatnonzero((ctrl_cpm >= lo) & (ctrl_cpm < hi))
            if len(band_idx) == 0:
                continue
            snrs, coss = snr_and_cos(injected[:, band_idx], recovered[:, band_idx])
            print(f"    CPM {blabel}: n={len(band_idx)}, SNR mean={snrs.mean():.4f}")
            lines_report.append(f"| {blabel} | {len(band_idx)} | {snrs.mean():.4f} | "
                                f"{np.median(snrs):.4f} | {coss.mean():.4f} |")
        lines_report.append("")

        # CRITICAL: |z|>3 tier alone
        snrs_top_list, coss_top_list = [], []
        for i in range(len(targets)):
            idx = np.flatnonzero(top_masks[i])
            if len(idx) == 0:
                continue
            inj, rec = injected[i, idx], recovered[i, idx]
            n_inj, n_rec = np.linalg.norm(inj), np.linalg.norm(rec)
            noise = rec - inj
            n_noise = np.linalg.norm(noise)
            if n_noise > 0:
                snrs_top_list.append(n_inj / n_noise)
            if n_inj > 0 and n_rec > 0:
                coss_top_list.append(float(np.dot(inj, rec) / (n_inj * n_rec)))
        snrs_top, coss_top = np.array(snrs_top_list), np.array(coss_top_list)
        print(f"  |z|>3 TIER ALONE: SNR mean={snrs_top.mean():.4f} median={np.median(snrs_top):.4f}, "
             f"cos mean={coss_top.mean():.4f} (n_perturbations={len(snrs_top)})")
        lines_report.append("### CRITICAL: |z|>3 tier alone SNR\n")
        lines_report.append(f"- SNR mean={snrs_top.mean():.4f}, median={np.median(snrs_top):.4f} "
                            f"(n_perturbations_with_this_tier={len(snrs_top)})")
        lines_report.append(f"- recovered-vs-injected cosine mean={coss_top.mean():.4f}")
        lines_report.append(f"- **{'EXCEEDS' if snrs_top.mean() > 1.0 else 'does NOT exceed'} SNR=1.0**\n")

    text = "\n".join(lines_report)
    (REPO_ROOT / "reports" / "tiered_snr_diagnostic.md").write_text(text)
    print(f"\nwritten reports/tiered_snr_diagnostic.md")
    print(text)


if __name__ == "__main__":
    main()
