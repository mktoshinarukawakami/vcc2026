"""Root-cause localization for the inter-perturbation correlation problem
(2026-08-28), per explicit user instruction -- priority over partial
whitening. Two verifications, both needed to decide whether the fix belongs
in the transfer signal (orion delta) or the renderer (bootstrap/render
mechanics).

## Verification 1: where does the correlation come from?

Off-diagonal pairwise cosine similarity at three stages:
  (1) raw delta (orion transfer, pre-kappa, pre-clip) -- no rendering at all
  (2) delta=0 render (bootstrap + self-KD off + z-branch off -- pure
      render-noise profile, recovered from actual rendered counts)
  (3) full render (kappa*delta applied, same renderer as the locked config)
      -- recovered profile from actual rendered counts (not the injected
      delta directly, so this also captures whatever the render step adds
      or removes)

If (1) is already ~0.6 (same order as (3)), the shared correlation is baked
into the ORION TRANSFER SIGNAL itself (delta construction), not the
renderer. If (1) is ~0.09 (real-like) but (2)/(3) are high, the renderer's
bootstrap/restore mechanics are injecting shared structure.

## Verification 2: signal-to-noise of the transfer, post-render

For the full-render condition (3): recovered_delta = log2(rendered group-mean
CPM / control group-mean CPM), gated to control_cpm>5 (CLAUDE.md's DE-testing
population). Compare recovered_delta to the INJECTED delta (the kappa*delta
actually fed into the renderer) via per-perturbation cosine similarity, and
SNR = ||injected|| / ||recovered - injected|| (signal norm over render-noise
norm), both on the gated gene subset. Answers: does the render step preserve
the injected signal, or does render noise dominate it?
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
from renderer_no_poisson import stochastic_round  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "delta_transfer_snr_check.md"
LO, HI, ALPHA_HIGH, KAPPA, CLIP = 1.0, 2.0, 0.7, 0.01, (-3.0, 3.0)
SEED = 909090


def cosine_pairwise_offdiag(M: np.ndarray) -> np.ndarray:
    norms = np.linalg.norm(M, axis=1, keepdims=True)
    norms = np.where(norms > 0, norms, 1.0)
    Mn = M / norms
    C = Mn @ Mn.T
    iu = np.triu_indices(C.shape[0], k=1)
    return C[iu]


def summarize(name: str, sims: np.ndarray) -> str:
    q = np.quantile(sims, [0.05, 0.25, 0.5, 0.75, 0.95])
    return (f"{name}: n={len(sims)}, mean={sims.mean():.4f}, median={q[2]:.4f}, "
            f"p5={q[0]:.4f}, p95={q[4]:.4f}")


def render_and_recover(real: ad.AnnData, targets: list[str], genes: list[str],
                        delta: dict, z: dict, self_log2fc: dict,
                        apply_delta: bool, apply_self: bool, apply_zbranch: bool,
                        gate: np.ndarray, seed: int, round_fn=stochastic_round):
    """Renders each perturbation and returns the recovered log2fc profile
    (gated genes only) computed FROM THE ACTUAL RENDERED COUNTS (group mean
    CPM vs control group mean CPM), same recipe as CLAUDE.md's DE convention."""
    gene_pos = {g: i for i, g in enumerate(genes)}
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    ctrl_total = ntc_X.sum(axis=1).mean()
    ctrl_mean_cpm = ntc_X.mean(axis=0) / max(ctrl_total, 1.0) * 1e6

    rng_master = np.random.default_rng(seed)
    gate_idx = np.flatnonzero(gate)
    recovered = np.zeros((len(targets), len(gate_idx)))

    for i, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False

        natural = base.astype(np.float64).copy()
        if apply_delta:
            d = np.clip(delta[pert] * KAPPA, *CLIP)
            natural[:, non_self_mask] *= 2.0 ** d[non_self_mask][None, :]

        if apply_zbranch:
            zg = z[pert]
            abs_z = np.abs(zg)
            alpha = np.where(abs_z >= HI, ALPHA_HIGH, 0.0)
            alpha[~non_self_mask] = 0.0
            group_mean = natural.mean(axis=0, keepdims=True)
            modified = alpha[None, :] * group_mean + (1.0 - alpha[None, :]) * natural
        else:
            modified = natural

        if apply_self and gi is not None:
            per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
            per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
            modified[:, gi] = base[:, gi] * (2.0 ** per_cell_log2fc)

        original_total = base.sum(axis=1)
        new_total = modified.sum(axis=1)
        restore_factor = np.where(new_total > 0, original_total / np.maximum(new_total, 1e-12), 1.0)
        modified *= restore_factor[:, None]

        final = round_fn(modified, rng)
        pert_total = final.sum(axis=1).mean()
        pert_mean_cpm = final.mean(axis=0) / max(float(pert_total), 1.0) * 1e6
        recovered[i] = np.log2((pert_mean_cpm[gate_idx] + 1e-9) / (ctrl_mean_cpm[gate_idx] + 1e-9))

    return recovered


def main() -> None:
    axis = resolve_active_axis()
    lines_report = ["# Delta transfer: correlation source + post-render SNR\n"]

    for label, real_path, de_path in [
        ("Jurkat", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad",
         REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "de.parquet"),
        ("RPE1", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "real.h5ad",
         REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "de.parquet"),
    ]:
        print(f"=== {label} ===")
        real = ad.read_h5ad(real_path)
        genes = list(real.var_names)
        gene_pos = {g: i for i, g in enumerate(genes)}
        targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
        delta, z, self_log2fc = compute_signals_ensembl(genes, targets)

        # shared control-cpm>5 gate, same convention as pert_correlation_structure.py
        ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
        ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
        ctrl_total = ntc_X.sum(axis=1).mean()
        ctrl_cpm = ntc_X.mean(axis=0) / max(ctrl_total, 1.0) * 1e6
        gate = ctrl_cpm > 5.0
        gate_idx = np.flatnonzero(gate)
        print(f"  {len(targets)} targets, {gate.sum()} genes pass ctrl_cpm>5 gate")

        # (1) raw delta, no rendering
        D_raw = np.zeros((len(targets), len(gate_idx)))
        for i, t in enumerate(targets):
            D_raw[i] = delta[t][gate_idx]
        sims_raw = cosine_pairwise_offdiag(D_raw)

        # (2) delta=0 render (pure bootstrap noise; self-KD and z-branch off too)
        rec_zero = render_and_recover(real, targets, genes, delta, z, self_log2fc,
                                       apply_delta=False, apply_self=False, apply_zbranch=False,
                                       gate=gate, seed=SEED)
        sims_zero = cosine_pairwise_offdiag(rec_zero)

        # (3) full render (locked config)
        rec_full = render_and_recover(real, targets, genes, delta, z, self_log2fc,
                                       apply_delta=True, apply_self=True, apply_zbranch=True,
                                       gate=gate, seed=SEED + 1)
        sims_full = cosine_pairwise_offdiag(rec_full)

        print(f"  {summarize('(1) raw delta', sims_raw)}")
        print(f"  {summarize('(2) delta=0 render', sims_zero)}")
        print(f"  {summarize('(3) full render', sims_full)}")

        # Verification 2: recovered vs injected cosine + SNR, full-render condition
        injected = np.zeros((len(targets), len(gate_idx)))
        for i, t in enumerate(targets):
            injected[i] = np.clip(delta[t][gate_idx] * KAPPA, *CLIP)
        per_pert_cos = []
        per_pert_snr = []
        for i in range(len(targets)):
            inj, rec = injected[i], rec_full[i]
            n_inj, n_rec = np.linalg.norm(inj), np.linalg.norm(rec)
            if n_inj > 0 and n_rec > 0:
                per_pert_cos.append(float(np.dot(inj, rec) / (n_inj * n_rec)))
            noise = rec - inj
            n_noise = np.linalg.norm(noise)
            if n_noise > 0:
                per_pert_snr.append(float(n_inj / n_noise))
        cos_arr = np.array(per_pert_cos)
        snr_arr = np.array(per_pert_snr)

        print(f"  recovered-vs-injected cosine: mean={cos_arr.mean():.4f}, median={np.median(cos_arr):.4f}")
        print(f"  SNR (||injected||/||recovered-injected||): mean={snr_arr.mean():.4f}, "
              f"median={np.median(snr_arr):.4f}")

        lines_report.append(f"## {label} ({len(targets)} targets, {gate.sum()} genes)\n")
        lines_report.append("### Verification 1: correlation source\n")
        lines_report.append(f"- {summarize('(1) raw delta (pre-kappa, pre-render)', sims_raw)}")
        lines_report.append(f"- {summarize('(2) delta=0 render (bootstrap noise only)', sims_zero)}")
        lines_report.append(f"- {summarize('(3) full render (locked config)', sims_full)}")
        lines_report.append(f"- real data reference (from pert_correlation_structure.md): mean~0.09\n")
        lines_report.append("### Verification 2: post-render signal-to-noise\n")
        lines_report.append(f"- recovered-vs-injected cosine: mean={cos_arr.mean():.4f}, "
                            f"median={np.median(cos_arr):.4f}, n={len(cos_arr)}")
        lines_report.append(f"- SNR ||injected||/||recovered-injected||: mean={snr_arr.mean():.4f}, "
                            f"median={np.median(snr_arr):.4f}, n={len(snr_arr)}\n")

    text = "\n".join(lines_report)
    REPORT_PATH.write_text(text)
    print(f"\nwritten {REPORT_PATH}")


if __name__ == "__main__":
    main()
