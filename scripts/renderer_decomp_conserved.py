"""Decomposition + conserved-alpha renderer (2026-08-28), per user
instruction referencing an external memo's reconstructed top-scorer (PDS
~0.82) design: refs={K562(replogle)+HCT116+HEK293T}, decomposition with
template_weight=0, conserved_alpha=1.30, shrinkage=1.0 (no damping),
denoiser off. Gram whitening REMOVED for this experiment (template removal
targets the same "common structure across perturbations" problem, user
wants them tested separately, not stacked).

Pipeline (per target t, gene g):
  1. THREE sources: orion HCT116, orion HEK293T, replogle K562 -- each a raw
     log2FC delta vs its own control, on the recipient's local gene axis.
  2. combined[t,g] = mean of whichever sources have data for (t,g) (same
     pooling convention as compute_signals_ensembl).
  3. DECOMPOSITION: template[g] = mean over ALL targets t in the panel of
     combined[t,g] (the common/nonspecific component). specific[t,g] =
     combined[t,g] - template[g]. reconstructed[t,g] = template_weight *
     template[g] + specific[t,g] -- template_weight=0 removes the shared
     component entirely, keeping each target's own deviation only.
  4. CONSERVED SCORE (from the ORIGINAL per-source signs, independent of
     decomposition): n_agree/n_speak where n_speak = sources with nonzero
     delta for (t,g), n_agree = the majority sign's count. Continuous power
     weight: weighted[t,g] = reconstructed[t,g] * conserved_score[t,g]**ALPHA
     -- NOT a step/tier function; low-conservation entries are smoothly
     suppressed harder as ALPHA increases (score<1 -> score**alpha < score
     for alpha>1), high-conservation entries (score=1) are untouched.
  5. SHRINKAGE (kappa-equivalent): final = clip(weighted * SHRINKAGE, CLIP).

z-branch alpha-compression (|z|>=2, unchanged from prior work, using
orion's own SE-based z) is KEPT for the significance/variance axis --
orthogonal to this experiment, which only changes the injected magnitude.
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
from renderer_no_poisson import stochastic_round  # noqa: E402
from source_delta import load_source_delta  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

LINE = sys.argv[1] if len(sys.argv) > 1 else "Jurkat"
COND = sys.argv[2] if len(sys.argv) > 2 else "shrink0.01"  # shrinkX.XX[_alphaoff]
SEEDS = [int(s) for s in sys.argv[3].split(",")] if len(sys.argv) > 3 else [11, 22, 33]

TEMPLATE_WEIGHT = 0.0
CONSERVED_ALPHA = 1.0 if COND.endswith("_alphaoff") else 1.30
SHRINKAGE = float(COND.replace("_alphaoff", "").replace("shrink", ""))
Z_ALPHA_THRESH = 2.0
ALPHA_HIGH = 0.7
CLIP = (-3.0, 3.0)

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / f"decomp_{COND}"
REPORT_PATH = REPO_ROOT / "reports" / f"renderer_decomp_{LINE}_{COND}.md"
REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
SCORE_METRICS = ["de_wilcoxon_lfc_nmae", "expr_mse_unbiased_capped_norm",
                  "de_wilcoxon_direction_fidelity_yield_raw", "de_wilcoxon_direction_reach_raw",
                  "de_wilcoxon_sig_jaccard", "pds_cosine", "avg_score"]


def build_three_source_deltas(targets: list[str], local_genes: list[str], axis_pos: dict):
    """Returns {source_name: {target: delta_on_local_axis}} for the 3 sources."""
    local_to_axis = np.array([axis_pos.get(g, -1) for g in local_genes])
    valid = local_to_axis >= 0

    def remap(delta_full: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
        out = {}
        for t in targets:
            arr = delta_full.get(t)
            if arr is None:
                continue
            local_arr = np.zeros(len(local_genes))
            local_arr[valid] = arr[local_to_axis[valid]]
            out[t] = local_arr
        return out

    hct116 = remap(load_source_delta("orion", "HCT116", "none"))
    hek293t = remap(load_source_delta("orion", "HEK293T", "none"))
    k562 = remap(load_source_delta("replogle", "K562", "none"))
    return {"HCT116": hct116, "HEK293T": hek293t, "K562": k562}


def combine_and_decompose(targets: list[str], sources: dict, n_genes: int):
    combined = np.zeros((len(targets), n_genes))
    conserved_score = np.zeros((len(targets), n_genes))
    for i, t in enumerate(targets):
        vecs = [sources[s][t] for s in sources if t in sources[s]]
        if not vecs:
            continue
        stacked = np.stack(vecs, axis=0)  # (n_speaking_sources_for_this_target, n_genes)
        combined[i] = stacked.mean(axis=0)
        signs = np.sign(stacked)  # (n_src, n_genes)
        n_speak = (signs != 0).sum(axis=0)
        n_pos = (signs == 1).sum(axis=0)
        n_neg = (signs == -1).sum(axis=0)
        n_agree = np.maximum(n_pos, n_neg)
        with np.errstate(divide="ignore", invalid="ignore"):
            cs = np.where(n_speak > 0, n_agree / np.maximum(n_speak, 1), 0.0)
        conserved_score[i] = cs

    template = combined.mean(axis=0)  # (n_genes,) -- common component across the panel
    specific = combined - template[None, :]
    reconstructed = TEMPLATE_WEIGHT * template[None, :] + specific
    weighted = reconstructed * (conserved_score ** CONSERVED_ALPHA)
    final = np.clip(weighted * SHRINKAGE, *CLIP)
    return final  # (n_targets, n_genes)


def build_prediction(real: ad.AnnData, targets: list[str], genes: list[str], gene_pos: dict,
                      D: np.ndarray, z: dict, self_log2fc: dict, seed: int) -> ad.AnnData:
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]

    rng_master = np.random.default_rng(seed)
    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl

    for i, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False

        downstream = D[i]
        natural = base.astype(np.float64).copy()
        natural[:, non_self_mask] *= 2.0 ** downstream[non_self_mask][None, :]

        alpha_mask = (np.abs(z[pert]) >= Z_ALPHA_THRESH) & non_self_mask
        alpha = np.where(alpha_mask, ALPHA_HIGH, 0.0)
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

        final = stochastic_round(modified, rng)
        rows.append(final)
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.int64)
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    real = ad.read_h5ad(REAL_PATH)
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    _, z, self_log2fc = compute_signals_ensembl(genes, targets)  # z + self_log2fc unchanged (orion-based)

    print(f"[{LINE}/{COND}] TEMPLATE_WEIGHT={TEMPLATE_WEIGHT} CONSERVED_ALPHA={CONSERVED_ALPHA} "
          f"SHRINKAGE={SHRINKAGE}")
    print("  building 3-source deltas (HCT116, HEK293T, K562-replogle)...")
    sources = build_three_source_deltas(targets, genes, axis_pos)
    for s, d in sources.items():
        print(f"    {s}: {len(d)}/{len(targets)} targets covered")
    D = combine_and_decompose(targets, sources, len(genes))

    rows = []
    for seed in SEEDS:
        pred = build_prediction(real, targets, genes, gene_pos, D, z, self_log2fc, seed)
        pred_path = OUT_DIR / f"pred_s{seed}.h5ad"
        pred.write_h5ad(pred_path)
        scored = score_against_bundle(f"s{seed}", pred_path, REAL_PATH, BUNDLE_DIR, OUT_DIR)
        pred_path.unlink()
        row = {"seed": seed}
        for m in SCORE_METRICS:
            sub = scored[scored["metric"] == m]
            if len(sub):
                row[m] = float(sub["from_replicate"].iloc[0])
        rows.append(row)
        print(f"  seed={seed} avg={row.get('avg_score'):.4f} pds={row.get('pds_cosine'):.4f} "
              f"nmae={row.get('de_wilcoxon_lfc_nmae'):.4f} fid={row.get('de_wilcoxon_direction_fidelity_yield_raw'):.4f}")

    df = pd.DataFrame(rows)
    df.to_csv(REPO_ROOT / "reports" / f"renderer_decomp_{LINE}_{COND}.csv", index=False)
    lines = [f"# Decomposition + conserved-alpha: {LINE} / {COND} "
             f"(template_weight={TEMPLATE_WEIGHT}, conserved_alpha={CONSERVED_ALPHA}, shrinkage={SHRINKAGE})\n",
             df.to_string(index=False), ""]
    lines.append("| metric | mean | std |")
    lines.append("|---|---|---|")
    for m in SCORE_METRICS:
        lines.append(f"| {m} | {df[m].mean():.4f} | {df[m].std():.4f} |")
    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")


if __name__ == "__main__":
    main()
