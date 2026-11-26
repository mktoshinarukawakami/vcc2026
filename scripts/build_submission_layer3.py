"""Final submission (2026-08-27): Slot A = Layer 3 OFF (current production
renderer, unchanged from v4-k015's design, kappa=0.3/lambda=1.0 -- baseline
to see whether the renderer rebuild moved NMAE from 1.398 at all). Slot B =
Layer 3 ON, stage 1, S_p=5 (delta + variance compression ONLY within the
top-5-by-raw-|delta| genes; non-S_p genes are the real bootstrapped control
cells AS-IS, no extra Poisson layer -- the double-noise bug fixed and
validated in layer3_mechanism_check.py / layer3_slots_ab.py's Jurkat harness,
where this exact design took raw NMAE from 1.371 (OFF) to 1.053).

genes/perts here are SYMBOLS (VCC2026's own gene_names.csv / pert_counts.csv),
matching build_vcc_submission_v4.compute_signals' own expected input --
unlike the Jurkat/RPE-1 harness work, no Ensembl-native workaround is needed
for the real 300-target panel.
"""

from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from delta_centering_experiment import resolved_mask_for  # noqa: E402

CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"
OUT_ROOT = REPO_ROOT / "data" / "interim" / "vcc_submission_layer3"
CELLS_PER_PERT = 400
KAPPA = 0.3
LAMBDA = 1.0
SIGMA = 0.1
N_PRED_FIXED = 5


def build_slot_a_off(genes, perts, contexts_data, self_log2fc, delta, z, resolved, seed) -> ad.AnnData:
    rng_master = np.random.default_rng(seed)
    gene_pos = {g: i for i, g in enumerate(genes)}
    context_pieces, context_labels, target_labels = [], [], []

    for ctx, ctrl_X in contexts_data.items():
        n_ctrl = ctrl_X.shape[0]
        for pert in perts:
            rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
            idx = rng.integers(0, n_ctrl, size=CELLS_PER_PERT)
            base = ctrl_X[idx].toarray().astype(np.float64)
            gi = gene_pos.get(pert)
            non_self_mask = np.ones(len(genes), dtype=bool)
            if gi is not None:
                non_self_mask[gi] = False

            d, zg = delta[pert], z[pert]
            shrink = (zg**2) / (zg**2 + LAMBDA)
            downstream_log2fc = np.clip(d * shrink * KAPPA, *v4.DOWNSTREAM_LOG2FC_CLIP)
            apply_mask = resolved & non_self_mask

            modified = base.copy()
            modified[:, apply_mask] *= 2.0 ** downstream_log2fc[apply_mask][None, :]
            final = rng.poisson(modified).astype(np.float64)

            if gi is not None:
                per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=CELLS_PER_PERT)
                per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
                final[:, gi] = np.maximum(np.round(base[:, gi] * (2.0 ** per_cell_log2fc)), 0.0)

            context_pieces.append(sp.csr_matrix(final.astype(np.int64)))
            context_labels += [ctx] * CELLS_PER_PERT
            target_labels += [pert] * CELLS_PER_PERT
        print(f"[slotA] context {ctx} done")

    X = sp.vstack(context_pieces).tocsr()
    obs = pd.DataFrame({"target_gene": target_labels, "context": context_labels})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def build_slot_b_on(genes, perts, contexts_data, self_log2fc, delta, z, resolved, seed) -> ad.AnnData:
    rng_master = np.random.default_rng(seed)
    gene_pos = {g: i for i, g in enumerate(genes)}
    context_pieces, context_labels, target_labels = [], [], []
    n_called_log = []

    for ctx, ctrl_X in contexts_data.items():
        n_ctrl = ctrl_X.shape[0]
        for pert in perts:
            rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
            idx = rng.integers(0, n_ctrl, size=CELLS_PER_PERT)
            base = ctrl_X[idx].toarray().astype(np.float64)
            gi = gene_pos.get(pert)
            non_self_mask = np.ones(len(genes), dtype=bool)
            if gi is not None:
                non_self_mask[gi] = False

            d, zg = delta[pert], z[pert]
            shrink = (zg**2) / (zg**2 + LAMBDA)
            downstream_log2fc = np.clip(d * shrink * KAPPA, *v4.DOWNSTREAM_LOG2FC_CLIP)
            apply_mask = resolved & non_self_mask

            final = base.copy()  # non-S_p: real bootstrap AS-IS, no extra Poisson
            candidate_idx = np.flatnonzero(apply_mask)
            order = candidate_idx[np.argsort(-np.abs(d[candidate_idx]))]  # ranked by RAW delta
            n_pred = min(N_PRED_FIXED, len(order))
            n_called_log.append(n_pred)
            if n_pred > 0:
                s_p = order[:n_pred]
                shifted = base[:, s_p] * (2.0 ** downstream_log2fc[s_p][None, :])
                mean_shifted = shifted.mean(axis=0, keepdims=True)
                compressed = mean_shifted + SIGMA * (shifted - mean_shifted)
                final[:, s_p] = np.maximum(np.round(compressed), 0.0)

            if gi is not None:
                per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=CELLS_PER_PERT)
                per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
                final[:, gi] = np.maximum(np.round(base[:, gi] * (2.0 ** per_cell_log2fc)), 0.0)

            context_pieces.append(sp.csr_matrix(final.astype(np.int64)))
            context_labels += [ctx] * CELLS_PER_PERT
            target_labels += [pert] * CELLS_PER_PERT
        print(f"[slotB] context {ctx} done")

    print(f"[slotB] n_called: mean={np.mean(n_called_log):.2f}, median={np.median(n_called_log):.0f}")
    X = sp.vstack(context_pieces).tocsr()
    obs = pd.DataFrame({"target_gene": target_labels, "context": context_labels})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def validate_submission(pred: ad.AnnData, genes: list[str], perts: list[str]) -> list[str]:
    problems = []
    if list(pred.var_names) != genes:
        problems.append("var_names do not match gene_names.csv order exactly")
    if "non-targeting" in set(pred.obs["target_gene"]):
        problems.append("found non-targeting rows -- must not be present")
    for ctx in ["A", "B", "C"]:
        sub = pred.obs[pred.obs["context"] == ctx]
        counts = sub["target_gene"].value_counts()
        if set(counts.index) != set(perts):
            problems.append(f"context {ctx}: target set does not match the 300 official perts exactly")
        if not (counts == CELLS_PER_PERT).all():
            bad = counts[counts != CELLS_PER_PERT]
            problems.append(f"context {ctx}: {len(bad)} perturbations do not have exactly {CELLS_PER_PERT} cells")
    X = pred.X
    if X.min() < 0:
        problems.append("negative values present")
    if not np.allclose(X.data, np.round(X.data)):
        problems.append("non-integer values present")
    if not sp.issparse(X):
        problems.append("X is not sparse")
    return problems


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    print(f"{len(genes)} genes, {len(perts)} official targets")

    print("computing orion transfer signals (self_log2fc, delta, z)...")
    self_log2fc, delta, z = v4.compute_signals(genes, perts)
    resolved = resolved_mask_for(genes)
    print(f"resolved: {resolved.sum()}/{len(genes)} genes")

    print("loading real context control cells...")
    contexts_data = {}
    for ctx in ["A", "B", "C"]:
        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(a.var_names) == genes
        contexts_data[ctx] = a.X.tocsr()
        print(f"  context {ctx}: {a.shape}")

    OUT_ROOT.mkdir(parents=True, exist_ok=True)

    print("\n=== Slot A: Layer 3 OFF (production baseline) ===")
    pred_a = build_slot_a_off(genes, perts, contexts_data, self_log2fc, delta, z, resolved, seed=1001)
    problems_a = validate_submission(pred_a, genes, perts)
    print(f"Slot A validation: {'OK' if not problems_a else problems_a}")
    print(pred_a)
    out_a = OUT_ROOT / "slotA_off"
    out_a.mkdir(exist_ok=True)
    pred_a.write_h5ad(out_a / "prediction_slotA_off.h5ad")
    print(f"written {out_a / 'prediction_slotA_off.h5ad'}")

    print("\n=== Slot B: Layer 3 ON, S_p=5 ===")
    pred_b = build_slot_b_on(genes, perts, contexts_data, self_log2fc, delta, z, resolved, seed=2002)
    problems_b = validate_submission(pred_b, genes, perts)
    print(f"Slot B validation: {'OK' if not problems_b else problems_b}")
    print(pred_b)
    out_b = OUT_ROOT / "slotB_layer3_sp5"
    out_b.mkdir(exist_ok=True)
    pred_b.write_h5ad(out_b / "prediction_slotB_layer3_sp5.h5ad")
    print(f"written {out_b / 'prediction_slotB_layer3_sp5.h5ad'}")

    if problems_a or problems_b:
        print("\n*** VALIDATION PROBLEMS FOUND -- DO NOT PACKAGE/SUBMIT UNTIL FIXED ***")
        print("Slot A:", problems_a)
        print("Slot B:", problems_b)
    else:
        print("\nBoth slots passed format validation.")


if __name__ == "__main__":
    main()
