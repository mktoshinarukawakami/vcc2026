"""VCC2026 leaderboard submission v4 (2026-08-26) -- corrected design after
verifying pds_cosine's target-gene exclusion in cell_eval2 source
(distances.py::panel_reduced, exclusion_scope="panel" is the v2 default).

Design (agreed after reviewing v1/v2/v3's real leaderboard results):
1. Target gene itself: orion's measured self_log2fc (real signal, NOT scaled by
   kappa -- confirmed to contribute ~zero to pds_cosine either way, since the
   panel excludes it from scoring, but it's free and biologically correct to
   include for whatever other metrics DO look at on-target accuracy), varied
   per cell (real CRISPRi has heterogeneous per-cell knockdown efficiency --
   v1/v2/v3 all used a single deterministic factor per target, producing an
   unnaturally uniform population).
2. The other 18,532 genes: CPM-gated orion delta (the one signal that actually
   moved pds_cosine in local testing, 0.246 vs self_only's compositional-
   artifact 0.113), z-shrunk (z_g^2/(z_g^2+lambda)) and scaled by kappa. Two
   submissions, same delta vector, kappa in {0.15, 0.40} -- if pds_cosine
   matches between them, the compositional-correction implementation (point 3)
   is right and kappa is a pure MSE/NMAE tuning knob; if it doesn't, there's
   still a bug to find.
3. After applying both deltas, RESTORE each cell's total UMI count to what it
   was before modification -- removes the compositional confound where
   shrinking the total (from suppressing genes) mechanically inflates every
   OTHER gene's normalized value under cell-eval2's group_total_count-based
   comparator. This is the fix for both v2's anomalous PDS drop and the
   kappa-sweep's PDS non-invariance (both traced to total not being restored).
4. No blanket per-cell log-normal jitter on every gene (v1/v2/v3 all had one,
   sigma=0.15) -- flagged as inflating variance in a way that doesn't match
   real single-cell noise structure and can interfere with the DE call itself.
   Poisson resampling on the delta-modified, total-restored mean vector is the
   only noise source now, which is what real scRNA-seq counts look like.
"""

from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"
CELLS_PER_PERT = 400
SELF_LOG2FC_CLIP = (-5.0, 2.0)
SELF_PER_CELL_SD = 0.3  # per-cell noise around the target's own measured log2fc
DOWNSTREAM_LOG2FC_CLIP = (-3.0, 3.0)
CPM_MIN = 5.0
LAMBDA = 1.0  # z-shrinkage strength for the downstream (non-target) delta vector


def compute_signals(genes: list[str], perts: list[str]):
    """Returns (self_log2fc: {pert: float}, delta: {pert: np.ndarray}, z: {pert: np.ndarray})
    all keyed by the official target_gene symbol, delta/z aligned to `genes` order
    with the pert's OWN gene position zeroed out (handled separately, not via
    the shrunk multi-gene signal -- avoids double-applying an effect there).
    """
    pb = pd.read_parquet(REPO_ROOT / "data" / "processed" / "orion" / "pseudobulk.parquet")
    axis = resolve_active_axis()
    gene_pos_axis = {g: i for i, g in enumerate(axis.ensembl_ids)}
    sym2ens = load_symbol_to_ensembl_reference()

    panel_to_orion = np.full(len(genes), -1, dtype=np.int64)
    for i, g in enumerate(genes):
        ens = sym2ens.get(g)
        if ens is not None and ens in gene_pos_axis:
            panel_to_orion[i] = gene_pos_axis[ens]
    resolved_mask = panel_to_orion >= 0
    resolved_idx = panel_to_orion[resolved_mask]

    ntc_rows = {(r.cell_line, r.context): r for r in pb[pb["target_gene"] == "non-targeting"].itertuples(index=False)}

    self_log2fc: dict[str, float] = {}
    delta: dict[str, np.ndarray] = {}
    z: dict[str, np.ndarray] = {}
    gene_pos = {g: i for i, g in enumerate(genes)}

    n_no_orion = 0
    for pert in perts:
        ens = sym2ens.get(pert)
        rows = pb[(pb["target_gene"] == ens) & (pb["kd_quality"].isin(["pass", "fail"]))] if ens else pb.iloc[0:0]
        if rows.empty:
            n_no_orion += 1
            self_log2fc[pert] = float(np.mean(list(self_log2fc.values()))) if self_log2fc else -1.0  # fallback: cohort mean, or a conservative default
            delta[pert] = np.zeros(len(genes))
            z[pert] = np.zeros(len(genes))
            continue

        per_delta, per_z, per_self = [], [], []
        for r in rows.itertuples(index=False):
            ntc = ntc_rows.get((r.cell_line, r.context))
            if ntc is None:
                continue
            counts_t = np.asarray(r.counts, dtype=np.float64)
            counts_c = np.asarray(ntc.counts, dtype=np.float64)
            n_pert, n_ctrl = r.n_cells, ntc.n_cells

            cpm_t = counts_t / max(r.total_umi, 1) * 1e6
            cpm_c = counts_c / max(ntc.total_umi, 1) * 1e6
            d = np.log2((cpm_t + 1e-9) / (cpm_c + 1e-9))

            mu_g = counts_c / n_ctrl
            with np.errstate(divide="ignore", invalid="ignore"):
                se = np.sqrt(1.0 / (n_pert * mu_g) + 1.0 / (n_ctrl * mu_g))
            zg = np.where(mu_g > 0, d / se, 0.0)

            per_delta.append(d[resolved_idx])
            per_z.append(zg[resolved_idx])
            per_self.append(float(np.clip(r.self_log2fc, *SELF_LOG2FC_CLIP)))

        d_out = np.zeros(len(genes))
        z_out = np.zeros(len(genes))
        d_out[resolved_mask] = np.mean(per_delta, axis=0)
        z_out[resolved_mask] = np.mean(per_z, axis=0)

        gi = gene_pos.get(pert)
        if gi is not None:
            d_out[gi] = 0.0  # own gene handled separately (self_log2fc), not via the shrunk downstream signal
            z_out[gi] = 0.0

        delta[pert] = d_out
        z[pert] = z_out
        self_log2fc[pert] = float(np.mean(per_self))

    print(f"{n_no_orion}/{len(perts)} targets had no orion pseudobulk row (used cohort-mean self_log2fc, zero downstream delta)")
    return self_log2fc, delta, z


def build_prediction(kappa: float, seed: int, self_log2fc, delta, z, genes, perts) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    gene_pos = {g: i for i, g in enumerate(genes)}

    context_pieces = []
    context_labels: list[str] = []
    target_labels: list[str] = []

    for ctx in ["A", "B", "C"]:
        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(a.var_names) == genes
        ctrl_X = a.X.tocsr()
        n_ctrl = ctrl_X.shape[0]

        for pert in perts:
            idx = rng.integers(0, n_ctrl, size=CELLS_PER_PERT)
            base = ctrl_X[idx].toarray().astype(np.float64)  # (n_cells, n_genes), NO jitter (point 4)
            original_total = base.sum(axis=1)

            modified = base.copy()

            gi = gene_pos.get(pert)
            if gi is not None:
                per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, SELF_PER_CELL_SD, size=CELLS_PER_PERT)
                per_cell_log2fc = np.clip(per_cell_log2fc, *SELF_LOG2FC_CLIP)
                modified[:, gi] *= 2.0**per_cell_log2fc

            d, zg = delta[pert], z[pert]
            shrink = (zg**2) / (zg**2 + LAMBDA)
            downstream_log2fc = np.clip(d * shrink * kappa, *DOWNSTREAM_LOG2FC_CLIP)
            modified *= 2.0**downstream_log2fc[None, :]

            new_total = modified.sum(axis=1)
            with np.errstate(divide="ignore", invalid="ignore"):
                restore_factor = np.where(new_total > 0, original_total / new_total, 1.0)
            modified *= restore_factor[:, None]

            noisy = rng.poisson(modified).astype(np.int64)
            context_pieces.append(sp.csr_matrix(noisy))
            context_labels += [ctx] * CELLS_PER_PERT
            target_labels += [pert] * CELLS_PER_PERT

        print(f"[kappa={kappa}] context {ctx} done, n_ctrl={n_ctrl}")

    X = sp.vstack(context_pieces).tocsr()
    obs = pd.DataFrame({"target_gene": target_labels, "context": context_labels})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    print(f"{len(genes)} genes, {len(perts)} official targets")

    self_log2fc, delta, z = compute_signals(genes, perts)

    for kappa, seed, tag in [(0.15, 201, "k015"), (0.40, 202, "k040")]:
        out_dir = REPO_ROOT / "data" / "interim" / f"vcc_submission_v4_{tag}"
        out_dir.mkdir(parents=True, exist_ok=True)
        pred = build_prediction(kappa, seed, self_log2fc, delta, z, genes, perts)
        print(pred)
        print(f"[kappa={kappa}] max counts/cell:", np.asarray(pred.X.sum(axis=1)).max(), "nnz:", pred.X.nnz)
        out_path = out_dir / f"prediction_v4_{tag}.h5ad"
        pred.write_h5ad(out_path)
        print(f"written {out_path}")


if __name__ == "__main__":
    main()
