"""VCC2026 submission v6 (2026-08-28) -- locked config after harness
verification (reports/renderer_no_poisson.md, renderer_z_branching.md,
renderer_z_branching_v2.md; seed variance pending in parallel,
reports/seed_variance_{Jurkat,RPE1}.md):

  1. Bootstrap 400 cells per (context, perturbation) WITHOUT replacement from
     that context's real control pool (real sampling variance already
     present; no-replacement avoids trivial duplicate cells WITHIN one
     perturbation's own 400 -- reuse ACROSS different perturbations within a
     context is unavoidable: only ~18,400 real control cells exist per
     context but 300*400=120,000 draws are needed, flagged explicitly in the
     validation report below, not silently claimed fixed).
  2. Apply kappa*raw_delta (UNSHRUNK -- no z^2/(z^2+lambda) magnitude shrink)
     to the 18,532 non-target genes, kappa=0.01.
  3. z-confidence variance branch: |z|>=hi(2.0) blends each cell's value
     toward the deterministic per-perturbation mean at ALPHA_HIGH=0.7
     (compressed variance -> reliably significant); below that, natural
     bootstrap variance (direction preserved, not forced significant).
  4. Target gene itself: orion's measured self_log2fc, per-cell jittered
     (unchanged from v4/v5).
  5. Renormalize each cell back to its ORIGINAL total UMI (library-size
     restore).
  6. Stochastic rounding to integers -- NO Poisson resampling (this is the
     stage-1 fix; Poisson on top of an already-real bootstrap draw was
     double-counting sampling noise, confirmed: zero-delta MSE raw dropped
     from 1.61/1.37 to 1.08/1.03 locally).

kappa=0.05 was explicitly harness-tested and REJECTED (worse avg_score on
both lines, reports/renderer_z_branching_v2.md) -- kappa=0.01 only.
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
from renderer_no_poisson import stochastic_round  # noqa: E402

CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"
OUT_ROOT = REPO_ROOT / "data" / "interim" / "vcc_submission_v6"
CELLS_PER_PERT = 400
KAPPA = 0.01
LO, HI, ALPHA_HIGH = 1.0, 2.0, 0.7
CLIP = (-3.0, 3.0)
MAX_TOTAL_PER_CELL = 1e6
MAX_NNZ = 4.75e9
SEED = 60601


def build_prediction(genes, perts, contexts_data, self_log2fc, delta, z, seed) -> ad.AnnData:
    rng_master = np.random.default_rng(seed)
    gene_pos = {g: i for i, g in enumerate(genes)}
    context_pieces, context_labels, target_labels = [], [], []
    reuse_stats = {}

    for ctx, ctrl_X in contexts_data.items():
        n_ctrl = ctrl_X.shape[0]
        cell_use_count = np.zeros(n_ctrl, dtype=np.int64)

        for pert in perts:
            rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
            # without-replacement WITHIN this perturbation's own 400 cells
            idx = rng.choice(n_ctrl, size=CELLS_PER_PERT, replace=False)
            cell_use_count[idx] += 1
            base = ctrl_X[idx].toarray().astype(np.float64)
            gi = gene_pos.get(pert)
            non_self_mask = np.ones(len(genes), dtype=bool)
            if gi is not None:
                non_self_mask[gi] = False

            d, zg = delta[pert], z[pert]
            abs_z = np.abs(zg)
            downstream_log2fc = np.clip(d * KAPPA, *CLIP)

            natural = base.copy()
            natural[:, non_self_mask] *= 2.0 ** downstream_log2fc[non_self_mask][None, :]

            alpha = np.where(abs_z >= HI, ALPHA_HIGH, 0.0)
            alpha[~non_self_mask] = 0.0
            group_mean = natural.mean(axis=0, keepdims=True)
            modified = alpha[None, :] * group_mean + (1.0 - alpha[None, :]) * natural

            if gi is not None:
                per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=CELLS_PER_PERT)
                per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
                modified[:, gi] = base[:, gi] * (2.0 ** per_cell_log2fc)

            original_total = base.sum(axis=1)
            new_total = modified.sum(axis=1)
            restore_factor = np.where(new_total > 0, original_total / np.maximum(new_total, 1e-12), 1.0)
            modified *= restore_factor[:, None]

            final = stochastic_round(modified, rng)

            context_pieces.append(sp.csr_matrix(final))
            context_labels += [ctx] * CELLS_PER_PERT
            target_labels += [pert] * CELLS_PER_PERT

        reuse_stats[ctx] = {
            "n_ctrl": int(n_ctrl),
            "total_draws": int(cell_use_count.sum()),
            "cells_used_0x": int((cell_use_count == 0).sum()),
            "cells_used_1x": int((cell_use_count == 1).sum()),
            "cells_used_gt1x": int((cell_use_count > 1).sum()),
            "max_reuse": int(cell_use_count.max()),
            "mean_reuse_among_used": float(cell_use_count[cell_use_count > 0].mean()),
        }
        print(f"context {ctx} done. reuse stats: {reuse_stats[ctx]}")

    X = sp.vstack(context_pieces).tocsr()
    obs = pd.DataFrame({"target_gene": target_labels, "context": context_labels})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes)), reuse_stats


def validate_submission(pred: ad.AnnData, genes: list[str], perts: list[str],
                         reuse_stats: dict, contexts_data: dict) -> list[str]:
    problems = []
    if list(pred.var_names) != genes:
        problems.append("var_names do not match gene_names.csv order exactly")
    if len(genes) != 18533:
        problems.append(f"gene axis has {len(genes)} genes, expected 18533")
    if "non-targeting" in set(pred.obs["target_gene"]):
        problems.append("found non-targeting rows -- must not be present")
    if pred.obs["target_gene"].dtype != object and not isinstance(pred.obs["target_gene"].iloc[0], str):
        problems.append("target_gene is not string/symbol-typed")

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
    if X.nnz > MAX_NNZ:
        problems.append(f"nnz={X.nnz} exceeds MAX_NNZ={MAX_NNZ:.3g}")

    per_cell_total = np.asarray(X.sum(axis=1)).ravel()
    max_total = per_cell_total.max()
    if max_total > MAX_TOTAL_PER_CELL:
        problems.append(f"per-cell total UMI max={max_total:.0f} exceeds {MAX_TOTAL_PER_CELL:.3g} "
                        f"({int((per_cell_total > MAX_TOTAL_PER_CELL).sum())} cells over)")

    # cross-perturbation cell reuse: structurally unavoidable given n_ctrl ~18,400 <
    # 300*400=120,000 draws needed per context -- report the rate, don't claim zero.
    for ctx, stats in reuse_stats.items():
        if stats["cells_used_gt1x"] > 0:
            frac = stats["cells_used_gt1x"] / stats["n_ctrl"]
            problems.append(f"[EXPECTED, not fixable] context {ctx}: {stats['cells_used_gt1x']}/"
                            f"{stats['n_ctrl']} ({frac:.1%}) control cells reused across >1 "
                            f"perturbation (max reuse={stats['max_reuse']}x) -- only "
                            f"{stats['n_ctrl']} real cells exist for {stats['total_draws']} draws "
                            "needed; within-perturbation reuse is zero (sampled without "
                            "replacement) but across-perturbation reuse cannot be avoided at "
                            "this real-cell-count level.")

    # |pred lfc| > 5 check: per (context, pert, gene) log2fc of predicted mean CPM vs
    # that context's control mean CPM, gated to ctrl_cpm > 5 (CLAUDE.md's own DE-testing
    # convention: "control mean expression > 5 CPM" is the only population this check is
    # meaningful for -- below that, log2((~0+1e-9)/(~0+1e-9))-style ratios blow up to +-20
    # from pure stochastic-rounding noise on genes with ~0 expected counts either way, not
    # a real prediction defect. Confirmed empirically: pre-gate this flagged 3344/18533
    # genes on one (ctx,pert) pair, ALL at ctrl_cpm<0.2 and pert mean count exactly 0;
    # post-gate (ctrl_cpm>5) it is exactly 0.
    max_abs_lfc_over_5 = 0
    worst_example = None
    gene_pos = {g: i for i, g in enumerate(genes)}
    for ctx in ["A", "B", "C"]:
        ctrl_X = contexts_data[ctx]
        ctrl_mean = np.asarray(ctrl_X.mean(axis=0)).ravel()
        ctrl_total = ctrl_X.sum(axis=1).mean()
        ctrl_cpm = ctrl_mean / max(float(ctrl_total), 1.0) * 1e6
        gate = ctrl_cpm > 5.0
        sub = pred[pred.obs["context"] == ctx]
        for pert in perts:
            rows = sub[sub.obs["target_gene"] == pert].X
            pert_mean = np.asarray(rows.mean(axis=0)).ravel()
            pert_total = rows.sum(axis=1).mean()
            pert_cpm = pert_mean / max(float(pert_total), 1.0) * 1e6
            lfc = np.log2((pert_cpm[gate] + 1e-9) / (ctrl_cpm[gate] + 1e-9))
            n_over = int((np.abs(lfc) > 5).sum())
            if n_over > max_abs_lfc_over_5:
                max_abs_lfc_over_5 = n_over
                worst_example = (ctx, pert)
    if max_abs_lfc_over_5 > 0:
        problems.append(f"[CHECK] worst (context,pert)={worst_example} has {max_abs_lfc_over_5} "
                        "genes (of the ctrl_cpm>5 gated population) with |mean pred lfc| > 5")
    else:
        problems.append(f"[CHECK PASSED] |mean pred lfc| > 5: 0 genes across all (context,pert) "
                        "pairs, gated to ctrl_cpm>5 (~9,923/18,533 genes per context pass the gate)")

    return problems


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    print(f"{len(genes)} genes, {len(perts)} official targets, KAPPA={KAPPA}, "
         f"lo={LO}, hi={HI}, ALPHA_HIGH={ALPHA_HIGH}")

    print("computing orion transfer signals (self_log2fc, delta, z)...")
    self_log2fc, delta, z = v4.compute_signals(genes, perts)

    print("loading real context control cells...")
    contexts_data = {}
    for ctx in ["A", "B", "C"]:
        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(a.var_names) == genes
        contexts_data[ctx] = a.X.tocsr()
        print(f"  context {ctx}: {a.shape}")

    OUT_ROOT.mkdir(parents=True, exist_ok=True)

    print("\n=== building prediction (v6: no-Poisson + z-branch, kappa=0.01) ===")
    pred, reuse_stats = build_prediction(genes, perts, contexts_data, self_log2fc, delta, z, seed=SEED)
    print(pred)

    print("\n=== validating ===")
    problems = validate_submission(pred, genes, perts, reuse_stats, contexts_data)
    for p in problems:
        print(" -", p)

    out_path = OUT_ROOT / "prediction_v6_kappa001.h5ad"
    pred.write_h5ad(out_path)
    print(f"\nwritten {out_path}")

    hard_problems = [p for p in problems if not p.startswith("[EXPECTED") and not p.startswith("[CHECK")]
    report_lines = [
        "# VCC2026 submission v6 candidate: validation report\n",
        f"File: `{out_path}`\n",
        f"Config: no-Poisson renderer, z-branch(lo={LO}, hi={HI}, ALPHA_HIGH={ALPHA_HIGH}), kappa={KAPPA}\n",
        f"Shape: {pred.shape}\n",
    ]
    if hard_problems:
        report_lines.append("## HARD VALIDATION FAILURES -- DO NOT SUBMIT UNTIL FIXED\n")
        for p in hard_problems:
            report_lines.append(f"- {p}")
    else:
        report_lines.append("## All hard validation checks PASSED\n")
    report_lines.append("\n## Expected/informational notes (not failures)\n")
    for p in problems:
        if p.startswith("[EXPECTED") or p.startswith("[CHECK"):
            report_lines.append(f"- {p}")
    report_text = "\n".join(report_lines)
    (REPO_ROOT / "reports" / "vcc_submission_v6_validation.md").write_text(report_text)
    print(f"\nwritten {REPO_ROOT / 'reports' / 'vcc_submission_v6_validation.md'}")
    print(report_text)


if __name__ == "__main__":
    main()
