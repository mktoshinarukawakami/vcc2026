"""VCC2026 submission v9 (2026-08-29) -- bare transfer backbone, 3-source
(HCT116 + HEK293T + K562-GWPS-bulk-reconstructed), per explicit user
instruction. Supersedes the v8 2-source baseline as the actual submission --
user's reasoning: the harness shows PDS/NMAE/avg_score all improving
together (not a tradeoff) when K562-GWPS-bulk is added, coverage (271/300)
nearly matches memo-4's claimed 267/300, so the "K562 unusable in production"
premise that motivated the 2-source baseline no longer holds. v8 was built
but never submitted; see reports/vcc_submission_v8_2src_validation.md and
[[vcc2026_backbone_mechanism_confirmed]] for that history.

Design: identical to v8 except sources={HCT116, HEK293T, K562} with K562's
delta coming from data/interim/replogle_k562_gwps_bulk_delta.parquet (built
by scripts/replogle_gwps_bulk_investigate.py from the 374MB
K562_gwps_raw_bulk_01.h5ad -- a mean-per-cell reconstruction, NOT the full
65.8GB singlecell file, which remains on hold per explicit user instruction:
"緊急性がありません。3-source版の本番スコアを見てから判断します").

  refs = orion HCT116 + orion HEK293T + replogle K562-GWPS-bulk (3 sources)
  decomposition: template_weight=0
  conserved_score = abs_sum_n, denominator = 3 (all 3 sources active)
  conserved_alpha = 1.30
  shrinkage = 1.0
  denoiser: none
  Poisson-free rendering kept (bootstrap w/o replacement + stochastic rounding)
Explicitly EXCLUDED: Gram whitening, z-branch alpha-compression, |r| tiering,
tiered kappa. Self-target log2FC unchanged (v4-pooled-orion, as in v8).

Extra validation per explicit user request: confirm cross-perturbation
group-profile variance is nonzero (their concern: if the SAME delta were
accidentally applied to multiple perturbations, cross-perturbation
"B" would degenerate to 0 even though within-perturbation reuse is fine).
validate_submission's built-in check only compares 2 perturbations: this
script adds a full (300 x 18533) delta-matrix degeneracy check --
in `check_delta_matrix_variance` below.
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
from build_vcc_submission_v7 import validate_submission  # noqa: E402
from build_vcc_submission_v8_2src import build_prediction  # noqa: E402
from renderer_transfer_backbone import combine_and_decompose  # noqa: E402
from source_delta import load_source_delta  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402

CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"
GWPS_BULK_DELTA_PATH = REPO_ROOT / "data" / "interim" / "replogle_k562_gwps_bulk_delta.parquet"
OUT_ROOT = REPO_ROOT / "data" / "interim" / "vcc_submission_v9_3src_gwps"
CELLS_PER_PERT = 400
TEMPLATE_WEIGHT = 0.0
CONSERVED_ALPHA = 1.30
SHRINKAGE = 1.0
CONS_DEF = "abs_sum_n"
SEED = 90901


def build_3source_deltas(perts: list[str], genes: list[str], sym2ens: dict, axis_pos: dict,
                         pseudo_count: float = 0.0):
    """{source_name: {pert_symbol: delta_on_official_18533_symbol_axis}} for
    HCT116, HEK293T (orion) and K562 (GWPS-bulk reconstruction).

    `pseudo_count` (2026-09-08, absolute reference shrinkage -- see
    pseudocount_shrinkage.py): blends each REFERENCE target's pooled CPM
    toward that source's own NTC CPM shape by this many ABSOLUTE pseudo-
    counts before the log2FC is taken. Applied identically to all 3 sources
    via the same helpers the harness sweep uses (source_delta.load_source_delta
    for Orion, renderer_transfer_backbone_gwps.load_gwps_bulk_k562 for K562).
    0.0 (default) is an exact no-op -- every existing caller is unaffected."""
    local_to_axis = np.array([axis_pos.get(sym2ens.get(g), -1) if sym2ens.get(g) else -1 for g in genes])
    valid = local_to_axis >= 0
    gene_pos = {g: i for i, g in enumerate(genes)}
    print(f"  gene axis: {int(valid.sum())}/{len(genes)} official genes resolve to the canonical axis")

    def remap(delta_full_by_ens: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
        out = {}
        for p in perts:
            ens = sym2ens.get(p)
            if ens is None:
                continue
            arr = delta_full_by_ens.get(ens)
            if arr is None:
                continue
            local_arr = np.zeros(len(genes))
            local_arr[valid] = arr[local_to_axis[valid]]
            gi = gene_pos.get(p)
            if gi is not None:
                local_arr[gi] = 0.0
            out[p] = local_arr
        return out

    hct116 = remap(load_source_delta("orion", "HCT116", "none", pseudo_count=pseudo_count))
    hek293t = remap(load_source_delta("orion", "HEK293T", "none", pseudo_count=pseudo_count))

    if pseudo_count > 0:
        # canonical-axis shrunk K562-GWPS delta keyed by ensembl, via the same
        # loader the harness sweep uses (identity local axis -> returns the
        # canonical vectors unchanged, ready for remap()).
        from renderer_transfer_backbone_gwps import load_gwps_bulk_k562  # noqa: E402
        canon_ids = resolve_active_axis().ensembl_ids
        canon_identity = {g: i for i, g in enumerate(canon_ids)}
        want_ens = [e for e in (sym2ens.get(p) for p in perts) if e is not None]
        gwps_by_ens = load_gwps_bulk_k562(want_ens, list(canon_ids), canon_identity,
                                          pseudo_count=pseudo_count)
    else:
        gwps_df = pd.read_parquet(GWPS_BULK_DELTA_PATH)
        gwps_by_ens = {r.target_gene: np.asarray(r.delta, dtype=np.float64)
                       for r in gwps_df.itertuples(index=False)}
    k562 = remap(gwps_by_ens)

    return {"HCT116": hct116, "HEK293T": hek293t, "K562": k562}


def check_delta_matrix_variance(D: np.ndarray, perts: list[str]) -> list[str]:
    """User's explicit concern: if delta rows were accidentally degenerate
    (same delta applied to multiple perturbations), cross-perturbation
    group-profile variance would collapse even though within-perturbation
    reuse is fine. Checks the FULL (300 x 18533) matrix, not just 2 rows."""
    problems = []
    n_perts = D.shape[0]
    row_norms = np.linalg.norm(D, axis=1)
    n_zero_rows = int((row_norms < 1e-9).sum())
    if n_zero_rows > 0:
        zero_perts = [perts[i] for i in range(n_perts) if row_norms[i] < 1e-9]
        problems.append(f"[CHECK] {n_zero_rows}/{n_perts} perturbations have an all-zero delta row "
                         f"(no downstream signal at all): {zero_perts[:10]}{'...' if n_zero_rows > 10 else ''}")

    # pairwise duplicate check via a hash of each rounded row (cheap, O(n) not O(n^2))
    row_hashes = [hash(tuple(np.round(D[i], 6))) for i in range(n_perts)]
    n_unique = len(set(row_hashes))
    if n_unique < n_perts:
        problems.append(f"[CHECK] only {n_unique}/{n_perts} delta rows are unique -- "
                         f"{n_perts - n_unique} perturbations share an IDENTICAL delta vector with another")
    else:
        problems.append(f"[CHECK PASSED] all {n_perts} delta rows are pairwise distinct (no duplicates)")

    cross_pert_var = D.var(axis=0).mean()
    problems.append(f"[CHECK] mean per-gene variance ACROSS the {n_perts} perturbations' delta rows = "
                     f"{cross_pert_var:.6g} ({'nonzero, real cross-perturbation signal' if cross_pert_var > 1e-9 else 'ZERO -- degenerate, all perturbations identical'})")
    return problems


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    print(f"{len(genes)} genes, {len(perts)} official targets")
    print(f"config: n_sources=3 (HCT116,HEK293T,K562-GWPS-bulk), template_weight={TEMPLATE_WEIGHT}, "
          f"conserved_alpha={CONSERVED_ALPHA}, shrinkage={SHRINKAGE}, cons_def={CONS_DEF}, "
          f"no z-branch, no whitening, no |r| tiering")

    sym2ens = load_symbol_to_ensembl_reference()
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

    print("\ncomputing self_log2fc (orion-pooled, unchanged from all prior designs)...")
    self_log2fc, _old_delta, _old_z = v4.compute_signals(genes, perts)

    print("\nbuilding 3-source deltas (HCT116, HEK293T, K562-GWPS-bulk)...")
    sources = build_3source_deltas(perts, genes, sym2ens, axis_pos)
    for s, d in sources.items():
        print(f"  {s}: {len(d)}/{len(perts)} targets covered")

    print("\ncombining + decomposing...")
    D, covered = combine_and_decompose(perts, sources, len(genes), n_sources=3,
                                        template_weight=TEMPLATE_WEIGHT,
                                        conserved_alpha=CONSERVED_ALPHA,
                                        shrinkage=SHRINKAGE, cons_def=CONS_DEF)
    n_fallback = int((~covered).sum())
    print(f"  {n_fallback}/{len(perts)} targets fell back to panel-mean (no source speaks)")

    print("\nchecking delta-matrix degeneracy (user's explicit cross-perturbation-variance concern)...")
    variance_checks = check_delta_matrix_variance(D, perts)
    for p in variance_checks:
        print(" -", p)

    print("\nloading real context control cells...")
    contexts_data = {}
    for ctx in ["A", "B", "C"]:
        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(a.var_names) == genes
        contexts_data[ctx] = a.X.tocsr()
        print(f"  context {ctx}: {a.shape}")

    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    print("\n=== building prediction (v9: bare backbone, 3-source w/ GWPS-bulk K562, tw=0, alpha=1.3, shrink=1.0) ===")
    pred, reuse_stats = build_prediction(genes, perts, contexts_data, self_log2fc, D, seed=SEED)
    print(pred)

    print("\n=== validating ===")
    problems = validate_submission(pred, genes, perts, reuse_stats, contexts_data)
    for p in problems:
        print(" -", p)
    problems = problems + variance_checks

    out_path = OUT_ROOT / "prediction_v9_3src_gwps_bare_backbone.h5ad"
    pred.write_h5ad(out_path)
    print(f"\nwritten {out_path}")

    hard_problems = [p for p in problems if not p.startswith("[EXPECTED") and not p.startswith("[CHECK")]
    report_lines = [
        "# VCC2026 submission v9: bare backbone, 3-source (HCT116+HEK293T+K562-GWPS-bulk)\n",
        f"File: `{out_path}`\n",
        f"Config: no-Poisson renderer, decomposition (template_weight={TEMPLATE_WEIGHT}), "
        f"conserved_alpha={CONSERVED_ALPHA} (cons_def={CONS_DEF}, n_sources=3), "
        f"shrinkage={SHRINKAGE}. NO z-branch, NO Gram whitening, NO |r| tiering. "
        f"K562 source = GWPS-bulk reconstruction (271/300 official coverage), NOT the full "
        f"65.8GB singlecell file (on hold per user instruction).\n",
        f"Shape: {pred.shape}\n",
        f"{n_fallback}/{len(perts)} targets fell back to panel-mean (no source among the 3 speaks)\n",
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
    (REPO_ROOT / "reports" / "vcc_submission_v9_3src_gwps_validation.md").write_text(report_text)
    print(f"\nwritten {REPO_ROOT / 'reports' / 'vcc_submission_v9_3src_gwps_validation.md'}")
    print(report_text)


if __name__ == "__main__":
    main()
