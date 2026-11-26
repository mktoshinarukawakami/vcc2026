"""PDS-topline backbone (2026-08-30), per explicit user instruction to reproduce
the construction multiple top-team notes converge on. PDS-only focus: z-branch,
|r|-stratified kappa, stratified-kappa, and sparsity-release are ALL removed;
shrinkage is fixed at 1.0 (sweep-confirmed optimal); Poisson-free stochastic
rounding is kept.

Seven elements, each a ladder rung (see reports/pds_topline_ladder.md):

  1. 6 sources -- orion HCT116/HEK293T, replogle K562-GWPS-bulk, replogle RPE1,
     nadig Jurkat, nadig HepG2. When the evaluated line is itself a source
     (Jurkat, RPE1) that line is dropped -> 5 active per harness line.
  2. weighted sign vote (combine="vote"): the DIRECTION of each gene's response
     is a transfer-weighted vote across sources; the MAGNITUDE is the
     transfer-weighted mean of |delta| over ONLY the sources that agree with the
     winning sign (tie -> 0). All-agree genes stay large, split genes shrink ->
     automatic confidence weighting, replacing conserved_alpha.
     Weights are learned by leave-one-line-out CV (pds_topline_weights.py),
     never on the evaluated line.
  3. donor-side SVD: drop the top `donor_svd_k` (=4) gene-space directions of
     each source's own (covered-target x gene) delta matrix BEFORE combining.
  4. control-covariance removal: project the top `ctrl_cov_k` right singular
     vectors of the line's real control cells (CPM -> log1p -> mean-centred) out
     of every final delta row. Per context.
  5. 300-row Gram deflate: on the final (n_target x gene) delta matrix D, remove
     the top `gram_deflate_k` eigen-directions of D @ D.T (submission-row-side;
     distinct from element 3's donor-side op).
  6. row-norm restore: after deflation, rescale each row back to its pre-deflation
     magnitude. norm_restore="p99" (row-wise 99th-pct of |value|) or "l2".
     PDS is row-normalised so this is PDS-invariant; it restores MSE/NMAE scale.
  7. analytic bulk match (render): after 2**delta multiply + per-cell total
     restore + stochastic round, one gene-wise correction so the group mean CPM
     equals the analytic target (ntc_bulk_cpm * 2**delta), then re-round. Genes
     with delta~0 get a ~1.0 correction -> dispersion stays at control level.

CLI:
  python3 scripts/renderer_pds_topline.py <LINE> <seeds> <cfg> [<cfg> ...]
  <cfg> = name:combine:donor_svd_k:ctrl_cov_k:gram_deflate_k:norm_restore
          combine       in {blend, vote}
          norm_restore  in {none, p99, l2}
  env PDS_TOPLINE_WEIGHTS=<json>   (default reports/pds_topline_weights_<LINE>.json;
                                    "equal" forces uniform weights)
  env PDS_TOPLINE_NO_ANALYTIC=1    disables element 7 (pre-flight gate only)
  env PDS_TOPLINE_SOURCE3=1        3-source set [HCT116,HEK293T,K562gwps] (step 1)
  env PDS_TOPLINE_SHRINK=<x>       amplitude scale on the final delta (default 1.0)
  env PDS_TOPLINE_ZRAMP=1          z-ramp inflation (see zramp_inflation.py)
  env PDS_TOPLINE_ANTISHARE=<lam>  anti-share: L <- L - lam*mean_t(L), row-norm
                                    restored, mass re-centred (default 0 = off).
                                    The Gram-deflate replacement -- see anti_share().
"""

from __future__ import annotations

import json
import os
import shutil
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
import renderer_transfer_backbone as rtb  # noqa: E402
from build_evaluation_bundle import score_against_bundle  # noqa: E402
from renderer_no_poisson import stochastic_round  # noqa: E402
from renderer_transfer_backbone_gwps import load_gwps_bulk_k562  # noqa: E402
from source_delta import load_source_delta  # noqa: E402
from sparsity_release import release_sparsity  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402
import zramp_inflation as zr  # noqa: E402

CLIP = (-3.0, 3.0)
SHRINKAGE = float(os.environ.get("PDS_TOPLINE_SHRINK", "1.0"))
ZRAMP = os.environ.get("PDS_TOPLINE_ZRAMP") == "1"
ZRAMP_SEED = 424242
ANTISHARE_LAMBDA = float(os.environ.get("PDS_TOPLINE_ANTISHARE", "0"))
# 2026-09-16 (external top-team memo 3, see scripts/svd_source_deflation.py):
# unlike anti_share/gram_deflate (basis from the 300 SUBMITTED rows, which
# monotonically hurt PDS -- their top directions are largely real per-target
# signal on a panel this small), SVD_V8 is a (rank, n_genes) orthonormal
# basis built from the FULL SOURCE LIBRARIES (tens of thousands of
# perturbations), where a shared direction is far more likely a genuine
# technical/platform artifact. None = off (exact no-op, default).
SVD_V8 = None
SVD_COEF = 0.0
RESAMPLE_FRAC = float(os.environ.get("PDS_TOPLINE_RESAMPLE_FRAC", "0"))  # top-X% |D| cell-level resample
ZSEL_MODE = os.environ.get("PDS_TOPLINE_ZSEL_MODE", "cheapest")  # zramp select_mode: cheapest|score
ZSEL_LFC_EXP = float(os.environ.get("PDS_TOPLINE_ZSEL_LFC_EXP", "0.30"))
ZSEL_CALL_FRAC = float(os.environ.get("PDS_TOPLINE_ZSEL_CALL_FRAC", "0.557"))
RANK1_REMOVE = os.environ.get("PDS_TOPLINE_RANK1_REMOVE") == "1"
LFC_CLIP_MULT = float(os.environ.get("PDS_TOPLINE_LFC_CLIP_MULT", "0"))  # clip |D| to this x the NTC-guide bound; 0=off
# 2026-09-06 (absolute reference shrinkage, see pseudocount_shrinkage.py): each
# source's per-target reference pool is blended toward that source's own NTC
# CPM shape by this many ABSOLUTE pseudo-counts before the log2 ratio is taken
# (applied inside load_source_delta / load_gwps_bulk_k562, at source-loading
# time, before donor-SVD/combine/ctrl-cov/clip). 0 = off, exact no-op.
PSEUDO_COUNT = float(os.environ.get("PDS_TOPLINE_PSEUDOCOUNT", "0"))
QMATCH = os.environ.get("PDS_TOPLINE_QMATCH") == "1"  # quantile-match |D| to the real |lfc| distribution
# qmatch target-distribution mode (2026-09-04, user's "bound-anchored qmatch"
# proposal): "real" (default) maps straight onto the real |lfc| distribution
# as-is -- fine for pure harness testing (this line's own real DE is the
# target it's scored against) but wrong for production (no access to the
# A/B/C real distribution, only the context-specific NTC-guide bound).
# "bound_anchor" keeps the real distribution's SHAPE but rescales it so its
# p99 lands at QMATCH_BOUND_MULT x the line's own NTC-guide bound -- a
# generalization of clip (which hard-caps only the top quantiles) that also
# reshapes the bulk of the distribution, while anchoring scale to the same
# context-specific, real-data-derived quantity clip used successfully.
QMATCH_MODE = os.environ.get("PDS_TOPLINE_QMATCH_MODE", "real")  # real|bound_anchor
QMATCH_BOUND_MULT = float(os.environ.get("PDS_TOPLINE_QMATCH_BOUND_MULT", "1.0"))
# cross-line leak check (2026-09-04): using THIS line's own real |lfc| shape
# to predict THIS line is optimistic -- production has no ground truth for
# context A/B/C to build a shape from, only Jurkat/RPE1 from OTHER real
# datasets as a generic template. Set to "Jurkat" while scoring RPE1 (or
# vice versa) to measure the honest cross-line-shape result.
QMATCH_SHAPE_LINE = os.environ.get("PDS_TOPLINE_QMATCH_SHAPE_LINE", "")
# memo-2 process rule: a harness row missing any of these 6 is not a result,
# it's a hole -- never silently accepted (see the MSE=0.0000-looked-fine
# incident logged in memory/vcc2026_backbone_mechanism_confirmed.md).
REQUIRED_METRICS = ["pds_cosine", "expr_mse_unbiased_capped_norm", "de_wilcoxon_lfc_nmae",
                    "de_wilcoxon_direction_fidelity_yield_raw", "de_wilcoxon_direction_reach_raw",
                    "de_wilcoxon_sig_jaccard"]
CONSERVED_ALPHA = 1.30  # blend path only
SCORE_METRICS = rtb.SCORE_METRICS

# (dataset_id, cell_line) for each non-GWPS source key
SOURCE_SPEC = {
    "orion_HCT116": ("orion", "HCT116"),
    "orion_HEK293T": ("orion", "HEK293T"),
    "nadig_HepG2": ("nadig", "HepG2"),
    "nadig_Jurkat": ("nadig", "Jurkat"),
    "replogle_RPE1": ("replogle", "RPE1"),
    "replogle_K562gwps": None,  # special GWPS-bulk loader
}
COMMON_SOURCES = ["orion_HCT116", "orion_HEK293T", "replogle_K562gwps", "nadig_HepG2"]
# element 1: drop the evaluated line from its own source set
LINE_SOURCES = {
    "Jurkat": COMMON_SOURCES + ["replogle_RPE1"],
    "RPE1": COMMON_SOURCES + ["nadig_Jurkat"],
}
SOURCE3 = ["orion_HCT116", "orion_HEK293T", "replogle_K562gwps"]


def read_raw_extra(run_dir: Path) -> dict:
    """raw (pre-replicate-scaling) NMAE + direction metrics from agg_results.csv's
    'mean' row -- rtb.read_raw_mse only pulls the mse family."""
    agg = run_dir / "agg_results.csv"
    if not agg.exists():
        return {}
    df = pd.read_csv(agg)
    mr = df[df["statistic"] == "mean"]
    if mr.empty:
        return {}
    out = {}
    for col in ("de_wilcoxon_lfc_nmae", "de_wilcoxon_direction_fidelity_yield_raw",
                "de_wilcoxon_direction_reach_raw", "de_wilcoxon_sig_jaccard", "pds_cosine"):
        if col in mr.columns:
            out[f"{col}_rawagg"] = float(mr[col].iloc[0])
    return out


def parse_cfg(s: str) -> dict:
    name, combine, dsvd, ccov, gdef, nrestore = s.split(":")
    assert combine in ("blend", "vote"), combine
    assert nrestore in ("none", "p99", "l2"), nrestore
    return dict(name=name, combine=combine, donor_svd_k=int(dsvd), ctrl_cov_k=int(ccov),
                gram_deflate_k=int(gdef), norm_restore=nrestore)


# ---------------------------------------------------------------- source loading
def remap_to_local(delta_full: dict[str, np.ndarray], targets: list[str],
                   local_genes: list[str], axis_pos: dict) -> dict[str, np.ndarray]:
    """canonical-axis delta dict -> local-gene-axis dict (mirrors
    renderer_transfer_backbone.build_three_source_deltas.remap exactly)."""
    local_to_axis = np.array([axis_pos.get(g, -1) for g in local_genes])
    valid = local_to_axis >= 0
    out = {}
    for t in targets:
        arr = delta_full.get(t)
        if arr is None:
            continue
        local_arr = np.zeros(len(local_genes))
        local_arr[valid] = arr[local_to_axis[valid]]
        out[t] = local_arr
    return out


def load_sources(source_names: list[str], targets: list[str], local_genes: list[str],
                 axis_pos: dict, pseudo_count: float = 0.0) -> dict[str, dict[str, np.ndarray]]:
    out: dict[str, dict[str, np.ndarray]] = {}
    for nm in source_names:
        if nm == "replogle_K562gwps":
            out[nm] = load_gwps_bulk_k562(targets, local_genes, axis_pos, pseudo_count=pseudo_count)
        else:
            dataset, line = SOURCE_SPEC[nm]
            out[nm] = remap_to_local(load_source_delta(dataset, line, "none", pseudo_count=pseudo_count),
                                     targets, local_genes, axis_pos)
    return out


def report_coverage(line: str, targets: list[str], sources: dict) -> None:
    n = len(targets)
    lines = [f"# PDS-topline source coverage on the {line} harness panel ({n} targets)\n",
             "| source | targets covered |", "|---|---|"]
    for s, d in sources.items():
        lines.append(f"| {s} | {sum(1 for t in targets if t in d)} |")
    n_any = sum(1 for t in targets if any(t in sources[s] for s in sources))
    lines.append(f"| ANY source | {n_any} |")
    lines.append(f"| fallback to panel mean | {n - n_any} |")
    (REPO_ROOT / "reports" / f"pds_topline_coverage_{line}.md").write_text("\n".join(lines) + "\n")
    print(f"[{line}] coverage: ANY={n_any}/{n}, fallback={n - n_any}")


# ------------------------------------------------------------- element 3: donor SVD
def donor_svd(sources: dict, targets: list[str], k: int) -> dict:
    if k <= 0:
        return sources
    for s, d in sources.items():
        cov_t = [t for t in targets if t in d]
        if len(cov_t) <= k + 1:
            print(f"  donor_svd: {s} covers only {len(cov_t)} targets (<= k+1={k+1}), skipped")
            continue
        M = np.stack([d[t] for t in cov_t])              # (T_s, G)
        _, _, Vt = np.linalg.svd(M, full_matrices=False)
        kk = min(k, Vt.shape[0])
        Vk = Vt[:kk]                                       # (kk, G)
        M_clean = M - (M @ Vk.T) @ Vk
        for j, t in enumerate(cov_t):
            d[t] = M_clean[j]
    return sources


# ------------------------------------------------------------------ combine paths
def combine_blend(targets: list[str], sources: dict, n_genes: int, alpha: float) -> tuple[np.ndarray, np.ndarray]:
    """generalised twin of renderer_transfer_backbone.combine_and_decompose with
    template_weight=0, cons_def=abs_sum_n, over an ARBITRARY source set (the
    original hardcodes the 2/3-source name lists). Final clip*shrinkage is applied
    by the caller, not here."""
    active = list(sources.keys())
    T = len(targets)
    combined = np.zeros((T, n_genes))
    conserved = np.zeros((T, n_genes))
    covered = np.zeros(T, dtype=bool)
    for i, t in enumerate(targets):
        vecs = [sources[s][t] for s in active if t in sources[s]]
        if not vecs:
            continue
        covered[i] = True
        st = np.stack(vecs, axis=0)
        combined[i] = st.mean(axis=0)
        sg = np.sign(st)
        conserved[i] = np.abs((sg == 1).sum(0) - (sg == -1).sum(0)) / len(active)
    template = combined[covered].mean(axis=0) if covered.any() else np.zeros(n_genes)
    specific = combined - template[None, :]               # template_weight = 0
    weighted = specific * (conserved ** alpha)
    final = weighted.copy()
    final[~covered] = template
    return final, covered


def combine_weighted_mean(targets: list[str], sources: dict, n_genes: int, weights: dict) -> tuple[np.ndarray, np.ndarray]:
    """Coverage-weighted AVERAGE across sources -- kaipengm2's
    `fuse_source_centered` mechanism (LB #82, 0.1546 vs our 0.1310;
    reports/kaipengm2_repo_review.md item 3), ported for a matched-weight A/B
    against `combine_vote`: numerator = sum(w*value), denominator =
    sum(w*coverage), result = numerator/denominator. No sign-vote gate at
    all -- a disagreeing source still pulls the average toward it
    proportional to its weight, unlike combine_vote's majority-agreement
    filter. Coverage here is per-TARGET only (matching this repo's existing
    combine_vote/combine_blend, which also don't track per-gene coverage --
    our `_remap`/`remap_to_local` zero-fill uncovered genes rather than
    masking them, unlike kaipengm2's per-gene `measured` mask)."""
    active = list(sources.keys())
    T = len(targets)
    final = np.zeros((T, n_genes))
    covered = np.zeros(T, dtype=bool)
    for i, t in enumerate(targets):
        idx = [j for j, s in enumerate(active) if t in sources[s]]
        if not idx:
            continue
        covered[i] = True
        st = np.stack([sources[active[j]][t] for j in idx], axis=0)   # (k, G)
        wi = np.array([float(weights.get(active[j], 1.0)) for j in idx])[:, None]  # (k, 1)
        final[i] = (wi * st).sum(axis=0) / wi.sum()
    template = final[covered].mean(axis=0) if covered.any() else np.zeros(n_genes)
    final[~covered] = template
    return final, covered


def combine_vote(targets: list[str], sources: dict, n_genes: int, weights: dict) -> tuple[np.ndarray, np.ndarray]:
    active = list(sources.keys())
    w_all = np.array([float(weights.get(s, 1.0)) for s in active])
    w_all = w_all / w_all.sum()
    T = len(targets)
    final = np.zeros((T, n_genes))
    covered = np.zeros(T, dtype=bool)
    for i, t in enumerate(targets):
        idx = [j for j, s in enumerate(active) if t in sources[s]]
        if not idx:
            continue
        covered[i] = True
        st = np.stack([sources[active[j]][t] for j in idx], axis=0)   # (k, G)
        wi = w_all[idx][:, None]                                       # (k, 1)
        wsum = wi.sum()
        sg = np.sign(st)
        win = np.sign((wi * sg).sum(axis=0))                           # (G,)
        agree = (sg == win[None, :]) & (win[None, :] != 0)
        mag = (agree * wi * np.abs(st)).sum(axis=0) / wsum
        final[i] = win * mag
    template = final[covered].mean(axis=0) if covered.any() else np.zeros(n_genes)
    final[~covered] = template
    return final, covered


def combine_vote_agreement_shrink(targets: list[str], sources: dict, n_genes: int, weights: dict,
                                  shrink_rate: float) -> tuple[np.ndarray, np.ndarray]:
    """`combine_vote`, plus a top-team-memo source-agreement filter
    (2026-09-29 user spec): among the sources COVERING a given (target,
    gene), count how many independently agree in SIGN with the same
    consensus sign `combine_vote` already computes -- genes with >=2
    agreeing sources are left untouched, genes with <=1 are shrunk by
    `shrink_rate`. Each target's row is then rescaled by a single
    per-target constant so its OWN pre-shrink L2 norm is restored exactly
    ("energy-matched", same row-norm-restore convention as `anti_share`/
    `tikhonov_whiten`).

    2026-09-29 harness-free validation (Jurkat/RPE1 own delta from
    de.parquet, H1 from real Flex pseudobulk, CENTERED evaluation per
    the standing rule -- reports/source_agreement_shrink_check.csv):
    cosine and sign-agreement improve modestly and consistently at every
    tested rate (0.3/0.5/0.7) on all 3 lines, but target discrimination
    never improves (drops or ties) -- the same "matches the shared/
    common response, not target-specific signal" failure mode as the H1
    assay-transform investigation's rejected options. User elected to
    test in production anyway (pseudobulk-only, PDS/MSE-column-readable,
    given the discrimination proxy's own reliability is in question)."""
    active = list(sources.keys())
    w_all = np.array([float(weights.get(s, 1.0)) for s in active])
    w_all = w_all / w_all.sum()
    T = len(targets)
    final = np.zeros((T, n_genes))
    covered = np.zeros(T, dtype=bool)
    for i, t in enumerate(targets):
        idx = [j for j, s in enumerate(active) if t in sources[s]]
        if not idx:
            continue
        covered[i] = True
        st = np.stack([sources[active[j]][t] for j in idx], axis=0)
        wi = w_all[idx][:, None]
        wsum = wi.sum()
        sg = np.sign(st)
        win = np.sign((wi * sg).sum(axis=0))
        agree = (sg == win[None, :]) & (win[None, :] != 0)
        mag = (agree * wi * np.abs(st)).sum(axis=0) / wsum
        row = win * mag
        n_agree = agree.sum(axis=0)
        mult = np.where(n_agree >= 2, 1.0, shrink_rate)
        row_shrunk = row * mult
        n0 = np.linalg.norm(row)
        n1 = np.linalg.norm(row_shrunk)
        scale = n0 / n1 if n1 > 1e-12 else 1.0
        final[i] = row_shrunk * scale
    template = final[covered].mean(axis=0) if covered.any() else np.zeros(n_genes)
    final[~covered] = template
    return final, covered


# ---------------------------------------------- elements 4/5/6: linear delta ops
def ctrl_cov_deflate(D: np.ndarray, ctrl_X: np.ndarray, k: int) -> np.ndarray:
    if k <= 0:
        return D
    C = np.asarray(ctrl_X, dtype=np.float64)
    libs = C.sum(axis=1, keepdims=True)
    libs[libs == 0] = 1.0
    C = np.log1p(C / libs * 1e6)
    C = C - C.mean(axis=0, keepdims=True)
    # 2026-09-08: the deflation depends only on span(top-k right singular
    # vectors), so any solver that returns the exact top-k subspace gives an
    # identical projection. Default keeps the full LAPACK SVD (exact, but
    # computes ALL min(m,n) components -> ~12 min per 18400x18533 context on
    # WSL). RENDERER_CTRLCOV_SOLVER=svds uses ARPACK Lanczos on just k+1
    # components -- verified to match the full-SVD projector to 1.6e-16
    # (machine precision) even at the measured near-degenerate boundary gap
    # sigma_k/sigma_{k+1}=1.016, and ~28x faster.
    solver = os.environ.get("RENDERER_CTRLCOV_SOLVER", "full")
    if solver == "svds":
        from scipy.sparse.linalg import svds
        kk = min(k, min(C.shape) - 1)
        _, _, Vt = svds(C, k=kk)
        V = Vt[::-1]                                       # svds returns ascending sv
    else:
        _, _, Vt = np.linalg.svd(C, full_matrices=False)
        kk = min(k, Vt.shape[0])
        V = Vt[:kk]                                        # (kk, G)
    return D - (D @ V.T) @ V


def gram_deflate(D: np.ndarray, k: int) -> np.ndarray:
    if k <= 0:
        return D
    K = D @ D.T
    w, U = np.linalg.eigh(K)
    order = np.argsort(w)[::-1][:k]
    Uk = U[:, order]                                       # (T, k)
    return D - Uk @ (Uk.T @ D)


def norm_restore(D_before: np.ndarray, D_after: np.ndarray, mode: str) -> np.ndarray:
    if mode == "none":
        return D_after
    if mode == "l2":
        a = np.linalg.norm(D_before, axis=1)
        b = np.linalg.norm(D_after, axis=1)
    elif mode == "p99":
        a = np.percentile(np.abs(D_before), 99, axis=1)
        b = np.percentile(np.abs(D_after), 99, axis=1)
    else:
        raise ValueError(mode)
    scale = np.where(b > 1e-12, a / b, 1.0)
    return D_after * scale[:, None]


def anti_share(D: np.ndarray, lam: float) -> np.ndarray:
    """'Anti-share' -- the correct Gram-deflate replacement (competitor memo 1).
    Unlike gram_deflate (element 5, which projects out the top eigen-directions
    of the target-target Gram matrix D@D.T and monotonically hurt PDS -- those
    directions ARE the genuine large-effect per-target signal), this only
    removes the literal ACROSS-TARGET mean at each gene (the component every
    target's response shares in common), which does not touch per-target-
    specific signal. Rationale (memo): the true response is 95.9% target-
    specific; the shared component predictions have in common barely matches
    the true shared component at all, and PDS (rank-retrieval, effectively
    row-normalised) actively penalises rows that look alike. lambda=0 is a
    no-op (identity).

    Steps, in order, exactly as specified:
      1. mean_t(L): per-gene mean across the T target rows (the shared/
         "template" component -- this IS the template_weight=0 subtraction
         combine_blend already does for the blend path; combine_vote has no
         equivalent, so this is where the vote path gets it).
      2. L <- L - lambda * mean_t(L).
      3. row norm restored: rescale each row back to its pre-subtraction L2
         norm (multiplicative, reuses norm_restore()) -- mean-removal shrinks
         row norms; PDS is row-normalised so it wouldn't notice, but MSE/NMAE
         would still pay for the lost amplitude if left unrestored.
      4. mass re-centred: the norm rescale is a per-row multiplicative factor,
         which leaves each row's sum ("mass") off from its pre-subtraction
         value by a row-dependent amount. Restore it by adding a single
         per-row constant, spread evenly across genes -- additive, distinct
         from the multiplicative norm restore in step 3.
    Returns (D_out, diag) -- diag['norm_drift_median'/'norm_drift_p99'] is the
    residual relative row-L2-norm error AFTER the mass re-centre step (step 3's
    norm restore is exact at that point, but step 4's additive mass correction
    perturbs it again -- the two corrections can't both be satisfied exactly).
    User's own guardrail: larger lambda should widen this drift; watch for it
    blowing up at lambda=2, which would mean the large-lambda results are
    distorted by more than the mean-removal itself.
    """
    if lam == 0.0:
        return D, {"norm_drift_median": 0.0, "norm_drift_p99": 0.0}
    D0 = D.copy()
    mass0 = D0.sum(axis=1)
    template = D0.mean(axis=0, keepdims=True)          # mean_t(L)
    D1 = D0 - lam * template
    D2 = norm_restore(D0, D1, "l2")                     # row norm restored
    mass2 = D2.sum(axis=1)
    D3 = D2 + ((mass0 - mass2) / D2.shape[1])[:, None]  # mass re-centred
    n0 = np.linalg.norm(D0, axis=1)
    n3 = np.linalg.norm(D3, axis=1)
    rel = np.abs(n3 - n0) / np.maximum(n0, 1e-12)
    diag = {"norm_drift_median": float(np.median(rel)), "norm_drift_p99": float(np.percentile(rel, 99))}
    return D3, diag


def tikhonov_whiten(D: np.ndarray, lam: float) -> tuple[np.ndarray, dict]:
    """Tikhonov-regularized whitening (2026-09-27 user spec, top-team memo):
    D_white = (G + lambda * mean(s^2) * I)^(-1) @ D, where G = D @ D.T
    (target-target Gram matrix) and mean(s^2) = mean(diag(G)) (mean of the
    squared singular values of D -- a scale-anchored regularization term,
    matching the convention `gram_whiten`'s EPS_FRAC*mean(diag(K)) already
    used, just parameterized as lambda*mean(s^2) here). Row L2 norm is
    restored afterward (multiplicative), per spec ("row norm restored").

    Distinct from `gram_whiten` above (which computes (G+eps*I)^(-1/2), a
    proper decorrelating whitening transform): this uses the LITERAL
    exponent -1 (no square root) as specified. In the SVD basis
    (D = U @ diag(s) @ V.T), this rescales each singular direction's
    coefficient from s_i to s_i/(s_i^2+lambda*mean(s^2)) -- for large s_i
    (the dominant/shared response direction across targets) this factor
    approaches 1/s_i, i.e. INVERTS and heavily shrinks exactly the
    component `anti_share` targets via mean-subtraction instead; small s_i
    directions are comparatively boosted. A genuinely different mechanism
    from anti_share, not a re-parameterization of it -- both suppress the
    shared/common-response direction but via different linear-algebra
    routes, which is why they compose (this is applied ON TOP of
    anti_share's output per the 2026-09-27 build, not as a substitute).

    Returns (D_out, diag) where diag['row_norm_ratio_median'/'p99'] is
    ||D_out||/||D_before-restore|| per row (should be ~1.0 after restore,
    included for a sanity check that restoration didn't degenerate) and
    diag['mean_s2'] is the regularization anchor actually used.
    """
    T = D.shape[0]
    G = D @ D.T
    mean_s2 = float(np.mean(np.diag(G)))
    K_reg = G + lam * mean_s2 * np.eye(T)
    D_white = np.linalg.solve(K_reg, D)
    orig_norm = np.linalg.norm(D, axis=1)
    white_norm = np.linalg.norm(D_white, axis=1)
    scale = np.where(white_norm > 1e-12, orig_norm / white_norm, 1.0)
    D_out = D_white * scale[:, None]
    final_norm = np.linalg.norm(D_out, axis=1)
    ratio = np.where(orig_norm > 1e-12, final_norm / orig_norm, 1.0)
    diag = {"mean_s2": mean_s2, "row_norm_ratio_median": float(np.median(ratio)),
            "row_norm_ratio_p99": float(np.percentile(ratio, 99))}
    return D_out, diag


def rank1_remove(D: np.ndarray) -> np.ndarray:
    """Strip the top right-singular (gene-space) direction of the FINAL
    (T x G) delta matrix, preserving each row's L2 norm. Per competitor memo
    (2026-09-02): pds_cosine 0.6518->0.6829 on their construction, jac
    unchanged, fid -0.0013; between-row pairwise similarity 0.0747->0.0215.
    Rank-2+ removal and full row-whitening were both tested WORSE there --
    rank-1 only, norm-preserved, is the claim. Distinct from anti_share
    (removes the literal row MEAN, order-0) and from gram_deflate (removes
    top ROW-space/target-similarity eigen-directions of D@D.T, which
    monotonically lost PDS in our own 2026-08-30 ladder because those
    directions carried genuine large-effect signal like RPL/RPS) -- this
    removes the top GENE-space (right-singular) direction of D itself, a
    single, more targeted shared-pattern removal.
    """
    D0 = D.copy()
    row_norms = np.linalg.norm(D0, axis=1)
    _, _, Vt = np.linalg.svd(D0, full_matrices=False)
    v1 = Vt[0]
    D1 = D0 - np.outer(D0 @ v1, v1)
    new_norms = np.linalg.norm(D1, axis=1)
    scale = np.where(new_norms > 1e-12, row_norms / new_norms, 1.0)
    return D1 * scale[:, None]


def quantile_match(D: np.ndarray, real_abs_lfc: np.ndarray) -> np.ndarray:
    """Map predicted |D|'s quantiles onto the real |lfc| distribution's
    quantiles, preserving sign and leaving exact zeros untouched (2026-09-03,
    user's approach 3, a generalization of the bound-clip: clip hard-caps the
    top quantiles at one fixed threshold; this reshapes the WHOLE nonzero
    magnitude distribution to match the real one's actual shape). Monotonic
    within the nonzero population, so it should preserve PDS's rank structure
    much like clip did, while conserving more information than a hard clip.
    `real_abs_lfc`: 1-D array of |log2FC| values from the real DE table
    (this line's full de.parquet, all tested pairs -- not just significant
    ones, for a robust empirical distribution).
    """
    sign = np.sign(D)
    mag = np.abs(D)
    nonzero = mag > 0
    out = np.zeros_like(D)
    if not nonzero.any():
        return out
    flat = mag[nonzero]
    order = np.argsort(flat)
    ranks = np.empty_like(order, dtype=np.float64)
    ranks[order] = np.arange(1, len(order) + 1)
    quantiles = (ranks - 0.5) / len(order)
    real_sorted = np.sort(real_abs_lfc)
    probe = (np.arange(1, len(real_sorted) + 1) - 0.5) / len(real_sorted)
    mapped = np.interp(quantiles, probe, real_sorted)
    out[nonzero] = sign[nonzero] * mapped
    return out


def bound_anchor_target(real_abs_lfc: np.ndarray, bound: float, mult: float) -> np.ndarray:
    """Rescale the real |lfc| distribution's SHAPE so its p99 lands at
    `mult * bound` (2026-09-04, user's bound-anchored qmatch proposal).
    Separates shape (from the best available real |lfc| proxy -- here the
    harness line's own de.parquet, i.e. an actual measured perturb-seq
    distribution, not a same-pipeline-derived one like Orion's delta) from
    scale (anchored to the context-specific NTC-guide bound, the same
    real-data-derived quantity clip uses). `quantile_match(D, this)` then
    hard-clip's benefit (context-specific, real-data scale) with qmatch's
    (order-preserving reshaping of the whole nonzero population, not just
    the tail).
    """
    real_p99 = float(np.percentile(real_abs_lfc, 99))
    if real_p99 <= 0:
        return real_abs_lfc
    scale = (mult * bound) / real_p99
    return real_abs_lfc * scale


def build_delta_matrix(cfg: dict, targets: list[str], sources: dict, genes: list[str],
                       gene_pos: dict, ctrl_X: np.ndarray, weights: dict) -> tuple[np.ndarray, np.ndarray]:
    n_genes = len(genes)
    sources = donor_svd({s: dict(d) for s, d in sources.items()}, targets, cfg["donor_svd_k"])

    if cfg["combine"] == "blend":
        D, covered = combine_blend(targets, sources, n_genes, CONSERVED_ALPHA)
    else:
        D, covered = combine_vote(targets, sources, n_genes, weights)

    # self-gene positions are ignored by the renderer; zero them so the linear
    # deflation ops below are not driven by the (large) self-KD entry.
    for i, t in enumerate(targets):
        gi = gene_pos.get(t)
        if gi is not None:
            D[i, gi] = 0.0

    D = ctrl_cov_deflate(D, ctrl_X, cfg["ctrl_cov_k"])
    D, as_diag = anti_share(D, ANTISHARE_LAMBDA)
    if SVD_V8 is not None and SVD_COEF > 0:
        D = D - SVD_COEF * (D @ SVD_V8.T) @ SVD_V8
    if RANK1_REMOVE:
        D = rank1_remove(D)
    D_before = D.copy()
    D = gram_deflate(D, cfg["gram_deflate_k"])
    D = norm_restore(D_before, D, cfg["norm_restore"])
    D_raw = np.clip(D, *CLIP)                       # full-amplitude, pre-shrink
    D = np.clip(D * SHRINKAGE, *CLIP)
    return D, covered, D_raw, as_diag


# ------------------------------------------------------------------------ render
def build_prediction(real: ad.AnnData, targets: list[str], genes: list[str], gene_pos: dict,
                     D: np.ndarray, self_log2fc: dict, seed: int, analytic_match: bool,
                     resample_frac: float = 0.0) -> ad.AnnData:
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                       dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    ntc_bulk = ntc_X.sum(axis=0)
    ntc_bulk_cpm = ntc_bulk / max(ntc_bulk.sum(), 1.0) * 1e6

    rng_master = np.random.default_rng(seed)
    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl

    for i, pert in enumerate(targets):
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self[gi] = False

        downstream = D[i]
        modified = base.astype(np.float64).copy()
        modified[:, non_self] *= 2.0 ** downstream[non_self][None, :]

        if gi is not None:
            pcl = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
            pcl = np.clip(pcl, *v4.SELF_LOG2FC_CLIP)
            modified[:, gi] = base[:, gi] * (2.0 ** pcl)

        original_total = base.sum(axis=1)
        new_total = modified.sum(axis=1)
        modified *= np.where(new_total > 0, original_total / np.maximum(new_total, 1e-12), 1.0)[:, None]
        final = stochastic_round(modified, rng)

        if analytic_match and n > 0:
            realized = final.sum(axis=0).astype(np.float64)
            realized_cpm = realized / max(realized.sum(), 1.0) * 1e6
            tgt_cpm = ntc_bulk_cpm.copy()
            tgt_cpm[non_self] *= 2.0 ** downstream[non_self]
            tgt_cpm = tgt_cpm / tgt_cpm.sum() * 1e6
            corr = np.where(realized_cpm > 1e-9, tgt_cpm / realized_cpm, 1.0)
            corr = np.clip(corr, 0.2, 5.0)
            if gi is not None:
                corr[gi] = 1.0
            m2 = final.astype(np.float64) * corr[None, :]
            ot, nt = final.sum(axis=1), m2.sum(axis=1)
            m2 *= np.where(nt > 0, ot / np.maximum(nt, 1e-12), 1.0)[:, None]
            final = stochastic_round(m2, rng)

        # "resample_mix" (2026-09-01, competitor memo): for the top
        # resample_frac genes BY |PREDICTED EFFECT| (this target's own row of
        # D -- a confidence proxy, per the |z|-stratified sign-accuracy
        # precedent in reports/zband_real_responsiveness.md /
        # coexpression_sign_predict.md), redistribute that gene's EXISTING
        # group total across cells via uniform multinomial (reuses
        # sparsity_release.release_sparsity unchanged -- same mechanism,
        # different selection criterion: top-|D| here vs conserved_score
        # there). Column sums are preserved EXACTLY by construction, so the
        # group mean (what PDS/MSE read) is untouched; only cell-to-cell
        # dispersion for the selected genes changes, which is what the DE
        # significance call (n_pred/FID/REACH/JAC) reads. The bottom
        # (1-resample_frac) genes are left completely untouched ("parametric
        # rule", unchanged). This is independent of z-ramp (which amplifies
        # magnitude to cross the BH line) -- this only rearranges cells.
        if resample_frac > 0 and n > 0:
            row_scores = np.abs(downstream)
            ns = non_self
            if ns.any():
                thresh = np.percentile(row_scores[ns], 100 * (1 - resample_frac))
                final, _called = release_sparsity(final, row_scores, ns, rng, min_conservation=thresh)

        rows.append(final)
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.int64)
    return ad.AnnData(X=X, obs=pd.DataFrame({"target_gene": target_col}),
                      var=pd.DataFrame(index=genes))


# -------------------------------------------------------------------------- main
def main() -> None:
    LINE = sys.argv[1]
    SEEDS = [int(s) for s in sys.argv[2].split(",")]
    CFG_ARGS = sys.argv[3:]
    OUT_ROOT = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "pds_topline"
    REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
    BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"

    analytic_match = os.environ.get("PDS_TOPLINE_NO_ANALYTIC") != "1"
    source_names = SOURCE3 if os.environ.get("PDS_TOPLINE_SOURCE3") == "1" else LINE_SOURCES[LINE]

    weights_env = os.environ.get("PDS_TOPLINE_WEIGHTS", "")
    if weights_env == "equal":
        weights = {s: 1.0 for s in source_names}
    else:
        wpath = Path(weights_env) if weights_env else REPO_ROOT / "reports" / f"pds_topline_weights_{LINE}.json"
        if wpath.exists():
            weights = json.loads(wpath.read_text())["weights"]
        else:
            print(f"[{LINE}] no weights file at {wpath}; using equal weights")
            weights = {s: 1.0 for s in source_names}
    print(f"[{LINE}] analytic_match={analytic_match}  sources={source_names}")
    print(f"[{LINE}] weights={ {s: round(weights.get(s, 1.0), 4) for s in source_names} }")

    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    real = ad.read_h5ad(REAL_PATH)
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    _, _z, self_log2fc = compute_signals_ensembl(genes, targets)

    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ctrl_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask],
                        dtype=np.float64)

    print(f"[{LINE}] loading {len(source_names)} sources for {len(targets)} targets...")
    sources = load_sources(source_names, targets, genes, axis_pos, pseudo_count=PSEUDO_COUNT)
    report_coverage(LINE, targets, sources)

    # actual per-target n_real from this line's real DE (harness diagnostic only)
    real_n_real = {}
    real_abs_lfc = None
    de_path = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "de.parquet"
    if de_path.exists():
        de = pd.read_parquet(de_path)
        real_n_real = de[de["p_adj"] < 0.05].groupby("target").size().to_dict()
        real_abs_lfc = de["log2_fold_change"].abs().to_numpy()
        real_abs_lfc = real_abs_lfc[real_abs_lfc > 0]

    qmatch_shape_lfc = real_abs_lfc
    if QMATCH_SHAPE_LINE and QMATCH_SHAPE_LINE != LINE:
        shape_de_path = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / QMATCH_SHAPE_LINE / "de.parquet"
        shape_de = pd.read_parquet(shape_de_path)
        qmatch_shape_lfc = shape_de["log2_fold_change"].abs().to_numpy()
        qmatch_shape_lfc = qmatch_shape_lfc[qmatch_shape_lfc > 0]
        print(f"[{LINE}] qmatch shape source overridden -> {QMATCH_SHAPE_LINE} "
              f"(cross-line leak check, n={qmatch_shape_lfc.size})", flush=True)

    mean_c = ctrl_X.mean(0)
    var_c = ctrl_X.var(0)
    ntc_bulk = ctrl_X.sum(0)
    ntc_cpm_axis = ntc_bulk / max(ntc_bulk.sum(), 1.0) * 1e6
    base_gate_axis = ntc_cpm_axis >= zr.GATE_CPM_MIN

    # NTC-guide |lfc| bound: p99 |log2FC| explainable by control-only sampling
    # noise alone (random 400-vs-400 control splits). Top teams reportedly
    # keep their rendered |lfc| p99 within ~0.86-0.97x this; ours (pre-clip)
    # runs ~3.4x it. Computed once per line (line-level, not per-config).
    lfc_bound_line = zr.ntc_interguide_lfc_bound(ctrl_X, base_gate_axis, np.random.default_rng(ZRAMP_SEED + 99))
    print(f"[{LINE}] NTC-guide |lfc| bound (p99, control-only noise) = {lfc_bound_line:.4f}", flush=True)

    def n_pred_vec(Dmat: np.ndarray, seed: int) -> np.ndarray:
        rng = np.random.default_rng(seed)
        out = np.zeros(len(targets))
        for i, t in enumerate(targets):
            gi = gene_pos.get(t)
            g = base_gate_axis.copy()
            if gi is not None:
                g[gi] = False
            gidx = np.flatnonzero(g)
            if gidx.size == 0:
                continue
            r_g, p_g = zr.nb_from_moments(mean_c[gidx], var_c[gidx])
            padj = zr.simulate_padj(Dmat[i, gidx], r_g, p_g, rng)
            out[i] = int((padj < 0.05).sum())
        return out

    all_rows = []
    for cfg_str in CFG_ARGS:
        cfg = parse_cfg(cfg_str)
        out_dir = OUT_ROOT / cfg["name"]
        out_dir.mkdir(parents=True, exist_ok=True)
        print(f"[{LINE}/{cfg['name']}] {cfg}  shrink={SHRINKAGE} zramp={ZRAMP}")
        D, covered, D_raw, as_diag = build_delta_matrix(cfg, targets, sources, genes, gene_pos, ctrl_X, weights)
        if ANTISHARE_LAMBDA != 0.0:
            print(f"  anti_share(lambda={ANTISHARE_LAMBDA}): norm_drift median={as_diag['norm_drift_median']:.4f} "
                  f"p99={as_diag['norm_drift_p99']:.4f}", flush=True)
        zdiag = {}
        if ZRAMP:
            print("  estimating per-target n_real (full-amplitude) ...", flush=True)
            n_real_est = n_pred_vec(D_raw, ZRAMP_SEED)
            print(f"  n_real_est mean={n_real_est.mean():.1f} median={np.median(n_real_est):.0f}", flush=True)
            D, zdiag = zr.zramp_delta_matrix(D, targets, gene_pos, ctrl_X, n_real_est,
                                             zr.ZRampParams(select_mode=ZSEL_MODE, lfc_exponent=ZSEL_LFC_EXP,
                                                            call_frac=ZSEL_CALL_FRAC),
                                             ZRAMP_SEED)
            print(f"  zramp: n_hat_mean={zdiag['n_hat_mean']:.1f} k_sel_mean={zdiag['k_selected_mean']:.1f} "
                  f"null_gate={zdiag['null_gate']} lfc_p99={zdiag['lfc_p99']:.3f} "
                  f"bound={zdiag['lfc_bound']:.3f} ratio={zdiag['lfc_p99_ratio']:.3f}", flush=True)
        lfc_p99_preclip = float(np.percentile(np.abs(D), 99))
        if LFC_CLIP_MULT > 0:
            clip_val = LFC_CLIP_MULT * lfc_bound_line
            D = np.clip(D, -clip_val, clip_val)
            lfc_p99_postclip = float(np.percentile(np.abs(D), 99))
            print(f"  lfc_clip(mult={LFC_CLIP_MULT}): bound={lfc_bound_line:.4f} clip_val={clip_val:.4f}  "
                  f"|D| p99 {lfc_p99_preclip:.4f} -> {lfc_p99_postclip:.4f} "
                  f"(ratio {lfc_p99_preclip/lfc_bound_line:.2f} -> {lfc_p99_postclip/lfc_bound_line:.2f})", flush=True)
        qmatch_target_p99 = np.nan
        if QMATCH and qmatch_shape_lfc is not None:
            p99_pre_q = float(np.percentile(np.abs(D), 99))
            if QMATCH_MODE == "bound_anchor":
                qtarget = bound_anchor_target(qmatch_shape_lfc, lfc_bound_line, QMATCH_BOUND_MULT)
            else:
                qtarget = qmatch_shape_lfc
            qmatch_target_p99 = float(np.percentile(qtarget, 99))
            D = quantile_match(D, qtarget)
            p99_post_q = float(np.percentile(np.abs(D), 99))
            print(f"  qmatch(mode={QMATCH_MODE}, bound_mult={QMATCH_BOUND_MULT}): |D| p99 "
                  f"{p99_pre_q:.4f} -> {p99_post_q:.4f}  target p99={qmatch_target_p99:.4f} "
                  f"(bound={lfc_bound_line:.4f})", flush=True)
        n_pred_final = n_pred_vec(D, ZRAMP_SEED + 7)
        nr = np.array([real_n_real.get(t, 0) for t in targets], dtype=float)
        print(f"  n_pred mean={n_pred_final.mean():.1f}  n_real mean={nr.mean():.1f}  "
              f"sum(n_pred)/sum(n_real)={n_pred_final.sum() / max(nr.sum(), 1):.3f}")
        print(f"  {int((~covered).sum())}/{len(targets)} targets -> panel-mean fallback; "
              f"|D| mean={np.abs(D).mean():.4f} p99={np.percentile(np.abs(D), 99):.4f}")
        for seed in SEEDS:
            rtb.check_disk(f"{LINE}/{cfg['name']}/seed{seed}")
            pred = build_prediction(real, targets, genes, gene_pos, D, self_log2fc, seed, analytic_match,
                                    resample_frac=RESAMPLE_FRAC)
            pred_path = out_dir / f"pred_s{seed}.h5ad"
            pred.write_h5ad(pred_path)
            scored = score_against_bundle(f"s{seed}", pred_path, REAL_PATH, BUNDLE_DIR, out_dir)
            pred_path.unlink()
            run_dir = out_dir / f"run_s{seed}"
            raw_mse = rtb.read_raw_mse(run_dir)
            raw_mse.update(read_raw_extra(run_dir))
            if run_dir.exists():
                shutil.rmtree(run_dir)
            row = {"line": LINE, "config": cfg["name"], "seed": seed, **cfg,
                   "analytic_match": analytic_match, "shrink": SHRINKAGE, "zramp": ZRAMP,
                   "antishare_lambda": ANTISHARE_LAMBDA,
                   "as_norm_drift_median": as_diag["norm_drift_median"],
                   "as_norm_drift_p99": as_diag["norm_drift_p99"],
                   "resample_frac": RESAMPLE_FRAC,
                   "rank1_remove": RANK1_REMOVE, "zsel_mode": ZSEL_MODE,
                   "zsel_lfc_exp": ZSEL_LFC_EXP, "zsel_call_frac": ZSEL_CALL_FRAC,
                   "lfc_clip_mult": LFC_CLIP_MULT, "lfc_bound_line": lfc_bound_line,
                   "lfc_p99_preclip": lfc_p99_preclip, "qmatch": QMATCH,
                   "qmatch_mode": QMATCH_MODE if QMATCH else "off",
                   "qmatch_bound_mult": QMATCH_BOUND_MULT if QMATCH else np.nan,
                   "qmatch_target_p99": qmatch_target_p99,
                   "n_pred_mean": float(n_pred_final.mean()),
                   "n_real_mean": float(nr.mean()),
                   "n_pred_over_n_real": float(n_pred_final.sum() / max(nr.sum(), 1)),
                   "zr_n_hat_mean": zdiag.get("n_hat_mean", np.nan),
                   "zr_k_sel_mean": zdiag.get("k_selected_mean", np.nan),
                   "zr_null_gate": zdiag.get("null_gate", np.nan),
                   "zr_lfc_p99": zdiag.get("lfc_p99", np.nan),
                   "zr_lfc_p99_base": zdiag.get("lfc_p99_base", np.nan),
                   "zr_lfc_bound": zdiag.get("lfc_bound", np.nan),
                   "zr_lfc_p99_ratio": zdiag.get("lfc_p99_ratio", np.nan),
                   "zr_lfc_p99_base_ratio": zdiag.get("lfc_p99_base_ratio", np.nan),
                   **raw_mse}
            for m in SCORE_METRICS:
                sub = scored[scored["metric"] == m]
                if len(sub):
                    row[m] = float(sub["from_replicate"].iloc[0])
            # memo-2 process rule: all 6 required metrics or the row is
            # discarded -- never silently adopt a partial result (this is how
            # the MSE=0.0000-looks-fine incident happened).
            missing = [m for m in REQUIRED_METRICS
                      if m not in row or row[m] is None or (isinstance(row[m], float) and np.isnan(row[m]))]
            if missing:
                print(f"  [REJECTED] seed={seed}: missing {missing} -- harness must measure all 6 "
                      f"metrics, discarding this row (not appended to ladder csv)", flush=True)
                continue
            all_rows.append(row)
            print(f"  seed={seed} pds={row.get('pds_cosine'):.4f} avg={row.get('avg_score'):.4f} "
                  f"nmae={row.get('de_wilcoxon_lfc_nmae'):.4f} "
                  f"mse_capped_raw={row.get('expr_mse_unbiased_capped_raw')} "
                  f"mse_raw={row.get('expr_mse_unbiased_raw')}", flush=True)

    ladder_cols = ["line", "config", "seed", "name", "combine", "donor_svd_k", "ctrl_cov_k",
                   "gram_deflate_k", "norm_restore", "analytic_match", "shrink", "zramp",
                   "antishare_lambda", "as_norm_drift_median", "as_norm_drift_p99", "resample_frac",
                   "rank1_remove", "zsel_mode", "zsel_lfc_exp", "zsel_call_frac",
                   "lfc_clip_mult", "lfc_bound_line", "lfc_p99_preclip", "qmatch",
                   "qmatch_mode", "qmatch_bound_mult", "qmatch_target_p99",
                   "n_pred_mean", "n_real_mean", "n_pred_over_n_real",
                   "zr_n_hat_mean", "zr_k_sel_mean", "zr_null_gate",
                   "zr_lfc_p99", "zr_lfc_p99_base", "zr_lfc_bound",
                   "zr_lfc_p99_ratio", "zr_lfc_p99_base_ratio",
                   "pds_cosine", "avg_score", "de_wilcoxon_lfc_nmae",
                   "de_wilcoxon_direction_fidelity_yield_raw", "de_wilcoxon_direction_reach_raw",
                   "de_wilcoxon_sig_jaccard", "expr_mse_unbiased_capped_norm",
                   "expr_mse_unbiased_raw", "expr_mse_unbiased_capped_raw",
                   "expr_mse_unbiased_capped_norm_raw", "expr_distance_unbiased_raw",
                   "de_wilcoxon_lfc_nmae_rawagg", "pds_cosine_rawagg",
                   "de_wilcoxon_direction_fidelity_yield_raw_rawagg",
                   "de_wilcoxon_direction_reach_raw_rawagg", "de_wilcoxon_sig_jaccard_rawagg"]
    df = pd.DataFrame(all_rows).reindex(columns=ladder_cols)
    tag = "_".join(c.split(":")[0] for c in CFG_ARGS)
    tag = tag if len(tag) <= 100 else f"{len(CFG_ARGS)}cfgs"
    out_csv = REPO_ROOT / "reports" / f"pds_topline_{LINE}_{tag}.csv"
    header = not out_csv.exists()
    df.to_csv(out_csv, mode="a", header=header, index=False)
    # also append to the single consolidated ladder csv -- but never blindly
    # append a mismatched schema (that's exactly how pds_topline_ladder.csv
    # silently went 26-col -> 39-col mid-file and broke pd.read_csv on the
    # z-ramp rows; memo-2 process rule: a schema drift is a hole too).
    # Never blindly append a mismatched schema (memo-2 process rule) -- but
    # also never hard-crash a long-running sweep over it (that happened once:
    # ladder.csv -> ladder_v2.csv -> v2 ALSO drifted after a later column was
    # added, and the old 2-level fallback just raised). Content-addressed
    # instead: the filename is keyed off a hash of the exact header, so a
    # matching schema always finds (or creates) its own file, permanently,
    # with no "give up" case.
    this_header = ",".join(ladder_cols)
    import hashlib
    header_hash = hashlib.sha1(this_header.encode()).hexdigest()[:8]
    base_ladder = REPO_ROOT / "reports" / "pds_topline_ladder.csv"
    if base_ladder.exists():
        with open(base_ladder) as f:
            base_header = f.readline().rstrip("\n")
    else:
        base_header = None
    if base_header == this_header:
        ladder_csv = base_ladder
    else:
        ladder_csv = REPO_ROOT / "reports" / f"pds_topline_ladder_{header_hash}.csv"
        if base_header is not None:
            print(f"  [SCHEMA DRIFT] {base_ladder} header does not match current ladder_cols "
                  f"-- NOT appending (would silently corrupt the file for pd.read_csv). "
                  f"Writing to {ladder_csv.name} instead (content-hash-addressed, stable "
                  f"across future runs with this exact schema).", flush=True)
    df.to_csv(ladder_csv, mode="a", header=not ladder_csv.exists(), index=False)
    print(f"written {out_csv} (+ appended {ladder_csv})")


if __name__ == "__main__":
    main()
