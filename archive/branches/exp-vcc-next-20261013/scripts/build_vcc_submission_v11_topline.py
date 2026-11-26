"""VCC2026 submission v11 (2026-08-30) -- PDS-topline backbone, official panel.

Per explicit user instruction: reproduce the construction multiple top-team
notes converge on (weighted sign vote + donor-side SVD + control-covariance
removal + analytic bulk-match render), submit ONE slot.

Coverage reality (reports/pds_topline_official_panel_coverage.md): of the 6
sources the notes name, only 3 supply any delta on the official 300 panel --
orion HCT116 (300/300), orion HEK293T (300/300), replogle K562-GWPS-bulk
(271/300). The other 3 (replogle RPE1, nadig Jurkat, nadig HepG2) are
essential-gene-only screens: 0/300. No genome-wide version of any of them was
ever produced. Per the user's contingency instruction they switch from
"delta supply" to "structure estimation only": each contributes its top-4
gene-space SVD directions to a deflation of the combined 300xG delta, and does
NOT enter the vote or the panel-mean fallback.

Pipeline (shrinkage 1.0, NO Gram deflate, NO norm restore, Poisson-free
stochastic rounding kept):
  1. delta-suppliers  = {HCT116, HEK293T, K562-GWPS} on the official 18533 axis
  2. donor-side SVD-4 on each supplier's own (covered-target x gene) matrix
  3. weighted sign vote across the 3 suppliers; weights re-learned by LOO-CV on
     the official panel (reports/pds_topline_weights_official.json) -- MANDATORY,
     the harness weights are not transferable
  4. structure deflation: project out the (orthonormalised) top-4 gene-space
     directions of each of replogle RPE1 / nadig Jurkat / nadig HepG2's full
     screen matrix (12 directions) from the voted 300xG delta
  5. per context A/B/C: control-covariance removal k=20 (that context's real
     control cells: CPM -> log1p -> mean-centre -> top-20 right singular vectors,
     projected out of every delta row), then clip to (-3, 3)
  6. analytic bulk-match render: bootstrap 400 real control cells / pert (no
     replacement), 2**delta multiply, per-cell total restore, stochastic round,
     one gene-wise correction so the group mean CPM equals ntc_bulk_cpm*2**delta,
     re-round. Self-gene: self_log2fc (orion-pooled, unchanged) + per-cell SD.

CLI: uv run --no-sync python scripts/build_vcc_submission_v11_topline.py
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
from build_vcc_submission_v9_3src_gwps import build_3source_deltas, check_delta_matrix_variance  # noqa: E402
from renderer_no_poisson import stochastic_round  # noqa: E402
from renderer_pds_topline import (  # noqa: E402
    anti_share, bound_anchor_target, combine_vote, combine_vote_agreement_shrink, ctrl_cov_deflate, donor_svd,
    quantile_match, rank1_remove,
)
from source_delta import load_source_delta  # noqa: E402
from sparsity_release import release_sparsity  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402
import zramp_inflation as zr  # noqa: E402

import json  # noqa: E402
import os  # noqa: E402

WEIGHT_MODE = os.environ.get("V11_WEIGHTS", "learned")  # "learned" | "equal"
NO_STRUCT = os.environ.get("V11_NO_STRUCT") == "1"  # skip essential-source structure deflation
ABLATE_ONLY = os.environ.get("V11_ABLATE_ONLY") == "1"  # save D matrices then stop (no render)
SHRINKAGE = float(os.environ.get("V11_SHRINK", "1.0"))  # amplitude scale on the final delta
ZRAMP = os.environ.get("V11_ZRAMP") == "1"  # z-ramp inflation (expression-mean lift to restore n_pred)
ZRAMP_SEED = 424242
ANTISHARE_LAMBDA = float(os.environ.get("V11_ANTISHARE", "0"))  # anti_share() lambda; 0 = off
RESAMPLE_FRAC = float(os.environ.get("V11_RESAMPLE_FRAC", "0"))  # resample_mix top-X% |D| frac; 0 = off
RANK1_REMOVE = os.environ.get("V11_RANK1_REMOVE") == "1"
ZSEL_MODE = os.environ.get("V11_ZSEL_MODE", "cheapest")  # zramp select_mode: cheapest|score
ZSEL_LFC_EXP = float(os.environ.get("V11_ZSEL_LFC_EXP", "0.30"))
ZSEL_CALL_FRAC = float(os.environ.get("V11_ZSEL_CALL_FRAC", "0.557"))
LFC_CLIP_MULT = float(os.environ.get("V11_LFC_CLIP_MULT", "0"))  # clip |D| to this x the NTC-guide bound; 0=off
# 2026-09-08: absolute reference-side pseudo-count shrinkage (pseudocount_shrinkage.py),
# applied at source-load time to all 3 delta suppliers. Harness sweep
# (reports/pseudocount_shrinkage_sweep.csv) found pc in {3e4, 1e5} both open
# the MSE-raw gate (0.984 -> ~0.93) AND lift PDS, with clip still required.
PSEUDO_COUNT = float(os.environ.get("V11_PSEUDO_COUNT", "0"))
# 2026-09-29 user spec: source-agreement filter at the vote step only --
# 0.0 (default) is a no-op (reproduces combine_vote exactly, every prior
# build unaffected). A nonzero value swaps in combine_vote_agreement_shrink
# at the given shrink_rate, changing ONLY the vote mechanism; every
# downstream step (self-gene zero, ctrl_cov_deflate, SHRINKAGE multiply,
# z-ramp, clip, promoter override) is untouched, deliberately reusing this
# exact pipeline rather than a hand-rebuilt one (see the CD4/houji-cha
# construction, which skipped ctrl_cov_deflate and SHRINKAGE by using a
# lighter standalone helper instead -- a real confound flagged after the
# fact, not repeated here).
VOTE_AGREEMENT_SHRINK = float(os.environ.get("V11_VOTE_AGREEMENT_SHRINK", "0.0"))
QMATCH = os.environ.get("V11_QMATCH") == "1"  # quantile-match |D| to a target |lfc| distribution
# 2026-09-04 (user's bound-anchored qmatch, second-round fix): "orion" (the
# 2026-09-03 design) mapped both shape AND scale from Orion's own delta over
# the official panel -- scale was wrong (cross-dataset proxy), real-LB
# regressed (Overall 0.06643 < clip1.0's 0.07949). "bound_anchor" keeps only
# the harness real |lfc| SHAPE (Jurkat+RPE1 pooled -- best available real
# perturb-seq template, panel-mismatched but cell-line-transferable per the
# 2026-09-04 cross-line harness check) and re-anchors SCALE to the same
# context-specific NTC-guide bound clip uses (the thing that worked).
QMATCH_MODE = os.environ.get("V11_QMATCH_MODE", "orion")  # orion|bound_anchor
QMATCH_BOUND_MULT = float(os.environ.get("V11_QMATCH_BOUND_MULT", "1.0"))
CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"
WEIGHTS_PATH = REPO_ROOT / "reports" / "pds_topline_weights_official.json"
_SHRINK_TAG = f"_shrink{SHRINKAGE:g}" if SHRINKAGE != 1.0 else ""
_STRUCT_TAG = "_nostruct" if NO_STRUCT else ""
_ZRAMP_TAG = "_zramp" if ZRAMP else ""
_ANTISHARE_TAG = f"_as{ANTISHARE_LAMBDA:g}" if ANTISHARE_LAMBDA != 0.0 else ""
_RESAMPLE_TAG = f"_rs{RESAMPLE_FRAC:g}" if RESAMPLE_FRAC != 0.0 else ""
_RANK1_TAG = "_rank1" if RANK1_REMOVE else ""
_ZSEL_TAG = f"_zsel{ZSEL_MODE}{ZSEL_LFC_EXP:g}f{ZSEL_CALL_FRAC:g}" if ZSEL_MODE != "cheapest" else ""
_CLIP_TAG = f"_clip{LFC_CLIP_MULT:g}" if LFC_CLIP_MULT != 0.0 else ""
_QMATCH_TAG = (f"_qmba{QMATCH_BOUND_MULT:g}" if QMATCH_MODE == "bound_anchor" else "_qm") if QMATCH else ""
_PC_TAG = f"_pc{PSEUDO_COUNT:g}" if PSEUDO_COUNT != 0.0 else ""
_RATIO_TAG = f"_r{os.environ.get('V11_WEIGHTS_RATIO', '2:1:1').replace(':', '-')}" if WEIGHT_MODE == "ratio" else ""
_VOTEAGREE_TAG = f"_voteagree{VOTE_AGREEMENT_SHRINK:g}" if VOTE_AGREEMENT_SHRINK != 0.0 else ""
DONOR_SVD_K = int(os.environ.get("V11_DONOR_SVD_K", "4"))
_DSVD_TAG = f"_dsvd{DONOR_SVD_K}" if DONOR_SVD_K != 4 else ""
OUT_ROOT = REPO_ROOT / "data" / "interim" / f"vcc_submission_v11_topline_{WEIGHT_MODE}{_RATIO_TAG}{_STRUCT_TAG}{_SHRINK_TAG}{_ZRAMP_TAG}{_ANTISHARE_TAG}{_RESAMPLE_TAG}{_RANK1_TAG}{_ZSEL_TAG}{_CLIP_TAG}{_QMATCH_TAG}{_PC_TAG}{_VOTEAGREE_TAG}{_DSVD_TAG}"
CELLS_PER_PERT = 400
STRUCT_K = 4
CTRL_COV_K = 20
CLIP = (-3.0, 3.0)
SEED = 111101
STRUCT_SOURCES = [("replogle", "RPE1"), ("nadig", "Jurkat"), ("nadig", "HepG2")]


def structure_dirs(genes, sym2ens, axis_pos, k=STRUCT_K):
    """Top-k gene-space SVD directions (on the official axis) of each essential
    source's full screen delta matrix. Returns an orthonormal (m x G) basis."""
    local_to_axis = np.array([axis_pos.get(sym2ens.get(g), -1) if sym2ens.get(g) else -1 for g in genes])
    valid = local_to_axis >= 0
    all_dirs = []
    for dataset, line in STRUCT_SOURCES:
        d = load_source_delta(dataset, line, "none")  # {ens_target: vec on canonical axis}
        rows = []
        for arr in d.values():
            a = np.asarray(arr, dtype=np.float64)
            la = np.zeros(len(genes))
            la[valid] = a[local_to_axis[valid]]
            rows.append(la)
        M = np.stack(rows)
        M = M - M.mean(axis=0, keepdims=True)
        _, s, Vt = np.linalg.svd(M, full_matrices=False)
        kk = min(k, Vt.shape[0])
        all_dirs.append(Vt[:kk])
        print(f"  {dataset} {line}: {M.shape[0]} targets, top-{kk} sv "
              f"{np.round(s[:kk] / s.sum(), 3)} of spectrum")
    B = np.vstack(all_dirs)                      # (m, G)
    Q, _ = np.linalg.qr(B.T)                     # (G, m) orthonormal columns
    print(f"  structure basis: {B.shape[0]} raw dirs -> {Q.shape[1]} orthonormal")
    return Q.T                                   # (m, G)


def build_prediction(genes, perts, contexts_data, self_log2fc, D_by_ctx, seed, resample_frac=0.0):
    gene_pos = {g: i for i, g in enumerate(genes)}
    rng_master = np.random.default_rng(seed)
    pieces, ctx_labels, tgt_labels = [], [], []
    reuse_stats = {}

    for ctx, ctrl_X in contexts_data.items():
        n_ctrl = ctrl_X.shape[0]
        D = D_by_ctx[ctx]
        ntc_bulk = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
        ntc_bulk_cpm = ntc_bulk / max(ntc_bulk.sum(), 1.0) * 1e6
        cell_use = np.zeros(n_ctrl, dtype=np.int64)

        for i, pert in enumerate(perts):
            rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
            idx = rng.choice(n_ctrl, size=CELLS_PER_PERT, replace=False)
            cell_use[idx] += 1
            base = ctrl_X[idx].toarray().astype(np.float64)
            gi = gene_pos.get(pert)
            non_self = np.ones(len(genes), dtype=bool)
            if gi is not None:
                non_self[gi] = False

            downstream = D[i]
            modified = base.copy()
            modified[:, non_self] *= 2.0 ** downstream[non_self][None, :]
            if gi is not None:
                pcl = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=CELLS_PER_PERT)
                pcl = np.clip(pcl, *v4.SELF_LOG2FC_CLIP)
                modified[:, gi] = base[:, gi] * (2.0 ** pcl)

            ot = base.sum(axis=1)
            nt = modified.sum(axis=1)
            modified *= np.where(nt > 0, ot / np.maximum(nt, 1e-12), 1.0)[:, None]
            final = stochastic_round(modified, rng)

            # analytic bulk match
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
            ot2, nt2 = final.sum(axis=1), m2.sum(axis=1)
            m2 *= np.where(nt2 > 0, ot2 / np.maximum(nt2, 1e-12), 1.0)[:, None]
            final = stochastic_round(m2, rng)

            # resample_mix (see renderer_pds_topline.build_prediction for the
            # full mechanism docstring) -- top resample_frac genes BY |D[i]|
            # get their existing group total redistributed across cells via
            # uniform multinomial (sparsity_release.release_sparsity),
            # preserving the column sum exactly; bottom genes untouched.
            if resample_frac > 0:
                row_scores = np.abs(downstream)
                if non_self.any():
                    thresh = np.percentile(row_scores[non_self], 100 * (1 - resample_frac))
                    final, _called = release_sparsity(final, row_scores, non_self, rng, min_conservation=thresh)

            # 2026-09-08 memory fix: counts are small (<< 2**31); int32 halves
            # the sparse `data` array vs the default int64. On the 25GB WSL box
            # the int64 pieces + vstack's COO intermediate + .tocsr() peaked
            # ~40GB and OOM-killed the write. int32 + direct-CSR vstack + freeing
            # `pieces` keeps peak ~13GB. Values are unchanged (exact int cast).
            pieces.append(sp.csr_matrix(final.astype(np.int32)))
            ctx_labels += [ctx] * CELLS_PER_PERT
            tgt_labels += [pert] * CELLS_PER_PERT

        reuse_stats[ctx] = {"n_ctrl": int(n_ctrl), "total_draws": int(cell_use.sum()),
                            "cells_used_gt1x": int((cell_use > 1).sum()), "max_reuse": int(cell_use.max())}
        print(f"context {ctx} done. reuse: {reuse_stats[ctx]}", flush=True)

    import gc
    X = sp.vstack(pieces, format="csr")
    pieces.clear()
    gc.collect()
    print(f"vstacked prediction: {X.shape}, {X.nnz} nnz, {X.data.nbytes / 1e9:.1f}GB data", flush=True)
    obs = pd.DataFrame({"target_gene": tgt_labels, "context": ctx_labels})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes)), reuse_stats


REPORT_NORM_STAGES = os.environ.get("V11_REPORT_NORM_STAGES") == "1"  # diagnostic only, no behavior change


def _norm_report(label: str, D: np.ndarray) -> None:
    """Print per-target (row) L2-norm percentiles -- additive diagnostic,
    gated behind V11_REPORT_NORM_STAGES, used to answer "before/after
    clip/shrink/z-ramp" pb-delta-norm questions without changing the
    pipeline itself."""
    if not REPORT_NORM_STAGES:
        return
    n = np.linalg.norm(D, axis=1)
    med = float(np.median(n))
    print(f"  [norm-report] {label}: p10={np.percentile(n,10):.4f} p50={med:.4f} "
          f"p90={np.percentile(n,90):.4f} p99={np.percentile(n,99):.4f} "
          f"max={n.max():.4f} max/median={n.max()/max(med,1e-12):.2f}", flush=True)


def main() -> None:
    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)
    print(f"{n_genes} genes, {len(perts)} official targets")

    wj = json.loads(WEIGHTS_PATH.read_text())
    if WEIGHT_MODE == "learned":
        weights = wj["weights"]
    elif WEIGHT_MODE == "ratio":
        # 2026-09-14: harness vote-weight sweep (reports/k562_gwps_health.md,
        # reports/vote_weight_sweep.csv) found the equal-weight 3-source vote
        # underperforms EITHER pure source alone -- Orion HCT116/HEK293T are
        # the same platform/protocol (highly correlated, effectively one
        # source double-counted), so equal weighting gives Orion 2/3 and
        # K562-GWPS 1/3, backwards from solo sign-accuracy. K562:HCT116:HEK293T
        # ratio (default 2:1:1, i.e. K562=0.5) was the config that raised NMAE
        # AND did not drop PDS on both harness lines.
        ratio = os.environ.get("V11_WEIGHTS_RATIO", "2:1:1")
        rk, rh, re_ = (float(x) for x in ratio.split(":"))
        tot = rk + rh + re_
        weights = {"K562": rk / tot, "HCT116": rh / tot, "HEK293T": re_ / tot}
    else:
        weights = dict(wj["equal_weights"])
    print(f"weight mode={WEIGHT_MODE}  vote weights: { {k: round(v, 4) for k, v in weights.items()} }  "
          f"(cv learned={wj['cv_pds_learned']:.4f} equal={wj['cv_pds_equal']:.4f})")

    sym2ens = load_symbol_to_ensembl_reference()
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

    print("\ncomputing self_log2fc (orion-pooled, unchanged from all prior designs)...")
    self_log2fc, _d, _z = v4.compute_signals(genes, perts)

    print(f"\nbuilding 3 delta-supplier sources (HCT116, HEK293T, K562-GWPS)"
          f"{f', reference pseudo_count={PSEUDO_COUNT:g}' if PSEUDO_COUNT else ''}...")
    sources = build_3source_deltas(perts, genes, sym2ens, axis_pos, pseudo_count=PSEUDO_COUNT)
    sources = {f"{'K562' if k == 'K562' else k}": v for k, v in sources.items()}
    for s, d in sources.items():
        print(f"  {s}: {len(d)}/{len(perts)} targets covered")

    qmatch_target_dist = None
    qmatch_shape_lfc = None
    if QMATCH and QMATCH_MODE == "orion":
        # 2026-09-03 user directive: do NOT quantile-match to the harness's
        # real |lfc| distribution (Jurkat/RPE1 essential-gene panels) --
        # verified substantially different at the tail from the OFFICIAL
        # panel (transcription/chromatin factors): harness median=0.130
        # p90=0.413 p99=0.963 vs orion-on-official-panel (|delta|<=3,
        # removing a confirmed epsilon-blowup artifact affecting ~24% of raw
        # entries) median=0.139 p90=0.703 p99=2.129 -- p99 differs ~2.2x.
        # Map to Orion's own delta distribution over the ACTUAL 300-target
        # panel instead (per the user's alternative 2) -- a real
        # experimental measurement for these specific genes, even though not
        # from context A/B/C themselves. SUPERSEDED by "bound_anchor" below
        # after this design regressed on real-LB (Overall 0.06643).
        qraw = np.concatenate([np.abs(v) for s in ("HCT116", "HEK293T") for v in sources[s].values()])
        qmatch_target_dist = qraw[(qraw > 0) & (qraw <= 3.0)]
        print(f"\nqmatch target distribution: orion HCT116+HEK293T on official panel, "
              f"|delta|<=3 filtered ({qmatch_target_dist.size}/{qraw.size} kept, "
              f"{(qraw.size - qmatch_target_dist.size) / qraw.size * 100:.1f}% dropped as epsilon-blowup) -- "
              f"median={np.median(qmatch_target_dist):.4f} p90={np.percentile(qmatch_target_dist, 90):.4f} "
              f"p99={np.percentile(qmatch_target_dist, 99):.4f}")
    elif QMATCH and QMATCH_MODE == "bound_anchor":
        # 2026-09-04: shape from the harness's real |lfc| distributions
        # (Jurkat+RPE1 pooled, de.parquet -- the best available REAL
        # perturb-seq |lfc| shape reference we have, even though it's over
        # a different, essential-gene panel than the official 300-target
        # TF/chromatin-factor panel). Scale is NOT taken from here -- it is
        # re-anchored per-context below to the NTC-guide bound (real,
        # context-specific, panel-independent -- the same quantity clip
        # uses). Pooled across both lines (not per-context/cell-line
        # matched) because the 2026-09-04 harness cross-line check showed
        # the shape transfers reasonably between lines, and pooling avoids
        # an asymmetric choice for context C (cell line unmatched/unknown).
        shape_vals = []
        for line in ["Jurkat", "RPE1"]:
            de_path = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / line / "de.parquet"
            de = pd.read_parquet(de_path)
            v = de["log2_fold_change"].abs().to_numpy()
            shape_vals.append(v[v > 0])
        qmatch_shape_lfc = np.concatenate(shape_vals)
        print(f"\nqmatch shape source: harness real |lfc| (Jurkat+RPE1 pooled, n={qmatch_shape_lfc.size}) "
              f"-- median={np.median(qmatch_shape_lfc):.4f} p90={np.percentile(qmatch_shape_lfc, 90):.4f} "
              f"p99={np.percentile(qmatch_shape_lfc, 99):.4f}; scale will be re-anchored per-context to "
              f"{QMATCH_BOUND_MULT:g}x the NTC-guide bound, not to this distribution's own p99.")

    print(f"\ndonor-side SVD-{DONOR_SVD_K} per supplier...")
    sources = donor_svd({s: dict(d) for s, d in sources.items()}, perts, DONOR_SVD_K)

    if VOTE_AGREEMENT_SHRINK != 0.0:
        print(f"\nweighted sign vote + source-agreement shrink (rate={VOTE_AGREEMENT_SHRINK:g}) "
              f"across the 3 suppliers...")
        D, covered = combine_vote_agreement_shrink(perts, sources, n_genes, weights, VOTE_AGREEMENT_SHRINK)
    else:
        print("\nweighted sign vote across the 3 suppliers...")
        D, covered = combine_vote(perts, sources, n_genes, weights)
    print(f"  {int((~covered).sum())}/{len(perts)} targets -> panel-mean fallback")
    for i, t in enumerate(perts):
        gi = gene_pos.get(t)
        if gi is not None:
            D[i, gi] = 0.0
    _norm_report("0_raw_vote (self-gene zeroed, before ctrl_cov_deflate/anti_share/clip/shrink/zramp)", D)

    if NO_STRUCT:
        print("\n[ablation] V11_NO_STRUCT=1 -- skipping essential-source structure deflation")
    else:
        print(f"\nstructure deflation from essential sources {STRUCT_SOURCES}...")
        Sdirs = structure_dirs(genes, sym2ens, axis_pos, STRUCT_K)
        before = np.percentile(np.abs(D), 99)
        D_pre = D.copy()
        D = D - (D @ Sdirs.T) @ Sdirs
        rn_pre = np.linalg.norm(D_pre, axis=1)
        rn_post = np.linalg.norm(D, axis=1)
        row_cos = (D_pre * D).sum(1) / np.maximum(rn_pre * rn_post, 1e-12)
        print(f"  |D| p99 {before:.4f} -> {np.percentile(np.abs(D), 99):.4f}; "
              f"row-norm retained median {np.median(rn_post / np.maximum(rn_pre, 1e-12)):.3f}; "
              f"row cos(pre,post) median {np.median(row_cos):.4f}")

    print("\nloading real context control cells...")
    contexts_data, D_by_ctx = {}, {}
    zramp_diag = {}
    for ctx in ["A", "B", "C"]:
        a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(a.var_names) == genes
        contexts_data[ctx] = a.X.tocsr()
        cx = np.asarray(contexts_data[ctx].todense(), dtype=np.float64)
        Dc = ctrl_cov_deflate(D.copy(), cx, CTRL_COV_K)
        Dc, as_diag = anti_share(Dc, ANTISHARE_LAMBDA)
        if ANTISHARE_LAMBDA != 0.0:
            print(f"    anti_share(lambda={ANTISHARE_LAMBDA}): norm_drift median={as_diag['norm_drift_median']:.4f} "
                  f"p99={as_diag['norm_drift_p99']:.4f}")
        if RANK1_REMOVE:
            Dc = rank1_remove(Dc)
        D_raw = np.clip(Dc, *CLIP)                       # full-amplitude, pre-shrink
        D_by_ctx[ctx] = np.clip(Dc * SHRINKAGE, *CLIP)
        print(f"  context {ctx}: {a.shape}  ctrl-cov-{CTRL_COV_K} deflated, "
              f"|D| p99={np.percentile(np.abs(D_by_ctx[ctx]), 99):.4f}")
        _norm_report(f"1_post_ctrlcov_antishare_ctx{ctx} (before clip)", Dc)
        _norm_report(f"2_post_clip_preshrink_ctx{ctx} (D_raw, full amplitude)", D_raw)
        _norm_report(f"3_post_shrink_clip_prezramp_ctx{ctx}", D_by_ctx[ctx])
        if ZRAMP:
            print(f"  context {ctx}: z-ramp inflation ...", flush=True)
            n_real_est = zr.n_pred_per_target(D_raw, perts, gene_pos, cx, ZRAMP_SEED)
            D_by_ctx[ctx], zd = zr.zramp_delta_matrix(
                D_by_ctx[ctx], perts, gene_pos, cx, n_real_est,
                zr.ZRampParams(select_mode=ZSEL_MODE, lfc_exponent=ZSEL_LFC_EXP, call_frac=ZSEL_CALL_FRAC),
                ZRAMP_SEED)
            n_pred_after = zr.n_pred_per_target(D_by_ctx[ctx], perts, gene_pos, cx, ZRAMP_SEED + 7)
            zramp_diag[ctx] = dict(n_real_est_mean=float(n_real_est.mean()),
                                   n_pred_after_mean=float(n_pred_after.mean()),
                                   k_sel_mean=zd["k_selected_mean"], null_gate=zd["null_gate"],
                                   lfc_p99=zd["lfc_p99"], lfc_p99_base=zd["lfc_p99_base"],
                                   lfc_bound=zd["lfc_bound"], lfc_p99_ratio=zd["lfc_p99_ratio"])
            print(f"    n_real_est={n_real_est.mean():.1f} -> n_pred_after={n_pred_after.mean():.1f}  "
                  f"k_sel={zd['k_selected_mean']:.1f}  null_gate={zd['null_gate']}  "
                  f"lfc_p99={zd['lfc_p99']:.3f} (base {zd['lfc_p99_base']:.3f}) bound={zd['lfc_bound']:.3f} "
                  f"ratio={zd['lfc_p99_ratio']:.2f}", flush=True)
            _norm_report(f"4_post_zramp_ctx{ctx} (before any final LFC_CLIP_MULT clip)", D_by_ctx[ctx])
        bound_ctx = None
        if LFC_CLIP_MULT > 0 or (QMATCH and QMATCH_MODE == "bound_anchor"):
            ntc_cpm_ctx = cx.sum(0) / max(cx.sum(), 1.0) * 1e6
            gate_ctx = ntc_cpm_ctx >= zr.GATE_CPM_MIN
            bound_ctx = zr.ntc_interguide_lfc_bound(cx, gate_ctx, np.random.default_rng(ZRAMP_SEED + 199))
        if LFC_CLIP_MULT > 0:
            clip_val = LFC_CLIP_MULT * bound_ctx
            p99_pre = float(np.percentile(np.abs(D_by_ctx[ctx]), 99))
            D_by_ctx[ctx] = np.clip(D_by_ctx[ctx], -clip_val, clip_val)
            p99_post = float(np.percentile(np.abs(D_by_ctx[ctx]), 99))
            print(f"    lfc_clip(mult={LFC_CLIP_MULT}): bound={bound_ctx:.4f} clip_val={clip_val:.4f}  "
                  f"|D| p99 {p99_pre:.4f} -> {p99_post:.4f} "
                  f"(ratio {p99_pre/bound_ctx:.2f} -> {p99_post/bound_ctx:.2f})", flush=True)
            _norm_report(f"5_final_post_lfcclip_ctx{ctx} (this is what gets saved)", D_by_ctx[ctx])
        if QMATCH and QMATCH_MODE == "orion" and qmatch_target_dist is not None:
            p99_pre_q = float(np.percentile(np.abs(D_by_ctx[ctx]), 99))
            D_by_ctx[ctx] = quantile_match(D_by_ctx[ctx], qmatch_target_dist)
            p99_post_q = float(np.percentile(np.abs(D_by_ctx[ctx]), 99))
            print(f"    qmatch(orion): |D| p99 {p99_pre_q:.4f} -> {p99_post_q:.4f} "
                  f"(target dist p99={np.percentile(qmatch_target_dist, 99):.4f})", flush=True)
        elif QMATCH and QMATCH_MODE == "bound_anchor" and qmatch_shape_lfc is not None:
            target_ctx = bound_anchor_target(qmatch_shape_lfc, bound_ctx, QMATCH_BOUND_MULT)
            p99_pre_q = float(np.percentile(np.abs(D_by_ctx[ctx]), 99))
            D_by_ctx[ctx] = quantile_match(D_by_ctx[ctx], target_ctx)
            p99_post_q = float(np.percentile(np.abs(D_by_ctx[ctx]), 99))
            print(f"    qmatch(bound_anchor, mult={QMATCH_BOUND_MULT:g}): bound={bound_ctx:.4f} "
                  f"target_p99={np.percentile(target_ctx, 99):.4f}  |D| p99 {p99_pre_q:.4f} -> {p99_post_q:.4f}",
                  flush=True)

    print("\nchecking delta-matrix degeneracy (context A)...")
    for p in check_delta_matrix_variance(D_by_ctx["A"], perts):
        print(" -", p)

    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    # 2026-10-01 bug fix: _VOTEAGREE_TAG was missing here, so a
    # V11_VOTE_AGREEMENT_SHRINK!=0.0 run silently collided with (and
    # overwrote) the plain-vote D_final .npy at the same pc/shrink/zramp/
    # clip settings -- caught when it clobbered mugi-cha's pc=3e5 D_final.
    tag = f"{WEIGHT_MODE}{_RATIO_TAG}{_STRUCT_TAG}{_SHRINK_TAG}{_ZRAMP_TAG}{_ANTISHARE_TAG}{_RESAMPLE_TAG}{_RANK1_TAG}{_ZSEL_TAG}{_CLIP_TAG}{_QMATCH_TAG}{_PC_TAG}{_VOTEAGREE_TAG}{_DSVD_TAG}"
    for c in ("A", "B", "C"):
        np.save(OUT_ROOT.parent / f"v11_D_final_{c}_{tag}.npy", D_by_ctx[c])
    if ABLATE_ONLY:
        print("\n[ablation] V11_ABLATE_ONLY -- D matrices saved, skipping render/write")
        return
    print("\n=== building prediction (v11 topline) ===")
    pred, reuse_stats = build_prediction(genes, perts, contexts_data, self_log2fc, D_by_ctx, seed=SEED,
                                         resample_frac=RESAMPLE_FRAC)
    print(pred)

    print("\n=== validating ===")
    problems = validate_submission(pred, genes, perts, reuse_stats, contexts_data)
    for p in problems:
        print(" -", p)

    out_path = OUT_ROOT / "prediction_v11_topline.h5ad"
    pred.write_h5ad(out_path)
    print(f"\nwritten {out_path}")

    hard = [p for p in problems if not p.startswith("[EXPECTED") and not p.startswith("[CHECK")]
    lines = [
        "# VCC2026 submission v11: PDS-topline backbone (official panel)\n",
        f"File: `{out_path}`\n",
        f"Shape: {pred.shape}\n",
        "Config: 3 delta-suppliers (HCT116+HEK293T+K562-GWPS) + donor-SVD-4 + "
        f"official-panel weighted sign vote ({ {k: round(v, 3) for k, v in weights.items()} }, "
        f"mode={WEIGHT_MODE}) + "
        + ("NO essential-source structure deflation (removed -- negligible, |dD|/|D| ~3%) + "
           if NO_STRUCT else
           f"structure deflation from RPE1/Jurkat/HepG2 (top-{STRUCT_K} gene-space dirs each) + ")
        + f"per-context control-covariance removal k={CTRL_COV_K} + "
        + ("z-ramp inflation (expression-mean lift, m<=2.5, monotone z-ramp) + " if ZRAMP else "")
        + "analytic bulk-match render. "
        f"shrinkage={SHRINKAGE}, NO Gram deflate, NO norm restore.\n",
    ]
    if ZRAMP and zramp_diag:
        lines.append("\n## z-ramp inflation diagnostics (per context)\n")
        for c, zd in zramp_diag.items():
            lines.append(f"- {c}: n_real_est {zd['n_real_est_mean']:.0f} -> n_pred_after "
                         f"{zd['n_pred_after_mean']:.0f}, k_sel {zd['k_sel_mean']:.0f}, "
                         f"null_gate {zd['null_gate']}, lfc_p99 {zd['lfc_p99']:.2f} "
                         f"(base {zd['lfc_p99_base']:.2f}), bound {zd['lfc_bound']:.2f}, "
                         f"ratio {zd['lfc_p99_ratio']:.2f}")
    lines.append("\n## HARD VALIDATION FAILURES\n" if hard else "\n## All hard validation checks PASSED\n")
    for p in hard:
        lines.append(f"- {p}")
    lines.append("\n## Informational\n")
    for p in problems:
        if p.startswith("[EXPECTED") or p.startswith("[CHECK"):
            lines.append(f"- {p}")
    (REPO_ROOT / "reports" / f"vcc_submission_v11_topline_{tag}_validation.md").write_text("\n".join(lines))
    print("\n".join(lines))


if __name__ == "__main__":
    main()
