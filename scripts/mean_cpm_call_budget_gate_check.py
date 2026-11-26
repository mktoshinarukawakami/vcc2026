"""Mean-of-CPM call-budget gating check (2026-09-24 user spec).

NEW design, structurally different from the paused hard-cap (both prior
attempts failed because they couldn't suppress significance while
preserving the group mean -- one changed pseudobulk directly, the other
left a mean-shift that Wilcoxon still detected). Now that the two IPF
moments are decoupled (`dual_moment_emitter.render_dual_moment`'s
`D_pseudobulk` param), this design splits which target gets zeroed:

  top-N (by confidence):     pseudobulk delta UNCHANGED, CPM delta UNCHANGED
  everything else:           pseudobulk delta UNCHANGED, CPM delta = 0

Zeroing ONLY the CPM-target delta for non-top-N genes means their rendered
per-cell CPM profile matches the control baseline exactly -- Wilcoxon
should see no distributional difference, so they should not be called
significant. Pseudobulk (hence PDS/MSE) is NEVER touched, on ANY gene.

Rationale (FID spec): F_p = k / max(n_pred, n_real). At n_pred >> n_real
(production calls ~62% of the panel), F_p degenerates to "sign accuracy of
the WHOLE called set" -- FID~=0.50 (measured 0.504) is barely above chance
because most called genes are noise. Capping n_pred toward n_real directly
targets this.

Confidence ranking: cross-source sign-agreement fraction (post donor-SVD,
same `sv` dict `vote_weight_sweep.build_D_variant` computes internally,
replicated here) times |delta| (of the FINAL D, i.e. what's actually
rendered). Promoter-neighbour genes are FORCE-INCLUDED in top-N regardless
of rank (per user instruction).

This script is the CHEAP GATING CHECK ONLY (single N=600, production
scale, current self-best D, no reference needed):
  1. n_pred drops toward N -- DECISIVE. If it does not, the whole line is
     dead (would mean zeroing the CPM target still leaves a detectable
     distributional signal somehow).
  2. pseudobulk unchanged (cosine >=0.9999 vs the lambda=0/no-cap baseline)
  3. IPF converges on all 3 contexts

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 \
     OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     uv run --no-sync python scripts/mean_cpm_call_budget_gate_check.py
"""
from __future__ import annotations

import gc
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import build_vcc_submission_v4 as v4  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
from build_v11_dualmoment_render import render_context, control_moments  # noqa: E402
from dual_moment_emitter import desired_profile  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from vcc2026.de.recompute import compute_de_vcc2026_batched  # noqa: E402

TAG = "ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom"
SEED = 111101
PC = 1e5
BASE_SHRINK = 0.6
PB_AMPLITUDE_ABS = 0.2
CPM_AMPLITUDE_ABS = 1.0  # gating check only -- isolate this axis, matches yakisoba not the unconfirmed 1.2
N_TOP = 600
ALPHA_SIG = 0.05
CONTROLS_DIR = REPO / "data" / "external" / "vcc_2026_controls"
OUT_DIR = REPO / "data" / "interim" / "npred_check"


def to_ens_factory(sym2ens):
    def to_ens(t):
        return t.split(".")[0] if str(t).startswith("ENSG") else sym2ens.get(t)
    return to_ens


def build_source_agreement(targets, target_ens, genes, gene_pos, axis, axis_pos, cfg):
    """Replicates vote_weight_sweep.build_D_variant's source-loading +
    donor_svd step (same 3 sources: orion HCT116/HEK293T, K562-GWPS) to get
    per-source, per-(target,gene) values BEFORE fusion, for computing
    cross-source sign agreement. Returns (n_targets, n_genes) agreement
    fraction in [0,1] (0 where no source covers)."""
    # K562-GWPS's own delta table is Ensembl-keyed -- production's `targets`
    # (perts, from pert_counts.csv) are gene SYMBOLS, unlike the harness's
    # real.var_names/obs.target_gene (already Ensembl), which is why the
    # original build_D_variant's `rpt.load_sources(..., targets, ...)`
    # pattern (no target_ens) works there but not here. Look up by
    # target_ens, then remap back to symbol keys to match hct/hek's
    # convention (their `_remap` already returns symbol-keyed dicts).
    k562_by_ens = rpt.load_sources(["replogle_K562gwps"], target_ens, genes, axis_pos,
                                   pseudo_count=PC)["replogle_K562gwps"]
    k562 = {targets[i]: k562_by_ens[e] for i, e in enumerate(target_ens) if e in k562_by_ens}
    print(f"  K562-GWPS coverage: {len(k562)}/{len(targets)} targets", flush=True)
    arrs = brt.load_orion_delta_arrays(pseudo_count=PC)
    posh = {t: i for i, t in enumerate(arrs["HCT116"][0])}
    posk = {t: i for i, t in enumerate(arrs["HEK293T"][0])}
    hct = {e: arrs["HCT116"][1][posh[e]].astype(np.float64) for e in target_ens if e in posh}
    hek = {e: arrs["HEK293T"][1][posk[e]].astype(np.float64) for e in target_ens if e in posk}
    del arrs
    gc.collect()
    e2i = {e: i for i, e in enumerate(target_ens)}
    loc2ax = np.array([axis_pos.get(g, -1) for g in genes])
    ok = loc2ax >= 0

    def _remap(canon):
        out = {}
        for e, arr in canon.items():
            v = np.zeros(len(genes))
            v[ok] = arr[loc2ax[ok]]
            out[targets[e2i[e]]] = v
        return out

    sources = {"orion_HCT116": _remap(hct), "orion_HEK293T": _remap(hek), "replogle_K562gwps": k562}
    sv = rpt.donor_svd({s: dict(d) for s, d in sources.items()}, targets, cfg["donor_svd_k"])

    T, G = len(targets), len(genes)
    agreement = np.zeros((T, G))
    for i, t in enumerate(targets):
        vecs = [sv[s][t] for s in sv if t in sv[s]]
        if not vecs:
            continue
        st = np.stack(vecs)
        sg = np.sign(st)
        win = np.sign(sg.sum(0))
        agree = (sg == win[None, :]) & (win[None, :] != 0)
        agreement[i] = agree.mean(0)  # fraction of covering sources that agree with the majority
    return agreement


def n_pred_from_de(de_df: pd.DataFrame) -> dict:
    sig = de_df[de_df["p_adj"] < ALPHA_SIG]
    sig = sig[sig["target"] != sig["feature"]]
    per_t = sig.groupby("target").size()
    return dict(median=float(per_t.median()) if len(per_t) else 0.0,
               mean=float(per_t.mean()) if len(per_t) else 0.0)


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    sym2ens = load_symbol_to_ensembl_reference()
    to_ens = to_ens_factory(sym2ens)
    gtf = parse_gtf_genes(GTF)
    cfg = rpt.parse_cfg("pc:vote:4:20:0:none")

    genes = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    gene_pos = {g: i for i, g in enumerate(genes)}
    target_ens = [to_ens(t) for t in perts]
    t_pos = {t: i for i, t in enumerate(perts)}

    D_by_ctx = {}
    for c in ("A", "B", "C"):
        D_by_ctx[c] = np.load(REPO / "data" / "interim" / f"v11_D_final_{c}_{TAG}.npy")
    print(f"D matrices loaded, contexts A/B/C", flush=True)

    print("computing source agreement (cross-source sign consensus)...", flush=True)
    agreement = build_source_agreement(perts, target_ens, genes, gene_pos, axis, axis_pos, cfg)

    print("computing promoter-neighbour force-include set...", flush=True)
    # neighbour_pairs' `panel` arg is (symbol, ENSEMBL, gene_idx) -- it uses
    # the ensembl field to look up the GTF. Production's `genes` are symbols
    # (unlike the harness's already-Ensembl real.var_names), so this needs
    # an explicit sym2ens translation per entry -- passing (g, g, i) here
    # (symbol standing in for ensembl) silently failed every GTF lookup,
    # which is why 0 pairs were found on the first attempt.
    panel = [(g, sym2ens.get(g, g), i) for i, g in enumerate(genes)]
    pairs_df = neighbour_pairs({t: to_ens(t) for t in perts}, panel, gtf, mode="tss")
    prom_force = set()
    for r in pairs_df.to_dict("records"):
        # gene_pos is symbol-keyed -- use r["neighbour"] (symbol), not
        # r["neighbour_ens"] (which gene_pos would never match here).
        if r["target"] in t_pos and r["neighbour"] in gene_pos:
            prom_force.add((t_pos[r["target"]], gene_pos[r["neighbour"]]))
    print(f"  {len(prom_force)} promoter-neighbour (target,gene) pairs force-included", flush=True)

    # top-N mask per target, using context A's D for the ranking score
    # (|delta| combined with agreement) -- gating check only, ranking
    # methodology can be refined once the mechanism itself is confirmed.
    D_rank = D_by_ctx["A"]
    T, G = D_rank.shape
    keep_mask = np.zeros((T, G), dtype=bool)
    for i, t in enumerate(perts):
        gi = gene_pos.get(t)
        score = agreement[i] * np.abs(D_rank[i])
        if gi is not None:
            score = score.copy()
            score[gi] = np.inf  # always keep the target's own gene
        order = np.argsort(-score)
        top = order[:N_TOP]
        keep_mask[i, top] = True
    for ti, gi in prom_force:
        keep_mask[ti, gi] = True
    print(f"mean genes kept per target: {keep_mask.sum(axis=1).mean():.1f} (target N={N_TOP})", flush=True)

    print("computing self_log2fc (orion-pooled)...", flush=True)
    self_log2fc, _d, _z = v4.compute_signals(genes, perts)

    de_dfs = {}
    pb_check = {}
    for ctx in ("A", "B", "C"):
        ctrl = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
        assert list(ctrl.var_names) == genes
        ctrl_X = ctrl.X.tocsr()

        D_full = D_by_ctx[ctx]
        D_cpm_capped = D_full.copy()
        if ctx == "A":
            D_cpm_capped[~keep_mask] = 0.0
        else:
            # same top-N logic, this context's own D for ranking (still same
            # agreement fractions -- those are per-target cross-source
            # consensus, context-independent)
            km = np.zeros((T, G), dtype=bool)
            for i, t in enumerate(perts):
                gi = gene_pos.get(t)
                score = agreement[i] * np.abs(D_full[i])
                if gi is not None:
                    score = score.copy()
                    score[gi] = np.inf
                order = np.argsort(-score)
                km[i, order[:N_TOP]] = True
            for ti, gii in prom_force:
                km[ti, gii] = True
            D_cpm_capped[~km] = 0.0

        pb_ratio = PB_AMPLITUDE_ABS / BASE_SHRINK
        cpm_ratio = CPM_AMPLITUDE_ABS / BASE_SHRINK
        print(f"[{ctx}] rendering (cpm_amp={CPM_AMPLITUDE_ABS} capped-to-N{N_TOP}, "
              f"pb_amp={PB_AMPLITUDE_ABS} full D)...", flush=True)
        rng_master = np.random.default_rng(SEED)
        X, reuse = render_context(ctx, ctrl_X, D_cpm_capped, perts, genes, gene_pos, self_log2fc, rng_master,
                                  cpm_amplitude=cpm_ratio, pseudobulk_amplitude=pb_ratio, D_pseudobulk=D_full)
        print(f"[{ctx}] rendered {X.shape}, nnz={X.nnz} -- IPF converged OK", flush=True)

        if ctx == "A":
            # check 2: pseudobulk invariance -- realized pseudobulk (depth
            # -weighted pooled CPM) vs the INTENDED pb target (computed from
            # D_full, UNCAPPED, exactly what was requested regardless of
            # the CPM-side cap)
            ntc_dense = np.asarray(ctrl_X.todense(), dtype=np.int64)
            mean_p_base, bulk_p_base = control_moments(ntc_dense)
            del ntc_dense
            realized_pb = np.zeros((len(perts), len(genes)))
            intended_pb = np.zeros((len(perts), len(genes)))
            for i, t in enumerate(perts):
                block = X[i * 400:(i + 1) * 400].toarray().astype(np.float64)
                pooled = block.sum(axis=0)
                realized_pb[i] = pooled / max(pooled.sum(), 1.0) * 1e6
                gi = gene_pos.get(t)
                d_row = D_full[i].copy()
                if gi is not None:
                    d_row[gi] = self_log2fc.get(t, 0.0)
                d_pb = pb_ratio * d_row
                clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
                intended_pb[i] = desired_profile(bulk_p_base, d_pb, clip=clip_pb) * 1e6
            cos_pb = np.array([
                np.dot(realized_pb[i], intended_pb[i]) /
                (np.linalg.norm(realized_pb[i]) * np.linalg.norm(intended_pb[i]) + 1e-30)
                for i in range(len(perts))
            ])
            print(f"[{ctx}] pseudobulk invariance: cosine min={cos_pb.min():.6f} median={np.median(cos_pb):.6f}",
                  flush=True)
            pb_check["cos_min"] = float(cos_pb.min())
            pb_check["cos_median"] = float(np.median(cos_pb))

            de_out = OUT_DIR / f"de_pred_cpmbudget_N{N_TOP}_{ctx}.parquet"
            tgt_col = [p for p in perts for _ in range(400)]
            pred = ad.AnnData(X=X, obs=pd.DataFrame({"target_gene": tgt_col}), var=pd.DataFrame(index=genes))
            del X
            gc.collect()
            combined = ad.concat([pred, ad.AnnData(X=ctrl_X, obs=pd.DataFrame({"target_gene": "non-targeting"},
                                                                              index=ctrl.obs_names),
                                                    var=pd.DataFrame(index=genes))],
                                 join="outer", index_unique="-")
            del pred
            gc.collect()
            print(f"[{ctx}] combined {combined.shape}, computing DE (3 batches)...", flush=True)
            de_pl = compute_de_vcc2026_batched(combined, groupby="target_gene", control="non-targeting",
                                               n_batches=3, seed=0)
            de_df = de_pl.to_pandas()
            de_df.to_parquet(de_out)
            de_dfs[ctx] = de_df
            del combined
        else:
            del X
        gc.collect()

    stats = n_pred_from_de(de_dfs["A"])
    print(f"\nn_pred after CPM-budget cap (context A): median={stats['median']:.1f} mean={stats['mean']:.1f} "
          f"(target N={N_TOP})", flush=True)

    out = REPO / "reports" / "mean_cpm_call_budget_gate_check.md"
    verdict = "DECISIVE PASS -- n_pred dropped toward N" if stats["median"] < 2000 else \
        "DECISIVE FAIL -- n_pred did NOT drop meaningfully, abandon this line"
    out.write_text(
        f"# Mean-of-CPM call-budget gating check: N={N_TOP} (2026-09-24)\n\n"
        f"Production scale, context A DE re-scored against real official control "
        f"(contexts B/C rendered only, to confirm IPF convergence).\n\n"
        f"- mean genes kept per target (top-N + promoter force-include): "
        f"{keep_mask.sum(axis=1).mean():.1f}\n"
        f"- n_pred (context A, median): {stats['median']:.1f} (target N={N_TOP})\n"
        f"- pseudobulk invariance: cosine min={pb_check.get('cos_min', float('nan')):.6f} "
        f"median={pb_check.get('cos_median', float('nan')):.6f}\n"
        f"- IPF convergence: contexts A/B/C all rendered without error\n\n"
        f"**{verdict}**\n"
    )
    print(f"\nwritten {out}", flush=True)


if __name__ == "__main__":
    main()
