"""Matched local-PDS veto test for cd4_bulk_w05 (2026-10-13 user spec, section E). Weight 0.5 only.

Harness: data/interim/eval_bundle_v2/{Jurkat,RPE1} (real held-out cells + bundle), scored with cell-eval2 like the
2026-09-27 check (scripts/pb_cd4_source_gate_check.py), from which this is copied. Differences from that check:
  - the candidate's pb D is the PARENT's pb construction with ONE change: the CD4 source added to the vote at
    weight 0.5 next to K562 3 / HCT116 1 / HEK293T 1 (the 9/27 check changed weights to 1:1:1:1 and used a
    different loader at the same time);
  - CD4 enters with the same processing as the other sources: CPM + absolute pseudocount shrinkage toward control
    (pc = the harness PC = 1e5), log2 ratio, remap to the local axis, donor SVD-4, vote, own-gene zero, ctrl-cov
    k=20, anti_share, clip, x0.6, z-ramp, clip, promoter override, anti_share 0.75 (pb).

Steps (stops early on failure):
  1. Parent re-run with the 9/27 code path and seed. Gate: |PDS - 9/27 value| <= 0.0002 on both lines
     (Jurkat 0.8472, RPE1 0.9157). If not, stop without computing any CD4 value.
  2. Equivalence check: this script's builder with CD4 OFF must reproduce build_D_variant('v5_k562w3') exactly.
  3. Candidate: CD4 weight 0.5, pb side only; CPM D identical to the parent's.
  Verdict: PASS iff dPDS_Jurkat >= -0.0005 and dPDS_RPE1 >= -0.0005 and mean dPDS >= 0. Else FAIL.
Extra diagnostics (recorded, never used to overturn a FAIL): sign changes on genes K562 does not measure, HCT116/HEK293T
ties decided by CD4, per-target direction change, harness pb delta_ratio, neighboring_gene_KD split.

CLI: CELLEVAL2_CMD=/home/user/vcc/.venv-ce/bin/cell-eval2 OMP_NUM_THREADS=12 MALLOC_ARENA_MAX=2 \
     /home/user/vcc/.venv/bin/python scripts/cd4_matched_veto.py
"""
from __future__ import annotations

import gc
import json
import os
import shutil
import sys
from pathlib import Path

os.environ.setdefault("PDS_TOPLINE_SOURCE3", "1")
os.environ.setdefault("PDS_TOPLINE_WEIGHTS", "equal")
os.environ.setdefault("PDS_TOPLINE_ZRAMP", "1")
os.environ.setdefault("PDS_TOPLINE_SHRINK", "0.6")
os.environ.setdefault("RENDERER_CTRLCOV_SOLVER", "svds")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import anndata as ad  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import zramp_inflation as zr  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
import build_evaluation_bundle as beb  # noqa: E402
import vote_weight_sweep as vws  # noqa: E402
from zramp_fast import zramp_delta_matrix_fast  # noqa: E402
from amplitude_mse_sweep import n_pred_vec  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402
from promoter_neighbour_override import parse_gtf_genes, neighbour_pairs, GTF  # noqa: E402
from vote_weight_sweep import build_D_variant  # noqa: E402
from dual_moment_emitter import render_dual_moment  # noqa: E402
from pseudocount_shrinkage import shrink_cpm_toward_control  # noqa: E402

SEED = 111101
PB_AMPLITUDE_RATIO = 0.2 / 0.6
CPM_AMPLITUDE = 1.0
ANTI_SHARE_LAMBDA = 0.75
CD4_WEIGHT = 0.5
PARENT_PDS_0927 = {"Jurkat": 0.8472, "RPE1": 0.9157}
REPRO_TOL = 0.0002
OUT = REPO / "experiments" / "cd4_bulk_w05"
CD4_PQ = REPO / "data" / "interim" / "marson_cd4t_pseudobulk_shrinkable.parquet"
CD4_NTC = REPO / "data" / "interim" / "marson_cd4t_pseudobulk_ntc_cpm_axis.npy"
CD4_DE = REPO / "data" / "raw" / "marson_cd4t" / "GWCD4i.DE_stats.h5ad"


def load_cd4(targets, target_ens, local_genes, axis_pos, pc):
    """{target label: delta on the local axis}; same recipe as load_gwps_bulk_k562(pseudo_count=pc)."""
    df = pd.read_parquet(CD4_PQ)
    ntc = np.load(CD4_NTC)
    canon = resolve_active_axis()
    canon_pos = {g: i for i, g in enumerate(canon.ensembl_ids)}
    l2c = np.array([canon_pos.get(g, -1) for g in local_genes])
    valid = l2c >= 0
    by_ens = {r.target_gene: r for r in df.itertuples(index=False)}
    out = {}
    for t, e in zip(targets, target_ens):
        r = by_ens.get(e)
        if r is None:
            continue
        cpm_t = shrink_cpm_toward_control(np.asarray(r.cpm_axis, dtype=np.float64), r.total_t, ntc, pc)
        arr = np.log2((cpm_t + 1e-9) / (ntc + 1e-9))
        v = np.zeros(len(local_genes))
        v[valid] = arr[l2c[valid]]
        out[t] = v
    return out


def build_D_v5(targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg, cd4=None, keep_sources=False):
    """Copy of vote_weight_sweep.build_D_variant('v5_k562w3') with an optional extra source `cd4`."""
    PC = vws.PC
    k562 = rpt.load_sources(["replogle_K562gwps"], targets, genes, axis_pos, pseudo_count=PC)["replogle_K562gwps"]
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
    weights = {"orion_HCT116": 1.0, "orion_HEK293T": 1.0, "replogle_K562gwps": 3.0}
    if cd4 is not None:
        sources["marson_cd4t"] = cd4
        weights["marson_cd4t"] = CD4_WEIGHT
    raw_sources = {s: {t: v.copy() for t, v in d.items()} for s, d in sources.items()} if keep_sources else None
    n_genes = len(genes)
    sv = rpt.donor_svd({s: dict(d) for s, d in sources.items()}, targets, cfg["donor_svd_k"])
    D, covered = rpt.combine_vote(targets, sv, n_genes, weights)
    for i, t in enumerate(targets):
        gi = gene_pos.get(t)
        if gi is not None:
            D[i, gi] = 0.0
    D = rpt.ctrl_cov_deflate(D, ctrl_X, cfg["ctrl_cov_k"])
    D, _ = rpt.anti_share(D, rpt.ANTISHARE_LAMBDA)
    D_before = D.copy()
    D = rpt.gram_deflate(D, cfg["gram_deflate_k"])
    D = rpt.norm_restore(D_before, D, cfg["norm_restore"])
    D_raw = np.clip(D, *rpt.CLIP)
    D = np.clip(D * rpt.SHRINKAGE, *rpt.CLIP)
    return D, D_raw, raw_sources


def finish(D, D_raw, targets, gene_pos, ctrl_X, mean_c, var_c, base_gate, lfc_bound, prom):
    n_real_est = n_pred_vec(D_raw, targets, gene_pos, mean_c, var_c, base_gate, rpt.ZRAMP_SEED)
    D_z, _ = zramp_delta_matrix_fast(D.copy(), targets, gene_pos, ctrl_X, n_real_est, zr.ZRampParams(), rpt.ZRAMP_SEED)
    Df = np.clip(D_z, -lfc_bound, lfc_bound)
    for ti, gi, dist in prom:
        Df[ti, gi] = -1.4 if dist <= 1000 else -0.7
    return Df


def score(real, REAL, BUNDLE, WORK, name, targets, genes, gene_pos, D_cpm, D_pb, self_log2fc):
    pred = render_dual_moment(real, targets, genes, gene_pos, D_cpm, self_log2fc, SEED,
                              cpm_amplitude=CPM_AMPLITUDE, pseudobulk_amplitude=PB_AMPLITUDE_RATIO, D_pseudobulk=D_pb)
    pp = WORK / f"pred_{name}.h5ad"
    pred.write_h5ad(pp)
    del pred
    gc.collect()
    scored = beb.score_against_bundle(name, pp, REAL, BUNDLE, WORK)
    s = scored[scored["metric"] == "pds_cosine"]
    val = float(s["from_replicate"].iloc[0]) if len(s) else float("nan")
    shutil.rmtree(WORK / f"run_{name}", ignore_errors=True)
    pp.unlink()
    return val, scored


def main():
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    cfg = rpt.parse_cfg("pc:vote:4:20:0:none")
    rpt.SHRINKAGE = 0.6
    rpt.SVD_V8, rpt.SVD_COEF = None, 0.0
    sym2ens = load_symbol_to_ensembl_reference()
    gtf = parse_gtf_genes(GTF)

    def to_ens(t):
        return t.split(".")[0] if str(t).startswith("ENSG") else sym2ens.get(t)

    res = {"parent": {}, "candidate": {}, "diag": {}}
    ctx = {}
    # ---------- step 1: parent re-run ----------
    for LINE in ("Jurkat", "RPE1"):
        REAL = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
        BUNDLE = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"
        WORK = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "cd4_matched_veto"
        WORK.mkdir(parents=True, exist_ok=True)
        real = ad.read_h5ad(REAL)
        genes = list(real.var_names)
        gene_pos = {g: i for i, g in enumerate(genes)}
        targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
        target_ens = [to_ens(t) for t in targets]
        t_pos = {t: i for i, t in enumerate(targets)}
        self_log2fc = brt.load_orion_self_log2fc(targets)
        ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
        ctrl_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
        mean_c, var_c = ctrl_X.mean(0), ctrl_X.var(0)
        base_gate = (ctrl_X.sum(0) / max(ctrl_X.sum(), 1.0) * 1e6) >= zr.GATE_CPM_MIN
        lfc_bound = zr.ntc_interguide_lfc_bound(ctrl_X, base_gate, np.random.default_rng(rpt.ZRAMP_SEED + 99))
        pairs_df = neighbour_pairs({t: to_ens(t) for t in targets}, [(g, g, i) for i, g in enumerate(genes)], gtf, mode="tss")
        prom = [(t_pos[r["target"]], gene_pos[r["neighbour_ens"]], r["dist"]) for r in pairs_df.to_dict("records")
                if r["target"] in t_pos and r["neighbour_ens"] in gene_pos]
        D, D_raw = build_D_variant("v5_k562w3", targets, target_ens, genes, gene_pos, ctrl_X, axis_pos, cfg)
        D_final = finish(D, D_raw, targets, gene_pos, ctrl_X, mean_c, var_c, base_gate, lfc_bound, prom)
        D_pb_parent, _ = rpt.anti_share(D_final, ANTI_SHARE_LAMBDA)
        prev = json.loads((OUT / "matched_veto.json").read_text()) if (OUT / "matched_veto.json").exists() else {}
        if os.environ.get("REUSE_PARENT_PDS") == "1" and LINE in prev.get("parent", {}):
            pds_p = float(prev["parent"][LINE])
            print(f"[{LINE}] parent PDS reused from the previous validated run: {pds_p:.5f}", flush=True)
        else:
            pds_p, _ = score(real, REAL, BUNDLE, WORK, "parent", targets, genes, gene_pos, D_final, D_pb_parent, self_log2fc)
        res["parent"][LINE] = pds_p
        print(f"[{LINE}] parent PDS {pds_p:.5f} (9/27: {PARENT_PDS_0927[LINE]})", flush=True)
        ctx[LINE] = dict(REAL=REAL, BUNDLE=BUNDLE, WORK=WORK, genes=genes, gene_pos=gene_pos, targets=targets,
                         target_ens=target_ens, self_log2fc=self_log2fc, ctrl_X=ctrl_X, mean_c=mean_c, var_c=var_c,
                         base_gate=base_gate, lfc_bound=lfc_bound, prom=prom, D=D, D_final=D_final, D_pb_parent=D_pb_parent)
        del real
        gc.collect()
    repro = {L: abs(res["parent"][L] - PARENT_PDS_0927[L]) for L in ctx}
    res["parent_repro_abs_err"] = repro
    if any(v > REPRO_TOL for v in repro.values()):
        res["verdict"] = "STOPPED: parent not reproduced within 0.0002; no CD4 value computed"
        (OUT / "matched_veto.json").write_text(json.dumps(res, indent=1, default=float))
        print(res["verdict"], repro, flush=True)
        return

    # ---------- steps 2-3 ----------
    for LINE, c in ctx.items():
        real = ad.read_h5ad(c["REAL"])
        D0, _, _ = build_D_v5(c["targets"], c["target_ens"], c["genes"], c["gene_pos"], c["ctrl_X"], axis_pos, cfg)
        eq = float(np.abs(D0 - c["D"]).max())
        Dp2, _ = build_D_variant("v5_k562w3", c["targets"], c["target_ens"], c["genes"], c["gene_pos"], c["ctrl_X"], axis_pos, cfg)
        self_diff = float(np.abs(Dp2 - c["D"]).max())  # parent builder vs itself (run-to-run float noise)
        tol = max(1e-10, 10 * self_diff)
        res["diag"].setdefault(LINE, {}).update(builder_equivalence_max_abs_diff=eq, parent_builder_self_rerun_max_abs_diff=self_diff,
                                               equivalence_tolerance=tol, D_abs_max=float(np.abs(c["D"]).max()))
        print(f"[{LINE}] builder equivalence (CD4 off vs build_D_variant): max|diff| {eq:.3g}; parent builder run twice: {self_diff:.3g}; tol {tol:.3g}", flush=True)
        if eq > tol:
            res["verdict"] = f"STOPPED: builder without CD4 differs from the parent path on {LINE} ({eq})"
            (OUT / "matched_veto.json").write_text(json.dumps(res, indent=1, default=float))
            print(res["verdict"], flush=True)
            return
        cd4 = load_cd4(c["targets"], c["target_ens"], c["genes"], axis_pos, vws.PC)
        D4, D4_raw, srcs = build_D_v5(c["targets"], c["target_ens"], c["genes"], c["gene_pos"], c["ctrl_X"], axis_pos,
                                      cfg, cd4=cd4, keep_sources=True)
        D4_final = finish(D4, D4_raw, c["targets"], c["gene_pos"], c["ctrl_X"], c["mean_c"], c["var_c"],
                          c["base_gate"], c["lfc_bound"], c["prom"])
        D_pb_cd4, _ = rpt.anti_share(D4_final, ANTI_SHARE_LAMBDA)
        pds_c, _ = score(real, c["REAL"], c["BUNDLE"], c["WORK"], "cd4w05", c["targets"], c["genes"], c["gene_pos"],
                         c["D_final"], D_pb_cd4, c["self_log2fc"])
        res["candidate"][LINE] = pds_c
        print(f"[{LINE}] candidate PDS {pds_c:.5f}  delta {pds_c - res['parent'][LINE]:+.5f}", flush=True)
        # diagnostics (not used for the verdict)
        P, C = c["D_pb_parent"], D_pb_cd4
        rel = float(np.linalg.norm(C - P) / np.linalg.norm(P))
        rowcos = np.array([float(P[i] @ C[i] / (np.linalg.norm(P[i]) * np.linalg.norm(C[i]) + 1e-30)) for i in range(len(P))])
        k5 = srcs["replogle_K562gwps"]
        hc, he = srcs["orion_HCT116"], srcs["orion_HEK293T"]
        k562_cov = np.array([t in k5 for t in c["targets"]])
        cd4_cov = np.array([t in cd4 for t in c["targets"]])
        n_tie, n_flip_k0 = 0, 0
        for i, t in enumerate(c["targets"]):
            if t not in cd4:
                continue
            kz = (k5[t] == 0) if t in k5 else np.ones(len(c["genes"]), bool)
            if t in hc and t in he:
                tie = kz & (np.sign(hc[t]) * np.sign(he[t]) < 0) & (cd4[t] != 0)
                n_tie += int(tie.sum())
            n_flip_k0 += int((kz & (np.sign(C[i]) != np.sign(P[i])) & (P[i] != 0)).sum())
        res["diag"][LINE].update(
            cd4_covered_targets=int(cd4_cov.sum()), k562_uncovered_targets=int((~k562_cov).sum()),
            k562_uncovered_and_cd4=int((~k562_cov & cd4_cov).sum()),
            pb_delta_ratio_fro=rel, rowcos_median=float(np.median(rowcos)), rowcos_p10=float(np.percentile(rowcos, 10)),
            rowcos_median_k562_uncovered=float(np.median(rowcos[~k562_cov])) if (~k562_cov).any() else None,
            hct_hek_ties_decided_by_cd4=n_tie, sign_changes_on_genes_k562_does_not_measure=n_flip_k0)
        del real
        gc.collect()
    d = {L: res["candidate"][L] - res["parent"][L] for L in ctx}
    res["delta_pds"] = d
    ok = d["Jurkat"] >= -0.0005 and d["RPE1"] >= -0.0005 and (d["Jurkat"] + d["RPE1"]) / 2 >= 0
    res["verdict"] = "PASS (heavy build still needs human confirmation)" if ok else "FAIL -> cd4_bulk_w05 closed_rejected"
    (OUT / "matched_veto.json").write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps(res, indent=1, default=float), flush=True)


if __name__ == "__main__":
    main()
