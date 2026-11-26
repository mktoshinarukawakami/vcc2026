"""LOCO c_agg measuring stick + items 2-6 (2026-10-03 user spec).

Replaces mse_proxy (withdrawn: scale-sensitive, no jackknife/budget
correction, confirmed structurally wrong-signed on 4/4 lines) with
c_agg = cos(eps_hat_flat, eps_true_flat) -- the user's own stated reason:
production MSE's numerator, while rho<1, collapses to approximately
1 - 2*sum(ehat.e)/sum(D), i.e. magnitude is already capped by `claim` and
the LOCAL quantity that tracks real-LB improvement is the ENERGY-NORMALIZED
alignment c_agg, not a raw squared-error ratio. c_agg is scale-invariant by
construction (a cosine), which also explains why mse_proxy's item (i)
(magnitude sweep) was structurally meaningless.

Reuses true_b/pred_b/self_mask/mse_proxy_and_agg from loco_mse_proxy.py
(same definitions, same pc=1e5 ground truth convention) -- only
mse_proxy_and_agg's c_agg/a outputs are used here, mse_proxy is ignored.

donor_svd(4) cost fix: stratify targets by pre-SVD combine_vote+anti_share
row-norm (proxy for effect strength) down to a 2000-target sample before
calling donor_svd -- verified against the un-stratified no-SVD recipe's
own c_agg (should closely agree) as a sanity check that the sample is
representative.

ctrl_cov_deflate(k=20) and z-ramp are NOT applied anywhere in this LOCO
recipe (neither the "baseline" nor any ablation) -- both require REAL
per-cell data (ctrl_cov_deflate) or actual IPF simulation (z-ramp) that
this pseudobulk-only, no-rendering exercise does not have access to for
arbitrary held-out lines. Their ablation rows are reported as "already
off, N/A" rather than faked.

CLI: uv run --no-sync python scripts/loco_cagg_suite.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import polars as pl

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402
import renderer_pds_topline as rpt  # noqa: E402
from pseudocount_shrinkage import shrink_cpm_toward_control  # noqa: E402
from loco_mse_proxy import (true_b, pred_b, self_mask, mse_proxy_and_agg,  # noqa: E402
                            GATE_CPM_MIN, EPS_LOG2, CLIP, LINES)

STRATIFY_N = 2000


def load_line_at_pc(ds: str, cl: str, ctx: str, pc: float):
    pb = pl.read_parquet(REPO / "data" / "processed" / ds / "pseudobulk.parquet")
    pb = pb.filter((pl.col("cell_line") == cl) & (pl.col("context") == ctx))
    ntc_row = pb.filter(pl.col("target_gene") == "non-targeting")
    ntc_counts = np.array(ntc_row["counts"][0], dtype=np.float64)
    ntc_cpm = ntc_counts / max(ntc_counts.sum(), 1.0) * 1e6
    gate = ntc_cpm >= GATE_CPM_MIN
    cpm_shrunk, log2fc = {}, {}
    for r in pb.filter(pl.col("target_gene") != "non-targeting").to_dicts():
        counts = np.array(r["counts"], dtype=np.float64)
        mask = np.array(r["detected_mask"], dtype=bool)
        cpm = counts / max(counts.sum(), 1.0) * 1e6
        cpm_s = shrink_cpm_toward_control(cpm, r["total_umi"], ntc_cpm, pc) if pc > 0 else cpm
        d = np.log2((cpm_s + EPS_LOG2) / (ntc_cpm + EPS_LOG2))
        d[~mask] = 0.0
        d[~gate] = 0.0
        cpm_shrunk[r["target_gene"]] = cpm_s
        log2fc[r["target_gene"]] = d
    return dict(cpm_shrunk=cpm_shrunk, log2fc=log2fc, ntc_cpm=ntc_cpm, gate=gate)


def combine_D(shared, sources, n_genes, weights, use_anti_share=True, antishare_lambda=0.75,
             use_donor_svd=False, donor_k=4, stratify_targets=None):
    srcs = sources
    tgt_for_svd = stratify_targets if stratify_targets is not None else shared
    if use_donor_svd:
        srcs = rpt.donor_svd({s: dict(d) for s, d in srcs.items()}, tgt_for_svd, donor_k)
    D, covered = rpt.combine_vote(shared, srcs, n_genes, weights)
    if use_anti_share:
        D, _ = rpt.anti_share(D, antishare_lambda)
    return D


def cagg_eval(shared, D, held_data, gene_pos, n_genes, clip=CLIP):
    ntc_cpm = held_data["ntc_cpm"]
    keep = self_mask(shared, gene_pos, n_genes) & held_data["gate"][None, :]
    b_true = np.stack([true_b(held_data["cpm_shrunk"][t], ntc_cpm) for t in shared])
    b_hat = np.stack([pred_b(D[i], ntc_cpm) for i in range(len(shared))]) if clip == CLIP else \
        np.stack([_pred_b_custom(D[i], ntc_cpm, clip) for i in range(len(shared))])
    _, c_agg, a = mse_proxy_and_agg(b_hat, b_true, keep)
    return c_agg, a, b_hat, b_true, keep


def _pred_b_custom(D_row, ntc_cpm, clip):
    control_p = ntc_cpm / 1e6
    effect = np.clip(D_row, -clip, clip)
    desired = control_p * np.exp2(effect)
    total = desired.sum()
    if total <= 0 or not np.isfinite(desired).all():
        desired = control_p.copy()
        total = desired.sum()
    desired = desired / max(total, 1e-30)
    TS = 5e4
    return np.log1p(TS * desired) - np.log1p(TS * control_p)


def shared_targets(held, data_pc, active, pc_key):
    remaining = [n for n in active if n != held]
    sources = {n: data_pc[pc_key][n]["log2fc"] for n in remaining}
    union_targets = sorted(set().union(*[set(sources[n].keys()) for n in remaining]))
    held_targets = set(data_pc[pc_key][held]["cpm_shrunk"].keys())
    shared = [t for t in union_targets if t in held_targets]
    return shared, sources, remaining


def stratify(shared, D_ref, n=STRATIFY_N):
    if len(shared) <= n:
        return shared
    strength = np.linalg.norm(D_ref, axis=1)
    idx = np.argsort(-strength)[:n]
    return [shared[i] for i in sorted(idx.tolist())]


def main() -> None:
    axis = resolve_active_axis()
    genes = axis.ensembl_ids
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)
    active = list(LINES.keys())

    PCS = {"pc1e6": 1e6, "pc3e5": 3e5, "pc1e5": 1e5, "pc3e4": 3e4, "pc1e4": 1e4, "noshrink": 0.0}
    print("loading lines at pc1e5 (ground truth + baseline) and pc1e6 (direction)...", flush=True)
    data_pc = {}
    for pc_key in ("pc1e5", "pc1e6"):
        data_pc[pc_key] = {}
        for name, (ds, cl, ctx) in LINES.items():
            data_pc[pc_key][name] = load_line_at_pc(ds, cl, ctx, PCS[pc_key])
        print(f"  [{pc_key}] loaded", flush=True)
    # NOTE: the other 4 pc variants (pc3e5/pc3e4/pc1e4/noshrink) are loaded LAZILY,
    # one at a time, only inside item 6's sweep loop below, and deleted immediately
    # after use -- holding all 6 genome-wide variants resident at once drove this
    # box to 41/48GiB swap before anything even started computing (killed, no
    # progress lost since nothing had been printed yet).

    report = ["# LOCO c_agg measuring stick + items 2-6 (2026-10-03)\n"]

    # ---- baseline (current recipe: pc1e5, combine_vote+anti_share(0.75), no donor_svd) ----
    print("\n### baseline c_agg (current recipe, pc1e5) ###", flush=True)
    report.append("\n## Baseline (pc1e5, combine_vote+anti_share(0.75), no donor_svd)\n")
    report.append("\n| held | n_shared | c_agg | a |\n|---|---|---|---|\n")
    baseline = {}
    for held in active:
        shared, sources, remaining = shared_targets(held, data_pc, active, "pc1e5")
        D = combine_D(shared, sources, n_genes, {n: 1.0 for n in remaining})
        c_agg, a, *_ = cagg_eval(shared, D, data_pc["pc1e5"][held], gene_pos, n_genes)
        baseline[held] = dict(shared=shared, D=D, c_agg=c_agg, a=a, sources=sources, remaining=remaining)
        print(f"  held={held}: n_shared={len(shared)} c_agg={c_agg:.4f} a={a:.4f}", flush=True)
        report.append(f"| {held} | {len(shared)} | {c_agg:.4f} | {a:.4f} |\n")
        out = REPO / "reports" / "loco_cagg_suite.md"
        out.write_text("\n".join(report))

    # ---- item 1: validation (A)(B)(C) ----
    print("\n### item 1: c_agg validation (A)(B)(C) ###", flush=True)
    report.append("\n## Item 1: c_agg validation against real-LB-backed-out facts\n")
    report.append("\n| held | pc1e6-alone | pc1e5-alone(baseline) | hybrid(dir=pc1e6,mag=pc1e5) | "
                  "agreement-weighted | (A)hybrid>pc1e6? | (B)agreement<baseline? | (C)pc1e5>pc1e6? |\n"
                  "|---|---|---|---|---|---|---|---|\n")
    for held in active:
        shared_6, sources_6, remaining = shared_targets(held, data_pc, active, "pc1e6")
        D_6 = combine_D(shared_6, sources_6, n_genes, {n: 1.0 for n in remaining})
        c_6, a_6, *_ = cagg_eval(shared_6, D_6, data_pc["pc1e6"][held], gene_pos, n_genes)

        shared_5 = baseline[held]["shared"]
        D_5 = baseline[held]["D"]
        c_5 = baseline[held]["c_agg"]

        # hybrid: direction from pc1e6 D (on shared_5's target set, intersected), magnitude from pc1e5 D
        shared_h = [t for t in shared_5 if t in set(shared_6)]
        idx5 = {t: i for i, t in enumerate(shared_5)}
        idx6 = {t: i for i, t in enumerate(shared_6)}
        D5_h = np.stack([D_5[idx5[t]] for t in shared_h])
        D6_h = np.stack([D_6[idx6[t]] for t in shared_h])
        n5 = np.linalg.norm(D5_h, axis=1, keepdims=True)
        n6 = np.linalg.norm(D6_h, axis=1, keepdims=True)
        D_hyb = D6_h / np.maximum(n6, 1e-12) * n5
        c_hyb, a_hyb, *_ = cagg_eval(shared_h, D_hyb, data_pc["pc1e5"][held], gene_pos, n_genes)

        # agreement-weighted (potato gratin mechanism), on pc1e5 sources, stratified donor_svd OFF here too
        # (A_p computed directly from raw sources, matching production's own construction)
        centered = {}
        for s, d in baseline[held]["sources"].items():
            covered = [t for t in shared_5 if t in d]
            if not covered:
                centered[s] = {}
                continue
            M = np.stack([d[t] for t in covered])
            mean = M.mean(axis=0)
            centered[s] = {t: d[t] - mean for t in covered}
        A_p = {}
        for t in shared_5:
            covering = [s for s in remaining if t in centered[s]]
            if len(covering) < 2:
                continue
            vecs = [centered[s][t] for s in covering]
            cos_pairs = []
            for i in range(len(vecs)):
                for j in range(i + 1, len(vecs)):
                    denom = np.linalg.norm(vecs[i]) * np.linalg.norm(vecs[j])
                    if denom > 0:
                        cos_pairs.append(float(np.dot(vecs[i], vecs[j]) / denom))
            if cos_pairs:
                A_p[t] = float(np.mean(cos_pairs))
        med_multi = float(np.median(list(A_p.values()))) if A_p else 0.02
        raw_w = np.array([max(A_p.get(t, med_multi), 0.02) ** 0.75 for t in shared_5])
        c_norm = len(shared_5) / raw_w.sum()
        w_vec = np.clip(c_norm * raw_w, 0.5, 2.0)
        pre_e = float((D_5 ** 2).sum())
        D_w = D_5 * w_vec[:, None]
        post_e = float((D_w ** 2).sum())
        D_w = D_w * ((pre_e / post_e) ** 0.5 if post_e > 0 else 1.0)
        c_agree, a_agree, *_ = cagg_eval(shared_5, D_w, data_pc["pc1e5"][held], gene_pos, n_genes)

        check_A = c_hyb > c_6
        check_B = c_agree < c_5
        check_C = c_5 > c_6
        print(f"  held={held}: pc1e6-alone={c_6:.4f} pc1e5-alone={c_5:.4f} hybrid={c_hyb:.4f} "
              f"agreement={c_agree:.4f} | A={check_A} B={check_B} C={check_C}", flush=True)
        report.append(f"| {held} | {c_6:.4f} | {c_5:.4f} | {c_hyb:.4f} | {c_agree:.4f} | "
                      f"{check_A} | {check_B} | {check_C} |\n")
        out = REPO / "reports" / "loco_cagg_suite.md"
        out.write_text("\n".join(report))

    # ---- donor_svd stratified-2000 sanity check ----
    # Isolates TWO separate questions: (1) does restricting to the top-2000-by-
    # effect-strength subset alone change the no-SVD recipe's c_agg (the user's
    # actual sanity-check ask), vs (2) what donor_svd itself then does on that
    # subset (a separate, not-yet-validated question).
    print("\n### donor_svd stratify sanity check ###", flush=True)
    report.append("\n## donor_svd(4) stratified-2000 sanity check\n")
    report.append("\n| held | no-svd (full) | no-svd (stratified-2000 only) | "
                  "+donor_svd (stratified-2000) |\n|---|---|---|---|\n")
    for held in active:
        shared_5 = baseline[held]["shared"]
        sources_5 = baseline[held]["sources"]
        remaining = baseline[held]["remaining"]
        c_nosvd_full = baseline[held]["c_agg"]
        strat = stratify(shared_5, baseline[held]["D"], STRATIFY_N)
        D_nosvd_strat = combine_D(strat, sources_5, n_genes, {n: 1.0 for n in remaining})
        c_nosvd_strat, *_ = cagg_eval(strat, D_nosvd_strat, data_pc["pc1e5"][held], gene_pos, n_genes)
        D_svd = combine_D(strat, sources_5, n_genes, {n: 1.0 for n in remaining},
                          use_donor_svd=True, stratify_targets=strat)
        c_svd, _, *_ = cagg_eval(strat, D_svd, data_pc["pc1e5"][held], gene_pos, n_genes)
        print(f"  held={held}: no_svd_full={c_nosvd_full:.4f} no_svd_strat={c_nosvd_strat:.4f} "
              f"svd_strat={c_svd:.4f}", flush=True)
        report.append(f"| {held} | {c_nosvd_full:.4f} | {c_nosvd_strat:.4f} | {c_svd:.4f} |\n")
        out = REPO / "reports" / "loco_cagg_suite.md"
        out.write_text("\n".join(report))

    # ---- item 4: ablation table (MOST IMPORTANT) ----
    print("\n### item 4: ablation table (c_agg) ###", flush=True)
    report.append("\n## Item 4: leave-one-mechanism-out ablation (c_agg) -- MOST IMPORTANT TABLE\n")
    report.append("\nctrl_cov_deflate(k=20) and z-ramp are not in this LOCO recipe to begin with "
                  "(need real per-cell data / actual rendering) -- their rows report baseline==ablated "
                  "(N/A), not a real test.\n")
    report.append("\n| held | current recipe | no clip | no pc-shrink | no anti_share | "
                  "ctrl_cov_deflate(N/A) | z-ramp(N/A) | +donor_svd(strat) | simple average |\n"
                  "|---|---|---|---|---|---|---|---|---|\n")
    if "noshrink" not in data_pc:
        print("  loading noshrink (lazy, item 4's no-pc-shrink ablation)...", flush=True)
        data_pc["noshrink"] = {}
        for name, (ds, cl, ctx) in LINES.items():
            data_pc["noshrink"][name] = load_line_at_pc(ds, cl, ctx, 0.0)
    for held in active:
        shared_5 = baseline[held]["shared"]
        sources_5 = baseline[held]["sources"]
        remaining = baseline[held]["remaining"]
        c_current = baseline[held]["c_agg"]

        D_noclip = combine_D(shared_5, sources_5, n_genes, {n: 1.0 for n in remaining})
        c_noclip, *_ = cagg_eval(shared_5, D_noclip, data_pc["pc1e5"][held], gene_pos, n_genes, clip=50.0)

        shared_ns, sources_ns, remaining_ns = shared_targets(held, data_pc, active, "noshrink")
        D_noshrink = combine_D(shared_ns, sources_ns, n_genes, {n: 1.0 for n in remaining_ns})
        c_noshrink, *_ = cagg_eval(shared_ns, D_noshrink, data_pc["noshrink"][held], gene_pos, n_genes)

        D_noanti = combine_D(shared_5, sources_5, n_genes, {n: 1.0 for n in remaining}, use_anti_share=False)
        c_noanti, *_ = cagg_eval(shared_5, D_noanti, data_pc["pc1e5"][held], gene_pos, n_genes)

        strat = stratify(shared_5, baseline[held]["D"], STRATIFY_N)
        D_svd = combine_D(strat, sources_5, n_genes, {n: 1.0 for n in remaining},
                          use_donor_svd=True, stratify_targets=strat)
        c_svd, *_ = cagg_eval(strat, D_svd, data_pc["pc1e5"][held], gene_pos, n_genes)

        ntc_cpm = data_pc["pc1e5"][held]["ntc_cpm"]
        b_avg = []
        for t in shared_5:
            vecs = []
            for n in remaining:
                ds, cl, ctx = LINES[n]
                d = data_pc["pc1e5"][n]
                if t in d["cpm_shrunk"]:
                    vecs.append(true_b(d["cpm_shrunk"][t], d["ntc_cpm"]))
            b_avg.append(np.mean(vecs, axis=0) if vecs else np.zeros(n_genes))
        b_avg = np.stack(b_avg)
        keep = self_mask(shared_5, gene_pos, n_genes) & data_pc["pc1e5"][held]["gate"][None, :]
        b_true = np.stack([true_b(data_pc["pc1e5"][held]["cpm_shrunk"][t], ntc_cpm) for t in shared_5])
        _, c_simpleavg, _ = mse_proxy_and_agg(b_avg, b_true, keep)

        print(f"  held={held}: current={c_current:.4f} noclip={c_noclip:.4f} noshrink={c_noshrink:.4f} "
              f"noanti={c_noanti:.4f} +svd={c_svd:.4f} simpleavg={c_simpleavg:.4f}", flush=True)
        report.append(f"| {held} | {c_current:.4f} | {c_noclip:.4f} | {c_noshrink:.4f} | {c_noanti:.4f} | "
                      f"N/A | N/A | {c_svd:.4f} | {c_simpleavg:.4f} |\n")
        out = REPO / "reports" / "loco_cagg_suite.md"
        out.write_text("\n".join(report))

    # ---- item 6: per-target-norm-only c_agg sweep (direction fixed to pc1e6) ----
    # outer loop over pc_key (load ONE variant at a time, use across all 4 held-out
    # lines, then discard) -- the earlier all-6-resident design drove this box to
    # 41/48GiB swap before computing anything; this bounds peak memory to ~2 variants.
    print("\n### item 6: per-target-norm sweep (direction=pc1e6) ###", flush=True)
    report.append("\n## Item 6: per-target-norm-construction sweep (direction fixed to pc1e6)\n")
    sweep_rows = {held: {} for held in active}
    D6_cache = {}
    for held in active:
        shared_6, sources_6, remaining = shared_targets(held, data_pc, active, "pc1e6")
        D6_cache[held] = combine_D(shared_6, sources_6, n_genes, {n: 1.0 for n in remaining})
        D6_cache[held + "_shared"] = shared_6

    for pc_key in PCS:
        if pc_key not in data_pc:
            print(f"  loading {pc_key} (lazy, item 6 only)...", flush=True)
            data_pc[pc_key] = {}
            for name, (ds, cl, ctx) in LINES.items():
                data_pc[pc_key][name] = load_line_at_pc(ds, cl, ctx, PCS[pc_key])
        for held in active:
            shared_6 = D6_cache[held + "_shared"]
            D_6 = D6_cache[held]
            shared_m, sources_m, remaining_m = shared_targets(held, data_pc, active, pc_key)
            D_m = combine_D(shared_m, sources_m, n_genes, {n: 1.0 for n in remaining_m})
            shared_both = [t for t in shared_6 if t in set(shared_m)]
            idx6 = {t: i for i, t in enumerate(shared_6)}
            idxm = {t: i for i, t in enumerate(shared_m)}
            D6_b = np.stack([D_6[idx6[t]] for t in shared_both])
            Dm_b = np.stack([D_m[idxm[t]] for t in shared_both])
            n6 = np.linalg.norm(D6_b, axis=1, keepdims=True)
            nm = np.linalg.norm(Dm_b, axis=1, keepdims=True)
            D_sweep = D6_b / np.maximum(n6, 1e-12) * nm
            c_sweep, _, *_ = cagg_eval(shared_both, D_sweep, data_pc["pc1e5"][held], gene_pos, n_genes)
            sweep_rows[held][pc_key] = c_sweep
            print(f"  held={held} pc_key={pc_key}: c_agg={c_sweep:.4f}", flush=True)
        if pc_key not in ("pc1e5", "pc1e6"):
            del data_pc[pc_key]
            import gc
            gc.collect()

    report.append("\n| held | " + " | ".join(PCS.keys()) + " |\n|---" * (len(PCS) + 1) + "|\n")
    for held in active:
        row = [sweep_rows[held][pc_key] for pc_key in PCS]
        report.append(f"| {held} | " + " | ".join(f"{v:.4f}" for v in row) + " |\n")
    out = REPO / "reports" / "loco_cagg_suite.md"
    out.write_text("\n".join(report))

    out = REPO / "reports" / "loco_cagg_suite.md"
    out.write_text("\n".join(report))
    print(f"\nwritten {out}", flush=True)
    print("=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
