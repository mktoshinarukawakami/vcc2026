"""LOCO MSE-proxy measuring stick (2026-10-03 user spec, items 1+2).

Goal: build a pseudobulk-only (NO cell rendering), leave-one-cell-line-out
proxy for the real scoring MSE, in the SAME log1p(CP50K) space cell_eval2's
own bulk_lognorm comparator uses (TS=5e4), then VALIDATE it against 3 known
real-LB facts BEFORE trusting it to pick any future candidate.

True b_p (per held-out target p, gene axis = canonical 18,102 Ensembl):
  cpm_p   = target's own pooled CPM, pseudocount-shrunk toward its own
            line's NTC CPM (pc=1e5, this session's established anti-
            catastrophic-pseudocount convention -- see loco_benchmark.py's
            identical choice for its own "truth" delta).
  b_p,g   = log1p(TS * cpm_p,g/1e6) - log1p(TS * ntc_cpm,g/1e6)

Predicted b_hat_p: the production recipe's own LOCO-predicted log2fc delta
D_p (combine_vote, equal weights among the REMAINING lines, + anti_share
(0.75) -- same mechanism loco_benchmark.py already validated) is converted
to the SAME space via the exact `dual_moment_emitter.desired_profile`
construction (control probability tilted by 2**D, renormalized), using the
HELD-OUT line's OWN real NTC CPM as the control baseline (matching how
production actually renders against the target context's own real cells):
  desired_p,g = renorm(ntc_cpm_heldout,g/1e6 * 2**clip(D_p,g, -3, 3))
  b_hat_p,g   = log1p(TS * desired_p,g) - log1p(TS * ntc_cpm_heldout,g/1e6)

mse_proxy = sum_p ||b_hat_p - b_p||^2 / sum_p ||b_p||^2   (self-gene excluded
            from both sums; "- b_ctrl" in the user's own notation is the
            trivial all-zero/no-effect baseline, b_ctrl=0, matching this
            project's own "score_mse=0 iff proxy>1.0" convention)
c_agg = dot(eps_hat_flat, eps_flat) / (||eps_hat_flat|| * ||eps_flat||)
a     = ||eps_hat_flat|| / ||eps_flat||
  where eps_hat/eps are b_hat/b each MINUS THEIR OWN PER-TARGET-SET MEAN
  (across targets, same centering convention as the 2026-09-29 standing
  rule), flattened across (target, gene) into one vector each.

CD4 excluded from the "true" side: it is DE-result-only (no raw pseudobulk
counts), so b_p can't be constructed for it directly -- it CAN still be used
as a source feeding other lines' predictions (not done in this first pass,
kept to the original 4-line set for a clean baseline).

CLI: uv run --no-sync python scripts/loco_mse_proxy.py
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

TS = 5e4
EPS_LOG2 = 1e-9
PSEUDO_COUNT = 1e5
GATE_CPM_MIN = 5.0
CLIP = 3.0
LINES = {
    "K562": ("replogle", "K562", "none"),
    "HCT116": ("orion", "HCT116", "none"),
    "HEK293T": ("orion", "HEK293T", "none"),
    "H1": ("vcc2025", "H1", "none"),
}


def load_line(ds: str, cl: str, ctx: str, n_genes: int):
    pb = pl.read_parquet(REPO / "data" / "processed" / ds / "pseudobulk.parquet")
    pb = pb.filter((pl.col("cell_line") == cl) & (pl.col("context") == ctx))
    ntc_row = pb.filter(pl.col("target_gene") == "non-targeting")
    if ntc_row.height == 0:
        raise ValueError(f"no NTC row for {ds}/{cl}/{ctx}")
    ntc_counts = np.array(ntc_row["counts"][0], dtype=np.float64)
    ntc_cpm = ntc_counts / max(ntc_counts.sum(), 1.0) * 1e6
    gate = ntc_cpm >= GATE_CPM_MIN

    cpm_shrunk, log2fc, mask_by_t = {}, {}, {}
    for r in pb.filter(pl.col("target_gene") != "non-targeting").to_dicts():
        counts = np.array(r["counts"], dtype=np.float64)
        mask = np.array(r["detected_mask"], dtype=bool)
        cpm = counts / max(counts.sum(), 1.0) * 1e6
        cpm_s = shrink_cpm_toward_control(cpm, r["total_umi"], ntc_cpm, PSEUDO_COUNT)
        d = np.log2((cpm_s + EPS_LOG2) / (ntc_cpm + EPS_LOG2))
        d[~mask] = 0.0
        d[~gate] = 0.0
        cpm_shrunk[r["target_gene"]] = cpm_s
        log2fc[r["target_gene"]] = d
        mask_by_t[r["target_gene"]] = mask & gate
    return dict(cpm_shrunk=cpm_shrunk, log2fc=log2fc, mask=mask_by_t, ntc_cpm=ntc_cpm, gate=gate)


def true_b(cpm_shrunk_g: np.ndarray, ntc_cpm: np.ndarray) -> np.ndarray:
    return np.log1p(TS * cpm_shrunk_g / 1e6) - np.log1p(TS * ntc_cpm / 1e6)


def pred_b(D_row: np.ndarray, ntc_cpm: np.ndarray) -> np.ndarray:
    control_p = ntc_cpm / 1e6
    effect = np.clip(D_row, -CLIP, CLIP)
    desired = control_p * np.exp2(effect)
    total = desired.sum()
    if total <= 0 or not np.isfinite(desired).all():
        desired = control_p.copy()
        total = desired.sum()
    desired = desired / max(total, 1e-30)
    return np.log1p(TS * desired) - np.log1p(TS * control_p)


def self_mask(shared: list[str], gene_pos: dict, n_genes: int) -> np.ndarray:
    """(T, G) bool, True = keep (exclude each target's own gene column)."""
    m = np.ones((len(shared), n_genes), dtype=bool)
    for i, t in enumerate(shared):
        gi = gene_pos.get(t)
        if gi is not None:
            m[i, gi] = False
    return m


def mse_proxy_and_agg(b_hat: np.ndarray, b_true: np.ndarray, keep: np.ndarray):
    num = float(((b_hat - b_true) ** 2 * keep).sum())
    den = float((b_true ** 2 * keep).sum())
    mse_proxy = num / den if den > 0 else float("nan")

    mean_true = (b_true * keep).sum(axis=0) / np.maximum(keep.sum(axis=0), 1)
    mean_pred = (b_hat * keep).sum(axis=0) / np.maximum(keep.sum(axis=0), 1)
    eps_true = (b_true - mean_true[None, :]) * keep
    eps_pred = (b_hat - mean_pred[None, :]) * keep
    ef, pf = eps_true.ravel(), eps_pred.ravel()
    nf, pnf = np.linalg.norm(ef), np.linalg.norm(pf)
    c_agg = float(np.dot(pf, ef) / (pnf * nf)) if pnf > 0 and nf > 0 else float("nan")
    a = float(pnf / nf) if nf > 0 else float("nan")
    return mse_proxy, c_agg, a


def build_pred_D(shared: list[str], sources: dict, n_genes: int, weights: dict,
                  use_donor_svd: bool = False, donor_k: int = 4,
                  use_anti_share: bool = True, antishare_lambda: float = 0.75,
                  magnitude_scale: float = 1.0) -> np.ndarray:
    srcs = sources
    if use_donor_svd:
        srcs = rpt.donor_svd({s: dict(d) for s, d in srcs.items()}, shared, donor_k)
    pred, covered = rpt.combine_vote(shared, srcs, n_genes, weights)
    if use_anti_share:
        pred, _ = rpt.anti_share(pred, antishare_lambda)
    return pred * magnitude_scale


def evaluate(held: str, data: dict, active_names: list[str], gene_pos: dict, n_genes: int,
             use_donor_svd=False, use_anti_share=True, antishare_lambda=0.75,
             magnitude_scale=1.0, shrink_override=None):
    remaining = [n for n in active_names if n != held]
    sources = {n: data[n]["log2fc"] for n in remaining}
    union_targets = sorted(set().union(*[set(sources[n].keys()) for n in remaining]))
    held_targets = set(data[held]["cpm_shrunk"].keys())
    shared = [t for t in union_targets if t in held_targets]
    weights = {n: 1.0 for n in remaining}
    D = build_pred_D(shared, sources, n_genes, weights,
                     use_donor_svd=use_donor_svd, use_anti_share=use_anti_share,
                     antishare_lambda=antishare_lambda, magnitude_scale=magnitude_scale)

    ntc_cpm = data[held]["ntc_cpm"]
    keep = self_mask(shared, gene_pos, n_genes) & data[held]["gate"][None, :]
    b_true = np.stack([true_b(data[held]["cpm_shrunk"][t], ntc_cpm) for t in shared])
    b_hat = np.stack([pred_b(D[i], ntc_cpm) for i in range(len(shared))])
    mse_proxy, c_agg, a = mse_proxy_and_agg(b_hat, b_true, keep)
    return dict(n_shared=len(shared), mse_proxy=mse_proxy, c_agg=c_agg, a=a)


def main() -> None:
    axis = resolve_active_axis()
    genes = axis.ensembl_ids
    gene_pos = {g: i for i, g in enumerate(genes)}
    n_genes = len(genes)

    print("loading 4 lines (K562, HCT116, HEK293T, H1)...", flush=True)
    data = {}
    for name, (ds, cl, ctx) in LINES.items():
        data[name] = load_line(ds, cl, ctx, n_genes)
        print(f"  [{name}] {len(data[name]['cpm_shrunk'])} targets, "
              f"gate keeps {data[name]['gate'].sum()}/{n_genes} genes", flush=True)

    active = list(LINES.keys())
    report = ["# LOCO MSE-proxy measuring stick (2026-10-03)\n"]

    print("\n### item 1: baseline mse_proxy / c_agg / a, current recipe ###", flush=True)
    report.append("\n## Item 1: baseline (current recipe: combine_vote(equal) + anti_share(0.75); "
                  "donor_svd(4) SKIPPED here -- an O(T^3)-scale full SVD over genome-wide union "
                  "target sets (tens of thousands of targets, per the explicit 'not just the 300 "
                  "panel' instruction) is computationally intractable on this box and donor_svd is "
                  "not what items 2(i)/(ii)/(iii) test; flagged rather than silently applied)\n")
    report.append("\n| held | n_shared | mse_proxy | c_agg | a |\n|---|---|---|---|---|\n")
    base = {}
    for held in active:
        r = evaluate(held, data, active, gene_pos, n_genes)
        base[held] = r
        print(f"  held={held}: n_shared={r['n_shared']} mse_proxy={r['mse_proxy']:.4f} "
              f"c_agg={r['c_agg']:.4f} a={r['a']:.4f}", flush=True)
        report.append(f"| {held} | {r['n_shared']} | {r['mse_proxy']:.4f} | {r['c_agg']:.4f} | {r['a']:.4f} |\n")

    print("\n### item 2(i): magnitude scale 0.65/0.9/1.0/1.15 -- must be monotonically improving ###", flush=True)
    report.append("\n## Item 2(i): magnitude-scale sweep (real-LB fact: monotonic improvement up to 1.15x)\n")
    report.append("\n| held | scale | mse_proxy | c_agg | a |\n|---|---|---|---|---|\n")
    scale_results = {held: {} for held in active}
    for held in active:
        for scale in (0.65, 0.9, 1.0, 1.15):
            r = evaluate(held, data, active, gene_pos, n_genes, magnitude_scale=scale)
            scale_results[held][scale] = r["mse_proxy"]
            print(f"  held={held} scale={scale}: mse_proxy={r['mse_proxy']:.4f}", flush=True)
            report.append(f"| {held} | {scale} | {r['mse_proxy']:.4f} | {r['c_agg']:.4f} | {r['a']:.4f} |\n")
    monotonic_ok = {}
    for held in active:
        vals = [scale_results[held][s] for s in (0.65, 0.9, 1.0, 1.15)]
        monotonic_ok[held] = all(vals[i] >= vals[i + 1] - 1e-9 for i in range(len(vals) - 1))
    report.append(f"\nmonotonic non-increasing (0.65->1.15) per line: {monotonic_ok}\n")
    print(f"  monotonic check: {monotonic_ok}", flush=True)

    print("\n### item 2(ii): agreement-shrink-weighted vote (potato gratin's mechanism) must be WORSE ###", flush=True)
    report.append("\n## Item 2(ii): source-agreement weighting (potato gratin's mechanism) -- real-LB fact: WORSE than baseline\n")
    report.append("\n| held | baseline mse_proxy | agreement-weighted mse_proxy | worse? |\n|---|---|---|---|\n")
    agreement_ok = {}
    for held in active:
        remaining = [n for n in active if n != held]
        sources = {n: data[n]["log2fc"] for n in remaining}
        union_targets = sorted(set().union(*[set(sources[n].keys()) for n in remaining]))
        held_targets = set(data[held]["cpm_shrunk"].keys())
        shared = [t for t in union_targets if t in held_targets]
        centered = {}
        for s, d in sources.items():
            covered = [t for t in shared if t in d]
            if not covered:
                centered[s] = {}
                continue
            M = np.stack([d[t] for t in covered])
            mean = M.mean(axis=0)
            centered[s] = {t: d[t] - mean for t in covered}
        A_p = {}
        for t in shared:
            covering = [s for s in remaining if t in centered[s]]
            if len(covering) < 2:
                continue
            vecs = [centered[s][t] for s in covering]
            cos_pairs = []
            for i in range(len(vecs)):
                for j in range(i + 1, len(vecs)):
                    vi, vj = vecs[i], vecs[j]
                    denom = np.linalg.norm(vi) * np.linalg.norm(vj)
                    if denom > 0:
                        cos_pairs.append(float(np.dot(vi, vj) / denom))
            if cos_pairs:
                A_p[t] = float(np.mean(cos_pairs))
        med_multi = float(np.median(list(A_p.values()))) if A_p else 0.02
        raw_w = {t: max(A_p.get(t, med_multi), 0.02) ** 0.75 for t in shared}
        wsum = sum(raw_w.values())
        c = len(shared) / wsum if wsum > 0 else 1.0
        w_p = {t: float(np.clip(c * raw_w[t], 0.5, 2.0)) for t in shared}

        D_base = build_pred_D(shared, sources, n_genes, {n: 1.0 for n in remaining})
        w_vec = np.array([w_p[t] for t in shared])
        pre_energy = float((D_base ** 2).sum())
        D_weighted = D_base * w_vec[:, None]
        post_energy = float((D_weighted ** 2).sum())
        renorm = (pre_energy / post_energy) ** 0.5 if post_energy > 0 else 1.0
        D_weighted = D_weighted * renorm

        ntc_cpm = data[held]["ntc_cpm"]
        keep = self_mask(shared, gene_pos, n_genes) & data[held]["gate"][None, :]
        b_true = np.stack([true_b(data[held]["cpm_shrunk"][t], ntc_cpm) for t in shared])
        b_hat_base = np.stack([pred_b(D_base[i], ntc_cpm) for i in range(len(shared))])
        b_hat_w = np.stack([pred_b(D_weighted[i], ntc_cpm) for i in range(len(shared))])
        mse_base, _, _ = mse_proxy_and_agg(b_hat_base, b_true, keep)
        mse_w, _, _ = mse_proxy_and_agg(b_hat_w, b_true, keep)
        agreement_ok[held] = mse_w > mse_base
        print(f"  held={held}: baseline={mse_base:.4f} agreement-weighted={mse_w:.4f} "
              f"worse={agreement_ok[held]}", flush=True)
        report.append(f"| {held} | {mse_base:.4f} | {mse_w:.4f} | {agreement_ok[held]} |\n")

    print("\n### item 2(iii): pc=1e6-direction + pc=1e5-magnitude hybrid beats pc=1e5 alone ###", flush=True)
    report.append("\n## Item 2(iii): pc1e6-direction + pc1e5-magnitude hybrid vs pc1e5 alone\n")
    report.append("\n| held | pc1e5-alone mse_proxy | hybrid mse_proxy | better? |\n|---|---|---|---|\n")
    hybrid_ok = {}
    PC_HI = 1e6
    for held in active:
        remaining = [n for n in active if n != held]
        sources_1e5 = {n: data[n]["log2fc"] for n in remaining}
        sources_1e6 = {}
        for n in remaining:
            ds, cl, ctx = LINES[n]
            pb = pl.read_parquet(REPO / "data" / "processed" / ds / "pseudobulk.parquet")
            pb = pb.filter((pl.col("cell_line") == cl) & (pl.col("context") == ctx))
            ntc_row = pb.filter(pl.col("target_gene") == "non-targeting")
            ntc_counts = np.array(ntc_row["counts"][0], dtype=np.float64)
            ntc_cpm_n = ntc_counts / max(ntc_counts.sum(), 1.0) * 1e6
            gate_n = ntc_cpm_n >= GATE_CPM_MIN
            d6 = {}
            for r in pb.filter(pl.col("target_gene") != "non-targeting").to_dicts():
                counts = np.array(r["counts"], dtype=np.float64)
                mask = np.array(r["detected_mask"], dtype=bool)
                cpm = counts / max(counts.sum(), 1.0) * 1e6
                cpm_s = shrink_cpm_toward_control(cpm, r["total_umi"], ntc_cpm_n, PC_HI)
                dd = np.log2((cpm_s + EPS_LOG2) / (ntc_cpm_n + EPS_LOG2))
                dd[~mask] = 0.0
                dd[~gate_n] = 0.0
                d6[r["target_gene"]] = dd
            sources_1e6[n] = d6

        union_targets = sorted(set().union(*[set(sources_1e5[n].keys()) for n in remaining]))
        held_targets = set(data[held]["cpm_shrunk"].keys())
        shared = [t for t in union_targets if t in held_targets]
        D_1e5 = build_pred_D(shared, sources_1e5, n_genes, {n: 1.0 for n in remaining})
        D_1e6_dir = build_pred_D(shared, sources_1e6, n_genes, {n: 1.0 for n in remaining})

        n_1e5 = np.linalg.norm(D_1e5, axis=1, keepdims=True)
        n_1e6 = np.linalg.norm(D_1e6_dir, axis=1, keepdims=True)
        safe = np.maximum(n_1e6, 1e-12)
        D_hybrid = D_1e6_dir / safe * n_1e5

        ntc_cpm = data[held]["ntc_cpm"]
        keep = self_mask(shared, gene_pos, n_genes) & data[held]["gate"][None, :]
        b_true = np.stack([true_b(data[held]["cpm_shrunk"][t], ntc_cpm) for t in shared])
        b_hat_1e5 = np.stack([pred_b(D_1e5[i], ntc_cpm) for i in range(len(shared))])
        b_hat_hyb = np.stack([pred_b(D_hybrid[i], ntc_cpm) for i in range(len(shared))])
        mse_1e5, _, _ = mse_proxy_and_agg(b_hat_1e5, b_true, keep)
        mse_hyb, _, _ = mse_proxy_and_agg(b_hat_hyb, b_true, keep)
        hybrid_ok[held] = mse_hyb < mse_1e5
        print(f"  held={held}: pc1e5-alone={mse_1e5:.4f} hybrid={mse_hyb:.4f} better={hybrid_ok[held]}", flush=True)
        report.append(f"| {held} | {mse_1e5:.4f} | {mse_hyb:.4f} | {hybrid_ok[held]} |\n")

    report.append(f"\n## Validation summary\n\n(i) monotonic 0.65->1.15: {monotonic_ok}\n\n"
                  f"(ii) agreement-weighting worse: {agreement_ok}\n\n"
                  f"(iii) hybrid beats pc1e5-alone: {hybrid_ok}\n")

    out = REPO / "reports" / "loco_mse_proxy.md"
    out.write_text("\n".join(report))
    print(f"\nwritten {out}", flush=True)
    print("=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
