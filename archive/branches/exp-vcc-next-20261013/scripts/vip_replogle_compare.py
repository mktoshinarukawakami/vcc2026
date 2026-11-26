"""VIP pseudobulk evaluation, steps 5-7 of the 2026-10-14 instruction, exactly as pre-registered in
experiments/vip_k562_family_bulk/vip_evaluation_definitions.yaml (commit 228d0c5, before any aggregation):
five-seed split-half reliability, Replogle K562 GWPS comparison, 1000 target-label permutations.

Reads only data/interim/vip_k562_filtered_pseudobulk/ (checksums verified) and the existing GWPS loader
(load_gwps_bulk_k562, pc 3e5). Gene axis = internal pipeline axis (18102 Ensembl ids).
Outputs: experiments/vip_k562_family_bulk/vip_replogle_gwps_comparison.{md,json}, vip_target_metrics.csv.

CLI: python scripts/vip_replogle_compare.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import vip_pseudobulk_design as vpd  # noqa: E402

EXP = vpd.EXP
PB = REPO / "data" / "interim" / "vip_k562_filtered_pseudobulk"
GWPS_RAW = REPO / "data" / "raw" / "replogle" / "K562_gwps_raw_bulk_01.h5ad"
PERM_SEED = 2026101400
N_PERM = 1000
GATES = dict(shared_ge20=80, centered_cos_median=0.10, strong_q_cos_median=0.25, top100_sign_median=0.55,
             split_half_median=0.20, split_half_positive_frac=0.70)


def rowcos(A, B):
    return (A * B).sum(1) / (np.linalg.norm(A, axis=1) * np.linalg.norm(B, axis=1) + 1e-300)


def main():
    from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference
    import renderer_transfer_backbone_gwps as rtb
    ck = json.loads((PB / "checksums.json").read_text())
    assert all(vpd.sha256(PB / f) == h for f, h in ck.items()), "pseudobulk checksum mismatch"
    idx = json.loads((PB / "index.json").read_text())
    targets, seeds = idx["targets"], idx["seeds"]
    prim_off = np.load(PB / "primary_delta_official.npy")
    split_off = np.load(PB / "split_delta_official.npy")
    meas_off = np.load(PB / "measured_official.npy")
    groups = pd.read_parquet(PB / "groups.parquet")
    n_cells = {json.loads(k)[1]: n for k, kind, n in zip(groups.key, groups.kind, groups.n_cells) if kind == "target"}
    # official -> internal axis
    ax = resolve_active_axis()
    axis = list(ax.ensembl_ids)
    apos = {g: i for i, g in enumerate(axis)}
    s2e = load_symbol_to_ensembl_reference()
    official = pd.read_csv(vpd.OFFICIAL)["gene_name"].astype(str).tolist()
    o2a = np.array([apos.get(s2e.get(o), -1) for o in official])
    has = o2a >= 0
    A_full = np.zeros((len(targets), len(axis)))
    A_full[:, o2a[has]] = np.nan_to_num(prim_off[:, has])
    vip_meas = np.zeros(len(axis), bool)
    vip_meas[o2a[has]] = meas_off[has]
    # GWPS
    ens = vpd.sym2ens_fn()
    uniq = {t: (next(iter(ens(t))) if len(ens(t)) == 1 else None) for t in targets}
    gw = rtb.load_gwps_bulk_k562([e for e in uniq.values() if e], axis, apos, 3e5)
    with h5py.File(GWPS_RAW, "r") as f:
        gid = [x.decode() if isinstance(x, bytes) else str(x) for x in f["var"]["gene_id"][:]]
    gw_meas = np.zeros(len(axis), bool)
    for g in gid:
        if g.split(".")[0] in apos:
            gw_meas[apos[g.split(".")[0]]] = True
    comp = [t for t in targets if n_cells[t] >= 20 and uniq[t] in gw]
    ti = {t: k for k, t in enumerate(targets)}
    own = np.array([apos.get(uniq[t], -1) if uniq[t] else -1 for t in comp])
    valid = np.tile(vip_meas & gw_meas, (len(comp), 1))
    for k, j in enumerate(own):
        if j >= 0:
            valid[k, j] = False
    A = np.where(valid, A_full[[ti[t] for t in comp]], 0.0)
    B = np.where(valid, np.vstack([gw[uniq[t]] for t in comp]), 0.0)
    Ac, Bc = A - A.mean(0), B - B.mean(0)
    nan_inf = int((~np.isfinite(Ac)).sum() + (~np.isfinite(Bc)).sum())
    cen = rowcos(Ac, Bc)
    raw = rowcos(A, B)
    gnorm = np.linalg.norm(B, axis=1)
    strong = np.zeros(len(comp), bool)
    strong[np.argsort(gnorm)[-len(comp) // 4:]] = True
    sign = np.array([float(np.mean(np.sign(Ac[k][top]) == np.sign(Bc[k][top])))
                     for k in range(len(comp)) for top in [np.flatnonzero(valid[k])[np.argsort(-np.abs(Bc[k][valid[k]]))[:100]]]])
    # retrieval
    vcc = pd.read_csv(vpd.PERTS)["target_gene"].astype(str).tolist()
    drop = np.zeros(len(axis), bool)
    for t in vcc:
        e = ens(t)
        if len(e) == 1 and next(iter(e)) in apos:
            drop[apos[next(iter(e))]] = True
    keep = vip_meas & gw_meas & ~drop
    Xn = Ac[:, keep] / (np.linalg.norm(Ac[:, keep], axis=1, keepdims=True) + 1e-300)
    Yn = Bc[:, keep] / (np.linalg.norm(Bc[:, keep], axis=1, keepdims=True) + 1e-300)
    S = Xn @ Yn.T
    n = len(comp)

    r = (S > np.diag(S)[:, None]).sum(1) / (n - 1)
    obs = 1 - r.mean()
    rng = np.random.default_rng(PERM_SEED)
    null = np.empty(N_PERM)
    for b in range(N_PERM):
        pi = rng.permutation(n)
        true = S[np.arange(n), pi]
        null[b] = 1 - ((S > true[:, None]).sum(1) / (n - 1)).mean()
    q99 = float(np.quantile(null, 0.99))
    pval = (1 + int((null >= obs).sum())) / (N_PERM + 1)
    rank_int = (S > np.diag(S)[:, None]).sum(1)
    # split-half
    elig = pd.read_csv(EXP / "vip_split_half_eligibility.tsv", sep="\t")
    sh_rows = {}
    per_seed_median = {}
    for si, sd in enumerate(seeds):
        el = [t for t in targets if bool(elig[(elig.seed == sd) & (elig.target == t)].eligible.iloc[0])]
        mats = []
        for h in (0, 1):
            M = np.zeros((len(el), len(axis)))
            M[:, o2a[has]] = np.nan_to_num(split_off[2 * si + h][[ti[t] for t in el]][:, has])
            v = np.tile(vip_meas, (len(el), 1))
            for k, t in enumerate(el):
                j = apos.get(uniq[t]) if uniq[t] else None
                if j is not None:
                    v[k, j] = False
            M = np.where(v, M, 0.0)
            mats.append(M - M.mean(0))
        c = rowcos(mats[0], mats[1])
        per_seed_median[sd] = float(np.median(c))
        for t, x in zip(el, c):
            sh_rows.setdefault(t, {})[sd] = float(x)
    all5 = [t for t, dct in sh_rows.items() if len(dct) == len(seeds)]
    sh_score = {t: float(np.mean(list(sh_rows[t].values()))) for t in all5}
    sh_vals = np.array(list(sh_score.values()))
    res = dict(
        comparison_set=n, gwps_measured_genes=int(gw_meas.sum()), vip_measured_axis_genes=int(vip_meas.sum()),
        common_valid_genes=int((vip_meas & gw_meas).sum()), retrieval_genes=int(keep.sum()), vcc_genes_dropped=int(drop.sum()),
        centered_cos_median=float(np.median(cen)), raw_cos_median=float(np.median(raw)),
        strong_quartile_n=int(strong.sum()), strong_quartile_centered_cos_median=float(np.median(cen[strong])),
        top100_sign_agreement_median=float(np.median(sign)),
        retrieval=dict(score=float(obs), mean_normalized_rank=float(r.mean()), null_q99=q99, null_median=float(np.median(null)),
                       null_max=float(null.max()), perm_p=pval, top1=float((rank_int < 1).mean()), top5=float((rank_int < 5).mean()),
                       top10=float((rank_int < 10).mean()), n_perm=N_PERM, perm_seed=PERM_SEED),
        split_half=dict(per_seed_median=per_seed_median, per_seed_n={sd: int(elig[(elig.seed == sd) & elig.eligible].shape[0]) for sd in seeds},
                        n_all_seeds=len(all5), median_of_target_means=float(np.median(sh_vals)) if len(sh_vals) else None,
                        positive_fraction=float((sh_vals > 0).mean()) if len(sh_vals) else None),
        nan_inf=nan_inf)
    from scipy.stats import spearmanr
    res["secondary"] = dict(spearman_centered_cos_vs_vip_n_cells=float(spearmanr(cen, [n_cells[t] for t in comp]).correlation),
                            spearman_norm_vip_vs_gwps=float(spearmanr(np.linalg.norm(A, axis=1), gnorm).correlation))
    g = res
    gate = dict(shared_targets_n_ge20=n >= GATES["shared_ge20"],
                centered_cos_median=g["centered_cos_median"] >= GATES["centered_cos_median"],
                strong_quartile_cos_median=g["strong_quartile_centered_cos_median"] >= GATES["strong_q_cos_median"],
                top100_sign_agreement_median=g["top100_sign_agreement_median"] >= GATES["top100_sign_median"],
                retrieval_gt_null_q99=g["retrieval"]["score"] > q99,
                split_half_median=(g["split_half"]["median_of_target_means"] or -9) >= GATES["split_half_median"],
                split_half_positive_frac=(g["split_half"]["positive_fraction"] or -9) >= GATES["split_half_positive_frac"],
                nan_inf_zero=nan_inf == 0)
    res["gates"] = gate
    res["verdict"] = "PASS" if all(gate.values()) else "FAIL"
    (EXP / "vip_replogle_gwps_comparison.json").write_text(json.dumps(dict(res, null_distribution=null.tolist()), indent=1, default=str))
    tm = pd.DataFrame(dict(target=comp, vip_n_cells=[n_cells[t] for t in comp], centered_cos=cen, raw_cos=raw, top100_sign_agree=sign,
                           gwps_norm=gnorm, strong_quartile=strong, retrieval_rank=rank_int, normalized_rank=r,
                           split_half_mean_cos=[sh_score.get(t, np.nan) for t in comp]))
    tm.to_csv(EXP / "vip_target_metrics.csv", index=False)
    L = ["# VIP vs Replogle K562 GWPS — pre-registered comparison (definitions: vip_evaluation_definitions.yaml)", "",
         f"verdict: **{res['verdict']}**", "", "| gate | threshold | observed | pass |", "|---|---|---|---|",
         f"| shared targets (VIP n>=20, in GWPS) | >= 80 | {n} | {gate['shared_targets_n_ge20']} |",
         f"| centered cosine median | >= 0.10 | {res['centered_cos_median']:.4f} | {gate['centered_cos_median']} |",
         f"| strong-quartile centered cosine median (n={res['strong_quartile_n']}) | >= 0.25 | {res['strong_quartile_centered_cos_median']:.4f} | {gate['strong_quartile_cos_median']} |",
         f"| top-100 sign agreement median | >= 0.55 | {res['top100_sign_agreement_median']:.4f} | {gate['top100_sign_agreement_median']} |",
         f"| retrieval score (1 - mean norm. rank) | > null q99 {q99:.4f} | {obs:.4f} (perm p {pval:.4f}) | {gate['retrieval_gt_null_q99']} |",
         f"| VIP split-half median (n={len(all5)}) | >= 0.20 | {res['split_half']['median_of_target_means']:.4f} | {gate['split_half_median']} |",
         f"| VIP split-half positive fraction | >= 0.70 | {res['split_half']['positive_fraction']:.4f} | {gate['split_half_positive_frac']} |",
         f"| NaN / Inf | = 0 | {nan_inf} | {gate['nan_inf_zero']} |", "",
         f"- genes: GWPS measured {res['gwps_measured_genes']}, VIP measured {res['vip_measured_axis_genes']}, common {res['common_valid_genes']}, "
         f"retrieval axis {res['retrieval_genes']} (VCC genes dropped {res['vcc_genes_dropped']})",
         f"- raw cosine median {res['raw_cos_median']:.4f}; retrieval top-1/5/10 {res['retrieval']['top1']:.3f}/{res['retrieval']['top5']:.3f}/"
         f"{res['retrieval']['top10']:.3f}; null median {res['retrieval']['null_median']:.4f}, max {res['retrieval']['null_max']:.4f}",
         f"- split-half per-seed medians {res['split_half']['per_seed_median']} (n {res['split_half']['per_seed_n']})",
         f"- secondary: {json.dumps(res['secondary'])}", "", "Per-target table: `vip_target_metrics.csv`.", ""]
    (EXP / "vip_replogle_gwps_comparison.md").write_text("\n".join(L))
    print(json.dumps({k: v for k, v in res.items()}, indent=1, default=str))


if __name__ == "__main__":
    main()
