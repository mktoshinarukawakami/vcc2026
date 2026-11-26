"""Real VIP pseudobulk extraction from the read-only bridge (124 VCC exact targets + NO-TARGET), steps 1-5 of the
2026-10-14 instruction: aggregation, count-conservation audit, target-pooled response, guide-balanced response,
five-seed split-half (continuous alternation). Uses ONLY the library in scripts/vip_pseudobulk_design.py.

- bridge: every file re-hashed against vip_bridge_matrix_audit.json first (stop on mismatch); never written
- i.bin / x.bin: numpy.memmap, selected columns read per contiguous run (no CSC object, no selected-cell copy)
- counts: uint64 on the 19068 source axis, then many-to-one onto the official 18533 axis (unmapped / ambiguous
  features dropped, unmeasured official genes masked)
- conservation audit (exact integer identities, stop on any failure):
    every group's source-axis total == sum nCount_RNA of its cells (column sums == nCount_RNA was audited)
    target vector == sum of its guide vectors; per seed: half A + half B == full, for targets and NO-TARGET samples
    sum over targets + NO-TARGET samples == sum nCount_RNA of all selected cells
    official-axis totals + dropped-feature counts == source-axis totals; CTRL contributes nothing
- deltas: existing pseudobulk transform (pc 3e5) via the library; unmeasured genes NaN
Outputs: data/interim/vip_k562_filtered_pseudobulk/ (written to a .tmp.<pid> directory, renamed only after the
audit passes) and experiments/vip_k562_family_bulk/vip_count_conservation_audit.{md,json},
vip_pseudobulk_responses.{md,json}, vip_split_half_*.tsv.

CLI (inside a capped scope): python scripts/vip_pseudobulk_extract.py
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import vip_pseudobulk_design as vpd  # noqa: E402

EXP = vpd.EXP
FINAL = REPO / "data" / "interim" / "vip_k562_filtered_pseudobulk"


def cos(a, b):
    return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-300))


def main():
    t0 = time.time()
    if FINAL.exists():
        sys.exit(f"STOP: {FINAL} already exists (never overwritten)")
    vb = vpd.verify_bridge()
    if not vb["all_match"]:
        sys.exit(f"STOP: bridge hash mismatch {vb}")
    print(f"bridge hashes ok ({vb['n_recorded']} files) {time.time() - t0:.0f}s", flush=True)
    meta = vpd.read_meta()
    mdir = vpd.BRIDGE / "matrices" / "RNA__counts"
    cells = (mdir / "cells.txt").read_text().split("\n")[:-1]
    feats = (mdir / "features.txt").read_text().split("\n")[:-1]
    col_of = {c: k for k, c in enumerate(cells)}
    meta["col"] = [col_of[b] for b in meta.index]
    vcc = pd.read_csv(vpd.PERTS)["target_gene"].astype(str).tolist()
    targets = [t for t in vcc if t in set(meta.gene)]
    samples = sorted(meta["sample"].unique())
    assert len(targets) == 124 and len(samples) == 48
    plan = vpd.build_membership(meta, targets, samples, vpd.SEEDS)
    p = np.fromfile(mdir / "p.bin", dtype="<i4").astype(np.int64)
    i_mm = np.memmap(mdir / "i.bin", dtype="<i4", mode="r")
    x_mm = np.memmap(mdir / "x.bin", dtype="<f8", mode="r")
    sel_total = float(meta.loc[meta.gene.isin(targets) | (meta.gene == vpd.NTC_LABEL), "nCount_RNA"].sum())
    assert vpd.uint64_headroom_ok(0, sel_total), "uint64 headroom"
    acc_src = vpd.aggregate_columns(p, i_mm, x_mm, plan["cols"], plan["member"], len(feats), len(plan["groups"]))
    print(f"aggregated {len(plan['cols'])} cells into {len(plan['groups'])} groups {time.time() - t0:.0f}s", flush=True)
    fmap = pd.read_csv(EXP / "vip_feature_axis_design.csv", keep_default_na=False)
    assert list(fmap.source_feature) == feats
    official = pd.read_csv(vpd.OFFICIAL)["gene_name"].astype(str).tolist()
    acc, measured = vpd.remap_features(acc_src, fmap.official_index.to_numpy(), len(official))
    G, groups = plan["gid"], plan["groups"]

    # ---------------- count conservation audit ----------------
    au = {}
    src_tot = acc_src.sum(axis=1).astype(np.float64)
    au["group_total_eq_ncount_sum"] = int((src_tot == plan["total"]).sum())
    au["n_groups"] = len(groups)
    ok_guides = all(np.array_equal(acc_src[G[("target", t)]],
                                   np.sum([acc_src[G[k]] for k in G if k[0] == "guide" and k[1] == t], axis=0, dtype=np.uint64))
                    for t in targets)
    au["target_eq_sum_of_guides"] = ok_guides
    ok_split_t = all(np.array_equal(acc_src[G[("target", t)]], acc_src[G[("split_target", sd, t, 0)]] + acc_src[G[("split_target", sd, t, 1)]])
                     for sd in vpd.SEEDS for t in targets)
    ok_split_n = all(np.array_equal(acc_src[G[("ntc_sample", s)]],
                                    acc_src[G[("split_ntc_sample", sd, s, 0)]] + acc_src[G[("split_ntc_sample", sd, s, 1)]])
                     for sd in vpd.SEEDS for s in samples)
    au["split_target_A_plus_B_eq_full"] = ok_split_t
    au["split_ntc_A_plus_B_eq_full"] = ok_split_n
    tsum = int(sum(int(src_tot[G[("target", t)]]) for t in targets) + sum(int(src_tot[G[("ntc_sample", s)]]) for s in samples))
    au["targets_plus_ntc_total"] = tsum
    au["selected_cells_ncount_total"] = int(sel_total)
    au["selected_total_conserved"] = tsum == int(sel_total)
    dropped = fmap.official_index.to_numpy() < 0
    off_tot = acc.sum(axis=1).astype(np.float64)
    drop_tot = acc_src[:, dropped].sum(axis=1).astype(np.float64)
    au["official_plus_dropped_eq_source"] = bool(np.array_equal(off_tot + drop_tot, src_tot))
    au["dropped_feature_count_share_median"] = float(np.median(drop_tot / np.maximum(src_tot, 1)))
    au["ctrl_cells_selected"] = int(meta.loc[meta.gene == vpd.CTRL_LABEL, "col"].isin(plan["cols"]).sum())
    au["max_count_value"] = int(acc_src.max())
    au["uint64_headroom_ok"] = vpd.uint64_headroom_ok(int(acc_src.max()), 0)
    au["unmeasured_official_counts_zero"] = int(acc[:, ~measured].sum()) == 0
    au["pass"] = (au["group_total_eq_ncount_sum"] == len(groups) and ok_guides and ok_split_t and ok_split_n
                  and au["selected_total_conserved"] and au["official_plus_dropped_eq_source"] and au["ctrl_cells_selected"] == 0
                  and au["unmeasured_official_counts_zero"])
    (EXP / "vip_count_conservation_audit.json").write_text(json.dumps(au, indent=1))
    (EXP / "vip_count_conservation_audit.md").write_text(
        "# VIP pseudobulk — count conservation audit (exact integer identities)\n\n"
        f"verdict: **{'PASS' if au['pass'] else 'FAIL'}**\n\n" + "\n".join(f"- {k}: {v}" for k, v in au.items()) + "\n")
    print(json.dumps(au), flush=True)
    if not au["pass"]:
        sys.exit("STOP: count conservation audit failed")

    # ---------------- responses ----------------
    d = vpd.compute_deltas(acc, measured, plan, meta)
    print(f"deltas computed {time.time() - t0:.0f}s", flush=True)
    off_idx = {o: k for k, o in enumerate(official)}
    kd = pd.DataFrame([dict(target=t, own_gene_measured=bool(t in off_idx and measured[off_idx[t]]),
                            own_gene_delta=float(d["primary"][t][off_idx[t]]) if t in off_idx and measured[off_idx[t]] else np.nan,
                            n_cells=int(plan["n_cells"][G[("target", t)]])) for t in targets])
    # guide diagnostics (recorded, not gated): measured genes, own gene excluded; every vector centered by the mean over
    # its own family (primary over the 124 targets, guide-balanced over the 118, single guides over all usable guides)
    valid = measured.copy()
    gb_t = [t for t in targets if d["guide_balanced"][t] is not None]
    mean_p = np.vstack([np.nan_to_num(d["primary"][t]) for t in targets]).mean(0)
    mean_g = np.vstack([np.nan_to_num(d["guide_balanced"][t]) for t in gb_t]).mean(0)
    usable = {t: sorted(k for k in G if k[0] == "guide" and k[1] == t and plan["n_cells"][G[k]] >= vpd.GATES["guide_usable_min_cells"])
              for t in targets}
    mean_u = np.vstack([np.nan_to_num(d["guide"][k[1:]]) for t in targets for k in usable[t]]).mean(0)
    rows = []
    for t in gb_t:
        v = valid.copy()
        if t in off_idx:
            v[off_idx[t]] = False
        prim_c = np.nan_to_num(d["primary"][t]) - mean_p
        gb_c = np.nan_to_num(d["guide_balanced"][t]) - mean_g
        gv = [np.nan_to_num(d["guide"][k[1:]]) - mean_u for k in usable[t]]
        top = np.flatnonzero(v)[np.argsort(-np.abs(prim_c[v]))[:100]]
        pair_cos, pair_sign = [], []
        for x1 in range(len(gv)):
            for x2 in range(x1 + 1, len(gv)):
                pair_cos.append(cos(gv[x1][v], gv[x2][v]))
                pair_sign.append(float(np.mean(np.sign(gv[x1][top]) == np.sign(gv[x2][top]))))
        rows.append(dict(target=t, n_usable_guides=len(gv), min_guide_cells=int(min(plan["n_cells"][G[k]] for k in usable[t])),
                         n_cells=int(plan["n_cells"][G[("target", t)]]),
                         pooled_vs_guide_balanced_centered_cos=cos(prim_c[v], gb_c[v]),
                         between_guide_cos_median=float(np.median(pair_cos)),
                         between_guide_top100_sign_agree_median=float(np.median(pair_sign))))
    gdiag = pd.DataFrame(rows)
    from scipy.stats import spearmanr
    resp = dict(n_targets=len(targets), kd_measured=int(kd.own_gene_measured.sum()),
                kd_own_gene_delta_median=float(kd.own_gene_delta.median()), kd_frac_negative=float((kd.own_gene_delta < 0).mean()),
                kd_frac_lt_minus0_5=float((kd.own_gene_delta < -0.5).mean()),
                guide_balanced_targets=len(gb_t), pooled_vs_guide_balanced_centered_cos_median=float(gdiag.pooled_vs_guide_balanced_centered_cos.median()),
                between_guide_cos_median=float(gdiag.between_guide_cos_median.median()),
                between_guide_sign_agree_median=float(gdiag.between_guide_top100_sign_agree_median.median()),
                spearman_between_guide_cos_vs_min_guide_cells=float(spearmanr(gdiag.between_guide_cos_median, gdiag.min_guide_cells).correlation),
                spearman_between_guide_cos_vs_n_cells=float(spearmanr(gdiag.between_guide_cos_median, gdiag.n_cells).correlation),
                nan_inf_in_measured_primary=int(sum((~np.isfinite(d["primary"][t][measured])).sum() for t in targets)))
    kd.to_csv(EXP / "vip_kd_check.tsv", sep="\t", index=False)
    gdiag.to_csv(EXP / "vip_guide_diagnostics.tsv", sep="\t", index=False)

    # ---------------- split-half bookkeeping ----------------
    hashes, elig_rows, tcount_rows, ncount_rows = {}, [], [], []
    for sd in vpd.SEEDS:
        tA = plan["groups_cells"][("split_target_half", sd, 0)]
        tB = plan["groups_cells"][("split_target_half", sd, 1)]
        nA = plan["groups_cells"][("split_ntc_half", sd, 0)]
        nB = plan["groups_cells"][("split_ntc_half", sd, 1)]
        hashes[sd] = dict(target=hashlib.sha256(("\n".join(sorted(tA)) + "|" + "\n".join(sorted(tB))).encode()).hexdigest(),
                          ntc=hashlib.sha256(("\n".join(sorted(nA)) + "|" + "\n".join(sorted(nB))).encode()).hexdigest(),
                          target_overlap=len(set(tA) & set(tB)), ntc_overlap=len(set(nA) & set(nB)),
                          target_union_full=set(tA) | set(tB) == set(meta.index[meta.gene.isin(targets)]),
                          ntc_union_full=set(nA) | set(nB) == set(meta.index[meta.gene == vpd.NTC_LABEL]),
                          ntc_shared_with_targets=len((set(nA) | set(nB)) & (set(tA) | set(tB))))
        for t in targets:
            a = int(plan["n_cells"][G[("split_target", sd, t, 0)]]) if ("split_target", sd, t, 0) in G else 0
            b = int(plan["n_cells"][G[("split_target", sd, t, 1)]]) if ("split_target", sd, t, 1) in G else 0
            n = a + b
            reason = "" if (n >= 40 and min(a, b) >= 15) else ("n_cells < 40" if n < 40 else f"half < 15 (A {a}, B {b})")
            tcount_rows.append(dict(seed=sd, target=t, n_cells=n, half_A=a, half_B=b))
            elig_rows.append(dict(seed=sd, target=t, n_cells=n, eligible=reason == "", reason=reason))
        for s in samples:
            ncount_rows.append(dict(seed=sd, sample=s, ntc_A=int(plan["n_cells"][G[("split_ntc_sample", sd, s, 0)]]) if ("split_ntc_sample", sd, s, 0) in G else 0,
                                    ntc_B=int(plan["n_cells"][G[("split_ntc_sample", sd, s, 1)]]) if ("split_ntc_sample", sd, s, 1) in G else 0))
    elig = pd.DataFrame(elig_rows)
    pd.DataFrame(tcount_rows).to_csv(EXP / "vip_split_half_target_counts.tsv", sep="\t", index=False)
    pd.DataFrame(ncount_rows).to_csv(EXP / "vip_split_half_ntc_sample_counts.tsv", sep="\t", index=False)
    elig.to_csv(EXP / "vip_split_half_eligibility.tsv", sep="\t", index=False)
    split_info = dict(assignment=hashes, distinct_target_hashes=len({h["target"] for h in hashes.values()}),
                      distinct_ntc_hashes=len({h["ntc"] for h in hashes.values()}),
                      eligible_by_seed={sd: int(elig[(elig.seed == sd) & elig.eligible].shape[0]) for sd in vpd.SEEDS},
                      eligible_all_seeds=sorted(set.intersection(*[set(elig[(elig.seed == sd) & elig.eligible].target) for sd in vpd.SEEDS])),
                      n_ge40=int((elig[elig.seed == vpd.SEEDS[0]].n_cells >= 40).sum()),
                      excluded_n_ge40=elig[(elig.n_cells >= 40) & ~elig.eligible][["seed", "target", "reason"]].to_dict("records"))
    split_info["n_eligible_all_seeds"] = len(split_info["eligible_all_seeds"])
    resp["split_half"] = split_info

    # ---------------- write outputs atomically ----------------
    tmp = FINAL.parent / f"{FINAL.name}.tmp.{os.getpid()}"
    tmp.mkdir()
    np.save(tmp / "counts_official_uint64.npy", acc)
    np.save(tmp / "measured_official.npy", measured)
    gtab = pd.DataFrame([dict(group=k, kind=key[0], key=json.dumps(list(key), default=str), n_cells=int(plan["n_cells"][k]),
                              total_nCount_RNA=float(plan["total"][k])) for k, key in enumerate(groups)])
    gtab.to_parquet(tmp / "groups.parquet", index=False)
    np.save(tmp / "sample_ntc_cpm_official.npy", d["sample_cpm"])
    np.save(tmp / "primary_delta_official.npy", np.vstack([d["primary"][t] for t in targets]))
    np.save(tmp / "guide_balanced_delta_official.npy", np.vstack([d["guide_balanced"][t] for t in gb_t]))
    np.save(tmp / "split_delta_official.npy", np.stack([np.vstack([d["split"][(sd, t, h)] for t in targets]) for sd in vpd.SEEDS for h in (0, 1)]))
    (tmp / "index.json").write_text(json.dumps(dict(targets=targets, guide_balanced_targets=gb_t, samples=samples, seeds=vpd.SEEDS,
                                                    split_layout="[seed0 A, seed0 B, seed1 A, ...] x targets x official genes",
                                                    official_axis="data/external/vcc_2026_controls/gene_names.csv order",
                                                    pc=vpd.PC, design_module_sha256=vpd.sha256(REPO / "scripts" / "vip_pseudobulk_design.py"),
                                                    bridge_audit_json_sha256=vpd.sha256(vpd.AUDIT_JSON)), indent=1))
    (tmp / "checksums.json").write_text(json.dumps({q.name: vpd.sha256(q) for q in sorted(tmp.iterdir()) if q.name != "checksums.json"}, indent=1))
    os.rename(tmp, FINAL)
    resp["output_dir"] = str(FINAL)
    resp["output_bytes"] = int(sum(q.stat().st_size for q in FINAL.iterdir()))
    resp["seconds"] = round(time.time() - t0, 1)
    (EXP / "vip_pseudobulk_responses.json").write_text(json.dumps(resp, indent=1, default=str))
    L = ["# VIP pseudobulk — responses (target-pooled, guide-balanced, split-half bookkeeping)", "",
         f"- KD sanity (own-gene delta, primary, pc 3e5): measured {resp['kd_measured']}/124, median {resp['kd_own_gene_delta_median']:.3f}, "
         f"negative {resp['kd_frac_negative']:.1%}, < -0.5 {resp['kd_frac_lt_minus0_5']:.1%}",
         f"- guide-balanced targets {resp['guide_balanced_targets']}; pooled vs guide-balanced centered cosine median "
         f"{resp['pooled_vs_guide_balanced_centered_cos_median']:.3f}; between-guide cosine median {resp['between_guide_cos_median']:.3f}; "
         f"between-guide top-100 sign agreement median {resp['between_guide_sign_agree_median']:.3f}; Spearman(between-guide cos, "
         f"min guide cells) {resp['spearman_between_guide_cos_vs_min_guide_cells']:.3f}, (.., n_cells) {resp['spearman_between_guide_cos_vs_n_cells']:.3f}",
         f"- NaN/Inf in measured primary entries: {resp['nan_inf_in_measured_primary']}",
         f"- split-half: distinct assignment hashes target {split_info['distinct_target_hashes']}/5, NTC {split_info['distinct_ntc_hashes']}/5; "
         f"eligible by seed {split_info['eligible_by_seed']}; all seeds {split_info['n_eligible_all_seeds']}",
         f"- n>=40 targets excluded in some seed: {split_info['excluded_n_ge40']}",
         f"- assignment checks: {json.dumps({sd: {k: v for k, v in h.items() if k not in ('target', 'ntc')} for sd, h in hashes.items()})}",
         f"- outputs: {FINAL} ({resp['output_bytes'] / 2**20:.1f} MiB), {resp['seconds']} s", ""]
    (EXP / "vip_pseudobulk_responses.md").write_text("\n".join(L))
    print(json.dumps({k: v for k, v in resp.items() if k != "split_half"}, indent=1), flush=True)


if __name__ == "__main__":
    main()
