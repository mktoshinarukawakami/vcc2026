"""Synthetic unit tests for the VIP pseudobulk library (scripts/vip_pseudobulk_design.py). No VIP counts are read.

A small random CSC (written to binary files and read back through numpy.memmap, as in the real extraction) with
targets, guides, samples, NO-TARGET and CTRL cells, empty columns and a metadata order that differs from the
matrix column order. Every library result is compared with an independent dense-numpy reference.

Tests: target pooled raw sum; sample-specific NO-TARGET CPM; UMI-weighted matched control; guide-balanced
aggregation; feature many-to-one raw-count aggregation; missing-feature mask; CTRL exclusion; deterministic
five-seed split-half (continuous alternation: per-stratum and global balance, distinct seed hashes, overlap 0, union full); independent NO-TARGET halves; dense-reference exact match (incl. split halves); uint64 /
float-exactness overflow guards; cell-order mapping; batch-boundary invariance; and pb_delta == the existing
load_gwps_bulk_k562 transform (pc = 3e5) bit-for-bit on real GWPS rows (shared formula, not a new one).
Counts must match exactly; floating results to rtol 1e-12 + atol 1e-12 (max abs differences are recorded).

CLI: python scripts/vip_pseudobulk_synthetic_test.py   -> experiments/vip_k562_family_bulk/vip_pseudobulk_synthetic_tests.json
"""
from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import vip_pseudobulk_design as vpd  # noqa: E402

OUT = REPO / "experiments" / "vip_k562_family_bulk" / "vip_pseudobulk_synthetic_tests.json"
RTOL = 1e-12
ATOL = 1e-12   # log2-scale values; summation-order rounding is ~1e-16 (BLAS w @ C vs loop sums)
FLOAT_DIFF = {}


def close(name, a, b):
    a, b = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    m = ~(np.isnan(a) & np.isnan(b))
    diff = float(np.max(np.abs(a[m] - b[m]))) if m.any() else 0.0
    FLOAT_DIFF[name] = max(FLOAT_DIFF.get(name, 0.0), diff)
    return bool(np.allclose(a, b, rtol=RTOL, atol=ATOL, equal_nan=True))


def make_case(seed=20261014):
    rng = np.random.default_rng(seed)
    n_src, n_cells = 40, 360
    targets = ["TA", "TB", "TC", "TD"]
    samples = ["S1", "S2", "S3", "S4"]
    gene = rng.choice(targets + ["NO-TARGET"] * 3 + ["CTRL", "OTHER"], size=n_cells)
    guide = np.array([f"{g}g{rng.integers(0, 3)}" for g in gene], dtype=object)
    sample = rng.choice(samples, size=n_cells)
    X = rng.poisson(0.8, size=(n_src, n_cells)).astype(np.float64)
    X[:, rng.choice(n_cells, 6, replace=False)] = 0.0                 # empty columns
    X[:, gene == "CTRL"] += 1e6                                       # leakage detector: CTRL must never be summed
    barcodes = np.array([f"BC{k:05d}-1" for k in range(n_cells)])
    feats = [f"F{k:02d}" for k in range(n_src)]
    # official axis: 36 genes; F00/F01 -> O00 (many-to-one), F02 dropped (ambiguous), O30..O35 unmeasured
    src_to_off = np.array([0, 0, -1] + [k - 2 for k in range(3, 32)] + [-1] * 8)
    n_off = 36
    meta = pd.DataFrame(dict(gene=gene, guide=guide, sample=sample, nCount_RNA=X.sum(axis=0),
                             nFeature_RNA=(X > 0).sum(axis=0).astype(float)), index=barcodes)
    perm = rng.permutation(n_cells)                                   # metadata order != matrix column order
    meta = meta.iloc[perm]
    return dict(X=X, meta=meta, barcodes=barcodes, feats=feats, targets=targets, samples=samples,
                src_to_off=src_to_off, n_off=n_off)


def write_csc(X, d: Path):
    nz_p = [0]
    ii, xx = [], []
    for j in range(X.shape[1]):
        r = np.flatnonzero(X[:, j])
        ii.append(r.astype("<i4"))
        xx.append(X[r, j].astype("<f8"))
        nz_p.append(nz_p[-1] + len(r))
    np.array(nz_p, dtype="<i4").tofile(d / "p.bin")
    np.concatenate(ii).tofile(d / "i.bin")
    np.concatenate(xx).tofile(d / "x.bin")
    p = np.fromfile(d / "p.bin", dtype="<i4").astype(np.int64)
    return p, np.memmap(d / "i.bin", dtype="<i4", mode="r"), np.memmap(d / "x.bin", dtype="<f8", mode="r")


def dense_reference(c, seeds):
    """Independent dense computation (loops over cells; does not call the library's aggregation)."""
    X, meta, bc = c["X"], c["meta"], list(c["barcodes"])
    col = {b: k for k, b in enumerate(bc)}
    off_rows = np.zeros((c["n_off"], X.shape[0]))
    for j, o in enumerate(c["src_to_off"]):
        if o >= 0:
            off_rows[o, j] = 1.0
    Xo = off_rows @ X                                                 # official-axis dense counts
    measured = off_rows.sum(axis=1) > 0

    def csum(cells):
        return Xo[:, [col[b] for b in cells]].sum(axis=1) if len(cells) else np.zeros(c["n_off"])

    def ncount(cells):
        return float(meta.loc[list(cells), "nCount_RNA"].sum())

    ref = dict(measured=measured, target={}, ntc_sample={}, ntc_total={}, guide={}, split={})
    for s in c["samples"]:
        cells = meta.index[(meta.gene == "NO-TARGET") & (meta["sample"] == s)]
        ref["ntc_sample"][s], ref["ntc_total"][s] = csum(cells), ncount(cells)
    for t in c["targets"]:
        ref["target"][t] = csum(meta.index[meta.gene == t])
        for g in sorted(set(meta.guide[meta.gene == t])):
            ref["guide"][(t, g)] = csum(meta.index[(meta.gene == t) & (meta.guide == g)])
    for seed in seeds:
        sel = meta[meta.gene.isin(c["targets"])]
        h = vpd.split_half_assign(list(sel.index), list(zip(sel.gene, sel.guide, sel["sample"])), seed)
        nm = meta[meta.gene == "NO-TARGET"]
        nh = vpd.split_half_assign(list(nm.index), list(zip(nm.guide, nm["sample"])), seed)
        for half in (0, 1):
            for t in c["targets"]:
                ref["split"][(seed, "t", t, half)] = csum(sel.index[(sel.gene == t) & (h == half)])
            for s in c["samples"]:
                ref["split"][(seed, "n", s, half)] = csum(nm.index[(nm["sample"] == s) & (nh == half)])
    return ref


def main():
    seeds = vpd.SEEDS
    c = make_case()
    res = {}
    with tempfile.TemporaryDirectory() as td:
        p, i_mm, x_mm = write_csc(c["X"], Path(td))
        meta = c["meta"].copy()
        col_of = {b: k for k, b in enumerate(c["barcodes"])}
        meta["col"] = [col_of[b] for b in meta.index]                 # cell-order mapping by barcode
        plan = vpd.build_membership(meta, c["targets"], c["samples"], seeds)
        acc_src = vpd.aggregate_columns(p, i_mm, x_mm, plan["cols"], plan["member"], len(c["feats"]), len(plan["groups"]))
        acc_small = vpd.aggregate_columns(p, i_mm, x_mm, plan["cols"], plan["member"], len(c["feats"]), len(plan["groups"]),
                                          batch_entries=7)
        acc, measured = vpd.remap_features(acc_src, c["src_to_off"], c["n_off"])
        ref = dense_reference(c, seeds)
        G = plan["gid"]
        eq = lambda a, b: bool(np.array_equal(np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)))
        res["target_pooled_raw_sum"] = all(eq(acc[G[("target", t)]], ref["target"][t]) for t in c["targets"])
        res["guide_raw_sum"] = all(eq(acc[G[("guide",) + k]], v) for k, v in ref["guide"].items())
        res["ntc_sample_raw_sum"] = all(eq(acc[G[("ntc_sample", s)]], ref["ntc_sample"][s]) for s in c["samples"])
        res["split_half_raw_sums_dense_exact"] = all(
            eq(acc[G[("split_target", sd, t, h)] if kind == "t" else G[("split_ntc_sample", sd, t, h)]], v)
            for (sd, kind, t, h), v in ref["split"].items())
        res["batch_boundary_invariance"] = bool(np.array_equal(acc_src, acc_small))
        res["ctrl_exclusion"] = (not meta.loc[meta.gene == "CTRL", "col"].isin(plan["cols"]).any()) and float(acc.max()) < 1e5
        res["missing_feature_mask"] = bool(np.array_equal(measured, ref["measured"])) and int(acc[:, ~measured].sum()) == 0
        # many-to-one: official O00 = F00 + F01 for every group
        res["feature_many_to_one_raw_sum"] = bool(np.array_equal(acc[:, 0], acc_src[:, 0] + acc_src[:, 1]))
        # derived quantities vs dense formulas
        d = vpd.compute_deltas(acc, measured, plan, meta)
        ok_cs, ok_ct, ok_dt, ok_gb = True, True, True, True
        S = c["samples"]
        Cs_ref = np.vstack([1e6 * ref["ntc_sample"][s] / ref["ntc_total"][s] for s in S])
        ok_cs = close("sample_cpm", d["sample_cpm"], Cs_ref)
        for t in c["targets"]:
            cells = meta.index[meta.gene == t]
            w = np.array([meta.loc[cells[meta.loc[cells, "sample"] == s], "nCount_RNA"].sum() for s in S])
            w = w / w.sum()
            Ct = sum(w[k] * Cs_ref[k] for k in range(len(S)))
            ok_ct &= close("matched_control", d["matched_control"][t], Ct)
            tot = float(meta.loc[cells, "nCount_RNA"].sum())
            Tt = 1e6 * ref["target"][t] / tot
            sh = (Tt * tot + vpd.PC * Ct) / (tot + vpd.PC)
            dref = np.log2((sh + 1e-9) / (Ct + 1e-9))
            dref[~ref["measured"]] = np.nan
            ok_dt &= close("primary_delta", d["primary"][t], dref)
            # guide-balanced reference
            gl = []
            for g in sorted(set(meta.guide[meta.gene == t])):
                gc = cells[meta.loc[cells, "guide"] == g]
                if len(gc) < vpd.GATES["guide_usable_min_cells"]:
                    continue
                wg = np.array([meta.loc[gc[meta.loc[gc, "sample"] == s], "nCount_RNA"].sum() for s in S])
                wg = wg / wg.sum()
                Cg = sum(wg[k] * Cs_ref[k] for k in range(len(S)))
                tg = float(meta.loc[gc, "nCount_RNA"].sum())
                shg = (1e6 * ref["guide"][(t, g)] / tg * tg + vpd.PC * Cg) / (tg + vpd.PC)
                gl.append(np.log2((shg + 1e-9) / (Cg + 1e-9)))
            gref = np.mean(gl, axis=0) if len(gl) >= vpd.GATES["guide_balanced_min_usable_guides"] else None
            if gref is not None:
                gref[~ref["measured"]] = np.nan
            got = d["guide_balanced"].get(t)
            ok_gb &= (gref is None and got is None) or (got is not None and close("guide_balanced", got, gref))
        res["sample_specific_ntc_cpm"] = ok_cs
        res["umi_weighted_matched_control"] = ok_ct
        res["primary_delta_vs_dense"] = ok_dt
        res["guide_balanced_aggregation"] = ok_gb
        res["unmeasured_delta_is_nan_not_zero"] = all(bool(np.isnan(d["primary"][t][~measured]).all()) for t in c["targets"])
        # split-half determinism / balance / independence
        sel = meta[meta.gene.isin(c["targets"])]
        keys = list(zip(sel.gene, sel.guide, sel["sample"]))
        a1 = [vpd.split_half_assign(list(sel.index), keys, s) for s in seeds]
        a2 = [vpd.split_half_assign(list(sel.index), keys, s) for s in seeds]
        bal = all(abs(int((a[np.array([k == key for k in keys])] == 0).sum()) - int((a[np.array([k == key for k in keys])] == 1).sum())) <= 1
                  for a in a1 for key in set(keys))
        res["split_half_deterministic_5_seeds"] = all(np.array_equal(x, y) for x, y in zip(a1, a2)) and len({x.tobytes() for x in a1}) == 5
        res["split_half_balanced_within_gene_guide_sample"] = bool(bal)
        res["split_half_global_balance_le1"] = all(abs(int((a == 0).sum()) - int((a == 1).sum())) <= 1 for a in a1)
        import hashlib as _h
        res["split_half_5_seed_assignment_hashes_distinct"] = len({_h.sha256(a.tobytes()).hexdigest() for a in a1}) == 5
        ok_t = True
        for sd in seeds:
            tA = set(plan["groups_cells"][("split_target_half", sd, 0)])
            tB = set(plan["groups_cells"][("split_target_half", sd, 1)])
            ok_t &= tA.isdisjoint(tB) and (tA | tB) == set(sel.index)
        res["split_half_target_overlap0_union_full"] = bool(ok_t)
        nm = meta[meta.gene == "NO-TARGET"]
        ok_ind = True
        for sd in seeds:
            nA = set(plan["groups_cells"][("split_ntc_half", sd, 0)])
            nB = set(plan["groups_cells"][("split_ntc_half", sd, 1)])
            tA = set(plan["groups_cells"][("split_target_half", sd, 0)])
            ok_ind &= nA.isdisjoint(nB) and (nA | nB) == set(nm.index) and tA.isdisjoint(nA | nB)
        res["independent_ntc_halves"] = bool(ok_ind)
        res["cell_order_mapping"] = not np.array_equal(meta["col"].to_numpy(), np.arange(len(meta))) and res["target_pooled_raw_sum"]
        # guards
        bad = Path(td) / "bad"
        bad.mkdir()
        Xb = np.zeros((3, 2))
        Xb[0, 0] = 2.0 ** 53
        pb, ib, xb = write_csc(Xb, bad)
        try:
            vpd.aggregate_columns(pb, ib, xb, [0], [[0]], 3, 1)
            res["overflow_guard_float_exactness"] = False
        except OverflowError:
            res["overflow_guard_float_exactness"] = True
        Xb[0, 0] = 1.5
        pb, ib, xb = write_csc(Xb, bad)
        try:
            vpd.aggregate_columns(pb, ib, xb, [0], [[0]], 3, 1)
            res["non_integer_guard"] = False
        except ValueError:
            res["non_integer_guard"] = True
        res["uint64_overflow_guard"] = vpd.uint64_headroom_ok(np.iinfo(np.uint64).max - 5, 10) is False and \
            vpd.uint64_headroom_ok(10, 10) is True
    # shared transform == existing load_gwps_bulk_k562 (pc 3e5), bit-for-bit, on real GWPS rows
    import renderer_transfer_backbone_gwps as rtb
    from vcc2026.harmonize.genes import resolve_active_axis
    ax = resolve_active_axis()
    gw = pd.read_parquet(vpd.GWPS_SHRINKABLE).head(5)
    ntc = np.load(rtb.GWPS_BULK_NTC_CPM_PATH)
    ref_d = rtb.load_gwps_bulk_k562(list(gw.target_gene), list(ax.ensembl_ids), {g: k for k, g in enumerate(ax.ensembl_ids)}, 3e5)
    res["pb_delta_equals_existing_gwps_transform_bitwise"] = all(
        np.array_equal(vpd.pb_delta(np.asarray(r.cpm_axis, dtype=np.float64), r.total_t, ntc, 3e5), ref_d[r.target_gene])
        for r in gw.itertuples(index=False))
    out = dict(tests=res, n_tests=len(res), n_pass=sum(bool(v) for v in res.values()),
               verdict="PASS" if all(res.values()) else "FAIL", rtol_float=RTOL, atol_float=ATOL,
               float_max_abs_diff=FLOAT_DIFF, seeds=seeds,
               design_module_sha256=vpd.sha256(REPO / "scripts" / "vip_pseudobulk_design.py"))
    OUT.write_text(json.dumps(out, indent=1, default=str))
    print(json.dumps(out, indent=1, default=str))
    return 0 if out["verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
