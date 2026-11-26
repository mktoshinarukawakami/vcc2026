"""VIP K562 filtered bridge -> pseudobulk DESIGN + metadata-only preflight (no count aggregation yet).

Library part (imported by scripts/vip_pseudobulk_synthetic_test.py and, later, by the real extraction):
  aggregate_columns  sum raw counts of selected CSC columns into groups, straight from p / i / x arrays
                     (numpy.memmap in the real run): columns visited in increasing index order, contiguous runs
                     read once, no full CSC object, no selected-cell CSC copy, no np.asarray of a whole memmap;
                     integer-likeness and non-negativity asserted per batch, uint64 accumulators.
  remap_features     many-source-to-one raw-count summation onto the official axis (+ measured mask; unmeasured
                     official genes stay 0 in counts and False in the mask -- never treated as observed 0).
  sample_weights / matched_control
                     w_ts = sum nCount_RNA(target t cells in sample s) / sum nCount_RNA(target t cells);
                     C_t = sum_s w_ts * C_s, C_s = CPM of the pooled NO-TARGET raw counts of sample s.
  pb_delta           the existing pseudobulk-side transform: pseudocount_shrinkage.shrink_cpm_toward_control
                     (imported, unchanged) followed by the repository's log2 recipe
                     log2((cpm + 1e-9) / (control + 1e-9)) (scripts/source_delta.py, load_gwps_bulk_k562),
                     with the target's matched control as the control vector. pc = 3e5.
  split_half_assign  within each key group, cells ordered by sha256(f"{seed}:{barcode}") and alternated A, B, A, ...
  guide_balanced     per-guide deltas with per-guide sample-matched control, equal-weight mean over usable guides.

CLI:
  python scripts/vip_pseudobulk_design.py preflight
    Verifies every bridge file against the SHA-256 recorded in vip_bridge_matrix_audit.json (stop on mismatch),
    then reads ONLY metadata + p.bin + dim.bin + names (x.bin / i.bin are never read for values). Writes the
    preflight / coverage / feature-axis / I/O / design outputs into experiments/vip_k562_family_bulk/ and exits
    non-zero if any pre-registered gate or expected count fails (nothing is auto-corrected).
"""
from __future__ import annotations

import gzip
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
from pseudocount_shrinkage import shrink_cpm_toward_control  # noqa: E402  (existing function, reused unchanged)

EXP = REPO / "experiments" / "vip_k562_family_bulk"
BRIDGE = REPO / "data" / "interim" / "vip_k562_filtered_bridge"
AUDIT_JSON = EXP / "vip_bridge_matrix_audit.json"
PERTS = REPO / "data" / "external" / "vcc_2026_controls" / "pert_counts.csv"
OFFICIAL = REPO / "data" / "external" / "vcc_2026_controls" / "gene_names.csv"
GTF = REPO / "data" / "external" / "ensembl_gtf" / "Homo_sapiens.GRCh38.110.gtf.gz"
GWPS_SHRINKABLE = REPO / "data" / "interim" / "replogle_k562_gwps_bulk_shrinkable.parquet"
NADIG_ESS = REPO / "data" / "raw" / "nadig_de" / "K562Essential_Log2FoldChange.csv.gz"
REPLOGLE_ESS = REPO / "data" / "raw" / "replogle" / "k562_essential_control_de.h5ad"
MANIFEST = REPO / "data" / "raw" / "vip_k562" / "genome_wide_manifest.txt"

NTC_LABEL, CTRL_LABEL = "NO-TARGET", "CTRL"
PC = 3e5
SEEDS = [2026101401, 2026101402, 2026101403, 2026101404, 2026101405]
EXPECTED = dict(total_cells=326247, samples=48, no_target_cells=7949, ctrl_cells=66, vcc_exact_targets=124,
                vcc_targets_ge20=118, vcc_targets_ge40=79)
GATES = dict(feature_unique_yield_min=0.95, low_ntc_cells_per_sample=20, low_ntc_target_cell_frac_max=0.05,
             replogle_shared_ge20_min=80, projected_peak_ram_gib_max=4.0, projected_temp_disk_gib_max=5.0,
             guide_usable_min_cells=5, guide_balanced_min_usable_guides=2, split_min_total_cells=40, split_min_half_cells=15)
BATCH_ENTRIES = 10_000_000          # entries (i, x pairs) per aggregation batch in the real extraction
GIB = 2 ** 30


# ======================= library =======================
def aggregate_columns(p, i_arr, x_arr, cols, member, n_rows, n_groups, batch_entries=BATCH_ENTRIES):
    """Sum raw counts of the selected columns into groups.

    p: int64 column pointers (len ncol+1); i_arr / x_arr: row indices / values (memmap or array, never copied whole);
    cols: selected column indices; member: (len(cols), K) int64 group ids per selected column (-1 = none), so one
    cell can feed several groups (target, guide, split halves of every seed, ...). Returns uint64 [n_groups, n_rows].
    """
    cols = np.asarray(cols, dtype=np.int64)
    member = np.asarray(member, dtype=np.int64).reshape(len(cols), -1)
    order = np.argsort(cols, kind="stable")
    cols, member = cols[order], member[order]
    acc = np.zeros((n_groups, n_rows), dtype=np.uint64)
    lens = (p[cols + 1] - p[cols]).astype(np.int64)
    start = 0
    while start < len(cols):
        stop = start
        tot = 0
        while stop < len(cols) and (stop == start or tot + lens[stop] <= batch_entries):
            tot += lens[stop]
            stop += 1
        bc, bl, bm = cols[start:stop], lens[start:stop], member[start:stop]
        # contiguous runs of column indices are read with one slice each
        brk = np.flatnonzero(np.diff(bc) != 1) + 1
        xs, ii = [], []
        for run in np.split(np.arange(len(bc)), brk):
            a, b = int(p[bc[run[0]]]), int(p[bc[run[-1]] + 1])
            xs.append(np.array(x_arr[a:b], dtype=np.float64))
            ii.append(np.array(i_arr[a:b], dtype=np.int64))
        x = np.concatenate(xs) if xs else np.zeros(0)
        ii = np.concatenate(ii) if ii else np.zeros(0, np.int64)
        if len(x):
            if not (np.all(x >= 0) and np.all(x == np.rint(x))):
                raise ValueError("non-integer or negative raw count in a selected column")
            if float(x.sum()) >= 2.0 ** 52:
                raise OverflowError("batch sum too large for exact float64 bincount")
        for k in range(bm.shape[1]):
            g = np.repeat(bm[:, k], bl)
            m = g >= 0
            if not m.any():
                continue
            ug, gi = np.unique(g[m], return_inverse=True)
            s = np.bincount(gi * n_rows + ii[m], weights=x[m], minlength=len(ug) * n_rows).reshape(len(ug), n_rows)
            add = np.rint(s).astype(np.uint64)
            room = np.iinfo(np.uint64).max - acc[ug]
            if np.any(add > room):
                raise OverflowError("uint64 accumulator overflow")
            acc[ug] += add
        start = stop
    return acc


def remap_features(acc_src, src_to_off, n_off):
    """Many-source-to-one raw-count sum onto the official axis. src_to_off[j] = official index or -1 (dropped).
    Returns (uint64 [n_groups, n_off], measured mask [n_off])."""
    src_to_off = np.asarray(src_to_off, dtype=np.int64)
    keep = np.flatnonzero(src_to_off >= 0)
    order = keep[np.argsort(src_to_off[keep], kind="stable")]
    offs = src_to_off[order]
    out = np.zeros((acc_src.shape[0], n_off), dtype=np.uint64)
    if len(order):
        starts = np.r_[0, np.flatnonzero(np.diff(offs)) + 1]
        summed = np.add.reduceat(acc_src[:, order], starts, axis=1)
        out[:, offs[starts]] = summed
    measured = np.zeros(n_off, dtype=bool)
    measured[offs] = True
    return out, measured


def cpm(counts, total):
    return 1e6 * np.asarray(counts, dtype=np.float64) / float(total)


def sample_weights(ncount, sample_idx, n_samples):
    w = np.bincount(np.asarray(sample_idx), weights=np.asarray(ncount, dtype=np.float64), minlength=n_samples)
    return w / w.sum()


def matched_control(sample_cpm, w):
    """C_t = sum_s w_ts * C_s; sample_cpm [S, G], w [S]."""
    return np.asarray(w, dtype=np.float64) @ np.asarray(sample_cpm, dtype=np.float64)


def pb_delta(cpm_t, total_t, control_cpm, pc=PC):
    """Existing pseudobulk-side transform (shrink_cpm_toward_control + the repository's log2 recipe)."""
    shrunk = shrink_cpm_toward_control(np.asarray(cpm_t, dtype=np.float64), total_t,
                                       np.asarray(control_cpm, dtype=np.float64), pc)
    return np.log2((shrunk + 1e-9) / (control_cpm + 1e-9))


def split_half_assign(barcodes, keys, seed):
    """0 = half A, 1 = half B. Continuous alternation (adopted 2026-10-14): strata ordered by
    sha256(f"{seed}:{stratum key}"), cells inside a stratum by sha256(f"{seed}:{barcode}"); the concatenated order is
    alternated A, B, A, B ... So every stratum differs by <= 1 between halves AND singleton strata alternate (the
    earlier per-stratum restart at A sent every singleton to A)."""
    hc = np.array([int(hashlib.sha256(f"{seed}:{b}".encode()).hexdigest()[:16], 16) for b in barcodes], dtype=np.uint64)
    kmemo = {}
    hk = np.array([kmemo.setdefault(k, int(hashlib.sha256(f"{seed}:{k}".encode()).hexdigest()[:16], 16)) for k in keys],
                  dtype=np.uint64)
    order = np.lexsort((hc, hk))
    out = np.zeros(len(barcodes), dtype=np.int8)
    out[order[1::2]] = 1
    return out


def guide_balanced(guide_counts, guide_totals, guide_weights, sample_cpm, usable, pc=PC):
    """Equal-weight mean of per-guide deltas over usable guides (each with its own sample-matched control)."""
    ds = [pb_delta(cpm(guide_counts[g], guide_totals[g]), guide_totals[g], matched_control(sample_cpm, guide_weights[g]), pc)
          for g in range(len(guide_counts)) if usable[g]]
    return np.mean(ds, axis=0) if ds else None


def uint64_headroom_ok(current_max, add_max) -> bool:
    """True if adding add_max to a uint64 value of current_max cannot overflow."""
    return int(add_max) <= int(np.iinfo(np.uint64).max) - int(current_max)


def build_membership(meta, targets, samples, seeds):
    """Group plan for one aggregation pass. meta: DataFrame indexed by barcode with col, gene, guide, sample,
    nCount_RNA. Only cells of `targets` and NO-TARGET cells are selected (CTRL and every other label excluded).
    Each selected cell gets K = 2 + len(seeds) memberships:
      target cell: [("target", t), ("guide", t, g), ("split_target", seed, t, half) for each seed]
      NO-TARGET  : [("ntc_sample", s), -1,          ("split_ntc_sample", seed, s, half) for each seed]
    Split halves: target cells keyed by (gene, guide, sample), NO-TARGET cells by (guide, sample)."""
    s_idx = {s: k for k, s in enumerate(samples)}
    tsel = meta[meta.gene.isin(targets)]
    nsel = meta[meta.gene == NTC_LABEL]
    groups, gid = [], {}

    def g(key):
        if key not in gid:
            gid[key] = len(groups)
            groups.append(key)
        return gid[key]
    K = 2 + len(seeds)
    t_half = {sd: split_half_assign(list(tsel.index), list(zip(tsel.gene, tsel.guide, tsel["sample"])), sd) for sd in seeds}
    n_half = {sd: split_half_assign(list(nsel.index), list(zip(nsel.guide, nsel["sample"])), sd) for sd in seeds}
    rows, cols, cells_of = [], [], defaultdict(list)
    for k, (bc, r) in enumerate(tsel.iterrows()):
        m = [g(("target", r.gene)), g(("guide", r.gene, r.guide))]
        for sd in seeds:
            h = int(t_half[sd][k])
            m.append(g(("split_target", sd, r.gene, h)))
            cells_of[("split_target_half", sd, h)].append(bc)
        rows.append(m)
        cols.append(int(r.col))
    for k, (bc, r) in enumerate(nsel.iterrows()):
        m = [g(("ntc_sample", r["sample"])), -1]
        for sd in seeds:
            h = int(n_half[sd][k])
            m.append(g(("split_ntc_sample", sd, r["sample"], h)))
            cells_of[("split_ntc_half", sd, h)].append(bc)
        rows.append(m)
        cols.append(int(r.col))
    member = np.array(rows, dtype=np.int64).reshape(-1, K)
    ncount_by_sample = np.zeros((len(groups), len(samples)))
    n_cells = np.zeros(len(groups), dtype=np.int64)
    all_cells = pd.concat([tsel, nsel])
    sidx = all_cells["sample"].map(s_idx).to_numpy()
    nc = all_cells["nCount_RNA"].to_numpy(dtype=np.float64)
    for k in range(K):
        gk = member[:, k]
        ok = gk >= 0
        np.add.at(ncount_by_sample, (gk[ok], sidx[ok]), nc[ok])
        np.add.at(n_cells, gk[ok], 1)
    return dict(cols=np.array(cols, dtype=np.int64), member=member, groups=groups, gid=gid, samples=list(samples),
                ncount_by_sample=ncount_by_sample, total=ncount_by_sample.sum(axis=1), n_cells=n_cells,
                groups_cells=dict(cells_of), selected_ctrl=int((meta.gene == CTRL_LABEL).sum()))


def compute_deltas(acc, measured, plan, meta, pc=PC):
    """Primary, guide-level, guide-balanced and split-half deltas from official-axis raw counts (uint64).
    Unmeasured official genes are NaN in every delta (never an observed 0)."""
    G, S = plan["gid"], plan["samples"]
    tot, ncs, ncell = plan["total"], plan["ncount_by_sample"], plan["n_cells"]
    sample_cpm = np.vstack([cpm(acc[G[("ntc_sample", s)]], tot[G[("ntc_sample", s)]]) for s in S])
    out = dict(sample_cpm=sample_cpm, matched_control={}, primary={}, guide={}, guide_balanced={}, split={})

    def delta(gk, ctrl_cpm):
        d = pb_delta(cpm(acc[gk], tot[gk]), tot[gk], ctrl_cpm, pc)
        d[~measured] = np.nan
        return d
    targets = sorted({k[1] for k in G if k[0] == "target"})
    for t in targets:
        gk = G[("target", t)]
        C = matched_control(sample_cpm, ncs[gk] / tot[gk])
        out["matched_control"][t] = C
        out["primary"][t] = delta(gk, C)
        usable = []
        for key in sorted(k for k in G if k[0] == "guide" and k[1] == t):   # canonical order: cell-order independent
            gg = G[key]
            out["guide"][key[1:]] = delta(gg, matched_control(sample_cpm, ncs[gg] / tot[gg]))
            if ncell[gg] >= GATES["guide_usable_min_cells"]:
                usable.append(out["guide"][key[1:]])
        out["guide_balanced"][t] = np.mean(usable, axis=0) if len(usable) >= GATES["guide_balanced_min_usable_guides"] else None
    half_cpm_cache = {}
    for key in [k for k in G if k[0] == "split_target"]:
        _, sd, t, h = key
        if (sd, h) not in half_cpm_cache:   # per-sample NO-TARGET CPM of this seed's half h (computed once)
            half_cpm_cache[(sd, h)] = np.vstack([
                cpm(acc[G[("split_ntc_sample", sd, s, h)]], tot[G[("split_ntc_sample", sd, s, h)]])
                if ("split_ntc_sample", sd, s, h) in G and tot[G[("split_ntc_sample", sd, s, h)]] > 0
                else np.full(acc.shape[1], np.nan) for s in S])
        half_cpm = half_cpm_cache[(sd, h)]
        gk = G[key]
        w = ncs[gk] / tot[gk]
        C = matched_control(np.nan_to_num(half_cpm, nan=0.0), w) if not np.isnan(half_cpm[w > 0]).any() else np.full(acc.shape[1], np.nan)
        out["split"][(sd, t, h)] = delta(gk, C)
    return out


# ======================= gene references =======================
def gtf_name_to_ids() -> dict:
    out = defaultdict(set)
    with gzip.open(GTF, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.split("\t", 9)
            if len(c) < 9 or c[2] != "gene":
                continue
            gid = re.search(r'gene_id "([^"]+)"', c[8])
            gnm = re.search(r'gene_name "([^"]+)"', c[8])
            if gid and gnm:
                out[gnm.group(1)].add(gid.group(1).split(".")[0])
    return out


def sym2ens_fn():
    """symbol -> set of Ensembl ids: orion gene_metadata (unique symbols only) U Ensembl GTF 110 gene_name."""
    from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference
    orion = load_symbol_to_ensembl_reference()
    gtf = gtf_name_to_ids()

    def ens(sym):
        s = set(gtf.get(sym, set()))
        if sym in orion:
            s.add(orion[sym])
        return s
    return ens


# ======================= preflight =======================
def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for c in iter(lambda: f.read(1 << 24), b""):
            h.update(c)
    return h.hexdigest()


def verify_bridge() -> dict:
    rec = json.loads(AUDIT_JSON.read_text())["sha256"]
    on_disk = sorted(str(q.relative_to(BRIDGE)) for q in BRIDGE.rglob("*") if q.is_file())
    res = {f: sha256(BRIDGE / f) == h for f, h in rec.items() if (BRIDGE / f).exists()}
    return dict(n_recorded=len(rec), n_on_disk=len(on_disk), missing=[f for f in rec if not (BRIDGE / f).exists()],
                extra=[f for f in on_disk if f not in rec], mismatched=[f for f, ok in res.items() if not ok],
                all_match=len(res) == len(rec) == len(on_disk) and all(res.values()))


def read_meta() -> pd.DataFrame:
    om = json.loads((BRIDGE / "object_manifest.json").read_text())
    md = BRIDGE / "metadata"
    rows = (md / "meta_rownames.txt").read_text().split("\n")[:-1]
    out = {}
    for name, c in om["metadata"]["columns"].items():
        if c["dtype"] == "float64":
            out[name] = np.fromfile(md / c["file"], dtype="<f8")
        else:
            v = np.array((md / c["file"]).read_text().split("\n")[:-1], dtype=object)
            v[np.fromfile(md / c["na_mask"], dtype=np.uint8).astype(bool)] = None
            out[name] = v
    return pd.DataFrame(out, index=rows)


def feature_axis(features: list, ens) -> tuple[pd.DataFrame, dict]:
    official = pd.read_csv(OFFICIAL)["gene_name"].astype(str).tolist()
    off_idx = {o: k for k, o in enumerate(official)}
    by_ens = defaultdict(set)
    for o in official:
        e = ens(o)
        if len(e) == 1:
            by_ens[next(iter(e))].add(o)
    from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference
    ax = resolve_active_axis()
    ax_set = set(ax.ensembl_ids)
    s2e = load_symbol_to_ensembl_reference()
    rows = []
    for j, f in enumerate(features):
        cat, tgt, note = "unmapped", None, ""
        if f in off_idx:
            cat, tgt = "exact_official_symbol", f
        else:
            e = ens(f)
            if len(e) > 1:
                cat, note = "ambiguous", f"source symbol has {len(e)} Ensembl ids"
            elif len(e) == 1:
                hits = sorted(by_ens.get(next(iter(e)), set()))
                if len(hits) == 1:
                    cat, tgt = "unique_ensembl", hits[0]
                elif len(hits) > 1:
                    cat, note = "ambiguous", "Ensembl id shared by several official symbols"
        rows.append(dict(source_index=j, source_feature=f, category=cat, official_symbol=tgt,
                         official_index=off_idx.get(tgt, -1) if tgt else -1, note=note))
    df = pd.DataFrame(rows)
    nsrc = df[df.official_index >= 0].groupby("official_index").size()
    df["n_sources_for_official"] = df.official_index.map(nsrc).fillna(0).astype(int)
    df["many_source_to_one_official"] = df.n_sources_for_official > 1
    df["active_axis_ensembl"] = [s2e.get(o) if (o and s2e.get(o) in ax_set) else "" for o in df.official_symbol]
    cats = df.category.value_counts().to_dict()
    cats["unique_alias"] = 0
    mapped = df.official_index >= 0
    from decimal import Decimal, ROUND_HALF_UP
    exact = int(mapped.sum()) / len(df)
    rounded = Decimal(int(mapped.sum())) / Decimal(len(df))
    rounded = rounded.quantize(Decimal("0.001"), rounding=ROUND_HALF_UP)
    summ = dict(n_source_features=len(df), n_official=len(official), categories=cats,
                unique_alias_note="no alias table is available locally; no alias route was used (category empty)",
                many_source_to_one_official_features=int(df.many_source_to_one_official.sum()),
                many_source_to_one_official_targets=int((nsrc > 1).sum()),
                unique_mapping_yield=float(mapped.mean()), exact_yield=f"{exact:.10f}", rounded_yield_3dp=f"{rounded}",
                gate_rule="rounded_yield_3dp = round_half_up(exact_yield, 3); PASS if rounded_yield_3dp >= 0.950 "
                          "(rule set by the user on 2026-10-14 after the exact value 0.9498112020 was observed)",
                gate_pass=rounded >= Decimal("0.950"),
                internal_axis_coverage_aux=None, official_measured=int(df.loc[mapped, "official_index"].nunique()),
                official_unmeasured_masked=len(official) - int(df.loc[mapped, "official_index"].nunique()),
                active_axis_len=len(ax.ensembl_ids),
                active_axis_measured=int(df.loc[mapped & (df.active_axis_ensembl != ""), "active_axis_ensembl"].nunique()),
                policy="ambiguous and unmapped features are dropped (not auto-adopted); unmeasured official genes are "
                       "masked (counts 0 + measured=False), never zero-filled as observations; many-to-one sources are "
                       "summed at the raw-count stage")
    summ["internal_axis_coverage_aux"] = dict(measured=summ["active_axis_measured"], axis=summ["active_axis_len"],
                                              coverage=round(summ["active_axis_measured"] / summ["active_axis_len"], 4),
                                              role="auxiliary diagnostic only; the official-axis gate is not replaced")
    return df, summ


def preflight():
    out = dict(stage="metadata_only_preflight", stop_reasons=[])
    stop = out["stop_reasons"]
    # 1. bridge hashes
    vb = verify_bridge()
    out["bridge_hash_check"] = vb
    if not vb["all_match"]:
        stop.append("bridge hash mismatch")
        return finish(out)
    # 2. metadata (+ p.bin / dim.bin / names only)
    meta = read_meta()
    mdir = BRIDGE / "matrices" / "RNA__counts"
    dim = np.fromfile(mdir / "dim.bin", dtype="<i4")
    p = np.fromfile(mdir / "p.bin", dtype="<i4").astype(np.int64)
    cells = (mdir / "cells.txt").read_text().split("\n")[:-1]
    feats = (mdir / "features.txt").read_text().split("\n")[:-1]
    col_of = {c: k for k, c in enumerate(cells)}
    meta["col"] = [col_of.get(b, -1) for b in meta.index]
    meta["nnz"] = p[meta["col"].to_numpy() + 1] - p[meta["col"].to_numpy()]
    gene, guide, sample = meta["gene"], meta["guide"], meta["sample"]
    vcc = pd.read_csv(PERTS)["target_gene"].astype(str).tolist()
    gcount = gene.value_counts()
    vcc_hit = [t for t in vcc if t in gcount.index]
    obs = dict(total_cells=len(meta), samples=int(sample.nunique()), no_target_cells=int((gene == NTC_LABEL).sum()),
               ctrl_cells=int((gene == CTRL_LABEL).sum()), vcc_exact_targets=len(vcc_hit),
               vcc_targets_ge20=int(sum(gcount[t] >= 20 for t in vcc_hit)),
               vcc_targets_ge40=int(sum(gcount[t] >= 40 for t in vcc_hit)))
    out["expected_vs_observed"] = {k: dict(expected=EXPECTED[k], observed=obs[k], match=EXPECTED[k] == obs[k]) for k in EXPECTED}
    out["matrix"] = dict(dim=dim.tolist(), p_len=len(p), nnz=int(p[-1]), cells_in_matrix_order_eq_meta=list(meta.index) == cells,
                         all_meta_cells_in_matrix=bool((meta["col"] >= 0).all()))
    out["missingness"] = {c: int(meta[c].isna().sum() + (meta[c] == "").sum()) for c in ("gene", "guide", "sample")}
    for k, v in out["expected_vs_observed"].items():
        if not v["match"]:
            stop.append(f"expected metadata count mismatch: {k} expected {v['expected']} observed {v['observed']}")
    if not out["matrix"]["all_meta_cells_in_matrix"] or any(out["missingness"].values()):
        stop.append("cell mapping or label missingness problem")
    # NO-TARGET identification
    ntc = gene == NTC_LABEL
    ntc_guides = set(guide[ntc])
    other_with_ntc_guides = int(((~ntc) & guide.isin(ntc_guides)).sum())
    ntc_guide_prefix = all(str(g).startswith(NTC_LABEL) for g in ntc_guides)
    non_ntc_guides_prefixed = int(((~ntc) & guide.astype(str).str.startswith(NTC_LABEL)).sum())
    out["ntc_identification"] = dict(label=NTC_LABEL, cells=int(ntc.sum()), guides=len(ntc_guides),
                                     guides_all_prefixed=ntc_guide_prefix, cells_of_other_labels_using_ntc_guides=other_with_ntc_guides,
                                     non_ntc_cells_with_ntc_prefixed_guide=non_ntc_guides_prefixed,
                                     ctrl_label=CTRL_LABEL, ctrl_cells=int((gene == CTRL_LABEL).sum()),
                                     ctrl_guides=sorted(set(guide[gene == CTRL_LABEL])), ctrl_policy="excluded from control and perturbation",
                                     unique=ntc_guide_prefix and other_with_ntc_guides == 0 and non_ntc_guides_prefixed == 0)
    if not out["ntc_identification"]["unique"]:
        stop.append("NO-TARGET cannot be identified uniquely")
    # sample NTC coverage
    samples = sorted(sample.unique())
    s_idx = {s: k for k, s in enumerate(samples)}
    ntc_s = meta[ntc].groupby("sample").agg(ntc_cells=("gene", "size"), ntc_total_nCount_RNA=("nCount_RNA", "sum"))
    tsel = gene.isin(vcc_hit)
    tgt_s = meta[tsel].groupby("sample").agg(target_cells=("gene", "size"))
    sc = pd.DataFrame(index=samples).join(ntc_s).join(tgt_s).fillna(0)
    sc["ntc_cells"] = sc["ntc_cells"].astype(int)
    sc["target_cells"] = sc["target_cells"].astype(int)
    sc["ntc_lt_20"] = sc["ntc_cells"] < GATES["low_ntc_cells_per_sample"]
    sc.index.name = "sample"
    sc.to_csv(EXP / "vip_sample_ntc_coverage.tsv", sep="\t")
    tc_total = int(tsel.sum())
    no_ntc_cells = int(sc.loc[sc.ntc_cells == 0, "target_cells"].sum())
    low_cells = int(sc.loc[sc.ntc_lt_20, "target_cells"].sum())
    out["sample_ntc"] = dict(samples=len(samples), ntc_cells_min=int(sc.ntc_cells.min()), ntc_cells_median=float(sc.ntc_cells.median()),
                             ntc_cells_max=int(sc.ntc_cells.max()), samples_without_ntc=int((sc.ntc_cells == 0).sum()),
                             samples_ntc_lt_20=int(sc.ntc_lt_20.sum()), target_cells_total=tc_total,
                             target_cells_in_samples_without_ntc=no_ntc_cells, target_cells_in_low_ntc_samples=low_cells,
                             low_ntc_target_cell_frac=low_cells / tc_total if tc_total else None,
                             ntc_total_nCount_min=float(sc.ntc_total_nCount_RNA.min()))
    if no_ntc_cells > 0:
        stop.append(f"{no_ntc_cells} target cells sit in samples without NO-TARGET cells")
    if tc_total and low_cells / tc_total >= GATES["low_ntc_target_cell_frac_max"]:
        stop.append(f"target cells in NTC<20 samples = {low_cells / tc_total:.3%} (>= 5%)")
    # target / guide coverage
    tm = meta[tsel]
    trows = []
    for t in vcc_hit:
        d = tm[tm.gene == t]
        gc = d.guide.value_counts()
        trows.append(dict(target=t, n_cells=len(d), n_guides=int(gc.size), n_usable_guides_ge5=int((gc >= 5).sum()),
                          n_samples=int(d["sample"].nunique()), total_nCount_RNA=float(d.nCount_RNA.sum()),
                          median_nCount_RNA=float(d.nCount_RNA.median()), nnz_total=int(d.nnz.sum()),
                          min_ntc_cells_in_its_samples=int(sc.loc[d["sample"].unique(), "ntc_cells"].min())))
    tcov = pd.DataFrame(trows)
    grows = [dict(target=t, guide=g, n_cells=int(n), n_samples=int(tm[(tm.gene == t) & (tm.guide == g)]["sample"].nunique()),
                  usable_ge5=bool(n >= GATES["guide_usable_min_cells"]))
             for t in vcc_hit for g, n in tm[tm.gene == t].guide.value_counts().items()]
    gcov = pd.DataFrame(grows)
    # split-half eligibility (metadata only, deterministic)
    for seed in SEEDS:
        sel = meta[tsel]
        half = split_half_assign(list(sel.index), list(zip(sel.gene, sel.guide, sel["sample"])), seed)
        hb = pd.Series(half, index=sel.index)
        na = sel.assign(h=hb).groupby("gene").h.agg(lambda v: int((v == 0).sum()))
        nb = sel.assign(h=hb).groupby("gene").h.agg(lambda v: int((v == 1).sum()))
        tcov[f"half_min_s{seed}"] = tcov.target.map(lambda t: min(na[t], nb[t]))
        nm = meta[ntc]
        nh = split_half_assign(list(nm.index), list(zip(nm.guide, nm["sample"])), seed)
        nhs = pd.Series(nh, index=nm.index)
        per_s = nm.assign(h=nhs).groupby(["sample", "h"]).size().unstack(fill_value=0)
        sc[f"ntc_half_min_s{seed}"] = per_s.min(axis=1).reindex(sc.index).fillna(0).astype(int)
    # balance of the specified rule (alternate within (gene, guide, sample) / (guide, sample), starting with A)
    sel_t, sel_n = meta[tsel], meta[ntc]
    out["split_half_balance"] = {}
    for seed in SEEDS:
        ht = split_half_assign(list(sel_t.index), list(zip(sel_t.gene, sel_t.guide, sel_t["sample"])), seed)
        hn = split_half_assign(list(sel_n.index), list(zip(sel_n.guide, sel_n["sample"])), seed)
        out["split_half_balance"][seed] = dict(target_A=int((ht == 0).sum()), target_B=int((ht == 1).sum()),
                                               ntc_A=int((hn == 0).sum()), ntc_B=int((hn == 1).sum()))
    kt = pd.Series(list(zip(sel_t.gene, sel_t.guide, sel_t["sample"]))).value_counts()
    kn = pd.Series(list(zip(sel_n.guide, sel_n["sample"]))).value_counts()
    out["split_strata"] = dict(target_strata=len(kt), target_singletons=int((kt == 1).sum()), target_median_size=float(kt.median()),
                               ntc_strata=len(kn), ntc_singletons=int((kn == 1).sum()), ntc_median_size=float(kn.median()))
    tcov["split_eligible_all_seeds"] = (tcov.n_cells >= GATES["split_min_total_cells"]) & tcov[[f"half_min_s{s}" for s in SEEDS]].ge(
        GATES["split_min_half_cells"]).all(axis=1)
    tcov["guide_balanced_eligible"] = tcov.n_usable_guides_ge5 >= GATES["guide_balanced_min_usable_guides"]
    sc.to_csv(EXP / "vip_sample_ntc_coverage.tsv", sep="\t")
    # Replogle overlap
    ens = sym2ens_fn()
    gw = pd.read_parquet(GWPS_SHRINKABLE, columns=["target_gene", "n_cells"])
    gw_n = dict(zip(gw.target_gene, gw.n_cells))
    def uniq_ens(s):
        e = ens(s)
        return next(iter(e)) if len(e) == 1 else None
    tcov["ensembl"] = [uniq_ens(t) for t in tcov.target]
    tcov["in_replogle_gwps"] = tcov.ensembl.isin(set(gw_n))
    tcov["gwps_n_cells"] = tcov.ensembl.map(gw_n)
    ess_nadig = set(gzip.open(NADIG_ESS, "rt").readline().strip().replace('"', "").split(",")[1:])
    import h5py
    with h5py.File(REPLOGLE_ESS, "r") as f:   # obs/condition categories are Ensembl ids of the essential targets
        ess_rep = {c.decode() if isinstance(c, bytes) else str(c) for c in f["obs"]["condition"]["categories"][:]}
    tcov["in_k562_essential_nadig"] = tcov.target.isin(ess_nadig)
    tcov["in_k562_essential_replogle"] = tcov.ensembl.isin(ess_rep)
    ge20 = tcov.n_cells >= 20
    vcc_ens = {t: uniq_ens(t) for t in vcc}
    uncovered = [t for t in vcc if vcc_ens[t] not in gw_n]
    out["replogle_overlap"] = dict(
        gwps_targets=len(gw_n), shared_gwps_all=int(tcov.in_replogle_gwps.sum()),
        shared_gwps_vip_n_ge20=int((tcov.in_replogle_gwps & ge20).sum()),
        shared_gwps_vip_n_ge20_and_gwps_n_ge20=int((tcov.in_replogle_gwps & ge20 & (tcov.gwps_n_cells >= 20)).sum()),
        k562_essential_nadig_targets=len(ess_nadig), shared_essential_nadig=int(tcov.in_k562_essential_nadig.sum()),
        shared_essential_nadig_vip_n_ge20=int((tcov.in_k562_essential_nadig & ge20).sum()),
        k562_essential_replogle_targets=len(ess_rep), shared_essential_replogle=int(tcov.in_k562_essential_replogle.sum()),
        vcc300_not_in_gwps=len(uncovered), vcc300_not_in_gwps_list=uncovered,
        uncovered_in_vip_filtered=[t for t in uncovered if t in gcount.index],
        uncovered_in_vip_filtered_n_ge20=[t for t in uncovered if t in gcount.index and gcount[t] >= 20])
    if out["replogle_overlap"]["shared_gwps_vip_n_ge20"] < GATES["replogle_shared_ge20_min"]:
        stop.append(f"Replogle (GWPS) shared targets with VIP n>=20 = {out['replogle_overlap']['shared_gwps_vip_n_ge20']} < 80")
    tcov.to_csv(EXP / "vip_target_coverage.tsv", sep="\t", index=False)
    gcov.to_csv(EXP / "vip_guide_coverage.tsv", sep="\t", index=False)
    out["targets"] = dict(n=len(tcov), n_cells=q(tcov.n_cells), n_guides=q(tcov.n_guides), n_usable_guides=q(tcov.n_usable_guides_ge5),
                          n_samples=q(tcov.n_samples), guide_balanced_eligible=int(tcov.guide_balanced_eligible.sum()),
                          split_eligible_all_seeds=int(tcov.split_eligible_all_seeds.sum()),
                          split_eligible_by_seed={s: int(((tcov.n_cells >= 40) & (tcov[f"half_min_s{s}"] >= 15)).sum()) for s in SEEDS})
    out["guides"] = dict(n=len(gcov), usable_ge5=int(gcov.usable_ge5.sum()), n_cells=q(gcov.n_cells))
    out["ntc_halves_min_cells_per_sample"] = {s: int(sc[f"ntc_half_min_s{s}"].min()) for s in SEEDS}
    # feature axis
    fdf, fsum = feature_axis(feats, ens)
    fdf.to_csv(EXP / "vip_feature_axis_design.csv", index=False)
    (EXP / "vip_feature_axis_summary.json").write_text(json.dumps(fsum, indent=1))
    out["feature_axis"] = fsum
    if not fsum["gate_pass"]:
        stop.append(f"feature unique mapping rounded_yield_3dp {fsum['rounded_yield_3dp']} < 0.950")
    # I/O + memory estimate
    io = io_estimate(meta, tsel, ntc, p, len(feats), fsum["n_official"], len(gcov))
    (EXP / "vip_io_memory_estimate.json").write_text(json.dumps(io, indent=1))
    out["io_memory"] = io
    if io["projected_peak_ram_gib"] > GATES["projected_peak_ram_gib_max"]:
        stop.append("projected RAM > 4 GiB")
    if io["projected_temp_disk_gib"] > GATES["projected_temp_disk_gib_max"]:
        stop.append("projected temp disk > 5 GiB")
    out["gates"] = GATES
    return finish(out)


def q(s):
    s = pd.Series(s)
    return dict(min=float(s.min()), p25=float(s.quantile(.25)), median=float(s.median()), p75=float(s.quantile(.75)), max=float(s.max()),
                sum=float(s.sum()))


def io_estimate(meta, tsel, ntc, p, n_src, n_off, n_guides):
    sel = meta[tsel | ntc]
    cols = np.sort(sel["col"].to_numpy())
    nnz = int((p[cols + 1] - p[cols]).sum())
    runs = int(1 + np.count_nonzero(np.diff(cols) != 1))
    n_t, n_s = int(meta[tsel].gene.nunique()), int(meta["sample"].nunique())
    rows = dict(targets=n_t, guides=n_guides, ntc_samples=n_s, split_per_seed=2 * n_t + 2 * n_s,
                split_all_seeds=len(SEEDS) * (2 * n_t + 2 * n_s))
    n_rows = rows["targets"] + rows["guides"] + rows["ntc_samples"] + rows["split_all_seeds"]
    acc_src = n_rows * n_src * 8
    acc_off = n_rows * n_off * 8
    k = 2 + len(SEEDS)                                    # memberships per cell: target|sample, guide, one per seed
    batch = BATCH_ENTRIES * (8 + 8 + 8 + 8 + 1) + BATCH_ENTRIES * 8 * 2   # x f64, i i64, group i64, flat i64, mask; bincount temp
    meta_bytes = int(meta.memory_usage(deep=True).sum())
    peak = acc_src + acc_off + batch + meta_bytes + 300 * 2 ** 20       # + interpreter / libraries
    return dict(selected_cells=int(len(sel)), selected_target_cells=int(tsel.sum()), selected_ntc_cells=int(ntc.sum()),
                selected_nnz=nnz, read_bytes_i=4 * nnz, read_bytes_x=8 * nnz, read_bytes_total=12 * nnz,
                read_gib=12 * nnz / GIB, bridge_rna_bytes=int(12 * int(p[-1])), read_fraction_of_bridge=nnz / int(p[-1]),
                column_runs=runs, read_pattern="selected columns visited in increasing index order: forward-only, "
                f"{runs} contiguous runs (one slice per run), no full-matrix scan",
                output_rows=rows, output_rows_total=n_rows, source_axis=n_src, official_axis=n_off,
                target_output_bytes=n_t * n_off * 8, guide_output_bytes=n_guides * n_off * 8, ntc_sample_output_bytes=n_s * n_off * 8,
                split_half_one_seed_output_bytes=rows["split_per_seed"] * n_off * 8,
                accumulator_bytes_source_axis=acc_src, accumulator_bytes_official_axis=acc_off, batch_entries=BATCH_ENTRIES,
                memberships_per_cell=k, batch_buffer_bytes=batch, metadata_bytes=meta_bytes,
                projected_peak_ram_gib=peak / GIB,
                projected_temp_disk_gib=(acc_off + 50 * 2 ** 20) / GIB,
                notes="outputs (uint64 official-axis counts + small tables) are the only disk writes; the 19.2 GiB bridge "
                      "is never copied; no selected-cell CSC copy; memmaps are sliced per contiguous run")


def finish(out):
    out["verdict"] = "PASS" if not out["stop_reasons"] else "STOP"
    (EXP / "vip_metadata_preflight.json").write_text(json.dumps(out, indent=1, default=str))
    write_preflight_md(out)
    print(json.dumps(dict(verdict=out["verdict"], stop_reasons=out["stop_reasons"]), indent=1))
    return 0 if out["verdict"] == "PASS" else 1


def write_preflight_md(o):
    L = ["# VIP filtered bridge — metadata-only preflight", "", f"verdict: **{o['verdict']}**"]
    if o["stop_reasons"]:
        L += [""] + [f"- STOP: {r}" for r in o["stop_reasons"]]
    vb = o["bridge_hash_check"]
    L += ["", "## bridge hashes (vs vip_bridge_matrix_audit.json)",
          f"- {vb['n_recorded']} recorded, {vb['n_on_disk']} on disk, mismatched {vb['mismatched']}, missing {vb['missing']}, extra {vb['extra']} "
          f"-> {'ALL MATCH' if vb['all_match'] else 'MISMATCH'}"]
    if "expected_vs_observed" not in o:
        (EXP / "vip_metadata_preflight.md").write_text("\n".join(L) + "\n")
        return
    L += ["", "## expected vs observed", "| item | expected | observed | match |", "|---|---|---|---|"]
    L += [f"| {k} | {v['expected']} | {v['observed']} | {v['match']} |" for k, v in o["expected_vs_observed"].items()]
    L += ["", f"- matrix: {json.dumps(o['matrix'])}", f"- missingness (gene / guide / sample): {o['missingness']}",
          f"- NO-TARGET identification: {json.dumps(o['ntc_identification'])}", "", "## sample NO-TARGET coverage",
          f"- {json.dumps(o['sample_ntc'])}", "", "## 124 targets",
          f"- {json.dumps(o['targets'])}", f"- guides: {json.dumps(o['guides'])}",
          f"- NO-TARGET half minimum cells per sample by seed: {o['ntc_halves_min_cells_per_sample']}",
          f"- split-half balance (specified rule): {json.dumps(o['split_half_balance'])}", f"- strata: {json.dumps(o['split_strata'])}",
          "", "## Replogle overlap",
          f"- {json.dumps({k: v for k, v in o['replogle_overlap'].items() if not k.endswith('_list')})}",
          f"- VCC 300 not in K562 GWPS ({o['replogle_overlap']['vcc300_not_in_gwps']}): {', '.join(o['replogle_overlap']['vcc300_not_in_gwps_list'])}",
          "", "## feature axis", f"- {json.dumps(o['feature_axis'])}", "", "## I/O and memory (projected)",
          f"- {json.dumps({k: v for k, v in o['io_memory'].items() if k not in ('notes', 'read_pattern')})}",
          f"- {o['io_memory']['read_pattern']}", f"- {o['io_memory']['notes']}", ""]
    (EXP / "vip_metadata_preflight.md").write_text("\n".join(L))


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] != "preflight":
        sys.exit("usage: vip_pseudobulk_design.py preflight")
    sys.exit(preflight())
