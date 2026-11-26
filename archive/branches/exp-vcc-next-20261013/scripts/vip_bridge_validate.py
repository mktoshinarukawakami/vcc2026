"""Checks for the VIP bridge export (scripts/vip_rds_bridge_export.R via scripts/vip_bridge_stage.sh).

Subcommands
  finalize --mode synthetic|real --tmp D --final D --log L --precheck P
      Success needs ALL of: wrapper/Rscript exit 0 and no signal, memory.events oom=0 and oom_kill=0,
      memory.swap.peak=0, the 9 step markers in order ending in BRIDGE_COMPLETE, object_manifest.json parses with
      the sentinel, every matrix_manifest.json present, every file size equal to the value recomputed here
      (dim 8 B, p 4(ncol+1) B, i 4 nnz B, x 8 nnz B, names line counts = Dim, nnz = p[-1]), every file listed in
      the object manifest present with its listed size, and the final directory absent. Only then
      os.rename(tmp, final). A tmp directory left by a failure is never renamed. Real mode also writes
      experiments/vip_k562_family_bulk/vip_bridge_memory.txt and vip_bridge_export_report.{json,md}.
  synthetic-suite
      Runs S1 (cap 2G), S2 (cap 2G), N1 (cap 2G, must fail), N2 = S1 under cap 100M (must be killed) through the
      stage script, then compares every exported matrix with the independent reference (LayerData + summary
      triplets): shape, CSC p / i / x exactly, feature and cell names, metadata rownames, nCount_RNA,
      nFeature_RNA, perturbation labels, NO-TARGET count, exported / skipped layer sets; also runs `audit` on
      the synthetic exports. Writes vip_bridge_synthetic_test.{json,md}. Any failure -> verdict FAIL.
  audit --dir D [--out-prefix P]
      Reads only the exported files (numpy.memmap, column chunks of ~2.5e7 entries; nothing densified):
      dims, sizes, p[0]=0, p non-decreasing, p[-1]=len(i)=len(x), 0<=i<nrow, i strictly increasing within each
      column, NaN/Inf, x>=0, max|x-round(x)|<=1e-8, explicit zeros, name counts / duplicates, metadata rownames =
      cells, nCount_RNA = column sums and nFeature_RNA = diff(p) for every cell (same for nCount_GDO /
      nFeature_GDO), metadata column candidates, every control-like label with its count, NO-TARGET vs the VIP
      manifest, VCC 300 mapping (exact / Ensembl unique / alias candidate / ambiguous / unmapped), sha256 of
      every exported file. Real default output: vip_bridge_matrix_audit.{json,md}.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
EXP = REPO / "experiments" / "vip_k562_family_bulk"
SYN = REPO / "data" / "interim" / "vip_bridge_synthetic"
STAGE = REPO / "scripts" / "vip_bridge_stage.sh"
MANIFEST = REPO / "data" / "raw" / "vip_k562" / "genome_wide_manifest.txt"
GIB = 2 ** 30
MARKERS = ["READ_START", "READ_COMPLETE", "DIRECT_SLOT_DISCOVERY_COMPLETE", "METADATA_EXPORT_COMPLETE",
           "RNA_COUNTS_EXPORT_START", "RNA_COUNTS_EXPORT_COMPLETE", "GUIDE_EXPORT_COMPLETE", "MANIFEST_COMPLETE",
           "BRIDGE_COMPLETE"]
CTRL_PAT = re.compile(r"(?i)(non[-_ ]?target|no[-_ ]?target|^ntc|control|^ctrl|safe[-_ ]?target|scrambl|negative|"
                      r"intergenic|^neg[-_]|^nt[-_]|empty)")
CHUNK = int(os.environ.get("VIP_AUDIT_CHUNK", 25_000_000))  # override only for the synthetic multi-chunk test


# ---------------- log parsing ----------------
def parse_log(text: str) -> dict:
    def grab(pat, conv=str):
        m = re.search(pat, text, re.M)
        return conv(m.group(1)) if m else None
    ev = grab(r"^memory\.events: (.*)$") or ""
    steps = [dict(tag=m[0], time=m[1], vmrss_gib=float(m[2]), vmhwm_gib=float(m[3]))
             for m in re.findall(r"^STEP (\S+) (\S+) VmRSS_GiB=([\d.]+) VmHWM_GiB=([\d.]+)$", text, re.M)]
    return dict(
        maxrss_kb=grab(r"Maximum resident set size \(kbytes\): (\d+)", int),
        elapsed=grab(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)"),
        major_faults=grab(r"Major \(requiring I/O\) page faults: (\d+)", int),
        minor_faults=grab(r"Minor \(reclaiming a frame\) page faults: (\d+)", int),
        signalled=grab(r"Command terminated by signal (\d+)", int),
        memory_max=grab(r"^memory\.max=(\S+)"), swap_max=grab(r"memory\.swap\.max=(\S+)"),
        memory_peak=grab(r"memory\.peak=(\d+)", int), swap_peak=grab(r"memory\.swap\.peak=(\d+)", int),
        memory_current_after=grab(r"memory\.current=(\d+)", int),
        sampled_current_peak=grab(r"sampled_1s_peak current=(\d+)", int), sampled_anon_peak=grab(r" anon=(\d+)", int),
        sampled_file_peak=grab(r" file=(\d+)", int), sampled_proc_rss_kb=grab(r"max_proc_rss_kb=(\d+)", int),
        memory_high=grab(r"memory\.high=(\S+)$"),
        settings_verified="SCOPE_SETTINGS_VERIFIED" in text, settings_mismatch="SCOPE_SETTINGS_MISMATCH" in text,
        at_peak={k: grab(rf" {k}_at=(\d+)", int) for k in ("anon", "file", "file_dirty", "file_writeback", "kernel")},
        events={k: int(v) for k, v in re.findall(r"(\w+) (\d+)", ev)}, wrapper_exit=grab(r"^EXIT=(\d+)", int),
        bridge_error=grab(r"^BRIDGE_ERROR (.*)$"), steps=steps)


def parse_chunks(text: str) -> pd.DataFrame:
    rows = re.findall(r"^CHUNK vector=(\S+) k=(\d+)/(\d+) pct=([\d.]+) rss_gib=([\d.]+) cg_current_gib=(\S+) elapsed_s=([\d.]+)$",
                      text, re.M)
    df = pd.DataFrame(rows, columns=["vector", "k", "n_chunks", "pct", "rss_gib", "cg_current_gib", "elapsed_s"])
    for c in ("k", "n_chunks"):
        df[c] = df[c].astype(int)
    for c in ("pct", "rss_gib", "elapsed_s"):
        df[c] = df[c].astype(float)
    df["cg_current_gib"] = pd.to_numeric(df["cg_current_gib"], errors="coerce")
    return df


def loop_ends(text: str) -> list:
    return [dict(vector=v, chunks=int(c), chunk_object_exists=e == "TRUE")
            for v, c, e in re.findall(r"^CHUNK_LOOP_END vector=(\S+) chunks=(\d+) chunk_object_exists=(\w+)$", text, re.M)]


def chunk_progress(text: str) -> dict:
    df = parse_chunks(text)
    if df.empty:
        return {}
    last = df.groupby("vector", sort=False).last()
    return {v: dict(chunks_done=int(r.k), n_chunks=int(r.n_chunks), pct=float(r.pct)) for v, r in last.iterrows()}


# ---------------- export file access ----------------
def read_matrix(mdir: Path, mmap: bool = True):
    shape = tuple(int(v) for v in np.fromfile(mdir / "dim.bin", dtype="<i4"))
    p = np.fromfile(mdir / "p.bin", dtype="<i4").astype(np.int64)
    i = np.memmap(mdir / "i.bin", dtype="<i4", mode="r") if (mdir / "i.bin").stat().st_size else np.zeros(0, "<i4")
    x = np.memmap(mdir / "x.bin", dtype="<f8", mode="r") if (mdir / "x.bin").stat().st_size else np.zeros(0, "<f8")
    feats = (mdir / "features.txt").read_text().split("\n")[:-1]
    cells = (mdir / "cells.txt").read_text().split("\n")[:-1]
    return shape, p, i, x, feats, cells


def read_metadata(bdir: Path, om: dict) -> pd.DataFrame:
    md = bdir / "metadata"
    rows = (md / "meta_rownames.txt").read_text().split("\n")[:-1]
    out = {}
    for name, c in om["metadata"]["columns"].items():
        if c["dtype"] == "float64":
            out[name] = np.fromfile(md / c["file"], dtype="<f8")
        else:
            v = np.array((md / c["file"]).read_text().split("\n")[:-1], dtype=object)
            na = np.fromfile(md / c["na_mask"], dtype=np.uint8).astype(bool)
            v[na] = None
            out[name] = v
    return pd.DataFrame(out, index=rows)


def size_checks(bdir: Path, om: dict) -> dict:
    res = {}
    for key, m in om["matrices"].items():
        mdir = bdir / m["dir"]
        ok = (mdir / "matrix_manifest.json").exists()
        try:
            mm = json.loads((mdir / "matrix_manifest.json").read_text())
            shape = tuple(int(v) for v in np.fromfile(mdir / "dim.bin", dtype="<i4"))
            nnz = (mdir / "x.bin").stat().st_size // 8
            p_last = int(np.fromfile(mdir / "p.bin", dtype="<i4")[-1])
            exp = {"dim.bin": 8, "p.bin": 4 * (shape[1] + 1), "i.bin": 4 * nnz, "x.bin": 8 * nnz}
            ok = ok and all((mdir / f).stat().st_size == s for f, s in exp.items())
            ok = ok and nnz == p_last == int(mm["nnz"]) and list(shape) == [int(v) for v in mm["shape"]]
            nf = sum(1 for _ in open(mdir / "features.txt"))
            nc = sum(1 for _ in open(mdir / "cells.txt"))
            ok = ok and nf == shape[0] and nc == shape[1]
        except Exception as e:  # noqa: BLE001 -- any read problem is a size-check failure
            ok = False
            res[key + "_error"] = repr(e)
        res[key] = ok
    listed = om.get("files", {})
    res["object_manifest_file_list"] = all((bdir / f).exists() and (bdir / f).stat().st_size == int(s) for f, s in listed.items())
    return res


# ---------------- finalize ----------------
def finalize(mode, tmp, final, log_path, precheck, run_tag=""):
    tmp, final = Path(tmp), Path(final)
    raw = Path(log_path).read_text(errors="replace")
    log = parse_log(raw)
    tags = [s["tag"] for s in log["steps"]]
    checks = {
        "exit_0_no_signal": log["wrapper_exit"] == 0 and log["signalled"] is None,
        "oom_0": log["events"].get("oom", -1) == 0,
        "oom_kill_0": log["events"].get("oom_kill", -1) == 0,
        "swap_peak_0": log["swap_peak"] == 0,
        "markers_all_in_order": tags == MARKERS,
        "bridge_complete_marker": "BRIDGE_COMPLETE" in tags,
        "no_bridge_error": log["bridge_error"] is None,
    }
    if mode == "real":
        checks["cap_22G_noswap"] = log["memory_max"] == str(22 * GIB) and log["swap_max"] == "0"
        if run_tag:  # run 2: MemoryHigh=21G verified in-scope before R started; memory.peak is recorded, not gated
            checks["scope_settings_verified_high21_max22_swap0"] = (log["settings_verified"] and not log["settings_mismatch"]
                                                                    and log["memory_high"] == str(21 * GIB))
    om = None
    try:
        om = json.loads((tmp / "object_manifest.json").read_text())
        checks["object_manifest_parse"] = om.get("completion_sentinel") == "BRIDGE_COMPLETE"
    except Exception:  # noqa: BLE001
        checks["object_manifest_parse"] = False
    if om is not None:
        sc = size_checks(tmp, om)
        checks["matrix_manifests_and_sizes"] = all(v for k, v in sc.items() if not k.endswith("_error"))
    checks["final_absent_before_rename"] = not final.exists()
    passed = all(checks.values())
    if passed:
        os.rename(tmp, final)
        checks["atomic_rename"] = final.exists() and not tmp.exists()
        passed = checks["atomic_rename"]
    verdict = "PASS" if passed else "FAIL"
    mem_txt = mem_record(mode, log, verdict, checks, Path(precheck).read_text(), raw, tmp, final)
    tagp = f"_{run_tag}" if run_tag else ""   # run 2 never overwrites run 1's records
    if mode == "real":
        (EXP / f"vip_bridge{tagp}_memory.txt").write_text(mem_txt)
        if passed:
            export_report(final, om, log, verdict, tagp)
    else:
        Path(str(log_path) + ".memory.txt").write_text(mem_txt)
    print(json.dumps(dict(mode=mode, verdict=verdict, checks=checks, bridge_error=log["bridge_error"],
                          maxrss_gib=None if log["maxrss_kb"] is None else round(log["maxrss_kb"] / 1024 ** 2, 3),
                          memory_peak_gib=None if log["memory_peak"] is None else round(log["memory_peak"] / GIB, 3),
                          events=log["events"], progress=chunk_progress(raw)), indent=1))
    return 0 if passed else 1


def mem_record(mode, log, verdict, checks, pre, raw, tmp, final):
    g = lambda b: "NA" if b is None else f"{b / GIB:.3f} GiB"
    kb = lambda k: "NA" if k is None else f"{k} kB = {k / 1024 ** 2:.3f} GiB"
    lines = [f"# VIP bridge export ({mode}) memory record", "", f"verdict: {verdict}",
             f"tmp dir: {tmp}", f"final dir: {final if verdict == 'PASS' else '(not created)'}", "",
             f"/usr/bin/time max RSS: {kb(log['maxrss_kb'])}", f"sampled largest process RSS: {kb(log['sampled_proc_rss_kb'])}",
             f"elapsed (wall): {log['elapsed']}", f"major / minor page faults: {log['major_faults']} / {log['minor_faults']}",
             f"exit: {log['wrapper_exit']}  signal: {log['signalled']}  bridge_error: {log['bridge_error']}",
             f"cgroup memory.high {log['memory_high']}  memory.max {log['memory_max']}  memory.swap.max {log['swap_max']}  "
             f"(in-scope settings check: verified={log['settings_verified']}, mismatch={log['settings_mismatch']})",
             f"memory.stat at the sampled memory.current peak: {json.dumps(log['at_peak'])}",
             f"cgroup memory.peak {g(log['memory_peak'])} (anon + page cache)  memory.swap.peak {log['swap_peak']}",
             f"sampled 1 s peaks: memory.current {g(log['sampled_current_peak'])}, anon {g(log['sampled_anon_peak'])}, "
             f"page cache {g(log['sampled_file_peak'])}", f"memory.current after exit: {g(log['memory_current_after'])}",
             f"memory.events: {log['events']}", "", f"export progress (last CHUNK line per vector): {json.dumps(chunk_progress(raw))}",
             "", "## step markers (VmRSS / VmHWM in GiB)"]
    lines += [f"- {s['tag']} {s['time']} VmRSS {s['vmrss_gib']} VmHWM {s['vmhwm_gib']}" for s in log["steps"]]
    lines += ["", "## checks"] + [f"- {k}: {'PASS' if v else 'FAIL'}" for k, v in checks.items()]
    lines += ["", "## pre-run checks", pre.rstrip(), "", "## raw wrapper log", "```", raw.rstrip(), "```", ""]
    return "\n".join(lines)


def export_report(final, om, log, verdict, tagp=""):
    mats = {}
    total = 0
    for key, m in om["matrices"].items():
        mm = json.loads((final / m["dir"] / "matrix_manifest.json").read_text())
        sz = sum((final / m["dir"] / f).stat().st_size for f in ("dim.bin", "p.bin", "i.bin", "x.bin"))
        mats[key] = dict(shape=mm["shape"], nnz=mm["nnz"], cls=mm["source_matrix_class"], binary_bytes=sz,
                         dtypes=mm["dtypes"], endianness=mm["endianness"], index_base=mm["index_base"])
    total = sum((p.stat().st_size for p in final.rglob("*") if p.is_file()))
    rep = dict(verdict=verdict, object_class=om["object_class"], object_version=om["object_version"],
               project_name=om["project_name"], assays=om["assays"], matrices=mats, skipped_layers=om["skipped_layers"],
               metadata_columns={k: v["class"] for k, v in om["metadata"]["columns"].items()},
               metadata_rows=om["metadata"]["n_rows"], other_slots=om["other_slots"],
               readRDS_seconds=om["readRDS_seconds"], r_version=om["r_version"], packages=om["packages"],
               steps=log["steps"], maxrss_gib=round(log["maxrss_kb"] / 1024 ** 2, 3),
               memory_peak_gib=round(log["memory_peak"] / GIB, 3), swap_peak=log["swap_peak"], events=log["events"],
               export_total_bytes=total, final_dir=str(final))
    (EXP / f"vip_bridge{tagp}_export_report.json").write_text(json.dumps(rep, indent=1))
    md = ["# VIP bridge export report", "", f"verdict: **{verdict}**", "",
          f"- object: {rep['object_class']} version {rep['object_version']}, project {rep['project_name']}",
          f"- R {om['r_version']}, Matrix {om['packages']['Matrix']}, SeuratObject {om['packages']['SeuratObject']}; readRDS {om['readRDS_seconds']} s",
          f"- memory: time -v max RSS {rep['maxrss_gib']} GiB, cgroup peak {rep['memory_peak_gib']} GiB, swap peak {rep['swap_peak']}, events {rep['events']}",
          f"- export total {total / GIB:.3f} GiB in {final}", "", "## assays / layers"]
    for an, a in om["assays"].items():
        md.append(f"- {an}: {a['class']}; layers {json.dumps(a.get('layers'))}")
    md += [f"- skipped (not exported): {json.dumps(om['skipped_layers'])}", f"- other slots: {json.dumps(om['other_slots'])}",
           "", "## exported matrices (dgCMatrix; int32 Dim/p/i zero-based, float64 x, little-endian)"]
    for k, m in mats.items():
        md.append(f"- {k}: shape {m['shape']}, nnz {int(m['nnz']):,}, {m['binary_bytes'] / GIB:.3f} GiB")
    md += ["", "## metadata columns", f"- {rep['metadata_rows']} rows; " + ", ".join(f"{k} ({v})" for k, v in rep["metadata_columns"].items()),
           "", "## step markers"] + [f"- {s['tag']} {s['time']} VmRSS {s['vmrss_gib']} GiB, VmHWM {s['vmhwm_gib']} GiB" for s in log["steps"]] + [""]
    (EXP / f"vip_bridge{tagp}_export_report.md").write_text("\n".join(md))


# ---------------- audit ----------------
def audit_matrix(mdir: Path) -> tuple[dict, np.ndarray, np.ndarray, list, list]:
    shape, p, i, x, feats, cells = read_matrix(mdir)
    nr, nc = shape
    r = dict(shape=list(shape), nnz=int(len(x)), p0_zero=bool(p[0] == 0), p_nondecreasing=bool(np.all(np.diff(p) >= 0)),
             p_last_eq_len_i_eq_len_x=bool(p[-1] == len(i) == len(x)), n_features=len(feats), n_cells=len(cells),
             features_eq_nrow=len(feats) == nr, cells_eq_ncol=len(cells) == nc,
             feature_duplicates=int(len(feats) - len(set(feats))), cell_duplicates=int(len(cells) - len(set(cells))))
    colsum = np.zeros(nc)
    nnzcol = np.diff(p)
    n_nan = n_inf = n_neg = n_zero = n_dev = n_unsorted = 0
    maxdev = 0.0
    imin, imax = np.iinfo(np.int64).max, -1
    xmin, xmax = np.inf, -np.inf
    c0 = 0
    while c0 < nc:
        c1 = int(min(nc, max(c0 + 1, np.searchsorted(p, p[c0] + CHUNK, side="right") - 1)))
        a, b = int(p[c0]), int(p[c1])
        if b > a:
            xs = np.asarray(x[a:b]); ii = np.asarray(i[a:b]).astype(np.int64)
            n_nan += int(np.isnan(xs).sum()); n_inf += int(np.isinf(xs).sum())
            fin = xs[np.isfinite(xs)]
            if len(fin):
                n_neg += int((fin < 0).sum()); n_zero += int((fin == 0).sum())
                dev = np.abs(fin - np.round(fin))
                maxdev = max(maxdev, float(dev.max())); n_dev += int((dev > 1e-8).sum())
                xmin, xmax = min(xmin, float(fin.min())), max(xmax, float(fin.max()))
            imin, imax = min(imin, int(ii.min())), max(imax, int(ii.max()))
            d = np.diff(ii)
            bnd = (p[c0 + 1:c1] - a - 1)
            bnd = bnd[(bnd >= 0) & (bnd < len(d))]
            ok = np.ones(len(d), bool); ok[bnd] = False
            n_unsorted += int((d[ok] <= 0).sum())
            cs = np.concatenate([[0.0], np.cumsum(xs)])
            colsum[c0:c1] = cs[p[c0 + 1:c1 + 1] - a] - cs[p[c0:c1] - a]
        c0 = c1
    r.update(i_min=None if imax < 0 else imin, i_max=None if imax < 0 else imax,
             i_in_range=bool(imax < 0 or (imin >= 0 and imax < nr)), i_strictly_increasing_within_columns=n_unsorted == 0,
             n_nan=n_nan, n_inf=n_inf, n_negative=n_neg, non_negative=n_neg == 0, x_min=xmin, x_max=xmax,
             max_abs_dev_from_integer=maxdev, n_dev_gt_1e8=n_dev, integer_like=maxdev <= 1e-8, n_explicit_zero=n_zero,
             empty_columns=int((nnzcol == 0).sum()))
    r["structure_ok"] = all(r[k] for k in ("p0_zero", "p_nondecreasing", "p_last_eq_len_i_eq_len_x", "features_eq_nrow",
                                           "cells_eq_ncol", "i_in_range", "i_strictly_increasing_within_columns"))
    r["values_ok"] = n_nan == 0 and n_inf == 0 and r["non_negative"] and r["integer_like"]
    return r, colsum, nnzcol, feats, cells


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for c in iter(lambda: f.read(1 << 24), b""):
            h.update(c)
    return h.hexdigest()


def audit(bdir, out_prefix=None, vcc_mapping=True):
    bdir = Path(bdir)
    om = json.loads((bdir / "object_manifest.json").read_text())
    meta = read_metadata(bdir, om)
    res = dict(bridge_dir=str(bdir), matrices={}, n_meta_rows=int(len(meta)), meta_columns=list(meta.columns))
    sums = {}
    for key, m in om["matrices"].items():
        r, colsum, nnzcol, feats, cells = audit_matrix(bdir / m["dir"])
        res["matrices"][key] = r
        sums[key] = (colsum, nnzcol, cells)
    # per-cell agreement with metadata (all layers of one assay together)
    for assay, ncnt, nfeat in (("RNA", "nCount_RNA", "nFeature_RNA"), ("GDO", "nCount_GDO", "nFeature_GDO")):
        keys = [k for k in sums if k.startswith(assay + "__")]
        if not keys or ncnt not in meta.columns:
            continue
        cs = pd.concat([pd.Series(sums[k][0], index=sums[k][2]) for k in keys])
        nz = pd.concat([pd.Series(sums[k][1], index=sums[k][2]) for k in keys])
        ent = dict(layers=keys, cells_in_layers=int(len(cs)), duplicate_cells_across_layers=int(cs.index.duplicated().sum()),
                   meta_rownames_equal_cells_in_order=bool(len(keys) == 1 and list(cs.index) == list(meta.index)),
                   meta_rownames_equal_cells_as_set=set(cs.index) == set(meta.index))
        mc = meta[ncnt].reindex(cs.index).to_numpy(float)
        ent[f"{ncnt}_equal_colsum"] = int((mc == cs.to_numpy()).sum())
        ent[f"{ncnt}_max_abs_diff"] = float(np.nanmax(np.abs(mc - cs.to_numpy()))) if len(cs) else 0.0
        if nfeat in meta.columns:
            mf = meta[nfeat].reindex(nz.index).to_numpy(float)
            ent[f"{nfeat}_equal_diff_p"] = int((mf == nz.to_numpy()).sum())
            ent[f"{nfeat}_max_abs_diff"] = float(np.nanmax(np.abs(mf - nz.to_numpy()))) if len(nz) else 0.0
        ent["all_cells_match"] = bool(ent[f"{ncnt}_equal_colsum"] == len(cs) and (nfeat not in meta.columns or ent[f"{nfeat}_equal_diff_p"] == len(nz)))
        res[f"per_cell_{assay}"] = ent
    cn = list(meta.columns)
    res["column_candidates"] = dict(
        perturbation=[c for c in cn if re.search(r"(?i)(^gene$|target|pert|knock|kd)", c)],
        guide=[c for c in cn if re.search(r"(?i)(guide|sgrna|grna|protospacer|gdo)", c)],
        fingerprint_quality=[c for c in cn if re.search(r"(?i)(fingerprint|qual|qc|pass|filter|keep|score|percent|mito|^mt|ribo|doublet|ncount|nfeature)", c)],
        batch_sample=[c for c in cn if re.search(r"(?i)(sample|batch|lane|gem|orig|library|run)", c)])
    res["text_columns"] = {}
    for c in cn:
        if meta[c].dtype == object:
            vc = meta[c].value_counts(dropna=False)
            res["text_columns"][c] = dict(n_unique=int(len(vc)), n_na=int(meta[c].isna().sum()),
                                          top10={str(k): int(v) for k, v in vc.head(10).items()},
                                          control_like={str(k): int(v) for k, v in vc.items() if k is not None and CTRL_PAT.search(str(k))})
    if "gene" in meta.columns:
        res["no_target_cells"] = int((meta["gene"] == "NO-TARGET").sum())
        if MANIFEST.exists():
            mf = pd.read_csv(MANIFEST, sep=r"\s+")
            nt = mf[mf["gene"] == "NO-TARGET"]
            res["manifest_no_target"] = dict(rows=nt.to_dict("records"),
                                             filtered_equals_manifest=res["no_target_cells"] in set(nt["cell_count"].astype(int)))
        if vcc_mapping:
            import vip_capped_validate as cv
            lab = meta["gene"].value_counts().rename_axis("label").reset_index(name="n_cells")
            ctrl = {k for k in lab["label"] if CTRL_PAT.search(str(k))}
            vmap = cv.map_vcc(lab, ctrl, cv.build_sym2ens())
            okm = vmap[vmap.category.isin(["exact_symbol", "ensembl_unique"])]
            res["vcc300"] = dict(categories=vmap["category"].value_counts().to_dict(), n_mapped=int(len(okm)),
                                 n_mapped_ge20=int((okm.n_cells >= 20).sum()), n_mapped_ge40=int((okm.n_cells >= 40).sum()),
                                 non_exact=vmap[~vmap.category.isin(["exact_symbol", "unmapped"])].to_dict("records"))
            res["_vmap"] = vmap
    res["sha256"] = {str(f.relative_to(bdir)): sha256(f) for f in sorted(bdir.rglob("*")) if f.is_file()}
    mats_ok = all(m["structure_ok"] and m["values_ok"] for m in res["matrices"].values())
    cells_ok = all(res[k]["all_cells_match"] for k in res if k.startswith("per_cell_"))
    res["verdict"] = "PASS" if (mats_ok and cells_ok) else "FAIL"
    vmap = res.pop("_vmap", None)
    if out_prefix is not None:
        out_prefix = Path(out_prefix)
        Path(str(out_prefix) + ".json").write_text(json.dumps(res, indent=1, default=str))
        if vmap is not None:
            vmap.to_csv(str(out_prefix) + "_vcc_mapping.csv", index=False)
        Path(str(out_prefix) + ".md").write_text(audit_md(res))
    return res


def audit_md(res):
    L = ["# VIP bridge matrix audit (exported files only; RDS not re-read)", "", f"verdict: **{res['verdict']}**", ""]
    for k, m in res["matrices"].items():
        L += [f"## {k}", f"- shape {m['shape']}, nnz {m['nnz']:,}, empty columns {m['empty_columns']}",
              f"- structure_ok {m['structure_ok']} (p0 {m['p0_zero']}, p monotone {m['p_nondecreasing']}, p[-1]=len {m['p_last_eq_len_i_eq_len_x']}, "
              f"i in [0,nrow) {m['i_in_range']}, i sorted/unique per column {m['i_strictly_increasing_within_columns']})",
              f"- values_ok {m['values_ok']}: NaN {m['n_nan']}, Inf {m['n_inf']}, negative {m['n_negative']}, min {m['x_min']}, max {m['x_max']}, "
              f"max|x-round(x)| {m['max_abs_dev_from_integer']}, explicit zeros {m['n_explicit_zero']}",
              f"- names: features {m['n_features']} (dup {m['feature_duplicates']}), cells {m['n_cells']} (dup {m['cell_duplicates']})", ""]
    for k in [k for k in res if k.startswith("per_cell_")]:
        L += [f"## {k}", "- " + json.dumps(res[k]), ""]
    L += ["## metadata", f"- {res['n_meta_rows']} rows; columns {res['meta_columns']}", f"- candidates {json.dumps(res['column_candidates'])}"]
    for c, t in res["text_columns"].items():
        L.append(f"- `{c}`: unique {t['n_unique']}, NA {t['n_na']}, control-like {t['control_like']}")
    if "no_target_cells" in res:
        L.append(f"- NO-TARGET cells: {res['no_target_cells']}; manifest: {json.dumps(res.get('manifest_no_target'), default=str)}")
    if "vcc300" in res:
        v = res["vcc300"]
        L += ["", "## VCC 300 (gene column; nothing applied to model inputs)", f"- {v['categories']}; mapped {v['n_mapped']}, "
              f"n_cells>=20 {v['n_mapped_ge20']}, >=40 {v['n_mapped_ge40']}"]
        L += [f"  - {r['vcc_target']}: {r['category']} -> {r['matched_label']} ({r['n_cells']}) {r['note']}" for r in v["non_exact"]]
    L += ["", f"## sha256 ({len(res['sha256'])} files)"] + [f"- {k}: {h}" for k, h in res["sha256"].items()] + [""]
    return "\n".join(L)


# ---------------- synthetic suite ----------------
def compare_case(case: str, cap: str, tag: str = "", byte_ref: bool = True) -> dict:
    base = SYN / case
    exp = json.loads((base / "reference" / "expected.json").read_text())
    bdir = base / f"bridge_cap{cap}{'_' + tag if tag else ''}"
    om = json.loads((bdir / "object_manifest.json").read_text())
    chk = {"exported_set": sorted(om["matrices"]) == sorted(exp["export"]),
           "skipped_rna_set": sorted(om["skipped_layers"].get("RNA", [])) == sorted(exp["skip_rna"])}
    for key in exp["export"]:
        rd = base / "reference" / key
        shape, p, i, x, feats, cells = read_matrix(bdir / om["matrices"][key]["dir"])
        rshape = tuple(int(v) for v in (rd / "dim.txt").read_text().split())
        t = pd.read_csv(rd / "triplets.csv")
        ref = sp.coo_matrix((t["x"].to_numpy(float), (t["i"].to_numpy() - 1, t["j"].to_numpy() - 1)), shape=rshape).tocsc()
        ref.sort_indices()
        chk[f"{key}_shape"] = shape == rshape
        chk[f"{key}_p"] = np.array_equal(p, ref.indptr.astype(np.int64))
        chk[f"{key}_i"] = np.array_equal(np.asarray(i), ref.indices)
        chk[f"{key}_x"] = np.array_equal(np.asarray(x), ref.data)
        chk[f"{key}_features"] = feats == (rd / "features.txt").read_text().split("\n")[:-1]
        chk[f"{key}_cells"] = cells == (rd / "cells.txt").read_text().split("\n")[:-1]
    meta = read_metadata(bdir, om)
    rmeta = pd.read_csv(base / "reference" / "meta.csv", index_col=0, keep_default_na=False)
    chk["meta_rownames"] = list(meta.index) == list(rmeta.index)
    for c in ("nCount_RNA", "nFeature_RNA"):
        chk[f"meta_{c}"] = np.array_equal(meta[c].to_numpy(float), rmeta[c].to_numpy(float))
    for c in ("gene", "guide", "sample"):
        chk[f"meta_{c}"] = list(meta[c]) == list(rmeta[c].astype(str))
    chk["no_target_count"] = int((meta["gene"] == "NO-TARGET").sum()) == int((rmeta["gene"] == "NO-TARGET").sum())
    au = audit(bdir, out_prefix=base / f"audit_cap{cap}{'_' + tag if tag else ''}", vcc_mapping=False)
    if tag and byte_ref:  # multi-chunk export must be byte-identical to the single-chunk export of the same object
        ref_dir = base / f"bridge_cap{cap}"
        bins = [str(f.relative_to(bdir)) for f in sorted(bdir.rglob("*")) if f.suffix in (".bin", ".txt", ".f64", ".u8")]
        chk["bytes_identical_to_single_chunk_export"] = all(sha256(bdir / b) == sha256(ref_dir / b) for b in bins) and len(bins) > 0
        chk["audit_multi_chunk_matches_single_chunk"] = all(
            au["matrices"][k][f] == json.loads(Path(str(base / f"audit_cap{cap}") + ".json").read_text())["matrices"][k][f]
            for k in au["matrices"] for f in ("nnz", "empty_columns", "x_max", "n_explicit_zero", "max_abs_dev_from_integer"))
    chk["audit_verdict_pass"] = au["verdict"] == "PASS"
    chk["audit_all_cells_match_RNA"] = au["per_cell_RNA"]["all_cells_match"]
    ref_empty = 0
    for key in exp["export"]:
        if key.startswith("RNA__"):
            t = pd.read_csv(base / "reference" / key / "triplets.csv")
            ncol = int((base / "reference" / key / "dim.txt").read_text().split()[1])
            ref_empty += ncol - t["j"].nunique()
    chk["audit_empty_columns_match_reference"] = sum(
        m["empty_columns"] for k, m in au["matrices"].items() if k.startswith("RNA__")) == ref_empty
    return chk


def run_stage(case, cap, tag="", env_extra=None):
    env = dict(os.environ, **(env_extra or {}))
    r = subprocess.run(["bash", str(STAGE), "synthetic", case, cap] + ([tag] if tag else []), capture_output=True, text=True, env=env)
    final = SYN / case / f"bridge_cap{cap}{'_' + tag if tag else ''}"
    tmps = sorted(str(p) for p in (SYN / case).glob("bridge.tmp.*"))
    return dict(case=case, cap=cap, tag=tag, env=env_extra or {}, stage_exit=r.returncode, final_exists=final.exists(), tmp_dirs_left=tmps,
                stdout_tail=r.stdout[-1500:])


def synthetic_suite():
    for d in SYN.glob("*/bridge*"):
        if d.is_dir():
            subprocess.run(["rm", "-rf", str(d)], check=True)
    out = dict(cases={})
    global CHUNK
    plan = (("S1", "S1", "2G", "", None, True), ("S2", "S2", "2G", "", None, True),
            ("S1_chunk7", "S1", "2G", "chunk7", {"VIP_BRIDGE_CHUNK": "7"}, True),
            ("S2_chunk7", "S2", "2G", "chunk7", {"VIP_BRIDGE_CHUNK": "7"}, True),
            ("N1", "N1", "2G", "", None, False), ("N2_S1_cap100M", "S1", "100M", "", None, False))
    for name, case, cap, tag, env_extra, must_pass in plan:
        st = run_stage(case, cap, tag, env_extra)
        if must_pass:
            ok_stage = st["stage_exit"] == 0 and st["final_exists"] and not [t for t in st["tmp_dirs_left"]]
            CHUNK = 37 if tag else int(os.environ.get("VIP_AUDIT_CHUNK", 25_000_000))  # multi-chunk audit for the chunk7 variants
            cmp = compare_case(case, cap, tag) if st["final_exists"] else {}
            st["compare"] = cmp
            st["pass"] = ok_stage and bool(cmp) and all(cmp.values())
        else:
            st["pass"] = st["stage_exit"] != 0 and not st["final_exists"]
        out["cases"][name] = st
    out["verdict"] = "PASS" if all(c["pass"] for c in out["cases"].values()) else "FAIL"
    out["code_sha256"] = code_hashes()
    (EXP / "vip_bridge_synthetic_test.json").write_text(json.dumps(out, indent=1, default=str))
    L = ["# VIP bridge exporter — synthetic test", "", f"verdict: **{out['verdict']}**", "",
         "Objects: scripts/vip_bridge_synthetic_make.R (seed 20261014). References use an independent route "
         "(LayerData + Matrix::summary triplets + write.csv); the exporter uses slots / LogMaps only.", "",
         "| case | expectation | stage exit | final dir | tmp left | result |", "|---|---|---|---|---|---|"]
    for n, c in out["cases"].items():
        L.append(f"| {n} | {'must fail, no final dir' if n.startswith('N') else 'export + exact match'} | {c['stage_exit']} | "
                 f"{c['final_exists']} | {len(c['tmp_dirs_left'])} | {'PASS' if c['pass'] else 'FAIL'} |")
    for n in ("S1", "S2", "S1_chunk7", "S2_chunk7"):
        cmp = out["cases"][n].get("compare", {})
        L += ["", f"## {n} comparisons", ", ".join(f"{k}={'ok' if v else 'FAIL'}" for k, v in cmp.items())]
    L += ["", "chunk7 variants: exporter chunk = 7 entries (VIP_BRIDGE_CHUNK) and audit chunk = 37 entries, so every chunk boundary path "
          "runs; their files must be byte-identical to the default single-chunk export.", "N1 = RNA counts layer stored as dgTMatrix (exporter must stop without converting); "
          "N2 = S1 under MemoryMax=100M (must be killed; partial tmp never renamed).", ""]
    (EXP / "vip_bridge_synthetic_test.md").write_text("\n".join(L))
    print(json.dumps({n: dict(pass_=c["pass"], exit=c["stage_exit"], final=c["final_exists"]) for n, c in out["cases"].items()}, indent=1))
    print("VERDICT", out["verdict"])
    return 0 if out["verdict"] == "PASS" else 1


def code_hashes() -> dict:
    names = ["vip_rds_bridge_export.R", "vip_bridge_stage.sh", "vip_bridge_validate.py", "vip_bridge_synthetic_make.R",
             "vip_bridge_stress_make.R"]
    return {n: sha256(REPO / "scripts" / n) for n in names if (REPO / "scripts" / n).exists()}


# ---------------- multi-chunk memory stress test ----------------
def h1_verify(bdir: Path) -> dict:
    f = json.loads((SYN / "H1" / "formula.json").read_text())
    om = json.loads((bdir / "object_manifest.json").read_text())
    shape, p, i, x, feats, cells = read_matrix(bdir / om["matrices"]["RNA__counts"]["dir"])
    nc, per = f["n_cells"], f["per_cell"]
    r = dict(shape=shape == (f["n_genes"], nc), p=bool(np.array_equal(p, np.arange(nc + 1, dtype=np.int64) * per)),
             features=feats == [f"HG{k:05d}" for k in range(1, f["n_genes"] + 1)],
             cells=cells == [f"HC{k:06d}-1" for k in range(1, nc + 1)])
    base = 4 * np.arange(per, dtype=np.int64)
    ok_i = ok_x = True
    for c0 in range(0, nc, 2000):
        c1 = min(nc, c0 + 2000)
        a, b = int(p[c0]), int(p[c1])
        ei = (base[None, :] + (np.arange(c0, c1) % 4)[:, None]).ravel()
        ok_i &= bool(np.array_equal(np.asarray(i[a:b]), ei))
        ok_x &= bool(np.array_equal(np.asarray(x[a:b]), (np.arange(a, b) % 7 + 1).astype(np.float64)))
    r.update(i=ok_i, x=ok_x)
    return r


def stress_metrics(df: pd.DataFrame) -> dict:
    from scipy.stats import spearmanr
    rss = df["rss_gib"].to_numpy()
    n = len(rss)
    first, last = float(np.median(rss[:10])), float(np.median(rss[-10:]))
    rho = spearmanr(np.arange(n), rss).correlation if np.ptp(rss) > 0 else 0.0
    rho = 0.0 if not np.isfinite(rho) else float(rho)
    slope = float(np.polyfit(np.arange(n), rss, 1)[0]) if n > 1 else 0.0
    rise_mib = slope * (n - 1) * 1024
    per_vec = df.groupby("vector", sort=False)["k"].max().to_dict()
    return dict(n_chunks_total=n, chunks_per_vector=per_vec, rss_first10_median_gib=first, rss_last10_median_gib=last,
                rss_diff_mib=(last - first) * 1024, rss_min_gib=float(rss.min()), rss_max_gib=float(rss.max()),
                spearman_rho=rho, linear_rise_mib=rise_mib, clear_monotone_increase=bool(rho >= 0.8 and rise_mib >= 64),
                cg_current_max_gib=float(df["cg_current_gib"].max()), elapsed_total_s=float(df.groupby("vector")["elapsed_s"].max().sum()))


def newest(pattern: str) -> Path:
    return sorted((EXP / "run_logs").glob(pattern), key=lambda q: q.stat().st_mtime)[-1]


def stress_case(name, case, cap, chunk, exact_fn, env_more=None):
    st = run_stage(case, cap, "stress", {"VIP_BRIDGE_CHUNK": str(chunk), **(env_more or {})})
    raw = newest(f"bridge_synthetic_{case}_cap{cap}_stress_*_wrapper.log").read_text()
    log, df, ends = parse_log(raw), parse_chunks(raw), loop_ends(raw)
    met = stress_metrics(df) if len(df) else {}
    exact = exact_fn() if st["final_exists"] else {"final_dir": False}
    crit = dict(exit_0=log["wrapper_exit"] == 0 and log["signalled"] is None, oom_0=log["events"].get("oom", -1) == 0,
                oom_kill_0=log["events"].get("oom_kill", -1) == 0, swap_peak_0=log["swap_peak"] == 0,
                finalize_pass=st["stage_exit"] == 0 and st["final_exists"], output_exact=all(exact.values()),
                ge_100_chunks_per_vector=bool(met) and all(v >= 100 for v in met["chunks_per_vector"].values()),
                rss_diff_le_256MiB=bool(met) and met["rss_diff_mib"] <= 256,
                no_clear_monotone_increase=bool(met) and not met["clear_monotone_increase"],
                no_chunk_object_left=len(ends) > 0 and not any(e["chunk_object_exists"] for e in ends))
    if env_more:
        crit["scope_settings_verified"] = log["settings_verified"] and not log["settings_mismatch"]
    mem = dict(cap=cap, memory_peak_gib=None if log["memory_peak"] is None else log["memory_peak"] / GIB,
               cap_gib=None if log["memory_max"] in (None, "max") else int(log["memory_max"]) / GIB,
               sampled_anon_peak_gib=(log["sampled_anon_peak"] or 0) / GIB, sampled_file_peak_gib=(log["sampled_file_peak"] or 0) / GIB,
               maxrss_gib=(log["maxrss_kb"] or 0) / 1024 ** 2, events=log["events"], memory_high=log["memory_high"],
               at_current_peak_gib={k: (v or 0) / GIB for k, v in log["at_peak"].items()},
               max_events_zero=log["events"].get("max", -1) == 0, high_events=log["events"].get("high"),
               vmrss_read_complete_gib=next((s["vmrss_gib"] for s in log["steps"] if s["tag"] == "READ_COMPLETE"), None))
    return dict(name=name, case=case, chunk=chunk, criteria=crit, passed=all(crit.values()), metrics=met, exact=exact,
                memory=mem, loop_ends=ends), df


def stress_control(cap, chunk, high_env=None):
    """Run-1 exporter (commit 250777b, no gc) on H1 with the same cap and chunk: shows whether the test can see the bug."""
    import time
    ts = time.strftime("%Y%m%d-%H%M%S")
    old = SYN / "H1" / "exporter_250777b.R"
    old.write_text(subprocess.run(["git", "-C", str(REPO), "show", "250777b:scripts/vip_rds_bridge_export.R"],
                                  capture_output=True, text=True, check=True).stdout)
    out = SYN / "H1" / "control.tmp"
    subprocess.run(["rm", "-rf", str(out)], check=True)
    logp = EXP / "run_logs" / f"bridge_stress_control_250777b_{ts}_wrapper.log"
    cmd = ["systemd-run", "--user", "--scope", "--quiet", f"--unit=vip-stress-control-{ts}"] + (
        ["-p", f"MemoryHigh={high_env['VIP_MEMORY_HIGH']}"] if high_env else []) + ["-p", f"MemoryMax={cap}",
           "-p", "MemorySwapMax=0", "-p", "OOMPolicy=continue", "--", str(STAGE), "__inner", f"{logp}.timeseries.csv",
           "Rscript", "--vanilla", str(old), str(SYN / "H1" / "object.rds"), str(out)]
    with open(logp, "w") as fh:
        subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, env=dict(os.environ, VIP_BRIDGE_CHUNK=str(chunk), **(high_env or {})))
    raw = logp.read_text()
    log = parse_log(raw)
    ts_df = pd.read_csv(f"{logp}.timeseries.csv")
    start = next((s for s in log["steps"] if s["tag"] == "RNA_COUNTS_EXPORT_START"), None)
    growth = None
    if start is not None:
        t0 = pd.Timestamp(start["time"]).tz_localize("Asia/Tokyo").timestamp()
        after = ts_df[ts_df.epoch >= t0]
        if len(after):
            growth = float((after.anon.max() - after.anon.iloc[0]) / 2 ** 20)
    subprocess.run(["rm", "-rf", str(out)], check=True)
    return dict(exporter="250777b (run 1, no gc)", cap=cap, memory_high=(high_env or {}).get("VIP_MEMORY_HIGH"), chunk=chunk,
                log=str(logp.relative_to(REPO)),
                anon_growth_after_export_start_mib=growth, events=log["events"], signalled=log["signalled"],
                maxrss_gib=(log["maxrss_kb"] or 0) / 1024 ** 2,
                sensitivity_demonstrated=bool((growth or 0) > 256 or log["events"].get("oom_kill", 0) > 0))


def stress_suite(h1_cap: str, h1_high: str = ""):
    for d in list(SYN.glob("T1/bridge*")) + list(SYN.glob("H1/bridge*")):
        subprocess.run(["rm", "-rf", str(d)], check=True)
    t1, df1 = stress_case("T1_small_matrix", "T1", "2G", 5000,
                          lambda: {k: v for k, v in compare_case("T1", "2G", "stress", byte_ref=False).items()})
    mib = lambda v: int(v.rstrip("M")) * 2 ** 20
    high_env = dict(VIP_MEMORY_HIGH=h1_high, VIP_EXPECT_MEMORY_HIGH=str(mib(h1_high)), VIP_EXPECT_MEMORY_MAX=str(mib(h1_cap)),
                    VIP_EXPECT_SWAP_MAX="0") if h1_high else None
    h1, df2 = stress_case("H1_heap_scaled", "H1", h1_cap, 4_000_000,
                          lambda: {**h1_verify(SYN / "H1" / f"bridge_cap{h1_cap}_stress"),
                                   **{"audit_" + k: v for k, v in (lambda au: {"verdict_pass": au["verdict"] == "PASS",
                                       "all_cells_match": au["per_cell_RNA"]["all_cells_match"]})(
                                       audit(SYN / "H1" / f"bridge_cap{h1_cap}_stress", out_prefix=SYN / "H1" / "audit_stress",
                                             vcc_mapping=False)).items()}}, env_more=high_env)
    ctrl = stress_control(h1_cap, 4_000_000, high_env)
    out = dict(runs=[t1, h1], control=ctrl, code_sha256=code_hashes(),
               definitions=dict(rss="VmRSS after gc() following each chunk (CHUNK lines)",
                                rss_diff="median(last 10 chunks) - median(first 10 chunks), i then x in run order; PASS <= 256 MiB",
                                clear_monotone_increase="Spearman rho(chunk no, RSS) >= 0.8 AND linear-fit rise over the run >= 64 MiB",
                                h1_cap="loaded heap (VmRSS at READ_COMPLETE expected ~object.size + 0.25 GiB) + 2.52 GiB, the real run's headroom"))
    out["verdict"] = "PASS" if (t1["passed"] and h1["passed"]) else "FAIL"
    (EXP / "vip_bridge_gc_stress.json").write_text(json.dumps(out, indent=1, default=str))
    tsv = pd.concat([df1.assign(run="T1_small_matrix"), df2.assign(run="H1_heap_scaled")])
    tsv.insert(1, "chunk_seq", tsv.groupby("run").cumcount() + 1)
    tsv[["run", "chunk_seq", "vector", "k", "n_chunks", "pct", "rss_gib", "cg_current_gib", "elapsed_s"]].to_csv(
        EXP / "vip_bridge_gc_stress_memory.tsv", sep="\t", index=False)
    L = ["# VIP bridge exporter — multi-chunk memory stress test (fixed exporter)", "", f"verdict: **{out['verdict']}**", "",
         "Definitions: " + "; ".join(f"{k}: {v}" for k, v in out["definitions"].items()), "",
         "| run | chunk | chunks/vector | RSS first10 / last10 median (GiB) | diff (MiB) | rho | rise (MiB) | exit/oom/kill/swap | exact | PASS |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for r in (t1, h1):
        m, c = r["metrics"], r["criteria"]
        L.append(f"| {r['name']} | {r['chunk']:,} | {m.get('chunks_per_vector')} | {m.get('rss_first10_median_gib', 0):.4f} / "
                 f"{m.get('rss_last10_median_gib', 0):.4f} | {m.get('rss_diff_mib', 0):.1f} | {m.get('spearman_rho', 0):.2f} | "
                 f"{m.get('linear_rise_mib', 0):.1f} | {c['exit_0']}/{c['oom_0']}/{c['oom_kill_0']}/{c['swap_peak_0']} | "
                 f"{c['output_exact']} | {'PASS' if r['passed'] else 'FAIL'} |")
    L += ["", "## criteria"] + [f"- {r['name']}: " + ", ".join(f"{k}={'ok' if v else 'FAIL'}" for k, v in r["criteria"].items()) for r in (t1, h1)]
    L += ["", "## memory vs cap (page cache counts toward memory.peak)"]
    for r in (t1, h1):
        mm = r["memory"]
        L.append(f"- {r['name']}: memory.high {mm.get('memory_high')}, max events {mm['events'].get('max')}, high events "
                 f"{mm['events'].get('high')}; memory.stat at memory.current peak (GiB) "
                 f"{ {k: round(v, 3) for k, v in mm.get('at_current_peak_gib', {}).items()} }")
        L.append(f"- {r['name']}: cap {mm['cap']}, VmRSS at READ_COMPLETE {mm['vmrss_read_complete_gib']} GiB, max RSS {mm['maxrss_gib']:.3f} GiB, "
                 f"memory.peak {mm['memory_peak_gib']:.3f} GiB, sampled anon / page-cache peak {mm['sampled_anon_peak_gib']:.3f} / "
                 f"{mm['sampled_file_peak_gib']:.3f} GiB, events {mm['events']}")
    L += ["", "## control: run-1 exporter (250777b, no gc) on H1, same cap and chunk",
          f"- {json.dumps(ctrl, default=str)}", "",
          "Per-chunk table: `vip_bridge_gc_stress_memory.tsv`.", ""]
    (EXP / "vip_bridge_gc_stress.md").write_text("\n".join(L))
    print(json.dumps(dict(verdict=out["verdict"], T1=t1["criteria"], H1=h1["criteria"], H1_memory=h1["memory"],
                          control=ctrl), indent=1, default=str))
    return 0 if out["verdict"] == "PASS" else 1


def classify_run2(log_path, final, finalize_exit):
    """GREEN / YELLOW / FAIL for real run 2, by the pre-registered rules in vip_bridge_run2_classification_rules.yaml."""
    import yaml
    rules = yaml.safe_load((EXP / "vip_bridge_run2_classification_rules.yaml").read_text())
    raw = Path(log_path).read_text(errors="replace")
    log = parse_log(raw)
    final = Path(final)
    aj = EXP / "vip_bridge_matrix_audit.json"
    au = json.loads(aj.read_text()) if (final.exists() and aj.exists()) else None
    tags = [x["tag"] for x in log["steps"]]
    req = dict(r_exit_code_zero=log["wrapper_exit"] == 0, no_signal=log["signalled"] is None,
               oom_zero=log["events"].get("oom", -1) == 0, oom_kill_zero=log["events"].get("oom_kill", -1) == 0,
               swap_peak_zero=log["swap_peak"] == 0, bridge_complete="BRIDGE_COMPLETE" in tags,
               scope_settings_verified=log["settings_verified"] and not log["settings_mismatch"],
               atomic_rename_complete=finalize_exit == 0 and final.exists())
    info = {}
    if au is not None:
        mats = au["matrices"].values()
        pc = au.get("per_cell_RNA", {})
        req.update(csc_audit_pass=all(m["structure_ok"] and m["values_ok"] and m["feature_duplicates"] == 0
                                      and m["cell_duplicates"] == 0 for m in mats),
                   ncount_all_cells_match=pc.get("nCount_RNA_equal_colsum") == pc.get("cells_in_layers") == au["n_meta_rows"],
                   nfeature_all_cells_match=pc.get("nFeature_RNA_equal_diff_p") == pc.get("cells_in_layers") == au["n_meta_rows"],
                   metadata_cell_order_match=bool(pc.get("meta_rownames_equal_cells_in_order")))
        info["gdo_per_cell"] = au.get("per_cell_GDO")
    maxrss = (log["maxrss_kb"] or 0) / 1024 ** 2
    peak = (log["memory_peak"] or 0) / GIB
    high_ev, max_ev = log["events"].get("high", 0), log["events"].get("max", 0)
    yellow = dict(max_events_nonzero=max_ev > 0, max_rss_gt_green_limit=maxrss > rules["max_rss_green_gib"],
                  memory_peak_near_22g=peak >= rules["memory_peak_near_22g_gib"],
                  high_events_many=high_ev > rules["high_events_many_threshold"])
    if au is None and all(req.values()):
        verdict = "INCOMPLETE_AUDIT"     # export finished but the audit did not produce its JSON: re-run the audit only
    elif not all(req.values()):
        verdict = "FAIL"
    else:
        verdict = "YELLOW_PASS" if any(yellow.values()) else "GREEN_PASS"
    out = dict(verdict=verdict, required=req, yellow_triggers=yellow, rules=rules, info=info,
               memory=dict(max_rss_gib=maxrss, memory_peak_gib=peak, swap_peak=log["swap_peak"], events=log["events"],
                           memory_high=log["memory_high"], memory_max=log["memory_max"], swap_max=log["swap_max"],
                           at_current_peak_gib={k: (v or 0) / GIB for k, v in log["at_peak"].items()},
                           sampled_proc_rss_gib=(log["sampled_proc_rss_kb"] or 0) / 1024 ** 2),
               progress=chunk_progress(raw), steps=log["steps"],
               export_total_bytes=sum(q.stat().st_size for q in final.rglob("*") if q.is_file()) if final.exists() else 0)
    (EXP / "vip_bridge_run2_classification.json").write_text(json.dumps(out, indent=1, default=str))
    L = ["# VIP bridge run 2 — classification", "", f"verdict: **{verdict}**", "",
         "## required (all must hold)"] + [f"- {k}: {'ok' if v else 'FAIL'}" for k, v in req.items()]
    L += ["", "## yellow triggers"] + [f"- {k}: {v}" for k, v in yellow.items()]
    L += ["", "## memory", f"- {json.dumps(out['memory'], default=str)}", "", f"## progress\n- {json.dumps(out['progress'])}",
          "", f"- export total {out['export_total_bytes'] / GIB:.3f} GiB", f"- GDO per-cell (informational): {json.dumps(info.get('gdo_per_cell'))}", ""]
    (EXP / "vip_bridge_run2_classification.md").write_text("\n".join(L))
    print(json.dumps(dict(verdict=verdict, required=req, yellow=yellow, memory=out["memory"]), indent=1, default=str))
    return 0 if verdict in ("GREEN_PASS", "YELLOW_PASS") else 1


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("finalize")
    f.add_argument("--mode", choices=["synthetic", "real"], required=True)
    for a in ("--tmp", "--final", "--log", "--precheck"):
        f.add_argument(a, required=True)
    f.add_argument("--run-tag", default="")
    sub.add_parser("synthetic-suite")
    st = sub.add_parser("stress-suite")
    st.add_argument("--h1-cap", required=True)
    st.add_argument("--h1-high", default="")
    c2 = sub.add_parser("classify-run2")
    c2.add_argument("--log", required=True)
    c2.add_argument("--final", required=True)
    c2.add_argument("--finalize-exit", type=int, required=True)
    a = sub.add_parser("audit")
    a.add_argument("--dir", required=True)
    a.add_argument("--out-prefix", default=str(EXP / "vip_bridge_matrix_audit"))
    args = ap.parse_args()
    if args.cmd == "finalize":
        sys.exit(finalize(args.mode, args.tmp, args.final, args.log, args.precheck, args.run_tag))
    if args.cmd == "synthetic-suite":
        sys.exit(synthetic_suite())
    if args.cmd == "stress-suite":
        sys.exit(stress_suite(args.h1_cap, args.h1_high))
    if args.cmd == "classify-run2":
        sys.exit(classify_run2(args.log, args.final, args.finalize_exit))
    res = audit(args.dir, out_prefix=args.out_prefix)
    print(json.dumps({k: res[k] for k in ("verdict",) if k in res}))
    sys.exit(0 if res["verdict"] == "PASS" else 1)


if __name__ == "__main__":
    main()
