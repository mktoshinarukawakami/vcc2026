"""Validate one capped VIP R stage (D1 load-only / D2 smoke) and publish its outputs atomically.

A stage counts as successful only if ALL hold: Rscript exit code 0 (not signalled), memory.events oom=0 and
oom_kill=0, memory.swap.peak=0, the completion sentinel printed in the log AND stored as the JSON's
completion_sentinel, the .tmp JSON parses, every required field exists, and the stage's semantic checks pass.
Only then are the stage's <name>.tmp files renamed (os.replace) to their final names. A .tmp left by an OOM /
kill is never published. The memory record (<stage>_memory.txt) is always written, PASS or FAIL.

Memory class from /usr/bin/time "Maximum resident set size": <=16 GiB GREEN, <=18 GiB YELLOW, >18 GiB FAIL.

D2 adds (Python, from the small side tables written by vip_rds_smoke.R):
  - VCC 300 target -> perturbation label mapping: exact symbol / Ensembl unique / alias candidate / ambiguous /
    unmapped. Ensembl route = union of the orion gene_metadata reference (unique symbols only) and Ensembl GTF
    110 gene_name. No HGNC alias table exists locally, so alias candidates are case/punctuation-normalised
    matches only. Nothing here is applied to any model input.
  - measured features -> official 18,533 axis (exact / Ensembl unique / ambiguous / unmapped)
  - true-NTC candidate vs the VIP manifest (data/raw/vip_k562/genome_wide_manifest.txt)

CLI: python scripts/vip_capped_validate.py --stage d1|d2 --log <wrapper log> --precheck <precheck txt>
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
EXP = REPO / "experiments" / "vip_k562_family_bulk"
MANIFEST = REPO / "data" / "raw" / "vip_k562" / "genome_wide_manifest.txt"
PERTS = REPO / "data" / "external" / "vcc_2026_controls" / "pert_counts.csv"
OFFICIAL = REPO / "data" / "external" / "vcc_2026_controls" / "gene_names.csv"
GTF = REPO / "data" / "external" / "ensembl_gtf" / "Homo_sapiens.GRCh38.110.gtf.gz"
GIB = 2 ** 30

STAGES = {
    "d1": dict(json="vip_filtered_load_only.json", md="vip_filtered_load_only.md",
               mem="vip_filtered_load_only_memory.txt", sentinel="VIP_D1_LOAD_ONLY_COMPLETE",
               side=[],
               required=["class", "object_version", "assays", "layers", "n_cells", "n_genes_default_assay",
                         "meta_column_names", "counts_layer_found", "counts_class", "counts_dim",
                         "counts_is_sparse", "mem_gib", "packages", "completion_sentinel"]),
    "d2": dict(json="vip_filtered_object_audit.json", md="vip_filtered_object_audit.md",
               mem="vip_filtered_memory.txt", sentinel="VIP_D2_SMOKE_COMPLETE",
               side=["vip_filtered_features.txt", "vip_filtered_guides.tsv", "vip_filtered_perturbation_labels.tsv",
                     "vip_filtered_ntc_barcodes.txt"],
               required=["class", "object_version", "assays", "assay_info", "meta_columns", "counts",
                         "column_candidates", "control_candidates", "vcc300_exact", "genes", "mem_gib",
                         "packages", "completion_sentinel"]),
}


def parse_log(text: str) -> dict:
    def grab(pat, conv=str, default=None):
        m = re.search(pat, text, re.M)
        return conv(m.group(1)) if m else default
    ev = grab(r"^memory\.events: (.*)$", str, "")
    events = {k: int(v) for k, v in re.findall(r"(\w+) (\d+)", ev)}
    return dict(
        maxrss_kb=grab(r"Maximum resident set size \(kbytes\): (\d+)", int),
        elapsed=grab(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)"),
        major_faults=grab(r"Major \(requiring I/O\) page faults: (\d+)", int),
        minor_faults=grab(r"Minor \(reclaiming a frame\) page faults: (\d+)", int),
        time_exit_status=grab(r"Exit status: (\d+)", int),
        signalled=grab(r"Command terminated by signal (\d+)", int),
        memory_max=grab(r"^memory\.max=(\S+)"), swap_max=grab(r"memory\.swap\.max=(\S+)"),
        memory_peak=grab(r"memory\.peak=(\d+)", int), swap_peak=grab(r"memory\.swap\.peak=(\d+)", int),
        memory_current=grab(r"memory\.current=(\d+)", int),
        sampled_anon_peak=grab(r"sampled_1s_peak anon=(\d+)", int), sampled_file_peak=grab(r"file=(\d+)", int),
        events=events, wrapper_exit=grab(r"^EXIT=(\d+)", int))


def mem_class(maxrss_kb):
    if maxrss_kb is None:
        return "FAIL"
    g = maxrss_kb / 1024 ** 2
    return "GREEN" if g <= 16 else ("YELLOW" if g <= 18 else "FAIL")


# ---------------- gene / target mapping (D2) ----------------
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


def build_sym2ens():
    from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference
    orion = load_symbol_to_ensembl_reference()
    gtf = gtf_name_to_ids()

    def ens(sym: str) -> set:
        s = set(gtf.get(sym, set()))
        if sym in orion:
            s.add(orion[sym])
        return s
    return ens


def norm(s: str) -> str:
    return re.sub(r"[-_.\s]", "", s).upper()


def map_vcc(labels: pd.DataFrame, ntc_labels: set, ens) -> pd.DataFrame:
    vcc = pd.read_csv(PERTS)["target_gene"].tolist()
    lab = labels[~labels["label"].isin(ntc_labels)]
    n_by = dict(zip(lab["label"], lab["n_cells"]))
    lab_ens = {l: ens(l) for l in lab["label"]}
    by_ens = defaultdict(set)
    for l, s in lab_ens.items():
        if len(s) == 1:
            by_ens[next(iter(s))].add(l)
    by_norm = defaultdict(set)
    for l in lab["label"]:
        by_norm[norm(l)].add(l)
    rows = []
    for v in vcc:
        e = ens(v)
        r = dict(vcc_target=v, vcc_ensembl=";".join(sorted(e)), category="unmapped", matched_label="", n_cells=0, note="")
        if v in n_by:
            r.update(category="exact_symbol", matched_label=v, n_cells=int(n_by[v]))
            if len(e) > 1:
                r["note"] = "symbol has >1 Ensembl id in the references"
        elif len(e) > 1:
            r.update(category="ambiguous", note="VCC symbol maps to >1 Ensembl id")
        else:
            hits = sorted(by_ens.get(next(iter(e)), set())) if e else []
            if len(hits) == 1:
                r.update(category="ensembl_unique", matched_label=hits[0], n_cells=int(n_by[hits[0]]))
            elif len(hits) > 1:
                r.update(category="ambiguous", matched_label="|".join(hits), note="several labels share the Ensembl id")
            else:
                cands = sorted(by_norm.get(norm(v), set()) - {v})
                if cands:
                    r.update(category="alias_candidate", matched_label="|".join(cands),
                             n_cells=int(sum(n_by[c] for c in cands)), note="case/punctuation match only; NOT applied")
        rows.append(r)
    return pd.DataFrame(rows)


def map_features(features: list, ens) -> dict:
    official = pd.read_csv(OFFICIAL).iloc[:, 0].astype(str).tolist()
    off_set = set(official)
    off_by_ens = defaultdict(set)
    for o in official:
        s = ens(o)
        if len(s) == 1:
            off_by_ens[next(iter(s))].add(o)
    cat = defaultdict(int)
    hit_official = set()
    for f in features:
        if f in off_set:
            cat["exact_symbol"] += 1
            hit_official.add(f)
            continue
        s = ens(f)
        if len(s) > 1:
            cat["ambiguous"] += 1
            continue
        hits = off_by_ens.get(next(iter(s)), set()) if s else set()
        if len(hits) == 1:
            o = next(iter(hits))
            if o in hit_official:
                cat["ensembl_unique_but_official_already_taken"] += 1
            else:
                cat["ensembl_unique"] += 1
                hit_official.add(o)
        elif len(hits) > 1:
            cat["ambiguous"] += 1
        else:
            cat["unmapped"] += 1
    return dict(n_features=len(features), n_official=len(official), categories=dict(cat),
                official_covered=len(hit_official), official_not_measured=len(official) - len(hit_official))


def manifest_relation(audit: dict) -> dict:
    m = pd.read_csv(MANIFEST, sep=r"\s+")
    ctrl = m[m["gene"].str.contains(r"(?i)target|control|ntc", regex=True)]
    out = dict(manifest_control_rows=ctrl.to_dict("records"))
    det = audit.get("ntc_candidate_detail") or {}
    out["filtered_object_candidates"] = {k: v.get("n_cells") for k, v in det.items()}
    for k, v in det.items():
        mm = m[m["gene"] == k]
        if len(mm):
            out[f"{k}_manifest_cell_count_per_bin"] = sorted(set(mm["cell_count"].astype(int)))
            out[f"{k}_manifest_is_in_filtered_obj"] = sorted(set(mm["is_in_filtered_obj"].astype(str)))
            out[f"{k}_filtered_count_equals_manifest"] = int(v.get("n_cells", -1)) in set(mm["cell_count"].astype(int))
    return out


# ---------------- reports ----------------
def mem_lines(stage, log, verdict, checks, precheck_txt, raw_log):
    g = lambda b: "NA" if b is None else f"{b / GIB:.3f} GiB"
    rss = log["maxrss_kb"]
    rss_gib = "NA" if rss is None else f"{rss / 1024 ** 2:.3f}"
    lines = [f"# VIP {stage.upper()} memory record", "",
             f"verdict: {verdict}", f"memory_class (time -v max RSS): {mem_class(rss)}",
             f"max RSS: {rss} kB = {rss_gib} GiB",
             f"elapsed (wall): {log['elapsed']}", f"major page faults: {log['major_faults']}",
             f"minor page faults: {log['minor_faults']}", f"exit (wrapper/Rscript): {log['wrapper_exit']}",
             f"terminated by signal: {log['signalled']}",
             f"cgroup memory.max: {log['memory_max']}  memory.swap.max: {log['swap_max']}",
             f"cgroup memory.peak: {g(log['memory_peak'])} (anon + page cache)",
             f"cgroup memory.swap.peak: {log['swap_peak']}", f"cgroup memory.current (after exit): {g(log['memory_current'])}",
             f"sampled 1 s peak anon: {g(log['sampled_anon_peak'])}  file (page cache): {g(log['sampled_file_peak'])}",
             f"memory.events: {log['events']}", "", "## checks"]
    lines += [f"- {k}: {'PASS' if v else 'FAIL'}" for k, v in checks.items()]
    lines += ["", "## pre-run checks", precheck_txt.rstrip(), "", "## raw wrapper log", "```", raw_log.rstrip(), "```", ""]
    return "\n".join(lines)


def d1_md(a, log, verdict):
    lay = []
    for k, v in a["layers"].items():
        ls = v["layers"] if isinstance(v["layers"], list) else [str(v["layers"])]
        lay.append(f"{k}: {v['assay_class']} [{', '.join(ls)}]")
    return "\n".join([
        "# VIP genome_wide_filtered.rds — D1 load-only", "",
        f"verdict: **{verdict}** (memory class {mem_class(log['maxrss_kb'])})", "",
        "| item | value |", "|---|---|",
        f"| R / Matrix / SeuratObject | {a['r_version']} / {a['packages']['Matrix']} / {a['packages']['SeuratObject']} |",
        f"| readRDS seconds | {a['readRDS_seconds']} |",
        f"| VmHWM after readRDS (GiB) | {a['mem_gib']['after_readRDS']['VmHWM']} |",
        f"| time -v max RSS (GiB) | {log['maxrss_kb'] / 1024 ** 2:.3f} |",
        f"| cgroup memory.peak (GiB, anon+cache) | {log['memory_peak'] / GIB:.3f} |",
        f"| memory.swap.peak | {log['swap_peak']} |",
        f"| memory.events | {log['events']} |",
        f"| class | {', '.join(a['class'])} |", f"| object version | {a['object_version']} |",
        f"| assays | {', '.join(a['assays'])} (default {a['default_assay']}) |",
        f"| layers | {'; '.join(lay)} |",
        f"| cells / genes | {a['n_cells']} / {a['n_genes_default_assay']} |",
        f"| metadata columns | {', '.join(a['meta_column_names'])} |",
        f"| counts layer | found={a['counts_layer_found']} class={a.get('counts_class')} dim={a.get('counts_dim')} sparse={a.get('counts_is_sparse')} |",
        "", "No value scan, no target/control tally, no conversion was run in D1.", ""])


def d2_md(a, log, verdict, vmap, fmap, rel):
    c, v = a["counts"], a["counts"]["values"]
    cat = vmap["category"].value_counts().to_dict()
    ok = vmap[vmap.category.isin(["exact_symbol", "ensembl_unique"])]
    lines = [
        "# VIP genome_wide_filtered.rds — D2 smoke audit", "",
        f"verdict: **{verdict}** (memory class {mem_class(log['maxrss_kb'])})", "",
        "## memory", f"- time -v max RSS {log['maxrss_kb'] / 1024 ** 2:.3f} GiB; VmHWM after readRDS {a['mem_gib']['after_readRDS']['VmHWM']} GiB",
        f"- cgroup memory.peak {log['memory_peak'] / GIB:.3f} GiB (anon+cache); swap.peak {log['swap_peak']}; events {log['events']}",
        "", "## object",
        f"- class {', '.join(a['class'])}; version {a['object_version']}; assays {a['assays']} (default {a['default_assay']})",
        f"- assay_info: {json.dumps(a['assay_info'])}",
        f"- reductions {a['reductions']}; graphs {a['graphs']}; commands {a['commands']}; misc {a['misc_names']}; tools {a['tools_names']}",
        "", "## raw counts",
        f"- class {c['class']}, sparse {c['is_sparse']}, dim {c['dim']}, nnz {c['nnz']:,} (density {c['density']:.4f}), in-memory {c['object_size_gib']} GiB",
        f"- slots {c['slot_names']}; structure {json.dumps(c['structure'])}",
        f"- x: min {v['x_min']}, max {v['x_max']}, NaN {v['n_nan']}, Inf {v['n_inf']}, NA {v['n_na']}, negative {v['n_negative']}, "
        f"max|x-round(x)| {v['max_abs_dev_from_integer']} (>1e-8: {v['n_dev_gt_1e8']}), explicit zeros {v['n_explicit_zero']}",
        f"- per-cell UMI {c['per_cell_umi']}", f"- per-cell genes {c['per_cell_genes']}",
        f"- colSums vs nCount_RNA max|diff| {c.get('max_abs_diff_colSums_vs_nCount_RNA')}; nnz/col vs nFeature_RNA max|diff| {c.get('max_abs_diff_nnzcol_vs_nFeature_RNA')}",
        f"- genes: {json.dumps(a['genes'])}",
        "", "## metadata"]
    for k, m in a["meta_columns"].items():
        lines.append(f"- `{k}` {m['class']}, unique {m['n_unique']}, NA {m['n_na']}, e.g. {m['examples'][:4]}"
                     + (f", quantiles {m['quantiles']}" if "quantiles" in m else ""))
    lines += ["", f"column candidates: {json.dumps(a['column_candidates'])}", "",
              f"guide info: {json.dumps(a.get('guide_info'))}", "",
              "## control-like levels (all candidates; true NTC is not decided by the regex alone)",
              f"- {json.dumps(a['control_candidates'])}"]
    for k, d in (a.get("ntc_candidate_detail") or {}).items():
        lines.append(f"- `{k}`: {d['n_cells']} cells; UMI {d['per_cell_umi']}; guides {len(d.get('guides', {}))}; samples {d.get('samples')}")
    lines += [f"- manifest relation: {json.dumps(rel, default=str)}", "",
              "## VCC 300 target mapping (perturbation labels; nothing applied to model inputs)",
              f"- categories: {cat}",
              f"- exact+Ensembl-unique targets: {len(ok)}; with n_cells>=20: {int((ok.n_cells >= 20).sum())}; >=40: {int((ok.n_cells >= 40).sum())}",
              f"- R exact check: {json.dumps(a['vcc300_exact'])}"]
    for r in vmap[~vmap.category.isin(["exact_symbol", "unmapped"])].itertuples():
        lines.append(f"  - {r.vcc_target}: {r.category} -> {r.matched_label} ({r.n_cells} cells) {r.note}")
    lines += ["", "## measured features -> official 18,533 axis", f"- {json.dumps(fmap)}", ""]
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["d1", "d2"], required=True)
    ap.add_argument("--log", required=True)
    ap.add_argument("--precheck", required=True)
    args = ap.parse_args()
    st = STAGES[args.stage]
    raw = Path(args.log).read_text(errors="replace")
    log = parse_log(raw)
    tmp_json = EXP / (st["json"] + ".tmp")
    checks = {
        "rscript_exit_0_not_signalled": log["wrapper_exit"] == 0 and log["signalled"] is None,
        "oom_0": log["events"].get("oom", -1) == 0,
        "oom_kill_0": log["events"].get("oom_kill", -1) == 0,
        "swap_peak_0": log["swap_peak"] == 0,
        "cap_is_20G_noswap": log["memory_max"] == str(20 * GIB) and log["swap_max"] == "0",
        "sentinel_in_log": st["sentinel"] in raw,
        "maxrss_le_18GiB": log["maxrss_kb"] is not None and log["maxrss_kb"] <= 18 * 1024 ** 2,
    }
    audit = None
    try:
        audit = json.loads(tmp_json.read_text())
        checks["json_parse"] = True
    except Exception:
        checks["json_parse"] = False
    if audit is not None:
        checks["required_fields"] = all(k in audit for k in st["required"])
        checks["json_sentinel"] = audit.get("completion_sentinel") == st["sentinel"]
        if args.stage == "d1":
            checks["counts_layer_found"] = bool(audit.get("counts_layer_found"))
            checks["counts_sparse"] = bool(audit.get("counts_is_sparse"))
        else:
            c = audit["counts"]
            checks["counts_sparse"] = bool(c["is_sparse"])
            checks["sparse_structure_ok"] = all(c["structure"][k] for k in
                                                ("p_length_ok", "p_first_zero", "p_last_eq_nnz", "p_nondecreasing", "i_in_range"))
            checks["no_nan_inf_na"] = c["values"]["n_nan"] == 0 and c["values"]["n_inf"] == 0 and c["values"]["n_na"] == 0
            checks["non_negative"] = bool(c["values"]["non_negative"])
            checks["integer_like_1e-8"] = bool(c["values"]["integer_like"])
    passed = all(checks.values())
    verdict = ("PASS-" + mem_class(log["maxrss_kb"])) if passed else "FAIL"
    pre = Path(args.precheck).read_text()
    if passed:
        if args.stage == "d1":
            md = d1_md(audit, log, verdict)
        else:
            ens = build_sym2ens()
            labels = pd.read_csv(EXP / "vip_filtered_perturbation_labels.tsv.tmp", sep="\t", keep_default_na=False)
            ntc = set((audit.get("ntc_candidate_detail") or {}).keys())
            vmap = map_vcc(labels, ntc, ens)
            feats = (EXP / "vip_filtered_features.txt.tmp").read_text().split("\n")
            fmap = map_features([f for f in feats if f], ens)
            rel = manifest_relation(audit)
            audit["python_postprocess"] = dict(vcc300_mapping_counts=vmap["category"].value_counts().to_dict(),
                                               feature_axis_mapping=fmap, ntc_manifest_relation=rel)
            vmap.to_csv(EXP / "vip_filtered_vcc_target_mapping.csv.tmp", index=False)
            md = d2_md(audit, log, verdict, vmap, fmap, rel)
            tmp_json.write_text(json.dumps(audit, indent=1, default=str))
        (EXP / (st["md"] + ".tmp")).write_text(md)
        names = [st["json"], st["md"]] + st["side"] + (["vip_filtered_vcc_target_mapping.csv"] if args.stage == "d2" else [])
        for nm in names:
            t = EXP / (nm + ".tmp")
            if t.exists():
                os.replace(t, EXP / nm)
        checks["atomic_rename"] = all((EXP / nm).exists() for nm in [st["json"], st["md"]])
        verdict = verdict if checks["atomic_rename"] else "FAIL"
    (EXP / st["mem"]).write_text(mem_lines(args.stage, log, verdict, checks, pre, raw))
    print(json.dumps(dict(stage=args.stage, verdict=verdict, maxrss_gib=None if log["maxrss_kb"] is None else round(log["maxrss_kb"] / 1024 ** 2, 3),
                          memory_peak_gib=None if log["memory_peak"] is None else round(log["memory_peak"] / GIB, 3),
                          swap_peak=log["swap_peak"], events=log["events"], checks=checks), indent=1))
    sys.exit(0 if verdict.startswith("PASS") else 1)


if __name__ == "__main__":
    main()
