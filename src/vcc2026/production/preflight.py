"""Final input preflight: everything that can be checked about a NormalizedSubmissionSpec before any heavy
build. Writes reports/final_input_preflight.{md,json}, final_normalized_spec.json, final_context_targets.tsv,
final_source_coverage.tsv, final_gene_mapping.tsv, final_neighbor_pairs.tsv, final_cache_compatibility.tsv
(into the chosen output directory).

Verdicts:
  FAIL                                  any hard input problem (structure, duplicates, empty lists, gene axis,
                                        control file missing / hash mismatch / gene order, context count)
  STOP_NONCANONICAL_OUTPUT_CELL_COUNT   inputs parse, but some output_cells != canonical: requires_model_review,
                                        rendering must not start
  PASS                                  inputs consistent
heavy_build_ready additionally needs: verdict PASS, no stale cache in use. A neighbor policy the adapter may
not select (vcc2026.production.neighbor_policy; e.g. legacy_toki315_v0 in a final spec) is a FAIL, and so is an
m that cannot be resolved for a full-panel render without a fallback (vcc2026.production.m_policy: FAIL
M_POLICY), so a heavy build never starts with an unresolved m.
The 2-50 kb / promoter Orion sign gates need ~13 GiB (Orion arrays) and run in the pairs stage, not here;
the preflight reports pair counts per context-target.
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from .cache import UNRESOLVED, ArtifactStore, config_sha, git_key, neighbor_table_sha, source_registry_sha, stage_code_sha
from .m_policy import MPolicyStop, resolve_mode
from .neighbor_policy import NeighborPolicyStop, check_spec, cpm_cap_applies
from .spec import NormalizedSubmissionSpec, noncanonical_cells, sha256_file, structural_problems

def _orion_targets():
    import pyarrow.parquet as pq
    root = Path(__file__).resolve().parents[3]
    t = pq.read_table(root / "data/processed/orion/pseudobulk.parquet",
                      columns=["cell_line", "context", "target_gene", "kd_quality"]).to_pandas()
    t = t[(t.context == "none") & (t.target_gene != "non-targeting") & t.kd_quality.isin(["pass", "fail"])]
    return {cl: set(g.target_gene) for cl, g in t.groupby("cell_line")}


def _gwps_targets():
    import pyarrow.parquet as pq
    root = Path(__file__).resolve().parents[3]
    return set(pq.read_table(root / "data/interim/replogle_k562_gwps_bulk_shrinkable.parquet",
                             columns=["target_gene"]).column(0).to_pylist())


NEIGHBOR_TABLE_STAGES = ("prom", "nb50", "render")


def neighbor_table_for(spec, cs, model_cfg, root, registry_sha, store=None) -> str:
    """Neighbor table SHA of this context's pairs artifact, or an UNRESOLVED marker when it is not built yet."""
    store = store or ArtifactStore(root)
    chk = store.check("pairs", stage_components(spec, cs, "pairs", model_cfg, root, registry_sha))
    if chk["status"] != "reusable":
        return f"{UNRESOLVED}:pairs-{chk['status']}"
    return neighbor_table_sha(chk["files"])


def stage_components(spec, cs, stage, model_cfg, root, registry_sha, upstream=None, neighbor_table=None) -> dict:
    sub = {"pairs": model_cfg.get("neighbors", {}), "dmat": model_cfg.get("dmat", {}),
           "prom": model_cfg.get("neighbors", {}), "nb50": model_cfg.get("neighbors", {}),
           "render": model_cfg.get("render", {})}[stage]
    extra = {}
    if stage in ("pairs",):
        extra["neighbor_measured_control"] = cs.neighbor_measured_control or cs.control_file
    if stage == "nb50":
        extra["cpm_cap_applies"] = cpm_cap_applies(spec, cs.context_id)
    if stage == "render":
        extra["m_initial"] = spec.profile.get("m_initial", {}).get(cs.context_id)
        extra["seed_policy"] = [spec.profile["seed_policy"], spec.profile["global_seed"]]
    return dict(stage=stage, spec_sha256=spec.spec_sha256, context_id=cs.context_id,
                target_list_sha256=cs.target_list_sha256, gene_axis_sha256=spec.gene_axis["sha256"],
                control_sha256=cs.control_sha256, source_registry_sha256=registry_sha,
                model_config_sha256=config_sha(dict(sub, **extra)),
                neighbor_policy_version=check_spec(spec),
                neighbor_table_sha256=(neighbor_table or f"{UNRESOLVED}:not-given") if stage in NEIGHBOR_TABLE_STAGES
                else "n/a",
                git_sha=git_key(root), stage_code_sha256=stage_code_sha(root, stage), upstream=list(upstream or []))


def run_preflight(root: Path, spec: NormalizedSubmissionSpec, model_cfg: dict, out_dir: Path,
                  registry_hashes: dict | None = None, check_controls: bool = True, store: ArtifactStore | None = None) -> dict:
    root, out_dir = Path(root), Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    pcfg = model_cfg.get("preflight", {})
    canonical = int(model_cfg["canonical_output_cells"])
    pool_k = int(model_cfg["render"].get("pool_k", 4))
    res = dict(spec_sha256=spec.spec_sha256, adapter=spec.adapter, profile=spec.profile, problems=[], warnings=[],
               blockers=[])
    P = res["problems"]
    # 1 structure / hashes / neighbor policy allowed for this adapter
    for p in structural_problems(spec):
        P.append(p)
    try:
        res["neighbor_policy"] = check_spec(spec)
        policy_ok = True
    except NeighborPolicyStop as e:
        res["neighbor_policy"] = spec.profile.get("neighbor_policy")
        P.append(dict(code="NEIGHBOR_POLICY", message=str(e)))
        policy_ok = False
    try:
        res["m_mode"] = resolve_mode(spec, model_cfg["render"], full_panel=True)
    except MPolicyStop as e:
        res["m_mode"] = None
        P.append(dict(code="M_POLICY", message=str(e)))
    exp_ctx = pcfg.get("expected_context_count")
    res["contexts"] = spec.context_ids
    if exp_ctx is not None and len(spec.contexts) != int(exp_ctx):
        P.append(dict(code="CONTEXT_COUNT", message=f"{len(spec.contexts)} contexts != expected {exp_ctx}"))
    exp_genes = pcfg.get("expected_gene_count")
    res["n_genes"] = spec.gene_axis["n_genes"]
    if exp_genes is not None and spec.gene_axis["n_genes"] != int(exp_genes):
        P.append(dict(code="GENE_COUNT", message=f"{spec.gene_axis['n_genes']} genes != expected {exp_genes}"))
    # 2 output cells
    nonc = noncanonical_cells(spec, canonical)
    res["output_cells"] = dict(canonical=canonical, noncanonical_count=len(nonc), noncanonical=nonc[:50],
                               per_context={c.context_id: dict(pd.Series(list(c.output_cells.values())).value_counts()
                                                              .sort_index().astype(int).to_dict())
                                            for c in spec.contexts})
    res["requires_model_review"] = bool(nonc)
    # 3 controls
    genes = spec.genes
    ctl = []
    for c in spec.contexts:
        path = root / c.control_file
        row = dict(context=c.context_id, control_file=c.control_file, exists=path.exists())
        if not path.exists():
            P.append(dict(code="CONTROL_MISSING", message=f"{c.context_id}: {c.control_file} missing", context=c.context_id))
        else:
            h = sha256_file(path)
            row["sha256_ok"] = h == c.control_sha256
            if h != c.control_sha256:
                P.append(dict(code="CONTROL_HASH_MISMATCH", message=f"{c.context_id}: control sha256 differs from spec",
                              context=c.context_id))
            if check_controls:
                import anndata as ad
                a = ad.read_h5ad(path, backed="r")
                row["n_control_cells"] = int(a.n_obs)
                row["var_matches_gene_axis"] = list(map(str, a.var_names)) == genes
                a.file.close()
                if not row["var_matches_gene_axis"]:
                    P.append(dict(code="CONTROL_GENE_ORDER", message=f"{c.context_id}: control var_names != gene axis",
                                  context=c.context_id))
                cells_c = set(c.output_cells.values())
                need = pool_k * max(cells_c) if cells_c else 0
                if row["n_control_cells"] < need:
                    msg = (f"{c.context_id}: {row['n_control_cells']} control cells < {need} needed by the renderer "
                           f"(pool_k x max output cells)")
                    if cells_c <= {canonical}:
                        P.append(dict(code="CONTROL_TOO_SMALL", message=msg, context=c.context_id))
                    else:   # rendering is blocked by the non-canonical count anyway; reported for the model review
                        res["warnings"].append(msg + " -- relevant only if the non-canonical count is ever approved")
                if row["n_control_cells"] < canonical:
                    P.append(dict(code="CONTROL_TOO_SMALL_FOR_C_CTRL", message=f"{c.context_id}: < {canonical} control "
                                  "cells for the c_ctrl calibration", context=c.context_id))
        ctl.append(row)
    res["controls"] = ctl
    # 4 targets, mapping, coverage
    from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis
    s2e = load_symbol_to_ensembl_reference()
    axis = resolve_active_axis()
    axis_set = set(axis.ensembl_ids)
    gene_pos = {g: i for i, g in enumerate(genes)}
    orion = _orion_targets()
    gwps = _gwps_targets()
    rows, cov = [], []
    for c in spec.contexts:
        for k, t in enumerate(c.targets):
            e = s2e.get(t)
            status = "ok" if e and e in axis_set else ("no_unique_ensembl" if not e else "ensembl_off_axis")
            rows.append(dict(context=c.context_id, order=k, target=t, output_cells=c.output_cells.get(t),
                             ensembl=e or "", mapping_status=status, own_gene_on_axis=t in gene_pos))
            srcs = dict(K562_gwps=bool(e and e in gwps), HCT116=bool(e and e in orion.get("HCT116", set())),
                        HEK293T=bool(e and e in orion.get("HEK293T", set())))
            cov.append(dict(context=c.context_id, target=t, **srcs, n_sources=sum(srcs.values())))
    pd.DataFrame(rows).to_csv(out_dir / "final_context_targets.tsv", sep="\t", index=False)
    covdf = pd.DataFrame(cov)
    covdf.to_csv(out_dir / "final_source_coverage.tsv", sep="\t", index=False)
    res["mapping"] = pd.DataFrame(rows).groupby(["context", "mapping_status"]).size().unstack(fill_value=0).to_dict("index")
    res["source_coverage"] = {cid: dict(K562_gwps=int(g.K562_gwps.sum()), HCT116=int(g.HCT116.sum()),
                                        HEK293T=int(g.HEK293T.sum()), zero_sources=int((g.n_sources == 0).sum()),
                                        n=int(len(g))) for cid, g in covdf.groupby("context", sort=False)}
    gm = []
    for i, g in enumerate(genes):
        e = s2e.get(g)
        gm.append(dict(index=i, gene=g, ensembl=e or "", on_active_axis=bool(e and e in axis_set)))
    gmdf = pd.DataFrame(gm)
    gmdf.to_csv(out_dir / "final_gene_mapping.tsv", sep="\t", index=False)
    res["gene_mapping"] = dict(n=len(gmdf), on_active_axis=int(gmdf.on_active_axis.sum()),
                               no_unique_ensembl=int((gmdf.ensembl == "").sum()))
    # 5 neighbor pairs (counts; Orion sign gates are computed in the pairs stage)
    from .neighbors import parse_gtf_all_genes, parse_gtf_protein_coding, pairs_2_50kb, promoter_pairs
    gtf_all, gtf_pc = parse_gtf_all_genes(), parse_gtf_protein_coding()
    npairs = []
    for c in spec.contexts:
        pp = promoter_pairs(c.targets, genes, s2e, gtf_all)
        p50 = pairs_2_50kb(c.targets, s2e, gtf_pc, {})
        for t in c.targets:
            npairs.append(dict(context=c.context_id, target=t,
                               promoter_le2kb=int((pp.target == t).sum()) if len(pp) else 0,
                               pairs_2_10kb=int(((p50.target == t) & (p50.band == "2-10kb")).sum()) if len(p50) else 0,
                               pairs_10_50kb=int(((p50.target == t) & (p50.band == "10-50kb")).sum()) if len(p50) else 0))
    npdf = pd.DataFrame(npairs)
    npdf.to_csv(out_dir / "final_neighbor_pairs.tsv", sep="\t", index=False)
    res["neighbor_pairs"] = {cid: dict(promoter_le2kb=int(g.promoter_le2kb.sum()), pairs_2_10kb=int(g.pairs_2_10kb.sum()),
                                       pairs_10_50kb=int(g.pairs_10_50kb.sum()))
                             for cid, g in npdf.groupby("context", sort=False)}
    # 6 cache compatibility
    reg_sha, reg = source_registry_sha(root, registry_hashes)
    store = store or ArtifactStore(root)
    cache_rows = []
    for c in (spec.contexts if policy_ok else []):    # keys need an allowed neighbor policy
        ntab = neighbor_table_for(spec, c, model_cfg, root, reg_sha, store)
        for st in ("pairs", "dmat", "prom", "nb50", "render"):
            comp = stage_components(spec, c, st, model_cfg, root, reg_sha, neighbor_table=ntab)
            chk = store.check(st, comp)
            cache_rows.append(dict(context=c.context_id, stage=st, expected_key=chk["key"], status=chk["status"],
                                   mismatching_components=";".join(sorted(
                                       {m for o in chk.get("other_artifacts", []) for m in o["component_mismatch"]}
                                       | set(chk.get("component_mismatch", []))))))
    cdf = pd.DataFrame(cache_rows, columns=["context", "stage", "expected_key", "status", "mismatching_components"])
    cdf.to_csv(out_dir / "final_cache_compatibility.tsv", sep="\t", index=False)
    res["cache"] = cdf.groupby("status").size().to_dict() if policy_ok else {"not_checked": "neighbor policy FAIL"}
    res["source_registry_sha256"] = reg_sha
    # 7 estimates (linear scaling from the rehearsal)
    est = model_cfg["estimates"]
    nt = sum(len(c.targets) for c in spec.contexts)
    scale_t = nt / (est["basis_contexts"] * est["basis_targets_per_context"])
    secs = {k: round(v * scale_t) for k, v in est["seconds"].items()}
    free = shutil.disk_usage(root).free / 2**30
    res["estimates"] = dict(total_targets=nt, runtime_seconds=secs, runtime_hours_total=round(sum(secs.values()) / 3600, 2),
                            peak_ram_gib=est["peak_ram_gib"],
                            disk_gib=round(len(spec.contexts) * sum(est["disk_gib_per_context"].values()), 2),
                            free_disk_gib=round(free, 1), basis=est["basis"])
    if free < float(model_cfg.get("prep", {}).get("min_free_gb", 80)):
        P.append(dict(code="DISK", message=f"free disk {free:.0f} GiB < {model_cfg['prep']['min_free_gb']}"))
    # 8 model calibration compatibility
    calib = model_cfg.get("calibration", {})
    mc = dict(canonical_output_cells=canonical,
              gene_axis_matches_calibrated=spec.gene_axis["sha256"] == calib.get("gene_axis_sha256"),
              seed_policy=spec.profile.get("seed_policy"),
              neighbor_policy=spec.profile.get("neighbor_policy"),
              cpm_cap_applies={c.context_id: cpm_cap_applies(spec, c.context_id) for c in spec.contexts}
              if policy_ok else None,
              m_initial_given={c.context_id: c.context_id in spec.profile.get("m_initial", {}) for c in spec.contexts},
              m_mode=res["m_mode"], m_policy=model_cfg["render"].get("m_policy"))
    res["model_calibration"] = mc
    if not mc["gene_axis_matches_calibrated"]:
        res["warnings"].append("gene axis differs from the axis the model was calibrated on (review before render)")
    if nonc:
        res["blockers"].append("NONCANONICAL_OUTPUT_CELL_COUNT -> rendering blocked (requires_model_review)")
    if res["cache"].get("stale"):
        res["warnings"].append(f"{res['cache']['stale']} stale cache entries (will NOT be reused)")
    res["verdict"] = ("FAIL" if P else ("STOP_NONCANONICAL_OUTPUT_CELL_COUNT" if nonc else "PASS"))
    res["heavy_build_ready"] = res["verdict"] == "PASS" and not res["blockers"]
    spec.save(out_dir / "final_normalized_spec.json")
    (out_dir / "final_input_preflight.json").write_text(json.dumps(res, indent=1, default=str))
    (out_dir / "final_input_preflight.md").write_text(_md(res))
    return res


def _md(r: dict) -> str:
    L = ["# Final input preflight", "", f"verdict: **{r['verdict']}**  ·  heavy_build_ready: **{r['heavy_build_ready']}**  ·  "
         f"requires_model_review: {r['requires_model_review']}", "",
         f"- spec sha256 `{r['spec_sha256']}`; adapter {r['adapter'].get('name')}; contexts {r['contexts']}; genes {r['n_genes']}",
         f"- profile: {json.dumps(r['profile'])}", ""]
    if r["problems"]:
        L += ["## problems (FAIL)"] + [f"- {p['code']}: {p['message']}" for p in r["problems"]] + [""]
    if r["blockers"]:
        L += ["## blockers"] + [f"- {b}" for b in r["blockers"]] + [""]
    if r["warnings"]:
        L += ["## warnings"] + [f"- {w}" for w in r["warnings"]] + [""]
    L += ["## output cells", f"- canonical {r['output_cells']['canonical']}; non-canonical context-targets "
          f"{r['output_cells']['noncanonical_count']}; per context {json.dumps(r['output_cells']['per_context'])}", "",
          "## controls"] + [f"- {json.dumps(c)}" for c in r["controls"]] + ["",
          "## targets / mapping / source coverage", f"- mapping status per context: {json.dumps(r['mapping'])}",
          f"- source coverage per context: {json.dumps(r['source_coverage'])}",
          f"- gene axis mapping: {json.dumps(r['gene_mapping'])}", "",
          "## neighbor pairs (counts; Orion sign gates run in the pairs stage)",
          f"- {json.dumps(r['neighbor_pairs'])}", "", "## cache compatibility", f"- {json.dumps(r['cache'])} "
          "(final_cache_compatibility.tsv)", "", "## estimates", f"- {json.dumps(r['estimates'])}", "",
          "## model calibration compatibility", f"- {json.dumps(r['model_calibration'])}", ""]
    return "\n".join(L)
