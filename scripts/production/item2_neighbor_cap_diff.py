"""Item 2a D-level validation of the neighbor policy change (no D rebuild, no render).

Inputs are the frozen, locked toki315 D files (baselines/toki315/baseline_artifacts.lock.json, verified first):
CPM promoter D (`..._pc100000_prom.npy`, A/B/C), CPM render D of A (`_prom_nb50`), PB promoter D and PB render D.
Pair tables are recomputed from each context's own target list with the production pairs code.

  legacy_toki315_v0    must reproduce every frozen CPM / PB render D byte for byte (sanity of this harness)
  uniform_cis_cap_v1   E1  A: new CPM render D == frozen capped A, byte for byte, 0 changed entries
                       E2  B/C: every changed coordinate is a gated 2-50 kb pair; none outside them, none at a
                           promoter (<= 2 kb) pair, none at a non-neighbor entry; each new value equals the
                           existing cap rule min(D, cap) (computed independently here); no NaN / Inf; no
                           renormalization; PB render D, source coverage, seed map, target list and gene axis
                           unchanged
The cache section checks that no artifact written under another policy / key is reusable under uniform.

Outputs: reports/item2_neighbor_cap_diff.{md,json}, reports/item2_neighbor_cap_entries.tsv.
Exit 0 = all checks PASS. Needs ~14 GiB (Orion arrays for the sign gates).

Usage: python scripts/production/item2_neighbor_cap_diff.py
"""
from __future__ import annotations

import gc
import hashlib
import io
import json
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "production"))

LOCK = ROOT / "baselines" / "toki315" / "baseline_artifacts.lock.json"
OUT = ROOT / "reports"


def npy_sha(D: np.ndarray) -> str:
    """sha256 of the .npy file np.save would write (same bytes as the frozen files)."""
    b = io.BytesIO()
    np.save(b, D)
    return hashlib.sha256(b.getvalue()).hexdigest()


def csv_sha(df: pd.DataFrame) -> str:
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "x.csv"
        df.to_csv(p, index=False)
        return hashlib.sha256(p.read_bytes()).hexdigest()


def csv_roundtrip(df: pd.DataFrame) -> pd.DataFrame:
    """The table as the pipeline stores and re-reads it (pairs stage writes CSV; prom / nb50 read the CSV)."""
    b = io.StringIO()
    df.to_csv(b, index=False)
    b.seek(0)
    return pd.read_csv(b)


def frame_diff(a: pd.DataFrame, b: pd.DataFrame, cols: list[str]) -> dict:
    """Per-column comparison: identical, or the kind / size of the difference."""
    if len(a) != len(b):
        return {"_rows": f"{len(a)} vs {len(b)}"}
    out = {}
    for c in cols:
        x, y = a[c].reset_index(drop=True), b[c].reset_index(drop=True)
        if x.equals(y):
            continue
        if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y):
            both_nan = x.isna() & y.isna()
            d = (x.astype(float) - y.astype(float)).abs()[~both_nan]
            out[c] = dict(dtype=f"{x.dtype} vs {y.dtype}", n_differ=int((d > 0).sum()), max_abs=float(d.max()))
        else:
            out[c] = dict(dtype=f"{x.dtype} vs {y.dtype}", n_differ=int((x.astype(str) != y.astype(str)).sum()))
    return out


def seed_table(spec) -> str:
    from vcc2026.production.seeds import SeedRecorder, make_policy
    rec = SeedRecorder()
    pol = make_policy(spec, rec)
    for cs in spec.contexts:
        for t in cs.targets:
            pol.render_cell_seed(cs.context_id, t)
            pol.ipf_seed(cs.context_id, t)
            pol.collapse_rng(cs.context_id, t)
    return hashlib.sha256(json.dumps(rec.table(), sort_keys=True).encode()).hexdigest()


def main() -> int:
    import anndata as ad
    from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis
    from vcc2026.production import neighbors as nb
    from vcc2026.production.adapters import validation_abc_spec
    from vcc2026.production.cache import ArtifactStore, source_registry_sha
    from vcc2026.production.neighbor_policy import LEGACY, UNIFORM, cpm_cap_applies
    from vcc2026.production.preflight import run_preflight
    from vcc2026.production.spec import sha256_file

    lock = json.loads(LOCK.read_text())
    res = dict(lock_sha256=sha256_file(LOCK), policies=[LEGACY, UNIFORM])
    # 0 locked inputs
    leg, uni = validation_abc_spec(ROOT), validation_abc_spec(ROOT, neighbor_policy=UNIFORM)
    ctxs = uni.context_ids
    F = {}
    for c in ctxs:
        cpm_prom = lock["downstream_pb_inputs"]["cpm_prom"][c]
        cpm_prom = lock["frozen_cpm_render_D"][c] if "same_file_as" in cpm_prom else cpm_prom
        F[c] = dict(cpm_prom=cpm_prom, cpm_render=lock["frozen_cpm_render_D"][c], pb_prom=lock["downstream_pb_inputs"]["pb_prom"][c],
                    pb_render=lock["frozen_pb_render_D"][c],
                    cpm_nb50_unused=lock["not_used_by_toki315_render"]["cpm_prom_nb50_B_C"].get(c))
    bad = [f"{c}/{k}" for c, d in F.items() for k, f in d.items() if f and sha256_file(Path(f["path"])) != f["sha256"]]
    res["locked_inputs_verified"] = not bad
    if bad:
        res["verdict"] = f"FAIL (locked inputs changed: {bad})"
        (OUT / "item2_neighbor_cap_diff.json").write_text(json.dumps(res, indent=1))
        print(res["verdict"])
        return 1
    # 1 specs: identical except the neighbor policy
    same = dict(contexts=leg.context_ids == uni.context_ids,
                targets=all(list(a.targets) == list(b.targets) for a, b in zip(leg.contexts, uni.contexts)),
                target_list_sha256=[a.target_list_sha256 for a in leg.contexts] == [b.target_list_sha256 for b in uni.contexts],
                gene_axis_sha256=leg.gene_axis["sha256"] == uni.gene_axis["sha256"],
                controls=[a.control_sha256 for a in leg.contexts] == [b.control_sha256 for b in uni.contexts],
                output_cells=all(a.output_cells == b.output_cells for a, b in zip(leg.contexts, uni.contexts)),
                neighbor_measured_control=[a.neighbor_measured_control for a in leg.contexts] ==
                [b.neighbor_measured_control for b in uni.contexts])
    pdiff = sorted(k for k in set(leg.profile) | set(uni.profile) if leg.profile.get(k) != uni.profile.get(k))
    res["specs"] = dict(legacy_spec_sha256=leg.spec_sha256, uniform_spec_sha256=uni.spec_sha256, identical=same,
                        profile_keys_differing=pdiff, legacy_profile=leg.profile, uniform_profile=uni.profile,
                        target_list_sha256={c.context_id: c.target_list_sha256 for c in uni.contexts},
                        gene_axis_sha256=uni.gene_axis["sha256"],
                        cpm_cap_applies={p: {c: cpm_cap_applies(s, c) for c in ctxs} for p, s in ((LEGACY, leg), (UNIFORM, uni))})
    # 2 pair tables from each context's own target list (production pairs code)
    genes = uni.genes
    s2e = load_symbol_to_ensembl_reference()
    axis_pos = {g: i for i, g in enumerate(resolve_active_axis().ensembl_ids)}
    gtf_all, gtf_pc = nb.parse_gtf_all_genes(), nb.parse_gtf_protein_coding()
    arrs = nb.load_orion_arrays()
    from validation_compat import MAIN
    base_g50 = pd.read_csv(MAIN / "reports" / "neighbour_pairs_2_50kb_gated.csv")
    base_prom = pd.read_csv(MAIN / "reports" / "promoter_neighbour_pairs.csv")
    pcols = ["target", "target_ens", "neighbour", "neighbour_ens", "gene_idx", "chrom", "target_tss", "neighbour_tss",
             "target_strand", "neighbour_strand", "dist", "override_lfc", "orion_hct_raw", "orion_hek_raw", "orion_gate_pass"]
    tables, pairs_rep = {}, {}
    for cs in uni.contexts:
        mc = ROOT / (cs.neighbor_measured_control or cs.control_file)
        measured = nb.measured_by_control(ad.read_h5ad(mc).X, genes)
        prom = nb.promoter_gate(nb.promoter_pairs(cs.targets, genes, s2e, gtf_all), arrs, axis_pos)
        p50 = nb.pairs_2_50kb(cs.targets, s2e, gtf_pc, measured)
        g50 = nb.gate_2_50kb(p50, genes, s2e, arrs, axis_pos)
        # diagnostic: the same tables with the context's OWN control for the "measured" flag (final adapters do this)
        own = nb.measured_by_control(ad.read_h5ad(ROOT / cs.control_file).X, genes)
        g50_own = nb.gate_2_50kb(nb.pairs_2_50kb(cs.targets, s2e, gtf_pc, own), genes, s2e, arrs, axis_pos)
        key = lambda d: sorted(zip(d.target, d.gene_idx, d.band, d.gate))  # noqa: E731
        tables[cs.context_id] = dict(prom=prom, p50=p50, g50=g50)
        pairs_rep[cs.context_id] = dict(
            measured_control=str(cs.neighbor_measured_control or cs.control_file),
            promoter_n=len(prom), promoter_gate_pass=int(prom.orion_gate_pass.sum()),
            promoter_equal_toki315=bool(csv_roundtrip(prom)[pcols].reset_index(drop=True)
                                        .equals(base_prom[pcols].reset_index(drop=True))),
            promoter_diff_in_memory_vs_toki315=frame_diff(prom, base_prom, pcols),
            promoter_diff_csv_roundtrip_vs_toki315=frame_diff(csv_roundtrip(prom), base_prom, pcols),
            candidates_2_50kb=len(p50), on_gene_axis=len(g50), gated=int(g50.gate.sum()),
            gated_toki315_table=int(base_g50.gate.sum()),
            gated_table_sha256=csv_sha(g50), gated_table_sha_equal_toki315=csv_sha(g50) == sha256_file(MAIN / "reports" / "neighbour_pairs_2_50kb_gated.csv"),
            own_control_gated_pairs_identical=key(g50_own) == key(g50),
            own_control_measured_flag_differs=int((g50_own.neighbour_measured.to_numpy() != g50.neighbour_measured.to_numpy()).sum())
            if len(g50_own) == len(g50) else "length differs")
    del arrs
    gc.collect()
    res["pairs"] = pairs_rep

    # 3 D-level: legacy reproduction, E1 (A), E2 (B/C), PB
    entries, per_ctx = [], {}
    for cs in uni.contexts:
        c = cs.context_id
        rows = list(cs.targets)
        tpos = {t: i for i, t in enumerate(rows)}
        prom, p50, g50 = tables[c]["prom"], tables[c]["p50"], tables[c]["g50"]
        old = np.load(F[c]["cpm_prom"]["path"])
        frozen_render = np.load(F[c]["cpm_render"]["path"])
        # legacy policy reproduces the frozen render D
        leg_new = nb.apply_cap(old, rows, g50)[0] if cpm_cap_applies(leg, c) else old
        uni_new, n_uni = nb.apply_cap(old, rows, g50) if cpm_cap_applies(uni, c) else (old, 0)
        # independent expectation: min(D, cap) at every gated coordinate (min over duplicates), everything else as is
        expect = old.copy()
        gated_coords, cap_at = set(), {}
        for r in g50[g50.gate.astype(bool)].itertuples(index=False):
            if r.target in tpos:
                ij = (tpos[r.target], int(r.gene_idx))
                gated_coords.add(ij)
                cap_at[ij] = min(cap_at.get(ij, np.inf), nb.CAP[r.band])
        for (i, j), cap in cap_at.items():
            expect[i, j] = min(expect[i, j], cap)
        cand_coords = {(tpos[t], int(g)) for t, g in zip(g50.target, g50.gene_idx) if t in tpos}
        prom_coords = {(tpos[t], int(g)) for t, g in zip(prom.target, prom.gene_idx) if t in tpos}
        diff = uni_new != old
        changed = {(int(i), int(j)) for i, j in zip(*np.nonzero(diff))}
        # PB render D under the uniform policy (pb side was capped in every context before as well)
        pb_new = nb.pb_final(np.load(F[c]["pb_prom"]["path"]), old, rows, g50)[0]
        e_old, e_new = float((old ** 2).sum()), float((uni_new ** 2).sum())
        unused = F[c]["cpm_nb50_unused"]
        d = dict(
            cpm_cap_applies=dict(legacy=cpm_cap_applies(leg, c), uniform=cpm_cap_applies(uni, c)),
            legacy_cpm_render_sha_equal_frozen=npy_sha(leg_new) == F[c]["cpm_render"]["sha256"],
            frozen_cpm_render_sha256=F[c]["cpm_render"]["sha256"], cpm_prom_sha256=F[c]["cpm_prom"]["sha256"],
            uniform_cpm_render_sha256=npy_sha(uni_new),
            uniform_vs_frozen_render_changed_entries=int((uni_new != frozen_render).sum()),
            uniform_vs_prom_changed_entries=len(changed), apply_cap_count=n_uni,
            changed_targets=len({i for i, _ in changed}), changed_genes=len({j for _, j in changed}),
            changed_pairs=len(changed),
            gated_coords=len(gated_coords), candidate_coords_on_axis=len(cand_coords), promoter_coords=len(prom_coords),
            gated_promoter_overlap=len(gated_coords & prom_coords),
            changed_outside_gated=len(changed - gated_coords), changed_at_promoter=len(changed & prom_coords),
            changed_at_non_neighbor=len(changed - cand_coords - prom_coords),
            new_equals_independent_min_cap=bool(np.array_equal(uni_new, expect)),
            nan=int(np.isnan(uni_new).sum()), inf=int(np.isinf(uni_new).sum()),
            unchanged_entries_bit_identical=bool(np.array_equal(uni_new[~diff], old[~diff])),
            rows_without_change_norm_equal=bool(np.array_equal(
                np.linalg.norm(uni_new[sorted(set(range(len(rows))) - {i for i, _ in changed})], axis=1),
                np.linalg.norm(old[sorted(set(range(len(rows))) - {i for i, _ in changed})], axis=1))),
            rel_frobenius_diff=float(np.linalg.norm(uni_new - old) / np.linalg.norm(old)),
            rel_frobenius_diff_vs_frozen_render=float(np.linalg.norm(uni_new - frozen_render) / np.linalg.norm(frozen_render)),
            energy_before=e_old, energy_after=e_new, energy_rel_change=(e_new - e_old) / e_old,
            pb_render_sha_before=F[c]["pb_render"]["sha256"], pb_render_sha_after=npy_sha(pb_new),
            pb_render_unchanged=npy_sha(pb_new) == F[c]["pb_render"]["sha256"],
            uniform_equals_unused_2026_10_05_capped_file=(npy_sha(uni_new) == unused["sha256"]) if unused else None)
        per_ctx[c] = d
        # entry table: every 2-50 kb candidate pair (on or off the gene axis) and every promoter pair
        g_by_idx = {k: (int(gi), bool(gt)) for k, gi, gt in zip(g50.index, g50.gene_idx, g50.gate)}  # gate_2_50kb keeps p50's index
        for k, r in zip(p50.index, p50.itertuples(index=False)):
            j, gate = g_by_idx.get(k, (None, False))
            on = j is not None
            i = tpos.get(r.target)
            b = float(old[i, j]) if (on and i is not None) else None
            a = float(uni_new[i, j]) if b is not None else None
            capv = nb.CAP[r.band]
            entries.append(dict(context=c, target=r.target, neighbor_gene=r.neighbour, pair_type="2-50kb",
                                distance=int(r.dist), bin=r.band, candidate=True, on_gene_axis=on,
                                gate_pass=gate, gene_idx=j, value_before=b, value_after=a, cap_value=capv,
                                changed=(a != b) if b is not None else False,
                                expected_after=(min(b, cap_at.get((i, j), np.inf)) if b is not None else None)))
        for r in prom.itertuples(index=False):
            i, j = tpos.get(r.target), int(r.gene_idx)
            b, a = float(old[i, j]), float(uni_new[i, j])
            entries.append(dict(context=c, target=r.target, neighbor_gene=r.neighbour, pair_type="promoter<=2kb",
                                distance=int(r.dist), bin="<=1kb" if r.dist <= nb.PROMOTER_NEAR_BP else "1-2kb",
                                candidate=False, on_gene_axis=True, gate_pass=bool(r.orion_gate_pass), gene_idx=j,
                                value_before=b, value_after=a, cap_value=None, changed=a != b, expected_after=b))
        for (i, j) in sorted(changed - cand_coords - prom_coords):
            entries.append(dict(context=c, target=rows[i], neighbor_gene=genes[j], pair_type="UNEXPECTED_non_neighbor",
                                distance=None, bin=None, candidate=False, on_gene_axis=True, gate_pass=False, gene_idx=j,
                                value_before=float(old[i, j]), value_after=float(uni_new[i, j]), cap_value=None,
                                changed=True, expected_after=float(old[i, j])))
    ent = pd.DataFrame(entries)
    ent["after_equals_expected"] = [(a == e) if a is not None and e is not None and not pd.isna(a) else None
                                    for a, e in zip(ent.value_after, ent.expected_after)]
    ent.to_csv(OUT / "item2_neighbor_cap_entries.tsv", sep="\t", index=False)
    res["per_context"] = per_ctx
    res["entries"] = dict(rows=len(ent), changed=int(ent.changed.sum()),
                          by_context_type={f"{c}/{t}": dict(rows=int(len(g)), changed=int(g.changed.sum()), gated=int(g.gate_pass.sum()))
                                           for (c, t), g in ent.groupby(["context", "pair_type"])},
                          sha256=sha256_file(OUT / "item2_neighbor_cap_entries.tsv"))

    # 4 coverage / seed map / target list / gene axis unchanged (preflight of both specs)
    cfg = yaml.safe_load((ROOT / "configs" / "production.yaml").read_text())
    reg_sha, reg = source_registry_sha(ROOT)
    pf = {}
    with tempfile.TemporaryDirectory() as td:
        for name, s in ((LEGACY, leg), (UNIFORM, uni)):
            od = Path(td) / name
            r = run_preflight(ROOT, s, cfg, od, registry_hashes=reg)
            pf[name] = dict(verdict=r["verdict"], heavy_build_ready=r["heavy_build_ready"], blockers=r["blockers"],
                            problems=r["problems"], coverage_sha256=sha256_file(od / "final_source_coverage.tsv"),
                            context_targets_sha256=sha256_file(od / "final_context_targets.tsv"),
                            neighbor_pairs_sha256=sha256_file(od / "final_neighbor_pairs.tsv"), cache=r["cache"])
    res["preflight"] = pf
    res["invariants"] = dict(
        source_coverage_unchanged=pf[LEGACY]["coverage_sha256"] == pf[UNIFORM]["coverage_sha256"],
        context_targets_unchanged=pf[LEGACY]["context_targets_sha256"] == pf[UNIFORM]["context_targets_sha256"],
        seed_map_legacy=seed_table(leg), seed_map_uniform=seed_table(uni),
        target_list_unchanged=same["target_list_sha256"], gene_axis_unchanged=same["gene_axis_sha256"])
    res["invariants"]["seed_map_unchanged"] = res["invariants"]["seed_map_legacy"] == res["invariants"]["seed_map_uniform"]

    # 5 cache: the pipeline's own plan keys under both policies, checked against the existing store (read only)
    import run_pipeline as rp
    store = ArtifactStore(ROOT)
    plans, crow = {}, []
    with tempfile.TemporaryDirectory() as td:
        for name, s in ((LEGACY, leg), (UNIFORM, uni)):
            sp_ = Path(td) / f"{name}.json"
            s.save(sp_)
            plans[name] = rp.Runner(ROOT, sp_, ROOT / "configs" / "production.yaml", f"_item2_plan_{name}").plan
    for c in ctxs:
        for node, (st, comp, key) in plans[UNIFORM][c].items():
            lkey = plans[LEGACY][c][node][2]
            chk = store.check(st, comp)
            crow.append(dict(context=c, node=node, uniform_key=key, legacy_key=lkey, key_differs_from_legacy=key != lkey,
                             status_under_uniform=chk["status"], legacy_status=store.check(st, plans[LEGACY][c][node][1])["status"],
                             mismatching_components_of_existing=sorted({m for o in chk.get("other_artifacts", [])
                                                                        for m in o["component_mismatch"]})))
    res["cache"] = dict(rows=crow, reusable_under_uniform=sum(r["status_under_uniform"] == "reusable" for r in crow),
                        all_keys_differ_from_legacy=all(r["key_differs_from_legacy"] for r in crow),
                        note="read-only lookups; nothing is written or relabelled")

    checks = dict(locked_inputs_verified=res["locked_inputs_verified"],
                  specs_identical_except_policy=all(same.values()) and set(pdiff) <= {"neighbor_policy", "legacy_cpm_cap_contexts"},
                  uniform_cap_all_contexts=all(res["specs"]["cpm_cap_applies"][UNIFORM].values()),
                  pairs_promoter_equal_toki315=all(p["promoter_equal_toki315"] for p in pairs_rep.values()),
                  pairs_gated_table_equal_toki315=all(p["gated_table_sha_equal_toki315"] for p in pairs_rep.values()),
                  gated_count_equals_toki315_table=all(p["gated"] == p["gated_toki315_table"] for p in pairs_rep.values()),
                  legacy_reproduces_frozen_cpm_render=all(d["legacy_cpm_render_sha_equal_frozen"] for d in per_ctx.values()),
                  pb_render_unchanged=all(d["pb_render_unchanged"] for d in per_ctx.values()),
                  no_nan_inf=all(d["nan"] == 0 and d["inf"] == 0 for d in per_ctx.values()),
                  source_coverage_unchanged=res["invariants"]["source_coverage_unchanged"],
                  seed_map_unchanged=res["invariants"]["seed_map_unchanged"],
                  target_list_unchanged=bool(same["target_list_sha256"]), gene_axis_unchanged=bool(same["gene_axis_sha256"]),
                  preflight_pass_both=all(p["verdict"] == "PASS" for p in pf.values()),
                  no_cache_reusable_across_policy=res["cache"]["reusable_under_uniform"] == 0 and res["cache"]["all_keys_differ_from_legacy"])
    for c, d in per_ctx.items():
        if res["specs"]["cpm_cap_applies"][LEGACY][c]:     # E1: contexts capped before must not move at all
            checks[f"E1_{c}_bytewise_equal_frozen"] = d["uniform_cpm_render_sha256"] == d["frozen_cpm_render_sha256"] \
                and d["uniform_vs_frozen_render_changed_entries"] == 0
        else:                                              # E2: contexts newly capped
            checks[f"E2_{c}_changes_only_gated"] = d["changed_outside_gated"] == 0 and d["changed_at_non_neighbor"] == 0
            checks[f"E2_{c}_no_promoter_change"] = d["changed_at_promoter"] == 0
            checks[f"E2_{c}_values_equal_cap_rule"] = d["new_equals_independent_min_cap"]
            checks[f"E2_{c}_no_renormalization"] = d["unchanged_entries_bit_identical"] and d["rows_without_change_norm_equal"]
    res["checks"] = checks
    res["verdict"] = "PASS" if all(checks.values()) else "FAIL"
    (OUT / "item2_neighbor_cap_diff.json").write_text(json.dumps(res, indent=1, default=str))
    write_md(res)
    print(f"verdict {res['verdict']}", flush=True)
    for k, v in checks.items():
        print(f"  {'ok  ' if v else 'FAIL'} {k}", flush=True)
    return 0 if res["verdict"] == "PASS" else 1


def write_md(res: dict) -> None:
    pc, pr = res["per_context"], res["pairs"]
    L = ["# Item 2a: neighbor policy uniform_cis_cap_v1 vs legacy_toki315_v0 (D-level, frozen inputs)", "",
         f"verdict: **{res['verdict']}**", "",
         f"Specs: legacy `{res['specs']['legacy_spec_sha256']}`, uniform `{res['specs']['uniform_spec_sha256']}`; "
         f"profile keys that differ: {res['specs']['profile_keys_differing']}; all other spec fields identical: "
         f"{all(res['specs']['identical'].values())}. Lock `{res['lock_sha256']}` (inputs verified: {res['locked_inputs_verified']}).", "",
         f"CPM-side cap applies: legacy {res['specs']['cpm_cap_applies']['legacy_toki315_v0']}, "
         f"uniform {res['specs']['cpm_cap_applies']['uniform_cis_cap_v1']}.", "",
         "## Pair tables (recomputed from each context's target list)", "",
         "| context | promoter pairs | promoter gate pass | = toki315 | 2-50 kb candidates | on axis | gated | gated in toki315 table | table = toki315 | own-control gate set identical |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for c, p in pr.items():
        L.append(f"| {c} | {p['promoter_n']} | {p['promoter_gate_pass']} | {p['promoter_equal_toki315']} | {p['candidates_2_50kb']} | "
                 f"{p['on_gene_axis']} | {p['gated']} | {p['gated_toki315_table']} | {p['gated_table_sha_equal_toki315']} | "
                 f"{p['own_control_gated_pairs_identical']} |")
    L += ["", "## CPM render D per context", "",
          "| context | cap legacy / uniform | legacy = frozen | uniform vs frozen render (entries) | changed vs promoter D | targets | genes | gated coords | outside gated | at promoter | non-neighbor | = min(D, cap) | rel. Frobenius | energy before | energy after | PB unchanged |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for c, d in pc.items():
        L.append(f"| {c} | {d['cpm_cap_applies']['legacy']} / {d['cpm_cap_applies']['uniform']} | {d['legacy_cpm_render_sha_equal_frozen']} | "
                 f"{d['uniform_vs_frozen_render_changed_entries']} | {d['uniform_vs_prom_changed_entries']} | {d['changed_targets']} | "
                 f"{d['changed_genes']} | {d['gated_coords']} | {d['changed_outside_gated']} | {d['changed_at_promoter']} | "
                 f"{d['changed_at_non_neighbor']} | {d['new_equals_independent_min_cap']} | {d['rel_frobenius_diff']:.3e} | "
                 f"{d['energy_before']:.4f} | {d['energy_after']:.4f} | {d['pb_render_unchanged']} |")
    L += ["", "Relative Frobenius difference and energy are measured against the uncapped CPM promoter D (the frozen "
          "toki315 render D for B and C). For A the uniform D equals the frozen capped render D.", "",
          "Hashes:", ""]
    for c, d in pc.items():
        L.append(f"- {c}: uniform CPM render D `{d['uniform_cpm_render_sha256']}`; frozen render D `{d['frozen_cpm_render_sha256']}`; "
                 f"PB render D before `{d['pb_render_sha_before']}` after `{d['pb_render_sha_after']}`; equals the unused "
                 f"2026-10-05 capped file: {d['uniform_equals_unused_2026_10_05_capped_file']}")
    inv = res["invariants"]
    L += ["", "## Invariants", "",
          f"- source coverage unchanged: {inv['source_coverage_unchanged']}; context-target table unchanged: {inv['context_targets_unchanged']}",
          f"- seed map unchanged: {inv['seed_map_unchanged']} (`{inv['seed_map_uniform']}`)",
          f"- target list unchanged: {inv['target_list_unchanged']}; gene axis unchanged: {inv['gene_axis_unchanged']}",
          f"- preflight: " + "; ".join(f"{k} {v['verdict']} (heavy_build_ready {v['heavy_build_ready']})" for k, v in res["preflight"].items()),
          "", "## Cache", "",
          f"- cache nodes reusable under uniform: {res['cache']['reusable_under_uniform']} of {len(res['cache']['rows'])}; "
          f"every key differs from the legacy key: {res['cache']['all_keys_differ_from_legacy']}", "",
          "## Entries", "",
          f"`reports/item2_neighbor_cap_entries.tsv`: {res['entries']['rows']} rows (every 2-50 kb candidate pair and every "
          f"promoter pair per context), {res['entries']['changed']} changed.", ""]
    for k, v in res["entries"]["by_context_type"].items():
        L.append(f"- {k}: {v['rows']} rows, gate pass {v['gated']}, changed {v['changed']}")
    L += ["", "## Checks", ""] + [f"- {'PASS' if v else 'FAIL'} {k}" for k, v in res["checks"].items()]
    (OUT / "item2_neighbor_cap_diff.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    sys.exit(main())
