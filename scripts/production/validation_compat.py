"""Lightweight validation compatibility check of the spec-driven pipeline against the frozen baseline
toki315_20261013 (user decision 2026-10-14: no D rebuild, no full render).

  1 spec        validation_abc_adapter spec vs the baseline record: contexts, target lists, gene axis, control
                hashes, cell counts
  2 pairs       pipeline `pairs` stage (per context, own target list) vs toki315's pair tables
                (reports/promoter_neighbour_pairs.csv, neighbour_pairs_2_50kb.csv, neighbour_pairs_2_50kb_gated.csv)
  3 dmat        toki315's builder outputs (raw CPM pc1e5 / pb pc3e5 D per context) are IMPORTED into the dmat
                cache (symlinked, sha256 recorded; not rebuilt)
  4 prom, nb50  pipeline stages on the imported D -> every D the renderer consumes must equal, byte for byte,
                the files toki315 rendered from (sha256 in its inputs_sha256.csv)
  5 render      first N targets of every context with the legacy_toki315_v0 seed policy and toki315's m, rows
                compared exactly with toki315's prediction
  6 seed map, output row layout (obs of the full spec vs toki315's prediction), source coverage
The full-panel final semantic hash is NOT computed here (requires the full render).

Usage: python scripts/production/validation_compat.py --root <worktree> [--first-n 5] [--run-id ID]
Output: reports/final_spec/validation_compat.{json,md}
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "production"))
MAIN = Path(subprocess.run(["git", "rev-parse", "--path-format=absolute", "--git-common-dir"], cwd=ROOT,
                           capture_output=True, text=True, check=True).stdout.strip()).parent
BASE_REC = Path("/home/user/vcc_exp/experiments/baselines/toki315_20261013")
BASE_PRED = MAIN / ("data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_"
                    "dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_mctx-b095-k200/prediction_v11_topline.h5ad")
CPM_RAW = "v11_D_final_{c}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000.npy"
PB_RAW = "v11_D_final_{c}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc300000_voteagree0.5.npy"
REC = dict(   # file names in the baseline's inputs_sha256.csv
    cpm_render={"A": "v11_D_final_A_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_nb50.npy",
                "B": "v11_D_final_B_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy",
                "C": "v11_D_final_C_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy"},
    pb_prom={c: f"v11_D_final_{c}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc300000_voteagree0.5_prom.npy" for c in "ABC"},
    pb_render={c: f"v11_D_pb_{c}_nb50.npy" for c in "ABC"})


def baseline_hashes() -> dict:
    out = {}
    with open(BASE_REC / "inputs_sha256.csv") as f:
        for r in csv.DictReader(f):
            out[Path(r["path"]).name] = r["sha256"]
    return out


def main() -> int:
    import anndata as ad
    import pandas as pd
    import yaml
    from vcc2026.production.adapters import validation_abc_spec
    from vcc2026.production.cache import ArtifactStore
    from vcc2026.production.seeds import LegacyToki315V0
    from vcc2026.production.spec import list_sha256, sha256_file
    import run_pipeline as rp

    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--first-n", type=int, default=5)
    ap.add_argument("--run-id", default="validation_compat")
    args = ap.parse_args()
    root = args.root.resolve()
    out_dir = root / "reports" / "final_spec"
    out_dir.mkdir(parents=True, exist_ok=True)
    cfg_path = root / "configs" / "production.yaml"
    res = {}
    bh = baseline_hashes()
    brec = json.loads((out_dir / "baseline_record.json").read_text())

    # 1 spec
    spec = validation_abc_spec(root)
    spec_path = out_dir / "validation_spec.json"
    spec.save(spec_path)
    man = json.loads((root / "data/external/vcc_2026_controls/manifest.json").read_text())
    pert = pd.read_csv(root / "data/external/vcc_2026_controls/pert_counts.csv")["target_gene"].tolist()
    genes = pd.read_csv(root / "data/external/vcc_2026_controls/gene_names.csv")["gene_name"].tolist()
    res["spec"] = dict(
        spec_sha256=spec.spec_sha256,
        contexts_equal=spec.context_ids == man["contexts"],
        target_lists_equal=all(c.targets == pert for c in spec.contexts),
        target_list_sha256=spec.contexts[0].target_list_sha256, baseline_target_list_sha256=list_sha256(pert),
        gene_axis_equal=spec.genes == genes,
        control_hashes_equal_baseline=all(c.control_sha256 == brec["validation_controls"][Path(c.control_file).name]["sha256"]
                                          for c in spec.contexts),
        output_cells_all_400=all(set(c.output_cells.values()) == {400} for c in spec.contexts))

    # 2-4 pipeline stages (dmat imported, not built)
    runner = rp.Runner(root, spec_path, cfg_path, args.run_id, render_first_n=args.first_n, fixed_m=True)
    store = ArtifactStore(root)
    imported = {}
    for cs in spec.contexts:
        for side, pat in (("cpm", CPM_RAW), ("pb", PB_RAW)):
            stage, comp, key, d, chk = runner.node(cs, f"dmat_{side}")
            src = MAIN / "data" / "interim" / pat.format(c=cs.context_id)
            d.mkdir(parents=True, exist_ok=True)
            link = d / "D.npy"
            if link.is_symlink() or link.exists():
                link.unlink()
            link.symlink_to(src)
            (d / "D.npy.rows.json").write_text(json.dumps(list(cs.targets)))
            store.write_meta("dmat", comp, {"D": link, "rows": d / "D.npy.rows.json"},
                             provenance=dict(imported_from=str(src), source_sha256=sha256_file(src),
                                             built_by_baseline_git=brec["baseline_git_sha"],
                                             note="toki315 builder output imported for lightweight compat (no rebuild)"))
            imported[f"{cs.context_id}_{side}"] = dict(src=src.name, sha256=sha256_file(src))
    res["dmat_imported"] = imported
    rc = runner.run(["preflight", "pairs", "prom", "nb50", "render"])
    res["pipeline_rc"] = rc
    res["pipeline_manifest"] = str(runner.manifest_path)
    if rc != 0:
        res["verdict"] = "FAIL (pipeline stage failed)"
        (out_dir / "validation_compat.json").write_text(json.dumps(res, indent=1, default=str))
        return 1

    # 2 pairs vs toki315 tables
    pr = {}
    base_prom = pd.read_csv(MAIN / "reports" / "promoter_neighbour_pairs.csv")
    cols = ["target", "target_ens", "neighbour", "neighbour_ens", "gene_idx", "chrom", "target_tss", "neighbour_tss",
            "target_strand", "neighbour_strand", "dist", "override_lfc", "orion_hct_raw", "orion_hek_raw", "orion_gate_pass"]
    for cs in spec.contexts:
        pdir = runner.node(cs, "pairs")[3]
        mine = pd.read_csv(pdir / "promoter_pairs_gated.csv")
        same_prom = mine[cols].reset_index(drop=True).equals(base_prom[cols].reset_index(drop=True))
        pr[cs.context_id] = dict(
            promoter_pairs_equal=bool(same_prom), promoter_n=len(mine), promoter_gate_pass=int(mine.orion_gate_pass.sum()),
            pairs_2_50kb_sha_equal=sha256_file(pdir / "pairs_2_50kb.csv") == sha256_file(MAIN / "reports" / "neighbour_pairs_2_50kb.csv"),
            pairs_2_50kb_gated_sha_equal=sha256_file(pdir / "pairs_2_50kb_gated.csv") == bh["neighbour_pairs_2_50kb_gated.csv"],
            gated_2_50_n=int(pd.read_csv(pdir / "pairs_2_50kb_gated.csv").gate.sum()))
    res["pairs"] = pr

    # 4 D artifacts consumed by the renderer vs the baseline's recorded hashes
    dm = {}
    for cs in spec.contexts:
        c = cs.context_id
        nbdir = runner.node(cs, "nb50")[3]
        pbprom = runner.node(cs, "prom_pb")[3] / "D.npy"
        dm[c] = dict(cpm_render_sha_equal=sha256_file(nbdir / "D_cpm_render.npy") == bh[REC["cpm_render"][c]],
                     pb_prom_sha_equal=sha256_file(pbprom) == bh[REC["pb_prom"][c]],
                     pb_render_sha_equal=sha256_file(nbdir / "D_pb_render.npy") == bh[REC["pb_render"][c]],
                     cpm_cap_applied=json.loads((nbdir / "metadata.json").read_text())["provenance"]["cpm_cap_applied"])
    res["d_matrices"] = dm

    # 4b pb side on the EXACT inputs toki315 used. The raw pb D now on disk was rebuilt on 2026-10-03, after
    # toki315's pb promoter D (2026-10-01) was made from the previous raw, so prom(raw on disk) can only match up to
    # that rebuild's floating-point drift. Check: (i) every promoter-override entry is identical, (ii) the drift
    # size, (iii) pb_final applied to the recorded pb promoter D reproduces the recorded render pb D byte for byte.
    import tempfile
    from vcc2026.production import neighbors as nb
    pbx = {}
    for cs in spec.contexts:
        c = cs.context_id
        rec_prom = MAIN / "data" / "interim" / REC["pb_prom"][c]
        assert sha256_file(rec_prom) == bh[REC["pb_prom"][c]]
        mine = np.load(runner.node(cs, "prom_pb")[3] / "D.npy")
        recd = np.load(rec_prom)
        prom = pd.read_csv(runner.node(cs, "pairs")[3] / "promoter_pairs_gated.csv")
        gp = prom[prom.orion_gate_pass.astype(bool)]
        tpos = {t: i for i, t in enumerate(cs.targets)}
        ov = [(tpos[t], g) for t, g in zip(gp.target, gp.gene_idx) if t in tpos]
        ov_equal = all(mine[i, g] == recd[i, g] for i, g in ov)
        g50 = pd.read_csv(runner.node(cs, "pairs")[3] / "pairs_2_50kb_gated.csv")
        cpm_prom = np.load(runner.node(cs, "prom_cpm")[3] / "D.npy")
        assert sha256_file(MAIN / "data" / "interim" / f"v11_D_final_{c}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy") \
            == sha256_file(runner.node(cs, "prom_cpm")[3] / "D.npy")
        Dp, _ = nb.pb_final(recd, cpm_prom, list(cs.targets), g50)
        with tempfile.TemporaryDirectory() as td:
            np.save(Path(td) / "x.npy", Dp)
            exact = sha256_file(Path(td) / "x.npy") == bh[REC["pb_render"][c]]
        pbx[c] = dict(override_entries=len(ov), override_entries_identical=bool(ov_equal),
                      raw_drift_max_abs=float(np.abs(mine - recd).max()),
                      pb_final_on_recorded_prom_sha_equal=bool(exact))
    res["pb_exact_input_check"] = pbx

    # 5 first-N render rows vs toki315 prediction
    base = ad.read_h5ad(BASE_PRED, backed="r")
    n_per_ctx = 300 * 400
    rr = {}
    for k, cs in enumerate(spec.contexts):
        part = ad.read_h5ad(runner.run_dir / f"part_{cs.context_id}.h5ad")
        n = part.n_obs
        b = base[k * n_per_ctx: k * n_per_ctx + n]
        bX = b.X[:] if not hasattr(b.X, "tocsr") else b.X
        import scipy.sparse as sp
        bX = sp.csr_matrix(bX)
        pX = sp.csr_matrix(part.X)
        diff = (bX != pX).nnz
        rr[cs.context_id] = dict(rows=n, rows_identical=bool(diff == 0), differing_entries=int(diff),
                                 obs_target_equal=list(part.obs.target_gene.astype(str)) == list(b.obs.target_gene.astype(str)),
                                 obs_context_equal=set(b.obs.context.astype(str)) == {cs.context_id})
    res["render_first_n"] = dict(first_n=args.first_n, per_context=rr)

    # 5b the same render from the exact D files toki315 rendered from (baseline artifacts, not the cache)
    bdir = runner.run_dir / "render_on_baseline_files"
    bdir.mkdir(parents=True, exist_ok=True)
    rows_p = bdir / "rows.json"
    rows_p.write_text(json.dumps(pert))
    art = {c: dict(d_cpm=str(MAIN / "data/interim" / REC["cpm_render"][c]), d_cpm_rows=str(rows_p),
                   d_pb=str(MAIN / "data/interim" / REC["pb_render"][c]), d_pb_rows=str(rows_p)) for c in spec.context_ids}
    (bdir / "art.json").write_text(json.dumps(art))
    prc = subprocess.run([str(rp.PY_CE), str(root / "scripts/production/render_contexts.py"), "--root", str(root),
                         "--spec", str(spec_path), "--config", str(cfg_path), "--artifacts", str(bdir / "art.json"),
                         "--run-dir", str(bdir), "--first-n", str(args.first_n), "--fixed-m"],
                        capture_output=True, text=True)
    rb = {}
    base2 = ad.read_h5ad(BASE_PRED, backed="r")
    for k, cs in enumerate(spec.contexts):
        part = ad.read_h5ad(bdir / f"part_{cs.context_id}.h5ad")
        b = base2[k * n_per_ctx: k * n_per_ctx + part.n_obs]
        rb[cs.context_id] = dict(rows=part.n_obs, rows_identical=bool((sp.csr_matrix(b.X) != sp.csr_matrix(part.X)).nnz == 0))
    base2.file.close()
    res["render_first_n_on_baseline_files"] = dict(rc=prc.returncode, per_context=rb)

    # 6 seed map, full output layout, coverage
    sm = pd.read_csv(runner.run_dir / "seed_map.tsv", sep="\t")
    master = np.random.default_rng(111101)
    direct = {}
    for c in spec.context_ids:
        for t in pert:
            direct[(c, t)] = int(master.integers(0, 2**31 - 1))
    cell = sm[sm.stage == "render_cells"]
    res["seed_map"] = dict(rows=len(sm), render_cell_draws_match_original_rng_master=all(
        int(v) == direct[(c, t)] for c, t, v in zip(cell.context, cell.target, cell.value)))
    obs_t = base.obs.target_gene.astype(str).to_numpy()
    obs_c = base.obs.context.astype(str).to_numpy()
    exp_t = np.array([t for cs in spec.contexts for t in cs.targets for _ in range(cs.output_cells[t])])
    exp_c = np.array([cs.context_id for cs in spec.contexts for t in cs.targets for _ in range(cs.output_cells[t])])
    res["output_layout"] = dict(rows_expected=int(len(exp_t)), rows_baseline=int(len(obs_t)),
                                target_order_equal=bool(len(exp_t) == len(obs_t) and (exp_t == obs_t).all()),
                                context_order_equal=bool(len(exp_c) == len(obs_c) and (exp_c == obs_c).all()))
    base.file.close()
    pf = json.loads((runner.run_dir / "preflight" / "final_input_preflight.json").read_text())
    res["source_coverage"] = pf["source_coverage"]
    res["final_semantic_hash"] = "not computed (lightweight compat; full render not run)"
    checks = [res["spec"][k] for k in ("contexts_equal", "target_lists_equal", "gene_axis_equal",
                                       "control_hashes_equal_baseline", "output_cells_all_400")]
    checks += [v for c in pr.values() for k, v in c.items() if k.endswith("_equal")]
    checks += [c["cpm_render_sha_equal"] for c in dm.values()]
    checks += [c["override_entries_identical"] and c["pb_final_on_recorded_prom_sha_equal"] and c["raw_drift_max_abs"] < 1e-12
               for c in pbx.values()]
    checks += [c["rows_identical"] for c in rb.values()] + [res["render_first_n_on_baseline_files"]["rc"] == 0]
    checks += [c["rows_identical"] and c["obs_target_equal"] and c["obs_context_equal"] for c in rr.values()]
    checks += [res["seed_map"]["render_cell_draws_match_original_rng_master"],
               res["output_layout"]["target_order_equal"], res["output_layout"]["context_order_equal"]]
    res["verdict"] = "PASS" if all(checks) else "FAIL"
    (out_dir / "validation_compat.json").write_text(json.dumps(res, indent=1, default=str))
    L = ["# Validation compatibility (lightweight) vs toki315_20261013", "", f"verdict: **{res['verdict']}**", "",
         "No D rebuild and no full render (user decision): builder outputs imported by hash, every downstream stage "
         "re-run with the spec-driven code, first-N rows rendered with the legacy seed policy.", "",
         f"- spec: {json.dumps(res['spec'])}", f"- pairs: {json.dumps(pr)}", f"- D matrices: {json.dumps(dm)}",
         f"- pb side on toki315's exact inputs: {json.dumps(pbx)} (the raw pb D on disk was rebuilt 2026-10-03, after "
         "toki315's pb promoter D of 2026-10-01; drift is floating-point noise)",
         f"- render first N on toki315's own D files: {json.dumps(res['render_first_n_on_baseline_files'])}",
         f"- render first {args.first_n}: {json.dumps(rr)}", f"- seed map: {json.dumps(res['seed_map'])}",
         f"- output layout: {json.dumps(res['output_layout'])}", f"- source coverage: {json.dumps(res['source_coverage'])}",
         f"- final semantic hash: {res['final_semantic_hash']}", ""]
    (out_dir / "validation_compat.md").write_text("\n".join(L))
    print(json.dumps({k: v for k, v in res.items() if k != "dmat_imported"}, indent=1, default=str))
    return 0 if res["verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
