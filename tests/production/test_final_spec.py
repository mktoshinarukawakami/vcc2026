"""Item-1 tests for the spec-driven production pipeline (final-spec preflight, 2026-10-14).

T1  A/B/C, shared 300 targets, 400 cells: lightweight validation compatibility (validation_compat.json PASS)
T2  D/E/F, shared target list, 400 cells: preflight PASS
T3  D/E/F, context-specific lists 300/297/305: preflight PASS, per-context tables = each list exactly; a render of
    context-specific (short) lists outputs exactly each context's list
T4  context order permutation: per-context rendered results unchanged (keyed_v1)
T5  target order permutation: per-target rendered results unchanged (keyed_v1)
T6  output cells 384/400/512: spec parses, preflight STOP_NONCANONICAL, render exits 3 before rendering
T7  duplicate target: preflight FAIL        T8  duplicate gene: preflight FAIL
T9  missing control file / hash mismatch: preflight FAIL
T10 a validation (A/B/C) cache artifact offered to a D/E/F spec: rejected as stale
plus: resume (one context alone) and target-count invariance, seed map recorded, no hard-coded context list /
panel size / cell count / validation file name / loop-index seed in the production path.

Render-level tests use mock controls (real control cells resampled per mock context) and synthetic D rows under
data/interim/_mock_final_test/ (removed at the end). Run: .venv/bin/python -m pytest tests/production -q
"""
from __future__ import annotations

import ast
import inspect
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "production"))
from vcc2026.production.adapters import mock_final_spec, validation_abc_spec  # noqa: E402
from vcc2026.production.cache import ArtifactStore, StaleCacheError, make_key  # noqa: E402
from vcc2026.production.preflight import run_preflight, stage_components  # noqa: E402
from vcc2026.production.spec import NormalizedSubmissionSpec, list_sha256  # noqa: E402

MAIN = Path(subprocess.run(["git", "rev-parse", "--path-format=absolute", "--git-common-dir"], cwd=ROOT,
                           capture_output=True, text=True, check=True).stdout.strip()).parent
PY_CE = MAIN / ".venv-ce" / "bin" / "python3"
MOCK = ROOT / "data" / "interim" / "_mock_final_test"
MOCK_REL = "data/interim/_mock_final_test"
CFG = yaml.safe_load((ROOT / "configs" / "production.yaml").read_text())
VAL = validation_abc_spec(ROOT)
GENES = VAL.genes
PANEL = list(VAL.contexts[0].targets)


# ---------------- fixtures ----------------
@pytest.fixture(scope="session")
def mock_root():
    import anndata as ad
    MOCK.mkdir(parents=True, exist_ok=True)
    src = ad.read_h5ad(ROOT / VAL.contexts[0].control_file)
    for k, cid in enumerate(("D", "E", "F")):
        idx = np.sort(np.random.default_rng(1000 + k).choice(src.n_obs, size=1700, replace=False))
        a = ad.AnnData(X=src.X[idx], obs=pd.DataFrame(index=[f"{cid}_{i}" for i in range(len(idx))]),
                       var=pd.DataFrame(index=GENES))
        a.write_h5ad(MOCK / f"mock_control_{cid}.h5ad")
    # synthetic render D rows for a superset of targets (row order deliberately shuffled)
    rows = list(PANEL[:12])
    rng = np.random.default_rng(7)
    order = rng.permutation(len(rows))
    rows = [rows[i] for i in order]
    for name, scale in (("cpm", 0.3), ("pb", 0.2)):
        D = np.zeros((len(rows), len(GENES)))
        for i in range(len(rows)):
            cols = rng.choice(len(GENES), size=200, replace=False)
            D[i, cols] = rng.normal(0, scale, size=200)
        np.save(MOCK / f"D_{name}.npy", D)
    (MOCK / "rows.json").write_text(json.dumps(rows))
    yield MOCK
    shutil.rmtree(MOCK, ignore_errors=True)


def mock_spec(contexts, genes=None, cells=400, **kw):
    cs = []
    for cid, targets in contexts:
        oc = cells if not isinstance(cells, dict) else cells[cid]
        cs.append(dict(context_id=cid, control_file=f"{MOCK_REL}/mock_control_{cid}.h5ad", targets=targets, output_cells=oc))
    return mock_final_spec(ROOT, genes or GENES, cs, **kw)


def preflight(spec, tmp):
    return run_preflight(ROOT, spec, CFG, tmp)


def render(spec, run_dir, only=None):
    sp_path = run_dir / "spec.json"
    run_dir.mkdir(parents=True, exist_ok=True)
    spec.save(sp_path)
    art = {c: dict(d_cpm=str(MOCK / "D_cpm.npy"), d_cpm_rows=str(MOCK / "rows.json"), d_pb=str(MOCK / "D_pb.npy"),
                   d_pb_rows=str(MOCK / "rows.json")) for c in spec.context_ids}
    (run_dir / "art.json").write_text(json.dumps(art))
    argv = [str(PY_CE), str(ROOT / "scripts/production/render_contexts.py"), "--root", str(ROOT), "--spec", str(sp_path),
            "--config", str(ROOT / "configs/production.yaml"), "--artifacts", str(run_dir / "art.json"),
            "--run-dir", str(run_dir), "--first-n", "100000"]
    if only:
        argv += ["--only-ctx", only]
    return subprocess.run(argv, capture_output=True, text=True)


def blocks(run_dir, ctx):
    import anndata as ad
    a = ad.read_h5ad(run_dir / f"part_{ctx}.h5ad")
    out = {}
    t = a.obs.target_gene.astype(str).to_numpy()
    for g in dict.fromkeys(t):
        out[g] = a.X[np.flatnonzero(t == g)].toarray()
    return out, list(dict.fromkeys(t))


# ---------------- T1 ----------------
def test_T1_validation_compatibility():
    """Item 1 compat (lightweight + full render) passed on the Item 1 validation spec, and the current legacy
    validation spec is that spec with only the neighbor-policy keys renamed (item 2a): same contexts, targets,
    controls, gene axis, cells, seeds, m and per-context CPM cap switch."""
    p = ROOT / "reports" / "final_spec" / "validation_compat.json"
    assert p.exists(), "run scripts/production/validation_compat.py first"
    r = json.loads(p.read_text())
    assert r["verdict"] == "PASS", r
    full = json.loads((ROOT / "reports" / "final_spec" / "item1_full_render_compat.json").read_text())
    assert full["verdict"] == "PASS" and full["semantic"]["new"] == full["expected_semantic_sha256"]
    item1 = NormalizedSubmissionSpec.load(ROOT / "reports" / "final_spec" / "validation_spec.json")
    assert item1.spec_sha256 == r["spec"]["spec_sha256"] == full["run_meta"]["spec_sha256"]
    a, b = item1.body(), VAL.body()
    pa, pb = a.pop("profile"), b.pop("profile")
    assert a == b
    renamed = dict(pa)
    renamed["neighbor_policy"] = {"toki315_compat_v0": "legacy_toki315_v0"}[renamed.pop("neighbor_policy_version")]
    renamed["legacy_cpm_cap_contexts"] = renamed.pop("cpm_neighbor_cap")
    assert renamed == pb


# ---------------- T2 / T3 ----------------
def test_T2_def_shared_list(mock_root, tmp_path):
    s = mock_spec([("D", PANEL), ("E", PANEL), ("F", PANEL)])
    r = preflight(s, tmp_path)
    assert r["verdict"] == "PASS", r["problems"]
    assert r["neighbor_policy"] == "uniform_cis_cap_v1" and not any("neighbor" in b for b in r["blockers"])


def test_T3_context_specific_lists(mock_root, tmp_path):
    rng = np.random.default_rng(3)
    extra = [g for g in GENES if g not in set(PANEL)][:5]
    lists = {"D": PANEL[:300], "E": [t for t in PANEL if t not in set(rng.choice(PANEL, 3, replace=False))],
             "F": PANEL + extra}
    assert [len(v) for v in lists.values()] == [300, 297, 305]
    s = mock_spec(list(lists.items()))
    r = preflight(s, tmp_path)
    assert r["verdict"] == "PASS", r["problems"]
    ct = pd.read_csv(tmp_path / "final_context_targets.tsv", sep="\t")
    for c, lst in lists.items():
        assert ct[ct.context == c].sort_values("order").target.tolist() == lst
    cov = pd.read_csv(tmp_path / "final_source_coverage.tsv", sep="\t")
    assert cov.groupby("context").size().to_dict() == {"D": 300, "E": 297, "F": 305}
    npairs = pd.read_csv(tmp_path / "final_neighbor_pairs.tsv", sep="\t")
    assert set(npairs[npairs.context == "E"].target) == set(lists["E"])


def test_T3_render_outputs_follow_each_context_list(mock_root, tmp_path):
    rows = json.loads((MOCK / "rows.json").read_text())
    lists = {"D": rows[:3], "E": rows[3:5], "F": [rows[7], rows[5], rows[6], rows[8]]}
    s = mock_spec(list(lists.items()))
    pr = render(s, tmp_path / "r")
    assert pr.returncode == 0, pr.stdout[-2000:] + pr.stderr[-2000:]
    for c, lst in lists.items():
        _, order = blocks(tmp_path / "r", c)
        assert order == lst
    sm = pd.read_csv(tmp_path / "r" / "seed_map.tsv", sep="\t")
    assert set(zip(sm[sm.stage == "render_cells"].context, sm[sm.stage == "render_cells"].target)) == \
        {(c, t) for c, l in lists.items() for t in l}


# ---------------- T4 / T5 / resume / target-count ----------------
@pytest.fixture(scope="session")
def ref_render(mock_root, tmp_path_factory):
    rows = json.loads((MOCK / "rows.json").read_text())
    lists = {"D": rows[:3], "E": rows[3:5], "F": rows[5:8]}
    s = mock_spec(list(lists.items()))
    d = tmp_path_factory.mktemp("ref")
    pr = render(s, d)
    assert pr.returncode == 0, pr.stdout[-2000:] + pr.stderr[-2000:]
    return lists, s, d


def test_T4_context_order_permutation(ref_render, tmp_path):
    lists, s, d = ref_render
    p = s.permuted(context_order=["F", "D", "E"])
    pr = render(p, tmp_path / "p")
    assert pr.returncode == 0
    for c in lists:
        a, _ = blocks(d, c)
        b, _ = blocks(tmp_path / "p", c)
        assert all(np.array_equal(a[t], b[t]) for t in lists[c])


def test_T5_target_order_permutation(ref_render, tmp_path):
    lists, s, d = ref_render
    p = s.permuted(target_orders={c: list(reversed(v)) for c, v in lists.items()})
    pr = render(p, tmp_path / "p")
    assert pr.returncode == 0
    for c in lists:
        a, _ = blocks(d, c)
        b, order = blocks(tmp_path / "p", c)
        assert order == list(reversed(lists[c]))
        assert all(np.array_equal(a[t], b[t]) for t in lists[c])


def test_resume_one_context_alone(ref_render, tmp_path):
    lists, s, d = ref_render
    pr = render(s, tmp_path / "e", only="E")
    assert pr.returncode == 0
    a, _ = blocks(d, "E")
    b, _ = blocks(tmp_path / "e", "E")
    assert all(np.array_equal(a[t], b[t]) for t in lists["E"])
    assert not (tmp_path / "e" / "part_D.h5ad").exists()


def test_target_count_change_keeps_existing_targets(ref_render, tmp_path):
    lists, s, d = ref_render
    rows = json.loads((MOCK / "rows.json").read_text())
    bigger = {c: list(v) for c, v in lists.items()}
    bigger["D"] = bigger["D"] + rows[9:11]
    p = mock_spec(list(bigger.items()))
    pr = render(p, tmp_path / "b")
    assert pr.returncode == 0
    a, _ = blocks(d, "D")
    b, _ = blocks(tmp_path / "b", "D")
    assert all(np.array_equal(a[t], b[t]) for t in lists["D"])


# ---------------- T6 ----------------
def test_T6_noncanonical_cells_stop_before_render(mock_root, tmp_path):
    lists = {"D": PANEL[:4], "E": PANEL[:4], "F": PANEL[:4]}
    cells = {"D": 384, "E": 400, "F": 512}
    s = mock_spec(list(lists.items()), cells=cells)
    assert s.context("D").output_cells[PANEL[0]] == 384 and s.context("F").output_cells[PANEL[0]] == 512
    r = preflight(s, tmp_path / "pf")
    assert r["verdict"] == "STOP_NONCANONICAL_OUTPUT_CELL_COUNT" and r["requires_model_review"]
    assert not r["heavy_build_ready"]
    assert r["output_cells"]["per_context"] == {"D": {384: 4}, "E": {400: 4}, "F": {512: 4}} or \
        r["output_cells"]["per_context"] == {"D": {"384": 4}, "E": {"400": 4}, "F": {"512": 4}}
    pr = render(s, tmp_path / "r")
    assert pr.returncode == 3 and "NONCANONICAL_OUTPUT_CELL_COUNT" in pr.stdout
    assert not list((tmp_path / "r").glob("part_*.h5ad")) and not (tmp_path / "r" / "seed_map.tsv").exists()


# ---------------- T7-T9 ----------------
def test_T7_duplicate_target_fails(mock_root, tmp_path):
    s = mock_spec([("D", PANEL[:10] + [PANEL[0]]), ("E", PANEL[:10]), ("F", PANEL[:10])])
    r = preflight(s, tmp_path)
    assert r["verdict"] == "FAIL" and any(p["code"] == "DUPLICATE_TARGET" for p in r["problems"])


def test_T8_duplicate_gene_fails(mock_root, tmp_path):
    genes = list(GENES)
    genes[5] = genes[4]
    s = mock_spec([("D", PANEL[:10]), ("E", PANEL[:10]), ("F", PANEL[:10])], genes=genes)
    r = preflight(s, tmp_path)
    assert r["verdict"] == "FAIL" and any(p["code"] == "DUPLICATE_GENE" for p in r["problems"])


def test_T9_missing_control_and_hash_mismatch_fail(mock_root, tmp_path):
    s = mock_spec([("D", PANEL[:10]), ("E", PANEL[:10]), ("F", PANEL[:10])])
    d = json.loads(json.dumps(NormalizedSubmissionSpec.body(s)))
    d["contexts"][0]["control_file"] = f"{MOCK_REL}/does_not_exist.h5ad"
    d["contexts"][1]["control_sha256"] = "0" * 64
    bad = NormalizedSubmissionSpec.from_dict(d).seal()
    r = preflight(bad, tmp_path)
    codes = {p["code"] for p in r["problems"]}
    assert r["verdict"] == "FAIL" and {"CONTROL_MISSING", "CONTROL_HASH_MISMATCH"} <= codes


# ---------------- T10 ----------------
def test_T10_validation_cache_rejected_for_def(mock_root, tmp_path):
    """A validation-context artifact is never usable for a final context, even with the same target list.
    (Uses its own store: the Item 1 cache entries are themselves stale under the item 2 key schema.)"""
    store = ArtifactStore(tmp_path)
    reg = "registry"
    val_cs = VAL.contexts[0]
    val_comp = stage_components(VAL, val_cs, "dmat", CFG, ROOT, reg, ["cpm"])
    d = store.dir_for("dmat", make_key(val_comp))
    d.mkdir(parents=True)
    (d / "D.npy").write_bytes(b"x")
    store.write_meta("dmat", val_comp, {"D": d / "D.npy"})
    vchk = store.check("dmat", val_comp)
    assert vchk["status"] == "reusable"
    s = mock_spec([("D", list(val_cs.targets)), ("E", PANEL), ("F", PANEL)])
    def_comp = stage_components(s, s.contexts[0], "dmat", CFG, ROOT, reg, ["cpm"])
    with pytest.raises(StaleCacheError):
        store.validate_for_use("dmat", def_comp, Path(vchk["dir"]))
    assert store.check("dmat", def_comp)["status"] in ("missing", "stale")


# ---------------- seed map + hard-code scan ----------------
def test_keyed_seed_is_stable_key():
    from vcc2026.production.seeds import KeyedV1
    a, b = KeyedV1(111101), KeyedV1(111101)
    assert a.render_cell_seed("E", "ACLY") == b.render_cell_seed("E", "ACLY")
    assert a.render_cell_seed("E", "ACLY") != a.render_cell_seed("D", "ACLY")
    assert a.render_cell_seed("E", "ACLY") != a.ipf_seed("E", "ACLY")
    assert len(a.rec.table()) == 5           # every call is recorded (4 render-cell + 1 ipf on this instance)
    assert {(r["context"], r["target"], r["stage"]) for r in a.rec.table()} == {
        ("E", "ACLY", "render_cells"), ("D", "ACLY", "render_cells"), ("E", "ACLY", "ipf")}


FORBIDDEN = [
    ("literal context list", r"""\[\s*["']A["']\s*,\s*["']B["']\s*,\s*["']C["']\s*\]|\(\s*["']A["']\s*,\s*["']B["']\s*,\s*["']C["']\s*\)"""),
    ("validation file name", r"pert_counts\.csv|context_\{|context_[ABC]\.h5ad|vcc_2026_controls"),
    ("cells per target constant", r"CELLS_PER_PERT|\b400\b"),
    ("panel size bound", r"range\(\s*300\s*\)|\b300\b"),
    ("loop-index seed", r"rng_master\.integers|ord\(ctx\)"),
    ("label-selected cache", r"cpm_d_suffix|_nb50\.npy|v11_D_final_\{"),
]


def production_sources():
    """Source of every production-path module and of each legacy function the production path calls."""
    import build_vcc_submission_v11_topline as b
    import zramp_inflation as z
    import render_contexts as r
    import run_pipeline as rp
    from vcc2026.production import cache, neighbor_policy, neighbors, preflight as pf, seeds, spec
    from vcc2026.production import m_policy, output_validation, resolved_spec, stage_gate
    from vcc2026.production.adapters import mock_final, official_final
    srcs = {}
    for mod in (r, rp, cache, neighbors, neighbor_policy, pf, seeds, spec, mock_final, official_final, m_policy,
                output_validation, resolved_spec, stage_gate):
        srcs[mod.__name__] = inspect.getsource(mod)
    for fn in (b.main, b.shared_vote_D, b.context_D, b.load_stage_job):
        srcs[f"builder.{fn.__name__}"] = inspect.getsource(fn)
    srcs["zramp.n_pred_per_target"] = inspect.getsource(z.n_pred_per_target)
    srcs["zramp.zramp_delta_matrix"] = inspect.getsource(z.zramp_delta_matrix)
    import build_v11_dualmoment_render as rr
    import collapse_test_contextA as col
    import dual_moment_emitter as dme
    import build_voteagree_punchnorm_and_norm13 as bv
    import build_vcc_submission_v4 as v4
    import prep_inputs_from_spec as pis
    for name, fn in (("render.render_target", rr.render_target), ("render.control_moments", rr.control_moments),
                     ("collapse_untested", col.collapse_untested), ("desired_profile", dme.desired_profile),
                     ("dual_moment_counts", dme.dual_moment_counts), ("across_pert_budget", bv.across_pert_budget),
                     ("compute_signals", v4.compute_signals)):
        srcs[name] = inspect.getsource(fn)
    srcs["prep_inputs_from_spec"] = inspect.getsource(pis)
    srcs["prep_and_submit.sh"] = "\n".join(l for l in (ROOT / "scripts/production/prep_and_submit.sh").read_text()
                                           .splitlines() if not l.lstrip().startswith("#"))
    return srcs


def strip_docstrings(src: str) -> str:
    tree = ast.parse(src)
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.ClassDef, ast.AsyncFunctionDef)) and node.body and \
                isinstance(node.body[0], ast.Expr) and isinstance(getattr(node.body[0], "value", None), ast.Constant) \
                and isinstance(node.body[0].value.value, str):
            node.body = node.body[1:] or [ast.Pass()]
    return ast.unparse(tree)


def test_no_hardcode_in_production_path():
    import re
    import os
    os.environ.setdefault("V11_TAG_IN", "unused")
    hits = []
    for name, src in production_sources().items():
        code = src if name.endswith(".sh") else strip_docstrings(inspect.cleandoc(src) if src.startswith(" ") else src)
        code = "\n".join(l for l in code.splitlines() if not l.strip().startswith("#"))
        for label, pat in FORBIDDEN:
            for m in re.finditer(pat, code):
                hits.append((name, label, code[max(0, m.start() - 40):m.end() + 20].replace("\n", " ")))
    allowed = {("vcc2026.production.seeds", "loop-index seed")}   # legacy_toki315_v0 documents/implements the old order
    bad = [h for h in hits if (h[0], h[1]) not in allowed]
    assert not bad, bad


def test_frozen_baseline_unchanged():
    rec = json.loads((ROOT / "reports" / "final_spec" / "baseline_record.json").read_text())
    from vcc2026.production.spec import sha256_file
    base = Path("/home/user/vcc_exp/experiments/baselines/toki315_20261013")
    for f, h in rec["toki315_record_files_sha256"].items():
        assert sha256_file(base / f) == h
    import csv
    with open(base / "inputs_sha256.csv") as fh:
        for r in csv.DictReader(fh):
            p = Path(r["path"]) if Path(r["path"]).is_absolute() else MAIN / r["path"]
            if p.suffix in (".npy", ".csv", ".h5ad", ".json") and p.exists() and p.stat().st_size < 5e8:
                assert sha256_file(p) == r["sha256"], p


def test_prep_inputs_follow_spec(mock_root, tmp_path):
    from vcc2026.production.spec import sha256_file
    vs = tmp_path / "val.json"
    VAL.save(vs)
    r = subprocess.run([sys.executable, str(ROOT / "scripts/production/prep_inputs_from_spec.py"), str(vs),
                        str(tmp_path / "v"), "400"], capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.strip() == "CONTEXTS=A,B,C CELLS=400 GENES=18533"
    vdir = ROOT / Path(VAL.contexts[0].control_file).parent
    assert sha256_file(tmp_path / "v" / "prep_genes.csv") == sha256_file(vdir / "gene_names.csv")
    assert sha256_file(tmp_path / "v" / "prep_targets.csv") == sha256_file(vdir / "pert_counts.csv")
    s = mock_spec([("D", PANEL[:5]), ("E", PANEL[:4]), ("F", PANEL[:5])])
    s.save(tmp_path / "def.json")
    r = subprocess.run([sys.executable, str(ROOT / "scripts/production/prep_inputs_from_spec.py"), str(tmp_path / "def.json"),
                        str(tmp_path / "d"), "400"], capture_output=True, text=True)
    assert r.returncode == 3 and "different target lists" in r.stderr
