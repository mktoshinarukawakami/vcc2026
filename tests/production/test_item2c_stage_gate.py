"""Item 2c: stage-gated preflight (READY_FOR_DMAT -> READY_FOR_CALIBRATION -> READY_FOR_RENDER ->
READY_FOR_PREP -> COMPLETE), T1-T10 of the 2026-10-15 instruction.

A real Runner on a small mock final spec (D/E/F, 3 targets each, resampled controls on the full gene axis) with its
own empty cache root. D artifacts, calibration artifacts and outputs are written synthetically so that the gate
logic is exercised without any heavy build; the output validation runs on a small real prediction file.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
import uuid
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "production"))

from vcc2026.production import m_policy as mpol  # noqa: E402
from vcc2026.production import stage_gate as sg  # noqa: E402
from vcc2026.production.adapters import mock_final_spec, official_final_spec, validation_abc_spec  # noqa: E402
from vcc2026.production.adapters.mock_final import FINAL_PROFILE  # noqa: E402
from vcc2026.production.spec import sha256_file  # noqa: E402

CFG_PATH = ROOT / "configs" / "production.yaml"
CFG = yaml.safe_load(CFG_PATH.read_text())
MP = mpol.check_policy_config(CFG["render"])
VAL = validation_abc_spec(ROOT)
GENES = VAL.genes
PANEL = list(VAL.contexts[0].targets)
TARGETS = PANEL[:3]
CELLS = int(CFG["canonical_output_cells"])
TAG = f"_t2c_{uuid.uuid4().hex[:8]}"
MOCK_REL = f"data/interim/{TAG}_mock"


@pytest.fixture(scope="module")
def env(tmp_path_factory):
    import anndata as ad
    import run_pipeline as rp
    mock = ROOT / MOCK_REL
    mock.mkdir(parents=True)
    src = ad.read_h5ad(ROOT / VAL.contexts[0].control_file)
    for k, cid in enumerate(("D", "E", "F")):
        idx = np.sort(np.random.default_rng(2000 + k).choice(src.n_obs, size=1700, replace=False))
        ad.AnnData(X=src.X[idx], obs=pd.DataFrame(index=[f"{cid}_{i}" for i in range(len(idx))]),
                   var=pd.DataFrame(index=GENES)).write_h5ad(mock / f"control_{cid}.h5ad")
    ctxs = [dict(context_id=c, control_file=f"{MOCK_REL}/control_{c}.h5ad", targets=TARGETS, output_cells=CELLS)
            for c in ("D", "E", "F")]
    spec = mock_final_spec(ROOT, GENES, ctxs)
    tmp = tmp_path_factory.mktemp("t2c")
    sp = tmp / "spec.json"
    spec.save(sp)
    cache = tmp / "cache"
    r = rp.Runner(ROOT, sp, CFG_PATH, TAG, cache_root=cache)
    assert r.run(["preflight"]) == 0
    yield dict(rp=rp, runner=r, spec=spec, spec_path=sp, tmp=tmp, cache=cache)
    shutil.rmtree(mock, ignore_errors=True)
    shutil.rmtree(r.run_dir, ignore_errors=True)


def write_d_artifacts(r):
    """Synthetic pairs / dmat / prom / nb50 artifacts in the runner's cache root (no heavy build)."""
    for cs in r.spec.contexts:
        _, comp, _, d, _ = r.node(cs, "pairs")
        d.mkdir(parents=True, exist_ok=True)
        for n in ("promoter_pairs_gated.csv", "pairs_2_50kb.csv", "pairs_2_50kb_gated.csv"):
            (d / n).write_text(f"target,gene_idx\n{cs.targets[0]},0\n")
        r.store.write_meta("pairs", comp, {n: d / n for n in ("promoter_pairs_gated.csv", "pairs_2_50kb.csv",
                                                              "pairs_2_50kb_gated.csv")})
    r.resolve_plan()
    rng = np.random.default_rng(5)
    for cs in r.spec.contexts:
        for node, files in (("dmat_cpm", ("D.npy",)), ("dmat_pb", ("D.npy",)), ("prom_cpm", ("D.npy",)),
                            ("prom_pb", ("D.npy",)), ("nb50", ("D_cpm_render.npy", "D_pb_render.npy"))):
            stage, comp, _, d, _ = r.node(cs, node)
            d.mkdir(parents=True, exist_ok=True)
            out = {}
            for f in files:
                np.save(d / f, rng.normal(0, 0.1, size=(len(cs.targets), len(GENES))))
                out[f.replace(".npy", "")] = d / f
            rows = d / ("rows.json" if node == "nb50" else "D.npy.rows.json")
            rows.write_text(json.dumps(list(cs.targets)))
            out["rows"] = rows
            r.store.write_meta(stage, comp, out)


def write_calibrations(r, B=0.1, claim=0.25):
    d = r.d_status()
    for cs in r.spec.contexts:
        c = cs.context_id
        ratio, m = mpol.derive_m(B, claim, MP)
        mpol.write_artifact(r.run_dir / f"calibration_{c}.json", dict(
            context_id=c, spec_sha256=r.spec.spec_sha256, control_sha256=cs.control_sha256,
            cpm_d_sha256=d[c]["cpm_d_sha256"], pb_d_sha256=d[c]["pb_d_sha256"],
            params={k: MP[k] for k in ("calibration_m", "target_ratio", "accepted_min", "accepted_max", "m_cap")},
            B_at_calibration_m=B, claim_at_calibration_m=claim, ratio_at_calibration_m=ratio, derived_m=m,
            expected_b_over_claim=ratio * m ** 2, calibration_seed=dict(seed_rows_sha256="x")))


def write_prediction(r, bad_negative=False):
    import anndata as ad
    import scipy.sparse as sp
    rng = np.random.default_rng(9)
    parts, obs = [], []
    for cs in r.spec.contexts:
        n = sum(cs.output_cells.values())
        X = sp.random(n, len(GENES), density=0.002, random_state=rng, data_rvs=lambda k: rng.integers(1, 9, k)).tocsr()
        parts.append(X.astype(np.int32))
        obs.append(pd.DataFrame({"target_gene": [t for t in cs.targets for _ in range(cs.output_cells[t])],
                                 "context": cs.context_id}, index=[f"{cs.context_id}_{j}" for j in range(n)]))
    X = sp.vstack(parts, format="csr")
    if bad_negative:
        X.data[0] = -1
    pred = r.run_dir / "prediction.h5ad"
    ad.AnnData(X=X, obs=pd.concat(obs), var=pd.DataFrame(index=GENES)).write_h5ad(pred)
    s = sha256_file(pred)
    (r.run_dir / "prediction.sha256").write_text(s + "\n")
    (r.run_dir / "prediction.concat.json").write_text(json.dumps(dict(
        parts_sha256={c: "synthetic" for c in r.spec.context_ids}, prediction_sha256=s)))
    for c in r.spec.context_ids:
        (r.run_dir / f"calibration_{c}.result.json").write_text(json.dumps(dict(rendered_b_over_claim=0.95)))


# ---------------- T1-T10 ----------------
def test_T1_m_unresolved_valid_inputs_ready_for_dmat(env):
    r = env["runner"]
    g = r.gate()
    assert g["state"] == sg.READY_FOR_DMAT and any("m unresolved" in x for x in g["reasons"])
    assert {"pairs", "dmat_cpm", "dmat_pb", "prom", "nb50"} <= set(g["allowed"]) and "render" not in g["allowed"]
    jp, todo = r.dmat_job("cpm")
    assert jp is not None and jp.exists() and len(json.loads(jp.read_text())["contexts"]) == 3   # D job can be made
    jp.unlink()
    for phase in ("render", "calibrate"):
        with pytest.raises(sg.StageGateStop):                                                      # render job cannot
            r.render_argv(phase)


def test_T2_d_missing_no_calibration(env):
    with pytest.raises(sg.StageGateStop):
        env["runner"].require("calibrate")
    with pytest.raises(sg.StageGateStop):
        env["runner"].require("resolve")


def test_T3_d_complete_m_unresolved_ready_for_calibration(env):
    r = env["runner"]
    write_d_artifacts(r)
    g = r.gate()
    assert g["state"] == sg.READY_FOR_CALIBRATION, g["reasons"]
    assert all(v["ok"] for v in g["d_status"].values()) and any("m unresolved" in x for x in g["reasons"])
    assert "calibrate" in g["allowed"] and "render" not in g["allowed"]
    with pytest.raises(sg.StageGateStop):
        r.render_argv("render")


def test_T6_mock_guess_only_render_stops(env):
    r = env["runner"]
    assert "m_initial_guess_for_mock_only" in CFG["render"]          # the guess exists, no calibration artifact
    with pytest.raises(sg.StageGateStop):
        r.render_argv("render")
    art = env["tmp"] / "art.json"
    art.write_text(json.dumps({c: dict(d_cpm=str(r.node(cs, "nb50")[3] / "D_cpm_render.npy"),
                                       d_cpm_rows=str(r.node(cs, "nb50")[3] / "rows.json"),
                                       d_pb=str(r.node(cs, "nb50")[3] / "D_pb_render.npy"),
                                       d_pb_rows=str(r.node(cs, "nb50")[3] / "rows.json"))
                               for c, cs in zip(r.spec.context_ids, r.spec.contexts)}))
    out = env["tmp"] / "render_t6"
    p = subprocess.run([str(env["rp"].PY_CE), str(ROOT / "scripts/production/render_contexts.py"), "--root", str(ROOT),
                        "--spec", str(env["spec_path"]), "--config", str(CFG_PATH), "--artifacts", str(art),
                        "--run-dir", str(out), "--phase", "render"], capture_output=True, text=True)
    assert p.returncode == 5 and "M_POLICY" in p.stdout and not list(out.glob("part_*"))


def test_T4_calibration_valid_ready_for_render(env):
    r = env["runner"]
    write_calibrations(r)
    g = r.gate()
    assert g["state"] == sg.READY_FOR_CALIBRATION and any("resolved spec" in x for x in g["reasons"])
    assert r.run(["resolve"]) == 0
    g = r.gate()
    assert g["state"] == sg.READY_FOR_RENDER, g["reasons"]
    assert all(v["ok"] and v["m"] > 0 for v in g["calibration"].values()) and g["resolved"]["ok"]
    argv = [str(a) for a in r.render_argv("render")]
    assert "--resolved-spec" in argv and "--phase" in argv
    assert r.run(["resolve"]) == 0 and r.manifest["stages"]["resolve"]["written"] is False   # immutable, not rewritten


def test_T5_calibration_hash_mismatch_stops(env):
    r = env["runner"]
    p = r.run_dir / "calibration_E.json"
    orig = p.read_text()
    d = json.loads(orig)
    d["body"]["derived_m"] = 1.6
    p.write_text(json.dumps(d))
    try:
        g = r.gate()
        assert g["state"] == sg.FAIL and any("calibration artifact invalid for E" in x for x in g["reasons"])
        for st in ("calibrate", "resolve", "render", "prep"):
            with pytest.raises(sg.StageGateStop):
                r.require(st)
    finally:
        p.write_text(orig)
    assert r.gate()["state"] == sg.READY_FOR_RENDER


def test_T7_frozen_abc_m_in_final_spec_stops(env):
    import run_pipeline as rp
    abc = VAL.profile["m_initial"]
    with pytest.raises(mpol.MPolicyStop):
        official_final_spec(ROOT, "release", profile=dict(FINAL_PROFILE, m_initial=abc))
    ctxs = [dict(context_id=c, control_file=f"{MOCK_REL}/control_{c}.h5ad", targets=TARGETS, output_cells=CELLS)
            for c in ("D", "E", "F")]
    s = mock_final_spec(ROOT, GENES, ctxs, profile=dict(FINAL_PROFILE, m_initial=dict(zip("DEF", abc.values()))))
    sp = env["tmp"] / "abc_m.json"
    s.save(sp)
    r = rp.Runner(ROOT, sp, CFG_PATH, TAG + "_abc", cache_root=env["tmp"] / "cache_abc")
    try:
        assert r.run(["preflight", "pairs"]) != 0
        g = r.gate()
        assert g["state"] == sg.FAIL and not g["allowed"]
        assert "M_POLICY" in [p["code"] for p in r.manifest["stages"]["preflight"]["problems"]]
    finally:
        shutil.rmtree(r.run_dir, ignore_errors=True)


def test_T8_render_complete_without_validation_prep_stops(env):
    r = env["runner"]
    write_prediction(r)
    g = r.gate()
    assert g["state"] == sg.READY_FOR_RENDER and any("output validation" in x for x in g["reasons"])
    for st in ("prep", "prep_dry_run"):
        with pytest.raises(sg.StageGateStop):
            r.require(st)


def test_T9_output_validation_pass_ready_for_prep(env):
    r = env["runner"]
    write_prediction(r, bad_negative=True)
    assert r.run(["validate"]) == 2                                       # a negative count FAILs validation
    assert json.loads((r.run_dir / "output_validation.json").read_text())["checks"]["nonnegative"] is False
    assert r.gate()["state"] == sg.READY_FOR_RENDER
    write_prediction(r)
    assert r.run(["validate"]) == 0, r.manifest["stages"]["validate"]
    v = json.loads((r.run_dir / "output_validation.json").read_text())
    assert v["verdict"] == "PASS" and v["n_blocks"] == 9 and v["final_b_over_claim"] == {c: 0.95 for c in "DEF"}
    g = r.gate()
    assert g["state"] == sg.READY_FOR_PREP and {"prep_dry_run", "prep"} <= set(g["allowed"])
    mtime = (r.run_dir / "output_validation.json").stat().st_mtime_ns
    assert r.run(["validate"]) == 0 and (r.run_dir / "output_validation.json").stat().st_mtime_ns == mtime  # reused


def test_T10_prep_complete_no_automatic_submit(env):
    r = env["runner"]
    out_dir, vcc = r.prep_paths()
    out_dir.mkdir(parents=True, exist_ok=True)
    vcc.write_bytes(b"mock")
    s = sha256_file(vcc)
    Path(f"{vcc}.sha256").write_text(s + "\n")
    Path(f"{vcc}.record.json").write_text(json.dumps(dict(vcc_sha256=s)))
    g = r.gate()
    assert g["state"] == sg.COMPLETE and "submit" not in g["allowed"]
    assert not sg.allowed(sg.COMPLETE, "submit") and not sg.allowed(sg.COMPLETE, "upload")
    rp = env["rp"]
    assert not any("submit" in s for s in rp.ALL_STAGES) and not hasattr(rp.Runner, "stage_submit")
    src = (ROOT / "scripts/production/run_pipeline.py").read_text()
    assert "vcc submit" not in src and '"--submit"' not in src
    # the prep script refuses --submit for a mock_only / submit_allowed: false spec, before any prep or upload
    mock_spec = env["tmp"] / "mock_only_spec.json"
    s2 = mock_final_spec(ROOT, GENES, [dict(context_id=c, control_file=f"{MOCK_REL}/control_{c}.h5ad", targets=TARGETS,
                                             output_cells=CELLS) for c in ("D", "E", "F")])
    s2.extra = dict(mock_only=True, submit_allowed=False)
    s2.seal().save(mock_spec)
    p = subprocess.run(["bash", str(ROOT / "scripts/production/prep_and_submit.sh"), str(r.run_dir / "prediction.h5ad"),
                        str(env["tmp"] / "x.vcc"), str(mock_spec), "--submit", "name"], capture_output=True, text=True,
                       env={"PATH": "/usr/bin:/bin:" + str(Path.home() / ".local/bin")})
    assert p.returncode == 2 and "submit refused" in p.stderr and not (env["tmp"] / "x.vcc").exists()


def test_state_order_and_never_allowed():
    assert sg.ORDER == [sg.FAIL, sg.READY_FOR_DMAT, sg.READY_FOR_CALIBRATION, sg.READY_FOR_RENDER, sg.READY_FOR_PREP,
                        sg.COMPLETE]
    for st in sg.ORDER:
        assert not sg.allowed(st, "submit")
    assert not sg.allowed(sg.FAIL, "pairs") and sg.allowed(sg.READY_FOR_DMAT, "dmat_cpm")
    assert not sg.allowed(sg.READY_FOR_DMAT, "calibrate") and not sg.allowed(sg.READY_FOR_CALIBRATION, "render")
    assert not sg.allowed(sg.READY_FOR_RENDER, "prep") and sg.allowed(sg.READY_FOR_PREP, "prep")


def test_scope_journal_parsing():
    import run_pipeline as rp
    f = rp.Runner.parse_scope_journal
    a = f("Started x.scope - [systemd-run] python\nx.scope: Consumed 2h 15min 6.283s CPU time over 39min 14.680s wall "
          "clock time, 20.9G memory peak, 1G memory swap peak.")
    assert a["memory_peak_gib"] == pytest.approx(20.9) and a["swap_peak_gib"] == pytest.approx(1.0) and not a["oom"]
    b = f("x.scope: Consumed 13.437s CPU time over 12.663s wall clock time, 245.2M memory peak.")
    assert b["memory_peak_gib"] == pytest.approx(245.2 / 1024) and b["swap_peak_gib"] == 0.0
    c = f("x.scope: A process of this unit has been killed by the OOM killer.\nx.scope: Consumed 1s CPU time, 22.5G memory peak.")
    assert c["oom"] and c["memory_peak_gib"] == pytest.approx(22.5)
    d = f("Started x.scope")                         # no Consumed line: not measured, never reported as 0
    assert d["memory_peak_gib"] is None and d["swap_peak_gib"] is None
    # the real journal lookup needs the .scope suffix (a bare name is looked up as a .service)
    src = (ROOT / "scripts/production/run_pipeline.py").read_text()
    assert 'f"{unit}.scope"' in src
