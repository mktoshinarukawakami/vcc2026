"""Synthetic unit tests for linear_tensor_pb_v1 (no real data is touched).

(i)   exact recovery in planted low-rank worlds (tensor, rrr, ridge_stack/mean) + an independent
      brute-force check of the ridge_stack moment algebra;
(ii)  leakage canaries: held-out responses, test-target labels, val-target labels, an injected
      canary target -- fitted state must be bit-identical, held-out file read for controls only;
(iii) determinism: in-process and via the CLI (two subprocess runs -> identical array hashes).
Run:  /home/user/vcc/.venv/bin/python -m pytest -q test_linear_tensor_pb.py
"""
from __future__ import annotations

import copy
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import linear_tensor_pb as ltp  # noqa: E402

SMALL = {
    "mean": {"lam_shared": 1e-3, "mean_mode": "avg_fit", "t_chunk": 23, "g_chunk": 17},
    "ridge_stack": {"lam_shared": 1e-2, "lam_dev": 0.5, "lam_gene": 5.0, "t_chunk": 23, "g_chunk": 17},
    "rrr": {"r": 8, "k": 4, "lam": 1e-2, "sim_interaction": True, "t_chunk": 29},
    "tensor": {"r": 8, "k": 3, "lam_u": 1e-2, "lam_A": 1e-2, "context_map": "linear", "n_iter": 40, "t_chunk": 29},
}


def split_of(t: str) -> str:
    h = int(hashlib.sha256(t.encode()).hexdigest(), 16) % 4
    return "train" if h < 2 else ("val" if h == 2 else "test")


# ----------------------------------------------------------------------------------------------
# synthetic worlds
# ----------------------------------------------------------------------------------------------
def make_world(kind: str, seed: int = 0, G: int = 60, nT: int = 160, n_ctx: int = 5, r0: int = 4, k0: int = 3):
    rng = np.random.default_rng(seed)
    genes = [f"G{i:03d}" for i in range(G)]
    targets = [f"T{i:03d}" for i in range(nT)]
    sp = {t: split_of(t) for t in targets}
    ctxs = [f"c{i}" for i in range(n_ctx)]
    held, S = ctxs[-1], ctxs[:-1]
    ctrl = {c: rng.lognormal(2.0, 1.5, G) for c in ctxs}
    det = {c: np.ones(G, dtype=bool) for c in ctxs}
    pres = {c: np.ones(nT, dtype=bool) for c in ctxs}
    for i, t in enumerate(targets):  # val/test targets: random non-empty subset of the sources
        if sp[t] != "train":
            sub = rng.random(len(S)) < 0.6
            if not sub.any():
                sub[rng.integers(len(S))] = True
            for si, s in enumerate(S):
                pres[s][i] = bool(sub[si])
    Gl = np.linalg.qr(rng.standard_normal((G, r0)))[0]
    tr = np.array([sp[t] == "train" for t in targets])
    Y = {}
    if kind == "tensor":
        A = {c: rng.standard_normal((r0, k0)) for c in S}
        A[held] = sum(A[c] for c in S) / len(S)  # = kernel map with tau = 0
        u = rng.standard_normal((nT, k0))
        u -= u[tr].mean(0)
        for c in ctxs:
            Y[c] = 3.0 * (u @ A[c].T) @ Gl.T
    elif kind == "identical":
        mu = rng.standard_normal(G) * 0.5
        base = 2.0 * rng.standard_normal((nT, r0)) @ Gl.T + mu
        for c in ctxs:
            Y[c] = base.copy()
    elif kind == "noisy":
        u = rng.standard_normal((nT, k0)) * rng.lognormal(0, 0.7, (nT, 1))
        for c in ctxs:
            A = rng.standard_normal((r0, k0)) + 1.5
            Y[c] = (u @ A.T) @ Gl.T * 2.0 + rng.standard_normal(G) * 0.3 + rng.standard_normal((nT, G)) * 0.3
        det["c1"][[3, 7, 11]] = False
        det[held][[5]] = False
    else:
        raise ValueError(kind)
    ncells = {c: rng.integers(30, 400, nT) for c in ctxs}
    splits = {k: sorted(t for t in targets if sp[t] == k) for k in ("train", "val", "test")}
    return {"genes": genes, "targets": targets, "ctxs": ctxs, "held": held, "S": S, "ctrl": ctrl,
            "det": det, "pres": pres, "Y": Y, "ncells": ncells, "splits": splits, "gene_mask": None}


def write_world(w: dict, d: Path, compress: bool = False) -> Path:
    d.mkdir(parents=True, exist_ok=True)
    for c in w["ctxs"]:
        idx = np.flatnonzero(w["pres"][c])
        lfc = w["Y"][c][idx].astype(np.float32).copy()
        lfc[:, ~w["det"][c]] = np.nan
        ctrl = w["ctrl"][c]
        dcpm = ((ctrl + 1.0) * (np.exp2(np.clip(lfc.astype(np.float64), -30, 30)) - 1.0)).astype(np.float32)
        (np.savez_compressed if compress else np.savez)(
            d / f"{c}.npz", targets=np.array([w["targets"][i] for i in idx]), genes=np.array(w["genes"]),
            lfc=lfc, dcpm=dcpm, ctrl_cpm=ctrl.astype(np.float32), detected=w["det"][c],
            n_cells=np.asarray(w["ncells"][c][idx], dtype=np.int64))
    man = {"folds": [{"name": "F1", "held_out_context": w["held"], "train_contexts": w["S"]}],
           "targets": w["splits"], "gene_mask": w["gene_mask"]}
    mp = d / "manifest.json"
    mp.write_text(json.dumps(man))
    return mp


def truth_rows(w, targets):
    pos = {t: i for i, t in enumerate(w["targets"])}
    return w["Y"][w["held"]][[pos[t] for t in targets]]


def run(mp, family, params, predict=("val", "test")):
    ltp.audit_reset()
    return ltp.run_fit_predict(mp.parent, mp, "F1", family, params, predict, None, hash_inputs=False)


# ----------------------------------------------------------------------------------------------
# (i) exact recovery
# ----------------------------------------------------------------------------------------------
def test_tensor_planted_exact_recovery(tmp_path):
    w = make_world("tensor", seed=1)
    mp = write_world(w, tmp_path / "w")
    for cmap in ("kernel",):
        prm = {"r": 4, "k": 3, "lam_u": 1e-12, "lam_A": 1e-12, "context_map": cmap, "tau": 0.0, "proj_ridge": 1e-12,
               "mean_mode": "zero", "n_iter": 3000, "tol": 1e-15}
        res, meta, model, _ = run(mp, "tensor", prm, ("test",))
        Yt = truth_rows(w, list(res["targets"]))
        err = np.abs(res["lfc"] - Yt).max() / np.abs(Yt).max()
        assert err < 1e-5, (cmap, err, model.info)
        assert meta["n_query_without_any_source"] == 0


def test_rrr_planted_exact_recovery(tmp_path):
    w = make_world("identical", seed=2)
    mp = write_world(w, tmp_path / "w")
    prm = {"r": 4, "k": 4, "lam": 1e-10, "rho": 1.0, "mean_mode": "avg", "proj_ridge": 1e-12}
    res, _, _, _ = run(mp, "rrr", prm, ("val", "test"))
    Yt = truth_rows(w, list(res["targets"]))
    assert np.abs(res["lfc"] - Yt).max() / np.abs(Yt).max() < 1e-5


@pytest.mark.parametrize("family,prm", [
    ("mean", {"lam_shared": 1e-12, "mean_mode": "avg"}),
    ("ridge_stack", {"gene_features": ["bias"], "target_features": ["one"], "lam_shared": 1e-12,
                     "lam_dev": None, "mean_mode": "avg"}),
])
def test_ridge_stack_planted_exact_recovery(tmp_path, family, prm):
    w = make_world("identical", seed=3)
    mp = write_world(w, tmp_path / "w")
    res, _, model, _ = run(mp, family, prm, ("val", "test"))
    Yt = truth_rows(w, list(res["targets"]))
    assert np.abs(res["lfc"] - Yt).max() / np.abs(Yt).max() < 1e-5
    assert abs(model.state["theta"].ravel()[0] - 1.0) < 1e-6


def test_ridge_stack_moments_match_bruteforce(tmp_path):
    """Moment-based normal equations == explicit (task, target, gene)-row design; theta == an
    independent augmented-lstsq ridge; per-gene delta == explicit per-gene ridge."""
    w = make_world("noisy", seed=4, G=24, nT=90)
    mp = write_world(w, tmp_path / "w")
    man = ltp.load_manifest(mp)
    prob = ltp.FoldProblem(mp.parent, man, man["folds"][0], query_splits=("val",))
    view = prob.view(prob.labels)
    gf, tf = ["bias", "expr_tgt", "expr_src", "expr_absdiff", "ctx_sim"], ["one", "energy", "ncells"]
    lam_sh, lam_dev, lam_g, rho = 0.1, 0.5, 2.0, 0.5
    model = ltp.RidgeStack(gene_features=gf, target_features=tf, lam_shared=lam_sh, lam_dev=lam_dev,
                           lam_gene=lam_g, rho=rho, t_chunk=7, g_chunk=5).fit(view)
    S, nS, na, nb = prob.S, len(prob.S), len(gf), len(tf)
    tstats = {s: ltp._target_stats(view, s) for s in S}
    Xr, yr, wr, task_of, gene_of, xraw = [], [], [], [], [], []
    for c in S:
        labs = view.targets_of(c)
        A = prob.gene_feature_stack(c, gf)
        good = [t for t in labs if any(s != c and t in prob.src[s]["row"] for s in S)]
        for t in good:
            avail = [s for s in S if s != c and t in prob.src[s]["row"]]
            y = prob.src[c]["Z"][prob.src[c]["row"][t]].astype(np.float64)
            tfv = {}
            for s in avail:
                zs = prob.src[s]["Z"][prob.src[s]["row"][t]][None, :]
                nc = np.array([prob.src[s]["ncells"][prob.src[s]["row"][t]]])
                tfv[s] = ltp._target_feature_values(zs, nc, tstats[s], int(prob.src[s]["det"].sum()))[0]
            for g in range(len(prob.gidx)):
                if not prob.src[c]["det"][g]:
                    continue
                col = np.zeros((nS, na, nb))
                xr = np.zeros(nS)
                nav = sum(bool(prob.src[s]["det"][g]) for s in avail)  # sources with t AND gene g
                fac = nav ** (-rho) if nav > 0 else 0.0
                for si, s in enumerate(S):
                    if s in avail:
                        x = float(prob.src[s]["Z"][prob.src[s]["row"][t], g]) * fac
                        col[si] = np.outer(A[si, :, g], tfv[s]) * x
                        xr[si] = x
                Xr.append(col.ravel()); yr.append(y[g]); wr.append(1.0 / len(good))
                task_of.append(c); gene_of.append(g); xraw.append(xr)
    X, y, wv, xraw, gene_of = np.array(Xr), np.array(yr), np.array(wr), np.array(xraw), np.array(gene_of)
    XtX_bf, XtY_bf = X.T @ (wv[:, None] * X), X.T @ (wv * y)
    moms = [ltp.m1_task_moments(view, c, tstats, rho, 7, 5) for c in S]
    As = [prob.gene_feature_stack(c, gf) for c in S]
    XtX, XtY = ltp.m1_normal_equations(moms, As, [0, 1, 2], nS)
    assert np.allclose(XtX, XtX_bf, rtol=1e-9, atol=1e-9 * np.abs(XtX_bf).max())
    assert np.allclose(XtY, XtY_bf, rtol=1e-9, atol=1e-9 * np.abs(XtY_bf).max())
    # independent ridge: augmented least squares on the explicit design
    K = na * nb
    E = np.hstack([np.tile(np.eye(K), (nS, 1)), np.eye(nS * K)])
    scale = np.trace(XtX_bf) / (nS * K)
    pen = np.concatenate([np.full(K, lam_sh), np.full(nS * K, lam_dev)]) * scale
    Xa = np.vstack([np.sqrt(wv)[:, None] * (X @ E), np.diag(np.sqrt(pen))])
    ya = np.concatenate([np.sqrt(wv) * y, np.zeros(E.shape[1])])
    theta_bf = (E @ np.linalg.lstsq(Xa, ya, rcond=None)[0]).reshape(nS, na, nb)
    assert np.allclose(model.state["theta"], theta_bf, rtol=1e-7, atol=1e-9)
    # per-gene residual ridge
    resid = y - X @ theta_bf.ravel()
    delta_bf = np.zeros((nS, len(prob.gidx)))
    for g in range(len(prob.gidx)):
        sel = gene_of == g
        if not sel.any():
            continue
        Dg, rg, wg = xraw[sel], resid[sel], wv[sel]
        H = Dg.T @ (wg[:, None] * Dg)
        sc = np.trace(H) / nS
        sc = sc if sc > 0 else 1.0
        delta_bf[:, g] = np.linalg.solve(H + lam_g * sc * np.eye(nS), Dg.T @ (wg * rg))
    assert np.allclose(model.state["delta"], delta_bf, rtol=1e-6, atol=1e-9)


# ----------------------------------------------------------------------------------------------
# (ii) leakage canaries
# ----------------------------------------------------------------------------------------------
def _sub(res, names):
    pos = {t: i for i, t in enumerate(res["targets"])}
    return res["lfc"][[pos[t] for t in names]]


@pytest.mark.parametrize("family", ltp.FAMILIES)
def test_leakage_canaries(tmp_path, family):
    w = make_world("noisy", seed=5)
    prm = SMALL[family]
    val, test = w["splits"]["val"], w["splits"]["test"]
    mp0 = write_world(w, tmp_path / "base")
    res0, meta0, m0, _ = run(mp0, family, prm)
    # held-out file: controls only
    assert set(meta0["held_out_members_read"]) <= ltp.CONTROL_MEMBERS
    assert meta0["n_nonfinite_outputs"] == 0

    # (a) every response of the held-out context replaced by NaN: nothing changes
    wa = copy.deepcopy(w)
    wa["Y"][w["held"]][:] = np.nan
    resa, metaa, ma, _ = run(write_world(wa, tmp_path / "a"), family, prm)
    assert ma.fingerprint() == m0.fingerprint()
    assert np.array_equal(resa["lfc"], res0["lfc"]) and np.array_equal(resa["dcpm"], res0["dcpm"])

    # (b) test-target rows corrupted in every TRAINING context (they are inputs only):
    #     fitted state + label stats identical, val predictions identical, test predictions move
    wb = copy.deepcopy(w)
    ti = [w["targets"].index(t) for t in test]
    rng = np.random.default_rng(99)
    for s in w["S"]:
        wb["Y"][s][ti] += 7.0 * rng.standard_normal((len(ti), len(w["genes"])))
    resb, metab, mb, _ = run(write_world(wb, tmp_path / "b"), family, prm)
    assert mb.fingerprint() == m0.fingerprint()
    assert metab["label_fingerprint"] == meta0["label_fingerprint"]
    assert np.array_equal(_sub(resb, val), _sub(res0, val))
    assert not np.array_equal(_sub(resb, test), _sub(res0, test))  # canary is live

    # (c) val-target rows corrupted everywhere: test-only predictions and state identical
    res0t, _, m0t, _ = run(mp0, family, prm, ("test",))
    wc = copy.deepcopy(w)
    vi = [w["targets"].index(t) for t in val]
    for c in w["ctxs"]:
        wc["Y"][c][vi] = 1e3
    resc, _, mc, _ = run(write_world(wc, tmp_path / "c"), family, prm, ("test",))
    assert mc.fingerprint() == m0t.fingerprint() == m0.fingerprint()
    assert np.array_equal(resc["lfc"], res0t["lfc"])

    # (d) an injected canary target in the TEST split with extreme responses everywhere
    wd = copy.deepcopy(w)
    wd["targets"] = w["targets"] + ["ZZLEAKCANARY"]
    for c in w["ctxs"]:
        wd["Y"][c] = np.vstack([w["Y"][c], np.full((1, len(w["genes"])), 15.0)])
        wd["pres"][c] = np.append(w["pres"][c], True)
        wd["ncells"][c] = np.append(w["ncells"][c], 5)
    wd["splits"] = {**w["splits"], "test": sorted(w["splits"]["test"] + ["ZZLEAKCANARY"])}
    resd, _, md, _ = run(write_world(wd, tmp_path / "d"), family, prm)
    assert md.fingerprint() == m0.fingerprint()
    assert "ZZLEAKCANARY" in list(resd["targets"])
    keep = [t for t in res0["targets"]]
    assert np.array_equal(_sub(resd, keep), res0["lfc"])


def test_canary_detects_injected_leak(tmp_path, monkeypatch):
    """Mutation test: a deliberately leaky view (query rows visible to fit) MUST flip the canary."""
    w = make_world("noisy", seed=5)
    mp0 = write_world(w, tmp_path / "base")
    wb = copy.deepcopy(w)
    ti = [w["targets"].index(t) for t in w["splits"]["test"]]
    for s in w["S"]:
        wb["Y"][s][ti] += 7.0
    mpb = write_world(wb, tmp_path / "b")
    orig = ltp.FoldProblem.view
    monkeypatch.setattr(ltp.FoldProblem, "view", lambda self, allowed: orig(self, self.labels | self.queries))
    for family in ltp.FAMILIES:
        _, _, m0, _ = run(mp0, family, SMALL[family])
        _, _, mb, _ = run(mpb, family, SMALL[family])
        assert mb.fingerprint() != m0.fingerprint(), family


def test_view_and_eval_guards(tmp_path):
    w = make_world("noisy", seed=6)
    mp = write_world(w, tmp_path / "w")
    man = ltp.load_manifest(mp)
    prob = ltp.FoldProblem(mp.parent, man, man["folds"][0], query_splits=("val",))
    fitv = prob.view(prob.labels)
    with pytest.raises(ltp.LeakageError):
        fitv.get(w["S"][0], [w["splits"]["val"][0]])
    with pytest.raises(ltp.LeakageError):
        ltp.load_eval_labels(mp.parent, man, w["held"], prob.gidx, "test")
    bad = json.loads(mp.read_text())
    bad["targets"]["val"] = bad["targets"]["val"] + [bad["targets"]["test"][0]]
    (tmp_path / "bad.json").write_text(json.dumps(bad))
    with pytest.raises(ltp.LeakageError):
        ltp.load_manifest(tmp_path / "bad.json")
    bad2 = json.loads(mp.read_text())
    bad2["folds"][0]["train_contexts"] = bad2["folds"][0]["train_contexts"] + [w["held"]]
    (tmp_path / "bad2.json").write_text(json.dumps(bad2))
    with pytest.raises(ltp.LeakageError):
        ltp.load_manifest(tmp_path / "bad2.json")


def test_select_never_reads_test_rows_of_held(tmp_path):
    """Held-out TEST rows set to NaN at detected genes (a contract violation that would raise if
    read); selection over a tiny grid must still run and only val rows are scored."""
    w = make_world("noisy", seed=7)
    ti = [w["targets"].index(t) for t in w["splits"]["test"]]
    w["Y"][w["held"]][ti] = np.nan
    mp = write_world(w, tmp_path / "w")
    grid = {"mean": [{"mean_mode": ["zero", "avg"]}], "rrr": [{"r": 6, "k": [2, 4]}],
            "tensor": [{"r": 6, "k": 2, "n_iter": 10}],
            "ridge_stack": [{"lam_dev": [None, 1.0], "gene_features": ["bias", "expr_tgt"]}]}
    sel = ltp.run_select(mp.parent, mp, grid, tmp_path / "sel")
    assert sel["n_configs_complete"] == 7 and sel["winner"] is not None
    assert (tmp_path / "sel" / "selection.json").exists()


# ----------------------------------------------------------------------------------------------
# (iii) determinism + output contract
# ----------------------------------------------------------------------------------------------
@pytest.mark.parametrize("family", ltp.FAMILIES)
def test_determinism_in_process(tmp_path, family):
    w = make_world("noisy", seed=8)
    mp = write_world(w, tmp_path / "w")
    r1, m1, a1, _ = run(mp, family, SMALL[family])
    r2, m2, a2, _ = run(mp, family, SMALL[family])
    assert m1["array_sha256"] == m2["array_sha256"]
    assert a1.fingerprint() == a2.fingerprint()


def test_determinism_cli(tmp_path):
    w = make_world("noisy", seed=9)
    mp = write_world(w, tmp_path / "w", compress=True)
    hashes = []
    for i in range(2):
        out = tmp_path / f"run{i}" / "pred"
        cmd = [sys.executable, str(HERE / "linear_tensor_pb.py"), "fit-predict", "--pb-dir", str(mp.parent),
               "--manifest", str(mp), "--fold", "F1", "--model", "tensor", "--params",
               json.dumps(SMALL["tensor"]), "--predict", "val+test", "--out", str(out)]
        subprocess.run(cmd, check=True, capture_output=True)
        meta = json.loads(Path(str(out) + ".meta.json").read_text())
        hashes.append((meta["array_sha256"], meta["model_fingerprint"], meta["input_sha256"]))
        with np.load(str(out) + ".npz", allow_pickle=False) as f:
            assert ltp.sha256_array(f["lfc"]) == meta["array_sha256"]["lfc"]
    assert hashes[0] == hashes[1]


def test_output_contract_and_transforms(tmp_path):
    w = make_world("noisy", seed=10)
    w["gene_mask"] = [g for i, g in enumerate(w["genes"]) if i % 3 != 0]
    mp = write_world(w, tmp_path / "w")
    for prm in ({**SMALL["ridge_stack"], "kappa": 0.25}, {**SMALL["rrr"], "response": "dcpm"},
                {**SMALL["tensor"], "kappa": 0.5, "context_map": "kernel", "tau": 5.0}):
        fam = "ridge_stack" if "lam_dev" in prm else ("rrr" if "lam" in prm else "tensor")
        res, meta, _, prob = run(mp, fam, prm)
        assert list(res["genes"]) == w["genes"]
        assert res["lfc"].shape == (len(res["targets"]), len(w["genes"]))
        assert np.isfinite(res["lfc"]).all() and np.isfinite(res["dcpm"]).all()
        gm = np.array([g in set(w["gene_mask"]) for g in w["genes"]])
        assert np.array_equal(res["pred_mask"], gm)
        assert not res["lfc"][:, ~gm].any() and not res["dcpm"][:, ~gm].any()
        x = w["ctrl"][w["held"]].astype(np.float32).astype(np.float64)[gm]
        if prm.get("response", "lfc") == "lfc":
            back = (x + 1.0) * (np.exp2(res["lfc"][:, gm].astype(np.float64)) - 1.0)
            assert np.allclose(back, res["dcpm"][:, gm], rtol=1e-4, atol=1e-3)
        assert set(meta["held_out_members_read"]) <= ltp.CONTROL_MEMBERS


def test_npz_rows_streaming_matches_full_load(tmp_path):
    rng = np.random.default_rng(11)
    A = rng.standard_normal((257, 33)).astype(np.float32)
    rows, cols = np.array([0, 5, 6, 100, 255, 256]), np.array([1, 4, 30])
    for comp in (False, True):
        p = tmp_path / f"a{int(comp)}.npz"
        (np.savez_compressed if comp else np.savez)(p, lfc=A)
        got = ltp.npz_rows(p, "lfc", rows, cols, chunk_bytes=33 * 4 * 3)
        assert np.array_equal(got, A[rows][:, cols])


def test_production_manifest_treats_panel_as_test(tmp_path):
    w = make_world("noisy", seed=12)
    mp = write_world(w, tmp_path / "w")
    panel = w["targets"][:20]
    pm = tmp_path / "w" / "prod.json"
    man = ltp.make_production_manifest(mp.parent, w["held"], w["S"], panel, pm)
    assert set(panel) == set(man["targets"]["test"]) and not set(panel) & set(man["targets"]["train"])
    ltp.audit_reset()
    res, meta, _, _ = ltp.run_fit_predict(mp.parent, pm, "PROD", "ridge_stack", SMALL["ridge_stack"],
                                          ("test",), None, hash_inputs=False)
    assert sorted(res["targets"]) == sorted(panel)
    assert set(meta["held_out_members_read"]) <= ltp.CONTROL_MEMBERS
