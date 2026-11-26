#!/usr/bin/env python3
"""A2 phase 2 -- sealed evaluation of linear_tensor_pb with A4's harness (a4-sealed-v1), read-only import.

Stages (each run under `systemd-run --user --scope --quiet -p MemoryMax=6G -p MemorySwapMax=2G`):
  prep-cache   uncompressed (ZIP_STORED) copies of the deflated A3 npz files in _tmp_uncompressed/, member CRC-32 +
               size verified against the originals (whose SHA-256 is verified against the frozen manifest), so that
               A4's own `npz_member_memmap` memory-maps lfc/dcpm (CLAUDE.md R5; no full load).
  select-task  nested model selection on ONE inner task (outer fold f, inner held-out input context c'): sources =
               f's train contexts minus c's cell-line group, labels = train split, scored on VAL targets of c'
               (an INPUT context of f -- A4 PROTOCOL sec. 3/5: held-out-context truth is never used for selection).
               Metrics = A4's own functions under A4's gate amplitude rule (rows rescaled to the inner Safe-analog
               norms, rendered on c's control).
  freeze       per outer fold: winner (all families pooled) + best config per family, by the pre-registered rank
               rule (linear_tensor_pb.choose_config) over f's inner tasks -> selection_frozen.json (+ .sha256).
               Written BEFORE any held-out (outer) metric is computed.
  decide       A4 `evaluate.sealed_decision` (alpha on VAL, gates on TEST) for a frozen candidate.
  report       SEALED_RESULTS.md + sealed_results.json.
"""
from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

import argparse  # noqa: E402
import gc  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import shutil  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import zipfile  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
ROUND = HERE.parent
A4DIR = ROUND / "A4_sealed"
sys.path.insert(0, str(A4DIR))
sys.path.insert(0, str(HERE))
from a4sealed import data as A4D  # noqa: E402
from a4sealed import evaluate as A4E  # noqa: E402
from a4sealed import gates as A4G  # noqa: E402
from a4sealed import metrics as A4M  # noqa: E402
from a4sealed import predictors as A4P  # noqa: E402
import linear_tensor_pb as ltp  # noqa: E402

MANIFEST = A4DIR / "split_manifest.json"
FROZEN_MANIFEST_SHA = "22a4950e50a282fd0e018384212621f3293d69add5606bad3301571e3929ad60"
CACHE_DIR = HERE / "_tmp_uncompressed"
WORK = HERE / "work"
GRID = HERE / "grid_v1a.json"
OUT = HERE                        # selection_frozen.json lives here
PROBLEM_KEYS = ("kd_gate",)
SEL_METRICS = (("centered_cosine", +1), ("strong_quartile_cosine", +1), ("top100_sign", +1), ("mse_proxy", -1))
INNER_MAX_QUERIES = 1000          # deterministic hash subsample of inner VAL targets (pre-declared)
CANDIDATES = ("best", "mean", "ridge_stack", "rrr", "tensor")


def jdump(o, path):
    Path(path).write_text(json.dumps(o, indent=1, sort_keys=True, default=_js))


def _js(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (set, frozenset)):
        return sorted(map(str, o))
    if isinstance(o, tuple):
        return list(o)
    return str(o)


def canon_sha(obj) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=_js).encode()).hexdigest()


# ------------------------------------------------------------------------------------------------ data
def load_manifest() -> dict:
    man = A4E.load_manifest(MANIFEST)                       # verifies the frozen .sha256 (A4)
    if FROZEN_MANIFEST_SHA is not None and ltp.sha256_file(MANIFEST) != FROZEN_MANIFEST_SHA:
        raise RuntimeError("split_manifest.json is not the frozen version given by the Coordinator")
    return man


def ensure_stored_copy(src: Path, dst: Path) -> dict:
    with zipfile.ZipFile(src) as zs:
        want = {i.filename: (i.CRC, i.file_size) for i in zs.infolist()}
    if dst.exists():
        with zipfile.ZipFile(dst) as zd:
            have = {i.filename: (i.CRC, i.file_size) for i in zd.infolist()}
            stored = all(i.compress_type == zipfile.ZIP_STORED for i in zd.infolist())
        if have == want and stored:
            return {"reused": True, "members": len(want)}
        dst.unlink()
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(dst.name + ".part")
    with zipfile.ZipFile(src) as zs, zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_STORED,
                                                     allowZip64=True) as zd:
        for info in zs.infolist():
            with zs.open(info) as fi, zd.open(info.filename, "w", force_zip64=True) as fo:
                shutil.copyfileobj(fi, fo, 64 << 20)        # zipfile verifies the source CRC at EOF
    with zipfile.ZipFile(tmp) as zd:
        have = {i.filename: (i.CRC, i.file_size) for i in zd.infolist()}
    if have != want:
        tmp.unlink()
        raise RuntimeError(f"{src}: stored copy CRC/size mismatch")
    tmp.rename(dst)
    return {"reused": False, "members": len(want)}


def load_contexts_mm(man: dict, validate: bool = True, verify_sha: bool = True) -> dict:
    out = {}
    for c in man["inputs"]["contexts"]:
        src = Path(c["npz"])
        if verify_sha and ltp.sha256_file(src) != c["npz_sha256"]:
            raise RuntimeError(f"{c['context_id']}: npz changed since the manifest was frozen")
        dst = CACHE_DIR / f"{c['context_id']}.npz"
        ensure_stored_copy(src, dst)
        cd = A4D.load_context_npz(dst, c["context_id"], c["cell_line"], c["dataset_id"], man["genes"],
                                  input_sha256=c["npz_sha256"], mmap=True, validate=validate)
        if not (isinstance(cd.lfc, np.memmap) and isinstance(cd.dcpm, np.memmap)):
            raise RuntimeError(f"{c['context_id']}: lfc/dcpm not memory-mapped")
        out[c["context_id"]] = cd
    return out


def manifest_mask(man) -> np.ndarray:
    return A4D.manifest_gene_mask(man, len(man["genes"]))


# ------------------------------------------------------------------------------------------- candidate
def split_params(params: dict):
    return ({k: params[k] for k in PROBLEM_KEYS if k in params},
            {k: v for k, v in params.items() if k not in PROBLEM_KEYS})


def build_problem(inputs, params: dict):
    pk, mp = split_params(params)
    full = {**ltp.COMMON_DEFAULTS, **mp}
    return ltp.FoldProblem.from_fold_inputs(inputs, response=full["response"], kappa=float(full["kappa"]),
                                            kd_gate=pk.get("kd_gate"), gene_set="heldout_detected"), mp


def to_full_D(prob, inputs, targets, lfc) -> np.ndarray:
    """Prediction rows in inputs.query_targets order on the full 18,533 axis; genes outside the model's gene set
    (undetected in the held-out control) are 0; own gene -> 0 (as Safe / production remap)."""
    pos = {t: i for i, t in enumerate(targets)}
    q = list(inputs.query_targets)
    genes = np.asarray(inputs.genes).astype(str)
    D = np.zeros((len(q), len(genes)), dtype=np.float64)
    D[:, prob.gidx] = lfc[[pos[t] for t in q]]
    gpos = {g: i for i, g in enumerate(genes)}
    for i, t in enumerate(q):
        j = gpos.get(str(t))
        if j is not None:
            D[i, j] = 0.0
    return D


def run_model(prob, family, model_params, inputs):
    model, targets, lfc, _, nsrc = ltp.fit_and_predict(prob, family, model_params)
    D = to_full_D(prob, inputs, targets, lfc)
    info = {"family": family, "model_fingerprint": model.fingerprint(), "label_fingerprint": prob.label_fingerprint(),
            "n_query": len(targets), "n_query_without_source": int((nsrc == 0).sum()),
            "model_info": model.info, "log": prob.log}
    return D, info


class A2Candidate:
    """A4 candidate interface: predict(FoldInputs) -> Prediction; declares every training-label row it can read."""

    def __init__(self, family, params, name=None):
        self.family, self.params = family, dict(params)
        self.name = name or f"A2_{family}"
        self.fits = []

    def predict(self, inputs):
        t0 = time.time()
        prob, mp = build_problem(inputs, self.params)
        D, info = run_model(prob, self.family, mp, inputs)
        labels = prob.view(prob.labels).label_pairs()
        info.update({"fold_id": inputs.fold_id, "n_label_pairs_declared": len(labels),
                     "runtime_s": round(time.time() - t0, 1), "params_sha256": canon_sha(self.params)})
        self.fits.append(info)
        del prob
        gc.collect()
        return A4D.Prediction(list(inputs.query_targets), inputs.genes, D, labels, info)


class FrozenCandidate:
    """Per-fold config from selection_frozen.json (nested selection: config_f never saw fold f's held-out truth)."""

    def __init__(self, sel: dict, which: str):
        self.sel, self.which, self.name, self.fits = sel, which, f"A2_{which}", []

    def entry(self, fold_id):
        f = self.sel["folds"][fold_id]
        return f["winner"] if self.which == "best" else f["per_family"][self.which]

    def predict(self, inputs):
        e = self.entry(inputs.fold_id)
        if canon_sha(e["params"]) != e["params_sha256"]:
            raise RuntimeError("frozen params hash mismatch")
        c = A2Candidate(e["family"], e["params"])
        p = c.predict(inputs)
        p.info.update({"config_id": e["config_id"], "split_query_n": len(inputs.query_targets)})
        self.fits.append(p.info)
        return p


# ------------------------------------------------------------------------------------- nested selection
def inner_tasks(man) -> list:
    ev = {c["context_id"] for c in man["inputs"]["contexts"] if c.get("evaluable")}
    out = []
    for f in man["folds"]:
        for c in f["train_contexts"]:
            if c in ev:
                out.append((f["fold_id"], c))
    return out


def inner_inputs(man, contexts, fold_id, inner_held):
    fold = [f for f in man["folds"] if f["fold_id"] == fold_id][0]
    ho = contexts[inner_held]
    excl = {contexts[fold["held_out_context"]].group, ho.group}
    sources = {c: contexts[c] for c in fold["train_contexts"] if contexts[c].group not in excl}
    val = set(man["targets"]["val"])
    q = [t for t in ho.targets.tolist() if t in val and int(ho.n_cells[ho.row(t)]) >= 25
         and any(cd.has(t) for cd in sources.values())]
    q = sorted(q, key=lambda t: hashlib.sha256(("A2inner|" + t).encode()).hexdigest())[:INNER_MAX_QUERIES]
    heldout = A4D.HeldOutControl(ho.context_id, ho.cell_line, ho.ctrl_cpm.copy(), ho.detected.copy(), {})
    return A4D.FoldInputs(f"{fold_id}/{inner_held}", np.asarray(man["genes"]).astype(str), sources, heldout, q,
                          frozenset(man["targets"]["train"]), frozenset(man["targets"]["val"]), manifest_mask(man))


def sel_metrics(D, ref, inputs, Te, feat) -> dict:
    """Exactly A4 evaluate_fold's path (nan_to_num -> rescale to ref norms -> analytic render) for the 4 selection
    metrics, using A4's metric functions."""
    Dm = A4G.rescale_rows(np.nan_to_num(np.asarray(D, dtype=np.float64), nan=0.0, posinf=0.0, neginf=0.0), ref)
    Pe = A4D.to_eval_space_pred(Dm, inputs.heldout.ctrl_cpm)
    cc = A4M.centered_cosine(Pe, Te, feat)
    sq = A4M.strong_quartile_index(Te, feat)
    sg = A4M.topk_sign_agreement(Pe, Te, feat, centered=True)
    ms = A4M.mse_proxy(Pe, Te, feat, "optimal")
    return {"centered_cosine": float(np.median(cc)), "strong_quartile_cosine": float(np.median(cc[sq])),
            "top100_sign": float(np.nanmedian(sg)), "mse_proxy": float(ms["mse"]), "ew_cosine": float(ms["ew_cosine"]),
            "n_targets": int(len(cc)), "nonfinite": A4M.nonfinite_count(D)}


def cmd_select_task(fold_id, inner_held, families=None, limit=None, verify_sha=True):
    import fcntl
    (WORK / "select").mkdir(parents=True, exist_ok=True)
    lock = open(WORK / "select" / f"{fold_id}__{inner_held}.lock", "w")
    try:                                                  # one writer per task (parallel workers); no compute change
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        print(f"{fold_id}/{inner_held}: locked by another worker, skipped")
        return None
    pre = WORK / "select" / f"{fold_id}__{inner_held}.jsonl"
    want = {c["config_id"] for c in ltp.expand_grid(json.loads(GRID.read_text()))
            if not families or c["family"] in families}
    if pre.exists() and not limit:
        have = {json.loads(ln)["config_id"] for ln in pre.read_text().splitlines()}
        if want <= have and "safe_analog_v0" in have:
            print(f"{fold_id}/{inner_held}: complete, skipped")
            return pre
    man = load_manifest()
    contexts = load_contexts_mm(man, validate=False, verify_sha=verify_sha)
    inputs = inner_inputs(man, contexts, fold_id, inner_held)
    test = set(man["targets"]["test"])
    out = WORK / "select" / f"{fold_id}__{inner_held}.jsonl"
    out.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if out.exists():
        for ln in out.read_text().splitlines():
            r = json.loads(ln)
            done.add(r["config_id"])
    fh = open(out, "a")
    task = f"{fold_id}/{inner_held}"
    ho = contexts[inner_held]
    q = list(inputs.query_targets)
    Te = A4D.to_eval_space_truth(ho, q)
    feat, _ = A4M.build_feature_masks(manifest_mask(man), np.asarray(man["genes"]).astype(str), q)
    feat &= np.isfinite(Te)
    Te = np.nan_to_num(Te, nan=0.0)
    ps = A4P.SafeAnalogV0().predict(inputs)
    ref = np.linalg.norm(ps.lfc, axis=1)
    if "safe_analog_v0" not in done:
        fh.write(json.dumps({"task": task, "config_id": "safe_analog_v0", "family": "reference", "params": {},
                             "metrics": sel_metrics(ps.lfc, ref, inputs, Te, feat), "sources": sorted(inputs.sources),
                             "n_queries": len(q)}, sort_keys=True, default=_js) + "\n")
        fh.flush()
    del ps
    gc.collect()
    configs = ltp.expand_grid(json.loads(GRID.read_text()))
    if families:
        configs = [c for c in configs if c["family"] in families]
    if limit:
        configs = configs[:limit]
    groups = {}
    for c in configs:
        pk, mp = split_params(c["params"])
        full = {**ltp.COMMON_DEFAULTS, **mp}
        groups.setdefault((full["response"], float(full["kappa"]), pk.get("kd_gate")), []).append(c)
    for key in sorted(groups, key=lambda k: (k[0], k[1], -99 if k[2] is None else k[2])):
        todo = [c for c in groups[key] if c["config_id"] not in done]
        if not todo:
            continue
        prob, _ = build_problem(inputs, todo[0]["params"])
        lab = prob.view(prob.labels).label_pairs()
        leak = sum(1 for _, t in lab if t in test or t in inputs.validation_targets)
        if leak:
            raise ltp.LeakageError(f"{task}: {leak} val/test label pairs")
        for c in sorted(todo, key=lambda c: (c["family"], json.dumps(c["params"], sort_keys=True))):
            t1 = time.time()
            _, mp = split_params(c["params"])
            D, info = run_model(prob, c["family"], mp, inputs)
            row = {"task": task, "config_id": c["config_id"], "family": c["family"], "params": c["params"],
                   "metrics": sel_metrics(D, ref, inputs, Te, feat), "model_fingerprint": info["model_fingerprint"],
                   "n_query_without_source": info["n_query_without_source"], "label_leak_pairs": leak,
                   "runtime_s": round(time.time() - t1, 2)}
            fh.write(json.dumps(row, sort_keys=True, default=_js) + "\n")
            fh.flush()
            del D
        del prob
        gc.collect()
    fh.close()
    return out


def cmd_freeze():
    man = load_manifest()
    tasks = inner_tasks(man)
    rows = {}
    files = {}
    for f, c in tasks:
        p = WORK / "select" / f"{f}__{c}.jsonl"
        files[f"{f}__{c}"] = ltp.sha256_file(p)
        for ln in p.read_text().splitlines():
            r = json.loads(ln)
            if r["family"] != "reference":
                rows.setdefault(f, []).append({**r, "fold": r["task"]})
    n_cfg = len(ltp.expand_grid(json.loads(GRID.read_text())))
    sel = {"version": "A2 selection v1 (nested, inner VAL only)", "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "rule": ltp.choose_config.__doc__.strip(), "metrics": SEL_METRICS,
           "metric_implementation": "A4 a4sealed.metrics + gate amplitude rule (inner Safe-analog norms)",
           "grid": str(GRID.name), "grid_sha256": ltp.sha256_file(GRID), "n_configs_grid": n_cfg,
           "inner_max_queries": INNER_MAX_QUERIES, "manifest_sha256": FROZEN_MANIFEST_SHA,
           "code_sha256": {p.name: ltp.sha256_file(p) for p in (HERE / "linear_tensor_pb.py", HERE / "a2_sealed.py")},
           "select_rows_sha256": files, "folds": {}}
    for f in sorted(rows):
        ch = ltp.choose_config(rows[f], metrics=SEL_METRICS, mse_key="mse_proxy", cos_key="centered_cosine")
        if ch["n_configs_complete"] != n_cfg:
            raise RuntimeError(f"{f}: only {ch['n_configs_complete']}/{n_cfg} configs complete on all inner tasks")

        def ent(d):
            return {"config_id": d["config_id"], "family": d["family"], "params": d["params"],
                    "params_sha256": canon_sha(d["params"]), "median_mean_rank": d["median_mean_rank"],
                    "per_task_mean_rank": d["per_fold_mean_rank"], "median_inner_mse_proxy": d["median_mse"],
                    "median_inner_centered_cosine": d["median_centered_cos"]}
        sel["folds"][f] = {"inner_tasks": ch["folds"], "winner": ent(ch["winner"]),
                           "per_family": {fam: ent(d) for fam, d in ch["best_per_family"].items()}}
    out = OUT / "selection_frozen.json"
    if out.exists():
        raise RuntimeError("selection_frozen.json exists -- never overwritten")
    jdump(sel, out)
    sha = ltp.sha256_file(out)
    (OUT / "selection_frozen.json.sha256").write_text(f"{sha}  selection_frozen.json\n")
    return sha


def load_frozen() -> dict:
    p = OUT / "selection_frozen.json"
    want = (OUT / "selection_frozen.json.sha256").read_text().split()[0]
    if ltp.sha256_file(p) != want:
        raise RuntimeError("selection_frozen.json changed after freezing")
    return json.loads(p.read_text())


# --------------------------------------------------------------------------------------- sealed decision
def cmd_decide(which: str, verify_sha=True):
    man = load_manifest()
    contexts = load_contexts_mm(man, validate=True, verify_sha=verify_sha)
    if which == "mean_of_other_contexts":
        cand = A4P.MeanOfOtherContexts()
        fits = None
    elif which == "zero":
        cand = A4P.ZeroPredictor()
        fits = None
    else:
        sel = load_frozen()
        cand = FrozenCandidate(sel, which)
        fits = cand.fits
    t0 = time.time()
    res = A4E.sealed_decision(cand, man, contexts)
    out = {"candidate": which, "result": res, "fits": fits, "runtime_s": round(time.time() - t0, 1),
           "manifest_sha256": FROZEN_MANIFEST_SHA,
           "code_sha256": {p.name: ltp.sha256_file(p) for p in (HERE / "linear_tensor_pb.py", HERE / "a2_sealed.py")},
           "a4_code_sha256": {p.name: ltp.sha256_file(p) for p in sorted((A4DIR / "a4sealed").glob("*.py"))}}
    if fits is not None:
        fp = {}
        for i in fits:
            fp.setdefault(i["fold_id"], set()).add(i["model_fingerprint"])
        out["fit_identical_val_vs_test"] = {f: len(v) == 1 for f, v in fp.items()}
    (WORK / "decide").mkdir(parents=True, exist_ok=True)
    jdump(out, WORK / "decide" / f"{which}.json")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(prog="a2_sealed")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("prep-cache")
    sub.add_parser("list-tasks")
    st = sub.add_parser("select-task")
    st.add_argument("--fold", required=True)
    st.add_argument("--inner", required=True)
    st.add_argument("--families", default=None)
    st.add_argument("--limit", type=int, default=None)
    st.add_argument("--no-verify-sha", action="store_true")
    sub.add_parser("freeze")
    de = sub.add_parser("decide")
    de.add_argument("--candidate", required=True, choices=CANDIDATES + ("mean_of_other_contexts", "zero"))
    de.add_argument("--no-verify-sha", action="store_true")
    a = ap.parse_args(argv)
    if a.cmd == "prep-cache":
        man = load_manifest()
        info = {}
        for c in man["inputs"]["contexts"]:
            src = Path(c["npz"])
            ok = ltp.sha256_file(src) == c["npz_sha256"]
            if not ok:
                raise RuntimeError(f"{c['context_id']}: sha mismatch")
            info[c["context_id"]] = {"orig_sha256_ok": ok, **ensure_stored_copy(src, CACHE_DIR / f"{c['context_id']}.npz")}
        jdump(info, CACHE_DIR / "CACHE_INFO.json")
        print(json.dumps(info))
    elif a.cmd == "list-tasks":
        print(json.dumps(inner_tasks(load_manifest())))
    elif a.cmd == "select-task":
        fams = a.families.split(",") if a.families else None
        print(cmd_select_task(a.fold, a.inner, fams, a.limit, not a.no_verify_sha))
    elif a.cmd == "freeze":
        print(cmd_freeze())
    elif a.cmd == "decide":
        r = cmd_decide(a.candidate, not a.no_verify_sha)
        print(json.dumps({"candidate": a.candidate, "verdict": r["result"]["verdict"],
                          "alpha": r["result"]["alpha_selection"]["alpha"], "runtime_s": r["runtime_s"]}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
