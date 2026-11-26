"""In-memory synthetic data ONLY; no NPZ/AnnData/real-response loader exists here."""
from __future__ import annotations

import argparse
import json
import resource
import time
from dataclasses import dataclass

import numpy as np

from . import metrics as M
from .common import ALPHAS, GRID, SAFE_WEIGHTS, Blocked, array_sha, binding, check_binding, digest, group, sha_file, split_of, write_new
from .evaluation import clean_json, evaluate, gates
from .guards import Meta, Proof, Status, audit

REFERENCE_NAME = "safe_analog_minimal_vote_proxy"
FIDELITY = {"production_Safe_parity": False,
            "omitted": ["source loader/pseudocount reconstruction", "donor SVD", "control covariance", "z-ramp",
                        "NTC bound", "promoter/cis caps", "CPM norm relation", "emitter", "self-KD", "m calibration"],
            "source_weights": SAFE_WEIGHTS, "scope": "synthetic in-memory signed effect space; no official metric claim"}


@dataclass
class Screen:
    meta: Meta
    ctrl: np.ndarray
    responses: np.ndarray
    n_cells: np.ndarray


class SyntheticStore:
    def __init__(self, screens, targets, genes, mask, origin):
        if origin != "SYNTHETIC_GENERATOR" or len(targets) > 256 or len(genes) > 256:
            raise Blocked("only bounded synthetic-generator data accepted")
        self.screens, self.targets, self.genes = screens, tuple(targets), tuple(genes)
        self.mask = np.asarray(mask, bool)
        self.pos = {t: i for i, t in enumerate(targets)}
        self.splits = {s: tuple(t for t in targets if split_of(t) == s) for s in ("train", "val", "test")}
        self.log = []
        self.frozen = {}

    def control(self, cid):
        self.log.append({"context": cid, "purpose": "control_only"})
        return self.screens[cid].ctrl.copy()

    def view(self, allowed, labels):
        return View(self, tuple(allowed), frozenset(labels))

    def final_truth(self, cid, targets, recipe):
        if "runtime_binding" not in recipe:
            raise Blocked("outer truth unavailable without frozen recipe")
        check_binding(recipe["runtime_binding"])
        if self.frozen.get(cid) != digest(recipe) or tuple(targets) != self.splits["test"]:
            raise Blocked("outer truth unavailable before recipe freeze, or wrong target split")
        self.log.append({"context": cid, "purpose": "outer_final_truth", "targets": list(targets)})
        return self.screens[cid].responses[[self.pos[t] for t in targets]].copy()


class View:
    def __init__(self, store, allowed, labels):
        self._store, self.allowed, self.labels = store, allowed, labels
        if not self.labels <= set(store.splits["train"]):
            raise Blocked("fit labels include validation/test targets")

    def rows(self, cid, targets, purpose):
        if cid not in self.allowed or purpose not in ("labels", "query_feature", "inner_validation_truth"):
            raise Blocked("response context/purpose outside training view")
        ts = set(targets)
        if purpose == "labels" and not ts <= self.labels:
            raise Blocked("query target used as fitted label")
        if purpose == "inner_validation_truth" and not ts <= set(self._store.splits["val"]):
            raise Blocked("inner validation attempted test target truth")
        self._store.log.append({"context": cid, "purpose": purpose, "targets": list(targets)})
        return self._store.screens[cid].responses[[self._store.pos[t] for t in targets]].copy()

    def control(self, cid):
        return self._store.control(cid)


def source_ids(store, held, allowed=None):
    ids = store.screens if allowed is None else allowed
    return tuple(c for c in sorted(ids) if group(store.screens[c].meta.cell_line) != group(store.screens[held].meta.cell_line))


def metadata_sha(screen):
    p = {k: sorted(v) if isinstance(v, frozenset) else v for k, v in vars(screen.meta.proof).items()}
    return digest({"context": screen.meta.context_id, "cell_line": screen.meta.cell_line, "proof": p,
                   "cell_count_sha256": array_sha(screen.n_cells)})


def features(view, sources, held, targets, means, family):
    h = np.log2(1 + view.control(held))
    parts = [view.rows(c, targets, "query_feature") - means[c] for c in sources]
    base = np.mean(parts, axis=0)
    if family == "scalar":
        return base[..., None]
    differences = [np.abs(h - np.log2(1 + view.control(c))) for c in sources]
    return np.stack([base, np.mean([x*d for x, d in zip(parts, differences)], axis=0)], axis=-1)


def fit(view, sources, config):
    if config not in GRID or len({group(view._store.screens[c].meta.cell_line) for c in sources}) < 2:
        raise Blocked("fixed grid and >=2 training groups required")
    if not set(sources) <= set(view.allowed):
        raise Blocked("fit source outside admitted training view")
    for c in sources:
        others = source_ids(view._store, c, sources)
        admitted = audit(view._store.screens[c].meta, [view._store.screens[s].meta for s in others])
        if admitted["status"] != "PASS":
            raise Blocked("direct fit requires complete admissible proofs for all training tasks")
    family, lam = config
    labels = tuple(sorted(view.labels))
    means = {c: view.rows(c, labels, "labels").mean(axis=0) for c in sources}
    k = 1 if family == "scalar" else 2
    A, b = np.zeros((k, k)), np.zeros(k)
    for c in sources:
        other = source_ids(view._store, c, sources)
        if not other:
            continue
        # Pseudo-task labels are restricted to the outer/inner training contexts and train block.
        X = features(view, other, c, labels, means, family)[:, view._store.mask].reshape(-1, k)
        Y = (view.rows(c, labels, "labels") - means[c])[:, view._store.mask].ravel()
        A += X.T @ X / len(sources)
        b += X.T @ Y / len(sources)
    theta = np.linalg.solve(A + lam*np.eye(k), b)
    return {"theta": theta, "means": means, "family": family, "lambda": lam,
            "fingerprint": digest({"theta": array_sha(theta), "means": {c: array_sha(v) for c, v in means.items()}})}


def predict(view, sources, held, targets, model):
    X = features(view, sources, held, targets, model["means"], model["family"])
    P = X @ model["theta"] + np.mean(list(model["means"].values()), axis=0)
    P[:, ~view._store.mask] = 0
    return P


def reference(view, sources, targets):
    selected = [c for c in sources if group(view._store.screens[c].meta.cell_line) in SAFE_WEIGHTS]
    if not selected:
        raise Blocked("no fixed Safe ANALOG supplier")
    weights = np.array([SAFE_WEIGHTS[group(view._store.screens[c].meta.cell_line)] for c in selected])
    weights /= weights.sum()
    rows = np.stack([view.rows(c, targets, "query_feature") for c in selected])
    winner = np.sign((np.sign(rows)*weights[:, None, None]).sum(axis=0))
    magnitude = (np.abs(rows)*(np.sign(rows)==winner)*weights[:, None, None]).sum(axis=0)
    P = winner*magnitude
    P[:, ~view._store.mask] = 0
    return P


def blend(safe, candidate, alpha):
    # Inherited zero-row semantics preserved; no unapproved zero->Safe rescue.
    norms = np.linalg.norm(safe, axis=1)
    def rescale(x):
        n = np.linalg.norm(x, axis=1)
        return np.divide(x, n[:, None], out=np.zeros_like(x), where=n[:, None]>1e-12)*norms[:, None]
    return safe.copy() if alpha == 0 else rescale((1-alpha)*safe + alpha*rescale(candidate))


def select_outer(store, held):
    saved = binding()
    sources = source_ids(store, held)
    proof = audit(store.screens[held].meta, [store.screens[c].meta for c in sources])
    if proof["status"] != "PASS":
        raise Blocked("metadata proof blocks all fitting")
    labels, queries = store.splits["train"], store.splits["val"]
    if not labels or len(queries) < 4:
        raise Blocked("insufficient predeclared synthetic target blocks")
    candidates = []
    outer_view = store.view(sources, labels)
    for config in GRID:
        # Scores and candidate arrays never leave this outer's TRAINING contexts.
        inner_rows = []
        for inner in sources:
            inner_sources = source_ids(store, inner, sources)
            ip = audit(store.screens[inner].meta, [store.screens[c].meta for c in inner_sources])
            if ip["status"] != "PASS":
                raise Blocked("inner metadata proof failure")
            view = store.view(inner_sources, labels)
            model = fit(view, inner_sources, config)
            P = predict(view, inner_sources, inner, queries, model)
            S = reference(view, inner_sources, queries)
            T = outer_view.rows(inner, queries, "inner_validation_truth")
            feat, panel = M.build_feature_masks(store.mask, store.genes, queries)
            inner_rows.append((inner, P, S, T, feat))
        for alpha in ALPHAS:
            scores = [M.mse_proxy(blend(S, P, alpha), T, feat)["mse"] for _, P, S, T, feat in inner_rows]
            candidates.append({"config": list(config), "alpha": alpha, "score": float(np.median(scores)),
                               "inner_contexts": [r[0] for r in inner_rows]})
    if not all(np.isfinite(c["score"]) for c in candidates):
        raise Blocked("nonfinite inner selection score")
    candidates.sort(key=lambda c: (c["score"], c["config"][0] != "scalar", -c["config"][1], c["alpha"]))
    chosen = candidates[0]
    model = fit(outer_view, sources, tuple(chosen["config"]))
    targets = store.splits["test"]
    P, S = predict(outer_view, sources, held, targets, model), reference(outer_view, sources, targets)
    P = blend(S, P, chosen["alpha"])
    recipe = {"held": held, "sources": list(sources), "labels": list(labels), "query_targets": list(targets),
              "selected": chosen, "selection_table": candidates, "model_fingerprint": model["fingerprint"],
              "prediction_sha256": array_sha(P), "reference_sha256": array_sha(S), "mask_sha256": array_sha(store.mask),
              "genes_sha256": array_sha(np.asarray(store.genes, str)), "runtime_binding": saved,
              "reference": REFERENCE_NAME, "fidelity": FIDELITY, "scope": "SYNTHETIC_ONLY"}
    recipe["synthetic_input_sha256"] = {c: {"ctrl": array_sha(store.screens[c].ctrl),
        "responses": array_sha(store.screens[c].responses)} for c in sources}
    recipe["held_control_sha256"] = array_sha(store.screens[held].ctrl)
    recipe["metadata_sha256"] = {c: metadata_sha(store.screens[c]) for c in (*sources, held)}
    check_binding(saved)
    store.frozen[held] = digest(recipe)
    store.log.append({"context": held, "purpose": "recipe_frozen", "sha256": store.frozen[held]})
    return recipe, P, S


def evaluate_outer(store, held, recipe, P, S):
    if any(metadata_sha(store.screens[c]) != h for c, h in recipe["metadata_sha256"].items()):
        raise Blocked("source/held metadata proof changed after recipe freeze")
    proof = audit(store.screens[held].meta, [store.screens[c].meta for c in recipe["sources"]])
    if proof["status"] != "PASS":
        raise Blocked("metadata proof no longer admissible")
    for c, values in recipe["synthetic_input_sha256"].items():
        if values != {"ctrl": array_sha(store.screens[c].ctrl), "responses": array_sha(store.screens[c].responses)}:
            raise Blocked("synthetic source input changed after recipe freeze")
    if recipe["held_control_sha256"] != array_sha(store.screens[held].ctrl):
        raise Blocked("held control changed after recipe freeze")
    if array_sha(P) != recipe["prediction_sha256"] or array_sha(S) != recipe["reference_sha256"]:
        raise Blocked("prediction/reference changed after selection freeze")
    if array_sha(store.mask) != recipe["mask_sha256"] or array_sha(np.asarray(store.genes, str)) != recipe["genes_sha256"]:
        raise Blocked("actual mask/axis changed after recipe freeze")
    targets = store.splits["test"]
    T = store.final_truth(held, targets, recipe)
    nc = store.screens[held].n_cells[[store.pos[t] for t in targets]]
    args = (store.genes, targets, store.mask.copy(), store.mask.copy(), nc, np.full(len(targets), len(recipe["sources"])))
    return evaluate(P, T, *args, leakage_status=proof["status"]), evaluate(S, T, *args, leakage_status=proof["status"])


def make_planted(seed=20261018, n_targets=160, n_genes=48):
    rng = np.random.default_rng(seed)
    targets = [f"T{i}" for i in range(n_targets)]
    genes = [f"g{i}" for i in range(n_genes)]
    base = rng.normal(size=(n_targets, n_genes))*rng.uniform(0.1, 2, (n_targets, 1))
    screens = {}
    for cid in ("K562", "HCT116", "HEK293T", "RPE1"):
        proof = Proof(Status.PASS, Status.PASS, True, frozenset(f"synthetic:{cid}:guide:{t}" for t in targets),
                      True, f"synthetic:{cid}", frozenset((f"synthetic:{cid}", f"cell:{i}") for i in range(n_targets)),
                      True, ((f"synthetic:{cid}", "control"),))
        screens[cid] = Screen(Meta(cid, cid, proof), rng.uniform(1, 100, n_genes), base.copy(), rng.integers(25, 400, n_targets))
    return SyntheticStore(screens, targets, genes, np.ones(n_genes, bool), "SYNTHETIC_GENERATOR")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    start = time.monotonic()
    store = make_planted()
    cr, sr, recipes = {}, {}, {}
    for cid in store.screens:
        recipe, P, S = select_outer(store, cid)
        cr[cid], sr[cid] = evaluate_outer(store, cid, recipe, P, S)
        recipes[cid] = recipe
    result = {"scope": "SYNTHETIC_ONLY", "real_fit_count": 0, "real_metric_count": 0,
              "synthetic_selected_refits": len(recipes), "recipes": recipes, "candidate": cr, "reference": sr,
              "gates": gates(cr, sr), "access_log": store.log,
              "resource": {"wall_s": time.monotonic()-start, "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}}
    write_new(a.out + "/synthetic_mechanics.json", clean_json(result))
    print(json.dumps({"scope": "SYNTHETIC_ONLY", "gates": result["gates"]["decision"], "wall_s": result["resource"]["wall_s"]}))


if __name__ == "__main__":
    main()
