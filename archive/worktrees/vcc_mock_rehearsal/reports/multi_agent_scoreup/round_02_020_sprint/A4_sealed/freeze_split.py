"""Freeze the A4 sealed split manifest from A3's registry + npz files (PROTOCOL.md sections 2-4).

    /home/user/vcc/.venv/bin/python freeze_split.py \
        --registry ../A3_data/source_registry.yaml --sha256sums ../A3_data/SHA256SUMS.txt \
        --gene-names /home/user/vcc/data/external/vcc_2026_controls/gene_names.csv \
        --out split_manifest.json [--fold-map F1=<ctx>,F2=<ctx>,...] [--assume-roles both]

Reads only the light npz arrays (targets, genes, detected, n_cells); never lfc/dcpm. Verifies every npz against
SHA256SUMS.txt. Writes split_manifest.json and split_manifest.json.sha256 and REFUSES to overwrite either
(the manifest is immutable once written). Exit codes: 0 ok, 2 contract/verification failure, 3 human decision
needed (ambiguous fold assignment or < 3 folds).
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from a4sealed import PROTOCOL_VERSION  # noqa: E402
from a4sealed.common import (FOLD_CELL_LINE, FOLD_ORDER, MIN_CELLS_EVAL, MIN_CONTEXTS_SHARED, SPLIT_TEST_FRAC,  # noqa: E402
                             SPLIT_VAL_FRAC, genes_sha256, is_control_label, k562_priority_rank, mask_sha256,
                             norm_cell_line, sha256_bytes, sha256_file, split_of)


class HumanDecision(Exception):
    pass


class ContractError(Exception):
    pass


_F = {"context_id": ("context_id", "id", "context", "name"),
      "dataset_id": ("dataset_id", "dataset", "dataset_name"),
      "cell_line": ("cell_line", "line", "cellline"),
      "assay": ("assay", "screen", "library"),
      "npz": ("npz", "pb_npz", "npz_path", "file", "path", "output", "output_path"),
      "role": ("allowed_role", "role", "roles", "allowed_roles"),
      "qc": ("qc_status", "provenance_status", "status", "qc", "provenance_qc")}


def _get(d: dict, key: str):
    for k in _F[key]:
        if k in d and d[k] not in (None, ""):
            v = d[k]
            if key == "npz" and isinstance(v, dict):   # Coordinator patch 2026-10-19: A3 nests it as output: {npz: ...}
                v = v.get("npz") or v.get("path")
            return v
    return None


def _status_str(v) -> str:
    if isinstance(v, dict):
        v = v.get("status", v.get("overall", json.dumps(v, sort_keys=True)))
    if isinstance(v, (list, tuple)):
        v = " ".join(map(str, v))
    return str(v).lower()


def parse_registry(path: Path) -> list[dict]:
    import yaml
    raw = yaml.safe_load(path.read_text())
    items = raw.get("contexts", raw) if isinstance(raw, dict) else raw
    if isinstance(items, dict):
        items = [dict(v, context_id=v.get("context_id", k)) if isinstance(v, dict) else None for k, v in items.items()]
    out = []
    for it in items or []:
        if not isinstance(it, dict):
            continue
        r = {k: _get(it, k) for k in _F}
        r["raw"] = it
        out.append(r)
    if not out:
        raise ContractError(f"{path}: no contexts found")
    return out


def parse_sha256sums(path: Path) -> dict:
    out = {}
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(None, 1)
        if len(parts) != 2:
            continue
        out[parts[1].lstrip("*").strip()] = parts[0].lower()
    return out


def _lookup_sum(sums: dict, npz: Path, base: Path):
    cands = [str(npz), os.path.relpath(npz, base), npz.name, f"pb/{npz.name}", f"./pb/{npz.name}"]
    for c in cands:
        if c in sums:
            return sums[c]
    return None


def load_light(npz: Path) -> dict:
    z = np.load(npz, allow_pickle=False)
    for k in ("targets", "genes", "detected", "n_cells"):
        if k not in z.files:
            raise ContractError(f"{npz}: missing key {k}")
    return {"targets": z["targets"].astype(str), "genes": z["genes"].astype(str),
            "detected": z["detected"].astype(bool), "n_cells": z["n_cells"].astype(np.int64)}


def role_flags(role, assume: str | None) -> tuple[bool, bool]:
    if assume == "both":
        return True, True
    s = _status_str(role)
    both = any(k in s for k in ("both", "any", "all"))
    return both or "train" in s, both or "eval" in s


def build_manifest(ctx_meta: list[dict], genes: np.ndarray, fold_map: dict | None = None) -> dict:
    """ctx_meta: [{context_id, dataset_id, cell_line, assay, trainable, evaluable, targets, n_cells, detected,
    npz, npz_sha256}] for ELIGIBLE (QC PASS) contexts. Pure function of its inputs."""
    by_id = {c["context_id"]: c for c in ctx_meta}
    # ---- folds
    folds = []
    for f in FOLD_ORDER:
        line = FOLD_CELL_LINE[f]
        if fold_map and f in fold_map:
            cid = fold_map[f]
            if cid not in by_id:
                raise HumanDecision(f"--fold-map {f}={cid}: unknown or ineligible context")
            if norm_cell_line(by_id[cid]["cell_line"]) != line:
                raise HumanDecision(f"--fold-map {f}={cid}: cell line {by_id[cid]['cell_line']} != {line}")
            ho = by_id[cid]
        else:
            cands = [c for c in ctx_meta if norm_cell_line(c["cell_line"]) == line and c["evaluable"]]
            if not cands:
                continue
            if line == "K562":
                cands.sort(key=lambda c: (k562_priority_rank(c["dataset_id"], c["context_id"], c.get("assay") or ""),
                                          c["context_id"]))
                ranks = [k562_priority_rank(c["dataset_id"], c["context_id"], c.get("assay") or "") for c in cands]
                if len(cands) > 1 and ranks[0] == ranks[1]:
                    raise HumanDecision(f"{f}: K562 candidates tie on priority: {[c['context_id'] for c in cands]}")
            elif len(cands) > 1:
                raise HumanDecision(f"{f}: several {line} contexts {[c['context_id'] for c in cands]}; use --fold-map")
            ho = cands[0]
        group = norm_cell_line(ho["cell_line"])
        train = sorted(c["context_id"] for c in ctx_meta if c["trainable"] and norm_cell_line(c["cell_line"]) != group)
        same = sorted(c["context_id"] for c in ctx_meta
                      if norm_cell_line(c["cell_line"]) == group and c["context_id"] != ho["context_id"])
        folds.append({"fold_id": f, "held_out_context": ho["context_id"], "held_out_cell_line": ho["cell_line"],
                      "train_contexts": train, "excluded_same_group": same})
    if len(folds) < 3:
        raise HumanDecision(f"only {len(folds)} folds available ({[x['fold_id'] for x in folds]}); need >= 3")
    # ---- shared targets + hash split
    count: dict[str, int] = {}
    present: dict[str, set] = {}
    for c in ctx_meta:
        s = {t.strip() for t, n in zip(c["targets"], c["n_cells"]) if n >= 1 and not is_control_label(t)}
        present[c["context_id"]] = s
        for t in s:
            count[t] = count.get(t, 0) + 1
    shared = sorted(t for t, k in count.items() if k >= MIN_CONTEXTS_SHARED)
    split = {"train": [], "val": [], "test": []}
    for t in shared:
        split[split_of(t)].append(t)
    # ---- per-fold evaluation targets
    for fo in folds:
        ho = by_id[fo["held_out_context"]]
        ok = {t.strip() for t, n in zip(ho["targets"], ho["n_cells"]) if n >= MIN_CELLS_EVAL}
        cov = set().union(*[present[c] for c in fo["train_contexts"]]) if fo["train_contexts"] else set()
        fo["eval_targets"] = {s: [t for t in split[s] if t in ok and t in cov] for s in ("val", "test")}
        fo["n_eval"] = {s: len(v) for s, v in fo["eval_targets"].items()}
    # ---- gene mask
    gm = np.ones(len(genes), dtype=bool)
    for fo in folds:
        gm &= by_id[fo["held_out_context"]]["detected"]
    return {
        "schema": "a4_split_manifest/1", "protocol_version": PROTOCOL_VERSION,
        "genes": [str(g) for g in genes], "genes_sha256": genes_sha256(genes),
        "split_rule": {"hash": "sha256(symbol.strip() as UTF-8); u = int(hexdigest[:16], 16) / 16**16",
                       "test": f"u < {SPLIT_TEST_FRAC}", "val": f"{SPLIT_TEST_FRAC} <= u < {SPLIT_TEST_FRAC + SPLIT_VAL_FRAC}",
                       "train": f"u >= {SPLIT_TEST_FRAC + SPLIT_VAL_FRAC}",
                       "shared": f"non-control target with n_cells >= 1 in >= {MIN_CONTEXTS_SHARED} eligible contexts",
                       "eval_target": f"split member with n_cells >= {MIN_CELLS_EVAL} in the held-out context and "
                                      f"a row in >= 1 train context of that fold"},
        "targets": split, "n_targets": {k: len(v) for k, v in split.items()},
        "folds": folds,
        "gene_mask": {"rule": "detected == True in EVERY held-out fold context",
                      "indices": [int(i) for i in np.flatnonzero(gm)], "n": int(gm.sum()), "sha256": mask_sha256(gm)},
    }


def code_hashes() -> dict:
    files = [HERE / "freeze_split.py", HERE / "PROTOCOL.md"] + sorted((HERE / "a4sealed").glob("*.py"))
    return {str(p.relative_to(HERE)): sha256_file(p) for p in files if p.exists()}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--registry", required=True, type=Path)
    ap.add_argument("--sha256sums", required=True, type=Path)
    ap.add_argument("--gene-names", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--fold-map", default="")
    ap.add_argument("--assume-roles", choices=["both"], default=None)
    a = ap.parse_args(argv)
    shaf = Path(str(a.out) + ".sha256")
    if a.out.exists() or shaf.exists():
        print(f"REFUSED: {a.out} (or its .sha256) already exists; the manifest is immutable", file=sys.stderr)
        return 2
    try:
        genes = np.array([l.strip() for l in a.gene_names.read_text().splitlines()[1:] if l.strip()])
        reg = parse_registry(a.registry)
        sums = parse_sha256sums(a.sha256sums)
        base = a.registry.parent
        meta, excluded = [], []
        for r in reg:
            cid = r["context_id"]
            qc = _status_str(r["qc"])
            if r["qc"] is None or "pass" not in qc or "fail" in qc:
                excluded.append({"context_id": cid, "reason": f"qc/provenance status not PASS: {r['qc']!r}"})
                continue
            tr, ev = role_flags(r["role"], a.assume_roles)
            if not (tr or ev):
                excluded.append({"context_id": cid, "reason": f"role {r['role']!r} allows neither training nor evaluation"})
                continue
            if r["npz"] is None:
                raise ContractError(f"{cid}: no npz path in registry")
            npz = Path(r["npz"])
            npz = npz if npz.is_absolute() else (base / npz)
            want = _lookup_sum(sums, npz, base)
            if want is None:
                raise ContractError(f"{cid}: {npz} not listed in {a.sha256sums}")
            got = sha256_file(npz)
            if got != want:
                raise ContractError(f"{cid}: sha256 mismatch for {npz}")
            L = load_light(npz)
            if not np.array_equal(L["genes"], genes):
                raise ContractError(f"{cid}: npz gene axis != gene_names.csv order")
            meta.append(dict(context_id=cid, dataset_id=str(r["dataset_id"] or ""), cell_line=str(r["cell_line"] or ""),
                             assay=str(r["assay"] or ""), trainable=tr, evaluable=ev, npz=str(npz), npz_sha256=got, **L))
        fm = dict(kv.split("=", 1) for kv in a.fold_map.split(",") if kv) if a.fold_map else None
        man = build_manifest(meta, genes, fm)
    except HumanDecision as e:
        print(f"HUMAN DECISION REQUIRED: {e}", file=sys.stderr)
        return 3
    except ContractError as e:
        print(f"CONTRACT FAILURE: {e}", file=sys.stderr)
        return 2
    man["inputs"] = {
        "registry": str(a.registry.resolve()), "registry_sha256": sha256_file(a.registry),
        "sha256sums": str(a.sha256sums.resolve()), "sha256sums_sha256": sha256_file(a.sha256sums),
        "gene_names": str(a.gene_names.resolve()), "gene_names_sha256": sha256_file(a.gene_names),
        "contexts": [{k: m[k] for k in ("context_id", "dataset_id", "cell_line", "assay", "trainable", "evaluable",
                                        "npz", "npz_sha256")} | {"n_targets": int(len(m["targets"]))} for m in meta],
        "excluded": excluded, "fold_map": fm, "assume_roles": a.assume_roles}
    man["code_sha256"] = code_hashes()
    man["created_utc"] = dt.datetime.now(dt.timezone.utc).isoformat()
    data = json.dumps(man, sort_keys=True, indent=1).encode("utf-8")
    a.out.write_bytes(data)
    h = sha256_bytes(data)
    shaf.write_text(f"{h}  {a.out.name}\n")
    print(f"wrote {a.out} sha256={h}; folds={[f['fold_id'] + ':' + f['held_out_context'] for f in man['folds']]}; "
          f"targets={man['n_targets']}; gene_mask n={man['gene_mask']['n']}")
    for f in man["folds"]:
        print(f"  {f['fold_id']} held_out={f['held_out_context']} train={f['train_contexts']} n_eval={f['n_eval']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
