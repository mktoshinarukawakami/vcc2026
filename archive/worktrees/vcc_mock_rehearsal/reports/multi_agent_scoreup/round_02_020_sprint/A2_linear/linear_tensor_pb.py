#!/usr/bin/env python3
"""linear_tensor_pb_v1 -- A2 Linear/Tensor Modeler, 0.2-sprint Round 2 (phase 1: design + code only).

Predicts the pseudobulk response (lfc, optionally dcpm) of every query target in a HELD-OUT cell
context from (i) the same target's measured responses in the fold's training contexts (model
INPUTS) and (ii) control-only features of the held-out context.  Four families share one data
layer and one leakage-safe access path (DataView):

  mean         availability-weighted mean of the source responses x one fitted shrink scalar
               (special case of ridge_stack: bias feature only, coefficients shared)
  ridge_stack  (a) per-gene / per-target feature-gated ridge stack of the source responses
  rrr          (b) reduced-rank regression in a train-target gene-program basis
  tensor       (c) masked Tucker-2 factorisation (context x target x gene) with a control-tied
               context factor and target fold-in

Leakage contract (enforced structurally, proven by the synthetic canary tests):
  * fit() receives a DataView that can only return rows of LABEL targets (manifest `train`).
  * predict() receives a DataView that can only return rows of QUERY targets, and only from
    the fold's training contexts.  The held-out context is opened for `genes`, `ctrl_cpm`,
    `detected` only (CONTROL_MEMBERS); its response matrices are never read by fit/predict.
  * Test-target labels are never read anywhere in this module (load_eval_labels refuses them).

Data contract: A3_data/pb/<context_id>.npz (targets, genes, lfc, dcpm, ctrl_cpm, detected,
n_cells), split manifest JSON (folds[{held_out_context, train_contexts}], targets{train,val,test},
gene_mask).  numpy only.  See DESIGN.md.
"""
from __future__ import annotations

import os

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "8")

import argparse  # noqa: E402
import hashlib  # noqa: E402
import itertools  # noqa: E402
import json  # noqa: E402
import platform  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import zipfile  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

VERSION = "linear_tensor_pb_v1.1"
GENE_NAMES_CSV = Path("/home/user/vcc/data/external/vcc_2026_controls/gene_names.csv")
CONTROL_MEMBERS = frozenset({"genes", "ctrl_cpm", "detected"})
LCLIP = 20.0
TARGET_FEATURES_ALL = ("one", "energy", "ncells")  # index 0 must stay "one"
GENE_FEATURES_ALL = ("bias", "expr_tgt", "expr_src", "expr_absdiff", "ctx_sim")
FAMILIES = ("mean", "ridge_stack", "rrr", "tensor")


class LeakageError(RuntimeError):
    """A code path tried to read a row it is not allowed to read."""


class ContractError(RuntimeError):
    """Input files / manifest violate the shared data contract."""


# ----------------------------------------------------------------------------------------------
# hashing / audit
# ----------------------------------------------------------------------------------------------
_AUDIT: dict[str, set] = {}


def audit_reset() -> None:
    _AUDIT.clear()


def audit_members(path) -> set:
    return set(_AUDIT.get(str(Path(path).resolve()), set()))


def _audit(path, member: str) -> None:
    _AUDIT.setdefault(str(Path(path).resolve()), set()).add(member)


def sha256_file(path, bufsize: int = 1 << 22) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(bufsize), b""):
            h.update(b)
    return h.hexdigest()


def sha256_array(a) -> str:
    a = np.ascontiguousarray(np.asarray(a))
    h = hashlib.sha256(f"{a.dtype.str}|{a.shape}|".encode())
    h.update(a.tobytes())
    return h.hexdigest()


def stable_seed(base: int, name: str) -> int:
    return (int(base) + int(hashlib.sha256(name.encode()).hexdigest()[:8], 16)) % (2 ** 32)


# ----------------------------------------------------------------------------------------------
# npz access (bounded memory; never loads a whole large member)
# ----------------------------------------------------------------------------------------------
def npz_small(path, member: str) -> np.ndarray:
    _audit(path, member)
    with np.load(path, allow_pickle=False) as f:
        if member not in f.files:
            raise ContractError(f"{path}: missing member {member!r}")
        return f[member]


def npz_rows(path, member: str, rows, cols=None, out_dtype=np.float32,
             chunk_bytes: int = 64 << 20) -> np.ndarray:
    """Stream the selected rows (strictly ascending) of a 2-D npz member, keeping only `cols`."""
    _audit(path, member)
    rows = np.asarray(rows, dtype=np.int64)
    if rows.size and np.any(np.diff(rows) <= 0):
        raise ValueError("rows must be strictly ascending")
    with zipfile.ZipFile(path) as zf:
        name = member + ".npy"
        if name not in zf.namelist():
            raise ContractError(f"{path}: missing member {member!r}")
        with zf.open(name) as f:
            version = np.lib.format.read_magic(f)
            if version == (1, 0):
                shape, fortran, dtype = np.lib.format.read_array_header_1_0(f)
            elif version == (2, 0):
                shape, fortran, dtype = np.lib.format.read_array_header_2_0(f)
            else:
                raise ContractError(f"{path}:{member}: unsupported npy version {version}")
            if len(shape) != 2 or fortran or dtype.hasobject:
                raise ContractError(f"{path}:{member} must be a C-order 2-D numeric array")
            n, g = shape
            if rows.size and rows[-1] >= n:
                raise IndexError(f"{path}:{member}: row {rows[-1]} >= {n}")
            ncol = g if cols is None else len(cols)
            out = np.empty((rows.size, ncol), dtype=out_dtype)
            rowbytes = g * dtype.itemsize
            step = max(1, chunk_bytes // max(rowbytes, 1))
            k, pos = 0, 0
            while k < rows.size:
                first = int(rows[k])
                if first > pos:
                    f.seek((first - pos) * rowbytes, 1)
                    pos = first
                stop = min(n, pos + step)
                nbytes = (stop - pos) * rowbytes
                buf = f.read(nbytes)
                if len(buf) != nbytes:
                    raise ContractError(f"{path}:{member}: truncated member")
                block = np.frombuffer(buf, dtype=dtype).reshape(stop - pos, g)
                j = int(np.searchsorted(rows, stop, side="left"))
                piece = block[rows[k:j] - pos]
                out[k:j] = piece if cols is None else piece[:, cols]
                k, pos = j, stop
    return out


def read_gene_names_csv(path) -> np.ndarray:
    lines = Path(path).read_text().splitlines()
    if not lines or lines[0].strip() != "gene_name":
        raise ContractError(f"{path}: expected header 'gene_name'")
    return np.array([ln.strip() for ln in lines[1:] if ln.strip() != ""])


# ----------------------------------------------------------------------------------------------
# manifest
# ----------------------------------------------------------------------------------------------
def load_manifest(path) -> dict:
    raw = json.loads(Path(path).read_text())
    folds = raw.get("folds")
    if not folds:
        raise ContractError("manifest: no folds")
    out_folds = []
    for i, f in enumerate(folds):
        held = f["held_out_context"]
        train = list(f["train_contexts"])
        if not isinstance(held, str):
            raise ContractError("manifest: held_out_context must be a single context id")
        if held in train:
            raise LeakageError(f"fold {i}: held-out context {held} is also a training context")
        if not train or len(set(train)) != len(train):
            raise ContractError(f"fold {i}: train_contexts empty or duplicated")
        name = f.get("name", f.get("fold_id", f"F{i + 1}"))
        out_folds.append({"index": i, "name": str(name), "held_out_context": held,
                          "train_contexts": train})
    tg = raw.get("targets", {})
    splits = {k: tuple(sorted(set(map(str, tg.get(k, []))))) for k in ("train", "val", "test")}
    for a, b in (("train", "val"), ("train", "test"), ("val", "test")):
        ov = set(splits[a]) & set(splits[b])
        if ov:
            raise LeakageError(f"manifest: {len(ov)} targets in both {a} and {b}, e.g. {sorted(ov)[:3]}")
    return {"path": str(Path(path).resolve()), "sha256": sha256_file(path), "folds": out_folds,
            "targets": splits, "gene_mask": raw.get("gene_mask")}


def select_fold(man: dict, sel) -> dict:
    for f in man["folds"]:
        if str(sel) in (str(f["index"]), f["name"], f["held_out_context"]):
            return f
    raise ContractError(f"fold {sel!r} not in manifest")


def resolve_gene_mask(spec, genes: np.ndarray, held: str, base_dir: Path):
    G = len(genes)
    if spec is None:
        return np.ones(G, dtype=bool), "all genes (manifest has no gene_mask)"
    if isinstance(spec, dict):
        if "path" in spec:
            return resolve_gene_mask(spec["path"], genes, held, base_dir)
        key = held if held in spec else ("default" if "default" in spec else None)
        if key is None:
            raise ContractError(f"gene_mask dict has no entry for {held} and no 'default'")
        return resolve_gene_mask(spec[key], genes, held, base_dir)
    if isinstance(spec, str):
        p = Path(spec) if Path(spec).is_absolute() else base_dir / spec
        if p.suffix == ".npy":
            arr = np.load(p, allow_pickle=False).tolist()
        elif p.suffix == ".json":
            arr = json.loads(p.read_text())
        else:
            arr = [ln.strip() for ln in p.read_text().splitlines() if ln.strip()]
        m, _ = resolve_gene_mask(arr, genes, held, base_dir)
        return m, f"from file {p}"
    arr = list(spec)
    if not arr:
        raise ContractError("gene_mask is empty")
    mask = np.zeros(G, dtype=bool)
    if all(isinstance(x, (bool, np.bool_)) for x in arr):
        if len(arr) != G:
            raise ContractError(f"boolean gene_mask has length {len(arr)} != {G}")
        mask[:] = np.asarray(arr, dtype=bool)
        how = "boolean vector"
    elif all(isinstance(x, str) for x in arr):
        pos = {g: i for i, g in enumerate(genes)}
        miss = [x for x in arr if x not in pos]
        if miss:
            raise ContractError(f"gene_mask: {len(miss)} symbols not on the axis, e.g. {miss[:3]}")
        mask[[pos[x] for x in arr]] = True
        how = "symbol list"
    elif all(isinstance(x, (int, np.integer)) for x in arr):
        if len(arr) == G and set(arr) <= {0, 1}:
            mask[:] = np.asarray(arr, dtype=bool)
            how = "0/1 vector"
        else:
            idx = np.asarray(arr, dtype=np.int64)
            if idx.min() < 0 or idx.max() >= G:
                raise ContractError("gene_mask index out of range")
            mask[idx] = True
            how = "index list"
    else:
        raise ContractError("gene_mask: unsupported element types")
    if not mask.any():
        raise ContractError("gene_mask selects no gene")
    return mask, how


# ----------------------------------------------------------------------------------------------
# scale transforms (control-only; identity at kappa == 1)
# ----------------------------------------------------------------------------------------------
def to_common(Y: np.ndarray, ctrl: np.ndarray, kappa: float, chunk: int = 1024) -> None:
    """In place: lfc (pseudocount 1 CPM) -> log fold with pseudocount kappa (kappa=1 identity)."""
    if kappa >= 1.0:
        return
    x = ctrl.astype(np.float64)[None, :]
    for i0 in range(0, Y.shape[0], chunk):
        y = Y[i0:i0 + chunk].astype(np.float64)
        f = ((x + 1.0) * np.exp2(y) - 1.0 + kappa) / (x + kappa)
        Y[i0:i0 + chunk] = np.clip(np.log2(np.maximum(f, 1e-300)), -LCLIP, LCLIP)


def from_common(L: np.ndarray, ctrl: np.ndarray, kappa: float) -> np.ndarray:
    """Common-scale log fold -> lfc of the TARGET context, using that context's controls only."""
    if kappa >= 1.0:
        return L
    x = ctrl.astype(np.float64)[None, :]
    return np.log2((x * np.exp2(np.clip(L, -LCLIP, LCLIP)) + 1.0) / (x + 1.0))


# ----------------------------------------------------------------------------------------------
# fold problem + leakage-safe views
# ----------------------------------------------------------------------------------------------
def _softmax(v) -> np.ndarray:
    v = np.asarray(v, dtype=np.float64)
    if v.size == 0:
        return v
    e = np.exp(v - v.max())
    return e / e.sum()


def _chunked_mean(Y: np.ndarray, rows_mask: np.ndarray, chunk: int = 1024) -> np.ndarray:
    acc = np.zeros(Y.shape[1], dtype=np.float64)
    n = int(rows_mask.sum())
    if n == 0:
        return acc
    idx = np.flatnonzero(rows_mask)
    for i0 in range(0, idx.size, chunk):
        acc += Y[idx[i0:i0 + chunk]].astype(np.float64).sum(0)
    return acc / n


class NpzSource:
    """Row reader over a contract npz path (streams deflated or stored members)."""

    def __init__(self, path):
        self.path = Path(path)
        if not self.path.exists():
            raise ContractError(f"missing context file {self.path}")

    def small(self, member):
        return npz_small(self.path, member)

    def has(self, member) -> bool:
        with zipfile.ZipFile(self.path) as zf:
            return member + ".npy" in zf.namelist()

    def rows(self, member, rows, cols):
        return npz_rows(self.path, member, rows, cols)

    def describe(self):
        return str(self.path)


class ArraySource:
    """Row reader over in-memory / memory-mapped arrays (e.g. an A4 `ContextData`)."""

    def __init__(self, arrays: dict, name: str, chunk: int = 256):
        self.a, self.name, self.chunk = arrays, name, chunk

    def small(self, member):
        if member not in self.a or self.a[member] is None:
            raise ContractError(f"{self.name}: missing member {member!r}")
        return np.asarray(self.a[member])

    def has(self, member) -> bool:
        return member in self.a and self.a[member] is not None

    def rows(self, member, rows, cols):
        arr = self.a[member]
        rows = np.asarray(rows, dtype=np.int64)
        out = np.empty((rows.size, arr.shape[1] if cols is None else len(cols)), dtype=np.float32)
        for i0 in range(0, rows.size, self.chunk):
            blk = np.asarray(arr[rows[i0:i0 + self.chunk]])
            out[i0:i0 + self.chunk] = blk if cols is None else blk[:, cols]
        return out

    def describe(self):
        return self.name


class ControlOnlySource(ArraySource):
    """Held-out context as a predictor may see it: control-derived members only."""

    def small(self, member):
        if member not in CONTROL_MEMBERS:
            raise LeakageError(f"held-out context: member {member!r} is not control-only")
        return super().small(member)

    def rows(self, member, rows, cols):
        raise LeakageError("held-out context rows are never readable by a predictor")


def context_data_source(cd) -> ArraySource:
    """Adapter for an A4 `a4sealed.data.ContextData` (lfc/dcpm usually np.memmap)."""
    arrays = {"targets": cd.targets, "genes": cd.genes, "lfc": cd.lfc, "dcpm": cd.dcpm,
              "ctrl_cpm": cd.ctrl_cpm, "detected": cd.detected, "n_cells": cd.n_cells}
    for k in ("kd_self_lfc", "total_umi"):
        if k in cd.extras:
            arrays[k] = cd.extras[k]
    return ArraySource(arrays, f"ContextData:{cd.context_id}")


class FoldProblem:
    """All data one fold needs.  Held-out context: controls only.  Sources: label + query rows."""

    def __init__(self, pb_dir, manifest: dict, fold: dict, *, response: str = "lfc",
                 kappa: float = 1.0, query_splits=("val",), label_splits=("train",),
                 ref_genes=None, max_label_per_context=None, strict_nan: bool = True, kd_gate=None):
        self.pb_dir = Path(pb_dir)
        T = manifest["targets"]
        labels = frozenset().union(*[T[s] for s in label_splits])
        queries = frozenset().union(*[T[s] for s in query_splits]) if query_splits else frozenset()
        held = fold["held_out_context"]
        hsrc = NpzSource(self.pb_dir / f"{held}.npz")
        genes = hsrc.small("genes").astype(str)
        if ref_genes is None and GENE_NAMES_CSV.exists() and len(genes) == 18533:
            ref_genes = read_gene_names_csv(GENE_NAMES_CSV)
        if ref_genes is not None and not np.array_equal(genes, np.asarray(ref_genes).astype(str)):
            raise ContractError(f"{hsrc.path}: gene axis differs from the reference gene_names.csv order")
        mask, how = resolve_gene_mask(manifest["gene_mask"], genes, held, Path(manifest["path"]).parent)
        srcs = {s: NpzSource(self.pb_dir / f"{s}.npz") for s in fold["train_contexts"]}
        self._build(fold, genes, hsrc, srcs, labels, queries, mask, how, response=response, kappa=kappa,
                    max_label_per_context=max_label_per_context, strict_nan=strict_nan, kd_gate=kd_gate,
                    label_splits=label_splits, query_splits=query_splits)

    @classmethod
    def from_fold_inputs(cls, inputs, *, response="lfc", kappa=1.0, kd_gate=None,
                         max_label_per_context=None, gene_set="heldout_detected", strict_nan=True):
        """Build from an A4 `FoldInputs` (sources = ContextData, held-out = control summary only).
        Labels = inputs.label_targets (train split); queries = inputs.query_targets."""
        obj = cls.__new__(cls)
        obj.pb_dir = None
        genes = np.asarray(inputs.genes).astype(str)
        ho = inputs.heldout
        hsrc = ControlOnlySource({"genes": genes, "ctrl_cpm": ho.ctrl_cpm, "detected": ho.detected},
                                 f"heldout:{ho.context_id}")
        if gene_set == "heldout_detected":
            mask, how = np.asarray(ho.detected, dtype=bool).copy(), "held-out detected genes (controls)"
        elif gene_set == "manifest":
            mask, how = np.asarray(inputs.gene_mask, dtype=bool).copy(), "manifest gene_mask"
        else:
            raise ValueError("gene_set must be heldout_detected | manifest")
        fold = {"name": inputs.fold_id, "held_out_context": ho.context_id,
                "train_contexts": list(inputs.sources.keys())}
        srcs = {c: context_data_source(cd) for c, cd in inputs.sources.items()}
        obj._build(fold, genes, hsrc, srcs, frozenset(inputs.label_targets), frozenset(inputs.query_targets),
                   mask, how, response=response, kappa=kappa, max_label_per_context=max_label_per_context,
                   strict_nan=strict_nan, kd_gate=kd_gate, label_splits=("train",), query_splits=("query",))
        return obj

    def _build(self, fold, genes, hsrc, srcs, labels, queries, mask, how, *, response, kappa,
               max_label_per_context, strict_nan, kd_gate, label_splits, query_splits):
        if response not in ("lfc", "dcpm"):
            raise ContractError("response must be lfc or dcpm")
        if not (0.0 < float(kappa) <= 1.0):
            raise ContractError("kappa must be in (0, 1]")
        if response == "dcpm" and float(kappa) != 1.0:
            raise ContractError("kappa < 1 is only defined for response=lfc")
        self.response, self.kappa = response, float(kappa)
        self.kd_gate = None if kd_gate is None else float(kd_gate)
        self.fold, self.held, self.S = fold, fold["held_out_context"], list(fold["train_contexts"])
        if self.held in self.S:
            raise LeakageError("held-out context is also a training context")
        self.labels, self.queries = frozenset(labels), frozenset(queries)
        if self.labels & self.queries:
            raise LeakageError("label and query target sets overlap")
        self.log = {"fold": fold["name"], "held_out_context": self.held, "train_contexts": self.S,
                    "label_splits": list(label_splits), "query_splits": list(query_splits),
                    "n_label_targets": len(self.labels), "n_query_targets": len(self.queries),
                    "kd_gate": self.kd_gate, "contexts": {}}
        self.genes = genes
        G = len(genes)
        self.gene_mask = np.asarray(mask, dtype=bool)
        if self.gene_mask.shape != (G,) or not self.gene_mask.any():
            raise ContractError("gene mask shape mismatch or empty")
        self.log["gene_mask"] = {"how": how, "n": int(self.gene_mask.sum()), "G": G}
        self.gidx = np.flatnonzero(self.gene_mask)
        self.ctrl, self.det, self.ctrl_full, self.det_full = {}, {}, {}, {}
        self._hsrc = hsrc
        self._load_controls(self.held, hsrc, G)
        self.src = {}
        wanted = self.labels | self.queries
        for s in self.S:
            self.src[s] = self._load_source(s, srcs[s], wanted, max_label_per_context, strict_nan, genes)
        self._control_features()
        self.cache: dict = {}

    def _path(self, cid: str) -> Path:
        if self.pb_dir is None:
            raise ContractError("no pb_dir (built from FoldInputs)")
        p = self.pb_dir / f"{cid}.npz"
        if not p.exists():
            raise ContractError(f"missing context file {p}")
        return p

    def _load_controls(self, cid, src, G):
        ctrl = src.small("ctrl_cpm").astype(np.float64)
        det = src.small("detected").astype(bool)
        if ctrl.shape != (G,) or det.shape != (G,):
            raise ContractError(f"{src.describe()}: ctrl_cpm/detected shape mismatch")
        bad = int((~np.isfinite(ctrl) & det).sum()) + int((ctrl[det] < 0).sum())
        if bad:
            raise ContractError(f"{src.describe()}: {bad} non-finite or negative ctrl_cpm at detected genes")
        ctrl = np.where(det & np.isfinite(ctrl), ctrl, 0.0)
        self.ctrl_full[cid], self.det_full[cid] = ctrl, det
        self.ctrl[cid], self.det[cid] = ctrl[self.gidx], det[self.gidx]

    def _load_source(self, s, src, wanted, cap, strict_nan, genes) -> dict:
        if not np.array_equal(src.small("genes").astype(str), genes):
            raise ContractError(f"{src.describe()}: gene axis differs from the held-out context axis")
        G = len(genes)
        self._load_controls(s, src, G)
        tg = src.small("targets").astype(str)
        if len(set(tg.tolist())) != len(tg):
            raise ContractError(f"{src.describe()}: duplicated targets")
        ncells = src.small("n_cells").astype(np.float64)
        if ncells.shape != tg.shape:
            raise ContractError(f"{src.describe()}: n_cells / targets length mismatch")
        lab_in = sorted(t for t in tg.tolist() if t in self.labels)
        if cap is not None and len(lab_in) > int(cap):
            keep = set(sorted(lab_in, key=lambda t: hashlib.sha256(("A2cap|" + t).encode()).hexdigest())[:int(cap)])
        else:
            keep = set(lab_in)
        file_rows = np.array([i for i, t in enumerate(tg.tolist()) if t in keep or t in self.queries],
                             dtype=np.int64)
        targets = [str(tg[i]) for i in file_rows]
        is_label = np.array([t in keep for t in targets], dtype=bool)
        # label-quality gate (A3 advice: filter TRAINING LABELS on kd_self_lfc); inputs are never gated
        label_ok = is_label.copy()
        n_gated = 0
        if self.kd_gate is not None and src.has("kd_self_lfc"):
            kd = src.small("kd_self_lfc").astype(np.float64)[file_rows]
            bad_kd = np.isfinite(kd) & (kd > self.kd_gate)
            n_gated = int((is_label & bad_kd).sum())
            label_ok &= ~bad_kd
        Y = src.rows(self.response, file_rows, self.gidx)
        detm = self.det[s]
        nonfin = ~np.isfinite(Y)
        n_bad = int((nonfin & detm[None, :]).sum())
        if n_bad and strict_nan:
            raise ContractError(f"{src.describe()}: {n_bad} non-finite {self.response} values at detected genes")
        n_nan_undet = int((nonfin & ~detm[None, :]).sum())
        Y[nonfin] = 0.0
        n_nonzero_undet = int(np.count_nonzero(Y[:, ~detm]))
        Y[:, ~detm] = 0.0
        if self.response == "lfc":
            to_common(Y, self.ctrl[s], self.kappa)
        mu = _chunked_mean(Y, is_label)
        Y -= mu.astype(np.float32)[None, :]
        self.log["contexts"][s] = {
            "source": src.describe(), "n_targets_file": int(len(tg)), "n_rows_loaded": int(len(targets)),
            "n_label_rows": int(is_label.sum()), "n_label_rows_kd_gated": n_gated,
            "n_query_rows": int((~is_label).sum()),
            "n_label_dropped_by_cap": int(len(lab_in) - len(keep)),
            "n_detected_genes_in_set": int(detm.sum()), "n_undetected_genes_in_set": int((~detm).sum()),
            "n_nonfinite_at_undetected": n_nan_undet, "n_nonfinite_at_detected": n_bad,
            "n_nonzero_values_at_undetected_zeroed": n_nonzero_undet}
        return {"targets": targets, "row": {t: i for i, t in enumerate(targets)}, "Z": Y,
                "ncells": ncells[file_rows], "mu": mu, "det": detm, "path": src.describe(),
                "label_ok": label_ok}

    def _control_features(self):
        allc = self.S + [self.held]
        self.lx = {c: np.where(self.det[c], np.log2(1.0 + self.ctrl[c]), 0.0) for c in allc}
        pool = np.concatenate([self.lx[s][self.det[s]] for s in self.S])
        self.lx_mean = float(pool.mean()) if pool.size else 0.0
        sd = float(pool.std()) if pool.size else 1.0
        self.lx_sd = sd if sd > 0 else 1.0
        self.sim = {a: {b: self._sim(a, b) for b in allc} for a in allc}
        pairs = [self.sim[a][b] for a in self.S for b in self.S if a != b]
        self.sim_center = float(np.mean(pairs)) if pairs else 0.0
        self.embed = self._embedding(allc, J=3)
        self.log["control_similarity_to_held"] = {s: round(self.sim[self.held][s], 6) for s in self.S}

    def _sim(self, a, b) -> float:
        if a == b:
            return 1.0
        m = self.det[a] & self.det[b] & ((self.ctrl[a] >= 1.0) | (self.ctrl[b] >= 1.0))
        if m.sum() < 3:
            return 0.0
        xa, xb = self.lx[a][m], self.lx[b][m]
        if xa.std() == 0 or xb.std() == 0:
            return 0.0
        return float(np.corrcoef(xa, xb)[0, 1])

    def _embedding(self, allc, J):
        m = np.logical_and.reduce([self.det[c] for c in allc])
        X = np.stack([self.lx[c][m] for c in allc]) if m.any() else np.zeros((len(allc), 1))
        X = X - X.mean(0, keepdims=True)
        U, sv, Vt = np.linalg.svd(X, full_matrices=False)
        for j in range(Vt.shape[0]):
            if Vt[j, np.argmax(np.abs(Vt[j]))] < 0:
                U[:, j], Vt[j] = -U[:, j], -Vt[j]
        coords = U * sv
        sd = coords.std(0)
        coords = coords / np.where(sd > 1e-12, sd, 1.0)
        coords[:, sd <= 1e-12] = 0.0
        out = np.zeros((len(allc), J))
        jj = min(J, coords.shape[1])
        out[:, :jj] = coords[:, :jj]
        return {c: out[i] for i, c in enumerate(allc)}

    def gene_features(self, s, c, names) -> np.ndarray:
        m, sd = self.lx_mean, self.lx_sd
        Gm = len(self.gidx)
        rows = []
        for nm in names:
            if nm == "bias":
                rows.append(np.ones(Gm))
            elif nm == "expr_tgt":
                rows.append((self.lx[c] - m) / sd)
            elif nm == "expr_src":
                rows.append((self.lx[s] - m) / sd)
            elif nm == "expr_absdiff":
                rows.append(np.abs(self.lx[c] - self.lx[s]) / sd)
            elif nm == "ctx_sim":
                rows.append(np.full(Gm, self.sim[s][c] - self.sim_center))
            else:
                raise ValueError(f"unknown gene feature {nm}")
        return np.stack(rows)

    def gene_feature_stack(self, c, names) -> np.ndarray:
        return np.stack([self.gene_features(s, c, names) for s in self.S])  # (nS, na, Gm)

    def view(self, allowed) -> "DataView":
        return DataView(self, allowed)

    def label_fingerprint(self) -> str:
        h = hashlib.sha256()
        for s in self.S:
            h.update(s.encode())
            h.update(sha256_array(self.src[s]["mu"]).encode())
        return h.hexdigest()


class DataView:
    """Row access restricted to an allowed target set (label set for fit, query set for predict)."""

    def __init__(self, prob: FoldProblem, allowed):
        self.p = prob
        self.allowed = frozenset(allowed)

    def _check(self, targets):
        bad = [t for t in targets if t not in self.allowed]
        if bad:
            raise LeakageError(f"access to {len(bad)} non-permitted target rows, e.g. {bad[:3]}")

    def targets_of(self, c) -> list:
        """Rows usable as LABELS / fit rows (label targets pass the kd gate; query targets as is)."""
        src, labels = self.p.src[c], self.p.labels
        return [t for t in src["targets"] if t in self.allowed and (t not in labels or src["label_ok"][src["row"][t]])]

    def label_pairs(self) -> set:
        """Every (context, target) row this view can return -- the declared training-label superset."""
        return {(c, t) for c in self.p.S for t in self.p.src[c]["targets"] if t in self.allowed}

    def present(self, c, targets) -> np.ndarray:
        row = self.p.src[c]["row"]
        return np.array([t in row and t in self.allowed for t in targets], dtype=bool)

    def get(self, c, targets):
        self._check(targets)
        src = self.p.src[c]
        idx = np.array([src["row"].get(t, -1) for t in targets], dtype=np.int64)
        ok = idx >= 0
        out = np.zeros((len(targets), len(self.p.gidx)), dtype=np.float32)
        if ok.any():
            out[ok] = src["Z"][idx[ok]]
        return out, ok

    def ncells(self, c, targets) -> np.ndarray:
        self._check(targets)
        src = self.p.src[c]
        return np.array([src["ncells"][src["row"][t]] if t in src["row"] else np.nan for t in targets])


# ----------------------------------------------------------------------------------------------
# shared helpers for the models
# ----------------------------------------------------------------------------------------------
def _chunks(seq, n):
    for i in range(0, len(seq), n):
        yield i, seq[i:i + n]


def _target_stats(view: DataView, s) -> dict:
    labs = view.targets_of(s)
    nd = max(int(view.p.src[s]["det"].sum()), 1)
    if not labs:
        return {"e_med": 0.0, "e_mad": 1.0, "n_med": 0.0, "n_mad": 1.0}
    le = []
    for _, ch in _chunks(labs, 1024):
        x, _ = view.get(s, ch)
        le.append(np.log((x.astype(np.float64) ** 2).sum(1) / nd + 1e-12))
    le = np.concatenate(le)
    ln = np.log(np.maximum(np.nan_to_num(view.ncells(s, labs), nan=1.0), 1.0))

    def med_mad(v):
        med = float(np.median(v))
        mad = 1.4826 * float(np.median(np.abs(v - med)))
        return med, (mad if mad > 1e-6 else 1.0)

    em, ea = med_mad(le)
    nm, na = med_mad(ln)
    return {"e_med": em, "e_mad": ea, "n_med": nm, "n_mad": na}


def _target_feature_values(x, ncells, st, nd) -> np.ndarray:
    """(n, 3) = [one, energy, ncells]; inputs only (source rows of the target itself)."""
    e = (x.astype(np.float64) ** 2).sum(1) / max(nd, 1)
    le = np.log(e + 1e-12)
    ln = np.log(np.maximum(np.nan_to_num(ncells, nan=1.0), 1.0))
    return np.stack([np.ones_like(le),
                     np.clip((le - st["e_med"]) / st["e_mad"], -3.0, 3.0),
                     np.clip((ln - st["n_med"]) / st["n_mad"], -3.0, 3.0)], 1)


def _rows_matmul(view, s, labs, M, t_chunk):
    out = np.empty((len(labs), M.shape[1]))
    for i0, ch in _chunks(labs, t_chunk):
        x, _ = view.get(s, ch)
        out[i0:i0 + len(ch)] = x.astype(np.float64) @ M
    return out


def _rows_tmatmul(view, s, labs, Q, t_chunk):
    acc = np.zeros((len(view.p.gidx), Q.shape[1]))
    for i0, ch in _chunks(labs, t_chunk):
        x, _ = view.get(s, ch)
        acc += x.T.astype(np.float64) @ Q[i0:i0 + len(ch)]
    return acc


def _sign_fix_columns(V):
    for j in range(V.shape[1]):
        if V[np.argmax(np.abs(V[:, j])), j] < 0:
            V[:, j] = -V[:, j]
    return V


def _gram_svd(X, l):
    """Top-l singular values / right vectors via the smaller Gram matrix (fast for wide X)."""
    X = np.asarray(X, dtype=np.float64)
    n, g = X.shape
    K = X @ X.T if n <= g else X.T @ X
    ev, W = np.linalg.eigh((K + K.T) / 2.0)
    order = np.argsort(-ev, kind="stable")[:int(l)]
    sv = np.sqrt(np.maximum(ev[order], 0.0))
    good = sv > (sv[0] * 1e-7 if sv.size and sv[0] > 0 else np.inf)
    sv, W = sv[good], W[:, order][:, good]
    Vt = (W.T @ X) / sv[:, None] if n <= g else W.T
    return sv, Vt


def gene_basis(view: DataView, r: int, seed: int, oversample: int = 10, n_power: int = 3,
               t_chunk: int = 2048) -> np.ndarray:
    """Orthonormal (Gm, r) gene-program basis from LABEL rows of the training contexts only.

    Merge of per-context truncated SVDs (each context weighted 1/sqrt(T_c) so contexts count
    equally); exact SVD for small blocks, seeded randomized SVD otherwise."""
    P = view.p
    key = ("basis", int(r), int(seed), int(oversample), int(n_power))
    if key in P.cache:
        return P.cache[key]
    Gm = len(P.gidx)
    blocks = []
    for s in P.S:
        labs = view.targets_of(s)
        n = len(labs)
        if n == 0:
            continue
        lw = min(int(r) + int(oversample), n, Gm)
        if n * Gm <= 2e7:
            X, _ = view.get(s, labs)
            sv, Vt = _gram_svd(X, lw)
        else:
            rng = np.random.default_rng(stable_seed(seed, s))
            Om = rng.standard_normal((Gm, lw))
            Q, _ = np.linalg.qr(_rows_matmul(view, s, labs, Om, t_chunk))
            for _ in range(int(n_power)):
                Qz, _ = np.linalg.qr(_rows_tmatmul(view, s, labs, Q, t_chunk))
                Q, _ = np.linalg.qr(_rows_matmul(view, s, labs, Qz, t_chunk))
            sv, Vt = _gram_svd(_rows_tmatmul(view, s, labs, Q, t_chunk).T, lw)
        if sv.size:
            blocks.append(sv[:, None] * Vt / np.sqrt(n))
    if not blocks:
        raise ContractError("no label rows in any training context")
    sv, Vt = _gram_svd(np.vstack(blocks), int(r))
    if not sv.size:
        raise ContractError("label rows of the training contexts are all zero")
    V, _ = np.linalg.qr(Vt.T)  # re-orthonormalise; keeps the leading-column nesting
    V = _sign_fix_columns(V)
    P.cache[key] = V
    return V


def masked_projector(V: np.ndarray, det: np.ndarray, ridge: float) -> np.ndarray:
    """(Gm, r) W with x @ W = argmin_z ||x[det] - V[det] z||^2 + ridge*tr/r ||z||^2 (undetected = missing)."""
    Vd = V * det.astype(np.float64)[:, None]
    H = Vd.T @ Vd
    lam = float(ridge) * max(float(np.trace(H)) / max(H.shape[0], 1), 1e-12)
    return Vd @ np.linalg.inv(H + lam * np.eye(H.shape[0]))


def project_label_rows(view: DataView, s, V, t_chunk: int = 2048, ridge: float = 1e-2):
    labs = view.targets_of(s)
    W = masked_projector(V, view.p.src[s]["det"], ridge)
    return labs, {t: i for i, t in enumerate(labs)}, _rows_matmul(view, s, labs, W, t_chunk)


# ----------------------------------------------------------------------------------------------
# models
# ----------------------------------------------------------------------------------------------
COMMON_DEFAULTS = {"response": "lfc", "kappa": 1.0, "mean_mode": "avg", "tau": 0.0,
                   "seed": 20261017}
DEFAULTS = {
    "ridge_stack": {"rho": 1.0, "gene_features": list(GENE_FEATURES_ALL),
                    "target_features": ["one", "energy", "ncells"], "lam_shared": 1e-2,
                    "lam_dev": 1.0, "lam_gene": None, "t_chunk": 512, "g_chunk": 1024},
    "mean": {"rho": 1.0, "lam_shared": 1e-2, "t_chunk": 512, "g_chunk": 1024},
    "rrr": {"rho": 1.0, "r": 128, "k": 16, "lam": 1e-2, "sim_interaction": False,
            "svd_oversample": 10, "svd_power_iter": 3, "proj_ridge": 1e-2, "t_chunk": 2048},
    "tensor": {"r": 128, "k": 16, "lam_u": 1e-2, "lam_A": 1e-2, "context_map": "kernel",
               "emb_dim": 1, "emb_pen": 10.0, "n_iter": 100, "tol": 1e-8,
               "svd_oversample": 10, "svd_power_iter": 3, "proj_ridge": 1e-2, "t_chunk": 2048},
}


class _Base:
    family = ""

    def __init__(self, **params):
        allowed = set(COMMON_DEFAULTS) | set(DEFAULTS[self.family])
        unknown = set(params) - allowed
        if unknown:
            raise ValueError(f"{self.family}: unknown params {sorted(unknown)}")
        self.prm = {**COMMON_DEFAULTS, **DEFAULTS[self.family], **params}
        if self.prm["mean_mode"] not in ("zero", "avg", "avg_fit"):
            raise ValueError("mean_mode must be zero | avg | avg_fit")
        self.state: dict = {}
        self.info: dict = {}

    # common-response (across-target mean) model of the held-out context: control-only weights
    def _fit_mean(self, view):
        P, mode, tau = view.p, self.prm["mean_mode"], float(self.prm["tau"])
        if mode == "zero":
            g = 0.0
        elif mode == "avg":
            g = 1.0
        else:
            num = den = 0.0
            for c in P.S:
                others = [s for s in P.S if s != c]
                if not others:
                    continue
                w = _softmax(tau * np.array([P.sim[c][s] for s in others]))
                mh = sum(wi * P.src[s]["mu"] for wi, s in zip(w, others))
                d = P.det[c]
                num += float((mh * P.src[c]["mu"])[d].sum())
                den += float((mh ** 2)[d].sum())
            g = num / den if den > 0 else 0.0
        self.state["mean_gamma"] = np.array([g])

    def mean_vector(self, P) -> np.ndarray:
        w = _softmax(float(self.prm["tau"]) * np.array([P.sim[P.held][s] for s in P.S]))
        mu = sum(wi * P.src[s]["mu"] for wi, s in zip(w, P.S))
        return float(self.state["mean_gamma"][0]) * mu

    def fit(self, view: DataView):
        self._fit_mean(view)
        self._fit(view)
        return self

    def fingerprint(self) -> str:
        h = hashlib.sha256(self.family.encode())
        for k in sorted(self.state):
            h.update(k.encode())
            h.update(sha256_array(np.asarray(self.state[k], dtype=np.float64)).encode())
        return h.hexdigest()


# ---- (a) ridge_stack ------------------------------------------------------------------------
def _avail_factor(pres, detS, rho):
    """(n, Gm) = navail(t, g)^-rho, navail = number of sources that have target t AND detect gene g."""
    nav = pres.astype(np.float64) @ detS
    return np.where(nav > 0, np.maximum(nav, 1.0) ** (-float(rho)), 0.0)


def m1_task_moments(view: DataView, c_lab, tstats, rho, t_chunk=512, g_chunk=1024) -> dict:
    """Per-gene sufficient statistics of one leave-one-training-context-out pseudo-task.

    Label context c_lab, sources = the other training contexts, rows = LABEL targets of c_lab
    with >= 1 other source.  Column (s, b) for row t, gene g: b(t,s) * x_s[t,g] / navail(t)^rho.
    Returns M[g] (I x I), N[g] (I), Y2[g], I = nS * len(TARGET_FEATURES_ALL)."""
    P = view.p
    S, nS, nb, Gm = P.S, len(P.S), len(TARGET_FEATURES_ALL), len(P.gidx)
    labs = view.targets_of(c_lab)
    pres = np.zeros((len(labs), nS), dtype=bool)
    for si, s in enumerate(S):
        if s != c_lab and labs:
            pres[:, si] = view.present(s, labs)
    navail = pres.sum(1)
    keep = navail > 0
    labs = [t for t, k in zip(labs, keep) if k]
    pres = pres[keep]
    n, I = len(labs), nS * nb
    M, N, Y2 = np.zeros((Gm, I, I)), np.zeros((Gm, I)), np.zeros(Gm)
    info = {"task": c_lab, "n_rows": n, "n_label_rows_without_source": int((~keep).sum())}
    if n == 0:
        return {"M": M, "N": N, "Y2": Y2, "info": info}
    wrow = 1.0 / n
    detS = np.stack([P.src[s]["det"] if s != c_lab else np.zeros(Gm, dtype=bool) for s in S]).astype(np.float64)
    for t0, ch in _chunks(labs, t_chunk):
        nc = len(ch)
        fac = _avail_factor(pres[t0:t0 + nc], detS, rho)
        y, _ = view.get(c_lab, ch)
        Xs, TF = [], np.zeros((nc, nS, nb))
        for si, s in enumerate(S):
            if s == c_lab:
                Xs.append(None)
                continue
            x, ok = view.get(s, ch)
            nd = int(P.src[s]["det"].sum())
            TF[:, si, :] = _target_feature_values(x, view.ncells(s, ch), tstats[s], nd) * ok[:, None]
            Xs.append(x.astype(np.float64) * fac)
        for g0 in range(0, Gm, g_chunk):
            g1 = min(Gm, g0 + g_chunk)
            Xg = np.zeros((g1 - g0, I, nc))
            for si, x in enumerate(Xs):
                if x is None:
                    continue
                xt = x[:, g0:g1].T
                for b in range(nb):
                    Xg[:, si * nb + b, :] = xt * TF[:, si, b][None, :]
            yt = y[:, g0:g1].T.astype(np.float64)
            M[g0:g1] += wrow * np.matmul(Xg, Xg.transpose(0, 2, 1))
            N[g0:g1] += wrow * np.matmul(Xg, yt[:, :, None])[:, :, 0]
            Y2[g0:g1] += wrow * (yt ** 2).sum(1)
    d = P.src[c_lab]["det"].astype(np.float64)
    M *= d[:, None, None]
    N *= d[:, None]
    Y2 *= d
    return {"M": M, "N": N, "Y2": Y2, "info": info}


def m1_normal_equations(moms, As, bsel, nS):
    nb_all, nb, na = len(TARGET_FEATURES_ALL), len(bsel), As[0].shape[1]
    Pn = nS * na * nb
    XtX, XtY = np.zeros((Pn, Pn)), np.zeros(Pn)
    for mom, A in zip(moms, As):
        Gm = mom["Y2"].shape[0]
        M5 = mom["M"].reshape(Gm, nS, nb_all, nS, nb_all)[:, :, bsel][:, :, :, :, bsel]
        N3 = mom["N"].reshape(Gm, nS, nb_all)[:, :, bsel]
        XtX += np.einsum("iag,jcg,gibjd->iabjcd", A, A, M5, optimize=True).reshape(Pn, Pn)
        XtY += np.einsum("iag,gib->iab", A, N3, optimize=True).reshape(Pn)
    return XtX, XtY


def m1_ridge(XtX, XtY, nS, K, lam_shared, lam_dev):
    """theta_s = theta_shared + theta_dev_s; ridge relative to mean diagonal of XtX."""
    Pn = nS * K
    scale = float(np.trace(XtX)) / Pn
    scale = scale if scale > 0 else 1.0
    E_sh = np.tile(np.eye(K), (nS, 1))
    if lam_dev is None:
        E, pen = E_sh, np.full(K, float(lam_shared))
    else:
        if float(lam_dev) <= 0:
            raise ValueError("lam_dev must be > 0 (or None for shared-only)")
        E = np.hstack([E_sh, np.eye(Pn)])
        pen = np.concatenate([np.full(K, float(lam_shared)), np.full(Pn, float(lam_dev))])
    H = E.T @ XtX @ E + np.diag(pen * scale)
    h = E.T @ XtY
    try:
        sol = np.linalg.solve(H, h)
    except np.linalg.LinAlgError:
        sol = np.linalg.lstsq(H, h, rcond=None)[0]
    return (E @ sol).reshape(nS, K)


def m1_gene_residual(moms, As, bsel, theta3, nS, lam_gene):
    """Per-gene, per-source ridge deviation delta_s(g) shrunk to the feature model (1 backfit)."""
    nb_all = len(TARGET_FEATURES_ALL)
    Gm = moms[0]["Y2"].shape[0]
    R, M1 = np.zeros((Gm, nS)), np.zeros((Gm, nS, nS))
    for mom, A in zip(moms, As):
        M5 = mom["M"].reshape(Gm, nS, nb_all, nS, nb_all)
        tt = np.einsum("iab,iag->gib", theta3, A)
        Mx = M5[:, :, 0][:, :, :, bsel]
        R += mom["N"].reshape(Gm, nS, nb_all)[:, :, 0] - np.einsum("gijd,gjd->gi", Mx, tt)
        M1 += M5[:, :, 0, :, 0]
    sc = np.trace(M1, axis1=1, axis2=2) / nS
    sc = np.where(sc > 0, sc, 1.0)
    H = M1 + (float(lam_gene) * sc)[:, None, None] * np.eye(nS)[None]
    return np.linalg.solve(H, R[:, :, None])[:, :, 0].T  # (nS, Gm)


class RidgeStack(_Base):
    """(a) y_c[t,g] = sum_s x_s[t,g]/navail^rho * (sum_{a,b} theta[s,a,b] a(g;s,c) b(t;s) + delta_s(g))."""
    family = "ridge_stack"

    def _names(self):
        gf, tf = list(self.prm["gene_features"]), list(self.prm["target_features"])
        for n in gf:
            if n not in GENE_FEATURES_ALL:
                raise ValueError(f"unknown gene feature {n}")
        for n in tf:
            if n not in TARGET_FEATURES_ALL:
                raise ValueError(f"unknown target feature {n}")
        if self.prm.get("lam_gene") is not None and "one" not in tf:
            raise ValueError("lam_gene requires target feature 'one'")
        return gf, tf

    def _fit(self, view):
        P, prm = view.p, self.prm
        gf, tf = self._names()
        nS = len(P.S)
        tstats = {s: _target_stats(view, s) for s in P.S}
        mkey = ("m1_moments", float(prm["rho"]), int(prm["t_chunk"]), int(prm["g_chunk"]))
        if mkey not in P.cache:
            P.cache[mkey] = [m1_task_moments(view, c, tstats, prm["rho"], prm["t_chunk"], prm["g_chunk"])
                             for c in P.S]
        moms = P.cache[mkey]
        bsel = [TARGET_FEATURES_ALL.index(n) for n in tf]
        As = [P.gene_feature_stack(c, gf) for c in P.S]
        nkey = mkey + ("normal", tuple(gf), tuple(tf))
        if nkey not in P.cache:
            P.cache[nkey] = m1_normal_equations(moms, As, bsel, nS)
        XtX, XtY = P.cache[nkey]
        K = len(gf) * len(tf)
        theta = m1_ridge(XtX, XtY, nS, K, prm["lam_shared"],
                         prm.get("lam_dev") if self.family == "ridge_stack" else None)
        theta3 = theta.reshape(nS, len(gf), len(tf))
        self.state["theta"] = theta3
        if self.family == "ridge_stack" and prm.get("lam_gene") is not None:
            self.state["delta"] = m1_gene_residual(moms, As, bsel, theta3, nS, prm["lam_gene"])
        for s in P.S:
            st = tstats[s]
            self.state[f"tstats::{s}"] = np.array([st["e_med"], st["e_mad"], st["n_med"], st["n_mad"]])
        self.info["tasks"] = [m["info"] for m in moms]

    def predict_centered(self, view, targets) -> np.ndarray:
        P, prm = view.p, self.prm
        gf, tf = self._names()
        bsel = [TARGET_FEATURES_ALL.index(n) for n in tf]
        theta3, delta = self.state["theta"], self.state.get("delta")
        A = P.gene_feature_stack(P.held, gf)
        tt = np.einsum("iab,iag->ibg", theta3, A)
        out = np.zeros((len(targets), len(P.gidx)), dtype=np.float32)
        for t0, ch in _chunks(list(targets), int(prm["t_chunk"])):
            got = [view.get(s, ch) for s in P.S]
            detS = np.stack([P.src[s]["det"] for s in P.S]).astype(np.float64)
            fac = _avail_factor(np.stack([ok for _, ok in got], 1), detS, prm["rho"])
            acc = np.zeros((len(ch), len(P.gidx)))
            for si, (s, (x, ok)) in enumerate(zip(P.S, got)):
                if not ok.any():
                    continue
                v = self.state[f"tstats::{s}"]
                st = {"e_med": v[0], "e_mad": v[1], "n_med": v[2], "n_mad": v[3]}
                tfv = _target_feature_values(x, view.ncells(s, ch), st, int(P.src[s]["det"].sum()))[:, bsel]
                coef = tfv @ tt[si]
                if delta is not None:
                    coef = coef + delta[si][None, :]
                acc += x.astype(np.float64) * coef
            out[t0:t0 + len(ch)] = acc * fac
        return out


class MeanTransfer(RidgeStack):
    """Baseline: gamma * mean of available (centered) source responses; gamma fitted (ridge)."""
    family = "mean"

    def _names(self):
        return ["bias"], ["one"]


# ---- (b) reduced-rank regression ------------------------------------------------------------
class RRR(_Base):
    """(b) V^T y_c = B_k^T [V^T x_s / navail^rho (, sim~(s,c) V^T x_s / navail^rho)]_s, rank(B_k) = k."""
    family = "rrr"

    def _design(self, P, c, rows_by_src, n, r, simint):
        """rows_by_src: list over sources of (ok mask, projected rows (n, r) or None)."""
        nS = len(P.S)
        D = nS * r * (2 if simint else 1)
        X = np.zeros((n, D))
        navail = np.zeros(n)
        for ok, _ in rows_by_src:
            if ok is not None:
                navail += ok
        fac = np.where(navail > 0, np.maximum(navail, 1) ** (-float(self.prm["rho"])), 0.0)
        for si, (ok, Pr) in enumerate(rows_by_src):
            if ok is None:
                continue
            blk = Pr * fac[:, None]
            X[:, si * r:(si + 1) * r] = blk
            if simint:
                X[:, (nS + si) * r:(nS + si + 1) * r] = blk * (P.sim[P.S[si]][c] - P.sim_center)
        return X, navail

    def _fit(self, view):
        P, prm = view.p, self.prm
        V = gene_basis(view, prm["r"], prm["seed"], prm["svd_oversample"], prm["svd_power_iter"], prm["t_chunk"])
        r, nS, simint = V.shape[1], len(P.S), bool(prm["sim_interaction"])
        pkey = ("proj", V.shape, sha256_array(V), float(prm["proj_ridge"]))
        if pkey not in P.cache:
            P.cache[pkey] = {s: project_label_rows(view, s, V, prm["t_chunk"], prm["proj_ridge"]) for s in P.S}
        proj = P.cache[pkey]
        xkey = pkey + ("rrr_xtx", float(prm["rho"]), simint)
        if xkey not in P.cache:
            D = nS * r * (2 if simint else 1)
            XtX, XtY = np.zeros((D, D)), np.zeros((D, r))
            tasks = []
            for c in P.S:
                labs, _, Pc = proj[c]
                pres = np.stack([np.array([t in proj[s][1] for t in labs], dtype=bool) if s != c
                                 else np.zeros(len(labs), dtype=bool) for s in P.S], 1) if labs else np.zeros((0, nS), bool)
                keep = np.flatnonzero(pres.sum(1) > 0)
                tasks.append({"task": c, "n_rows": int(keep.size),
                              "n_label_rows_without_source": int(len(labs) - keep.size)})
                if keep.size == 0:
                    continue
                w = 1.0 / keep.size
                for i0 in range(0, keep.size, int(prm["t_chunk"])):
                    kk = keep[i0:i0 + int(prm["t_chunk"])]
                    rows_by_src = []
                    for si, s in enumerate(P.S):
                        if s == c:
                            rows_by_src.append((None, None))
                            continue
                        ok = pres[kk, si]
                        Pr = np.zeros((kk.size, r))
                        if ok.any():
                            Pr[ok] = proj[s][2][[proj[s][1][labs[j]] for j in kk[ok]]]
                        rows_by_src.append((ok, Pr))
                    X, _ = self._design(P, c, rows_by_src, kk.size, r, simint)
                    XtX += w * (X.T @ X)
                    XtY += w * (X.T @ Pc[kk])
            P.cache[xkey] = (XtX, XtY, tasks)
        XtX, XtY, tasks = P.cache[xkey]
        D = XtX.shape[0]
        scale = float(np.trace(XtX)) / D
        scale = scale if scale > 0 else 1.0
        B = np.linalg.solve(XtX + float(prm["lam"]) * scale * np.eye(D), XtY)
        F = B.T @ XtX @ B
        ev, evec = np.linalg.eigh((F + F.T) / 2)
        order = np.argsort(-ev, kind="stable")[:min(int(prm["k"]), r)]
        Qk = _sign_fix_columns(evec[:, order].copy())
        self.state["V"], self.state["Bk"] = V, B @ Qk @ Qk.T
        self.info["tasks"] = tasks

    def predict_centered(self, view, targets) -> np.ndarray:
        P, prm = view.p, self.prm
        V, Bk = self.state["V"], self.state["Bk"]
        r = V.shape[1]
        out = np.zeros((len(targets), len(P.gidx)), dtype=np.float32)
        for t0, ch in _chunks(list(targets), int(prm["t_chunk"])):
            rows_by_src = []
            for s in P.S:
                x, ok = view.get(s, ch)
                W = masked_projector(V, P.src[s]["det"], prm["proj_ridge"])
                rows_by_src.append((ok, x.astype(np.float64) @ W))
            X, _ = self._design(P, P.held, rows_by_src, len(ch), r, bool(prm["sim_interaction"]))
            out[t0:t0 + len(ch)] = (X @ Bk) @ V.T
        return out


# ---- (c) masked tensor factorisation ----------------------------------------------------------
def _u_step(A, Zr, m, w, lam_u):
    T, nS, _ = Zr.shape
    k = A.shape[2]
    rhs = np.zeros((T, k))
    for c in range(nS):
        if w[c] > 0 and m[:, c].any():
            rhs += (w[c] * m[:, c, None]) * (Zr[:, c] @ A[c])
    codes = m.astype(np.int64) @ (np.int64(1) << np.arange(nS, dtype=np.int64))
    AtA = [A[c].T @ A[c] for c in range(nS)]
    U = np.zeros((T, k))
    for code in np.unique(codes):
        cs = [c for c in range(nS) if (int(code) >> c) & 1 and w[c] > 0]
        if not cs:
            continue
        idx = np.flatnonzero(codes == code)
        H = sum(w[c] * AtA[c] for c in cs) + float(lam_u) * np.eye(k)
        U[idx] = np.linalg.solve(H, rhs[idx].T).T
    return U


class Tensor(_Base):
    """(c) V^T y_c[t] ~= A_c u_t;  A_c free (kernel map) or A_c = sum_j E[c,j] A_j (linear map),
    E[c] = [1, control-PCA embedding of c];  u_t fitted on label rows, folded in for queries."""
    family = "tensor"

    def _E(self, P, c):
        J = int(self.prm["emb_dim"])
        return np.concatenate([[1.0], P.embed[c][:J]])

    def _fit(self, view):
        P, prm = view.p, self.prm
        if prm["context_map"] not in ("kernel", "linear"):
            raise ValueError("context_map must be kernel | linear")
        V = gene_basis(view, prm["r"], prm["seed"], prm["svd_oversample"], prm["svd_power_iter"], prm["t_chunk"])
        r, nS, k = V.shape[1], len(P.S), int(prm["k"])
        pkey = ("proj", V.shape, sha256_array(V), float(prm["proj_ridge"]))
        if pkey not in P.cache:
            P.cache[pkey] = {s: project_label_rows(view, s, V, prm["t_chunk"], prm["proj_ridge"]) for s in P.S}
        proj = P.cache[pkey]
        tu = sorted(set().union(*[set(proj[s][0]) for s in P.S]))
        pos = {t: i for i, t in enumerate(tu)}
        Zr, m = np.zeros((len(tu), nS, r)), np.zeros((len(tu), nS), dtype=bool)
        for si, s in enumerate(P.S):
            labs, _, Pr = proj[s]
            idx = [pos[t] for t in labs]
            Zr[idx, si], m[idx, si] = Pr, True
        Tc = m.sum(0).astype(np.float64)
        w = np.where(Tc > 0, Tc[Tc > 0].mean() / np.maximum(Tc, 1), 0.0)
        s2 = float((w[None, :, None] * Zr ** 2).sum() / max((w * Tc).sum(), 1e-300))
        sig = np.sqrt(s2) if s2 > 0 else 1.0
        Zr /= sig
        z2 = [float((Zr[m[:, c], c] ** 2).sum()) for c in range(nS)]
        Rw = (np.sqrt(w)[None, :, None] * Zr)[m]
        ev, evec = np.linalg.eigh(Rw.T @ Rw)
        order = np.argsort(-ev, kind="stable")[:k]
        Q0 = _sign_fix_columns(evec[:, order].copy()) * np.sqrt(np.maximum(ev[order], 0) / max(len(Rw), 1))
        if Q0.shape[1] < k:
            Q0 = np.hstack([Q0, np.zeros((r, k - Q0.shape[1]))])
        lin = prm["context_map"] == "linear"
        E = np.stack([self._E(P, c) for c in P.S])
        J1 = E.shape[1]
        A = np.repeat(Q0[None], nS, 0)
        Ab = np.zeros((J1, r, k))
        Ab[0] = Q0
        lam_u, lam_A = float(prm["lam_u"]), float(prm["lam_A"])
        prev, it_run, loss = None, 0, np.nan
        for it in range(int(prm["n_iter"])):
            U = _u_step(A, Zr, m, w, lam_u)
            stats = []
            for c in range(nS):
                sel = m[:, c]
                stats.append((U[sel].T @ U[sel], Zr[sel, c].T @ U[sel]))
            if not lin:
                for c in range(nS):
                    if w[c] > 0:
                        Cuu, Czu = stats[c]
                        A[c] = np.linalg.solve(Cuu + (lam_A / w[c]) * np.eye(k), Czu.T).T
                penA = lam_A * float((A ** 2).sum())
            else:
                L, Rr = np.zeros((J1 * k, J1 * k)), np.zeros((r, J1 * k))
                for c in range(nS):
                    if w[c] > 0:
                        Cuu, Czu = stats[c]
                        L += w[c] * np.kron(np.outer(E[c], E[c]), Cuu)
                        Rr += w[c] * np.kron(E[c][None, :], Czu)
                pen = np.diag(np.concatenate([np.full(k, lam_A), np.full((J1 - 1) * k, lam_A * float(prm["emb_pen"]))]))
                Abig = np.linalg.solve(L + pen, Rr.T).T
                Ab = np.stack([Abig[:, j * k:(j + 1) * k] for j in range(J1)])
                A = np.einsum("cj,jrk->crk", E, Ab)
                penA = float(np.sum(np.diag(pen)[None, :] * Abig ** 2))
            loss = penA + lam_u * float((U ** 2).sum())
            for c in range(nS):
                if w[c] > 0 and m[:, c].any():
                    Cuu, Czu = stats[c]
                    loss += w[c] * (z2[c] - 2.0 * float((A[c] * Czu).sum()) + float(((A[c].T @ A[c]) * Cuu).sum()))
            it_run = it + 1
            if prev is not None and abs(prev - loss) <= float(prm["tol"]) * max(abs(prev), 1e-300):
                break
            prev = loss
        self.state.update({"V": V, "A": A, "Ab": Ab, "w": w, "sig": np.array([sig])})
        self.info.update({"n_iter_run": it_run, "final_loss": float(loss), "n_label_targets": len(tu),
                          "rows_per_context": {s: int(Tc[i]) for i, s in enumerate(P.S)}})

    def held_map(self, P):
        if self.prm["context_map"] == "kernel":
            w = self.state["w"]
            kap = _softmax(float(self.prm["tau"]) * np.array([P.sim[P.held][s] for s in P.S]))
            kap = np.where(w > 0, kap, 0.0)
            kap = kap / kap.sum() if kap.sum() > 0 else kap
            return np.einsum("c,crk->rk", kap, self.state["A"])
        return np.einsum("j,jrk->rk", self._E(P, P.held), self.state["Ab"])

    def predict_centered(self, view, targets) -> np.ndarray:
        P, prm = view.p, self.prm
        V, A, w, sig = self.state["V"], self.state["A"], self.state["w"], float(self.state["sig"][0])
        Ah = self.held_map(P)
        nS, r = len(P.S), V.shape[1]
        out = np.zeros((len(targets), len(P.gidx)), dtype=np.float32)
        for t0, ch in _chunks(list(targets), int(prm["t_chunk"])):
            Zq, mq = np.zeros((len(ch), nS, r)), np.zeros((len(ch), nS), dtype=bool)
            for si, s in enumerate(P.S):
                x, ok = view.get(s, ch)
                W = masked_projector(V, P.src[s]["det"], prm["proj_ridge"])
                Zq[:, si] = (x.astype(np.float64) @ W) / sig
                mq[:, si] = ok
            U = _u_step(A, Zq, mq, w, float(prm["lam_u"]))
            out[t0:t0 + len(ch)] = sig * ((U @ Ah.T) @ V.T)
        return out


MODELS = {"mean": MeanTransfer, "ridge_stack": RidgeStack, "rrr": RRR, "tensor": Tensor}


def make_model(family: str, params: dict):
    if family not in MODELS:
        raise ValueError(f"unknown model family {family}")
    return MODELS[family](**params)


# ----------------------------------------------------------------------------------------------
# fit + predict for one fold
# ----------------------------------------------------------------------------------------------
def fit_and_predict(prob: FoldProblem, family: str, params: dict):
    """Fit on LABEL rows only; predict every query target of the held-out context."""
    model = make_model(family, params)
    if model.prm["response"] != prob.response or float(model.prm["kappa"]) != prob.kappa:
        raise ValueError("params response/kappa differ from the FoldProblem's")
    model.fit(prob.view(prob.labels))
    targets = sorted(prob.queries)
    qview = prob.view(prob.queries)
    nsrc = np.zeros(len(targets), dtype=np.int64)
    for s in prob.S:
        nsrc += qview.present(s, targets)
    common = model.predict_centered(qview, targets).astype(np.float64) + model.mean_vector(prob)[None, :]
    x = prob.ctrl[prob.held]
    if prob.response == "lfc":
        lfc = from_common(common, x, prob.kappa)
        dcpm = (x[None, :] + 1.0) * (np.exp2(lfc) - 1.0)
    else:
        dcpm = common
        lfc = np.log2(np.maximum(x[None, :] + dcpm, 0.0) + 1.0) - np.log2(x[None, :] + 1.0)
    return model, targets, lfc.astype(np.float32), dcpm.astype(np.float32), nsrc


def expand_full_axis(prob: FoldProblem, arr_masked: np.ndarray) -> np.ndarray:
    out = np.zeros((arr_masked.shape[0], len(prob.genes)), dtype=np.float32)
    out[:, prob.gidx] = arr_masked
    return out


def code_sha256() -> str:
    return sha256_file(Path(__file__).resolve())


def run_fit_predict(pb_dir, manifest_path, fold_sel, family, params, predict=("val",), out_prefix=None,
                    ref_genes=None, max_label_per_context=None, hash_inputs=True, strict_nan=True,
                    compress=False):
    t0 = time.time()
    man = load_manifest(manifest_path)
    fold = select_fold(man, fold_sel)
    params = dict(params)
    prob = FoldProblem(pb_dir, man, fold, response=params.get("response", "lfc"),
                       kappa=float(params.get("kappa", 1.0)), query_splits=tuple(predict),
                       ref_genes=ref_genes, max_label_per_context=max_label_per_context, strict_nan=strict_nan)
    model, targets, lfc, dcpm, nsrc = fit_and_predict(prob, family, params)
    res = {"targets": np.array(targets, dtype=str), "genes": prob.genes,
           "lfc": expand_full_axis(prob, lfc), "dcpm": expand_full_axis(prob, dcpm),
           "pred_mask": prob.gene_mask.copy(), "n_sources": nsrc}
    n_bad = int((~np.isfinite(res["lfc"])).sum() + (~np.isfinite(res["dcpm"])).sum())
    meta = {"version": VERSION, "family": family, "params": model.prm, "fold": fold,
            "manifest": {"path": man["path"], "sha256": man["sha256"]}, "predict_splits": list(predict),
            "code_sha256": code_sha256(), "model_fingerprint": model.fingerprint(),
            "label_fingerprint": prob.label_fingerprint(), "model_info": model.info, "log": prob.log,
            "n_query_targets": len(targets), "n_query_without_any_source": int((nsrc == 0).sum()),
            "query_without_any_source": [t for t, n in zip(targets, nsrc) if n == 0][:200],
            "n_nonfinite_outputs": n_bad,
            "held_out_members_read": sorted(audit_members(prob._path(prob.held))),
            "array_sha256": {k: sha256_array(v) for k, v in res.items()},
            "env": {"python": platform.python_version(), "numpy": np.__version__,
                    "threads": {v: os.environ.get(v) for v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")}},
            "runtime_s": round(time.time() - t0, 3)}
    if hash_inputs:
        meta["input_sha256"] = {c: sha256_file(prob._path(c)) for c in [prob.held] + prob.S}
    if n_bad:
        raise ContractError(f"{n_bad} non-finite outputs")
    if out_prefix is not None:
        out_prefix = Path(out_prefix)
        out_prefix.parent.mkdir(parents=True, exist_ok=True)
        (np.savez_compressed if compress else np.savez)(str(out_prefix) + ".npz", **res)
        Path(str(out_prefix) + ".meta.json").write_text(json.dumps(meta, indent=1, sort_keys=True, default=_jsonable))
    return res, meta, model, prob


def _jsonable(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (set, frozenset, tuple)):
        return sorted(o) if isinstance(o, (set, frozenset)) else list(o)
    return str(o)


# ----------------------------------------------------------------------------------------------
# validation-only evaluation + hyperparameter selection (VAL targets of sealed folds only)
# ----------------------------------------------------------------------------------------------
def load_eval_labels(pb_dir, man: dict, cid: str, gidx, split: str = "val"):
    """Truth rows of the held-out context for VAL targets.  Test labels are never readable."""
    if split != "val":
        raise LeakageError("A2 code never reads test (or train) labels of a held-out context")
    p = Path(pb_dir) / f"{cid}.npz"
    tg = npz_small(p, "targets").astype(str)
    want, test = set(man["targets"]["val"]), set(man["targets"]["test"])
    rows = np.array([i for i, t in enumerate(tg.tolist()) if t in want], dtype=np.int64)
    targets = [str(tg[i]) for i in rows]
    if set(targets) & test:
        raise LeakageError("val/test overlap")
    Y = npz_rows(p, "lfc", rows, gidx)
    det = npz_small(p, "detected").astype(bool)[gidx]
    if int((~np.isfinite(Y) & det[None, :]).sum()):
        raise ContractError(f"{p}: non-finite lfc at detected genes in val rows")
    Y[:, ~det] = 0.0
    return targets, Y, det


def val_metrics(pred: np.ndarray, truth: np.ndarray, max_pds: int = 512) -> dict:
    """A2-internal proxies of the brief's sealed metrics (A4's implementation is authoritative)."""
    pred, truth = pred.astype(np.float64), truth.astype(np.float64)
    Q, Gm = truth.shape
    tc, pc = truth - truth.mean(0), pred - pred.mean(0)
    nt, npd = np.linalg.norm(tc, axis=1), np.linalg.norm(pc, axis=1)
    cos = (tc * pc).sum(1) / (nt * npd + 1e-30)
    energy = nt ** 2
    strong = energy >= np.quantile(energy, 0.75)
    kk = min(100, Gm)
    top = np.argpartition(-np.abs(tc), kk - 1, axis=1)[:, :kk]
    sgn = (np.sign(np.take_along_axis(pc, top, 1)) == np.sign(np.take_along_axis(tc, top, 1))).mean(1)
    Smat = (pc / (npd[:, None] + 1e-30)) @ (tc / (nt[:, None] + 1e-30)).T
    top1 = float(np.mean(np.argmax(Smat, 1) == np.arange(Q)))
    n = min(Q, max_pds)
    D = np.zeros((n, n))
    for i in range(n):
        D[i] = np.abs(pred[i][None, :] - truth[:n]).sum(1)
    rank = ((D < np.diag(D)[:, None]).sum(1)) / max(n - 1, 1)
    return {"n_targets": int(Q), "centered_cos_median": float(np.median(cos)),
            "strong_q_cos_median": float(np.median(cos[strong])),
            "top100_sign_centered_median": float(np.median(sgn)),
            "mse_rel_energy": float(((pred - truth) ** 2).sum() / max((truth ** 2).sum(), 1e-30)),
            "mse_rel_centered": float(((pc - tc) ** 2).sum() / max((tc ** 2).sum(), 1e-30)),
            "retrieval_top1": top1, "pds_like": float(1.0 - rank.mean())}


SELECT_METRICS = (("centered_cos_median", +1), ("strong_q_cos_median", +1),
                  ("top100_sign_centered_median", +1), ("mse_rel_energy", -1))


def expand_grid(grid: dict) -> list:
    out = []
    for family in FAMILIES:
        for block in grid.get(family, []):
            keys = sorted(block)
            vals = [block[k] if isinstance(block[k], list) and not (k in ("gene_features", "target_features")
                    and block[k] and isinstance(block[k][0], str)) else [block[k]] for k in keys]
            for combo in itertools.product(*vals):
                prm = dict(zip(keys, combo))
                cid = family + "-" + hashlib.sha256(json.dumps(prm, sort_keys=True).encode()).hexdigest()[:10]
                out.append({"config_id": cid, "family": family, "params": prm})
    seen, uniq = set(), []
    for c in out:
        if c["config_id"] not in seen:
            seen.add(c["config_id"])
            uniq.append(c)
    return uniq


def _ranks(values, sign):
    v = -sign * np.asarray(values, dtype=np.float64)
    order = np.argsort(v, kind="stable")
    ranks = np.empty(len(v))
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return ranks


def choose_config(rows: list, metrics=SELECT_METRICS, mse_key: str = "mse_rel_energy",
                  cos_key: str = "centered_cos_median") -> dict:
    """Pre-registered rule: per fold, rank configs on the 4 selection metrics; mean rank per fold;
    score = median over folds; minimum wins; ties -> lower median MSE metric -> config_id."""
    folds = sorted({r["fold"] for r in rows})
    cfgs = sorted({r["config_id"] for r in rows})
    by = {(r["fold"], r["config_id"]): r for r in rows}
    complete = [c for c in cfgs if all((f, c) in by for f in folds)]
    per = {c: [] for c in complete}
    for f in folds:
        mr = np.zeros(len(complete))
        for name, sign in metrics:
            mr += _ranks([by[(f, c)]["metrics"][name] for c in complete], sign)
        for c, v in zip(complete, mr / len(metrics)):
            per[c].append(float(v))
    table = []
    for c in complete:
        fam = by[(folds[0], c)]["family"]
        table.append({"config_id": c, "family": fam, "params": by[(folds[0], c)]["params"],
                      "median_mean_rank": float(np.median(per[c])),
                      "per_fold_mean_rank": dict(zip(folds, per[c])),
                      "median_mse": float(np.median([by[(f, c)]["metrics"][mse_key] for f in folds])),
                      "median_centered_cos": float(np.median([by[(f, c)]["metrics"][cos_key] for f in folds]))})
    table.sort(key=lambda d: (d["median_mean_rank"], d["median_mse"], d["config_id"]))
    best_family = {}
    for d in table:
        best_family.setdefault(d["family"], d)
    return {"rule": choose_config.__doc__, "folds": folds, "n_configs_complete": len(complete),
            "winner": table[0] if table else None, "best_per_family": best_family, "table": table}


def run_select(pb_dir, manifest_path, grid: dict, out_dir, folds=None, families=None,
               max_label_per_context=None, ref_genes=None):
    man = load_manifest(manifest_path)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    configs = [c for c in expand_grid(grid) if families is None or c["family"] in families]
    fold_list = [select_fold(man, f) for f in folds] if folds else man["folds"]
    rows = []
    jl = out_dir / "select_rows.jsonl"
    with open(jl, "w") as fh:
        for fold in fold_list:
            groups = {}
            for c in configs:
                p = {**COMMON_DEFAULTS, **DEFAULTS[c["family"]], **c["params"]}
                groups.setdefault((p["response"], float(p["kappa"])), []).append(c)
            truth_cache = None
            for (resp, kappa), cfgs in sorted(groups.items()):
                prob = FoldProblem(pb_dir, man, fold, response=resp, kappa=kappa, query_splits=("val",),
                                   ref_genes=ref_genes, max_label_per_context=max_label_per_context)
                if truth_cache is None:
                    truth_cache = load_eval_labels(pb_dir, man, prob.held, prob.gidx, "val")
                vt, Yt, det = truth_cache
                for c in sorted(cfgs, key=lambda c: json.dumps(c["params"], sort_keys=True)):
                    t1 = time.time()
                    model, targets, lfc, _, nsrc = fit_and_predict(prob, c["family"], c["params"])
                    pos = {t: i for i, t in enumerate(targets)}
                    ev = [i for i, t in enumerate(vt) if t in pos and nsrc[pos[t]] > 0]
                    pi = [pos[vt[i]] for i in ev]
                    met = val_metrics(lfc[pi][:, det], Yt[ev][:, det]) if len(ev) >= 4 else None
                    row = {"fold": fold["name"], "held_out_context": prob.held, "config_id": c["config_id"],
                           "family": c["family"], "params": c["params"], "metrics": met,
                           "n_val_evaluated": len(ev), "model_fingerprint": model.fingerprint(),
                           "runtime_s": round(time.time() - t1, 3)}
                    fh.write(json.dumps(row, sort_keys=True, default=_jsonable) + "\n")
                    fh.flush()
                    if met is not None:
                        rows.append(row)
                del prob
    sel = choose_config(rows)
    sel.update({"manifest_sha256": man["sha256"], "code_sha256": code_sha256(), "version": VERSION})
    (out_dir / "selection.json").write_text(json.dumps(sel, indent=1, sort_keys=True, default=_jsonable))
    return sel


# ----------------------------------------------------------------------------------------------
# production (VCC context: controls only) manifest
# ----------------------------------------------------------------------------------------------
def make_production_manifest(pb_dir, controls_id, train_contexts, panel, out, gene_mask=None):
    """One fold: held-out = the controls-only npz of the VCC context; labels = every source target
    that is NOT on the panel (panel targets are treated exactly like sealed TEST targets)."""
    panel = sorted(set(panel))
    allt = set()
    for s in train_contexts:
        allt |= set(npz_small(Path(pb_dir) / f"{s}.npz", "targets").astype(str).tolist())
    man = {"folds": [{"name": "PROD", "held_out_context": controls_id, "train_contexts": list(train_contexts)}],
           "targets": {"train": sorted(allt - set(panel)), "val": [], "test": panel},
           "gene_mask": gene_mask,
           "note": f"{VERSION} production manifest: panel targets are never labels (same as sealed test)."}
    Path(out).write_text(json.dumps(man, indent=1))
    return man


# ----------------------------------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------------------------------
def _load_params(s):
    if s is None:
        return {}
    if s.startswith("@"):
        return json.loads(Path(s[1:]).read_text())
    return json.loads(s)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="linear_tensor_pb", description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    fp = sub.add_parser("fit-predict", help="fit on train labels, predict held-out context")
    fp.add_argument("--pb-dir", required=True)
    fp.add_argument("--manifest", required=True)
    fp.add_argument("--fold", required=True, help="fold index, name or held-out context id")
    fp.add_argument("--model", required=True, choices=FAMILIES)
    fp.add_argument("--params", default=None, help="JSON string or @file")
    fp.add_argument("--predict", default="val", choices=["val", "test", "val+test"])
    fp.add_argument("--out", required=True, help="output prefix (.npz + .meta.json)")
    fp.add_argument("--gene-names", default=None)
    fp.add_argument("--max-label-per-context", type=int, default=None)
    fp.add_argument("--no-input-hash", action="store_true")
    fp.add_argument("--allow-contract-nan", action="store_true")
    fp.add_argument("--compress", action="store_true")
    se = sub.add_parser("select", help="hyperparameter selection on VAL targets of sealed folds")
    se.add_argument("--pb-dir", required=True)
    se.add_argument("--manifest", required=True)
    se.add_argument("--grid", required=True)
    se.add_argument("--out-dir", required=True)
    se.add_argument("--folds", default=None)
    se.add_argument("--families", default=None)
    se.add_argument("--max-label-per-context", type=int, default=None)
    se.add_argument("--gene-names", default=None)
    pm = sub.add_parser("make-production-manifest")
    pm.add_argument("--pb-dir", required=True)
    pm.add_argument("--controls-id", required=True)
    pm.add_argument("--train-contexts", required=True)
    pm.add_argument("--panel", required=True, help="text/csv file, first column = target symbol")
    pm.add_argument("--out", required=True)
    sub.add_parser("selftest", help="run the synthetic unit tests")
    a = ap.parse_args(argv)
    if a.cmd == "fit-predict":
        ref = read_gene_names_csv(a.gene_names) if a.gene_names else None
        pred = ("val", "test") if a.predict == "val+test" else (a.predict,)
        _, meta, _, _ = run_fit_predict(a.pb_dir, a.manifest, a.fold, a.model, _load_params(a.params), pred,
                                        a.out, ref, a.max_label_per_context, not a.no_input_hash,
                                        not a.allow_contract_nan, a.compress)
        print(json.dumps({k: meta[k] for k in ("family", "n_query_targets", "n_query_without_any_source",
                                               "model_fingerprint", "runtime_s")}))
    elif a.cmd == "select":
        ref = read_gene_names_csv(a.gene_names) if a.gene_names else None
        sel = run_select(a.pb_dir, a.manifest, json.loads(Path(a.grid).read_text()), a.out_dir,
                         a.folds.split(",") if a.folds else None,
                         a.families.split(",") if a.families else None, a.max_label_per_context, ref)
        print(json.dumps({"winner": sel["winner"], "n_configs_complete": sel["n_configs_complete"]},
                         default=_jsonable))
    elif a.cmd == "make-production-manifest":
        lines = [ln.split(",")[0].strip() for ln in Path(a.panel).read_text().splitlines() if ln.strip()]
        panel = [x for x in lines if x and x.lower() not in ("target", "target_gene", "gene", "gene_name")]
        man = make_production_manifest(a.pb_dir, a.controls_id, a.train_contexts.split(","), panel, a.out)
        print(json.dumps({"n_train": len(man["targets"]["train"]), "n_test_panel": len(man["targets"]["test"])}))
    elif a.cmd == "selftest":
        import subprocess
        here = Path(__file__).resolve().parent
        return subprocess.call([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                                str(here / "test_linear_tensor_pb.py")], cwd=str(here))
    return 0


if __name__ == "__main__":
    sys.exit(main())
