"""Data contract (ROUND2_BRIEF "Shared data contract"), fold-input construction and leakage auditing.

The harness is the ONLY component that opens the held-out context's perturbed rows. A predictor receives a
`FoldInputs` that holds: input (non-held-out cell-line group) contexts in full, and of the held-out context ONLY
its control summary (`ctrl_cpm`, `detected`) plus optional control-only extras (e.g. a control PC basis).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .common import (DUPLICATE_MIN_SHARED, DUPLICATE_PEARSON, CP50K_PER_CPM, norm_cell_line)

REQUIRED_KEYS = ("targets", "genes", "lfc", "dcpm", "ctrl_cpm", "detected", "n_cells")
# keys a held-out context may expose to a predictor (control-derived only)
CONTROL_ONLY_EXTRAS = ("ctrl_basis", "ctrl_var_cpm", "ctrl_n_cells", "ctrl_total_umi")


@dataclass
class ContextData:
    context_id: str
    cell_line: str
    dataset_id: str
    targets: np.ndarray            # str[n_t]
    genes: np.ndarray              # str[G]
    lfc: np.ndarray                # float32[n_t, G]
    dcpm: np.ndarray               # float32[n_t, G]
    ctrl_cpm: np.ndarray           # float32[G]
    detected: np.ndarray           # bool[G]
    n_cells: np.ndarray            # int[n_t]
    extras: dict = field(default_factory=dict)   # optional per-target arrays (total_umi, guide_ids, ...)
    input_sha256: str = ""
    role: str = "training"

    def __post_init__(self):
        self.targets = np.asarray(self.targets).astype(str)
        self.genes = np.asarray(self.genes).astype(str)
        self._pos = {t: i for i, t in enumerate(self.targets)}
        if len(self._pos) != len(self.targets):
            raise ValueError(f"{self.context_id}: duplicate target symbols")

    @property
    def group(self) -> str:
        return norm_cell_line(self.cell_line)

    def has(self, t: str) -> bool:
        return t in self._pos

    def row(self, t: str) -> int:
        return self._pos[t]


def npz_member_memmap(path, key):
    """Read-only np.memmap of an UNCOMPRESSED (np.savez) npz member; None if the member is compressed."""
    import zipfile
    from numpy.lib import format as npf
    with zipfile.ZipFile(path) as zf:
        info = zf.getinfo(key + ".npy")
        if info.compress_type != zipfile.ZIP_STORED:
            return None
    with open(path, "rb") as f:
        f.seek(info.header_offset)
        h = f.read(30)
        n_name, n_extra = int.from_bytes(h[26:28], "little"), int.from_bytes(h[28:30], "little")
        f.seek(info.header_offset + 30 + n_name + n_extra)
        version = npf.read_magic(f)
        shape, fortran, dtype = npf._read_array_header(f, version)
        offset = f.tell()
    if dtype.hasobject:
        return None
    return np.memmap(path, dtype=dtype, mode="r", offset=offset, shape=shape, order="F" if fortran else "C")


def load_context_npz(path, context_id, cell_line, dataset_id, expected_genes=None, role="training",
                     input_sha256="", mmap=True, validate=True) -> ContextData:
    """Large matrices (lfc, dcpm) are memory-mapped read-only when the npz is uncompressed (R5: no full load);
    a compressed npz falls back to a full load of those members."""
    z = np.load(path, allow_pickle=False)
    missing = [k for k in REQUIRED_KEYS if k not in z.files]
    if missing:
        raise ValueError(f"{path}: missing contract keys {missing}")
    genes = z["genes"].astype(str)
    if expected_genes is not None and (len(genes) != len(expected_genes) or
                                       not np.array_equal(genes, np.asarray(expected_genes).astype(str))):
        raise ValueError(f"{path}: gene axis differs from gene_names.csv order")
    big = {}
    for k in ("lfc", "dcpm"):
        mm = npz_member_memmap(path, k) if mmap else None
        big[k] = mm if mm is not None else z[k]
    extras = {k: z[k] for k in z.files if k not in REQUIRED_KEYS}
    cd = ContextData(context_id, cell_line, dataset_id, z["targets"], genes, big["lfc"], big["dcpm"], z["ctrl_cpm"],
                     z["detected"].astype(bool), z["n_cells"], extras, input_sha256, role)
    if validate:
        validate_context(cd)
    return cd


def validate_context(cd: ContextData) -> list[str]:
    """Contract check; raises on violation. NaN allowed only where detected is False."""
    T, G = len(cd.targets), len(cd.genes)
    for k in ("lfc", "dcpm"):
        a = getattr(cd, k)
        if a.shape != (T, G):
            raise ValueError(f"{cd.context_id}: {k} shape {a.shape} != {(T, G)}")
        nbad = 0
        for s in range(0, T, 512):                       # chunked: bounded memory on memory-mapped members
            nbad += int((~np.isfinite(np.asarray(a[s:s + 512])[:, cd.detected])).sum())
        if nbad:
            raise ValueError(f"{cd.context_id}: {nbad} non-finite {k} values on detected genes")
    if cd.ctrl_cpm.shape != (G,) or cd.detected.shape != (G,) or cd.n_cells.shape != (T,):
        raise ValueError(f"{cd.context_id}: ctrl_cpm/detected/n_cells shape mismatch")
    if not np.all(np.isfinite(cd.ctrl_cpm[cd.detected])):
        raise ValueError(f"{cd.context_id}: non-finite ctrl_cpm on detected genes")
    return []


@dataclass
class HeldOutControl:
    context_id: str
    cell_line: str
    ctrl_cpm: np.ndarray
    detected: np.ndarray
    extras: dict = field(default_factory=dict)   # CONTROL_ONLY_EXTRAS only


@dataclass
class FoldInputs:
    fold_id: str
    genes: np.ndarray
    sources: dict                  # context_id -> ContextData (input contexts only)
    heldout: HeldOutControl
    query_targets: list            # rows the predictor must return, in this order
    label_targets: frozenset       # targets allowed as TRAINING LABELS (= manifest train split)
    validation_targets: frozenset  # allowed as validation labels in INPUT contexts only (= val split)
    gene_mask: np.ndarray          # manifest gene mask (informational for the predictor)


@dataclass
class Prediction:
    targets: list
    genes: np.ndarray
    lfc: np.ndarray                                   # float[Q, G] log2-FC D in the production D space
    label_pairs_used: set = field(default_factory=set)  # {(context_id, target)} used as TRAINING labels
    info: dict = field(default_factory=dict)


def build_fold_inputs(fold: dict, contexts: dict, manifest: dict, split: str, genes) -> FoldInputs:
    """fold = manifest['folds'][i]; contexts = {context_id: ContextData}; split in {'val','test'}."""
    ho = contexts[fold["held_out_context"]]
    sources = {c: contexts[c] for c in fold["train_contexts"]}
    extras = {k: v for k, v in ho.extras.items() if k in CONTROL_ONLY_EXTRAS}
    heldout = HeldOutControl(ho.context_id, ho.cell_line, ho.ctrl_cpm.copy(), ho.detected.copy(), extras)
    q = list(fold["eval_targets"][split])
    return FoldInputs(fold["fold_id"], np.asarray(genes).astype(str), sources, heldout, q,
                      frozenset(manifest["targets"]["train"]), frozenset(manifest["targets"]["val"]),
                      np.asarray(manifest_gene_mask(manifest, len(genes))))


def manifest_gene_mask(manifest: dict, n_genes: int) -> np.ndarray:
    gm = manifest["gene_mask"]
    m = np.zeros(n_genes, dtype=bool)
    m[np.asarray(gm["indices"], dtype=np.int64)] = True
    return m


# ------------------------------------------------------------------------------------------- evaluation space
def to_eval_space_truth(ho: ContextData, targets: list) -> np.ndarray:
    """y = log1p(0.05 * CPM_target) - log1p(0.05 * CPM_ntc), CPM_target = ctrl_cpm + dcpm (clipped at 0)."""
    idx = [ho.row(t) for t in targets]
    ctrl = np.nan_to_num(ho.ctrl_cpm.astype(np.float64), nan=0.0)
    cpm_t = np.clip(ctrl[None, :] + ho.dcpm[idx].astype(np.float64), 0.0, None)
    return np.log1p(CP50K_PER_CPM * cpm_t) - np.log1p(CP50K_PER_CPM * ctrl)[None, :]


def to_eval_space_pred(D: np.ndarray, ctrl_cpm: np.ndarray) -> np.ndarray:
    """Analytic render of a log2-FC D on the held-out control: CPM = ctrl * 2**D renormalised to 1e6 per row
    (the production analytic bulk-match target), then the same log1p-CP50K delta as the truth."""
    ctrl = np.nan_to_num(np.asarray(ctrl_cpm, dtype=np.float64), nan=0.0)
    Dm = np.nan_to_num(np.asarray(D, dtype=np.float64), nan=0.0, posinf=0.0, neginf=0.0)
    Dm = np.clip(Dm, -30.0, 30.0)
    cpm = ctrl[None, :] * np.exp2(Dm)
    s = cpm.sum(axis=1, keepdims=True)
    tot = ctrl.sum()
    cpm = np.where(s > 0, cpm / np.maximum(s, 1e-300) * tot, cpm)
    Y = np.log1p(CP50K_PER_CPM * cpm) - np.log1p(CP50K_PER_CPM * ctrl)[None, :]
    Y[~np.any(Dm != 0, axis=1)] = 0.0          # an all-zero D row renders exactly the control (no float residue)
    return Y


# ------------------------------------------------------------------------------------------------ leakage audit
def _row_pearson(a: np.ndarray, b: np.ndarray) -> float:
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 3:
        return np.nan
    x, y = a[m] - a[m].mean(), b[m] - b[m].mean()
    d = np.sqrt((x * x).sum() * (y * y).sum())
    return float((x * y).sum() / d) if d > 0 else np.nan


def audit_leakage(fold: dict, inputs: FoldInputs, pred: Prediction, contexts: dict, manifest: dict,
                  registry_sha: dict | None = None) -> dict:
    """Counts every leakage event (PROTOCOL.md section 4). Total must be 0."""
    ho = contexts[fold["held_out_context"]]
    test, val = set(manifest["targets"]["test"]), set(manifest["targets"]["val"])
    ev = {"context": 0, "cell": 0, "target_label": 0, "val_label": 0, "guide": 0, "content_duplicate": 0,
          "file_duplicate": 0}
    details = []
    # context / cell leakage: an input from the held-out cell-line group, or the held-out context itself
    for cid, cd in inputs.sources.items():
        if cid == ho.context_id or cd.group == ho.group:
            ev["context"] += 1
            details.append(f"context: input {cid} is in held-out group {ho.group}")
    # cell leakage: held-out perturbed arrays reachable from the held-out control object
    bad_extras = [k for k in inputs.heldout.extras if k not in CONTROL_ONLY_EXTRAS]
    if bad_extras:
        ev["cell"] += len(bad_extras)
        details.append(f"cell: held-out extras {bad_extras} are not control-only")
    # target-label leakage: declared training labels
    for (cid, t) in pred.label_pairs_used:
        if t in test:
            ev["target_label"] += 1
            details.append(f"target_label: test target {t} used as a training label in {cid}")
        elif t in val:
            ev["val_label"] += 1
            details.append(f"val_label: val target {t} used as a training label in {cid}")
        if cid == ho.context_id or (cid in contexts and contexts[cid].group == ho.group):
            ev["cell"] += 1
            details.append(f"cell: label ({cid},{t}) comes from the held-out group")
    # guide leakage: optional per-target guide id arrays
    ho_guides = _guide_set(ho)
    if ho_guides:
        for cid, cd in inputs.sources.items():
            n = len(ho_guides & _guide_set(cd))
            if n:
                ev["guide"] += n
                details.append(f"guide: {n} guide ids shared between {ho.context_id} and {cid}")
    # file duplicate: identical input file hash
    if registry_sha:
        h0 = registry_sha.get(ho.context_id)
        for cid in inputs.sources:
            if h0 and registry_sha.get(cid) == h0:
                ev["file_duplicate"] += 1
                details.append(f"file_duplicate: {cid} has the same input sha256 as {ho.context_id}")
    # content duplicate: an input context whose rows reproduce the held-out truth (same or re-processed cells)
    for cid, cd in inputs.sources.items():
        shared = [t for t in cd.targets if ho.has(t)]
        if len(shared) < DUPLICATE_MIN_SHARED:
            continue
        rng = np.random.default_rng(20261017)
        pick = shared if len(shared) <= 200 else list(rng.choice(shared, 200, replace=False))
        rs = [_row_pearson(cd.lfc[cd.row(t)].astype(np.float64), ho.lfc[ho.row(t)].astype(np.float64)) for t in pick]
        rs = np.asarray([r for r in rs if np.isfinite(r)])
        if rs.size and np.median(rs) > DUPLICATE_PEARSON:
            ev["content_duplicate"] += 1
            details.append(f"content_duplicate: {cid} median row Pearson {np.median(rs):.3f} vs held-out truth")
    return {"counts": ev, "total": int(sum(ev.values())), "details": details}


def _guide_set(cd: ContextData) -> set:
    g = cd.extras.get("guide_ids")
    if g is None:
        return set()
    out = set()
    for s in np.asarray(g).astype(str):
        out |= {x for x in s.split(";") if x}
    return out
