"""Pre-declared constants and rules (PROTOCOL.md sections 2-4). Changing anything here after the split manifest
is frozen invalidates the sealed evaluation."""
from __future__ import annotations

import hashlib
import re

# ---- section 3: target-block split (declared before any data was seen) -------------------------------------
SPLIT_TEST_FRAC = 0.20          # u < 0.20             -> test
SPLIT_VAL_FRAC = 0.20           # 0.20 <= u < 0.40     -> val ; else train (60 %)
MIN_CONTEXTS_SHARED = 2         # a target is "shared" if it has a row in >= 2 eligible contexts
MIN_CELLS_EVAL = 25             # held-out truth row needs n_cells >= 25 to be an evaluation target
CONTROL_LABELS = {"non-targeting", "non_targeting", "ntc", "control", "ctrl", "nontargeting", "safe-targeting"}

# ---- section 2: folds -----------------------------------------------------------------------------------------
FOLD_ORDER = ["F1", "F2", "F3", "F4"]
FOLD_CELL_LINE = {"F1": "K562", "F2": "HCT116", "F3": "HEK293T", "F4": "RPE1"}
# F1 "K562-like": if several K562 contexts are eligible, the held-out truth is the first match in this priority
# list (matched against dataset id + context id + assay, lower-case substring); all other K562 contexts are
# excluded from that fold's inputs (same cell-line group).
K562_PRIORITY = [("replogle", ("gw", "genome")), ("replogle", ("ess",)), ("nadig", ()), ("", ())]

# ---- section 6: gates ---------------------------------------------------------------------------------------
TOP_K_SIGN = 100
ALPHAS = (0.25, 0.5, 0.75, 1.0)
DUPLICATE_PEARSON = 0.95        # content-duplicate leakage threshold (median row Pearson over shared targets)
DUPLICATE_MIN_SHARED = 5

# ---- Safe-analog constants (copied from production; see PROTOCOL.md section 7) --------------------------------
SAFE_WEIGHTS = {"K562": 3.0, "HCT116": 1.0, "HEK293T": 1.0}   # configs/production.yaml V11_WEIGHTS_RATIO 3:1:1
SAFE_DONOR_SVD_K = 4
SAFE_VOTE_AGREEMENT_SHRINK = 0.5        # pb_env V11_VOTE_AGREEMENT_SHRINK
SAFE_PSEUDO_COUNT_PB = 3e5              # pb_env V11_PSEUDO_COUNT
SAFE_PSEUDO_COUNT_CPM = 1e5             # cpm_env V11_PSEUDO_COUNT
SAFE_SHRINK = 0.6                       # V11_SHRINK
SAFE_CLIP = (-3.0, 3.0)
SAFE_CTRL_COV_K = 20
SAFE_PB_ANTI_LAMBDA = 0.75              # neighbors.pb_final
SAFE_PB_NORM_MULT = 1.15                # neighbors.pb_final

# ---- section 5: evaluation space (VCC-like pseudobulk: log1p of CP50K) ----------------------------------------
CP50K_PER_CPM = 0.05


def norm_cell_line(s: str) -> str:
    return re.sub(r"[^A-Z0-9]", "", str(s).upper())


def split_u(symbol: str) -> float:
    """u in [0,1): first 16 hex digits (64 bits) of sha256(symbol as UTF-8, exactly as stored, stripped)."""
    h = hashlib.sha256(symbol.strip().encode("utf-8")).hexdigest()
    return int(h[:16], 16) / float(16 ** 16)


def split_of(symbol: str) -> str:
    u = split_u(symbol)
    if u < SPLIT_TEST_FRAC:
        return "test"
    if u < SPLIT_TEST_FRAC + SPLIT_VAL_FRAC:
        return "val"
    return "train"


def is_control_label(t: str) -> bool:
    return str(t).strip().lower() in CONTROL_LABELS


def k562_priority_rank(dataset_id: str, context_id: str, assay: str = "") -> int:
    key = f"{dataset_id} {context_id} {assay}".lower()
    for i, (ds, kws) in enumerate(K562_PRIORITY):
        if ds and ds not in key:
            continue
        if kws and not any(k in key for k in kws):
            continue
        return i
    return len(K562_PRIORITY)


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def mask_sha256(mask) -> str:
    import numpy as np
    return sha256_bytes(np.ascontiguousarray(np.asarray(mask, dtype=bool)).tobytes())


def genes_sha256(genes) -> str:
    return sha256_bytes("\n".join(str(g) for g in genes).encode("utf-8"))
