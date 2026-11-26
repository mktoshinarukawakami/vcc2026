from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import numpy as np

TOP_K_SIGN = 100
HERE = Path(__file__).resolve().parent
GRID = tuple((family, lam) for family in ("scalar", "stack2") for lam in (0.001, 0.01, 0.1))
ALPHAS = (0.25, 0.50, 0.75, 1.00)
SAFE_WEIGHTS = {"K562": 3.0, "HCT116": 1.0, "HEK293T": 1.0}
CONTROL_LABELS = {"non-targeting", "non_targeting", "ntc", "control", "ctrl", "nontargeting", "safe-targeting"}


class Blocked(RuntimeError):
    pass


def sha_file(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for part in iter(lambda: f.read(1 << 20), b""):
            h.update(part)
    return h.hexdigest()


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def array_sha(a):
    a = np.ascontiguousarray(a)
    h = hashlib.sha256(str(a.dtype).encode() + str(a.shape).encode() + a.tobytes())
    return h.hexdigest()


def group(line):
    return re.sub(r"[^A-Z0-9]", "", str(line).upper())


def split_of(target):
    u = int(hashlib.sha256(target.strip().encode()).hexdigest()[:16], 16) / 16**16
    return "test" if u < 0.2 else "val" if u < 0.4 else "train"


def binding():
    return {"files": {p.name: sha_file(p) for p in sorted(HERE.glob("*.py")) + [HERE / "PROTOCOL.md"]},
            "grid": [[f, l] for f, l in GRID], "alphas": list(ALPHAS), "reference_weights": dict(SAFE_WEIGHTS)}


def check_binding(saved):
    if saved != binding():
        raise Blocked("runtime code/protocol/grid/reference binding changed")


def write_new(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x") as f:
        json.dump(value, f, ensure_ascii=False, indent=2, allow_nan=False)
        f.write("\n")
