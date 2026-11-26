"""Proof states are independent. A missing proof is UNKNOWN, never zero leakage."""
from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum

from .common import group


class Status(str, Enum):
    PASS = "PASS"
    FAIL = "FAIL"
    UNKNOWN = "UNKNOWN"


@dataclass(frozen=True)
class Proof:
    license: Status = Status.UNKNOWN
    provenance: Status = Status.UNKNOWN
    guides_complete: bool = False
    guides: frozenset[str] = frozenset()
    cells_complete: bool = False
    cell_namespace: str = ""
    cells: frozenset[tuple[str, str]] = frozenset()
    controls_complete: bool = False
    control_keys: tuple[tuple[str, str], ...] = ()
    control_reuse_resolved: bool = False


@dataclass(frozen=True)
class Meta:
    context_id: str
    cell_line: str
    proof: Proof = field(default_factory=Proof)


def audit(held: Meta, sources: list[Meta]):
    states, reasons = {}, []
    for m in [held] + sources:
        p = m.proof
        s = {"license": p.license.value, "provenance": p.provenance.value,
             "guides": "PASS" if p.guides_complete and p.guides else "UNKNOWN",
             "cells": "PASS" if p.cells_complete and p.cells and p.cell_namespace else "UNKNOWN",
             "controls": "PASS" if p.controls_complete and p.control_keys else "UNKNOWN"}
        def valid_keys(keys):
            return all(isinstance(k, tuple) and len(k) == 2 and all(isinstance(v, str) and v for v in k)
                       and k[0] == p.cell_namespace for k in keys)
        if not valid_keys(p.cells):
            s["cells"] = "FAIL"
        if p.controls_complete and (not p.control_keys or not p.cell_namespace or not valid_keys(p.control_keys)):
            s["controls"] = "FAIL"
            reasons.append(f"{m.context_id}: invalid/empty control namespace or identity keys")
        if len(set(p.control_keys)) != len(p.control_keys) and not p.control_reuse_resolved:
            s["controls"] = "FAIL"
            reasons.append(f"{m.context_id}: repeated control pool unresolved")
        states[m.context_id] = s
    counts = {"context": 0, "guide": None, "cell": None, "unresolved_control_reuse": None}
    guides_known = all(m.proof.guides_complete and m.proof.guides for m in [held] + sources)
    cells_known = all(states[m.context_id]["cells"] == "PASS" for m in [held] + sources)
    if guides_known:
        # Strict inherited ALL-INPUT rule: query features get no guide exception.
        counts["guide"] = sum(len(held.proof.guides & m.proof.guides) for m in sources)
    if cells_known:
        counts["cell"] = sum(len(held.proof.cells & m.proof.cells) for m in sources)
    controls_known = all(states[m.context_id]["controls"] == "PASS" for m in [held] + sources)
    if controls_known:
        counts["unresolved_control_reuse"] = 0
        contexts = [held] + sources
        for i, a in enumerate(contexts):
            for b in contexts[i+1:]:
                shared = set(a.proof.control_keys) & set(b.proof.control_keys)
                if shared:
                    resolved = a.proof.control_reuse_resolved and b.proof.control_reuse_resolved
                    reasons.append(f"{a.context_id}/{b.context_id}: {len(shared)} shared control keys; resolved={resolved}")
                    if not resolved:
                        counts["unresolved_control_reuse"] += len(shared)
    for m in sources:
        if m.context_id == held.context_id or group(m.cell_line) == group(held.cell_line):
            counts["context"] += 1
    failed = any(v == "FAIL" for s in states.values() for v in s.values()) or any(v for v in counts.values() if v is not None)
    unknown = any(v == "UNKNOWN" for s in states.values() for v in s.values()) or None in counts.values()
    status = "FAIL" if failed else "UNKNOWN" if unknown else "PASS"
    return {"status": status, "counts": counts, "proof_states": states, "reasons": reasons,
            "strict_all_input_guides": True, "leakage_zero_verified": status == "PASS"}
