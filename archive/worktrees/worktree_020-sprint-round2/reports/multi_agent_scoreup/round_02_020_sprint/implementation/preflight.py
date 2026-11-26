"""Real-data CLI reads metadata only and NEVER creates an accepted manifest."""
from __future__ import annotations

import argparse
import json
import resource
import time
import zipfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import yaml
from numpy.lib import format as fmt

from .common import Blocked, CONTROL_LABELS, array_sha, binding, digest, group, sha_file, split_of, write_new

LIGHT = ("targets", "genes", "detected", "n_cells")
PINNED_A3 = {"metadata_audit.json": "67d6c5eb1efb829b82405503b95492dc17e754749a5ec29fd10573b9508637f9",
             "H1_full_guide_metadata.json": "0f09b38902e4c4086c5cdaf78af64d84546e6c8dd1e0c7f10bc2004ec4827b92",
             "raw_obs_provenance.json": "13c8ef78c9b3a766c8b1b992f0f71e51734d8c7f71f62d37aaaff9a202f1c69a"}
H1_REVIEW_SHA = "8291be3c5862e7f8ab46959a5c558c0e472173a2715692375a51c34187bc1f5c"
ROOT_IDENTITY_RECEIPT_SHA = "11b11198d6a1b8de7054f2fd6c2e96cf9cf53195d175d49cbc7fc8acedd39403"


@dataclass(frozen=True)
class Record:
    context_id: str
    dataset_id: str
    cell_line: str
    role: tuple[bool, bool]
    qc: str
    license_text: str
    path: Path
    sha256: str
    size: int


def registry(path):
    raw = yaml.safe_load(Path(path).read_text())
    if not isinstance(raw, dict) or not isinstance(raw.get("contexts"), dict):
        raise Blocked("registry must contain contexts mapping")
    out = []
    for cid, c in raw["contexts"].items():
        if not isinstance(c, dict) or not isinstance(c.get("qc"), dict) or not isinstance(c.get("output"), dict):
            raise Blocked(f"{cid}: qc/output mapping missing")
        role = c.get("allowed_role")
        if isinstance(role, list) and set(role) <= {"train", "eval"}:
            flags = ("train" in role, "eval" in role)
        elif isinstance(role, str) and role.startswith("training + evaluation"):
            flags = (True, True)
        elif isinstance(role, str) and role.startswith("training ("):
            flags = (True, False)  # alternative F1 truth wording does not grant eval.
        else:
            raise Blocked(f"{cid}: ambiguous role {role!r}")
        o = c["output"]
        if not isinstance(o.get("npz"), str) or not isinstance(o.get("bytes"), int):
            raise Blocked(f"{cid}: typed output.npz/bytes required")
        h = o.get("sha256")
        if not isinstance(h, str) or len(h) != 64 or any(x not in "0123456789abcdef" for x in h):
            raise Blocked(f"{cid}: invalid output.sha256")
        if not isinstance(c.get("cell_line"), str) or not c["cell_line"]:
            raise Blocked(f"{cid}: missing cell-line group")
        p = Path(o["npz"])
        out.append(Record(cid, str(c.get("dataset_id", "")), c["cell_line"], flags,
                          str(c["qc"].get("status", "UNKNOWN")), str(c.get("license", "")),
                          p if p.is_absolute() else Path(path).parent / p, h, o["bytes"]))
    return out


def identity(path):
    p = Path(path)
    s = p.stat()
    return {"resolved_path": str(p.resolve()), "device": s.st_dev, "inode": s.st_ino,
            "bytes": s.st_size, "mtime_ns": s.st_mtime_ns, "ctime_ns": s.st_ctime_ns, "mode": s.st_mode}


def light_file(rec, genes, pinned=None, full_hash=True, identity_receipt_certified=False):
    before = identity(rec.path)
    if before["bytes"] != rec.size:
        raise Blocked(f"{rec.context_id}: byte size mismatch")
    receipt_identity_matches = False
    if pinned is not None:
        pi = pinned.get("identity_after", {})
        ppath = pinned.get("path", pi.get("resolved_path", ""))
        pbytes = pinned.get("bytes", pi.get("bytes"))
        if (not pinned.get("PASS") or pinned.get("actual_sha256") != rec.sha256
                or pinned.get("expected_sha256") != rec.sha256 or pbytes != rec.size
                or Path(ppath).resolve() != rec.path.resolve()):
            raise Blocked(f"{rec.context_id}: prepared-integrity binding mismatch")
        if pi:
            if pinned.get("identity_before") != pi or any(pi.get(k) != v for k, v in before.items()):
                raise Blocked(f"{rec.context_id}: root hash-receipt file identity no longer matches")
            receipt_identity_matches = identity_receipt_certified
    # Full hash streams opaque bytes only; no response member is decoded.
    current_hash = sha_file(rec.path) if full_hash else None
    if full_hash and current_hash != rec.sha256:
        raise Blocked(f"{rec.context_id}: current content hash mismatch")
    headers = {}
    with zipfile.ZipFile(rec.path) as z:
        for zi in z.infolist():
            with z.open(zi) as f:
                ver = fmt.read_magic(f)
                shape, order, dt = fmt._read_array_header(f, ver)
            if dt.hasobject:
                raise Blocked(f"{rec.context_id}: object payload forbidden")
            headers[zi.filename.removesuffix(".npy")] = {"shape": list(shape), "dtype": str(dt),
                                                        "compressed": zi.compress_type != zipfile.ZIP_STORED}
        for k in LIGHT:
            if k not in headers or z.getinfo(k + ".npy").file_size > 4 << 20:
                raise Blocked(f"{rec.context_id}: missing/oversize light member {k}")
    with np.load(rec.path, allow_pickle=False) as z:
        a = {k: z[k] for k in LIGHT}
    t, g, det, nc = a["targets"].astype(str), a["genes"].astype(str), a["detected"], a["n_cells"]
    if not np.array_equal(g, genes) or det.dtype != np.bool_ or det.shape != genes.shape:
        raise Blocked(f"{rec.context_id}: actual axis/mask mismatch")
    if len(t) != len(set(t)) or nc.shape != t.shape or nc.dtype.kind not in "iu" or np.any(nc < 0):
        raise Blocked(f"{rec.context_id}: target/count contract mismatch")
    for k in ("lfc", "dcpm"):
        if k not in headers or headers[k]["shape"] != [len(t), len(g)]:
            raise Blocked(f"{rec.context_id}: response header shape mismatch")
    after = identity(rec.path)
    if before != after:
        raise Blocked(f"{rec.context_id}: file identity changed during audit")
    return {"identity": after, "sha256": current_hash if full_hash else rec.sha256 if receipt_identity_matches else None,
            "hash_status": "PASS_FRESH_REHASH" if full_hash else "PASS_ROOT_HASH_RECEIPT_IDENTITY_REUSED" if receipt_identity_matches else "UNKNOWN",
            "headers": headers, "light_sha256": {k: array_sha(v) for k, v in a.items()},
            "decoded_members": list(LIGHT), "n_targets": len(t), "n_detected": int(det.sum())}, a


def draft_split(records, arrays, genes):
    # Proposal only: no eligibility certification or accepted/frozen manifest.
    present = {r.context_id: {str(t).strip() for t, n in zip(arrays[r.context_id]["targets"], arrays[r.context_id]["n_cells"])
                              if n >= 1 and str(t).strip().lower() not in CONTROL_LABELS} for r in records}
    counts = {}
    for ts in present.values():
        for t in ts:
            counts[t] = counts.get(t, 0) + 1
    targets = {s: sorted(t for t, n in counts.items() if n >= 2 and split_of(t) == s) for s in ("train", "val", "test")}
    folds = []
    for line in ("K562", "HCT116", "HEK293T", "RPE1"):
        choices = [r for r in records if group(r.cell_line) == line and r.role[1]]
        if len(choices) != 1:
            continue
        ho = choices[0]
        src = [r.context_id for r in records if r.role[0] and group(r.cell_line) != line]
        cov = set().union(*(present[c] for c in src))
        ok = {str(t) for t, n in zip(arrays[ho.context_id]["targets"], arrays[ho.context_id]["n_cells"]) if n >= 25}
        folds.append({"fold_id": f"F{len(folds)+1}", "held_out_context": ho.context_id,
                      "train_contexts": src, "excluded_same_group": [r.context_id for r in records if group(r.cell_line) == line],
                      "eval_targets": {s: [t for t in targets[s] if t in ok and t in cov] for s in ("val", "test")}})
    mask = np.ones(len(genes), bool)
    for f in folds:
        mask &= arrays[f["held_out_context"]]["detected"]
    return {"status": "BLOCKED_DRAFT", "accepted": False, "frozen": False,
            "canonicalization": "stored symbol only; unresolved alias/guide-connected membership NOT certified",
            "split_rule": "sha256(strip(symbol) UTF8) first64bit; test<.2; val<.4; train>=.4; no salt",
            "targets": targets, "folds": folds, "gene_axis_sha256": array_sha(genes),
            "gene_mask": {"indices": np.flatnonzero(mask).tolist(), "sha256": array_sha(mask)},
            "excluded_targets": sorted(t for t, n in counts.items() if n < 2)}


def preflight(reg_path, gene_path, integrity_path, a3_dir, license_review, full_hash=True):
    records = registry(reg_path)
    genes = np.array(Path(gene_path).read_text().splitlines()[1:], dtype=str)
    pins = json.loads(Path(integrity_path).read_text())
    receipt_certified = (pins.get("schema") == "prepared-PB-current-hash-identity-v1"
                         and sha_file(integrity_path) == ROOT_IDENTITY_RECEIPT_SHA)
    if pins.get("schema") == "prepared-PB-current-hash-identity-v1" and not receipt_certified:
        raise Blocked("root current hash/identity receipt changed")
    pinmap = {str(Path(c.get("path", c.get("identity_after", {}).get("resolved_path", ""))).resolve()): c for c in pins["checks"]}
    if pins.get("status") != "PASS":
        raise Blocked("prepared integrity record not PASS")
    facts = {}
    for name, want in PINNED_A3.items():
        path = Path(a3_dir) / name
        if sha_file(path) != want:
            raise Blocked(f"pinned A3 evidence changed: {name}")
        facts[name] = json.loads(path.read_text())
    if sha_file(license_review) != H1_REVIEW_SHA:
        raise Blocked("H1 CC0 review evidence changed")
    audits, arrays, proofs = {}, {}, {}
    for r in records:
        pin = pinmap.get(str(r.path.resolve()))
        if pin is None:
            raise Blocked(f"{r.context_id}: prepared integrity entry absent")
        audits[r.context_id], arrays[r.context_id] = light_file(r, genes, pin, full_hash, receipt_certified)
        audits[r.context_id]["prior_verified_hash_record"] = {"sha256": pin["actual_sha256"], "current_rehash": full_hash}
        lic = "UNKNOWN" if not r.license_text or "UNVERIFIED" in r.license_text else "SOURCE_DERIVED"
        if r.context_id == "H1":
            lic = "VERIFIED_CC0_1.0_A3_OVERLAY"
        proofs[r.context_id] = {"qc": r.qc, "license": lic, "license_text_inherited": r.license_text,
                                "complete_guides": "UNKNOWN", "complete_cells": "UNKNOWN", "control_provenance": "UNKNOWN"}
        if r.context_id == "H1":
            proofs[r.context_id]["license_overlay"] = {"historical_registry_text": r.license_text,
                "current_license": "CC0 1.0", "proof_path": str(Path(license_review).resolve()), "proof_sha256": H1_REVIEW_SHA,
                "source_uris": ["https://arcinstitute.org/tools/virtualcellatlas",
                                "https://raw.githubusercontent.com/ArcInstitute/arc-virtual-cell-atlas/main/virtual-cell-challenge/README.md"]}
    d = draft_split(records, arrays, genes)
    overlaps = facts["metadata_audit.json"]["guide_overlap"]
    blockers = ["real fitting/evaluation not authorized", "complete guide/cell provenance missing",
                "all-source alias/canonical target blocks uncertified", "Nadig license UNKNOWN"]
    for f in d["folds"]:
        f["leakage_status"] = "UNKNOWN"
        f["truth_cell_leakage"] = "UNKNOWN; all-input guide overlap does not prove reused cells/response truth"
        f["known_all_input_guide_overlaps"] = []
        for src in f["train_contexts"]:
            v = overlaps.get(f["held_out_context"] + "+" + src, overlaps.get(src + "+" + f["held_out_context"], {}))
            if v.get("shared_atomic_guide_ids", 0):
                f["leakage_status"] = "FAIL"
                f["known_all_input_guide_overlaps"].append({"source": src, "atomic_ids": v["shared_atomic_guide_ids"]})
    h1 = facts["H1_full_guide_metadata.json"]["summary"]
    if h1["identical_control_cell_batch_guide_tuples_all_three"]:
        proofs["H1"]["control_provenance"] = "FAIL_UNRESOLVED_REPEATED_POOL"
        blockers.append("H1 38176 control keys repeated across 3 partitions; independence not established")
    blockers += ["Orion full cell ledger absent; retained Batch1 does not certify full dataset",
                 "GWPS bulk lacks actual guide/cell identity ledger", "strict all-input guide rule fails known overlaps"]
    paths = [Path(reg_path), Path(gene_path), Path(integrity_path), Path(license_review)] + [Path(a3_dir) / p for p in PINNED_A3]
    record = {"status": "BLOCKED", "admissible": False, "leakage_zero": None,
              "proofs": proofs, "blockers": blockers, "inputs": audits,
              "evidence_sha256": {str(p.resolve()): sha_file(p) for p in paths}, "runtime_binding": binding(),
              "response_payloads_decoded": 0, "full_hash_opaque_bytes": full_hash,
              "root_identity_receipt_schema_and_sha_certified": receipt_certified,
              "draft_sha256": digest(d), "real_fit_count": 0, "real_metric_count": 0}
    return record, d


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("registry", "genes", "integrity", "a3-dir", "h1-license-review", "out"):
        ap.add_argument("--" + name, required=True, type=Path)
    ap.add_argument("--no-full-hash", action="store_true", help="hash status UNKNOWN; still BLOCKED")
    a = ap.parse_args()
    start = time.monotonic()
    try:
        record, d = preflight(a.registry, a.genes, a.integrity, a.a3_dir, a.h1_license_review, not a.no_full_hash)
        write_new(a.out / "blocked_draft_split.json", d)
        with (a.out / "blocked_draft_split.tsv").open("x") as f:
            f.write("target\tsplit\tstatus\n")
            for s, ts in d["targets"].items():
                for t in ts:
                    f.write(f"{t}\t{s}\tBLOCKED_DRAFT\n")
    except (Blocked, ValueError, KeyError, OSError) as e:
        record = {"status": "BLOCKED", "admissible": False, "blockers": [str(e)],
                  "response_payloads_decoded": 0, "real_fit_count": 0, "real_metric_count": 0}
    record["resource"] = {"wall_s": time.monotonic() - start, "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    write_new(a.out / "admissibility.json", record)
    write_new(a.out / "STOP_receipt.json", {"stage": "real-data preflight", "status": "STOP",
                                          "expected": "complete provenance/license/strict all-input guides",
                                          "observed": record["blockers"], "what_was_not_run": "real fit/evaluation, freeze, D/render/prep/submission",
                                          "admissibility_sha256": sha_file(a.out / "admissibility.json")})
    print(json.dumps({"status": "BLOCKED", "out": str(a.out), "response_payloads_decoded": 0}))
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
