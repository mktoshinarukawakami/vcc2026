"""Provisional INTERNAL synthetic contract checks, never an official release parser.

Only tiny, explicitly labelled JSON fixtures are accepted. No h5ad matrices,
external downloads, production stages, or submission operations are supported.
The production NormalizedSubmissionSpec is reused from SHA-pinned stdlib code.
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
import types
from dataclasses import dataclass
from pathlib import Path

SCHEMA = "vcc-final-readiness-synthetic-description-v1"
CONTROL_SCHEMA = "vcc-final-readiness-synthetic-control-metadata-v1"
SPEC_SOURCE_SHA256 = "5b2fc4f8a6e7bd7ca4a7f740ecd85fb6405b0a7904c8f61e56e0f2a0b2c4fae7"
CANONICAL_CELLS = 400
MAX_FIXTURE_BYTES = 1 << 20  # bounded fixture I/O, not a production resource rule


class ContractStop(ValueError):
    """Fail closed with a stable code and the affected internal-fixture location."""

    def __init__(self, code: str, location: str, message: str):
        self.code, self.location = code, location
        super().__init__(f"{code} at {location}: {message}")


def stop(code: str, location: str, message: str):
    raise ContractStop(code, location, message)


def _sha(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def load_spec_contract(source: Path, expected_sha256: str = SPEC_SOURCE_SHA256):
    """Execute the already audited, SHA-pinned spec.py only; no package init/cache."""
    try:
        raw = Path(source).read_bytes()
    except OSError as exc:
        stop("SPEC_SOURCE_READ_ERROR", "production_contract", type(exc).__name__)
    if _sha(raw) != expected_sha256:
        stop("SPEC_SOURCE_HASH", "production_contract", "audited source hash differs")
    name = "_vcc_synthetic_readiness_spec_" + expected_sha256[:16]
    if name not in sys.modules:
        module = types.ModuleType(name)
        module.__file__ = str(source)
        sys.modules[name] = module  # dataclass lookup needs the module registered
        try:
            exec(compile(raw, str(source), "exec"), module.__dict__)
        except Exception:
            del sys.modules[name]
            raise
    return sys.modules[name]


def _object(value, required: set[str], location: str):
    if not isinstance(value, dict) or any(not isinstance(k, str) for k in value):
        stop("OBJECT_REQUIRED", location, "a string-keyed object is required")
    unknown = sorted(set(value) - required)
    missing = sorted(required - set(value))
    if unknown:
        stop("UNKNOWN_FIELD", location, ", ".join(unknown))
    if missing:
        stop("MISSING_FIELD", location, ", ".join(missing))


def _name(value, location: str):
    if not isinstance(value, str) or not value or value.strip() != value or "\n" in value or "\r" in value:
        stop("NAME_REQUIRED", location, "a nonempty unmodified single-line name is required")


def _names(value, location: str):
    if not isinstance(value, list) or not value:
        stop("NONEMPTY_ORDERED_LIST_REQUIRED", location, "an ordered nonempty list is required")
    for i, item in enumerate(value):
        _name(item, f"{location}[{i}]")
    if len(set(value)) != len(value):
        stop("DUPLICATE_NAME", location, "names must be unique; no automatic deduplication")


def _hash(value, location: str):
    if not isinstance(value, str) or re.fullmatch(r"[0-9a-f]{64}", value) is None:
        stop("SHA256_REQUIRED", location, "lowercase 64-character SHA-256 is required")


def _positive_int(value, location: str):
    if type(value) is not int or value <= 0:  # bool and float are deliberately rejected
        stop("POSITIVE_INTEGER_REQUIRED", location, "positive integer required; no coercion")


def _json(raw: bytes, location: str):
    def pairs(items):
        result = {}
        for key, value in items:
            if key in result:
                stop("DUPLICATE_JSON_FIELD", location, "duplicate field")
            result[key] = value
        return result

    def constant(_value):
        stop("NONFINITE_JSON", location, "NaN/Infinity are not JSON input values")

    try:
        return json.loads(raw, object_pairs_hook=pairs, parse_constant=constant)
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        stop("JSON_INVALID", location, type(exc).__name__)


def _read(root: Path, relative: str, receipts: dict, expected_hash: str | None = None):
    _name(relative, "input_path")
    rel = Path(relative)
    if rel.is_absolute() or ".." in rel.parts:
        stop("INPUT_PATH_ESCAPE", relative, "only paths inside the fixture root are allowed")
    path = (root / rel).resolve()
    if not path.is_relative_to(root):
        stop("INPUT_PATH_ESCAPE", relative, "resolved path leaves the fixture root")
    try:
        if not path.is_file():
            stop("INPUT_MISSING", relative, "fixture file is missing or is not a regular file")
        if path.stat().st_size > MAX_FIXTURE_BYTES:
            stop("FIXTURE_SIZE_LIMIT", relative, "not a bounded metadata fixture")
        with path.open("rb") as stream:
            raw = stream.read(MAX_FIXTURE_BYTES + 1)
    except OSError as exc:
        stop("INPUT_READ_ERROR", relative, type(exc).__name__)
    if len(raw) > MAX_FIXTURE_BYTES:
        stop("FIXTURE_SIZE_LIMIT", relative, "fixture grew beyond the bounded read")
    actual = _sha(raw)
    if expected_hash is not None and actual != expected_hash:
        stop("INPUT_HASH_MISMATCH", relative, "bytes differ from the declared provenance hash")
    receipts[relative] = dict(sha256=actual, bytes=len(raw))
    return raw


@dataclass
class SyntheticReadinessResult:
    spec: object
    contract: object
    input_receipts: dict
    spec_source: str

    def report(self) -> dict:
        problems = self.contract.structural_problems(self.spec)
        if problems:
            stop("NORMALIZED_SPEC_INVALID", "normalized_spec", ", ".join(p["code"] for p in problems))
        noncanonical = self.contract.noncanonical_cells(self.spec, CANONICAL_CELLS)
        return dict(
            verdict="SYNTHETIC_INTERNAL_CONTRACT_VALID",
            official_external_format="UNKNOWN_UNINSPECTED",
            official_adapter_complete=False,
            heavy_build_ready=False,
            render_allowed=False,
            submit_allowed=False,
            render_count_gate="STOP_NONCANONICAL_OUTPUT_CELL_COUNT" if noncanonical else "CANONICAL_COUNTS_ONLY_PASS",
            noncanonical_output_cells=noncanonical,
            context_order=self.spec.context_ids,
            ordered_targets={c.context_id: list(c.targets) for c in self.spec.contexts},
            output_cells={c.context_id: dict(c.output_cells) for c in self.spec.contexts},
            spec_sha256=self.spec.spec_sha256,
            gene_axis_sha256=self.spec.gene_axis["sha256"],
            target_list_sha256={c.context_id: c.target_list_sha256 for c in self.spec.contexts},
            input_receipts=dict(self.input_receipts),
            production_spec_source=dict(path=self.spec_source, sha256=SPEC_SOURCE_SHA256),
            checks_limited_to="synthetic metadata/byte hashes; no real control biology or matrix inspection",
        )

    def require_canonical_counts(self):
        """Count-condition check only; it cannot authorize a render, even on PASS."""
        report = self.report()
        if report["noncanonical_output_cells"]:
            stop("STOP_NONCANONICAL_OUTPUT_CELL_COUNT", "output_cells", "parsed counts preserved; rendering is blocked")


def validate_fixture(description_file: str, fixture_root: Path, spec_source: Path) -> SyntheticReadinessResult:
    """Validate a labelled INTERNAL fixture and seal the existing normalized spec.

    This does not recognize the unknown 10/22 external release format. Hashes
    cover the description, axis metadata and each control metadata file read.
    """
    root = Path(fixture_root).resolve()
    contract = load_spec_contract(spec_source)
    receipts = {}
    payload = _json(_read(root, description_file, receipts), description_file)
    _object(payload, {"schema", "scope", "genes", "gene_axis_sha256", "axis_file", "axis_file_sha256", "contexts", "source_input_hashes"}, "description")
    if payload["schema"] != SCHEMA or payload["scope"] != "SYNTHETIC_ONLY":
        stop("SYNTHETIC_SCHEMA_REQUIRED", "description", "external/official inputs are not supported")
    genes = payload["genes"]
    _names(genes, "genes")
    _hash(payload["gene_axis_sha256"], "gene_axis_sha256")
    if payload["gene_axis_sha256"] != contract.list_sha256(genes):
        stop("GENE_AXIS_HASH", "gene_axis_sha256", "ordered gene list differs")
    _name(payload["axis_file"], "axis_file")
    _hash(payload["axis_file_sha256"], "axis_file_sha256")
    hashes = payload["source_input_hashes"]
    if not isinstance(hashes, dict) or any(not isinstance(k, str) for k in hashes):
        stop("PROVENANCE_MAP_REQUIRED", "source_input_hashes", "path-to-SHA object required")
    for name, digest in hashes.items():
        _name(name, "source_input_hashes.path")
        _hash(digest, f"source_input_hashes.{name}")
    contexts = payload["contexts"]
    if not isinstance(contexts, list) or not contexts:
        stop("NONEMPTY_CONTEXTS_REQUIRED", "contexts", "nonempty context list required")
    cs, context_ids = [], []
    expected_files = {payload["axis_file"]}
    for i, context in enumerate(contexts):
        loc = f"contexts[{i}]"
        _object(context, {"context_id", "control_file", "control_sha256", "targets", "target_list_sha256", "output_cells"}, loc)
        _name(context["context_id"], loc + ".context_id")
        context_ids.append(context["context_id"])
        _name(context["control_file"], loc + ".control_file")
        expected_files.add(context["control_file"])
        _hash(context["control_sha256"], loc + ".control_sha256")
        targets = context["targets"]
        _names(targets, loc + ".targets")
        _hash(context["target_list_sha256"], loc + ".target_list_sha256")
        if context["target_list_sha256"] != contract.list_sha256(targets):
            stop("TARGET_LIST_HASH", loc, "ordered target list differs")
        cells = context["output_cells"]
        if type(cells) is int:
            _positive_int(cells, loc + ".output_cells")
            cells = {target: cells for target in targets}
        else:
            _object(cells, set(targets), loc + ".output_cells")
            for target, number in cells.items():
                _positive_int(number, loc + ".output_cells." + target)
            cells = {target: cells[target] for target in targets}
        cs.append(contract.ContextSpec(context_id=context["context_id"], control_file=context["control_file"],
                                       control_sha256=context["control_sha256"], targets=list(targets),
                                       output_cells=cells, target_list_sha256=context["target_list_sha256"],
                                       neighbor_measured_control=context["control_file"]))
    if len(set(context_ids)) != len(context_ids):
        stop("DUPLICATE_CONTEXT", "contexts", "context ids must be unique")
    if set(hashes) != expected_files:
        stop("PROVENANCE_FILE_SET", "source_input_hashes", "exact hashes for the axis and all control fixtures are required")
    if hashes[payload["axis_file"]] != payload["axis_file_sha256"]:
        stop("PROVENANCE_HASH_CONFLICT", "axis_file", "two declared hashes disagree")
    axis = _json(_read(root, payload["axis_file"], receipts, payload["axis_file_sha256"]), payload["axis_file"])
    if axis != genes:
        stop("AXIS_FILE_ORDER", "axis_file", "fixture gene order differs from normalized axis")
    for context in cs:
        if hashes[context.control_file] != context.control_sha256:
            stop("PROVENANCE_HASH_CONFLICT", context.context_id, "control hashes disagree")
        control = _json(_read(root, context.control_file, receipts, context.control_sha256), context.control_file)
        _object(control, {"schema", "genes", "is_control", "n_cells"}, context.control_file)
        if control["schema"] != CONTROL_SCHEMA or control["is_control"] is not True:
            stop("SYNTHETIC_CONTROL_REQUIRED", context.control_file, "a synthetic control metadata fixture is required")
        if control["genes"] != genes:
            stop("CONTROL_AXIS_ORDER", context.control_file, "control gene order differs")
        _positive_int(control["n_cells"], context.control_file + ".n_cells")
    spec = contract.NormalizedSubmissionSpec(
        adapter=dict(name="synthetic_readiness_contract", version="0.1-provisional-internal"),
        gene_axis=dict(genes=list(genes), n_genes=len(genes), sha256=contract.list_sha256(genes)),
        contexts=cs,
        expected_output=dict(path="SYNTHETIC_ONLY_DO_NOT_RENDER.h5ad", row_order="contexts in spec order; targets in spec order; output_cells rows per target"),
        source_input_hashes={name: rec["sha256"] for name, rec in receipts.items()},
        profile=dict(seed_policy="keyed_v1", global_seed=111101, neighbor_policy="uniform_cis_cap_v1", m_initial={}, compat_baseline=None),
        extra=dict(synthetic_only=True, submit_allowed=False, official_adapter_complete=False),
    ).seal()
    result = SyntheticReadinessResult(spec, contract, receipts, str(spec_source))
    result.report()  # check actual production structural contract, no production stage
    return result
