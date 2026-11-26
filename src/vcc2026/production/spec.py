"""NormalizedSubmissionSpec: the single internal description of what the production pipeline must produce.

Production code reads contexts, per-context target lists, per context-target output cell counts, the ordered
gene axis and control files ONLY from this object. External formats (validation A/B/C files, mock final
inputs, the official final release) are converted into it by adapters (vcc2026.production.adapters); the
pipeline never parses those formats itself.

Fields (schema 1.0):
  schema_version, adapter {name, version}
  gene_axis {genes (ordered), n_genes, sha256}
  contexts [ {context_id, control_file, control_sha256, targets (ordered), target_list_sha256,
              output_cells {target: int}, neighbor_measured_control (optional; defaults to control_file)} ]
  expected_output {path, row_order}
  source_input_hashes {relative path: sha256} (every external file the adapter read)
  profile {seed_policy, global_seed, neighbor_policy (vcc2026.production.neighbor_policy),
           legacy_cpm_cap_contexts {context_id: bool} (legacy_toki315_v0 only),
           m_initial {context_id: float}}   (run-profile choices made by the adapter, e.g. validation compat)
  spec_sha256 = sha256 of the canonical JSON of everything above (sorted keys, no whitespace)

Structural problems are reported, never auto-corrected. A non-canonical output cell count is NOT a parse
error: the spec loads, and the preflight / render stage stop with NONCANONICAL_OUTPUT_CELL_COUNT.
"""
from __future__ import annotations

import copy
import hashlib
import json
from collections import Counter
from dataclasses import asdict, dataclass, field
from pathlib import Path

SCHEMA_VERSION = "1.0"


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def list_sha256(items: list[str]) -> str:
    """Order-sensitive hash of a list of names (newline-joined UTF-8)."""
    return sha256_bytes("\n".join(items).encode())


def canonical_json(obj) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode()


@dataclass
class ContextSpec:
    context_id: str
    control_file: str
    control_sha256: str
    targets: list[str]
    output_cells: dict[str, int]
    target_list_sha256: str = ""
    neighbor_measured_control: str | None = None

    def __post_init__(self):
        if not self.target_list_sha256:
            self.target_list_sha256 = list_sha256(self.targets)


@dataclass
class NormalizedSubmissionSpec:
    adapter: dict
    gene_axis: dict
    contexts: list[ContextSpec]
    expected_output: dict
    source_input_hashes: dict
    profile: dict
    schema_version: str = SCHEMA_VERSION
    spec_sha256: str = ""
    extra: dict = field(default_factory=dict)

    # ---------- identity ----------
    def body(self) -> dict:
        d = asdict(self)
        d.pop("spec_sha256")
        return d

    def compute_sha256(self) -> str:
        return sha256_bytes(canonical_json(self.body()))

    def seal(self) -> "NormalizedSubmissionSpec":
        self.spec_sha256 = self.compute_sha256()
        return self

    # ---------- access ----------
    def context(self, context_id: str) -> ContextSpec:
        for c in self.contexts:
            if c.context_id == context_id:
                return c
        raise KeyError(context_id)

    @property
    def context_ids(self) -> list[str]:
        return [c.context_id for c in self.contexts]

    @property
    def genes(self) -> list[str]:
        return list(self.gene_axis["genes"])

    # ---------- persistence ----------
    def save(self, path: Path) -> None:
        if self.spec_sha256 != self.compute_sha256():
            raise ValueError("spec not sealed or modified after sealing")
        Path(path).write_text(json.dumps(asdict(self), indent=1, ensure_ascii=False))

    @classmethod
    def from_dict(cls, d: dict) -> "NormalizedSubmissionSpec":
        d = copy.deepcopy(d)
        d["contexts"] = [ContextSpec(**c) for c in d["contexts"]]
        return cls(**d)

    @classmethod
    def load(cls, path: Path, verify: bool = True) -> "NormalizedSubmissionSpec":
        spec = cls.from_dict(json.loads(Path(path).read_text()))
        if verify and spec.spec_sha256 != spec.compute_sha256():
            raise ValueError(f"spec_sha256 mismatch in {path}")
        return spec

    def permuted(self, context_order: list[str] | None = None, target_orders: dict | None = None
                 ) -> "NormalizedSubmissionSpec":
        """Copy with a different context order and/or per-context target order (tests only)."""
        s = copy.deepcopy(self)
        if context_order is not None:
            s.contexts = [s.context(c) for c in context_order]
        for c in s.contexts:
            if target_orders and c.context_id in target_orders:
                c.targets = list(target_orders[c.context_id])
                c.target_list_sha256 = list_sha256(c.targets)
        return s.seal()


def structural_problems(spec: NormalizedSubmissionSpec) -> list[dict]:
    """Hard input problems (preflight FAIL). Non-canonical cell counts are not listed here."""
    p = []
    def add(code, msg, **kw):
        p.append(dict(code=code, message=msg, **kw))
    if spec.schema_version != SCHEMA_VERSION:
        add("SCHEMA_VERSION", f"schema {spec.schema_version} != {SCHEMA_VERSION}")
    if spec.spec_sha256 != spec.compute_sha256():
        add("SPEC_SHA_MISMATCH", "spec_sha256 does not match the content")
    genes = spec.gene_axis.get("genes", [])
    if not genes:
        add("EMPTY_GENE_AXIS", "gene axis is empty")
    dup_g = sorted(g for g, n in Counter(genes).items() if n > 1)
    if dup_g:
        add("DUPLICATE_GENE", f"{len(dup_g)} duplicated gene names", examples=dup_g[:10])
    if spec.gene_axis.get("n_genes") != len(genes) or spec.gene_axis.get("sha256") != list_sha256(genes):
        add("GENE_AXIS_HEADER", "gene_axis n_genes / sha256 inconsistent with the gene list")
    if not spec.contexts:
        add("EMPTY_CONTEXTS", "no contexts")
    ids = spec.context_ids
    if len(set(ids)) != len(ids):
        add("DUPLICATE_CONTEXT", f"duplicated context ids {sorted(i for i, n in Counter(ids).items() if n > 1)}")
    for c in spec.contexts:
        if not c.targets:
            add("EMPTY_TARGET_LIST", f"context {c.context_id}: empty target list", context=c.context_id)
        if len(set(c.targets)) != len(c.targets):
            d = sorted(t for t, n in Counter(c.targets).items() if n > 1)
            add("DUPLICATE_TARGET", f"context {c.context_id}: duplicated targets {d[:10]}", context=c.context_id)
        if c.target_list_sha256 != list_sha256(c.targets):
            add("TARGET_LIST_SHA", f"context {c.context_id}: target_list_sha256 inconsistent", context=c.context_id)
        missing = [t for t in c.targets if t not in c.output_cells]
        extra = [t for t in c.output_cells if t not in set(c.targets)]
        if missing or extra:
            add("OUTPUT_CELLS_MAP", f"context {c.context_id}: output_cells missing {missing[:5]} extra {extra[:5]}",
                context=c.context_id)
        bad = [t for t, n in c.output_cells.items() if not isinstance(n, int) or n <= 0]
        if bad:
            add("OUTPUT_CELLS_VALUE", f"context {c.context_id}: non-positive / non-integer output cells {bad[:5]}",
                context=c.context_id)
    return p


def noncanonical_cells(spec: NormalizedSubmissionSpec, canonical: int) -> list[dict]:
    out = []
    for c in spec.contexts:
        for t in c.targets:
            n = c.output_cells.get(t)
            if n != canonical:
                out.append(dict(context=c.context_id, target=t, output_cells=n, canonical=canonical))
    return out
