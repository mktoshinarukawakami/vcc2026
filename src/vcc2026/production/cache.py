"""Cache keys and metadata for every intermediate the production pipeline writes.

A cached artifact is reused only if ALL key components recorded in its metadata equal the current ones:
  normalized spec SHA, context id, context target-list SHA, gene-axis SHA, control input SHA,
  source registry SHA, model config SHA (the stage's config subset), neighbor policy version,
  neighbor table SHA (the context's gated promoter + 2-50 kb pair tables; "n/a" for stages that do not read
  them), git SHA (HEAD, "+dirty" when src/scripts/configs differ from it), stage code SHA (sha256 over the code
  files the stage executes), upstream artifact keys.
The git SHA is a key component since item 2 (user instruction 2026-10-15, cache policy F); the stage code SHA is
kept as well so an uncommitted edit of a stage's code also changes its key.
Caches of different neighbor policies never share a key. An artifact written under another policy is never
reused or relabelled, even when its content would be identical: metadata is written only by the stage that
built the artifact, and there is no adoption path.

Artifacts live under <root>/data/interim/production_cache/<stage>/<key>/ ; the directory name IS the key,
so an artifact can never be selected by context label or file-name suffix.
"""
from __future__ import annotations

import datetime as dt
import json
import subprocess
from pathlib import Path

from .spec import canonical_json, sha256_bytes, sha256_file

KEY_FIELDS = ["stage", "spec_sha256", "context_id", "target_list_sha256", "gene_axis_sha256", "control_sha256",
              "source_registry_sha256", "model_config_sha256", "neighbor_policy_version", "neighbor_table_sha256",
              "git_sha", "stage_code_sha256", "upstream"]
UNRESOLVED = "unresolved"   # prefix of a component that is not known yet (e.g. the neighbor table before pairs ran)

# code files each stage executes (relative to the repo root); any edit changes that stage's key
STAGE_CODE = {
    "pairs": ["src/vcc2026/production/neighbors.py", "scripts/promoter_neighbour_override.py",
              "scripts/bidirectional_ridge_transfer.py", "src/vcc2026/harmonize/genes.py"],
    "dmat": ["scripts/build_vcc_submission_v11_topline.py", "scripts/build_vcc_submission_v9_3src_gwps.py",
             "scripts/renderer_pds_topline.py", "scripts/zramp_inflation.py", "scripts/source_delta.py",
             "scripts/pseudocount_shrinkage.py", "scripts/renderer_transfer_backbone_gwps.py",
             "src/vcc2026/production/seeds.py", "src/vcc2026/harmonize/genes.py"],
    "prom": ["src/vcc2026/production/neighbors.py"],
    "nb50": ["src/vcc2026/production/neighbors.py", "scripts/renderer_pds_topline.py",
             "src/vcc2026/production/neighbor_policy.py"],
    "render": ["scripts/production/render_contexts.py", "scripts/build_v11_dualmoment_render.py",
               "src/vcc2026/production/resolved_spec.py",
               "scripts/dual_moment_emitter.py", "scripts/collapse_test_contextA.py",
               "scripts/build_voteagree_punchnorm_and_norm13.py", "scripts/build_vcc_submission_v4.py",
               "src/vcc2026/production/seeds.py", "src/vcc2026/production/m_policy.py"],
}
SOURCE_REGISTRY_FILES = ["configs/datasets.yaml", "configs/canonical_genes.yaml",
                         "data/processed/orion/pseudobulk.parquet",
                         "data/interim/replogle_k562_gwps_bulk_shrinkable.parquet",
                         "data/interim/replogle_k562_gwps_bulk_delta.parquet",
                         "data/interim/replogle_k562_gwps_bulk_ntc_cpm_axis.npy",
                         "reports/pds_topline_weights_official.json",
                         "data/external/ensembl_gtf/Homo_sapiens.GRCh38.110.gtf.gz"]


def stage_code_sha(root: Path, stage: str) -> str:
    parts = []
    for rel in sorted(STAGE_CODE[stage]):
        parts.append(f"{rel}:{sha256_file(root / rel)}")
    return sha256_bytes("\n".join(parts).encode())


def source_registry_sha(root: Path, file_hashes: dict | None = None) -> tuple[str, dict]:
    """sha256 over the source registry files (hashes may be passed in to avoid re-reading large files)."""
    hashes = dict(file_hashes or {})
    for rel in SOURCE_REGISTRY_FILES:
        if rel not in hashes:
            hashes[rel] = sha256_file(root / rel)
    return sha256_bytes(canonical_json(hashes)), hashes


def config_sha(cfg_subset) -> str:
    return sha256_bytes(canonical_json(cfg_subset))


def make_key(components: dict) -> str:
    missing = [k for k in KEY_FIELDS if k not in components]
    if missing:
        raise ValueError(f"cache key components missing: {missing}")
    return sha256_bytes(canonical_json({k: components[k] for k in KEY_FIELDS}))


def git_head(root: Path) -> str:
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=root, capture_output=True, text=True).stdout.strip()
    except Exception:  # noqa: BLE001
        return "unknown"


def git_key(root: Path) -> str:
    """Git SHA for cache keys: HEAD, with "+dirty" when tracked files under src/scripts/configs differ from it."""
    head = git_head(root)
    dirty = subprocess.run(["git", "diff", "--quiet", "HEAD", "--", "src", "scripts", "configs"], cwd=root).returncode
    return head + ("+dirty" if dirty else "")


def neighbor_table_sha(files: dict) -> str:
    """sha256 over the gated pair tables of a pairs artifact ({name: {path, sha256}} from its metadata)."""
    need = ("promoter_pairs_gated.csv", "pairs_2_50kb_gated.csv")
    return sha256_bytes(canonical_json({n: files[n]["sha256"] for n in need}))


def unresolved(components: dict) -> list[str]:
    return [k for k in KEY_FIELDS if isinstance(components.get(k), str) and components[k].startswith(UNRESOLVED)]


class ArtifactStore:
    def __init__(self, root: Path, base: Path | None = None):
        """base: the cache root (default <root>/data/interim/production_cache); a clean run passes its own."""
        self.root = Path(root)
        self.base = Path(base) if base is not None else self.root / "data" / "interim" / "production_cache"

    def dir_for(self, stage: str, key: str) -> Path:
        return self.base / stage / key

    def write_meta(self, stage: str, components: dict, files: dict, provenance: dict | None = None) -> Path:
        if unresolved(components):
            raise StaleCacheError(f"{stage}: key components not resolved ({unresolved(components)}); nothing written")
        key = make_key(components)
        d = self.dir_for(stage, key)
        meta = dict(key=key, components={k: components[k] for k in KEY_FIELDS},
                    files={n: dict(path=str(p), sha256=sha256_file(Path(p))) for n, p in files.items()},
                    git_sha_recorded=git_head(self.root), created=dt.datetime.now().isoformat(),
                    provenance=provenance or {})
        d.mkdir(parents=True, exist_ok=True)
        (d / "metadata.json").write_text(json.dumps(meta, indent=1))
        return d

    def check(self, stage: str, components: dict) -> dict:
        """Look up the artifact for these components. Returns status reusable / missing / stale with reasons.
        'stale' = an artifact exists for this stage+context whose recorded components differ."""
        key = make_key(components)
        d = self.dir_for(stage, key)
        if (d / "metadata.json").exists():
            meta = json.loads((d / "metadata.json").read_text())
            diffs = [k for k in KEY_FIELDS if meta["components"].get(k) != components[k]]
            bad_files = [n for n, f in meta["files"].items()
                         if not Path(f["path"]).exists() or sha256_file(Path(f["path"])) != f["sha256"]]
            if diffs or bad_files:
                return dict(status="stale", key=key, dir=str(d), component_mismatch=diffs, file_mismatch=bad_files)
            return dict(status="reusable", key=key, dir=str(d), files=meta["files"])
        others = []
        sd = self.base / stage
        if sd.exists():
            for m in sd.glob("*/metadata.json"):
                meta = json.loads(m.read_text())
                if meta["components"].get("context_id") == components["context_id"]:
                    others.append(dict(key=meta["key"], component_mismatch=[
                        k for k in KEY_FIELDS if meta["components"].get(k) != components[k]]))
        return dict(status="missing" if not others else "stale", key=key, dir=str(d), other_artifacts=others)

    def validate_for_use(self, stage: str, components: dict, artifact_dir: Path) -> None:
        """Raise if an artifact directory chosen by a caller does not carry exactly these components."""
        meta_p = Path(artifact_dir) / "metadata.json"
        if not meta_p.exists():
            raise StaleCacheError(f"{stage}: {artifact_dir} has no metadata")
        meta = json.loads(meta_p.read_text())
        diffs = [k for k in KEY_FIELDS if meta["components"].get(k) != components[k]]
        if diffs:
            raise StaleCacheError(f"{stage}: cached artifact {artifact_dir.name} does not match the current inputs "
                                  f"({', '.join(diffs)}); it is not reused")


class StaleCacheError(RuntimeError):
    pass
