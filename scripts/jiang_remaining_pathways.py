"""Phase 4 parallel item (c): process jiang's remaining 4 pathways
(IFNB, IFNG, TNFA, INS) — TGFB1 was already done in Phase 3.5 #4.

Same per-pathway pipeline as TGFB1, run sequentially with download -> R
conversion -> Python adapter -> delete raw+intermediate (R5: stay well
under the 200GB disk budget; each pathway's .rds + its mtx conversion
peaks around 3-4x the .rds size, so processing one at a time and deleting
before starting the next keeps peak usage to a single pathway at a time).

Resumable: checks reports/jiang_pathway_progress.json before starting a
pathway, so a re-run after an interruption just continues.
"""

from __future__ import annotations

import json
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))

from download import download_resumable  # noqa: E402

import vcc2026.io.adapters.jiang as jiang_adapter  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402
from vcc2026.qc.checks import pseudobulk_kd_quality  # noqa: E402
from vcc2026.schema import SCHEMAS  # noqa: E402

RAW_DIR = REPO_ROOT / "data" / "raw" / "jiang"
INTERIM_DIR = REPO_ROOT / "data" / "interim" / "jiang_mtx"
PROCESSED_DIR = REPO_ROOT / "data" / "processed" / "jiang"
PROGRESS_PATH = REPO_ROOT / "reports" / "jiang_pathway_progress.json"
LOG_PATH = REPO_ROOT / "reports" / "jiang_pathway_ingest.log"
R_SCRIPT = REPO_ROOT / "scripts" / "jiang_rds_to_mtx.R"

# (pathway context label, zenodo filename, md5) — from zenodo.org/api/records/14518762
PATHWAYS = [
    ("IFNG", "Seurat_object_IFNG_Perturb_seq.rds", "0fef1f14c36906e9c40e4d1c6aae6926"),
    ("TNFA", "Seurat_object_TNFA_Perturb_seq.rds", "60ed8bff6c749b1250f8fde9c5435c2e"),
    ("IFNB", "Seurat_object_IFNB_Perturb_seq.rds", "3eb5e7af1601bf562a5b20dea5de3dc9"),
    ("INS", "Seurat_object_INS_Perturb_seq.rds", "c7b830dfcc020545c3f222cad5b13b34"),
]
ZENODO_BASE = "https://zenodo.org/api/records/14518762/files"


def _log(msg: str) -> None:
    line = f"[{datetime.now(timezone.utc).isoformat()}] {msg}"
    print(line, flush=True)
    with LOG_PATH.open("a") as f:
        f.write(line + "\n")


def load_progress() -> dict:
    if PROGRESS_PATH.exists():
        return json.loads(PROGRESS_PATH.read_text())
    return {"done": []}


def save_progress(progress: dict) -> None:
    PROGRESS_PATH.write_text(json.dumps(progress, indent=2))


def process_one_pathway(context: str, filename: str, md5: str, axis) -> jiang_adapter.AdapterOutput:
    rds_path = RAW_DIR / filename
    mtx_dir = INTERIM_DIR / context

    _log(f"[{context}] downloading {filename}...")
    download_resumable(f"{ZENODO_BASE}/{filename}/content", rds_path, expected_md5=md5)

    _log(f"[{context}] converting rds -> mtx...")
    subprocess.run(["Rscript", str(R_SCRIPT), str(rds_path), str(mtx_dir)], check=True)

    _log(f"[{context}] running jiang adapter...")
    output = jiang_adapter.run_adapter(mtx_dir=mtx_dir, axis=axis)

    _log(
        f"[{context}] n_cells={output.n_cells_total} "
        f"dropped_shape={output.n_cells_dropped_construct_shape} "
        f"target_mismatch={output.n_target_mismatch} "
        f"contexts_seen={output.contexts_seen}"
    )
    assert output.contexts_seen == [context] or set(output.contexts_seen) == {context}, (
        f"[{context}] unexpected contexts_seen={output.contexts_seen} — "
        "docs/dataset_notes/jiang.md claims one pathway per file; stop and investigate, don't guess (R2)."
    )

    _log(f"[{context}] cleaning up raw/interim files (R5)...")
    rds_path.unlink(missing_ok=True)
    import shutil

    shutil.rmtree(mtx_dir, ignore_errors=True)

    return output


def merge_and_write(new_outputs: dict[str, jiang_adapter.AdapterOutput], axis) -> None:
    pb_path = PROCESSED_DIR / "pseudobulk.parquet"
    gl_path = PROCESSED_DIR / "guide_level.parquet"
    nm_path = PROCESSED_DIR / "noise_model.parquet"

    existing_pb = pd.read_parquet(pb_path)
    existing_pb = existing_pb.drop(columns=[c for c in ("self_log2fc", "kd_quality") if c in existing_pb.columns])
    existing_gl = pd.read_parquet(gl_path)
    existing_nm = pd.read_parquet(nm_path)

    pb_parts = [existing_pb] + [o.pseudobulk for o in new_outputs.values()]
    gl_parts = [existing_gl] + [o.guide_level for o in new_outputs.values()]
    nm_parts = [existing_nm] + [o.noise_model for o in new_outputs.values()]

    pb = pd.concat(pb_parts, ignore_index=True)
    gl = pd.concat(gl_parts, ignore_index=True)
    nm = pd.concat(nm_parts, ignore_index=True)

    kd_result = pseudobulk_kd_quality(pb, axis.ensembl_ids)
    pb = pb.merge(kd_result.table, on=["dataset_id", "cell_line", "context", "target_gene"], how="left", validate="one_to_one")

    SCHEMAS["pseudobulk"].validate(pb)
    SCHEMAS["guide_level"].validate(gl)
    SCHEMAS["noise_model"].validate(nm)

    pb.to_parquet(pb_path, index=False)
    gl.to_parquet(gl_path, index=False)
    nm.to_parquet(nm_path, index=False)
    _log(f"wrote merged tables: pseudobulk={len(pb)} guide_level={len(gl)} noise_model={len(nm)}")


def main() -> None:
    LOG_PATH.parent.mkdir(parents=True, exist_ok=True)
    progress = load_progress()
    axis = resolve_active_axis()

    new_outputs: dict[str, jiang_adapter.AdapterOutput] = {}
    for context, filename, md5 in PATHWAYS:
        if context in progress["done"]:
            _log(f"[{context}] already done, skipping")
            continue
        try:
            output = process_one_pathway(context, filename, md5, axis)
        except Exception as e:
            _log(f"[{context}] FAILED: {e}")
            raise
        new_outputs[context] = output
        # merge immediately so a crash on a later pathway doesn't lose this one's work
        merge_and_write({context: output}, axis)
        progress["done"].append(context)
        save_progress(progress)

    _log(f"all done. progress={progress}")


if __name__ == "__main__":
    main()
