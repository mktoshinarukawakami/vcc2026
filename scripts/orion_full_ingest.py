#!/usr/bin/env python3
"""Phase 3.5 #2: ingest orion's full 332-batch corpus (HCT116 + HEK293T).

Downloads one batch parquet at a time (scripts/download.py), streams it into
the shared accumulators (vcc2026.io.adapters.orion.process_batch_file), then
DELETES the raw file before moving to the next — orion's full corpus is
~126GB, comfortably under CLAUDE.md R6's 200GB cap only because it never
sits on disk all at once (peak: ~1 batch, ~380MB, plus whatever's already
cached from other datasets).

Resumable: progress (which batches are done + the accumulator state) is
checkpointed to `data/interim/orion_full_ingest_checkpoint.pkl` after every
batch, so an interrupted run picks up where it left off rather than
restarting the 100+GB pull. Progress is also logged line-by-line to
`data/interim/orion_full_ingest.log` for `tail -f` monitoring.

Usage:
    uv run python scripts/orion_full_ingest.py [--limit N]   # N batches, for testing
"""

from __future__ import annotations

import argparse
import pickle
import sys
import time
from pathlib import Path

import requests

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from vcc2026.harmonize.cell_lines import load_registry  # noqa: E402
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402
from vcc2026.io.adapters import orion as orion_adapter  # noqa: E402

CHECKPOINT_EVERY = 10  # batches between checkpoint writes — the pickle is several GB, don't write it every batch
CHECKPOINT_PATH = REPO_ROOT / "data" / "interim" / "orion_full_ingest_checkpoint.pkl"
LOG_PATH = REPO_ROOT / "data" / "interim" / "orion_full_ingest.log"
BATCH_DIR = REPO_ROOT / "data" / "raw" / "orion" / "data"
HF_API = "https://huggingface.co/api/datasets/Xaira-Therapeutics/X-Atlas-Orion"
HF_BASE = "https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Orion/resolve/main"


def _log(msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    LOG_PATH.parent.mkdir(parents=True, exist_ok=True)
    with LOG_PATH.open("a") as f:
        f.write(line + "\n")


def list_all_batches() -> list[str]:
    resp = requests.get(HF_API, timeout=60)
    resp.raise_for_status()
    siblings = resp.json()["siblings"]
    files = sorted(s["rfilename"] for s in siblings if s["rfilename"].startswith("data/") and s["rfilename"].endswith(".parquet"))
    return files


def save_checkpoint(state, done_batches: set[str], all_batches: list[str]) -> None:
    CHECKPOINT_PATH.parent.mkdir(parents=True, exist_ok=True)
    tmp = CHECKPOINT_PATH.with_suffix(".pkl.tmp")
    with tmp.open("wb") as f:
        pickle.dump({"state": state, "done_batches": done_batches, "all_batches": all_batches}, f)
    tmp.rename(CHECKPOINT_PATH)


def load_checkpoint():
    if not CHECKPOINT_PATH.exists():
        return None
    with CHECKPOINT_PATH.open("rb") as f:
        return pickle.load(f)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=None, help="process only the first N remaining batches (testing)")
    args = parser.parse_args()

    checkpoint = load_checkpoint()
    if checkpoint is not None:
        state = checkpoint["state"]
        done_batches = checkpoint["done_batches"]
        all_batches = checkpoint["all_batches"]
        _log(f"resumed from checkpoint: {len(done_batches)}/{len(all_batches)} batches done, {state.n_cells_total} cells so far")
    else:
        axis = resolve_active_axis()
        state = orion_adapter.new_ingest_state(axis)
        done_batches = set()
        all_batches = list_all_batches()
        _log(f"fresh start: {len(all_batches)} batches to process")
        save_checkpoint(state, done_batches, all_batches)

    symbol_ref = load_symbol_to_ensembl_reference()
    cell_line_registry = load_registry()

    remaining = [b for b in all_batches if b not in done_batches]
    if args.limit is not None:
        remaining = remaining[: args.limit]

    for i, rel_path in enumerate(remaining):
        filename = rel_path.split("/", 1)[1]  # 'data/HCT116_Batch1.parquet' -> 'HCT116_Batch1.parquet'
        local_path = BATCH_DIR / filename
        t0 = time.time()

        if not local_path.exists():
            url = f"{HF_BASE}/{rel_path}"
            from download import download_resumable  # scripts/download.py, same dir

            download_resumable(url, local_path)
        dl_elapsed = time.time() - t0

        t1 = time.time()
        n_cells = orion_adapter.process_batch_file(local_path, state, symbol_ref, cell_line_registry)
        proc_elapsed = time.time() - t1

        # R6: never keep more than ~1 batch on disk at a time — except the two
        # fixture files tests/test_adapters.py's orion tests expect to find locally.
        if local_path not in orion_adapter.DEFAULT_BATCH_FILES:
            local_path.unlink()
        done_batches.add(rel_path)
        if len(done_batches) % CHECKPOINT_EVERY == 0:
            t2 = time.time()
            save_checkpoint(state, done_batches, all_batches)
            ckpt_elapsed = time.time() - t2
        else:
            ckpt_elapsed = None

        ckpt_note = f", checkpoint {ckpt_elapsed:.1f}s" if ckpt_elapsed is not None else ""
        _log(
            f"[{len(done_batches)}/{len(all_batches)}] {filename}: {n_cells} cells "
            f"(download {dl_elapsed:.1f}s, process {proc_elapsed:.1f}s{ckpt_note}) — "
            f"total_cells={state.n_cells_total} pb_groups={len(state.pb_acc.sums)} guide_groups={len(state.guide_acc.sums)}"
        )

    # always checkpoint at the end of a run, even mid-cycle, so a short --limit test doesn't lose progress
    save_checkpoint(state, done_batches, all_batches)

    if len(done_batches) == len(all_batches):
        _log("all batches processed — writing final tables to data/processed/orion/")
        out = orion_adapter.finalize_output(state, all_batches)
        out_dir = REPO_ROOT / "data" / "processed" / "orion"
        out_dir.mkdir(parents=True, exist_ok=True)
        out.pseudobulk.to_parquet(out_dir / "pseudobulk.parquet", index=False)
        out.guide_level.to_parquet(out_dir / "guide_level.parquet", index=False)
        out.noise_model.to_parquet(out_dir / "noise_model.parquet", index=False)
        _log(
            f"done: n_cells_total={out.n_cells_total} pseudobulk_rows={len(out.pseudobulk)} "
            f"guide_level_rows={len(out.guide_level)} noise_model_rows={len(out.noise_model)} "
            f"n_target_mismatch={out.n_target_mismatch} n_unresolved_symbols={len(out.target_symbols_unresolved)} "
            f"n_unrecognized_cell_lines={len(out.cell_lines_unrecognized)}"
        )
    else:
        _log(f"stopped early ({len(done_batches)}/{len(all_batches)} done) — rerun to continue")


if __name__ == "__main__":
    sys.exit(main())
