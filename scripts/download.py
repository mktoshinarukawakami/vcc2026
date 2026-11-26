#!/usr/bin/env python3
"""R5: resumable, checksum-verified downloads driven by configs/datasets.yaml.

Never re-fetches a file that already exists and matches its recorded
checksum. Writes to a `.part` file and renames on success, so an interrupted
download is safely resumable (HTTP Range) rather than corrupt.

Usage:
    uv run python scripts/download.py <dataset_id> <source_index> <relative_path> <url> [--sha256 <hex>]

This is a thin, dataset-agnostic primitive — dataset-specific "which files do
I need" logic (e.g. orion's per-batch parquet selection) lives in each
adapter, not here.
"""

from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

import requests

REPO_ROOT = Path(__file__).resolve().parents[1]
CHUNK_SIZE = 1024 * 1024  # 1 MiB


def _hash_of(path: Path, algo: str) -> str:
    h = hashlib.new(algo)
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(CHUNK_SIZE), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_of(path: Path) -> str:
    return _hash_of(path, "sha256")


def download_resumable(
    url: str, dest: Path, expected_sha256: str | None = None, expected_md5: str | None = None
) -> Path:
    """`expected_md5` supports Zenodo, whose API only exposes md5 checksums
    (not sha256) — CLAUDE.md R5 still requires checksum verification, it
    doesn't mandate a specific algorithm."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    algo, expected = ("sha256", expected_sha256) if expected_sha256 is not None else ("md5", expected_md5)

    if dest.exists():
        if expected is None:
            print(f"exists, no checksum to verify against — skipping: {dest}")
            return dest
        actual = _hash_of(dest, algo)
        if actual == expected:
            print(f"exists, checksum verified — skipping: {dest}")
            return dest
        print(f"exists but checksum MISMATCH (expected {expected}, got {actual}) — re-downloading: {dest}")
        dest.unlink()

    part = dest.with_suffix(dest.suffix + ".part")
    resume_from = part.stat().st_size if part.exists() else 0
    headers = {"Range": f"bytes={resume_from}-"} if resume_from else {}

    with requests.get(url, headers=headers, stream=True, timeout=60) as resp:
        if resume_from and resp.status_code == 200:
            # server ignored the Range request — start over
            resume_from = 0
            part.unlink(missing_ok=True)
        resp.raise_for_status()
        mode = "ab" if resume_from else "wb"
        with part.open(mode) as f:
            for chunk in resp.iter_content(chunk_size=CHUNK_SIZE):
                f.write(chunk)

    if expected is not None:
        actual = _hash_of(part, algo)
        if actual != expected:
            raise ValueError(f"checksum mismatch after download: expected {expected}, got {actual} for {url}")
    part.rename(dest)
    print(f"downloaded: {dest}")
    return dest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset_id")
    parser.add_argument("relative_path", help="destination path under data/raw/<dataset_id>/")
    parser.add_argument("url")
    parser.add_argument("--sha256", default=None)
    parser.add_argument("--md5", default=None)
    args = parser.parse_args()

    dest = REPO_ROOT / "data" / "raw" / args.dataset_id / args.relative_path
    download_resumable(args.url, dest, expected_sha256=args.sha256, expected_md5=args.md5)


if __name__ == "__main__":
    sys.exit(main())
