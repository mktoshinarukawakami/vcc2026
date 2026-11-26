"""Phase 4 parallel item (d): fetch vcc2025's test/validation GCS partitions
(train was already fetched in Phase 3.5 A). Same unauthenticated public
bucket, same URL shape — no adapter changes needed, just the download
(GCS doesn't expose a single-file md5 for these — multipart upload — so,
like train, downloaded without checksum verification; resumability via
download_resumable's Range-request .part handling still applies per R5).
"""

from __future__ import annotations

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
from download import download_resumable  # noqa: E402

BASE = "https://storage.googleapis.com/storage/v1/b/arc-institute-virtual-cell-atlas/o"
DEST_DIR = REPO_ROOT / "data" / "raw" / "vcc2025_real"

FILES = [
    ("test", "adata_Test.h5ad"),
    ("test", "pert_counts_Test.csv"),
    ("validation", "adata_Validation.h5ad"),
    ("validation", "pert_counts_Validation.csv"),
]


def gcs_media_url(partition: str, filename: str) -> str:
    key = f"virtual-cell-challenge/2025/{partition}/{filename}"
    return f"{BASE}/{key.replace('/', '%2F')}?alt=media"


def main() -> None:
    for partition, filename in FILES:
        dest = DEST_DIR / partition / filename
        url = gcs_media_url(partition, filename)
        print(f"[{partition}/{filename}] downloading from {url}")
        download_resumable(url, dest)
        print(f"[{partition}/{filename}] done: {dest} ({dest.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
