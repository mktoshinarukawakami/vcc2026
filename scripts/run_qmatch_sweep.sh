#!/usr/bin/env bash
# quantile-matching (approach 3, 2026-09-03) standalone test -- isolated from
# clip per the user's own single-variable discipline. Layered on the current
# best construction (shrink=0.6+zramp, cheapest zsel, no rank1, NO clip).
set -u
cd "$(dirname "$0")/.."
LINE="$1"
SEEDS="11,22,33"
export PDS_TOPLINE_SOURCE3=1 PDS_TOPLINE_WEIGHTS=equal PDS_TOPLINE_SHRINK=0.6 PDS_TOPLINE_ZRAMP=1 OMP_NUM_THREADS=12

PDS_TOPLINE_QMATCH=1 \
  uv run --no-sync python scripts/renderer_pds_topline.py "$LINE" "$SEEDS" "qmA_standalone:vote:4:20:0:none"
echo "=== $LINE DONE ==="
