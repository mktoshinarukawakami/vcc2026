#!/usr/bin/env bash
# resample_mix frac=0.40 confirmation run (2026-09-01, user directive: find
# the plateau between 20% and 40% before spending a real-LB slot on 40%).
set -u
cd "$(dirname "$0")/.."
LINE="$1"
SEEDS="11,22,33"
export PDS_TOPLINE_SOURCE3=1 PDS_TOPLINE_WEIGHTS=equal PDS_TOPLINE_SHRINK=0.6 PDS_TOPLINE_ZRAMP=1 OMP_NUM_THREADS=12
PDS_TOPLINE_RESAMPLE_FRAC=0.40 \
  uv run --no-sync python scripts/renderer_pds_topline.py "$LINE" "$SEEDS" "rs_f0.40:vote:4:20:0:none"
echo "=== $LINE DONE ==="
