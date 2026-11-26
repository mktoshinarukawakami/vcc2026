#!/usr/bin/env bash
# |lfc| bound-clip sweep (2026-09-02, user priority-1 NMAE lever). Layered on
# the CURRENT PRODUCTION baseline (shrink=0.6+zramp, cheapest zsel, no rank1,
# no resample/anti-share) for a clean isolated read -- matches the "raw 1.207"
# reference point. clip_val = clip_mult * NTC-guide |lfc| p99 bound.
set -u
cd "$(dirname "$0")/.."
LINE="$1"
SEEDS="11,22,33"
export PDS_TOPLINE_SOURCE3=1 PDS_TOPLINE_WEIGHTS=equal PDS_TOPLINE_SHRINK=0.6 PDS_TOPLINE_ZRAMP=1 OMP_NUM_THREADS=12

run() {  # $1=clip_mult  $2=cfgname
  PDS_TOPLINE_LFC_CLIP_MULT="$1" \
    uv run --no-sync python scripts/renderer_pds_topline.py "$LINE" "$SEEDS" "$2:vote:4:20:0:none"
}

echo "=== $LINE  clip_mult=1.00 ==="
run 1.00 clipA_100
echo "=== $LINE  clip_mult=0.95 ==="
run 0.95 clipB_095
echo "=== $LINE DONE ==="
