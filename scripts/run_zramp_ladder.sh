#!/usr/bin/env bash
# z-ramp inflation ladder (2026-08-31 user spec). 4 configs x 3 seeds x 2 lines.
#   1  shrink 0.6            (current real-LB best, no zramp)
#   2  shrink 0.6 + zramp
#   3  shrink 0.4 + zramp    <- primary
#   4  shrink 0.2 + zramp    <- primary
# All: 3-source equal-weight vote, donor-SVD-4, ctrl-cov-20, analytic render.
set -u
cd "$(dirname "$0")/.."
LINE="$1"
SEEDS="11,22,33"
export PDS_TOPLINE_SOURCE3=1 PDS_TOPLINE_WEIGHTS=equal OMP_NUM_THREADS=12

run() {  # $1=shrink  $2=zramp(0/1)  $3=cfgname
  PDS_TOPLINE_SHRINK="$1" PDS_TOPLINE_ZRAMP="$2" \
    uv run --no-sync python scripts/renderer_pds_topline.py "$LINE" "$SEEDS" "$3:vote:4:20:0:none"
}

echo "=== $LINE  config 1: shrink 0.6 (no zramp) ==="
run 0.6 0 zr1_s06
echo "=== $LINE  config 2: shrink 0.6 + zramp ==="
run 0.6 1 zr2_s06z
echo "=== $LINE  config 3: shrink 0.4 + zramp ==="
run 0.4 1 zr3_s04z
echo "=== $LINE  config 4: shrink 0.2 + zramp ==="
run 0.2 1 zr4_s02z
echo "=== $LINE DONE ==="
