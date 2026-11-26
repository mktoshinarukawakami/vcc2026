#!/usr/bin/env bash
# clip_mult extension sweep (2026-09-03, user directive): find whether 1.0
# is the peak or whether we've passed it. Also clip1.0+G (zsel headline +
# rank1) to re-verify G's FID/JAC gain composes with clip's FID/REACH cost --
# clip1.0-alone baseline already measured (clipA_100), not rerun.
set -u
cd "$(dirname "$0")/.."
LINE="$1"
SEEDS="11,22,33"
export PDS_TOPLINE_SOURCE3=1 PDS_TOPLINE_WEIGHTS=equal PDS_TOPLINE_SHRINK=0.6 PDS_TOPLINE_ZRAMP=1 OMP_NUM_THREADS=12

run() {  # $1=cfgname  $2=clip_mult  $3=zsel_mode  $4=rank1(0/1)
  PDS_TOPLINE_LFC_CLIP_MULT="$2" PDS_TOPLINE_ZSEL_MODE="$3" PDS_TOPLINE_ZSEL_LFC_EXP=0.30 \
    PDS_TOPLINE_ZSEL_CALL_FRAC=0.557 PDS_TOPLINE_RANK1_REMOVE="$4" \
    uv run --no-sync python scripts/renderer_pds_topline.py "$LINE" "$SEEDS" "$1:vote:4:20:0:none"
}

echo "=== $LINE  clip_mult=0.85 ==="
run clip2A_085 0.85 cheapest 0
echo "=== $LINE  clip_mult=0.70 ==="
run clip2B_070 0.70 cheapest 0
echo "=== $LINE  clip1.0 + G (zsel headline + rank1) ==="
run clip2C_1_G 1.00 score 1
echo "=== $LINE DONE ==="
