#!/usr/bin/env bash
# resample_mix fraction sweep (2026-09-01, user directive). Layered on the
# current real self-best config: shrink=0.6 + zramp, 3-source equal-weight
# vote, donor-SVD-4, ctrl-cov-20, analytic render. frac=0 is the baseline
# (used for the bit-identical PDS/MSE check) plus 5%/10%/20%, 3 seeds x this LINE.
set -u
cd "$(dirname "$0")/.."
LINE="$1"
SEEDS="11,22,33"
export PDS_TOPLINE_SOURCE3=1 PDS_TOPLINE_WEIGHTS=equal PDS_TOPLINE_SHRINK=0.6 PDS_TOPLINE_ZRAMP=1 OMP_NUM_THREADS=12

run() {  # $1=frac  $2=cfgname
  PDS_TOPLINE_RESAMPLE_FRAC="$1" \
    uv run --no-sync python scripts/renderer_pds_topline.py "$LINE" "$SEEDS" "$2:vote:4:20:0:none"
}

for frac in 0 0.05 0.10 0.20; do
  tag="rs_f${frac}"
  echo "=== $LINE  resample_frac=$frac ==="
  run "$frac" "$tag"
done
echo "=== $LINE DONE ==="
