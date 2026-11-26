#!/usr/bin/env bash
# competitor-memo redesign sweep (2026-09-02): new z-ramp selection
# criterion (score=|lfc|^exp/need, call_frac of DE universe) + rank-1
# gene-space removal. Layered on the current real self-best (shrink=0.6+
# zramp, 3-source equal-weight vote, donor-SVD-4, ctrl-cov-20, analytic
# render; resample_mix and anti_share both OFF -- both already real-LB-
# regressed/harness-rejected this session). Marginal sweeps around the
# memo's defaults (exp=0.30, call_frac=0.557), not a full 3x3 factorial,
# per the literal "exponent defaults to 0.30, swept independently" reading.
set -u
cd "$(dirname "$0")/.."
LINE="$1"
SEEDS="11,22,33"
export PDS_TOPLINE_SOURCE3=1 PDS_TOPLINE_WEIGHTS=equal PDS_TOPLINE_SHRINK=0.6 PDS_TOPLINE_ZRAMP=1 OMP_NUM_THREADS=12

run() {  # $1=tag $2=zsel_mode $3=lfc_exp $4=call_frac $5=rank1(0/1)
  PDS_TOPLINE_ZSEL_MODE="$2" PDS_TOPLINE_ZSEL_LFC_EXP="$3" PDS_TOPLINE_ZSEL_CALL_FRAC="$4" \
    PDS_TOPLINE_RANK1_REMOVE="$5" \
    uv run --no-sync python scripts/renderer_pds_topline.py "$LINE" "$SEEDS" "$1:vote:4:20:0:none"
}

echo "=== $LINE  A: zsel=score exp=0.30 frac=0.557 (headline) ==="
run zsA_e30f557 score 0.30 0.557 0
echo "=== $LINE  B: zsel=score exp=0.15 frac=0.557 ==="
run zsB_e15f557 score 0.15 0.557 0
echo "=== $LINE  C: zsel=score exp=0.50 frac=0.557 ==="
run zsC_e50f557 score 0.50 0.557 0
echo "=== $LINE  D: zsel=score exp=0.30 frac=0.4 ==="
run zsD_e30f40 score 0.30 0.4 0
echo "=== $LINE  E: zsel=score exp=0.30 frac=0.7 ==="
run zsE_e30f70 score 0.30 0.7 0
echo "=== $LINE  F: rank1 alone (zsel=cheapest) ==="
run zsF_rank1only cheapest 0.30 0.557 1
echo "=== $LINE  G: rank1 + zsel=score headline combined ==="
run zsG_rank1_headline score 0.30 0.557 1
echo "=== $LINE DONE ==="
