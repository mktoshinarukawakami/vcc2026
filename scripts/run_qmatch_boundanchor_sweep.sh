#!/usr/bin/env bash
# bound-anchored qmatch (2026-09-04, user's proposal after qmatch-standalone
# real-LB regression, Overall 0.06643 < 0.08 self-best 0.07949): qmatch's
# failure mode was clean per-metric -- FID/REACH/JAC all improved (+0.052/
# +0.012/+0.012 = +0.076) but NMAE collapsed (-0.129) and PDS dropped
# (-0.025), net regression. Diagnosis: the *reshaping* is right, the
# *mapping target* was wrong (Orion's own delta distribution, a same-
# pipeline proxy, not a context-specific real-data quantity). clip worked
# because its scale comes directly from the NTC-guide bound -- computed
# from THIS context's own control data.
#
# Fix under test: keep the real |lfc| distribution's SHAPE (harness: this
# line's own de.parquet -- an actual measured distribution) but rescale so
# its p99 lands at mult*bound instead of at Orion's own p99. This is
# qmatch's reshaping + clip's context-specific real-data scale anchor.
#
#   (1) clip 1.0            -- current best, re-measured here for a clean
#                               side-by-side (same run, same seeds)
#   (2) bound_anchor mult=1.00 (p99 = bound)
#   (3) bound_anchor mult=0.85 (p99 = 0.85 x bound)
#
# Success criterion (user's): NMAE and PDS stay near clip's level while
# FID/REACH/JAC approach qmatch's gains.
set -u
cd "$(dirname "$0")/.."
LINE="$1"
SEEDS="11,22,33"
export PDS_TOPLINE_SOURCE3=1 PDS_TOPLINE_WEIGHTS=equal PDS_TOPLINE_SHRINK=0.6 PDS_TOPLINE_ZRAMP=1 OMP_NUM_THREADS=12

echo "=== $LINE  (1) clip_mult=1.0 (current best, re-measured) ==="
PDS_TOPLINE_LFC_CLIP_MULT=1.0 PDS_TOPLINE_QMATCH=0 \
  uv run --no-sync python scripts/renderer_pds_topline.py "$LINE" "$SEEDS" "baA_clip1:vote:4:20:0:none"

echo "=== $LINE  (2) bound_anchor qmatch, mult=1.00 (p99=bound) ==="
PDS_TOPLINE_LFC_CLIP_MULT=0 PDS_TOPLINE_QMATCH=1 PDS_TOPLINE_QMATCH_MODE=bound_anchor \
  PDS_TOPLINE_QMATCH_BOUND_MULT=1.00 \
  uv run --no-sync python scripts/renderer_pds_topline.py "$LINE" "$SEEDS" "baB_qmba100:vote:4:20:0:none"

echo "=== $LINE  (3) bound_anchor qmatch, mult=0.85 (p99=0.85*bound) ==="
PDS_TOPLINE_LFC_CLIP_MULT=0 PDS_TOPLINE_QMATCH=1 PDS_TOPLINE_QMATCH_MODE=bound_anchor \
  PDS_TOPLINE_QMATCH_BOUND_MULT=0.85 \
  uv run --no-sync python scripts/renderer_pds_topline.py "$LINE" "$SEEDS" "baC_qmba085:vote:4:20:0:none"

echo "=== $LINE DONE ==="
