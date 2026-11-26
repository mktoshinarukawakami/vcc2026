#!/usr/bin/env bash
# Cross-line leak check (2026-09-04): the within-line bound_anchor test used
# each line's OWN real |lfc| shape to predict itself -- optimistic, since
# production has no ground truth for A/B/C to build a shape from. This uses
# the OTHER line's shape (the honest analogue of "generic real perturb-seq
# template, not the target's own distribution").
set -u
cd "$(dirname "$0")/.."
LINE="$1"
SHAPE_LINE="$2"
SEEDS="11,22,33"
export PDS_TOPLINE_SOURCE3=1 PDS_TOPLINE_WEIGHTS=equal PDS_TOPLINE_SHRINK=0.6 PDS_TOPLINE_ZRAMP=1 OMP_NUM_THREADS=12

echo "=== $LINE (shape from $SHAPE_LINE)  (2) bound_anchor mult=1.00 ==="
PDS_TOPLINE_LFC_CLIP_MULT=0 PDS_TOPLINE_QMATCH=1 PDS_TOPLINE_QMATCH_MODE=bound_anchor \
  PDS_TOPLINE_QMATCH_BOUND_MULT=1.00 PDS_TOPLINE_QMATCH_SHAPE_LINE="$SHAPE_LINE" \
  uv run --no-sync python scripts/renderer_pds_topline.py "$LINE" "$SEEDS" "xlB_qmba100:vote:4:20:0:none"

echo "=== $LINE (shape from $SHAPE_LINE)  (3) bound_anchor mult=0.85 ==="
PDS_TOPLINE_LFC_CLIP_MULT=0 PDS_TOPLINE_QMATCH=1 PDS_TOPLINE_QMATCH_MODE=bound_anchor \
  PDS_TOPLINE_QMATCH_BOUND_MULT=0.85 PDS_TOPLINE_QMATCH_SHAPE_LINE="$SHAPE_LINE" \
  uv run --no-sync python scripts/renderer_pds_topline.py "$LINE" "$SEEDS" "xlC_qmba085:vote:4:20:0:none"

echo "=== $LINE DONE ==="
