#!/bin/bash
# Run ONE capped VIP R stage (d1 = load-only, d2 = smoke audit) in its own uniquely named systemd user scope
# (MemoryMax=20G, MemorySwapMax=0, OOMPolicy=continue), then validate + publish atomically via
# scripts/vip_capped_validate.py. Pre-run checks abort the stage (nothing is read) if:
#   - Rscript / Matrix / SeuratObject are unavailable
#   - genome_wide_filtered.rds size / MD5 / SHA-256 differ from the verified values
#   - another heavy process is running (RSS > 2 GiB, or R / D-builder / render / prep / cell-eval)
#   - the systemd user manager is not running
# Usage: scripts/vip_capped_stage.sh d1|d2      (run it detached: nohup ... &)
set -u
STAGE=$1
REPO=/home/user/vcc_exp
EXP=$REPO/experiments/vip_k562_family_bulk
RDS=$REPO/data/raw/vip_k562/genome_wide_filtered.rds
PERTS=$REPO/data/external/vcc_2026_controls/pert_counts.csv
PY=/home/user/vcc/.venv/bin/python
EXP_SIZE=3611371127
EXP_MD5=ac52c41233fc7a5a5c3810e0a075007f
EXP_SHA=8012b3ac300034bb0ce6b22dfd258b1cc9581699bf93bfe7b0c52a8c4dbd9fe1
TS=$(date +%Y%m%d-%H%M%S)
mkdir -p $EXP/run_logs
PRE=$EXP/run_logs/${STAGE}_${TS}_precheck.txt
LOG=$EXP/run_logs/${STAGE}_${TS}_wrapper.log
case $STAGE in
  d1) CMD=(Rscript --vanilla $REPO/scripts/vip_rds_load_only.R "$RDS" "$EXP/vip_filtered_load_only.json") ;;
  d2) CMD=(Rscript --vanilla $REPO/scripts/vip_rds_smoke.R "$RDS" "$PERTS" "$EXP") ;;
  *) echo "usage: $0 d1|d2"; exit 2 ;;
esac
abort() { echo "ABORT: $1" | tee -a $PRE; exit 3; }

{
  echo "stage: $STAGE   started: $(date -Is)"
  echo "--- R"
  command -v Rscript || echo "Rscript: not found"
} > $PRE
command -v Rscript >/dev/null || abort "Rscript not found"
Rscript --vanilla -e '.libPaths(c("/home/user/vcc_exp/.r-lib", .libPaths())); cat("R.version.string:", R.version.string, "\n"); cat("Matrix:", as.character(packageVersion("Matrix")), "\n"); cat("SeuratObject:", as.character(packageVersion("SeuratObject")), "\n"); cat(".libPaths():", .libPaths(), sep = "\n  ")' >> $PRE 2>&1 || abort "R package check failed"
echo >> $PRE
echo "--- input file" >> $PRE
size=$(stat -c %s "$RDS"); md5=$(md5sum "$RDS" | cut -d' ' -f1); sha=$(sha256sum "$RDS" | cut -d' ' -f1)
echo "size=$size md5=$md5 sha256=$sha" >> $PRE
[ "$size" = "$EXP_SIZE" ] && [ "$md5" = "$EXP_MD5" ] && [ "$sha" = "$EXP_SHA" ] || abort "input hash/size mismatch"
echo "hash check: MATCH (size, MD5, SHA-256)" >> $PRE
echo "--- heavy-process check" >> $PRE
heavy=$(ps -eo pid=,rss=,args= | awk -v me=$$ '$1 != me && ($2 > 2097152 || $0 ~ /(Rscript|exec\/R |build_vcc_submission|render_contexts|run_pipeline|vcc prep|cell_eval|cell-eval)/)' | grep -v -E "vip_capped_stage\.sh|awk -v me")
if [ -n "$heavy" ]; then echo "$heavy" >> $PRE; abort "heavy process running"; fi
echo "none (no process with RSS > 2 GiB; no R / builder / render / prep / cell-eval process)" >> $PRE
echo "--- systemd user manager" >> $PRE
st=$(systemctl --user is-system-running 2>&1); echo "systemctl --user is-system-running: $st" >> $PRE
[ "$st" = "running" ] || abort "systemd user manager not running"
free -h >> $PRE
UNIT=vip-${STAGE}-${TS}
echo "--- scope: unit=$UNIT MemoryMax=20G MemorySwapMax=0 OOMPolicy=continue" >> $PRE
rm -f $EXP/*.tmp
echo "launch: $(date -Is)" >> $PRE

systemd-run --user --scope --quiet --unit=$UNIT -p MemoryMax=20G -p MemorySwapMax=0 -p OOMPolicy=continue \
  -- $REPO/scripts/vip_capped_run.sh "${CMD[@]}" > $LOG 2>&1
echo "scope exit: $? at $(date -Is)" >> $PRE
$PY $REPO/scripts/vip_capped_validate.py --stage $STAGE --log $LOG --precheck $PRE
