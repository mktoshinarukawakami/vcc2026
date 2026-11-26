#!/bin/bash
# Run the VIP bridge export (scripts/vip_rds_bridge_export.R) in its own systemd user scope, then finalize
# (checks + atomic rename tmp -> final) with scripts/vip_bridge_validate.py.
#
#   scripts/vip_bridge_stage.sh synthetic <case> <MemoryMax> [tag]   synthetic test object data/interim/vip_bridge_synthetic/<case>
#   scripts/vip_bridge_stage.sh real                           the real genome_wide_filtered.rds, MemoryMax=22G, ONE run only
#   scripts/vip_bridge_stage.sh real2                          exception retry (run 2), allowed ONCE by
#                                                              experiments/vip_k562_family_bulk/bridge_exception_approval_20261014.yaml
#
# real2 gates (in addition to the real gates): run 1 guard present and run 1 recorded as FAIL for that run ID;
# no run 2 guard; approval unconsumed with permitted_real_runs = 1, previous_run_id = run 1 ID, and exporter /
# launcher / input SHA-256 equal to the files on disk; synthetic test and stress test PASS for this exact
# exporter SHA-256; R / Matrix / SeuratObject identical to run 1. The approval is consumed (atomic replace)
# and the run 2 guard written immediately before launch, so the approval can never start a second run.
#
# Real-run gates (abort before anything is read): synthetic test PASS recorded; never run before (guard file);
# Rscript + Matrix + SeuratObject load; input size / MD5 / SHA-256 match; final directory absent; >= 60 GB free;
# no heavy process (RSS > 2 GiB, R, D-builder, render, prep, cell-eval); systemd user manager running.
# Scope: MemoryMax=<cap>, MemorySwapMax=0, OOMPolicy=continue. Inside the scope the "__inner" mode runs
# /usr/bin/time -v and a 1 s sampler (memory.current, anon, file, largest process RSS) -> <log>.timeseries.csv.
# After a real PASS the post-export audit runs in a separate scope (MemoryMax=8G, MemorySwapMax=0); it reads
# only the exported files (numpy memmap), never the RDS.
set -u
REPO=/home/user/vcc_exp
EXP=$REPO/experiments/vip_k562_family_bulk
PY=/home/user/vcc/.venv/bin/python
SELF=$REPO/scripts/vip_bridge_stage.sh

if [ "$1" = "__inner" ]; then
  shift; ts=$1; shift
  cg=/sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup)
  # effective scope settings, checked BEFORE the command starts when VIP_EXPECT_* are given (real2, stress)
  echo "SCOPE_SETTINGS memory.high=$(cat $cg/memory.high) memory.max=$(cat $cg/memory.max) memory.swap.max=$(cat $cg/memory.swap.max)"
  if [ -n "${VIP_EXPECT_MEMORY_HIGH:-}" ]; then
    if [ "$(cat $cg/memory.high)" != "$VIP_EXPECT_MEMORY_HIGH" ] || [ "$(cat $cg/memory.max)" != "$VIP_EXPECT_MEMORY_MAX" ] \
       || [ "$(cat $cg/memory.swap.max)" != "$VIP_EXPECT_SWAP_MAX" ]; then
      echo "SCOPE_SETTINGS_MISMATCH expected memory.high=$VIP_EXPECT_MEMORY_HIGH memory.max=$VIP_EXPECT_MEMORY_MAX memory.swap.max=$VIP_EXPECT_SWAP_MAX"
      echo "EXIT=4"; exit 4
    fi
    echo "SCOPE_SETTINGS_VERIFIED"
  fi
  smp=$(mktemp)
  ( echo "epoch,memory_current,anon,file,max_proc_rss_kb,file_dirty,file_writeback,kernel" > $ts
    cmax=0; amax=0; fmax=0; rmax=0; pa=0; pf=0; pd=0; pw=0; pk=0
    while :; do
      c=$(cat $cg/memory.current)
      read a f d w k < <(awk '$1=="anon"{a=$2} $1=="file"{f=$2} $1=="file_dirty"{d=$2} $1=="file_writeback"{w=$2} $1=="kernel"{k=$2} END{print a+0, f+0, d+0, w+0, k+0}' $cg/memory.stat)
      r=$(for p in $(cat $cg/cgroup.procs); do awk '/^VmRSS:/{print $2}' /proc/$p/status 2>/dev/null; done | sort -n | tail -1)
      r=${r:-0}
      echo "$(date +%s),$c,$a,$f,$r,$d,$w,$k" >> $ts
      if [ "$c" -gt "$cmax" ]; then cmax=$c; pa=$a; pf=$f; pd=$d; pw=$w; pk=$k; fi
      [ "$a" -gt "$amax" ] && amax=$a; [ "$f" -gt "$fmax" ] && fmax=$f; [ "$r" -gt "$rmax" ] && rmax=$r
      echo "$cmax $amax $fmax $rmax $pa $pf $pd $pw $pk" > $smp; sleep 1
    done ) &
  spid=$!
  /usr/bin/time -v "$@"; ec=$?
  kill $spid 2>/dev/null; wait $spid 2>/dev/null
  read cmax amax fmax rmax pa pf pd pw pk < $smp
  echo "CGROUP=$cg"
  echo "memory.max=$(cat $cg/memory.max) memory.swap.max=$(cat $cg/memory.swap.max) memory.high=$(cat $cg/memory.high)"
  echo "memory.peak=$(cat $cg/memory.peak) memory.swap.peak=$(cat $cg/memory.swap.peak) memory.current=$(cat $cg/memory.current)"
  echo "sampled_1s_peak current=$cmax anon=$amax file=$fmax max_proc_rss_kb=$rmax"
  echo "sampled_at_current_peak anon_at=$pa file_at=$pf file_dirty_at=$pd file_writeback_at=$pw kernel_at=$pk"
  echo "memory.events: $(tr '\n' ' ' < $cg/memory.events)"
  rm -f $smp
  echo "EXIT=$ec"
  exit $ec
fi

MODE=$1
TS=$(date +%Y%m%d-%H%M%S)
mkdir -p $EXP/run_logs
case $MODE in
  synthetic)
    CASE=$2; CAP=$3
    BASE=$REPO/data/interim/vip_bridge_synthetic/$CASE
    RDS=$BASE/object.rds
    TMP=$BASE/bridge.tmp.$$
    FINAL=$BASE/bridge_cap$CAP${4:+_$4}
    PRE=$EXP/run_logs/bridge_synthetic_${CASE}_cap${CAP}${4:+_$4}_${TS}_precheck.txt
    LOG=$EXP/run_logs/bridge_synthetic_${CASE}_cap${CAP}${4:+_$4}_${TS}_wrapper.log
    rm -rf "$FINAL"
    MEMHIGH=${VIP_MEMORY_HIGH:-}   # only the large-heap stress test sets this (with VIP_EXPECT_* for the in-scope check)
    echo "synthetic case $CASE cap $CAP memory_high ${MEMHIGH:-none} started $(date -Is)" > $PRE ;;
  real)
    CAP=22G; MEMHIGH=""
    unset VIP_BRIDGE_CHUNK   # the real run always uses the default 2e7-entry chunks
    RDS=$REPO/data/raw/vip_k562/genome_wide_filtered.rds
    TMP=$REPO/data/interim/vip_k562_filtered_bridge.tmp.$$
    FINAL=$REPO/data/interim/vip_k562_filtered_bridge
    GUARD=$EXP/run_logs/bridge_real_ATTEMPTED
    PRE=$EXP/run_logs/bridge_real_${TS}_precheck.txt
    LOG=$EXP/run_logs/bridge_real_${TS}_wrapper.log
    abort() { echo "ABORT: $1" | tee -a $PRE; exit 3; }
    echo "real bridge run started $(date -Is)" > $PRE
    [ -e $GUARD ] && abort "a real bridge run was already attempted ($(cat $GUARD)); one real run only"
    $PY -c "import json,sys; d=json.load(open('$EXP/vip_bridge_synthetic_test.json')); sys.exit(0 if d.get('verdict')=='PASS' else 1)" \
      || abort "synthetic test not PASS"
    echo "synthetic test: PASS (vip_bridge_synthetic_test.json)" >> $PRE
    Rscript --vanilla -e '.libPaths(c("/home/user/vcc_exp/.r-lib", .libPaths())); cat("R.version.string:", R.version.string, "\n"); cat("Matrix:", as.character(packageVersion("Matrix")), "\n"); cat("SeuratObject:", as.character(packageVersion("SeuratObject")), "\n"); cat(".libPaths():", .libPaths(), sep = "\n  ")' >> $PRE 2>&1 || abort "R package check failed"
    echo >> $PRE
    size=$(stat -c %s "$RDS"); md5=$(md5sum "$RDS" | cut -d' ' -f1); sha=$(sha256sum "$RDS" | cut -d' ' -f1)
    echo "input size=$size md5=$md5 sha256=$sha" >> $PRE
    [ "$size" = 3611371127 ] && [ "$md5" = ac52c41233fc7a5a5c3810e0a075007f ] \
      && [ "$sha" = 8012b3ac300034bb0ce6b22dfd258b1cc9581699bf93bfe7b0c52a8c4dbd9fe1 ] || abort "input hash/size mismatch"
    echo "hash check: MATCH (size, MD5, SHA-256)" >> $PRE
    [ -e "$FINAL" ] && abort "final directory already exists: $FINAL"
    free_gb=$(df -BG --output=avail $REPO/data/interim/ | tail -1 | tr -dc 0-9)
    echo "free disk on data/interim: ${free_gb} GB" >> $PRE
    [ "$free_gb" -ge 60 ] || abort "less than 60 GB free"
    heavy=$(ps -eo pid=,rss=,args= | awk -v me=$$ '$1 != me && ($2 > 2097152 || $0 ~ /(Rscript|exec\/R |build_vcc_submission|render_contexts|run_pipeline|vcc prep|cell_eval|cell-eval)/)' | grep -v -E "vip_bridge_stage\.sh|awk -v me")
    if [ -n "$heavy" ]; then echo "$heavy" >> $PRE; abort "heavy process running"; fi
    echo "heavy-process check: none" >> $PRE
    st=$(systemctl --user is-system-running 2>&1); echo "systemctl --user is-system-running: $st" >> $PRE
    [ "$st" = "running" ] || abort "systemd user manager not running"
    free -h >> $PRE
    echo "$TS pid $$ tmp $TMP" > $GUARD ;;
  real2)
    CAP=22G; MEMHIGH=21G
    export VIP_EXPECT_MEMORY_HIGH=$((21 * 1024 * 1024 * 1024)) VIP_EXPECT_MEMORY_MAX=$((22 * 1024 * 1024 * 1024)) VIP_EXPECT_SWAP_MAX=0
    unset VIP_MEMORY_HIGH
    unset VIP_BRIDGE_CHUNK   # the real run always uses the default 2e7-entry chunks
    RDS=$REPO/data/raw/vip_k562/genome_wide_filtered.rds
    TMP=$REPO/data/interim/vip_k562_filtered_bridge.tmp.$$
    FINAL=$REPO/data/interim/vip_k562_filtered_bridge
    GUARD1=$EXP/run_logs/bridge_real_ATTEMPTED
    GUARD2=$EXP/run_logs/bridge_real_run2_ATTEMPTED
    APPROVAL=$EXP/bridge_exception_approval_20261014.yaml
    RUNID=run2-$TS
    PRE=$EXP/run_logs/bridge_real_run2_${TS}_precheck.txt
    LOG=$EXP/run_logs/bridge_real_run2_${TS}_wrapper.log
    abort() { echo "ABORT: $1" | tee -a $PRE; exit 3; }
    echo "real bridge run 2 (exception retry) started $(date -Is) run_id $RUNID" > $PRE
    [ -e $GUARD2 ] && abort "run 2 already attempted ($(cat $GUARD2)); a third local attempt is forbidden"
    [ -e $GUARD1 ] || abort "run 1 guard missing"
    RUN1=$(cut -d' ' -f1 $GUARD1)
    echo "run 1 guard: $(cat $GUARD1)" >> $PRE
    $PY -c "import json,sys; d=json.load(open('$EXP/vip_bridge_export_report.json')); sys.exit(0 if d.get('verdict')=='FAIL' and '$RUN1' in d.get('unit','') else 1)" \
      || abort "run 1 is not recorded as FAIL for run ID $RUN1"
    echo "run 1 recorded as FAIL (vip_bridge_export_report.json, run $RUN1)" >> $PRE
    EXP_SHA=$(sha256sum $REPO/scripts/vip_rds_bridge_export.R | cut -d' ' -f1)
    LAU_SHA=$(sha256sum $SELF | cut -d' ' -f1)
    for t in vip_bridge_synthetic_test vip_bridge_gc_stress; do
      $PY -c "import json,sys; d=json.load(open('$EXP/$t.json')); sys.exit(0 if d.get('verdict')=='PASS' and d['code_sha256']['vip_rds_bridge_export.R']=='$EXP_SHA' else 1)" \
        || abort "$t not PASS for exporter $EXP_SHA"
      echo "$t: PASS for exporter $EXP_SHA" >> $PRE
    done
    Rscript --vanilla -e '.libPaths(c("/home/user/vcc_exp/.r-lib", .libPaths())); cat("R.version.string:", R.version.string, "\n"); cat("Matrix:", as.character(packageVersion("Matrix")), "\n"); cat("SeuratObject:", as.character(packageVersion("SeuratObject")), "\n"); cat(".libPaths():", .libPaths(), sep = "\n  ")' >> $PRE 2>&1 || abort "R package check failed"
    grep -q "R.version.string: R version 4.5.2 (2025-10-31)" $PRE && grep -q "^Matrix: 1.7.6" $PRE && grep -q "^SeuratObject: 5.4.0" $PRE \
      || abort "R / Matrix / SeuratObject differ from run 1"
    echo >> $PRE
    size=$(stat -c %s "$RDS"); md5=$(md5sum "$RDS" | cut -d' ' -f1); sha=$(sha256sum "$RDS" | cut -d' ' -f1)
    echo "input size=$size md5=$md5 sha256=$sha" >> $PRE
    [ "$size" = 3611371127 ] && [ "$md5" = ac52c41233fc7a5a5c3810e0a075007f ] \
      && [ "$sha" = 8012b3ac300034bb0ce6b22dfd258b1cc9581699bf93bfe7b0c52a8c4dbd9fe1 ] || abort "input hash/size mismatch"
    $PY - "$APPROVAL" "$RUN1" "$sha" "$EXP_SHA" "$LAU_SHA" >> $PRE 2>&1 <<'APPEOF' || abort "exception approval check failed"
import sys, yaml
ap, run1, sha_in, sha_exp, sha_lau = sys.argv[1:]
a = yaml.safe_load(open(ap))
checks = dict(previous_run_id=a.get("previous_run_id") == run1, permitted_real_runs=a.get("permitted_real_runs") == 1,
              not_consumed=a.get("consumed") is False, input_sha256=a.get("expected_input_rds_sha256") == sha_in,
              exporter_sha256=a.get("fixed_exporter_sha256") == sha_exp, launcher_sha256=a.get("fixed_launcher_sha256") == sha_lau,
              memory_max=str(a.get("memory_max")) == "22G", memory_high=str(a.get("memory_high")) == "21G",
              swap_max=a.get("memory_swap_max") == 0)
print("approval checks:", checks)
sys.exit(0 if all(checks.values()) else 1)
APPEOF
    [ -e "$FINAL" ] && abort "final directory already exists: $FINAL"
    free_gb=$(df -BG --output=avail $REPO/data/interim/ | tail -1 | tr -dc 0-9)
    echo "free disk on data/interim: ${free_gb} GB" >> $PRE
    [ "$free_gb" -ge 60 ] || abort "less than 60 GB free"
    heavy=$(ps -eo pid=,rss=,args= | awk -v me=$$ '$1 != me && ($2 > 2097152 || $0 ~ /(Rscript|exec\/R |build_vcc_submission|render_contexts|run_pipeline|vcc prep|cell_eval|cell-eval)/)' | grep -v -E "vip_bridge_stage\.sh|awk -v me")
    if [ -n "$heavy" ]; then echo "$heavy" >> $PRE; abort "heavy process running"; fi
    echo "heavy-process check: none" >> $PRE
    st=$(systemctl --user is-system-running 2>&1); echo "systemctl --user is-system-running: $st" >> $PRE
    [ "$st" = "running" ] || abort "systemd user manager not running"
    free -h >> $PRE
    # probe the scope properties in a throw-away scope BEFORE consuming the approval (no RDS read)
    probe=$(systemd-run --user --scope --quiet --unit=vip-bridge-real2-probe-$TS -p MemoryHigh=$MEMHIGH -p MemoryMax=$CAP \
            -p MemorySwapMax=0 -p OOMPolicy=continue -- bash -c 'cg=/sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup); echo $(cat $cg/memory.high) $(cat $cg/memory.max) $(cat $cg/memory.swap.max)')
    echo "settings probe (memory.high memory.max memory.swap.max): $probe" >> $PRE
    [ "$probe" = "$VIP_EXPECT_MEMORY_HIGH $VIP_EXPECT_MEMORY_MAX $VIP_EXPECT_SWAP_MAX" ] || abort "scope settings probe mismatch"
    # consume the approval (atomic replace) and write the run 2 guard immediately before launch
    $PY - "$APPROVAL" "$RUNID" "$TMP" >> $PRE 2>&1 <<'CONEOF' || abort "could not consume approval"
import os, sys, datetime
ap, run_id, tmp = sys.argv[1:]
txt = open(ap).read()
assert "\nconsumed: false\n" in txt, "approval not in the unconsumed state"
now = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
txt = txt.replace("\nconsumed: false\n", f"\nconsumed: true\nconsumed_at: '{now}'\nconsumed_by_run_id: {run_id}\nconsumed_tmp_dir: {tmp}\n")
with open(ap + ".tmp", "w") as f:
    f.write(txt)
os.replace(ap + ".tmp", ap)
print("approval consumed:", now, run_id)
CONEOF
    echo "$TS pid $$ tmp $TMP run_id $RUNID" > $GUARD2
    echo "approval consumed; run 2 guard written: $GUARD2" >> $PRE ;;
  *) echo "usage: $0 synthetic <case> <cap> [tag] | real | real2"; exit 2 ;;
esac

UNIT=vip-bridge-$MODE-${CASE:-filtered}-$TS
echo "scope: unit=$UNIT MemoryHigh=${MEMHIGH:-unset} MemoryMax=$CAP MemorySwapMax=0 OOMPolicy=continue tmp=$TMP final=$FINAL" >> $PRE
echo "launch: $(date -Is)" >> $PRE
systemd-run --user --scope --quiet --unit=$UNIT ${MEMHIGH:+-p MemoryHigh=$MEMHIGH} -p MemoryMax=$CAP -p MemorySwapMax=0 -p OOMPolicy=continue \
  -- $SELF __inner $LOG.timeseries.csv Rscript --vanilla $REPO/scripts/vip_rds_bridge_export.R "$RDS" "$TMP" > $LOG 2>&1
echo "scope exit: $? at $(date -Is)" >> $PRE
FMODE=$MODE; RTAG=""
[ "$MODE" = real2 ] && { FMODE=real; RTAG=run2; }
$PY $REPO/scripts/vip_bridge_validate.py finalize --mode $FMODE --tmp "$TMP" --final "$FINAL" --log $LOG --precheck $PRE --run-tag "$RTAG"
fin=$?
if [ "$FMODE" = real ] && [ $fin -eq 0 ]; then
  ALOG=$EXP/run_logs/bridge_audit_${TS}_wrapper.log
  systemd-run --user --scope --quiet --unit=vip-bridge-audit-$TS -p MemoryMax=8G -p MemorySwapMax=0 -p OOMPolicy=continue \
    -- $SELF __inner $ALOG.timeseries.csv $PY $REPO/scripts/vip_bridge_validate.py audit --dir "$FINAL" > $ALOG 2>&1
  echo "audit scope exit: $? (log $ALOG)"
fi
if [ "$MODE" = real2 ]; then
  $PY $REPO/scripts/vip_bridge_validate.py classify-run2 --log $LOG --final "$FINAL" --finalize-exit $fin
fi
exit $fin
