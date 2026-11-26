#!/bin/bash
# usage: run_worker.sh NAME FOLD/INNER ...   (each task in its own MemoryMax=6G scope; resumable)
cd /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear
name=$1; shift
for t in "$@"; do
  f=${t%/*}; c=${t#*/}
  echo "[$(date +%T)] start $t" >> work/logs/$name.log
  /usr/bin/time -v systemd-run --user --scope --quiet -p MemoryMax=6G -p MemorySwapMax=2G -- \
    /home/user/vcc/.venv/bin/python a2_sealed.py select-task --fold $f --inner $c --no-verify-sha >> work/logs/${f}__${c}.log 2>&1
  echo "[$(date +%T)] end $t rc=$?" >> work/logs/$name.log
done
echo "[$(date +%T)] WORKER DONE" >> work/logs/$name.log
