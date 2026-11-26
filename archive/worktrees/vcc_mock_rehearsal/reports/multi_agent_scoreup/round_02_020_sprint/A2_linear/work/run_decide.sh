#!/bin/bash
# Coordinator 2026-10-19: sealed decision (alpha on VAL, gates on TEST) for the frozen selection, serial, each in a 6G scope
cd /home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear
for c in best mean_of_other_contexts zero ridge_stack tensor rrr mean; do
  echo "[$(date +%T)] start decide $c" >> work/logs/decide.log
  /usr/bin/time -v systemd-run --user --scope --quiet -p MemoryMax=6G -p MemorySwapMax=2G -- \
    /home/user/vcc/.venv/bin/python a2_sealed.py decide --candidate $c --no-verify-sha >> work/logs/decide_$c.log 2>&1
  echo "[$(date +%T)] end decide $c rc=$?" >> work/logs/decide.log
done
echo "[$(date +%T)] DECIDE DONE" >> work/logs/decide.log
