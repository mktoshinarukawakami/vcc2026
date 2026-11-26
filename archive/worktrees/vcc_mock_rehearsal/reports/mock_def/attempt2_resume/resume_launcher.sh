#!/usr/bin/env bash
# Resume launcher for mock rehearsal attempt 2 (user decision 2026-10-15, option (a)). Untracked run record.
# 1. wait until AC power is online for 60 s straight   2. re-check host power settings, HEAD, tracked tree, state
# 3. re-run the read-only identity + CPM D audit       4. start the driver for step H1 only (log: driver_resume1.log)
# 5. guard: if a dmat_cpm build scope appears or the pairs invocation grows past 3 GiB (recomputation), stop the
#    resume's own scopes at once (systemctl --user stop) and record why; caches are never deleted.
set -u
R=/home/user/vcc_mock_rehearsal
D=$R/reports/mock_def/attempt2_resume
PY=/home/user/vcc/.venv/bin/python
PC=/mnt/c/Windows/System32/powercfg.exe
APP=/sys/fs/cgroup/user.slice/user-1000.slice/user@1000.service/app.slice
LOG=$D/resume_launcher.log
log(){ echo "[$(date -Iseconds)] $*" | tee -a "$LOG"; }
fail(){ log "NOT LAUNCHED: $*"; exit 2; }

log "waiting for AC power (AC1/online=1 for 60 s)"
ok=0
while :; do
  if [ "$(cat /sys/class/power_supply/AC1/online)" = "1" ]; then ok=$((ok+5)); else ok=0; fi
  [ $ok -ge 60 ] && break
  sleep 5
done
log "AC online for 60 s; battery $(cat /sys/class/power_supply/BAT1/status) $(cat /sys/class/power_supply/BAT1/capacity)%"

q(){ (cd /mnt/c && timeout 60 $PC /qh SCHEME_CURRENT "$1" "$2" 2>&1 | iconv -f cp932 -t utf-8 | tr -d '\r' | grep -E "現在の AC" | sed -E 's/.*: (0x[0-9a-f]+)/\1/'); }
sb=$(q SUB_SLEEP STANDBYIDLE); hb=$(q SUB_SLEEP HIBERNATEIDLE); lid=$(q SUB_BUTTONS LIDACTION)
log "host power AC: standby=$sb hibernate=$hb lid=$lid"
[ "$sb" = "0x00000000" ] && [ "$hb" = "0x00000000" ] && [ "$lid" = "0x00000000" ] || fail "host sleep settings not disabled on AC"

head=$(git -C $R rev-parse HEAD)
[ "$head" = "2745444872fc8f68910bd55a35364b4f925f84bf" ] || fail "HEAD $head"
[ -z "$(git -C $R status --porcelain --untracked-files=no)" ] || fail "tracked changes present"
label=$(python3 -c "import json;print(json.load(open('$R/reports/mock_def/rehearsal_state.json')).get('state_label'))")
[ "$label" = "H1_CPM_ACCEPTED_YELLOW_READY_FOR_PB" ] || fail "state label $label"
pgrep -f "mock_def_rehearsal[.]py" >/dev/null && fail "a driver is already running"

log "re-running the read-only audit"
mkdir -p $D/prelaunch
$PY $D/attempt2_resume_audit.py $D/prelaunch >> "$LOG" 2>&1 || fail "audit script error"
v=$(python3 -c "import json;print(json.load(open('$D/prelaunch/identity_audit.json'))['verdict'], json.load(open('$D/prelaunch/cpm_d_audit.json'))['verdict'])")
log "pre-launch audit: identity/cpm_d = $v"
[ "$v" = "PASS PASS" ] || fail "audit not PASS ($v)"

log "launching driver --steps H1 (HEAD $head)"
cd $R
setsid nohup $PY scripts/production/mock_def_rehearsal.py --steps H1 > $R/reports/mock_def/logs/driver_resume1.log 2>&1 < /dev/null &
DRV=$!
disown
log "driver pid $DRV"

# guard until a dmat_pb build scope is running (or the driver exits)
t0=$(date +%s)
while :; do
  for s in $APP/vcc-mock-def-full-dmat-cpm-*.scope; do
    [ -d "$s" ] || continue
    u=$(basename "$s"); log "GUARD: dmat_cpm build scope $u appeared -> stopping resume scopes"
    for o in $APP/vcc-mockdef-H1-*.scope; do [ -d "$o" ] && systemctl --user stop "$(basename "$o")"; done
    systemctl --user stop "$u"; log "STOPPED (dmat_cpm recomputation)"; exit 3
  done
  for s in $APP/vcc-mockdef-H1-pairs-*.scope; do
    [ -d "$s" ] || continue
    cur=0   # summed VmRSS (kB) of the scope's processes; page cache from hashing inputs is not counted
    for p in $(cat "$s/cgroup.procs" 2>/dev/null); do r=$(awk '/^VmRSS:/{print $2}' /proc/$p/status 2>/dev/null); cur=$((cur+${r:-0})); done
    if [ "$cur" -gt $((3*1024*1024)) ]; then
      log "GUARD: pairs invocation RSS=${cur} kB > 3 GiB (recomputation) -> stopping"
      systemctl --user stop "$(basename "$s")"; log "STOPPED (pairs recomputation)"; exit 3
    fi
  done
  if compgen -G "$APP/vcc-mock-def-full-dmat-pb-*.scope" >/dev/null; then
    log "dmat_pb build scope running: $(basename $(ls -d $APP/vcc-mock-def-full-dmat-pb-*.scope | head -1))"
    break
  fi
  kill -0 $DRV 2>/dev/null || { log "driver exited before dmat_pb started"; break; }
  [ $(( $(date +%s) - t0 )) -gt 900 ] && { log "no dmat_pb scope after 15 min"; break; }
  sleep 1
done
python3 - <<EOF | tee -a "$LOG"
import json
m = json.load(open("$R/data/interim/production_runs/mock_def_full/manifest.json"))
for s in ("pairs", "dmat_cpm", "dmat_pb"):
    x = m["stages"].get(s, {})
    print(s, "status", x.get("status"), "reused", x.get("reused"), "steps", [y.get("step") for y in x.get("steps", [])],
          "started", x.get("started"))
print("invocations", m.get("invocations", [])[-3:])
EOF
log "launcher done"
