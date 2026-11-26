#!/usr/bin/env bash
# prep (+ optional submit) in one script, for the production run and the 10/15 rehearsal.
#
#   scripts/production/prep_and_submit.sh <prediction.h5ad> <out.vcc>                 # prep only
#   scripts/production/prep_and_submit.sh <prediction.h5ad> <out.vcc> --submit "<model name>"
#
# - `vcc prep` and `vcc submit` run detached (nohup + disown, immune to the session's background
#   reaper); this script polls them in the foreground every 30s and stops on any failure.
# - TMPDIR is set to the large disk (configs/production.yaml prep.tmpdir), never /tmp.
# - After prep: sha256 of the .vcc is written to <out.vcc>.sha256 and <out.vcc>.record.json.
# - Submit only with --submit and a model name. Never passes -d. The token must already be in the
#   environment as VCC_TOKEN; it is never printed, logged, or put on a command line (so it does not
#   show up in `ps`). Before upload the .vcc sha256 is re-checked against the prep record.
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
H5AD="${1:?usage: prep_and_submit.sh <h5ad> <out.vcc> [--submit NAME]}"
OUT="${2:?missing out.vcc}"
MODE="${3:-}"
NAME="${4:-}"
TMP="$REPO/data/interim/_preptmp"
LOGDIR="$(dirname "$OUT")"
PREP_LOG="$OUT.prep.log"
SUB_LOG="$OUT.submit.json"
POLL=30

die() { echo "STOP: $*" >&2; exit 2; }
ts() { date '+%Y-%m-%dT%H:%M:%S%z'; }

[ -f "$H5AD" ] || die "input $H5AD not found"
mkdir -p "$TMP" "$LOGDIR"
free_gb=$(df -BG --output=avail "$TMP" | tail -1 | tr -dc 0-9)
[ "$free_gb" -ge 80 ] || die "only ${free_gb}GB free on the TMPDIR disk (need 80)"
if [ "$MODE" = "--submit" ]; then
  [ -n "$NAME" ] || die "--submit needs a model name"
  [ -n "${VCC_TOKEN:-}" ] || die "VCC_TOKEN is not set in the environment"
fi

wait_pid() {  # foreground poll of a detached pid
  local pid=$1 what=$2 t0=$SECONDS
  while kill -0 "$pid" 2>/dev/null; do
    sleep "$POLL"
    echo "  [$(ts)] $what running ($(( (SECONDS - t0) / 60 )) min)"
  done
}

# ---------------- prep ----------------
if [ -f "$OUT" ] && [ -f "$OUT.sha256" ]; then
  echo "[$(ts)] $OUT already prepped (sha256 $(cut -c1-16 "$OUT.sha256")...), skipping prep"
else
  echo "[$(ts)] prep start: $H5AD"
  t_prep=$SECONDS
  TMPDIR="$TMP" nohup vcc prep "$H5AD" \
      -g "$REPO/data/external/vcc_2026_controls/gene_names.csv" \
      --perts "$REPO/data/external/vcc_2026_controls/pert_counts.csv" \
      -o "$OUT" > "$PREP_LOG" 2>&1 &
  pid=$!; disown "$pid"
  wait_pid "$pid" "vcc prep"
  grep -q "prep complete" "$PREP_LOG" || { tail -20 "$PREP_LOG"; die "prep did not complete (see $PREP_LOG)"; }
  grep -q "targets:.*verified" "$PREP_LOG" || die "prep log lacks the target verification line"
  [ -f "$OUT" ] || die "prep reported success but $OUT is missing"
  sha=$(sha256sum "$OUT" | cut -c1-64)
  echo "$sha" > "$OUT.sha256"
  in_sha=$(sha256sum "$H5AD" | cut -c1-64)
  cat > "$OUT.record.json" <<EOF
{"vcc": "$OUT", "vcc_sha256": "$sha", "bytes": $(stat -c %s "$OUT"),
 "input_h5ad": "$H5AD", "input_h5ad_sha256": "$in_sha",
 "prep_seconds": $(( SECONDS - t_prep )), "prep_finished": "$(ts)", "prep_log": "$PREP_LOG"}
EOF
  echo "[$(ts)] prep ok in $(( (SECONDS - t_prep) / 60 )) min; sha256 $sha"
fi

[ "$MODE" = "--submit" ] || { echo "prep only (no --submit)"; exit 0; }

# ---------------- submit ----------------
now_sha=$(sha256sum "$OUT" | cut -c1-64)
[ "$now_sha" = "$(cat "$OUT.sha256")" ] || die ".vcc sha256 changed since prep"
vcc whoami | grep -q "ready to submit" || die "vcc whoami does not report 'ready to submit'"
echo "[$(ts)] submit start: model '$NAME', sha256 $now_sha"
t_sub=$SECONDS
nohup vcc submit -m "$NAME" "$OUT" --json > "$SUB_LOG" 2>&1 &   # token comes from the environment
pid=$!; disown "$pid"
wait_pid "$pid" "vcc submit"
entry=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['entry_id'])" "$SUB_LOG" 2>/dev/null) \
  || { cat "$SUB_LOG"; die "submit output has no entry_id"; }
python3 - "$SUB_LOG" "$now_sha" "$NAME" $(( SECONDS - t_sub )) "$OUT.record.json" <<'PY'
import json, sys
sub = json.load(open(sys.argv[1])); rec = json.load(open(sys.argv[5]))
assert sub.get("md5_verified"), "server did not verify md5"
rec.update(entry_id=sub["entry_id"], model_name=sys.argv[3], submitted_sha256=sys.argv[2],
           bytes_uploaded=sub.get("bytes_uploaded"), submit_seconds=int(sys.argv[4]))
json.dump(rec, open(sys.argv[5], "w"), ensure_ascii=False, indent=1)
PY
echo "[$(ts)] submitted: entry $entry (record: $OUT.record.json)"
