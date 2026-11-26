#!/usr/bin/env bash
# prep (+ optional submit) in one script, for the production run and the 10/15 rehearsal.
#
#   scripts/production/prep_and_submit.sh <prediction.h5ad> <out.vcc> <spec.json>                  # prep only
#   scripts/production/prep_and_submit.sh <prediction.h5ad> <out.vcc> <spec.json> --dry-run        # vcc prep --dry-run
#   scripts/production/prep_and_submit.sh <prediction.h5ad> <out.vcc> <spec.json> --submit "<model name>"
#
# - The prep inputs (gene list, target list, contexts, cells per target, gene dimension) come from the
#   NormalizedSubmissionSpec (scripts/production/prep_inputs_from_spec.py); no file name or context list is
#   built in here. Context-specific target lists / non-canonical cell counts stop before prep.
# - `vcc prep` and `vcc submit` run detached (nohup + disown, immune to the session's background
#   reaper); this script polls them in the foreground every 30s and stops on any failure.
# - TMPDIR is set to the large disk (configs/production.yaml prep.tmpdir), never /tmp.
# - After prep: sha256 of the .vcc is written to <out.vcc>.sha256 and <out.vcc>.record.json.
# - Submit only with --submit and a model name. Never passes -d. The token must already be in the
#   environment as VCC_TOKEN; it is never printed, logged, or put on a command line (so it does not
#   show up in `ps`). Before upload the .vcc sha256 is re-checked against the prep record, and
#   scripts/production/account_check.py checks `vcc whoami --json` (team_id = configs/submit_account.yaml,
#   can_submit, no blockers; backup operator resolved for a formal submit); any mismatch stops.
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
H5AD="${1:?usage: prep_and_submit.sh <h5ad> <out.vcc> <spec.json> [--submit NAME]}"
OUT="${2:?missing out.vcc}"
SPEC="${3:?missing spec.json}"
MODE="${4:-}"
NAME="${5:-}"
TMP="$REPO/data/interim/_preptmp"
LOGDIR="$(dirname "$OUT")"
PREP_LOG="$OUT.prep.log"
SUB_LOG="$OUT.submit.json"
POLL=30

die() { echo "STOP: $*" >&2; exit 2; }
ts() { date '+%Y-%m-%dT%H:%M:%S%z'; }

[ -f "$H5AD" ] || die "input $H5AD not found"
[ -f "$SPEC" ] || die "spec $SPEC not found"
PREP_IN="$OUT.prep_inputs"
CANON=$(python3 -c "import yaml,sys; print(yaml.safe_load(open(sys.argv[1]))['canonical_output_cells'])" "$REPO/configs/production.yaml")
MAIN_REPO="$(cd "$(git -C "$REPO" rev-parse --path-format=absolute --git-common-dir)/.." && pwd)"
PREP_OPTS=$("$MAIN_REPO/.venv/bin/python" "$REPO/scripts/production/prep_inputs_from_spec.py" "$SPEC" "$PREP_IN" "$CANON") \
  || die "prep inputs could not be derived from the spec"
eval "$PREP_OPTS"   # sets CONTEXTS, CELLS, GENES
mkdir -p "$TMP" "$LOGDIR"
free_gb=$(df -BG --output=avail "$TMP" | tail -1 | tr -dc 0-9)
[ "$free_gb" -ge 80 ] || die "only ${free_gb}GB free on the TMPDIR disk (need 80)"
if [ "$MODE" = "--submit" ]; then
  [ -n "$NAME" ] || die "--submit needs a model name"
  "$MAIN_REPO/.venv/bin/python" -c "import json,sys; e=json.load(open(sys.argv[1])).get('extra',{}); \
sys.exit(1 if e.get('mock_only') or e.get('submit_allowed') is False else 0)" "$SPEC" \
    || die "spec is mock_only / submit_allowed: false -> submit refused"
  [ -n "${VCC_TOKEN:-}" ] || die "VCC_TOKEN is not set in the environment"
fi

wait_pid() {  # foreground poll of a detached pid
  local pid=$1 what=$2 t0=$SECONDS
  while kill -0 "$pid" 2>/dev/null; do
    sleep "$POLL"
    echo "  [$(ts)] $what running ($(( (SECONDS - t0) / 60 )) min)"
  done
}

# ---------------- dry run ----------------
if [ "$MODE" = "--dry-run" ]; then
  DRY_LOG="$OUT.dry_run.log"
  echo "[$(ts)] prep dry-run start: $H5AD"
  t_dry=$SECONDS
  TMPDIR="$TMP" nohup bash -c '"$@"; echo "__vcc_exit_code__=$?"' _ vcc prep "$H5AD" --dry-run \
      -g "$PREP_IN/prep_genes.csv" --perts "$PREP_IN/prep_targets.csv" \
      --contexts "$CONTEXTS" --cells-per-pert "$CELLS" --expected-gene-dim "$GENES" \
      -o "$OUT" > "$DRY_LOG" 2>&1 &
  pid=$!; disown "$pid"
  wait_pid "$pid" "vcc prep --dry-run"
  code=$(sed -n 's/^__vcc_exit_code__=//p' "$DRY_LOG" | tail -1)
  echo "[$(ts)] prep dry-run finished in $(( SECONDS - t_dry )) s, exit ${code:-unknown}; log $DRY_LOG"
  [ ! -e "$OUT" ] || die "dry-run left an output file $OUT"
  [ "$code" = "0" ] || die "vcc prep --dry-run exited ${code:-unknown} (see $DRY_LOG)"
  exit 0
fi

# ---------------- prep ----------------
if [ -f "$OUT" ] && [ -f "$OUT.sha256" ]; then
  echo "[$(ts)] $OUT already prepped (sha256 $(cut -c1-16 "$OUT.sha256")...), skipping prep"
else
  echo "[$(ts)] prep start: $H5AD"
  t_prep=$SECONDS
  TMPDIR="$TMP" nohup vcc prep "$H5AD" \
      -g "$PREP_IN/prep_genes.csv" --perts "$PREP_IN/prep_targets.csv" \
      --contexts "$CONTEXTS" --cells-per-pert "$CELLS" --expected-gene-dim "$GENES" \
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
{"vcc": "$OUT", "vcc_sha256": "$sha", "bytes": $(stat -c %s "$OUT"), "spec": "$SPEC",
 "prep_contexts": "$CONTEXTS", "prep_cells_per_pert": $CELLS, "prep_gene_dim": $GENES,
 "input_h5ad": "$H5AD", "input_h5ad_sha256": "$in_sha",
 "prep_seconds": $(( SECONDS - t_prep )), "prep_finished": "$(ts)", "prep_log": "$PREP_LOG"}
EOF
  echo "[$(ts)] prep ok in $(( (SECONDS - t_prep) / 60 )) min; sha256 $sha"
fi

[ "$MODE" = "--submit" ] || { echo "prep only (no --submit)"; exit 0; }

# ---------------- submit ----------------
now_sha=$(sha256sum "$OUT" | cut -c1-64)
[ "$now_sha" = "$(cat "$OUT.sha256")" ] || die ".vcc sha256 changed since prep"
# account: team_id, can_submit, no blockers, backup operator for a formal submit (redacted record kept)
"$MAIN_REPO/.venv/bin/python" "$REPO/scripts/production/account_check.py" --spec "$SPEC" --record "$OUT.account_check.json" \
  > /dev/null || { cat "$OUT.account_check.json" 2>/dev/null; die "account check failed (see $OUT.account_check.json)"; }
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
