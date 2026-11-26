"""production-valcheck-v1 steps 11-12: the ONE approved validation submission, then the result record.

Pre-submit re-checks: account (team id / can_submit / no blockers), daily allowance and in-flight slot, no locally
recorded pending upload, prep validation PASS, .vcc SHA = prep record = .sha256, contexts A/B/C, not the mock D/E/F
artifact. A submission record is created with O_EXCL before the upload so the candidate can never be submitted twice.
Command (user-specified): vcc submit <vcc> -m "production-valcheck-v1: uniform cap + calibrated m + stable seeds" --wait
The token comes from the environment (VCC_TOKEN) and is never printed or written. The entry id is saved as soon as
vcc prints it. On an interrupted upload nothing is re-submitted (resume is a separate, manual `--resume` step).
Then: vcc status <entry> --json (raw saved), comparison with toki315 / キムライプ / the pre-registered plan.
"""
import datetime as dt
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import yaml

ROOT = Path("/home/user/vcc_mock_rehearsal")
WORK = ROOT / "data/interim/production_runs/validation_leaderboard/production_valcheck_v1"
VCC = WORK / "production_valcheck_v1.vcc"
REPD = ROOT / "reports/validation_leaderboard"
PLAN = REPD / "production_valcheck_v1_plan.yaml"
PLAN_SHA = "633e07af51db2f3cef5347120929480553fecebf45c3c154fecb0f4cf2bf3428"
SUBREC = WORK / "submission_record.json"
LOG = WORK / "submit.log"
MSG = "production-valcheck-v1: uniform cap + calibrated m + stable seeds"
TEAM_ID, TEAM = "Fw2nY4ZmIxMozDnzFKPC", "Toshi"
MOCK_VCC_SHA = "ec455ba9e3d023e8761f1a6910bee96a7349d4c32d38b37bb4a174bba98d711d"
TOOL_PY = "/home/user/.local/share/uv/tools/vcc-cli/bin/python"
EP = "https://virtualcellchallenge.org"
REF = {"toki315": Path("/home/user/vcc/reports/tokis315_status_raw.json"),
       "キムライプ": Path("/home/user/vcc/reports/kimuraipu_status_raw.json")}
METRICS = dict(overall="score_avg", pds="pds_cosine", mse="expr_mse_unbiased_capped_norm", nmae="de_wilcoxon_lfc_nmae",
               fid="de_wilcoxon_direction_fidelity_yield_raw", reach="de_wilcoxon_direction_reach_raw",
               jac="de_wilcoxon_sig_jaccard")


def now():
    return dt.datetime.now().astimezone().isoformat(timespec="seconds")


def utc():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def account():
    """whoami + daily limits + local pending uploads via the installed vcc package (read-only calls)."""
    code = r'''
import json, os
from vcc import api, auth
ep, tok = "%s", os.environ["VCC_TOKEN"]
print(json.dumps(dict(limits=api.get_limits(ep, tok), pending=list(auth.list_pending_uploads("default")))))
''' % EP
    r = subprocess.run([TOOL_PY, "-c", code], capture_output=True, text=True, env=os.environ)
    acc = json.loads(r.stdout.strip().splitlines()[-1]) if r.returncode == 0 else dict(error=r.stderr[-1500:])
    w = subprocess.run(["vcc", "whoami", "--json"], capture_output=True, text=True, env=os.environ)
    try:
        ident = json.loads(w.stdout).get("identity", {})
    except Exception:  # noqa: BLE001
        ident = dict(error=(w.stdout + w.stderr)[-500:])
    acc["identity"] = {k: ident.get(k) for k in ("team_id", "team_name", "can_submit", "blockers", "approved",
                                                 "identity_verified", "status", "error")}
    return acc


def classify(v, plan):
    d = plan["decision"]
    flags = dict(
        strong_pass=v["overall"] >= d["strong_pass"]["overall_ge"] and v["pds"] >= d["strong_pass"]["pds_ge"]
        and v["mse"] <= d["strong_pass"]["mse_le"],
        self_best=v["overall"] > d["self_best"]["overall_gt"],
        production_sanity_pass=v["overall"] >= d["production_sanity_pass"]["overall_ge"]
        and v["pds"] >= d["production_sanity_pass"]["pds_ge"] and v["mse"] <= d["production_sanity_pass"]["mse_le"]
        and v["fid"] >= d["production_sanity_pass"]["fid_ge"],
        hard_fail=v["overall"] < d["hard_fail_if_any"]["overall_lt"] or v["pds"] < d["hard_fail_if_any"]["pds_lt"]
        or v["mse"] > d["hard_fail_if_any"]["mse_gt"] or v["fid"] < d["hard_fail_if_any"]["fid_lt"])
    if flags["hard_fail"]:
        primary = "hard_fail"
    elif flags["strong_pass"]:
        primary = "strong_pass"
    elif flags["self_best"]:
        primary = "self_best"
    elif flags["production_sanity_pass"]:
        primary = "production_sanity_pass"
    else:
        primary = "intermediate"
    return flags, primary


def result_record(entry, raw, sub):
    plan = yaml.safe_load(PLAN.read_text())
    v = {k: raw.get(f) for k, f in METRICS.items()}
    refs = {n: json.loads(p.read_text()) for n, p in REF.items()}
    rng = {k: dict(range=plan["prediction_range"][k], inside=plan["prediction_range"][k][0] <= v[k]
                   <= plan["prediction_range"][k][1]) for k in plan["prediction_range"]}
    diffs = {n: {k: v[k] - r.get(f) for k, f in METRICS.items()} for n, r in refs.items()}
    flags, primary = classify(v, plan)
    acc_after = account()
    res = dict(candidate="production-valcheck-v1", entry_id=entry, submission_message=MSG,
               submitted_utc=sub.get("submitted_utc"), submitted_jst=sub.get("submitted_jst"),
               status=raw.get("status"), partition=raw.get("partition"), panel=raw.get("panel_id"),
               anchor_set=raw.get("anchor_version"), rank=raw.get("rank"), is_final=raw.get("is_final"),
               metrics=v, raw_status=raw, preregistered_range=rng, all_in_range=all(x["inside"] for x in rng.values()),
               diff_vs=diffs, reference=dict({n: {k: r.get(f) for k, f in METRICS.items()} for n, r in refs.items()}),
               decision_flags=flags, decision=primary, plan_sha256=sha(PLAN),
               vcc_sha256=sub.get("vcc_sha256"), prediction_sha256_mock=sub.get("source_mock_prediction_sha256"),
               validation_copy_sha256=sub.get("validation_copy_sha256"),
               resolved_spec_sha256="b99746de6238a81ffaf0a19784ebd7c55f46bd13136309c384ef76dcef757141",
               team_id=TEAM_ID, team=TEAM, cli_version=sub.get("cli_version"),
               submit_count=1, account_after=acc_after, recorded=now())
    (REPD / "production_valcheck_v1_result.json").write_text(json.dumps(res, indent=1, ensure_ascii=False, default=str))
    L = [f"# production-valcheck-v1 — validation leaderboard result", "",
         f"- entry `{entry}` · model message `{MSG}` · submitted {res['submitted_utc']} UTC / {res['submitted_jst']}",
         f"- status {res['status']} · partition {res['partition']} · panel {res['panel']} · anchors {res['anchor_set']} · "
         f"rank {res['rank']}",
         f"- .vcc `{res['vcc_sha256']}` · mock prediction `{res['prediction_sha256_mock']}` · validation copy "
         f"`{res['validation_copy_sha256']}` · resolved spec `{res['resolved_spec_sha256']}`",
         f"- team {TEAM} ({TEAM_ID}) · {res['cli_version']} · plan sha256 `{res['plan_sha256']}` (fixed before the result)",
         "", f"**decision: {primary}** (flags {flags})", "",
         "| metric | value | plan range | in range | vs toki315 | vs キムライプ |", "|---|---|---|---|---|---|"]
    for k in METRICS:
        r = rng.get(k, {})
        L.append(f"| {k} | {v[k]:.6f} | {r.get('range')} | {r.get('inside')} | {diffs['toki315'][k]:+.6f} | "
                 f"{diffs['キムライプ'][k]:+.6f} |")
    L += ["", "Not a single-variable ablation: no individual change is credited or blamed for any metric difference.",
          "No second submission without a new human decision."]
    (REPD / "production_valcheck_v1_result.md").write_text("\n".join(L) + "\n")
    return res


def main():
    if "VCC_TOKEN" not in os.environ:
        print("refused: VCC_TOKEN not in the environment")
        return 2
    pv = json.loads((WORK / "prep_validation.json").read_text())
    meta = json.loads((WORK / "validation_metadata.json").read_text())
    ver = subprocess.run(["vcc", "--version"], capture_output=True, text=True).stdout.strip().splitlines()
    actual = sha(VCC)
    acc = account()
    lim = acc.get("limits", {})
    ident = acc.get("identity", {})
    checks = dict(
        plan_frozen=sha(PLAN) == PLAN_SHA, prep_validation_pass=pv.get("verdict") == "PASS",
        team_id=ident.get("team_id") == TEAM_ID, team_name=ident.get("team_name") == TEAM,
        can_submit=ident.get("can_submit") is True, no_blockers=ident.get("blockers") == [],
        no_entry_in_flight=lim.get("in_flight") == 0 and not acc.get("pending"),
        daily_slot=lim.get("limit_reached") is False and (lim.get("spent", 99) < lim.get("limit", 0)),
        vcc_sha=actual == pv["full"]["vcc_sha256"] == Path(f"{VCC}.sha256").read_text().strip() == meta["vcc_sha256"],
        contexts_ABC=pv["full"]["checks"]["contexts_ABC"] and meta["contexts"] == ["A", "B", "C"],
        not_final_def_artifact=actual != MOCK_VCC_SHA and meta.get("not_final_def_artifact") is True
        and meta.get("validation_experiment") is True and meta.get("mock_only") is False,
        vcc_version=bool(ver) and ver[0] == "vcc 0.2.0")
    pre = dict(at=now(), checks=checks, limits=lim, identity=ident, vcc_sha256=actual, cli_version=ver[0] if ver else None)
    if not all(checks.values()):
        (WORK / "submit_precheck_fail.json").write_text(json.dumps(pre, indent=1, default=str))
        print("NOT SUBMITTED: pre-submit checks failed", [k for k, v in checks.items() if not v])
        return 1
    # ---- the one submission: O_EXCL record first (never twice)
    try:
        fd = os.open(SUBREC, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
    except FileExistsError:
        print("NOT SUBMITTED: submission record exists; this candidate is never submitted twice")
        return 1
    sub = dict(candidate="production-valcheck-v1", message=MSG, vcc=str(VCC), vcc_sha256=actual,
               source_mock_prediction_sha256=meta["source_mock_prediction_sha256"],
               validation_copy_sha256=meta["validation_copy_sha256"], cli_version=pre["cli_version"], precheck=pre,
               command=["vcc", "submit", str(VCC), "-m", MSG, "--wait"], submitted_utc=utc(), submitted_jst=now(),
               entry_id=None, status="launching")
    os.write(fd, json.dumps(sub, indent=1, default=str).encode())
    os.close(fd)
    with open(LOG, "w") as lf:
        p = subprocess.Popen(sub["command"], cwd=WORK, stdout=lf, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                             env=os.environ)
    entry = None
    while p.poll() is None or entry is None:
        m = re.search(r"entry:\s+([A-Za-z0-9]+)", LOG.read_text()) if LOG.exists() else None
        if m and entry is None:
            entry = m.group(1)
            sub.update(entry_id=entry, entry_saved_at=now(), status="uploading_or_scoring")
            SUBREC.write_text(json.dumps(sub, indent=1, default=str))
            print(f"entry {entry}", flush=True)
        if p.poll() is not None:
            break
        time.sleep(2)
    sub.update(submit_rc=p.returncode, submit_finished=now(), log_tail=LOG.read_text().strip().splitlines()[-15:])
    SUBREC.write_text(json.dumps(sub, indent=1, default=str))
    if entry is None:
        print("submit exited without an entry id; see", LOG)
        return 1
    st = subprocess.run(["vcc", "status", entry, "--json"], capture_output=True, text=True, env=os.environ)
    try:
        raw = json.loads(st.stdout)
    except Exception:  # noqa: BLE001
        raw = dict(error=(st.stdout + st.stderr)[-1500:])
    (WORK / "leaderboard_status_raw.json").write_text(json.dumps(raw, indent=1, ensure_ascii=False))
    sub.update(status=raw.get("status"), status_saved_at=now())
    SUBREC.write_text(json.dumps(sub, indent=1, default=str))
    if p.returncode != 0 or raw.get("status") != "published":
        print(f"submit rc {p.returncode}, status {raw.get('status')}; no resubmission (resume / status is manual)")
        return 1
    res = result_record(entry, raw, sub)
    print("RESULT", entry, res["decision"], res["metrics"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
