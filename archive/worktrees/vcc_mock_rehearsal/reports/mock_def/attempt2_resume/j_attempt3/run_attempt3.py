"""J full prep, attempt j-full-prep-attempt3: the last local full-prep attempt on this PC (user decision 2026-10-16,
operator exception after attempt 2 was stopped by AC loss). Untracked run record. Never submits, never uploads.

The watchdog is the attempt-2 watchdog, unchanged: reports/mock_def/attempt2_resume/orchestrate.py is read once, its
SHA-256 must equal the approved value, and exactly those bytes are executed. Only attempt-specific identifiers are
re-pointed on the loaded module (A2 -> attempt id, A2D -> j_attempt3/, A2REC -> the attempt-3 record, a2 -> a fresh
dict); every rule and threshold is used as is and asserted before the start. The watchdog functions used:
a2_identity_audit (the 24-item audit) and a2_watch (5 s sampling, stop rules, launches A2D/j_prep_only.py).
This runner adds the attempt-3 pre-checks, the single-use approval, the state transition and the judgement.

  python run_attempt3.py --precheck-only   all pre-checks, nothing consumed, nothing launched
  python run_attempt3.py                   pre-checks -> consume approval -> full prep under the watchdog -> judge
"""
import datetime as dt
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
import types
from pathlib import Path

import yaml

R = Path("/home/user/vcc_mock_rehearsal")
REP = R / "reports/mock_def"
D = REP / "attempt2_resume"
A3D = D / "j_attempt3"
WD = D / "orchestrate.py"
A3 = "j-full-prep-attempt3"
LABEL = "J_prep_attempt2-3"           # outer scope vcc-mockdef-J-prep-attempt2-3-*: matches the watchdog's stop pattern
APPROVAL = REP / "j_full_prep_attempt3_approval.yaml"
CONSUMED = REP / "j_full_prep_attempt3_approval.consumed.yaml"
STATE = REP / "rehearsal_state.json"
RUN = R / "data/interim/production_runs/mock_def_full"
REC = A3D / "j_attempt3_record.json"
PRE = A3D / "j_attempt3_precheck.json"
VENV = "/home/user/vcc/.venv/bin/python"
GIB = 2 ** 30
EXPECT = dict(
    watchdog_sha256="3fb2b3f738227b9bf08f50ec1061c94170a1b9d12f16f0e8ea84cfb3619522a5",
    git_sha="2745444872fc8f68910bd55a35364b4f925f84bf",
    prediction_sha256="e5dbf21fc0c4f2df587f14d7d3d8b27821205d2e67bceb6d621599d2a3cdfe72",
    prediction_semantic_sha256="13d1a6ae88c2383952d3de452eea6e5ec519bf5ca347baa96cbf201ac25a793b",
    resolved_spec_sha256="b99746de6238a81ffaf0a19784ebd7c55f46bd13136309c384ef76dcef757141",
    spec_sha256="5eb3d5b4ce8237317adeb42e000eb686932ca11849e00c51b1bcad3d2db151ab",
    block_hashes_sha256="cc1c323521ef154af65eb384f3fcbed88a32d5d5c5807bf59881806899abf13f",
    dmat_cpm=dict(D="08054b5b949152f2e046957073398d5e3ecad0b1f31c7b0274f6f2a074f4107b",
                  E="51b041c12fe264217523bac2fcd86d0d98a51138d6ad7d6334cd3f773998a5cf",
                  F="459b718a2853cf823db4badbae116c0a565416a4e95399fdb5cbcfdf7b8c441b"),
    dmat_pb=dict(D="ad10d805f0441d3339c24436fa3dc35f3ef31855335b11621373a4a68ff310d8",
                 E="9ae4e8f562fda3f460c00500e8a4b6800bed18504fdf4db768bab6084cfbfadd",
                 F="ff6efd14c8fef3363fd62829774e0b88ef50493d6a55d2223b37186b38c89061"),
    nb50_cpm=dict(D="30da5ffd10eec2b94f6e837c80ae69b6cb40f0c3d0ae6f5e0e225d8da561c69c",
                  E="5260ee95e67b370adfd7dd3314008d09ba67768ab07fe674480a00f091f28b04",
                  F="5472b66bb208b7ac87f3ae0fadbd8573f4da69552ac1a69b90662a69ef087120"),
    nb50_pb=dict(D="d4c89071bc7776f0d293e53aca247a34b96c12fc690e56353d7f13e880ba9560",
                 E="a045fd9f79fe709c0a813af5d330e748867f484bd74e7fcaff7b88877e6e7869",
                 F="54a4ecd324ca377933afdabbc79de4fb6361a1114d8c3a4afb9d61e81bce0c8e"),
    calibration=dict(D="a5d56b2fc9fcabf54b5c53cb067d9e5a074f6c7546e9b058fe76454cdc76ebfe",
                     E="b65c4aea5e2a6185662b814d2cc1e12450749d327cae458c8aa7bfd9ab937972",
                     F="40f511d6414482101c2323eb8c83ae2f729faadbedd31d4400d512c12b10b8b3"))
THRESHOLDS = dict(E_PSI_FULL=50.0, E_PSI_SECONDS=300, GAP_S=30.0, F_WINDOW_S=1800, F_CPU_S=60.0,
                  F_IO_BYTES=64 * 2 ** 20, F_SWAP_GROW=0.25 * GIB, SWAP_STOP=4.0)


def now():
    return dt.datetime.now().astimezone().isoformat(timespec="seconds")


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def load_watchdog():
    src = WD.read_bytes()
    got = hashlib.sha256(src).hexdigest()
    if got != EXPECT["watchdog_sha256"]:
        return None, got
    m = types.ModuleType("orch_watchdog")
    m.__file__ = str(WD)
    exec(compile(src, str(WD), "exec"), m.__dict__)
    return m, got


SUPP = r'''
import json, sys
from pathlib import Path
R = Path("/home/user/vcc_mock_rehearsal"); sys.path[:0] = [str(R/"src"), str(R/"scripts"), str(R/"scripts/production")]
import run_pipeline as rp
from vcc2026.production.spec import sha256_file
RD = R/"data/interim/production_runs/mock_def_full"
r = rp.Runner(R, R/"reports/mock_def/normalized_spec.json", R/"configs/production.yaml", "mock_def_full",
              cache_root=R/"data/interim/production_cache/mock_def_full")
g = r.gate("j-attempt3-supp")
out = dict(spec_sha256=r.spec.spec_sha256, spec_file_sha256=sha256_file(R/"reports/mock_def/normalized_spec.json"),
           context_ids=r.spec.context_ids, gate_state=g["state"], nodes={}, dmat={}, nb50={}, calibration={}, parts={})
for c in r.spec.context_ids:
    for n, (stage, comp, key) in r.plan[c].items():
        chk = r.store.check(stage, comp)
        out["nodes"][f"{c}/{n}"] = chk["status"]
        if n in ("dmat_cpm", "dmat_pb") and chk["status"] == "reusable":
            out["dmat"][f"{c}/{n}"] = chk["files"]["D"]["sha256"]
    d = g["d_status"][c]
    out["nb50"][c] = dict(cpm=d.get("cpm_d_sha256"), pb=d.get("pb_d_sha256"))
    out["calibration"][c] = (g["calibration"] or {}).get(c, {}).get("sha")
cc = json.loads((RD/"prediction.concat.json").read_text())
for c, s in cc["parts_sha256"].items():
    out["parts"][c] = dict(file=sha256_file(RD/f"part_{c}.h5ad"), concat=s, recorded=(RD/f"part_{c}.sha256").read_text().strip())
ov = json.loads((RD/"output_validation.json").read_text())
import hashlib
out["block_hashes_sha256"] = hashlib.sha256((RD/"block_hashes.tsv").read_bytes()).hexdigest()
out["validation_block_hashes_sha256"] = ov["block_hashes_sha256"]
out["validation_contexts"] = sorted(ov["cells_per_context"])
print(json.dumps(out))
'''


def supplementary(m, audit, ac60):
    pr = subprocess.run([VENV, "-c", SUPP], cwd=R, capture_output=True, text=True)
    s = json.loads(pr.stdout.strip().splitlines()[-1]) if pr.returncode == 0 else dict(error=pr.stderr[-3000:])
    pw = audit.get("host_power_ac") or {}
    free = shutil.disk_usage(R).free / GIB
    appr = yaml.safe_load(APPROVAL.read_text()) if APPROVAL.exists() else {}
    chk = dict(
        approval_present_unconsumed=APPROVAL.exists() and not CONSUMED.exists(),
        approval_fields=appr.get("attempt_id") == A3 and appr.get("permitted_runs") == 1
        and appr.get("operator_exception") is True and appr.get("fourth_local_attempt_forbidden") is True
        and appr.get("watchdog_rules_unchanged") is True and appr.get("submit_allowed") is False
        and appr.get("upload_allowed") is False
        and all(appr.get(f"expected_{k}") == EXPECT[k] for k in ("watchdog_sha256", "git_sha", "prediction_sha256",
                                                                    "prediction_semantic_sha256",
                                                                    "resolved_spec_sha256")),
        mock_normalized_spec_sha=s.get("spec_sha256") == EXPECT["spec_sha256"],
        def_context_labels_only=s.get("context_ids") == ["D", "E", "F"] and s.get("validation_contexts") == ["D", "E", "F"],
        cache_nodes_all_reusable=bool(s.get("nodes")) and all(v == "reusable" for v in s.get("nodes", {}).values()),
        dmat_cpm_hashes=all(s.get("dmat", {}).get(f"{c}/dmat_cpm") == h for c, h in EXPECT["dmat_cpm"].items()),
        dmat_pb_hashes=all(s.get("dmat", {}).get(f"{c}/dmat_pb") == h for c, h in EXPECT["dmat_pb"].items()),
        nb50_hashes=all(s.get("nb50", {}).get(c, {}).get("cpm") == EXPECT["nb50_cpm"][c]
                        and s.get("nb50", {}).get(c, {}).get("pb") == EXPECT["nb50_pb"][c] for c in "DEF"),
        calibration_hashes=all(s.get("calibration", {}).get(c) == h for c, h in EXPECT["calibration"].items()),
        render_parts_hashes=len(s.get("parts", {})) == 3
        and all(v["file"] == v["concat"] == v["recorded"] for v in s.get("parts", {}).values()),
        render_block_hashes=s.get("block_hashes_sha256") == s.get("validation_block_hashes_sha256")
        == EXPECT["block_hashes_sha256"],
        watchdog_sha=True,                              # load_watchdog() refused otherwise
        ac_online_60s_continuous=ac60,
        lid_close_on_ac_do_nothing=pw.get("LIDACTION") == "0x00000000",
        sufficient_disk=free >= 100.0)
    return dict(checks=chk, supplementary=s, free_disk_gib=free, approval=appr)


def partial_inventory():
    inv = {}
    for base in (RUN / "mock_only", RUN / "logs", R / "data/interim/_preptmp"):
        for p in sorted(base.rglob("*")) if base.exists() else []:
            if p.is_file():
                inv[str(p.relative_to(R))] = dict(bytes=p.stat().st_size, sha256=sha(p),
                                                  mtime=dt.datetime.fromtimestamp(p.stat().st_mtime).isoformat())
    vcc = RUN / "mock_only" / "prediction.vcc"
    stale = [n for n in (vcc, Path(f"{vcc}.sha256"), Path(f"{vcc}.record.json"), Path(f"{vcc}.submit.json"))
             if n.exists()]
    tmp = [k for k in inv if k.startswith("data/interim/_preptmp/")]
    a2_logs = {str(p.relative_to(R)): sha(p) for p in (RUN / "mock_only/prediction.vcc.prep.log", RUN / "logs/prep.log")
               if p.exists()}
    return dict(inventory=inv, stale_outputs=[str(x) for x in stale], preptmp_files=tmp, attempt2_inplace_logs=a2_logs)


def ac_60s():
    for _ in range(13):
        if Path("/sys/class/power_supply/AC1/online").read_text().strip() != "1":
            return False
        time.sleep(5)
    return True


def prechecks(m, tag=""):
    ac60 = ac_60s()
    audit = m.a2_identity_audit()                     # writes A2D/j_attempt2_identity_audit.json (A2D = j_attempt3/)
    os.replace(A3D / "j_attempt2_identity_audit.json", A3D / f"j_attempt3_identity_audit{tag}.json")
    sup = supplementary(m, audit, ac60)
    part = partial_inventory()
    stop3 = D / "at_j_stop3"
    sums = {}
    if (stop3 / "SHA256SUMS.txt").exists():
        sums = dict(l.split()[::-1] for l in (stop3 / "SHA256SUMS.txt").read_text().splitlines() if l.strip())
    part_checks = dict(
        no_formal_vcc=not part["stale_outputs"], no_stale_preptmp=not part["preptmp_files"],
        attempt2_logs_preserved=bool(sums)
        and part["attempt2_inplace_logs"].get("data/interim/production_runs/mock_def_full/mock_only/prediction.vcc.prep.log")
        == sums.get("prediction.vcc.prep.log")
        and part["attempt2_inplace_logs"].get("data/interim/production_runs/mock_def_full/logs/prep.log")
        == sums.get("prep.log"))
    res = dict(at=now(), attempt_id=A3, audit_verdict=audit["verdict"],
               audit_failed=[k for k, v in audit["checks"].items() if not v], audit_checks=audit["checks"],
               supplementary_checks=sup["checks"], supplementary=sup["supplementary"], free_disk_gib=sup["free_disk_gib"],
               partial=part, partial_checks=part_checks, io_stat_available=audit.get("io_stat_available"),
               swap_free_gib=audit.get("SwapFree_gib"), mem_available_gib=audit.get("MemAvailable_gib"),
               host_power_ac=audit.get("host_power_ac"), reboot_pending=audit.get("reboot_pending"))
    res["verdict"] = "PASS" if (audit["verdict"] == "PASS" and all(sup["checks"].values())
                                and all(part_checks.values())) else "FAIL"
    res["failed"] = res["audit_failed"] + [k for k, v in {**sup["checks"], **part_checks}.items() if not v]
    pre_path = PRE.with_name(PRE.stem + tag + PRE.suffix)
    pre_path.write_text(json.dumps(res, indent=1, default=str))
    res["path"] = pre_path
    return res, audit


def judge(m, w, audit, pre):
    st = json.loads(STATE.read_text())
    jst = st["steps"].get("J", {})
    out = RUN / "mock_only"
    vcc = out / "prediction.vcc"
    shaf, recf, plog = Path(f"{vcc}.sha256"), Path(f"{vcc}.record.json"), Path(f"{vcc}.prep.log")
    dry = out / "prediction.vcc.dry_run.log"
    rows = []
    for r in st["resources"]:
        if r["label"] == LABEL:
            for s in r.get("steps", []):
                for x in s.get("subprocess_steps", []):
                    rows.append(dict(step=x.get("step"), unit=x.get("unit"), rc=x.get("rc"), seconds=x.get("seconds"),
                                     memory_peak_gib=x.get("memory_peak_gib"), swap_peak_gib=x.get("swap_peak_gib"),
                                     oom=x.get("oom"), journal=x.get("journal")))
            rows.append(dict(step="(outer runner scope)", unit=r.get("unit"), rc=r.get("rc"), seconds=r.get("seconds"),
                             memory_peak_gib=r.get("memory_peak_gib"), swap_peak_gib=r.get("swap_peak_gib"),
                             oom=r.get("oom"), journal=r.get("journal")))
    prep_rows = [x for x in rows if x["step"] == "prep"]
    journals = " ".join(" ".join(x.get("journal") or []) for x in rows)
    res = dict(at=now(), attempt_id=A3, operator_exception=True, state_J=jst, wrapper_rc=w.get("wrapper_rc"),
               watchdog_sha256=EXPECT["watchdog_sha256"], watchdog_stops=w.get("stops"), observed=w.get("observed"),
               scope_records=rows,
               dry_run=dict(status="accepted_from_previous_attempt", log=str(dry), log_sha256=sha(dry), rc=0,
                            target_verification=bool(re.search(r"targets:\s+verified against the official list",
                                                               dry.read_text())),
                            identity=dict(prediction_sha256=audit["artifacts"].get("prediction_sha256"),
                                          semantic_sha256=audit["artifacts"].get("semantic_sha256"),
                                          spec_sha256=audit["artifacts"].get("spec_sha256"),
                                          resolved_spec_sha256=(audit["artifacts"].get("resolved") or {}).get("sha"),
                                          vcc_version=(audit.get("vcc_version") or [None])[0],
                                          vcc_tool_tree_sha256=audit.get("vcc_tool_tree_sha256"),
                                          prep_opts=audit.get("prep_opts"),
                                          prep_inputs_sha256=audit.get("prep_inputs_sha256"))))
    checks = dict(
        wrapper_rc_0=w.get("wrapper_rc") == 0, prep_rc_0=bool(prep_rows) and prep_rows[0]["rc"] == 0,
        no_signal=bool(prep_rows) and prep_rows[0]["rc"] is not None and prep_rows[0]["rc"] >= 0,
        oom_0=not w.get("journal_oom_lines") and not any(x["oom"] for x in rows),
        oom_kill_0=not any(re.search(r"(?i)oom[-_ ]?kill", l) for l in w.get("journal_oom_lines") or []),
        no_watchdog_stop=not w.get("stops") and not w.get("error"),
        state_J_PASS=jst.get("status") == "PASS", gate_COMPLETE=jst.get("state") == "COMPLETE",
        vcc_exists=vcc.exists(), vcc_nonzero=vcc.exists() and vcc.stat().st_size > 0,
        sha_file_present=shaf.exists(), record_present=recf.exists(),
        submit_count_0=not Path(f"{vcc}.submit.json").exists() and not Path(f"{vcc}.account_check.json").exists()
        and "--submit" not in journals,
        upload_count_0=not Path(f"{vcc}.submit.json").exists())
    if vcc.exists() and shaf.exists() and recf.exists():
        actual = sha(vcc)
        rj = json.loads(recf.read_text())
        meta = json.loads((out / "mock_metadata.json").read_text())
        plt = plog.read_text() if plog.exists() else ""
        pin = out / "prediction.vcc.prep_inputs"
        n_targets = len((pin / "prep_targets.csv").read_text().splitlines()) - 1
        n_genes = len((pin / "prep_genes.csv").read_text().splitlines()) - 1
        res.update(vcc=str(vcc), vcc_sha256=actual, vcc_bytes=vcc.stat().st_size, record=rj, mock_metadata=meta,
                   prep_log_tail=[l for l in plt.splitlines() if l.strip()][-25:], prep_targets=n_targets,
                   prep_genes=n_genes)
        checks.update(
            vcc_sha_eq_sha_file=actual == shaf.read_text().strip(), vcc_sha_eq_record=actual == rj.get("vcc_sha256"),
            vcc_sha_eq_state=actual == jst.get("vcc_sha256"),
            vcc_bytes_eq_record=vcc.stat().st_size == rj.get("bytes"),
            record_input_is_validated_prediction=rj.get("input_h5ad_sha256") == EXPECT["prediction_sha256"],
            prep_complete_line="prep complete" in plt,
            contexts_DEF=rj.get("prep_contexts") == "D,E,F"
            and bool(re.search(r"contexts:.*D=120000,\s*E=120000,\s*F=120000", plt)),
            targets_300_verified=n_targets == 300
            and bool(re.search(r"targets:\s+verified against the official list", plt)),
            cells_400_per_target=rj.get("prep_cells_per_pert") == 400 and bool(re.search(r"cells:\s+360000\b", plt)),
            genes_18533=rj.get("prep_gene_dim") == 18533 and n_genes == 18533
            and bool(re.search(r"genes:\s+18533\b", plt)),
            mock_only_true=meta.get("mock_only") is True, submission_allowed_false=meta.get("submission_allowed") is False,
            mapping_DA_EB_FC=meta.get("source_context_mapping") == {"D": "A", "E": "B", "F": "C"},
            prep_inputs_unchanged=all(sha(pin / n) == s for n, s in (audit.get("prep_inputs_sha256") or {}).items()),
            dry_run_log_unchanged=res["dry_run"]["log_sha256"] == audit.get("dry_run_log_sha256"))
    res["checks"] = checks
    ok = all(checks.values())
    res["j_status"] = "YELLOW_PASS_RESOURCE_INTENSIVE" if ok else "FAIL_LOCAL_RESOURCE_LIMIT_OR_ENVIRONMENT"
    res["mock_def_full_rehearsal"] = "passed_yellow" if ok else "failed_at_j"
    if ok:
        res["local_prep_attempts_completed"] = True
    else:
        res["local_prep_attempts_exhausted"] = True
    res["fourth_local_attempt_forbidden"] = True
    res["memory"] = dict(peak_rss_gib=w.get("peak_rss_gib"), peak_cgroup_memory_gib=w.get("peak_mem_gib"),
                         peak_cgroup_swap_gib=w.get("peak_swap_scope_gib"),
                         peak_system_swap_used_gib=w.get("peak_sys_swap_used_gib"),
                         min_swap_free_gib=w.get("min_swap_free_gib"), min_mem_available_gib=w.get("min_mem_available_gib"),
                         mem_available_lt1_seconds=w.get("mem_available_lt1_seconds"), psi_peak=w.get("psi_peak"),
                         psi_full_avg60_ge50_longest_s=w.get("psi_full60_ge50_longest_s"),
                         cgroup_cpu_usage_s=w.get("cgroup_cpu_usage_s"), process_tree=w.get("cumulative_tree"))
    res["elapsed"] = dict(started=w.get("started"), finished=w.get("finished"), wall_s=w.get("elapsed_wall_s"),
                          monotonic_s=w.get("elapsed_monotonic_s"))
    jr = REP / "j_attempt3_result.json"
    jr.write_text(json.dumps(res, indent=1, default=str))
    jr_sha = sha(jr)
    md = [f"# J full prep attempt 3 ({A3})", "", f"**{res['j_status']}** — mock_def_full_rehearsal: "
          f"{res['mock_def_full_rehearsal']} (mock only; never submitted, never uploaded)", "",
          f"- result json `reports/mock_def/j_attempt3_result.json` sha256 `{jr_sha}`",
          f"- watchdog `{EXPECT['watchdog_sha256']}` (attempt-2 watchdog, rules and thresholds unchanged)",
          f"- dry-run accepted from the previous attempt: log sha256 `{res['dry_run']['log_sha256']}`, rc 0, targets "
          f"verified {res['dry_run']['target_verification']}",
          f"- elapsed {res['elapsed']}", f"- wrapper rc {res['wrapper_rc']}; prep scope {prep_rows[:1]}",
          f"- watchdog stops {res['watchdog_stops']}; observed {[o['code'] for o in res['observed'] or []]}",
          f"- memory {res['memory']}"]
    if res.get("vcc_sha256"):
        md += [f"- .vcc `{res['vcc']}` {res['vcc_bytes']} bytes, sha256 `{res['vcc_sha256']}`",
               f"- mock metadata {res['mock_metadata']}"]
    md += ["", "| check | result |", "|---|---|"] + [f"| {k} | {'PASS' if v else 'FAIL'} |" for k, v in checks.items()]
    (REP / "j_attempt3_result.md").write_text("\n".join(md) + "\n")
    st = json.loads(STATE.read_text())               # the wrapper has exited; nothing else writes the state
    st["j_status"] = res["j_status"]
    st["mock_def_full_rehearsal"] = res["mock_def_full_rehearsal"]
    st["fourth_local_attempt_forbidden"] = True
    if ok:
        st["local_prep_attempts_completed"] = True
        st["verdict"] = "passed_yellow"
        st["state_label"] = "COMPLETE_MOCK_ONLY"
    else:
        st["local_prep_attempts_exhausted"] = True
    st["j_attempt3_result"] = dict(path="reports/mock_def/j_attempt3_result.json", sha256=jr_sha,
                                   md_sha256=sha(REP / "j_attempt3_result.md"), j_status=res["j_status"],
                                   failed=[k for k, v in checks.items() if not v])
    STATE.write_text(json.dumps(st, indent=1, default=str))
    return res, jr_sha


def main():
    precheck_only = "--precheck-only" in sys.argv
    A3D.mkdir(parents=True, exist_ok=True)
    if CONSUMED.exists():
        print("refused: attempt-3 approval already consumed; a fourth local attempt is forbidden")
        return 1
    m, wd_sha = load_watchdog()
    if m is None:
        print(f"refused: watchdog sha256 {wd_sha} != approved {EXPECT['watchdog_sha256']}")
        return 1
    bad_thr = {k: (getattr(m, k), v) for k, v in THRESHOLDS.items() if getattr(m, k) != v}
    if bad_thr:
        print(f"refused: watchdog thresholds differ {bad_thr}")
        return 1
    m.A2, m.A2D, m.A2REC, m.a2 = A3, A3D, REC, {}          # identifiers only; rules / thresholds untouched
    rec = m.a2
    rec.update(attempt_id=A3, mode="precheck_only" if precheck_only else "attempt", started=now(),
               watchdog=dict(path=str(WD.relative_to(R)), sha256=wd_sha, thresholds=THRESHOLDS,
                             module_overrides=dict(A2=A3, A2D=str(A3D.relative_to(R)), A2REC=str(REC.relative_to(R)))),
               wrapper=dict(path=str((A3D / "j_prep_only.py").relative_to(R)), sha256=sha(A3D / "j_prep_only.py"),
                            label=LABEL))
    if precheck_only:
        m.A2REC = A3D / "j_attempt3_precheck_record.json"
    m.a2_save()
    m.log(f"A3: {A3} pre-checks ({'precheck only' if precheck_only else 'attempt'})")
    pre, audit = prechecks(m, ".precheck_only" if precheck_only else "")
    rec["precheck"] = dict(verdict=pre["verdict"], failed=pre["failed"], record=str(pre["path"].relative_to(R)),
                           sha256=sha(pre["path"]))
    m.a2_save()
    m.log(f"A3: pre-checks {pre['verdict']} failed={pre['failed']}")
    if precheck_only or pre["verdict"] != "PASS":
        rec.update(status="PRECHECK_ONLY" if precheck_only else "STOPPED_BEFORE_START", finished=now())
        m.a2_save()
        return 0 if pre["verdict"] == "PASS" else 1
    # ---- consume the single-use approval atomically, right before the start
    try:
        os.rename(APPROVAL, CONSUMED)
    except FileNotFoundError:
        rec.update(status="STOPPED_BEFORE_START", message="approval missing or already consumed", finished=now())
        m.a2_save()
        return 1
    with open(CONSUMED, "a") as f:
        f.write(f"consumed_at: \"{now()}\"\nconsumed_by_pid: {os.getpid()}\n")
    rec["approval_consumed"] = dict(at=now(), record=str(CONSUMED.relative_to(R)), sha256=sha(CONSUMED))
    # ---- attempt 2's in-place logs would be overwritten by the identical prep command: move them aside
    moved = {}
    for src, name in ((RUN / "mock_only" / "prediction.vcc.prep.log", "prediction.vcc.prep.log"),
                      (RUN / "logs" / "prep.log", "prep.log")):
        if src.exists():
            dst = src.with_name(src.name + ".j_attempt2_stopped")
            if dst.exists():
                raise SystemExit(f"refusing to overwrite {dst}")
            s0 = sha(src)
            os.rename(src, dst)
            moved[str(src.relative_to(R))] = dict(to=str(dst.relative_to(R)), sha256=s0,
                                                  equals_at_j_stop3_copy=s0 == sha(D / "at_j_stop3" / name))
    rec["previous_logs_moved_aside"] = moved
    # ---- state: STOP_WATCHDOG_AC_LOSS (attempt 2) -> READY_FOR_J_FULL_PREP_ATTEMPT3; history kept
    st = json.loads(STATE.read_text())
    before = sha(STATE)
    keep = ("verdict", "first_failing_step", "j_status", "mock_def_full_rehearsal", "local_prep_attempts_exhausted",
            "third_local_attempt_forbidden", "state_label")
    orig = {k: st.get(k) for k in keep}
    orig["J"] = st["steps"].get("J")
    st.setdefault("state_history", []).append(dict(
        at=now(), **{"from": "STOP_WATCHDOG_AC_LOSS_ATTEMPT2", "to": "READY_FOR_J_FULL_PREP_ATTEMPT3"}, attempt_id=A3,
        operator_exception=True, overrides_previous_third_attempt_forbidden=True,
        exception_reason="attempt2_stopped_by_ac_loss_not_resource_failure",
        approval_record_sha256=rec["approval_consumed"]["sha256"], precheck_sha256=rec["precheck"]["sha256"],
        watchdog_sha256=wd_sha, state_file_sha256_before=before, original=orig))
    st["state_label"] = "READY_FOR_J_FULL_PREP_ATTEMPT3"
    st["verdict"] = "in_progress"
    st.pop("first_failing_step", None)
    st["steps"]["J"] = dict(status="FULL_PREP_ATTEMPT3_APPROVED", attempt_id=A3, at=now(),
                            dry_run_status="accepted_from_previous_attempt", original=orig["J"])
    STATE.write_text(json.dumps(st, indent=1, default=str))
    rec["state_transition"] = dict(before=before, after=sha(STATE))
    rec["dry_run_status"] = "accepted_from_previous_attempt"
    m.a2_save()
    m.log(f"A3: approval consumed; full prep under the unchanged watchdog")
    try:
        w = m.a2_watch()
    except Exception as e:  # noqa: BLE001 -- never leave a prep running unwatched
        m.log(f"A3: WATCHDOG ERROR {e!r}; stopping the prep scope")
        for p in list(m.APP.glob("vcc-mock-def-full-prep-*.scope")) + list(m.APP.glob("vcc-mockdef-J-prep-attempt2-3-*.scope")):
            subprocess.run(["systemctl", "--user", "stop", p.name])
        w = dict(error=repr(e), stops=[dict(code="WATCHDOG_ERROR", message=repr(e))], observed=[])
        rec["watch"] = w
        m.a2_save()
    res, jr_sha = judge(m, w, audit, pre)
    rec["j_result"] = dict(path="reports/mock_def/j_attempt3_result.json", sha256=jr_sha, j_status=res["j_status"],
                           failed=[k for k, v in res["checks"].items() if not v])
    rec.update(status="DONE" if res["j_status"].startswith("YELLOW_PASS") else "STOPPED", finished=now())
    m.a2_save()
    m.log(f"A3: {res['j_status']} failed={rec['j_result']['failed']} (no L report / commit / tag; never submitted)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
