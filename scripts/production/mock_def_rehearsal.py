"""Mock D/E/F full rehearsal driver (user decision 2026-10-15). MOCK ONLY: no submit, no upload, ever.

Steps, in order, stopping at the first failing one (no automatic fix, no continuation):
  G  preflight     mock spec (adapters/mock_def_rehearsal: D<-A, E<-B, F<-C controls in place), heavy-build
                   preflight checks, pipeline preflight -> state READY_FOR_DMAT
  H1 dmat          pipeline pairs, dmat_cpm, dmat_pb, prom, nb50 from an EMPTY cache root -> READY_FOR_CALIBRATION;
                   swap peak > 4 GiB in any step STOPs
  H2 calibrate     pipeline calibrate; derived m vs the legacy validation m of the source context (diagnostic;
                   >= 10 % off STOPs before render); pipeline resolve -> READY_FOR_RENDER
  H3 render        pipeline render (m from the resolved spec only)
  H4 validate      pipeline validate -> READY_FOR_PREP
  I  resume        the same pipeline command, all stages preflight..validate, same commit / spec / cache root:
                   nothing may be recomputed or rewritten; every artifact's size, mtime and SHA-256 and the
                   semantic / block hashes and resolved spec SHA must be unchanged
  J  prep          pipeline prep_dry_run, then prep (local .vcc only, never submitted) -> COMPLETE
  L  report        reports/mock_def/*
Every pipeline invocation runs in its own systemd scope (configs/production_resources.yaml); the heavy
subprocess steps get their own scopes (--scoped). Run: nohup python scripts/production/mock_def_rehearsal.py --all
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "production"))
import run_pipeline as rp  # noqa: E402
from vcc2026.production import stage_gate as sg  # noqa: E402
from vcc2026.production.adapters import validation_abc_spec  # noqa: E402
from vcc2026.production.adapters.mock_def_rehearsal import mock_def_rehearsal_spec  # noqa: E402
from vcc2026.production.spec import NormalizedSubmissionSpec, sha256_file, structural_problems  # noqa: E402

RUN_ID = "mock_def_full"
CACHE_REL = "data/interim/production_cache/mock_def_full"
CACHE = ROOT / CACHE_REL
RUN_DIR = ROOT / "data" / "interim" / "production_runs" / RUN_ID
REP = ROOT / "reports" / "mock_def"
CFG = ROOT / "configs" / "production.yaml"
SPEC = REP / "normalized_spec.json"
STATE = REP / "rehearsal_state.json"
PIPELINE_STAGES = rp.DEFAULT_STAGES
SWAP_GREEN, SWAP_STOP = 2.0, 4.0
M_DIFF_STOP = 0.10


def now():
    return dt.datetime.now().astimezone().isoformat(timespec="seconds")


def load_state():
    return json.loads(STATE.read_text()) if STATE.exists() else dict(steps={}, resources=[], started=now())


def save_state(st):
    STATE.write_text(json.dumps(st, indent=1, default=str))


def git_head():
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "diff", "--quiet", "HEAD", "--", "src", "scripts", "configs"], cwd=ROOT).returncode
    return head, bool(dirty)


def pipeline(st, label, stages, outer_cap="23G"):
    """One pipeline invocation in its own scope; returns (rc, record)."""
    res = yaml.safe_load((ROOT / "configs" / "production_resources.yaml").read_text())
    unit = f"vcc-mockdef-{label}-{dt.datetime.now().strftime('%H%M%S')}".replace("_", "-")
    argv = ["systemd-run", "--user", "--scope", "--quiet", f"--unit={unit}", "-p", f"OOMPolicy={res['oom_policy']}",
            "-p", f"MemoryMax={outer_cap}", "-p", "MemorySwapMax=8G", "--",
            str(rp.PY_UV), "scripts/production/run_pipeline.py", "--root", str(ROOT), "--spec", str(SPEC),
            "--config", str(CFG), "--run-id", RUN_ID, "--cache-root", CACHE_REL, "--scoped", "--stages", ",".join(stages)]
    log = REP / "logs" / f"pipeline_{label}.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with open(log, "w") as f:
        f.write(f"# {now()} argv: {argv}\n")
        f.flush()
        rc = subprocess.call(argv, cwd=ROOT, stdout=f, stderr=subprocess.STDOUT)
    rec = dict(label=label, stages=stages, rc=rc, seconds=round(time.time() - t0, 1), unit=unit, log=str(log.relative_to(ROOT)),
               command=" ".join(argv[argv.index("--") + 1:]))
    rec.update(rp.Runner.scope_usage(unit))
    man = json.loads((RUN_DIR / "manifest.json").read_text())
    unmeasured = [unit] if rec.get("memory_peak_gib") is None else []
    rec["steps"] = [dict(stage=s, **{k: v for k, v in man["stages"][s].items() if k != "steps"},
                         subprocess_steps=man["stages"][s].get("steps", [])) for s in stages if s in man["stages"]]
    unmeasured += [x.get("unit") for s_ in rec["steps"] for x in s_["subprocess_steps"]
                   if x.get("unit") and x.get("memory_peak_gib") is None]
    st["resources"].append(rec)
    save_state(st)
    if unmeasured:                 # the swap / OOM stop rules need the measurement; never run blind
        stop(st, label, f"scope memory / swap usage not measurable for {unmeasured}")
    return rc, rec


def gate():
    r = rp.Runner(ROOT, SPEC, CFG, RUN_ID, cache_root=CACHE)
    return r, r.gate("rehearsal-check")


def stop(st, step, msg):
    st["steps"][step] = dict(status="FAIL", at=now(), reason=msg)
    st["verdict"] = "FAIL"
    st["first_failing_step"] = step
    save_state(st)
    print(f"STOP at {step}: {msg}", flush=True)
    sys.exit(1)


def all_swap_peaks(rec):
    peaks = [rec.get("swap_peak_gib") or 0.0]
    for s in rec.get("steps", []):
        peaks += [x.get("swap_peak_gib") or 0.0 for x in s.get("subprocess_steps", [])]
    return max(peaks)


# ---------------- G ----------------
def step_preflight(st):
    REP.mkdir(parents=True, exist_ok=True)
    if CACHE.exists() and any(CACHE.iterdir()):
        stop(st, "G", f"cache root {CACHE} is not empty; the rehearsal is a clean run")
    if RUN_DIR.exists() and any(RUN_DIR.iterdir()):
        stop(st, "G", f"run dir {RUN_DIR} is not empty")
    head, dirty = git_head()
    if dirty:
        stop(st, "G", "src/scripts/configs differ from HEAD; commit first")
    st.update(head=head, started=now())
    spec = mock_def_rehearsal_spec(ROOT)
    spec.save(SPEC)
    val = validation_abc_spec(ROOT)
    lock = json.loads((ROOT / "baselines" / "toki315" / "baseline_artifacts.lock.json").read_text())
    res_cfg = yaml.safe_load((ROOT / "configs" / "production_resources.yaml").read_text())
    cfg = yaml.safe_load(CFG.read_text())
    sp = structural_problems(spec)
    ctrl = {}
    for cs in spec.contexts:
        src = spec.extra["source_context_mapping"][cs.context_id]
        ctrl[cs.context_id] = dict(source_context=src, control_file=cs.control_file, spec_sha256=cs.control_sha256,
                                   file_sha256=sha256_file(ROOT / cs.control_file),
                                   validation_sha256=val.context(src).control_sha256,
                                   lock_sha256=lock["controls"][src]["sha256"], is_symlink_into_main=os.path.islink(
                                       ROOT / "data" / "external" / "vcc_2026_controls"))
    from vcc2026.production.cache import SOURCE_REGISTRY_FILES, source_registry_sha
    reg_sha, reg = source_registry_sha(ROOT)
    lock_src = {Path(v["path"]).resolve(): v["sha256"] for v in lock["d_builder_sources"].values()}
    reg_vs_lock = {k: (lock_src.get((ROOT / k).resolve()) == v) for k, v in reg.items() if (ROOT / k).resolve() in lock_src}
    lock_chk = subprocess.run([str(rp.PY_UV), "scripts/production/baseline_lock.py", "--check"], cwd=ROOT,
                              capture_output=True, text=True)
    est = cfg["estimates"]
    cap = {k: float(str(v["memory_max"]).rstrip("G")) for k, v in res_cfg["stages"].items() if v["memory_max"] != "none"}
    free_gb = shutil.disk_usage(ROOT).free / 2**30
    # render parts + prediction measured at 38.4 GB in the Item 1 full render; D ~1 GB; .vcc ~4 GB; prep tmp floor
    need_gb = 38.4 * 1.1 + 5 + 5 + float(cfg["prep"]["min_free_gb"])
    heavy = subprocess.run(["ps", "-eo", "rss,args", "--sort=-rss"], capture_output=True, text=True).stdout.splitlines()[1:]
    heavy = [l.strip()[:120] for l in heavy if int(l.split()[0]) > 2 * 2**20 and "python" in l]
    checks = dict(
        contexts_DEF=spec.context_ids == ["D", "E", "F"], context_count_3=len(spec.contexts) == 3,
        targets_300_each=all(len(c.targets) == 300 for c in spec.contexts),
        cells_400_each=all(set(c.output_cells.values()) == {400} for c in spec.contexts),
        genes_18533=spec.gene_axis["n_genes"] == 18533, no_structural_problems=not sp,
        no_duplicate_contexts=len(set(spec.context_ids)) == 3,
        no_duplicate_targets=all(len(set(c.targets)) == len(c.targets) for c in spec.contexts),
        no_duplicate_genes=len(set(spec.genes)) == len(spec.genes),
        targets_equal_frozen_validation=all(list(c.targets) == list(val.contexts[0].targets) for c in spec.contexts),
        gene_axis_equal_frozen_validation=spec.gene_axis["sha256"] == val.gene_axis["sha256"],
        control_hashes_match=all(v["spec_sha256"] == v["file_sha256"] == v["validation_sha256"] == v["lock_sha256"]
                                 for v in ctrl.values()),
        source_registry_matches_lock=bool(reg_vs_lock) and all(reg_vs_lock.values()),
        neighbor_policy_uniform=spec.profile["neighbor_policy"] == "uniform_cis_cap_v1",
        legacy_not_used=spec.profile["seed_policy"] == "keyed_v1" and "legacy" not in json.dumps(spec.profile),
        no_explicit_m=not spec.profile.get("m_initial"),
        mock_only_true=spec.extra.get("mock_only") is True, submit_allowed_false=spec.extra.get("submit_allowed") is False,
        peak_ram_within_cap=all(est["peak_ram_gib"][k] <= cap[k] for k in ("dmat", "render")),
        disk_sufficient=free_gb >= need_gb, no_other_heavy_process=not heavy,
        frozen_inputs_unchanged=lock_chk.returncode == 0)
    rec = dict(at=now(), head=head, spec_sha256=spec.spec_sha256, spec_path=str(SPEC.relative_to(ROOT)),
               source_context_mapping=spec.extra["source_context_mapping"], controls=ctrl,
               source_registry_sha256=reg_sha, source_registry_files=SOURCE_REGISTRY_FILES, registry_vs_lock=reg_vs_lock,
               structural_problems=sp, estimates=est, resource_caps=res_cfg, free_disk_gib=round(free_gb, 1),
               disk_needed_gib=need_gb, other_heavy_processes=heavy, baseline_lock_check=lock_chk.stdout.strip(),
               checks=checks)
    if not all(checks.values()):
        (REP / "input_preflight.json").write_text(json.dumps(rec, indent=1, default=str))
        stop(st, "G", f"heavy-build preflight checks failed: {[k for k, v in checks.items() if not v]}")
    rc, prec = pipeline(st, "G_preflight", ["preflight"])
    r, g = gate()
    rec.update(pipeline_preflight_rc=rc, state=g["state"], gate_reasons=g["reasons"],
               pipeline_preflight=json.loads((RUN_DIR / "preflight" / "final_input_preflight.json").read_text()))
    (REP / "input_preflight.json").write_text(json.dumps(rec, indent=1, default=str))
    md = ["# Mock D/E/F input preflight", "", f"state: **{g['state']}**", "", f"spec `{spec.spec_sha256}`; HEAD {head}",
          f"mapping {spec.extra['source_context_mapping']}", ""] + [f"- {'PASS' if v else 'FAIL'} {k}" for k, v in checks.items()]
    md += ["", f"gate reasons: {g['reasons']}"]
    (REP / "input_preflight.md").write_text("\n".join(md) + "\n")
    if rc != 0 or g["state"] != sg.READY_FOR_DMAT:
        stop(st, "G", f"pipeline preflight rc {rc}, state {g['state']} (expected READY_FOR_DMAT)")
    st["steps"]["G"] = dict(status="PASS", at=now(), state=g["state"], spec_sha256=spec.spec_sha256)
    save_state(st)


# ---------------- H1 ----------------
def step_dmat(st):
    # separate invocations: the in-process pairs stage (Orion arrays) never shares RAM with a D builder
    swap = 0.0
    for label, stages in (("H1_pairs", ["pairs"]), ("H1_dmat_cpm", ["dmat_cpm"]), ("H1_dmat_pb", ["dmat_pb"]),
                          ("H1_prom_nb50", ["prom", "nb50"])):
        rc, rec = pipeline(st, label, stages)
        swap = max(swap, all_swap_peaks(rec))
        sub_oom = any(x.get("oom") for s_ in rec.get("steps", []) for x in s_.get("subprocess_steps", []))
        if rc != 0 or rec.get("oom") or sub_oom:
            stop(st, "H1", f"{label} rc {rc}, oom {rec.get('oom') or sub_oom}")
        if swap > SWAP_STOP:
            stop(st, "H1", f"{label}: swap peak {swap:.2f} GiB > {SWAP_STOP} GiB")
    r, g = gate()
    if g["state"] != sg.READY_FOR_CALIBRATION:
        stop(st, "H1", f"state {g['state']} after the D build (expected READY_FOR_CALIBRATION): {g['reasons']}")
    st["steps"]["H1"] = dict(status="PASS", at=now(), state=g["state"], swap_peak_gib=swap,
                             swap_class="GREEN" if swap <= SWAP_GREEN else "YELLOW")
    save_state(st)


# ---------------- H2 ----------------
def step_calibrate(st):
    rc, rec = pipeline(st, "H2_calibrate", ["calibrate"])
    if rc != 0 or rec.get("oom"):
        stop(st, "H2", f"calibrate rc {rc}, oom {rec.get('oom')}")
    r, g = gate()
    cal = g.get("calibration") or {}
    if not cal or not all(v["ok"] for v in cal.values()):
        stop(st, "H2", f"calibration not verified: {cal}")
    spec = NormalizedSubmissionSpec.load(SPEC)
    legacy = validation_abc_spec(ROOT).profile["m_initial"]          # diagnostic only, never used as m
    diag = {}
    for c, v in cal.items():
        src = spec.extra["source_context_mapping"][c]
        diag[c] = dict(source_context=src, derived_m=v["m"], legacy_validation_m=legacy[src],
                       rel_diff=(v["m"] - legacy[src]) / legacy[src], expected_b_over_claim=v["expected_b_over_claim"])
    st["m_vs_legacy"] = diag
    save_state(st)
    big = {c: d["rel_diff"] for c, d in diag.items() if abs(d["rel_diff"]) >= M_DIFF_STOP}
    if big:
        stop(st, "H2", f"derived m differs from the legacy validation m by >= 10 % for {big}; STOP before render")
    rc, rec = pipeline(st, "H2_resolve", ["resolve"])
    r, g = gate()
    if rc != 0 or g["state"] != sg.READY_FOR_RENDER:
        stop(st, "H2", f"resolve rc {rc}, state {g['state']}: {g['reasons']}")
    st["steps"]["H2"] = dict(status="PASS", at=now(), state=g["state"],
                             resolved_spec_sha256=r.manifest.get("resolved_spec_sha256"))
    save_state(st)


# ---------------- H3 / H4 ----------------
def step_render(st):
    rc, rec = pipeline(st, "H3_render", ["render"])
    if rc != 0 or rec.get("oom"):
        stop(st, "H3", f"render rc {rc}, oom {rec.get('oom')}")
    r, g = gate()
    if not r.render_status()["ok"]:
        stop(st, "H3", f"render not complete: {r.render_status()}")
    st["steps"]["H3"] = dict(status="PASS", at=now(), state=g["state"])
    save_state(st)


def step_validate(st):
    rc, rec = pipeline(st, "H4_validate", ["validate"])
    r, g = gate()
    if rc != 0 or g["state"] != sg.READY_FOR_PREP:
        stop(st, "H4", f"validate rc {rc}, state {g['state']}: {g['reasons']}")
    v = json.loads((RUN_DIR / "output_validation.json").read_text())
    st["steps"]["H4"] = dict(status="PASS", at=now(), state=g["state"], semantic_sha256=v["semantic_sha256"])
    save_state(st)


# ---------------- I ----------------
RECORD_ONLY = ("manifest.json", "logs/", "preflight/")          # run records the preflight / manifest rewrite each run


def snapshot():
    snap = {}
    for base in (CACHE, RUN_DIR):
        for p in sorted(base.rglob("*")):
            if p.is_file():
                rel = f"{'cache' if base == CACHE else 'run'}/{p.relative_to(base)}"
                st_ = p.stat()
                snap[rel] = dict(size=st_.st_size, mtime_ns=st_.st_mtime_ns, sha256=sha256_file(p))
    return snap


def step_resume(st):
    from vcc2026.production.output_validation import scan
    before = snapshot()
    v0 = json.loads((RUN_DIR / "output_validation.json").read_text())
    rsha0 = json.loads((RUN_DIR / "resolved_submission_spec.json").read_text())["resolved_spec_sha256"]
    rc, rec = pipeline(st, "I_resume", PIPELINE_STAGES)
    after = snapshot()
    sc = scan(RUN_DIR / "prediction.h5ad")
    bh = {(b["context"], b["target"]): b["sha256"] for b in sc["blocks"]}
    import pandas as pd
    bh0 = pd.read_csv(RUN_DIR / "block_hashes.tsv", sep="\t")
    blocks_same = len(bh) == len(bh0) and all(bh[(c, t)] == h for c, t, h in zip(bh0.context, bh0.target, bh0.sha256))
    changed = sorted(k for k in set(before) | set(after) if before.get(k) != after.get(k))
    art_changed = [k for k in changed if not any(k.startswith(f"run/{x}") for x in RECORD_ONLY)]
    man = json.loads((RUN_DIR / "manifest.json").read_text())
    steps_run = [s["step"] for st_ in rec["steps"] for s in st_.get("subprocess_steps", [])]
    reused = {s["stage"]: s.get("reused") for s in rec["steps"]}
    render_log = (RUN_DIR / "logs" / "render.log").read_text() if (RUN_DIR / "logs" / "render.log").exists() else ""
    rsha1 = json.loads((RUN_DIR / "resolved_submission_spec.json").read_text())["resolved_spec_sha256"]
    res = dict(at=now(), command=rec["command"], rc=rc, seconds=rec["seconds"], stages=PIPELINE_STAGES,
               files_before=len(before), files_after=len(after), changed=changed, artifact_changed=art_changed,
               record_only_changed=[k for k in changed if k not in art_changed], subprocess_steps_run=steps_run,
               reused=reused, render_log_tail=render_log.strip().splitlines()[-6:],
               semantic_before=v0["semantic_sha256"], semantic_after=sc["semantic_sha256"], blocks_unchanged=blocks_same,
               resolved_spec_sha_before=rsha0, resolved_spec_sha_after=rsha1, final_state=man.get("state"))
    checks = dict(rc_0=rc == 0, no_artifact_changed=not art_changed,
                  d_stages_not_recomputed=not any(s.startswith("dmat") for s in steps_run)
                  and all(reused.get(s) == 3 for s in ("pairs", "dmat_cpm", "dmat_pb", "nb50"))
                  and reused.get("prom") == 6,
                  calibration_not_recreated="calibrate" not in steps_run and reused.get("calibrate") == 3,
                  resolved_spec_not_rewritten=rsha0 == rsha1 and not man["stages"]["resolve"].get("written", True),
                  render_not_recreated=render_log.count("not re-rendered") == 3 and "not rewritten" in render_log,
                  validation_reused=reused.get("validate") is True,
                  semantic_hash_unchanged=v0["semantic_sha256"] == sc["semantic_sha256"], block_hashes_unchanged=blocks_same,
                  no_stale_cache_error="StaleCache" not in Path(ROOT / rec["log"]).read_text(),
                  no_cache_metadata_rewrite=not [k for k in changed if k.startswith("cache/") and k.endswith("metadata.json")])
    res["checks"] = checks
    res["verdict"] = "PASS" if all(checks.values()) else "FAIL"
    (REP / "resume_validation.json").write_text(json.dumps(res, indent=1, default=str))
    (REP / "resume_validation.md").write_text("\n".join(
        ["# Deterministic resume check", "", f"verdict: **{res['verdict']}**; {res['seconds']} s; command `{res['command']}`", "",
         f"- files {len(before)} -> {len(after)}; artifact files changed: {art_changed or 'none'}; run records rewritten: "
         f"{res['record_only_changed']}", f"- subprocess steps executed: {steps_run or 'none'}; reuse counts {reused}",
         f"- semantic {res['semantic_before']} -> {res['semantic_after']}; blocks unchanged {blocks_same}; resolved spec "
         f"{rsha0} -> {rsha1}", ""] + [f"- {'PASS' if v else 'FAIL'} {k}" for k, v in checks.items()]) + "\n")
    if res["verdict"] != "PASS":
        stop(st, "I", f"resume check FAIL: {[k for k, v in checks.items() if not v]}")
    st["steps"]["I"] = dict(status="PASS", at=now(), seconds=rec["seconds"])
    save_state(st)


# ---------------- J ----------------
def step_prep(st):
    rc, rec = pipeline(st, "J_prep_dry_run", ["prep_dry_run"])
    r, g = gate()
    out_dir, vcc = r.prep_paths()
    dry_log = Path(f"{vcc}.dry_run.log")
    st["prep_dry_run"] = dict(rc=rc, log=str(dry_log), text=dry_log.read_text() if dry_log.exists() else None)
    save_state(st)
    if rc != 0:
        st["steps"]["J"] = dict(status="DRY_RUN_FAILED", at=now(), rc=rc)
        stop(st, "J", f"prep dry-run rc {rc} (see {dry_log}); full prep not attempted")
    rc, rec = pipeline(st, "J_prep", ["prep"])
    r, g = gate()
    prep_log = Path(f"{vcc}.prep.log")
    st["prep"] = dict(rc=rc, state=g["state"], vcc=str(vcc), log=str(prep_log),
                      text_tail=prep_log.read_text().strip().splitlines()[-40:] if prep_log.exists() else None)
    save_state(st)
    if rc != 0 or g["state"] != sg.COMPLETE:
        stop(st, "J", f"prep rc {rc}, state {g['state']} (see {prep_log})")
    st["steps"]["J"] = dict(status="PASS", at=now(), state=g["state"], vcc_sha256=Path(f"{vcc}.sha256").read_text().strip())
    save_state(st)


STEPS = dict(G=step_preflight, H1=step_dmat, H2=step_calibrate, H3=step_render, H4=step_validate, I=step_resume, J=step_prep)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--steps", default=None, help="comma-separated subset, e.g. H3,H4")
    a = ap.parse_args()
    REP.mkdir(parents=True, exist_ok=True)
    st = load_state()
    todo = list(STEPS) if a.all else a.steps.split(",")
    head0, dirty0 = git_head()
    for s in todo:
        if st["steps"].get(s, {}).get("status") == "PASS":
            continue
        head, dirty = git_head()
        if st.get("head") and (head != st["head"] or dirty):
            stop(st, s, f"HEAD changed or dirty during the rehearsal ({st['head']} -> {head}, dirty {dirty})")
        print(f"[{now()}] step {s}", flush=True)
        STEPS[s](st)
        print(f"[{now()}] step {s} PASS", flush=True)
    st["finished"] = now()
    save_state(st)
    return 0


if __name__ == "__main__":
    sys.exit(main())
