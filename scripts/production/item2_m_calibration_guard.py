"""Item 2b guard report: the final m comes only from a verified per-context calibration, and every unresolved m
STOPs. No final render, no prep: the renders here are a small mock (two mock final contexts, a 30-target subset, real
frozen D rows and validation controls; everything it writes lives in a temporary directory on the data disk and
is deleted) and a first-5-target validation check.

  1 config         render.m_default and m_rule gone; m_initial_guess_for_mock_only; m_policy as specified
  2 code scan      no m_default use and no toki315 A/B/C m literal on the final path
  3 STOP matrix    every STOP condition of instruction G, exercised against vcc2026.production.m_policy
  4 mock, unresolved m (config without m_policy; final spec carrying A/B/C m): preflight FAIL M_POLICY, runner
                   stops before dmat, render_contexts exits 5 before any heavy import / part
  5 mock, calibrate_b_claim with the real config: per-context calibration artifact (control / D hashes, seeds,
                   params, B and claim at m=1, derived m, rendered B / claim / ratio, artifact SHA), verified;
                   outcome reported as is (accepted in window, or the policy STOP that applied)
  6 validation fixed explicit m (toki315 reproduction path): first 5 targets per context, rows identical to toki315

Outputs: reports/item2_m_calibration_guard.{md,json}. Exit 0 = PASS.
Usage: python scripts/production/item2_m_calibration_guard.py
"""
from __future__ import annotations

import inspect
import json
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "production"))

OUT = ROOT / "reports"
LOCK = ROOT / "baselines" / "toki315" / "baseline_artifacts.lock.json"
MOCK_REL = "data/interim/_item2b_guard_mock"
N_MOCK_TARGETS = 30
FIRST_N = 5


def run(argv, **kw):
    t0 = time.time()
    p = subprocess.run([str(a) for a in argv], capture_output=True, text=True, cwd=ROOT, **kw)
    return p.returncode, p.stdout + p.stderr, round(time.time() - t0, 1)


def stop_matrix(mpol, cfg, mock_spec_fn, tmp: Path) -> list[dict]:
    rc, mp = cfg["render"], mpol.check_policy_config(cfg["render"])
    rows = []

    def expect_stop(name, fn):
        try:
            fn()
            rows.append(dict(condition=name, expected="STOP", observed="no stop"))
        except mpol.MPolicyStop as e:
            rows.append(dict(condition=name, expected="STOP", observed="STOP", message=str(e)[:200]))

    good = dict(context_id="D", spec_sha256="s", control_sha256="c", cpm_d_sha256="x", pb_d_sha256="y",
                params={k: mp[k] for k in ("calibration_m", "target_ratio", "accepted_min", "accepted_max", "m_cap")},
                B_at_calibration_m=0.1, claim_at_calibration_m=0.25)
    good["derived_m"] = mpol.derive_m(0.1, 0.25, mp)[1]
    art = tmp / "calibration_D.json"
    mpol.write_artifact(art, good)
    ver = dict(context_id="D", spec_sha256="s", control_sha256="c", cpm_d_sha256="x", pb_d_sha256="y", mp=mp)
    expect_stop("m unresolved: B NaN", lambda: mpol.derive_m(float("nan"), 0.25, mp))
    expect_stop("m unresolved: claim 0", lambda: mpol.derive_m(0.1, 0.0, mp))
    expect_stop("m unresolved: B Inf", lambda: mpol.derive_m(float("inf"), 0.25, mp))
    expect_stop("m <= 0: B negative", lambda: mpol.derive_m(-0.1, 0.25, mp))
    expect_stop("derived m above m_cap (no clamping)", lambda: mpol.derive_m(0.01, 0.25, mp))
    expect_stop("calibration artifact missing", lambda: mpol.load_and_verify(tmp / "calibration_E.json", **dict(ver, context_id="E")))
    expect_stop("control hash mismatch", lambda: mpol.load_and_verify(art, **dict(ver, control_sha256="other")))
    expect_stop("CPM D hash mismatch", lambda: mpol.load_and_verify(art, **dict(ver, cpm_d_sha256="other")))
    expect_stop("PB D hash mismatch", lambda: mpol.load_and_verify(art, **dict(ver, pb_d_sha256="other")))
    expect_stop("spec (input) hash mismatch", lambda: mpol.load_and_verify(art, **dict(ver, spec_sha256="other")))
    expect_stop("cross-context artifact reference", lambda: mpol.load_and_verify(art, **dict(ver, context_id="E")))
    t = json.loads(art.read_text())
    t["body"]["derived_m"] = 1.6
    (tmp / "tampered.json").write_text(json.dumps(t))
    expect_stop("artifact edited (SHA mismatch)", lambda: mpol.load_and_verify(tmp / "tampered.json", **ver))
    mpol.write_artifact(tmp / "fallback.json", dict(good, derived_m=rc["m_initial_guess_for_mock_only"]))
    expect_stop("fallback / mock guess as final m (m not from calibration)", lambda: mpol.load_and_verify(tmp / "fallback.json", **ver))
    expect_stop("config render.m_default present (fallback source)", lambda: mpol.resolve_mode(mock_spec_fn(), dict(rc, m_default=1.6), True))
    expect_stop("no m_policy -> would need a fallback", lambda: mpol.resolve_mode(mock_spec_fn(), {k: v for k, v in rc.items() if k != "m_policy"}, True))
    expect_stop("mock initial guess on a full panel", lambda: mpol.resolve_mode(mock_spec_fn(), {k: v for k, v in rc.items() if k != "m_policy"}, True))
    expect_stop("final spec carrying toki315 A/B/C m", lambda: mpol.resolve_mode(mock_spec_fn(m_initial={"D": 1.54, "E": 1.595, "F": 1.6607}), rc, True))
    expect_stop("final B/claim 0.9399 (< accepted_min)", lambda: mpol.check_rendered(0.9399, mp))
    expect_stop("final B/claim 0.9601 (> accepted_max)", lambda: mpol.check_rendered(0.9601, mp))
    expect_stop("final B/claim NaN", lambda: mpol.check_rendered(float("nan"), mp))
    expect_stop("render key without calibration SHA", lambda: mpol.check_render_key({}, mpol.CALIBRATE, "abc"))
    expect_stop("render key with another calibration SHA", lambda: mpol.check_render_key({"calibration_artifact_sha256": "x"}, mpol.CALIBRATE, "abc"))
    return rows


def main() -> int:
    import anndata as ad
    import scipy.sparse as sp
    import run_pipeline as rp
    from vcc2026.production import m_policy as mpol
    from vcc2026.production.adapters import mock_final_spec, validation_abc_spec
    from vcc2026.production.adapters.mock_final import FINAL_PROFILE
    from vcc2026.production.preflight import run_preflight
    from vcc2026.production.spec import sha256_file
    from validation_compat import BASE_PRED

    cfg_path = ROOT / "configs" / "production.yaml"
    cfg = yaml.safe_load(cfg_path.read_text())
    lock = json.loads(LOCK.read_text())
    res = dict(config_sha256=sha256_file(cfg_path), lock_sha256=sha256_file(LOCK), checks={})
    C = res["checks"]
    # 1 config
    rcfg = cfg["render"]
    res["config"] = dict(m_default_present="m_default" in rcfg, m_rule_present="m_rule" in rcfg,
                         m_initial_guess_for_mock_only=rcfg.get("m_initial_guess_for_mock_only"), m_policy=rcfg.get("m_policy"))
    mp = mpol.check_policy_config(rcfg)
    C["config_m_default_removed_and_renamed"] = not res["config"]["m_default_present"] and not res["config"]["m_rule_present"] \
        and res["config"]["m_initial_guess_for_mock_only"] == 1.6
    C["config_m_policy_as_specified"] = (mp["mode"], mp["target_ratio"], mp["accepted_min"], mp["accepted_max"]) == \
        ("calibrate_b_claim", 0.95, 0.94, 0.96)
    # 2 code scan (final path)
    import render_contexts as rcm
    from vcc2026.production import cache, preflight, neighbor_policy
    from vcc2026.production.adapters import mock_final, official_final
    srcs = {m.__name__: inspect.getsource(m) for m in (rcm, rp, preflight, cache, neighbor_policy, mock_final, official_final, mpol)}
    m_default_uses = {n: [l.strip() for l in s.splitlines() if "m_default" in l and not l.strip().startswith(("#", '"', "'"))]
                      for n, s in srcs.items()}
    m_default_uses = {n: v for n, v in m_default_uses.items() if v}
    abc_m = {n: re.findall(r"\b1\.54\b|\b1\.595\b|\b1\.6607\b", s) for n, s in srcs.items()}
    abc_m = {n: v for n, v in abc_m.items() if v}
    res["code_scan"] = dict(m_default_lines=m_default_uses, toki315_m_literals=abc_m)
    C["code_m_default_only_in_stop_guard"] = set(m_default_uses) <= {"vcc2026.production.m_policy"} and all(
        "MPolicyStop" in l or "in render_cfg" in l for l in m_default_uses.get("vcc2026.production.m_policy", []))
    C["code_no_toki315_m_on_final_path"] = not abc_m

    val = validation_abc_spec(ROOT)
    genes = val.genes
    panel = list(val.contexts[0].targets)

    def mock_spec(contexts=None, **profile_over):
        contexts = contexts or [dict(context_id=c, control_file=f"{MOCK_REL}/none_{c}.h5ad", control_sha256="0" * 64,
                                     targets=panel[:3], output_cells=400) for c in ("D", "E", "F")]
        return mock_final_spec(ROOT, genes, contexts, profile=dict(FINAL_PROFILE, **profile_over), hash_controls=False)

    with tempfile.TemporaryDirectory(dir=ROOT / "data" / "interim", prefix="_item2b_guard_tmp_") as td:
        tmp = Path(td)
        # 3 STOP matrix
        res["stop_matrix"] = stop_matrix(mpol, cfg, mock_spec, tmp)
        C["stop_matrix_all_stop"] = all(r["observed"] == "STOP" for r in res["stop_matrix"])

        # mock contexts: D <- context A control + frozen A D rows, E <- context B control + B D under the uniform
        # policy (the locked 2026-10-05 capped file, byte-identical to the item 2a uniform result)
        mock_dir = ROOT / MOCK_REL
        mock_dir.mkdir(parents=True, exist_ok=True)
        (mock_dir / "rows.json").write_text(json.dumps(panel))
        src = {"D": ("A", lock["frozen_cpm_render_D"]["A"]["path"], lock["frozen_pb_render_D"]["A"]["path"]),
               "E": ("B", lock["not_used_by_toki315_render"]["cpm_prom_nb50_B_C"]["B"]["path"], lock["frozen_pb_render_D"]["B"]["path"])}
        ctxs = [dict(context_id=m, control_file=f"data/external/vcc_2026_controls/context_{v[0]}.h5ad",
                     targets=panel[:N_MOCK_TARGETS], output_cells=400) for m, v in src.items()]
        mspec = mock_final_spec(ROOT, genes, ctxs)
        art = {m: dict(d_cpm=v[1], d_cpm_rows=str(mock_dir / "rows.json"), d_pb=v[2], d_pb_rows=str(mock_dir / "rows.json"))
               for m, v in src.items()}
        sp_path, art_path = tmp / "mock_spec.json", tmp / "art.json"
        mspec.save(sp_path)
        art_path.write_text(json.dumps(art))
        render_py = ROOT / "scripts" / "production" / "render_contexts.py"

        # 4 unresolved m -> STOP before any heavy build
        bad_cfg = {k: v for k, v in cfg.items()}
        bad_cfg["render"] = {k: v for k, v in rcfg.items() if k != "m_policy"}
        bad_cfg_path = tmp / "bad_config.yaml"
        bad_cfg_path.write_text(yaml.safe_dump(bad_cfg))
        pf = run_preflight(ROOT, mspec, bad_cfg, tmp / "pf_bad")
        abcm = mock_final_spec(ROOT, genes, ctxs, profile=dict(FINAL_PROFILE, m_initial={"D": 1.54, "E": 1.595}))
        pf2 = run_preflight(ROOT, abcm, cfg, tmp / "pf_abcm")
        run_id = "_item2b_guard_runner"
        runner = rp.Runner(ROOT, sp_path, bad_cfg_path, run_id)
        rrc = runner.run(["preflight", "dmat_cpm"])
        man = json.loads(runner.manifest_path.read_text())
        dmat_job = (runner.run_dir / "dmat_cpm_job.json").exists()
        shutil.rmtree(runner.run_dir, ignore_errors=True)
        bad_run = tmp / "render_bad"
        rc5, log5, sec5 = run([rp.PY_CE, render_py, "--root", ROOT, "--spec", sp_path, "--config", bad_cfg_path,
                               "--artifacts", art_path, "--run-dir", bad_run])
        res["unresolved_m"] = dict(
            preflight_verdict=pf["verdict"], preflight_codes=[p["code"] for p in pf["problems"]],
            heavy_build_ready=pf["heavy_build_ready"],
            preflight_abc_m_verdict=pf2["verdict"], preflight_abc_m_codes=[p["code"] for p in pf2["problems"]],
            runner_rc=rrc, runner_status=man.get("status"), runner_stages_started=list(man.get("stages", {})),
            dmat_job_written=dmat_job, render_exit=rc5, render_seconds=sec5, render_message=log5.strip().splitlines()[-1:],
            render_parts=sorted(p.name for p in bad_run.glob("part_*")) if bad_run.exists() else [])
        u = res["unresolved_m"]
        C["mock_unresolved_m_preflight_fail"] = u["preflight_verdict"] == "FAIL" and "M_POLICY" in u["preflight_codes"] \
            and not u["heavy_build_ready"] and "M_POLICY" in u["preflight_abc_m_codes"]
        C["mock_unresolved_m_runner_stops_before_dmat"] = u["runner_rc"] != 0 and "dmat_cpm" not in u["runner_stages_started"] \
            and not u["dmat_job_written"]
        C["mock_unresolved_m_render_exit5_no_part"] = u["render_exit"] == 5 and not u["render_parts"]

        # 5 calibrate_b_claim with the real config (mock contexts, 30-target subset)
        cal_run = tmp / "render_cal"
        rc0, log0, sec0 = run([rp.PY_CE, render_py, "--root", ROOT, "--spec", sp_path, "--config", cfg_path,
                               "--artifacts", art_path, "--run-dir", cal_run])
        per = {}
        for c in mspec.context_ids:
            cp = cal_run / f"calibration_{c}.json"
            if not cp.exists():
                per[c] = dict(calibration_artifact="not written (context not reached or STOP before it)")
                continue
            body = json.loads(cp.read_text())["body"]
            cs = mspec.context(c)
            try:
                m, sha, _ = mpol.load_and_verify(cp, c, mspec.spec_sha256, cs.control_sha256, sha256_file(Path(art[c]["d_cpm"])),
                                                 sha256_file(Path(art[c]["d_pb"])), mp)
                verified = True
            except mpol.MPolicyStop as e:
                m, sha, verified = None, str(e), False
            rp_ = cal_run / f"calibration_{c}.result.json"
            result = json.loads(rp_.read_text()) if rp_.exists() else None
            key_p = cal_run / f"part_{c}.render_key.json"
            key = json.loads(key_p.read_text())["key"] if key_p.exists() else None
            per[c] = dict(control_input_sha256=body["control_sha256"], cpm_d_sha256=body["cpm_d_sha256"], pb_d_sha256=body["pb_d_sha256"],
                          calibration_seed=body["calibration_seed"], calibration_params=body["params"],
                          B_at_m1=body["B_at_calibration_m"], claim_at_m1=body["claim_at_calibration_m"],
                          ratio_at_m1=body["ratio_at_calibration_m"], derived_m=body["derived_m"],
                          rendered_B=result and result["rendered_B"], rendered_claim=result and result["rendered_claim"],
                          rendered_b_over_claim=result and result["rendered_b_over_claim"],
                          final_render_seeds_equal_calibration=result and result["final_render_seeds_equal_calibration"],
                          calibration_artifact_sha256=sha if verified else None, artifact_verified=verified,
                          render_key_calibration_sha=key and key.get("calibration_artifact_sha256"),
                          part_written=(cal_run / f"part_{c}.h5ad").exists())
        res["calibrate_mock"] = dict(exit=rc0, seconds=sec0, tail=log0.strip().splitlines()[-4:], contexts=per,
                                     prediction_written=(cal_run / "prediction.h5ad").exists())
        ok = rc0 in (0, 2, 5)          # accepted / gate failure / policy STOP; anything else (crash) is a FAIL
        for c, d in per.items():
            if "artifact_verified" not in d:
                continue
            ok &= d["artifact_verified"]
            if d["part_written"]:      # accepted: inside the window, key carries the artifact SHA, same seeds
                ok &= mp["accepted_min"] <= d["rendered_b_over_claim"] <= mp["accepted_max"] and \
                    d["render_key_calibration_sha"] == d["calibration_artifact_sha256"] and d["final_render_seeds_equal_calibration"]
        if rc0 == 5:                   # a STOP must name a policy reason
            ok &= "M_POLICY STOP" in log0
        C["calibrate_mock_follows_policy"] = bool(ok)
        res["calibrate_mock"]["artifact_demonstrated"] = any(d.get("artifact_verified") for d in per.values())
        shutil.rmtree(mock_dir, ignore_errors=True)

        # 6 validation fixed explicit m: first-5 rows identical to toki315 (frozen locked D)
        vdir = tmp / "val_first_n"
        vdir.mkdir()
        (vdir / "rows.json").write_text(json.dumps(panel))
        vart = {c: dict(d_cpm=lock["frozen_cpm_render_D"][c]["path"], d_cpm_rows=str(vdir / "rows.json"),
                        d_pb=lock["frozen_pb_render_D"][c]["path"], d_pb_rows=str(vdir / "rows.json")) for c in val.context_ids}
        (vdir / "art.json").write_text(json.dumps(vart))
        val.save(vdir / "spec.json")
        rcv, logv, secv = run([rp.PY_CE, render_py, "--root", ROOT, "--spec", vdir / "spec.json", "--config", cfg_path,
                               "--artifacts", vdir / "art.json", "--run-dir", vdir, "--first-n", FIRST_N, "--fixed-m"])
        vr = {}
        base = ad.read_h5ad(BASE_PRED, backed="r")
        n_per = sum(val.contexts[0].output_cells.values())
        for k, cs in enumerate(val.contexts):
            pth = vdir / f"part_{cs.context_id}.h5ad"
            if not pth.exists():
                vr[cs.context_id] = dict(rows_identical=False, note="part missing")
                continue
            part = ad.read_h5ad(pth)
            b = base[k * n_per: k * n_per + part.n_obs]
            diff = int((sp.csr_matrix(b.X) != sp.csr_matrix(part.X)).nnz)
            met = json.loads((vdir / f"part_{cs.context_id}.metrics.json").read_text())
            vr[cs.context_id] = dict(rows=int(part.n_obs), differing_entries=diff, rows_identical=diff == 0,
                                     m_mode=met["m_mode"], m=met["final"]["m"])
        base.file.close()
        res["validation_fixed_m"] = dict(exit=rcv, seconds=secv, first_n=FIRST_N, per_context=vr)
        C["validation_fixed_m_rows_identical_toki315"] = rcv == 0 and all(
            v["rows_identical"] and v.get("m_mode") == mpol.FIXED_VALIDATION and v["m"] == val.profile["m_initial"][c]
            for c, v in vr.items())

    res["verdict"] = "PASS" if all(C.values()) else "FAIL"
    (OUT / "item2_m_calibration_guard.json").write_text(json.dumps(res, indent=1, default=str))
    write_md(res)
    print(f"verdict {res['verdict']}", flush=True)
    for k, v in C.items():
        print(f"  {'ok  ' if v else 'FAIL'} {k}", flush=True)
    return 0 if res["verdict"] == "PASS" else 1


def write_md(r: dict) -> None:
    L = ["# Item 2b: m calibration guard (calibrate_b_claim)", "", f"verdict: **{r['verdict']}**", "",
         f"Config `{r['config_sha256']}`: m_default present {r['config']['m_default_present']}, m_rule present "
         f"{r['config']['m_rule_present']}, m_initial_guess_for_mock_only {r['config']['m_initial_guess_for_mock_only']}, "
         f"m_policy `{json.dumps(r['config']['m_policy'])}`.", "",
         f"Code scan (final path): m_default lines {json.dumps(r['code_scan']['m_default_lines'])}; toki315 m literals "
         f"{json.dumps(r['code_scan']['toki315_m_literals'])}.", "", "## STOP matrix", "", "| condition | expected | observed |", "|---|---|---|"]
    for x in r["stop_matrix"]:
        L.append(f"| {x['condition']} | {x['expected']} | {x['observed']} |")
    u = r["unresolved_m"]
    L += ["", "## Mock final with unresolved m (config without m_policy)", "",
          f"- preflight {u['preflight_verdict']} {u['preflight_codes']}, heavy_build_ready {u['heavy_build_ready']}; final spec "
          f"carrying A/B/C m: {u['preflight_abc_m_verdict']} {u['preflight_abc_m_codes']}",
          f"- runner: rc {u['runner_rc']}, status `{u['runner_status']}`, stages started {u['runner_stages_started']}, "
          f"dmat job written {u['dmat_job_written']}",
          f"- render_contexts: exit {u['render_exit']} in {u['render_seconds']} s, parts {u['render_parts']}; `{u['render_message']}`",
          "", "## calibrate_b_claim on a mock (2 contexts x 30 targets, real frozen D rows, validation controls)", "",
          f"exit {r['calibrate_mock']['exit']} in {r['calibrate_mock']['seconds']} s; prediction written "
          f"{r['calibrate_mock']['prediction_written']}; tail `{r['calibrate_mock']['tail']}`", "",
          "| context | control | CPM D | PB D | seeds (rows, sha) | B at m=1 | claim at m=1 | ratio | derived m | rendered B | rendered claim | rendered B/claim | artifact SHA | verified | key has SHA | part |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for c, d in r["calibrate_mock"]["contexts"].items():
        if "artifact_verified" not in d:
            L.append(f"| {c} | {d['calibration_artifact']} |")
            continue
        f = lambda x: "-" if x is None else (f"{x:.6f}" if isinstance(x, float) else str(x))  # noqa: E731
        s = d["calibration_seed"]
        L.append(f"| {c} | `{d['control_input_sha256'][:12]}` | `{d['cpm_d_sha256'][:12]}` | `{d['pb_d_sha256'][:12]}` | "
                 f"{s['n_seed_rows']}, `{s['seed_rows_sha256'][:12]}` | {f(d['B_at_m1'])} | {f(d['claim_at_m1'])} | {f(d['ratio_at_m1'])} | "
                 f"{f(d['derived_m'])} | {f(d['rendered_B'])} | {f(d['rendered_claim'])} | {f(d['rendered_b_over_claim'])} | "
                 f"`{(d['calibration_artifact_sha256'] or '-')[:12]}` | {d['artifact_verified']} | "
                 f"{d['render_key_calibration_sha'] == d['calibration_artifact_sha256'] if d['render_key_calibration_sha'] else '-'} | {d['part_written']} |")
    L += ["", "Calibration params per context: " + json.dumps(next((d["calibration_params"] for d in r["calibrate_mock"]["contexts"].values()
                                                                   if "calibration_params" in d), {})),
          "", "## Validation fixed explicit m (toki315 path), first targets per context", "",
          f"exit {r['validation_fixed_m']['exit']} in {r['validation_fixed_m']['seconds']} s"]
    for c, v in r["validation_fixed_m"]["per_context"].items():
        L.append(f"- {c}: {v}")
    L += ["", "## Checks", ""] + [f"- {'PASS' if v else 'FAIL'} {k}" for k, v in r["checks"].items()]
    (OUT / "item2_m_calibration_guard.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    sys.exit(main())
