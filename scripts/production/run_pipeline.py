"""Production pipeline orchestrator, driven by a NormalizedSubmissionSpec (2026-10-14; stage gates 2026-10-15).

  preflight     vcc2026.production.preflight.run_preflight (FAIL / STOP_NONCANONICAL -> nothing else runs)
  pairs         per context: promoter (<=2 kb) pairs + Orion sign gate, 2-50 kb pairs + gate, from that context's
                own target list
  dmat_cpm      D builder, CPM side (pc 1e5)      } one stage job per side; contexts sharing a target list share
  dmat_pb       D builder, pb direction (pc 3e5)  } the target-list-level part
  prom          per context and side: promoter override
  nb50          per context: CPM-side D for render (2-50 kb cap as the spec's neighbor policy says:
                uniform_cis_cap_v1 = every context; legacy_toki315_v0 = validation-only per-context map),
                pb-side D (anti-share 0.75, norm 1.15 x CPM promoter norm, 2-50 kb cap)
  calibrate     calibrate_b_claim runs: render_contexts.py --phase calibrate (calibration_<context>.json)
  resolve       resolved_submission_spec.json from the verified calibration artifacts (written once, immutable)
  render        render_contexts.py --phase render (m only from the resolved spec in calibrate mode)
  validate      output validation of prediction.h5ad (vcc2026.production.output_validation)
  prep_dry_run  scripts/production/prep_and_submit.sh --dry-run        } not in the default stage list
  prep          scripts/production/prep_and_submit.sh (prep only)     } there is NO submit stage

Every stage first evaluates the run's state (vcc2026.production.stage_gate: READY_FOR_DMAT ->
READY_FOR_CALIBRATION -> READY_FOR_RENDER -> READY_FOR_PREP -> COMPLETE) from what exists on disk and verifies,
and refuses to run unless that state allows it (StageGateStop -> exit 6). An unresolved m does not block the D
stages; an unusable m policy configuration, a disallowed neighbor policy or an invalid calibration artifact is a
FAIL for every stage. Each gate decision is recorded in the run manifest.

Every intermediate is stored under <cache root>/<stage>/<cache key>/ with metadata (default cache root
data/interim/production_cache; --cache-root for a clean run); a stage reuses an artifact only when all key
components (spec, context, target list, gene axis, control, source registry, model config, neighbor policy,
neighbor table, git SHA, stage code, upstream keys) match (vcc2026.production.cache). The neighbor table SHA of
prom / nb50 is known only once the pairs artifact exists; the plan is re-resolved after the pairs stage and a stage
never runs on an unresolved key. Calibration artifacts, render parts, the concatenated prediction and the
validation report are reused on a re-run when they verify (resume), never rewritten.
A neighbor policy the spec's adapter may not select STOPs before anything runs (exit 4).
--scoped runs the heavy subprocess steps (dmat builders, calibrate, render, prep) each in its own systemd scope
with the limits of configs/production_resources.yaml and records memory / swap peaks from the journal.

Usage:
  .venv/bin/python scripts/production/run_pipeline.py --root <worktree> --spec <spec.json> \
      --config configs/production.yaml [--stages preflight,pairs,...] [--run-id ID] [--cache-root DIR] [--scoped]
      [--render-first-n N] [--fixed-m]
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import re
import resource
import subprocess
import sys
import time
from pathlib import Path

import yaml

_HERE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_HERE / "src"))
sys.path.insert(0, str(_HERE / "scripts"))
MAIN = Path(subprocess.run(["git", "rev-parse", "--path-format=absolute", "--git-common-dir"], cwd=_HERE,
                           capture_output=True, text=True, check=True).stdout.strip()).parent
PY_UV = MAIN / ".venv" / "bin" / "python"
PY_CE = MAIN / ".venv-ce" / "bin" / "python3"
ALL_STAGES = ["preflight", "pairs", "dmat_cpm", "dmat_pb", "prom", "nb50", "calibrate", "resolve", "render", "validate",
              "prep_dry_run", "prep"]
DEFAULT_STAGES = ALL_STAGES[:ALL_STAGES.index("validate") + 1]
SCOPED_STEPS = {"dmat_cpm": "dmat", "dmat_pb": "dmat", "calibrate": "render", "render": "render", "prep_dry_run": "prep",
                "prep": "prep"}

from vcc2026.production import m_policy as mpol  # noqa: E402
from vcc2026.production import resolved_spec as rsp  # noqa: E402
from vcc2026.production import stage_gate as sg  # noqa: E402
from vcc2026.production.cache import ArtifactStore, source_registry_sha, unresolved  # noqa: E402
from vcc2026.production.neighbor_policy import NeighborPolicyStop, check_spec, cpm_cap_applies  # noqa: E402
from vcc2026.production.preflight import neighbor_table_for, run_preflight, stage_components  # noqa: E402
from vcc2026.production.seeds import policy_job_block  # noqa: E402
from vcc2026.production.spec import NormalizedSubmissionSpec, sha256_file  # noqa: E402


class StageFailure(RuntimeError):
    pass


def _size_gib(txt: str) -> float:
    m = re.match(r"([\d.]+)([BKMGT]?)", txt)
    if not m:
        return float("nan")
    return float(m.group(1)) * {"": 1, "B": 1, "K": 2**10, "M": 2**20, "G": 2**30, "T": 2**40}[m.group(2)] / 2**30


class Runner:
    def __init__(self, root: Path, spec_path: Path, cfg_path: Path, run_id: str, render_first_n=None,
                 fixed_m=False, cache_root: Path | None = None, scoped: bool = False):
        self.root, self.spec_path, self.cfg_path = root, spec_path, cfg_path
        self.spec = NormalizedSubmissionSpec.load(spec_path)
        self.neighbor_policy = check_spec(self.spec)        # NeighborPolicyStop before anything is resolved
        self.cfg = yaml.safe_load(cfg_path.read_text())
        self.store = ArtifactStore(root, cache_root)
        self.run_dir = root / "data" / "interim" / "production_runs" / run_id
        self.log_dir = self.run_dir / "logs"
        self.render_first_n, self.fixed_m, self.scoped = render_first_n, fixed_m, scoped
        self.resources = yaml.safe_load((root / "configs" / "production_resources.yaml").read_text()) if scoped else None
        self.manifest_path = self.run_dir / "manifest.json"
        self.manifest = (json.loads(self.manifest_path.read_text()) if self.manifest_path.exists() else
                         dict(run_id=run_id, root=str(root), started=dt.datetime.now().isoformat(),
                              spec=str(spec_path), spec_sha256=self.spec.spec_sha256, config=str(cfg_path),
                              config_sha256=sha256_file(cfg_path), cache_root=str(self.store.base), stages={},
                              gates=[], invocations=[]))
        if self.manifest.get("spec_sha256") != self.spec.spec_sha256 or self.manifest.get("cache_root") != str(self.store.base):
            raise StageFailure(f"run {run_id} belongs to spec {self.manifest.get('spec_sha256')} / cache "
                               f"{self.manifest.get('cache_root')}; use another run id")
        self._reg = None
        self.plan = {}          # context -> {node: (stage, components, key)} resolved up front
        self.resolve_plan()

    # ---------------- helpers ----------------
    def save(self):
        self.run_dir.mkdir(parents=True, exist_ok=True)
        self.manifest_path.write_text(json.dumps(self.manifest, indent=1, ensure_ascii=False, default=str))

    @property
    def reg_sha(self):
        if self._reg is None:
            self._reg = source_registry_sha(self.root)[0]
        return self._reg

    def comps(self, cs, stage, upstream=(), neighbor_table=None):
        return stage_components(self.spec, cs, stage, self.cfg, self.root, self.reg_sha, list(upstream),
                                neighbor_table=neighbor_table)

    def resolve_plan(self):
        """Every artifact key of every context, in dependency order (pairs -> dmat(side) -> prom(side) -> nb50).
        prom / nb50 keys carry the pairs artifact's neighbor table SHA (unresolved until pairs has run)."""
        from vcc2026.production.cache import make_key
        for cs in self.spec.contexts:
            P = {}
            ntab = neighbor_table_for(self.spec, cs, self.cfg, self.root, self.reg_sha, self.store)
            def put(node, stage, upstream):
                comp = self.comps(cs, stage, upstream, neighbor_table=ntab)
                P[node] = (stage, comp, make_key(comp))
                return P[node][2]
            kp = put("pairs", "pairs", [])
            kd = {sd: put(f"dmat_{sd}", "dmat", [sd]) for sd in ("cpm", "pb")}
            kr = {sd: put(f"prom_{sd}", "prom", [sd, kd[sd], kp]) for sd in ("cpm", "pb")}
            put("nb50", "nb50", [kr["cpm"], kr["pb"], kp])
            self.plan[cs.context_id] = P
        self.manifest["plan_keys"] = {c: {n: v[2] for n, v in P.items()} for c, P in self.plan.items()}

    def node(self, cs, name):
        stage, comp, key = self.plan[cs.context_id][name]
        if unresolved(comp):
            raise StageFailure(f"{cs.context_id}/{name}: key not resolved ({unresolved(comp)}); run the pairs stage first")
        return stage, comp, key, self.store.dir_for(stage, key), self.store.check(stage, comp)

    def sh(self, name, argv, env_extra=None):
        self.log_dir.mkdir(parents=True, exist_ok=True)
        log = self.log_dir / f"{name}.log"
        env = os.environ.copy()
        env.setdefault("PYTHONUNBUFFERED", "1")
        env.update({k: str(v) for k, v in (env_extra or {}).items()})
        argv = [str(a) for a in argv]
        unit = None
        if self.scoped and name in SCOPED_STEPS:
            lim = self.resources["stages"][SCOPED_STEPS[name]]
            unit = f"vcc-{self.manifest['run_id']}-{name}-{dt.datetime.now().strftime('%H%M%S')}".replace("_", "-")
            props = ["-p", f"OOMPolicy={self.resources['oom_policy']}"]
            if lim["memory_max"] != "none":
                props += ["-p", f"MemoryMax={lim['memory_max']}", "-p", f"MemorySwapMax={lim['memory_swap_max']}"]
            argv = ["systemd-run", "--user", "--scope", "--quiet", f"--unit={unit}", *props, "--", *argv]
        t0 = time.time()
        with open(log, "w") as f:
            f.write(f"# argv: {argv}\n# env_extra: {env_extra}\n")
            f.flush()
            rc = subprocess.call(argv, cwd=self.root, env=env, stdout=f, stderr=subprocess.STDOUT)
        step = dict(step=name, rc=rc, seconds=round(time.time() - t0, 1), log=str(log), unit=unit)
        if unit:
            step.update(self.scope_usage(unit))
        self.manifest["stages"][self.current].setdefault("steps", []).append(step)
        self.save()
        if rc != 0:
            raise StageFailure(f"{name} exited {rc}; see {log}")
        if step.get("oom"):
            raise StageFailure(f"{name}: OOM kill in scope {unit}")

    @staticmethod
    def scope_usage(unit: str) -> dict:
        txt = ""
        for _ in range(20):                # the "Consumed ..." line is written when the scope stops
            # the unit type suffix is required: a bare name is looked up as <name>.service
            txt = subprocess.run(["journalctl", "--user", "-u", f"{unit}.scope", "--no-pager", "-o", "cat"],
                                 capture_output=True, text=True).stdout
            if "Consumed" in txt:
                break
            time.sleep(1)
        return Runner.parse_scope_journal(txt)

    @staticmethod
    def parse_scope_journal(txt: str) -> dict:
        """memory / swap peak (GiB) and OOM from a scope's journal; memory_peak_gib None = not measured."""
        consumed = [l for l in txt.splitlines() if "Consumed" in l]
        mem = re.search(r"([\d.]+[BKMGT]?) memory peak", consumed[-1]) if consumed else None
        swap = re.search(r"([\d.]+[BKMGT]?) memory swap peak", consumed[-1]) if consumed else None
        return dict(memory_peak_gib=_size_gib(mem.group(1)) if mem else None,
                    swap_peak_gib=(_size_gib(swap.group(1)) if swap else 0.0) if consumed else None,
                    oom=bool(re.search(r"(?i)out of memory|oom[- ]kill|oom killer", txt)),
                    journal=[l for l in txt.splitlines() if l.strip()][-3:])

    # ---------------- state ----------------
    def m_mode(self):
        return mpol.resolve_mode(self.spec, self.cfg["render"], self.render_first_n is None)

    def d_status(self) -> dict:
        out = {}
        for cs in self.spec.contexts:
            stage, comp, key = self.plan[cs.context_id]["nb50"]
            if unresolved(comp):
                out[cs.context_id] = dict(ok=False, reason="pairs not built (key unresolved)")
                continue
            chk = self.store.check("nb50", comp)
            if chk["status"] != "reusable":
                out[cs.context_id] = dict(ok=False, reason=f"nb50 {chk['status']}")
                continue
            f = chk["files"]
            out[cs.context_id] = dict(ok=True, dir=chk["dir"], cpm_d_sha256=f["D_cpm_render"]["sha256"],
                                      pb_d_sha256=f["D_pb_render"]["sha256"], rows_sha256=f["rows"]["sha256"])
        return out

    def calibration_status(self, d_status: dict, mp: dict) -> dict:
        out = {}
        for cs in self.spec.contexts:
            ctx = cs.context_id
            p = self.run_dir / f"calibration_{ctx}.json"
            if not p.exists():
                out[ctx] = dict(present=False, ok=False, reason="no calibration artifact")
                continue
            d = d_status.get(ctx, {})
            try:
                m, sha, body = mpol.load_and_verify(p, ctx, self.spec.spec_sha256, cs.control_sha256,
                                                    d.get("cpm_d_sha256"), d.get("pb_d_sha256"), mp)
                exp = body.get("expected_b_over_claim")
                if exp is None or not mp["accepted_min"] <= exp <= mp["accepted_max"]:
                    raise mpol.MPolicyStop(f"expected final B/claim {exp} outside [{mp['accepted_min']}, {mp['accepted_max']}]")
                out[ctx] = dict(present=True, ok=True, m=m, sha=sha, expected_b_over_claim=exp, reason="verified")
            except mpol.MPolicyStop as e:
                out[ctx] = dict(present=True, ok=False, reason=str(e))
        return out

    def resolved_status(self, cal: dict) -> dict | None:
        p = self.run_dir / "resolved_submission_spec.json"
        if not p.exists():
            return None
        try:
            body, sha = rsp.load_and_verify(p, self.spec)
            bad = [c for c, r in body["contexts"].items() if not cal.get(c, {}).get("ok") or
                   r["m"] != cal[c]["m"] or r["calibration_artifact_sha256"] != cal[c]["sha"]]
            if bad:
                return dict(ok=False, reason=f"resolved m / artifact SHA differ from the verified artifacts for {bad}")
            return dict(ok=True, sha=sha, reason="verified")
        except mpol.MPolicyStop as e:
            return dict(ok=False, reason=str(e))

    def render_status(self) -> dict:
        pred = self.run_dir / Path(self.spec.expected_output["path"]).name
        rec = self.run_dir / "prediction.concat.json"
        if not (pred.exists() and rec.exists() and (self.run_dir / "prediction.sha256").exists()):
            return dict(ok=False, reason="prediction not complete")
        parts = json.loads(rec.read_text())["parts_sha256"]
        if list(parts) != self.spec.context_ids:
            return dict(ok=False, reason="concat record contexts differ from the spec")
        return dict(ok=True, prediction=str(pred), prediction_sha256=json.loads(rec.read_text())["prediction_sha256"],
                    reason="concatenated")

    def validation_status(self, render: dict) -> dict | None:
        p = self.run_dir / "output_validation.json"
        if not p.exists():
            return None
        v = json.loads(p.read_text())
        if v.get("verdict") != "PASS":
            return dict(ok=False, reason=f"output validation {v.get('verdict')}")
        if v.get("prediction_sha256") != render.get("prediction_sha256") or v.get("spec_sha256") != self.spec.spec_sha256:
            return dict(ok=False, reason="output validation is for another prediction / spec")
        return dict(ok=True, reason="PASS", semantic_sha256=v.get("semantic_sha256"))

    def prep_paths(self):
        out_dir = self.run_dir / ("mock_only" if self.spec.extra.get("mock_only") else "prep")
        return out_dir, out_dir / "prediction.vcc"

    def prep_status(self) -> dict | None:
        _, vcc = self.prep_paths()
        shaf, recf = Path(f"{vcc}.sha256"), Path(f"{vcc}.record.json")
        if not (vcc.exists() and shaf.exists() and recf.exists()):
            return None
        return dict(ok=json.loads(recf.read_text()).get("vcc_sha256") == shaf.read_text().strip(), reason="prep record")

    def gate(self, stage: str | None = None) -> dict:
        pf = self.manifest.get("preflight") or {}
        inputs_ok = pf.get("verdict") == "PASS" and pf.get("heavy_build_ready", False)
        problems = [p.get("code") for p in self.manifest.get("stages", {}).get("preflight", {}).get("problems", [])]
        m_err, mode, mp = None, None, None
        try:
            mode = self.m_mode()
            mp = mpol.check_policy_config(self.cfg["render"]) if mode == mpol.CALIBRATE else None
        except mpol.MPolicyStop as e:
            m_err = str(e)
        d = self.d_status()
        cal = self.calibration_status(d, mp) if (mode == mpol.CALIBRATE and all(v["ok"] for v in d.values())) else None
        res = self.resolved_status(cal) if cal is not None else None
        ren = self.render_status()
        val = self.validation_status(ren) if ren["ok"] else None
        prep = self.prep_status() if (val and val.get("ok")) else None
        g = sg.evaluate(inputs_ok=inputs_ok, input_problems=problems, m_policy_error=m_err, m_mode=mode,
                        d_status=d, calibration=cal, resolved=res, render=ren, validation=val, prep=prep)
        g.update(stage=stage, at=dt.datetime.now().isoformat(timespec="seconds"), m_mode=mode,
                 d_status={c: {k: v for k, v in x.items() if k != "dir"} for c, x in d.items()},
                 calibration=cal, resolved=res)
        return g

    def require(self, stage: str) -> dict:
        g = self.gate(stage)
        self.manifest.setdefault("gates", []).append({k: g[k] for k in ("stage", "at", "state", "reasons")})
        self.save()
        sg.require(g, stage)
        return g

    # ---------------- stages ----------------
    def stage_preflight(self):
        res = run_preflight(self.root, self.spec, self.cfg, self.run_dir / "preflight", store=self.store)
        self.manifest["stages"]["preflight"].update(verdict=res["verdict"], heavy_build_ready=res["heavy_build_ready"],
                                                     blockers=res["blockers"], problems=res["problems"])
        self.manifest["preflight"] = dict(verdict=res["verdict"], heavy_build_ready=res["heavy_build_ready"])
        self.save()
        if res["verdict"] != "PASS":
            raise StageFailure(f"preflight {res['verdict']}: {[p['code'] for p in res['problems']]} {res['blockers']}")
        g = self.gate("preflight")
        self.manifest.setdefault("gates", []).append({k: g[k] for k in ("stage", "at", "state", "reasons")})
        self.manifest["stages"]["preflight"]["state"] = g["state"]

    def stage_pairs(self):
        self.require("pairs")
        import pandas as pd
        from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis
        from vcc2026.production import neighbors as nb
        genes = self.spec.genes
        todo = []
        for cs in self.spec.contexts:
            stage, comp, key, d, chk = self.node(cs, "pairs")
            if chk["status"] != "reusable":
                todo.append((cs, comp, d))
        self.manifest["stages"]["pairs"]["reused"] = len(self.spec.contexts) - len(todo)
        if not todo:
            return
        s2e = load_symbol_to_ensembl_reference()
        axis_pos = {g: i for i, g in enumerate(resolve_active_axis().ensembl_ids)}
        gtf_all, gtf_pc = nb.parse_gtf_all_genes(), nb.parse_gtf_protein_coding()
        arrs = nb.load_orion_arrays()
        import anndata as ad
        for cs, comp, d in todo:
            mc = self.root / (cs.neighbor_measured_control or cs.control_file)
            measured = nb.measured_by_control(ad.read_h5ad(mc).X, genes)
            prom = nb.promoter_gate(nb.promoter_pairs(cs.targets, genes, s2e, gtf_all), arrs, axis_pos)
            p50 = nb.pairs_2_50kb(cs.targets, s2e, gtf_pc, measured)
            g50 = nb.gate_2_50kb(p50, genes, s2e, arrs, axis_pos)
            d.mkdir(parents=True, exist_ok=True)
            prom.to_csv(d / "promoter_pairs_gated.csv", index=False)
            p50.to_csv(d / "pairs_2_50kb.csv", index=False)
            g50.to_csv(d / "pairs_2_50kb_gated.csv", index=False)
            self.store.write_meta("pairs", comp, {n: d / n for n in ("promoter_pairs_gated.csv", "pairs_2_50kb.csv",
                                                                     "pairs_2_50kb_gated.csv")},
                                  provenance=dict(promoter_pairs=len(prom), promoter_gate_pass=int(prom.orion_gate_pass.sum()),
                                                  pairs_2_50kb=len(p50), gated_2_50kb=int(g50.gate.sum())))
        del arrs
        self.resolve_plan()          # prom / nb50 keys now carry the neighbor table SHA
        self.save()

    def dmat_job(self, side):
        """(job path or None, todo). Writes the D builder job for every context whose D is not reusable."""
        todo = []
        for cs in self.spec.contexts:
            stage, comp, key, d, chk = self.node(cs, f"dmat_{side}")
            if chk["status"] != "reusable":
                todo.append((cs, comp, d))
        if not todo:
            return None, todo
        job = dict(genes=self.spec.genes, seed_policy=policy_job_block(self.spec),
                   result_path=str(self.run_dir / f"dmat_{side}_result.json"), contexts=[])
        for cs, comp, d in todo:
            job["contexts"].append(dict(context_id=cs.context_id, targets=list(cs.targets),
                                        target_list_sha256=cs.target_list_sha256,
                                        control_file=str(self.root / cs.control_file), output_path=str(d / "D.npy")))
        self.run_dir.mkdir(parents=True, exist_ok=True)
        jp = self.run_dir / f"dmat_{side}_job.json"
        jp.write_text(json.dumps(job))
        return jp, todo

    def _dmat(self, side):
        self.require(f"dmat_{side}")
        jp, todo = self.dmat_job(side)
        self.manifest["stages"][f"dmat_{side}"]["reused"] = len(self.spec.contexts) - len(todo)
        if jp is None:
            return
        env = {**self.cfg["dmat"]["common_env"], **self.cfg["dmat"][f"{side}_env"], "VCC_STAGE_JOB": str(jp)}
        self.sh(f"dmat_{side}", [PY_UV, "scripts/build_vcc_submission_v11_topline.py"], env)
        for cs, comp, d in todo:
            self.store.write_meta("dmat", comp, {"D": d / "D.npy", "rows": d / "D.npy.rows.json"},
                                  provenance=dict(side=side, built_by="build_vcc_submission_v11_topline.py"))

    def stage_dmat_cpm(self):
        self._dmat("cpm")

    def stage_dmat_pb(self):
        self._dmat("pb")

    def stage_prom(self):
        self.require("prom")
        import numpy as np
        import pandas as pd
        from vcc2026.production import neighbors as nb
        reused = 0
        for cs in self.spec.contexts:
            _, pcomp, _, pdir, pchk = self.node(cs, "pairs")
            self.store.validate_for_use("pairs", pcomp, pdir)
            for side in ("cpm", "pb"):
                _, dcomp, _, dd, _ = self.node(cs, f"dmat_{side}")
                self.store.validate_for_use("dmat", dcomp, dd)
                stage, comp, key, d, chk = self.node(cs, f"prom_{side}")
                if chk["status"] == "reusable":
                    reused += 1
                    continue
                D = np.load(dd / "D.npy")
                rows = json.loads((dd / "D.npy.rows.json").read_text())
                prom = pd.read_csv(pdir / "promoter_pairs_gated.csv")
                Dp, n = nb.apply_promoter_override(D, rows, prom)
                d.mkdir(parents=True, exist_ok=True)
                np.save(d / "D.npy", Dp)
                (d / "D.npy.rows.json").write_text(json.dumps(rows))
                self.store.write_meta("prom", comp, {"D": d / "D.npy", "rows": d / "D.npy.rows.json"},
                                      provenance=dict(side=side, overridden=n))
        self.manifest["stages"]["prom"]["reused"] = reused

    def stage_nb50(self):
        self.require("nb50")
        import numpy as np
        import pandas as pd
        from vcc2026.production import neighbors as nb
        reused = 0
        for cs in self.spec.contexts:
            _, pcomp, _, pdir, _ = self.node(cs, "pairs")
            _, ccomp, _, dc, _ = self.node(cs, "prom_cpm")
            _, bcomp, _, dp, _ = self.node(cs, "prom_pb")
            for st, cp, dd in (("pairs", pcomp, pdir), ("prom", ccomp, dc), ("prom", bcomp, dp)):
                self.store.validate_for_use(st, cp, dd)
            stage, comp, key, d, chk = self.node(cs, "nb50")
            if chk["status"] == "reusable":
                reused += 1
                continue
            cap = cpm_cap_applies(self.spec, cs.context_id)
            rows = json.loads((dc / "D.npy.rows.json").read_text())
            if json.loads((dp / "D.npy.rows.json").read_text()) != rows:
                raise StageFailure(f"{cs.context_id}: CPM / pb promoter D row orders differ")
            g50 = pd.read_csv(pdir / "pairs_2_50kb_gated.csv")
            d_cpm = np.load(dc / "D.npy")
            d_cpm_render, n_c = nb.apply_cap(d_cpm, rows, g50) if cap else (d_cpm, 0)
            d_pb, n_p = nb.pb_final(np.load(dp / "D.npy"), d_cpm, rows, g50)
            d.mkdir(parents=True, exist_ok=True)
            np.save(d / "D_cpm_render.npy", d_cpm_render)
            np.save(d / "D_pb_render.npy", d_pb)
            (d / "rows.json").write_text(json.dumps(rows))
            self.store.write_meta("nb50", comp, {"D_cpm_render": d / "D_cpm_render.npy",
                                                 "D_pb_render": d / "D_pb_render.npy", "rows": d / "rows.json"},
                                  provenance=dict(neighbor_policy=self.neighbor_policy, cpm_cap_applied=cap,
                                                  cpm_capped=n_c, pb_capped=n_p,
                                                  gated_2_50kb=int(g50.gate.sum())))
        self.manifest["stages"]["nb50"]["reused"] = reused

    def render_artifacts(self) -> Path:
        art = {}
        for cs in self.spec.contexts:
            _, comp, _, d, _ = self.node(cs, "nb50")
            self.store.validate_for_use("nb50", comp, d)
            art[cs.context_id] = dict(d_cpm=str(d / "D_cpm_render.npy"), d_cpm_rows=str(d / "rows.json"),
                                      d_pb=str(d / "D_pb_render.npy"), d_pb_rows=str(d / "rows.json"))
        self.run_dir.mkdir(parents=True, exist_ok=True)
        p = self.run_dir / "render_artifacts.json"
        text = json.dumps(art, indent=1)
        if not p.exists() or p.read_text() != text:
            p.write_text(text)
        return p

    def render_argv(self, phase: str) -> list:
        """render_contexts.py command for `calibrate` / `render`; StageGateStop unless the state allows it."""
        self.require(phase)
        argv = [PY_CE, "scripts/production/render_contexts.py", "--root", self.root, "--spec", self.spec_path,
                "--config", self.cfg_path, "--artifacts", self.render_artifacts(), "--run-dir", self.run_dir,
                "--phase", phase]
        if phase == "render" and self.m_mode() == mpol.CALIBRATE:
            argv += ["--resolved-spec", self.run_dir / "resolved_submission_spec.json"]
        if self.render_first_n is not None:
            argv += ["--first-n", str(self.render_first_n)]
        if self.fixed_m:
            argv += ["--fixed-m"]
        return argv

    def stage_calibrate(self):
        if self.m_mode() != mpol.CALIBRATE:
            self.manifest["stages"]["calibrate"]["skipped"] = f"m mode {self.m_mode()}"
            return
        g = self.require("calibrate")
        if g["calibration"] and all(v["ok"] for v in g["calibration"].values()):
            self.manifest["stages"]["calibrate"]["reused"] = len(g["calibration"])
            return
        self.sh("calibrate", self.render_argv("calibrate"))

    def stage_resolve(self):
        g = self.require("resolve")
        mode = self.m_mode()
        if mode != mpol.CALIBRATE:
            self.manifest["stages"]["resolve"]["skipped"] = f"m mode {mode}"
            return
        cal = g["calibration"]
        bad = [c for c, v in (cal or {}).items() if not v["ok"]]
        if cal is None or bad:
            raise StageFailure(f"resolve: calibration not verified for {bad or 'all contexts'}")
        d = self.d_status()
        ctxs = {}
        for cs in self.spec.contexts:
            c = cs.context_id
            ctxs[c] = dict(m=cal[c]["m"], m_source=mpol.CALIBRATE, calibration_artifact=f"calibration_{c}.json",
                           calibration_artifact_sha256=cal[c]["sha"], cpm_d_sha256=d[c]["cpm_d_sha256"],
                           pb_d_sha256=d[c]["pb_d_sha256"], control_sha256=cs.control_sha256,
                           expected_b_over_claim=cal[c]["expected_b_over_claim"])
        body = rsp.build(self.spec, mode, mpol.check_policy_config(self.cfg["render"]), ctxs)
        sha, written = rsp.write_once(self.run_dir / "resolved_submission_spec.json", body)
        self.manifest["stages"]["resolve"].update(resolved_spec_sha256=sha, written=written)
        self.manifest["resolved_spec_sha256"] = sha

    def stage_render(self):
        self.sh("render", self.render_argv("render"))   # gated in render_argv; complete parts are reused there

    def stage_validate(self):
        g = self.require("validate")
        from vcc2026.production.output_validation import validate
        ren = self.render_status()
        if not ren["ok"]:
            raise StageFailure(f"validate: {ren['reason']}")
        pred = Path(ren["prediction"])
        pred_sha = sha256_file(pred)
        if pred_sha != ren["prediction_sha256"]:
            raise StageFailure("validate: prediction file differs from its concat record")
        old = self.validation_status(ren)
        if old and old["ok"]:
            self.manifest["stages"]["validate"]["reused"] = True
            return
        ratios, acc = None, None
        if g["m_mode"] == mpol.CALIBRATE:
            mp = mpol.check_policy_config(self.cfg["render"])
            ratios = {}
            for c in self.spec.context_ids:
                rp = self.run_dir / f"calibration_{c}.result.json"
                ratios[c] = json.loads(rp.read_text())["rendered_b_over_claim"] if rp.exists() else None
            acc = (mp["accepted_min"], mp["accepted_max"])
        res = validate(pred, self.spec, self.cfg, self.run_dir, pred_sha, ratios, acc)
        self.manifest["stages"]["validate"].update(verdict=res["verdict"], semantic_sha256=res["semantic_sha256"])
        if res["verdict"] != "PASS":
            raise StageFailure(f"output validation FAIL: { {k: v for k, v in res['checks'].items() if v is not True} }")

    def _prep(self, dry: bool):
        self.require("prep_dry_run" if dry else "prep")
        ren = self.render_status()
        if sha256_file(Path(ren["prediction"])) != ren["prediction_sha256"]:
            raise StageFailure("prep: prediction file differs from the validated one")
        out_dir, vcc = self.prep_paths()
        out_dir.mkdir(parents=True, exist_ok=True)
        if self.spec.extra.get("mock_only"):
            meta = dict(mock_only=True, submission_allowed=bool(self.spec.extra.get("submit_allowed", False)),
                        source_context_mapping=self.spec.extra.get("source_context_mapping"),
                        spec_sha256=self.spec.spec_sha256, resolved_spec_sha256=self.manifest.get("resolved_spec_sha256"),
                        prediction_sha256=ren["prediction_sha256"])
            mp_ = out_dir / "mock_metadata.json"
            if not mp_.exists() or json.loads(mp_.read_text()) != meta:
                mp_.write_text(json.dumps(meta, indent=1))
        argv = ["bash", "scripts/production/prep_and_submit.sh", ren["prediction"], vcc, self.spec_path]
        self.sh("prep_dry_run" if dry else "prep", argv + (["--dry-run"] if dry else []))   # never --submit

    def stage_prep_dry_run(self):
        self._prep(True)

    def stage_prep(self):
        self._prep(False)

    def run(self, stages):
        self.manifest.setdefault("invocations", []).append(dict(at=dt.datetime.now().isoformat(timespec="seconds"),
                                                                stages=stages))
        self.save()
        for st in stages:
            self.current = st
            self.manifest["stages"][st] = {"started": dt.datetime.now().isoformat(), "steps": []}
            self.save()
            t0 = time.time()
            print(f"== stage {st}", flush=True)
            try:
                getattr(self, f"stage_{st}")()
            except (StageFailure, sg.StageGateStop, mpol.MPolicyStop) as e:
                self.manifest["stages"][st].update(status="FAILED", error=str(e), seconds=round(time.time() - t0, 1),
                                                   maxrss_gib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20)
                self.manifest["status"] = f"FAILED at {st}"
                self.save()
                print(f"STAGE FAILED: {st}: {e}", flush=True)
                return 6 if isinstance(e, sg.StageGateStop) else 2
            self.manifest["stages"][st].update(status="ok", seconds=round(time.time() - t0, 1),
                                               maxrss_gib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20)
            self.save()
            print(f"   ok ({time.time() - t0:.0f}s)", flush=True)
        g = self.gate("end")
        self.manifest["state"] = g["state"]
        self.manifest.setdefault("gates", []).append({k: g[k] for k in ("stage", "at", "state", "reasons")})
        self.manifest["status"] = "ok"
        self.manifest["finished"] = dt.datetime.now().isoformat()
        self.save()
        print(f"state {g['state']}", flush=True)
        return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True, type=Path)
    ap.add_argument("--spec", required=True, type=Path)
    ap.add_argument("--config", required=True, type=Path)
    ap.add_argument("--stages", default=",".join(DEFAULT_STAGES))
    ap.add_argument("--run-id", default=dt.datetime.now().strftime("%Y%m%d_%H%M%S"))
    ap.add_argument("--cache-root", type=Path, default=None)
    ap.add_argument("--scoped", action="store_true")
    ap.add_argument("--render-first-n", type=int, default=None)
    ap.add_argument("--fixed-m", action="store_true")
    ap.add_argument("--allow-main-root", action="store_true")
    args = ap.parse_args()
    root = args.root.resolve()
    if root == MAIN and not args.allow_main_root:
        print("refusing to run in the main repo; use a worktree or --allow-main-root", file=sys.stderr)
        return 1
    stages = [s for s in args.stages.split(",") if s]
    bad = [s for s in stages if s not in ALL_STAGES]
    if bad:
        print(f"unknown stages {bad}", file=sys.stderr)
        return 1
    cache_root = (args.cache_root if args.cache_root is None or args.cache_root.is_absolute()
                  else root / args.cache_root)
    try:
        r = Runner(root, args.spec.resolve(), args.config.resolve(), args.run_id, args.render_first_n, args.fixed_m,
                   cache_root=cache_root, scoped=args.scoped)
    except NeighborPolicyStop as e:
        print(str(e), file=sys.stderr)
        return 4
    rc = r.run(stages)
    print(f"manifest: {r.manifest_path}", flush=True)
    return rc


if __name__ == "__main__":
    sys.exit(main())
