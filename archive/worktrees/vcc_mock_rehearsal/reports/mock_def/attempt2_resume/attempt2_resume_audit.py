"""Read-only identity + CPM D audit before resuming mock rehearsal attempt 2 at dmat_pb (user decision 2026-10-15).
Writes only under reports/mock_def/attempt2_resume/ (untracked run records). Never touches the cache or run dir."""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import yaml

ROOT = Path("/home/user/vcc_mock_rehearsal")
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "production"))
import run_pipeline as rp  # noqa: E402
from vcc2026.production.spec import canonical_json, sha256_bytes, sha256_file  # noqa: E402

OUT = ROOT / "reports" / "mock_def" / "attempt2_resume"
if len(sys.argv) > 1:          # optional output dir (pre-launch re-check), never the original audit files
    OUT = Path(sys.argv[1])
OUT.mkdir(parents=True, exist_ok=True)
CACHE = ROOT / "data/interim/production_cache/mock_def_full"
RUN = ROOT / "data/interim/production_runs/mock_def_full"
SPEC = ROOT / "reports/mock_def/normalized_spec.json"
CFG = ROOT / "configs/production.yaml"
EXP_SPEC = "5eb3d5b4ce8237317adeb42e000eb686932ca11849e00c51b1bcad3d2db151ab"
EXP_CPM = dict(D="08054b5b949152f2e046957073398d5e3ecad0b1f31c7b0274f6f2a074f4107b",
               E="51b041c12fe264217523bac2fcd86d0d98a51138d6ad7d6334cd3f773998a5cf",
               F="459b718a2853cf823db4badbae116c0a565416a4e95399fdb5cbcfdf7b8c441b")
EXP_ROWS_PREFIX = "b20ab3de"
EXP_PAIRS = dict(  # attempt-2 pair tables as reported (pairs_2_50kb.csv, pairs_2_50kb_gated.csv, promoter_pairs_gated.csv)
    D=("5a4b45355d06b6fbaca3bfdc0d6e95bfe730e50a0549335d4346ae0b613002e2",
       "ebf256ded5b71447d7b90d6375503dca39321a3850ba2542f336e488d94977b9",
       "a8cf20d45ec963426e45f4ebc8365ca511c8aff637982e217446f2e5135caed4"),
    E=("11cf0219a6af657fc3ed7aafd8446e1b41cd115138b97d9f92d90b487345b378",
       "eedff1de41e5f48da21300ccd6bb5a4d46e5ab5946c17c9a1006e4dc52ce5482",
       "a8cf20d45ec963426e45f4ebc8365ca511c8aff637982e217446f2e5135caed4"),
    F=("374e0eab07de6dc545e2af78e5ff45d0fb354da607d9ed8dd2f36ee99bbfb010",
       "40504011ac6df83da03dda34ccbc10b7290b4bb7e843d3cc97851418cd7fa586",
       "a8cf20d45ec963426e45f4ebc8365ca511c8aff637982e217446f2e5135caed4"))


def git(*a):
    return subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True).stdout


head = git("rev-parse", "HEAD").strip()
status = git("status", "--porcelain=v1", "--untracked-files=all")
(OUT / "git_status.txt").write_text(f"# HEAD {head}\n# git status --porcelain=v1 --untracked-files=all\n{status}")
tracked_changes = [l for l in status.splitlines() if not l.startswith("??")]
dirty_src = subprocess.run(["git", "diff", "--quiet", "HEAD", "--", "src", "scripts", "configs"], cwd=ROOT).returncode != 0

state = json.loads((ROOT / "reports/mock_def/rehearsal_state.json").read_text())
manifest = json.loads((RUN / "manifest.json").read_text())

r = rp.Runner(ROOT, SPEC, CFG, "mock_def_full", cache_root=CACHE)     # read-only: no save() is called
spec = r.spec
lock = json.loads((ROOT / "baselines/toki315/baseline_artifacts.lock.json").read_text())
pre = json.loads((ROOT / "reports/mock_def/input_preflight.json").read_text())

meta_git = {}
ctx_checks = {}
cpm_audit = {}
for cs in spec.contexts:
    c = cs.context_id
    src = spec.extra["source_context_mapping"][c]
    out = {}
    for node in ("pairs", "dmat_cpm", "dmat_pb"):
        stage, comp, key = r.plan[c][node]
        chk = r.store.check(stage, comp)
        out[node] = dict(key=key, status=chk["status"], key_dir_exists=r.store.dir_for(stage, key).exists(),
                         component_mismatch=chk.get("component_mismatch"), file_mismatch=chk.get("file_mismatch"),
                         other_artifacts=chk.get("other_artifacts"))
        mp = r.store.dir_for(stage, key) / "metadata.json"
        if mp.exists():
            m = json.loads(mp.read_text())
            meta_git[f"{c}/{node}"] = dict(components_git_sha=m["components"]["git_sha"],
                                           git_sha_recorded=m.get("git_sha_recorded"))
            out[node]["files"] = {n: f["sha256"] for n, f in m["files"].items()}
            out[node]["components"] = m["components"]
    pf = out["pairs"].get("files", {})
    ctrl_file_sha = sha256_file(ROOT / cs.control_file)
    ctx_checks[c] = dict(
        source_context=src,
        pairs_reusable=out["pairs"]["status"] == "reusable",
        dmat_cpm_reusable=out["dmat_cpm"]["status"] == "reusable",
        # store.check says "stale" when any other dmat artifact exists for the context: here only the CPM D,
        # which differs from the PB key in `upstream` alone; the PB key directory itself must not exist yet
        dmat_pb_not_built=not out["dmat_pb"]["key_dir_exists"] and all(
            o["component_mismatch"] == ["upstream"] and o["key"] == out["dmat_cpm"]["key"]
            for o in out["dmat_pb"]["other_artifacts"] or []),
        control_sha_spec_eq_file_eq_lock=cs.control_sha256 == ctrl_file_sha == lock["controls"][src]["sha256"],
        pair_tables_equal_reported=(pf.get("pairs_2_50kb.csv"), pf.get("pairs_2_50kb_gated.csv"),
                                    pf.get("promoter_pairs_gated.csv")) == EXP_PAIRS[c],
        target_list_sha_eq=out["dmat_cpm"]["components"]["target_list_sha256"] == cs.target_list_sha256,
        gene_axis_sha_eq=out["dmat_cpm"]["components"]["gene_axis_sha256"] == spec.gene_axis["sha256"],
        source_registry_sha_eq=out["dmat_cpm"]["components"]["source_registry_sha256"] == r.reg_sha
        == pre["source_registry_sha256"],
        neighbor_policy_eq=out["dmat_cpm"]["components"]["neighbor_policy_version"] == "uniform_cis_cap_v1",
        spec_sha_eq=out["dmat_cpm"]["components"]["spec_sha256"] == EXP_SPEC)
    ctx_checks[c]["nodes"] = out
    # ---- CPM D audit: read-only (mmap), no recomputation
    d = r.store.dir_for("dmat", out["dmat_cpm"]["key"])
    Dp, rows_p = d / "D.npy", d / "D.npy.rows.json"
    D = np.load(Dp, mmap_mode="r")
    rows = json.loads(rows_p.read_text())
    nan = inf = 0
    for i in range(0, D.shape[0], 50):
        blk = np.asarray(D[i:i + 50])
        nan += int(np.isnan(blk).sum())
        inf += int(np.isinf(blk).sum())
    stray = [p.name for p in d.iterdir() if p.name not in ("D.npy", "D.npy.rows.json", "metadata.json")]
    d_sha = sha256_file(Dp)
    rows_sha = sha256_file(rows_p)
    cpm_audit[c] = dict(
        dir=str(d), D_sha256=d_sha, rows_sha256=rows_sha, shape=list(D.shape), dtype=str(D.dtype),
        n_rows=len(rows), nan=nan, inf=inf, stray_files=stray, metadata_present=(d / "metadata.json").exists(),
        checks=dict(
            exists=Dp.exists() and rows_p.exists(), D_sha_expected=d_sha == EXP_CPM[c],
            rows_sha_expected=rows_sha.startswith(EXP_ROWS_PREFIX), D_sha_eq_metadata=d_sha == out["dmat_cpm"]["files"]["D"],
            rows_sha_eq_metadata=rows_sha == out["dmat_cpm"]["files"]["rows"],
            targets_300=D.shape[0] == 300 and len(rows) == 300, rows_equal_spec_targets=list(rows) == list(cs.targets),
            genes_18533=D.shape[1] == 18533 == len(spec.genes), dtype_float64=D.dtype == np.float64,
            nan_0=nan == 0, inf_0=inf == 0, no_tmp_or_partial=not stray,
            completion_marker=(d / "metadata.json").exists()
            and manifest["stages"]["dmat_cpm"].get("status") == "ok",
            git_sha_eq_head=out["dmat_cpm"]["components"]["git_sha"] == head,
            cache_reusable=out["dmat_cpm"]["status"] == "reusable"))

tmp_like = [str(p) for base in (CACHE, RUN) for p in base.rglob("*")
            if p.is_file() and any(s in p.name for s in (".tmp", ".partial", ".part.tmp", "~"))]
res_cfg_path = ROOT / "configs/production_resources.yaml"
res_sha = sha256_file(res_cfg_path)
res_sha_head = sha256_bytes(subprocess.run(["git", "show", "HEAD:configs/production_resources.yaml"], cwd=ROOT,
                                           capture_output=True).stdout)
profile_sha = sha256_bytes(canonical_json(spec.profile))
cfg_sha = sha256_file(CFG)
cfg_sha_head = sha256_bytes(subprocess.run(["git", "show", "HEAD:configs/production.yaml"], cwd=ROOT,
                                           capture_output=True).stdout)
cache_git = sorted({v["components_git_sha"] for v in meta_git.values()})
recorded_git = sorted({v["git_sha_recorded"] for v in meta_git.values()})
identity = dict(
    current_git_head=head, cache_metadata_git_sha=cache_git, cache_metadata_git_sha_recorded=recorded_git,
    rehearsal_state_git_sha=state.get("head"), input_preflight_head=pre.get("head"),
    spec_sha256=spec.spec_sha256, spec_file_sha256=sha256_file(SPEC), manifest_spec_sha256=manifest.get("spec_sha256"),
    neighbor_policy=spec.profile.get("neighbor_policy"), mapping=spec.extra.get("source_context_mapping"),
    mock_only=spec.extra.get("mock_only"), submit_allowed=spec.extra.get("submit_allowed"),
    source_registry_sha256=r.reg_sha, resource_config_sha256=res_sha, resource_config_sha256_at_head=res_sha_head,
    resource_config_equals_preflight_record=yaml.safe_load(res_cfg_path.read_text()) == pre["resource_caps"],
    run_profile_sha256=profile_sha, production_config_sha256=cfg_sha, production_config_sha256_at_head=cfg_sha_head,
    manifest_config_sha256=manifest.get("config_sha256"), tracked_changes=tracked_changes, src_scripts_configs_dirty=dirty_src,
    tmp_or_partial_files=tmp_like)
identity["checks"] = dict(
    head_eq_cache_eq_state=len(cache_git) == 1 and head == cache_git[0] == state.get("head") == recorded_git[0]
    and len(recorded_git) == 1,
    spec_sha_expected=spec.spec_sha256 == EXP_SPEC == manifest.get("spec_sha256"),
    neighbor_policy_uniform=spec.profile.get("neighbor_policy") == "uniform_cis_cap_v1",
    mapping_DA_EB_FC=spec.extra.get("source_context_mapping") == {"D": "A", "E": "B", "F": "C"},
    resource_config_unchanged=res_sha == res_sha_head and identity["resource_config_equals_preflight_record"],
    production_config_unchanged=cfg_sha == cfg_sha_head == manifest.get("config_sha256"),
    no_tracked_changes=not tracked_changes and not dirty_src, no_tmp_or_partial=not tmp_like,
    **{f"{c}_{k}": v for c, cc in ctx_checks.items() for k, v in cc.items() if isinstance(v, bool)})
identity["contexts"] = ctx_checks
identity["verdict"] = "PASS" if all(identity["checks"].values()) else "FAIL"
cpm_verdict = "PASS" if all(all(a["checks"].values()) for a in cpm_audit.values()) else "FAIL"
(OUT / "identity_audit.json").write_text(json.dumps(identity, indent=1, default=str))
(OUT / "cpm_d_audit.json").write_text(json.dumps(dict(verdict=cpm_verdict, contexts=cpm_audit), indent=1, default=str))
print("identity", identity["verdict"], [k for k, v in identity["checks"].items() if not v])
print("cpm_d", cpm_verdict, {c: [k for k, v in a["checks"].items() if not v] for c, a in cpm_audit.items()})
print("head", head, "cache", cache_git, recorded_git, "state", state.get("head"))
print("res_cfg", res_sha, "profile", profile_sha, "cfg", cfg_sha, "reg", r.reg_sha)
for c, a in cpm_audit.items():
    print(c, a["D_sha256"], a["rows_sha256"], a["shape"], a["dtype"], a["nan"], a["inf"])
