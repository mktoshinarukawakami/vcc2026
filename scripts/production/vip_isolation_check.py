"""VIP resource isolation audit for the production path (instruction I). Read-only.

The VIP experiment (vcc_exp, experiments/vip_k562_family_bulk, closed_rejected_reproducibility) used an R
launcher, a bridge launcher, systemd scopes with MemoryHigh=21G / MemoryMax=22G, a private .r-lib, its own R
environment, interim bridge / pseudobulk files and its own config. None of that may be referenced, imported or
inherited by production:
  1 text scan of every tracked production file (src/vcc2026/production, scripts/production,
    configs/production*.yaml, configs/submit_account.yaml, docs/normalized_submission_spec.md, tests/production)
    for VIP launchers, R, memory settings, VIP paths / config names and VIP_* environment variables
  2 import check: files of every module loaded by the production entry points; none from vcc_exp or VIP
  3 memory inheritance: this process's cgroup memory.high, the user manager's defaults, production code sets
    no MemoryHigh; production resources come from configs/production_resources.yaml only
  4 environment: no .env / .Renviron / .Rprofile / .r-lib in the repo or worktree; no VIP_* or R_LIBS*
    variables set (names only); production code reads no dotenv
  5 cache keys / source registry / preflight: no VIP file in SOURCE_REGISTRY_FILES, KEY_FIELDS or STAGE_CODE;
    the final preflight needs no VIP data
  6 VIP status stays closed_rejected_reproducibility

Outputs: reports/vip_isolation_check.{md,json}; exit 0 = PASS.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "production"))
OUT = ROOT / "reports"
VIP_PLAN = Path("/home/user/vcc_exp/experiments/vip_k562_family_bulk/plan.yaml")
SCAN_GLOBS = ["src/vcc2026/production/**/*.py", "scripts/production/*", "configs/production*.yaml",
              "configs/submit_account.yaml", "docs/normalized_submission_spec.md", "tests/production/*.py"]
PATTERNS = {
    "VIP name / path": r"(?i)\bvip\b|vip_|vip_k562|k562_family_bulk",
    "VIP launchers / R": r"Rscript|\.R\b|readRDS|SeuratObject|r_environment|vip_capped|vip_bridge|_bridge_export",
    "VIP R library": r"\.r-lib|r-lib|R_LIBS",
    "memory throttling": r"MemoryHigh|memory\.high",
    "VIP memory values": r"\b21G\b|\b22G\b",
    "VIP env vars": r"VIP_[A-Z_]+",
    "dotenv": r"dotenv|load_dotenv|\.env\b|\.Renviron|\.Rprofile",
}
SELF = {"scripts/production/vip_isolation_check.py",       # this audit and its test name the patterns they look for
        "tests/production/test_item2_account_isolation.py"}


def tracked(globs) -> list[str]:
    files = subprocess.run(["git", "ls-files"], cwd=ROOT, capture_output=True, text=True, check=True).stdout.split()
    out = set()
    for g in globs:
        out |= {f for f in files if Path(f).match(g) or (g.endswith("/**/*.py") and f.startswith(g.split("/**")[0]) and f.endswith(".py"))}
    return sorted(out)


def main() -> int:
    res, C = {}, {}
    # 1 text scan
    files = [f for f in tracked(SCAN_GLOBS) if f not in SELF]
    hits = []
    for f in files:
        p = ROOT / f
        if not p.is_file():
            continue
        for i, line in enumerate(p.read_text(errors="replace").splitlines(), 1):
            for label, pat in PATTERNS.items():
                if re.search(pat, line):
                    hits.append(dict(file=f, line=i, kind=label, text=line.strip()[:160]))
    res["scan"] = dict(files=len(files), hits=hits)
    C["no_vip_reference_in_production_files"] = not hits
    # 2 imports of the production entry points
    before = set(sys.modules)
    import run_pipeline  # noqa: F401
    import render_contexts  # noqa: F401
    import final_input_preflight  # noqa: F401  (scripts/final_input_preflight.py)
    from vcc2026.production import cache, m_policy, neighbor_policy, neighbors, preflight, seeds, spec  # noqa: F401
    from vcc2026.production.adapters import mock_final, official_final, validation_abc  # noqa: F401
    loaded = sorted({str(Path(m.__file__).resolve()) for n, m in sys.modules.items()
                     if n not in before and getattr(m, "__file__", None)})
    bad_imports = [f for f in loaded if "/vcc_exp/" in f or re.search(r"(?i)vip", Path(f).name)]
    res["imports"] = dict(modules_loaded=len(loaded), from_vcc_exp_or_vip=bad_imports,
                          roots=sorted({str(Path(f).parents[0]) for f in loaded if "site-packages" not in f})[:40])
    C["no_vip_or_vcc_exp_imports"] = not bad_imports
    # 3 memory inheritance
    cg = Path("/proc/self/cgroup").read_text().strip().split(":")[-1]
    mh = Path(f"/sys/fs/cgroup{cg}/memory.high")
    defaults = subprocess.run(["systemctl", "--user", "show", "-p", "DefaultMemoryHigh", "-p", "DefaultMemoryMax"],
                              capture_output=True, text=True).stdout.split()
    resources = yaml.safe_load((ROOT / "configs" / "production_resources.yaml").read_text())
    res["memory"] = dict(cgroup=cg, cgroup_memory_high=mh.read_text().strip() if mh.exists() else "n/a",
                         user_manager_defaults=defaults, production_resources=resources)
    C["no_inherited_memory_high"] = res["memory"]["cgroup_memory_high"] in ("max", "n/a") and \
        all(not d.startswith("DefaultMemoryHigh=") or d.endswith("infinity") for d in defaults)
    C["production_resources_independent"] = resources.get("memory_high") in (None, "none") and not any(
        re.search(PATTERNS["VIP name / path"] + "|" + PATTERNS["VIP memory values"], json.dumps(resources)) for _ in [0])
    # 4 environment
    env_files = [str(p) for d in {ROOT, Path(subprocess.run(["git", "rev-parse", "--path-format=absolute", "--git-common-dir"],
                                                            cwd=ROOT, capture_output=True, text=True).stdout.strip()).parent}
                 for p in (d / ".env", d / ".Renviron", d / ".Rprofile", d / ".r-lib") if p.exists()]
    env_vars = sorted(k for k in os.environ if k.startswith(("VIP_", "R_LIBS", "R_HOME", "R_PROFILE", "R_ENVIRON")))
    res["environment"] = dict(env_files=env_files, vip_or_r_env_var_names=env_vars)
    C["no_shared_env_files"] = not env_files
    C["no_vip_or_r_env_vars"] = not env_vars
    # 5 cache keys / registry / stage code / preflight
    reg = list(cache.SOURCE_REGISTRY_FILES) + list(cache.KEY_FIELDS) + [f for v in cache.STAGE_CODE.values() for f in v]
    res["cache"] = dict(registry_files=cache.SOURCE_REGISTRY_FILES, key_fields=cache.KEY_FIELDS,
                        vip_entries=[x for x in reg if re.search(r"(?i)vip|vcc_exp|bridge|\.r-lib", x)])
    C["no_vip_in_cache_keys_or_registry"] = not res["cache"]["vip_entries"]
    # 6 VIP status
    # plan.yaml is not strict YAML (unquoted colons in free text): read the top-level status line only
    m_st = re.search(r"^status:\s*(\S+)", VIP_PLAN.read_text(), re.M) if VIP_PLAN.exists() else None
    st = m_st.group(1) if m_st else None
    res["vip_status"] = st
    C["vip_status_closed_rejected_reproducibility"] = st == "closed_rejected_reproducibility"
    res["checks"] = C
    res["verdict"] = "PASS" if all(C.values()) else "FAIL"
    (OUT / "vip_isolation_check.json").write_text(json.dumps(res, indent=1, default=str))
    L = ["# VIP resource isolation (production path)", "", f"verdict: **{res['verdict']}**", "",
         f"- scanned {res['scan']['files']} tracked production files; VIP / R / MemoryHigh / VIP-memory / VIP env / dotenv "
         f"references: {len(hits)}"]
    L += [f"  - {h['file']}:{h['line']} [{h['kind']}] `{h['text']}`" for h in hits]
    L += [f"- modules loaded by the production entry points: {res['imports']['modules_loaded']}; from vcc_exp or VIP: "
          f"{bad_imports or 'none'}",
          f"- this process cgroup `{cg}` memory.high = {res['memory']['cgroup_memory_high']}; user manager {defaults}",
          f"- production resources (configs/production_resources.yaml): `{json.dumps(resources)}`",
          f"- env files: {env_files or 'none'}; VIP_* / R_* variables set: {env_vars or 'none'}",
          f"- cache keys / source registry / stage code VIP entries: {res['cache']['vip_entries'] or 'none'}",
          f"- VIP plan status: `{st}`", "", "## Checks", ""] + [f"- {'PASS' if v else 'FAIL'} {k}" for k, v in C.items()]
    (OUT / "vip_isolation_check.md").write_text("\n".join(L) + "\n")
    print(f"verdict {res['verdict']}")
    for k, v in C.items():
        print(f"  {'ok  ' if v else 'FAIL'} {k}")
    return 0 if res["verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
