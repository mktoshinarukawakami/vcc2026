"""Two-phase orchestrator for the PDS-topline 7-element ladder (2026-08-30).

Phase 0  pre-flight: step 1 (3-source blend) with analytic-match OFF vs ON,
         1 seed x 2 lines. Gate: analytic-ON must not regress pds/mse beyond
         seed noise (informational -- does not hard-stop; flagged in the report).
Phase 1  scout, 1 seed x 2 lines: steps 1,1b,2,3,4; step 5 cc-sweep {5,10,15,20};
         step 6 deflate-sweep {10,15,20} at cc=10; step 7 same at p99 and l2.
Phase 2  confirm, seeds 11,22,33 x 2 lines: the locked ladder
         (best cc from phase 1, best deflate from phase 1, p99 restore).

All rows land in reports/pds_topline_ladder.csv (appended by the renderer).
Then scripts/pds_topline_report.py regenerates reports/pds_topline_ladder.md.

CLI: python3 scripts/run_pds_topline_ladder.py [--phase 0|1|2|report|all]
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RENDERER = REPO_ROOT / "scripts" / "renderer_pds_topline.py"
LADDER_CSV = REPO_ROOT / "reports" / "pds_topline_ladder.csv"
LINES = ["Jurkat", "RPE1"]


def run(line: str, seeds: str, cfgs: list[str], env_extra: dict | None = None) -> None:
    import os
    env = os.environ.copy()
    env.update(env_extra or {})
    env.setdefault("OMP_NUM_THREADS", "8")
    env.setdefault("OPENBLAS_NUM_THREADS", "8")
    cmd = ["uv", "run", "--no-sync", "python", str(RENDERER), line, seeds, *cfgs]
    print(f"\n>>> {line} seeds={seeds} env={env_extra} :: {cfgs}", flush=True)
    r = subprocess.run(cmd, cwd=REPO_ROOT, env=env)
    if r.returncode != 0:
        print(f"!!! renderer exited {r.returncode} for {line} {cfgs} -- continuing", flush=True)


def phase0() -> None:
    for line in LINES:
        run(line, "11", ["step1_noan:blend:0:0:0:none"],
            {"PDS_TOPLINE_SOURCE3": "1", "PDS_TOPLINE_NO_ANALYTIC": "1", "PDS_TOPLINE_WEIGHTS": "equal"})
        run(line, "11", ["step1_an:blend:0:0:0:none"],
            {"PDS_TOPLINE_SOURCE3": "1", "PDS_TOPLINE_WEIGHTS": "equal"})


def phase1() -> None:
    for line in LINES:
        run(line, "11", ["step1:blend:0:0:0:none"], {"PDS_TOPLINE_SOURCE3": "1", "PDS_TOPLINE_WEIGHTS": "equal"})
        # sanity: does the CV-learned weight vector actually beat equal on the real harness metric?
        run(line, "11", ["step3_equalw:vote:0:0:0:none"], {"PDS_TOPLINE_WEIGHTS": "equal"})
        run(line, "11", [
            "step1b:blend:0:0:0:none",
            "step2:blend:0:0:0:none",
            "step3:vote:0:0:0:none",
            "step4:vote:4:0:0:none",
            "step5_cc5:vote:4:5:0:none",
            "step5_cc10:vote:4:10:0:none",
            "step5_cc15:vote:4:15:0:none",
            "step5_cc20:vote:4:20:0:none",
            "step6_cc10_d10:vote:4:10:10:none",
            "step6_cc10_d15:vote:4:10:15:none",
            "step6_cc10_d20:vote:4:10:20:none",
            "step7_cc10_d10_p99:vote:4:10:10:p99",
            "step7_cc10_d15_p99:vote:4:10:15:p99",
            "step7_cc10_d20_p99:vote:4:10:20:p99",
            "step7_cc10_d15_l2:vote:4:10:15:l2",
        ])


def _mean_pds(df: pd.DataFrame, cfg: str) -> float:
    sub = df[df["config"] == cfg]
    return float(sub["pds_cosine"].mean()) if len(sub) else float("nan")


def pick_locked() -> tuple[int, int]:
    df = pd.read_csv(LADDER_CSV)
    df = df[df["seed"] == 11]
    # best control-cov dim: mean pds over both lines at step5_ccX
    cc_scores = {cc: (df[df.config == f"step5_cc{cc}"]["pds_cosine"].mean()) for cc in (5, 10, 15, 20)}
    best_cc = max(cc_scores, key=lambda k: cc_scores[k])
    d_scores = {d: (df[df.config == f"step7_cc10_d{d}_p99"]["pds_cosine"].mean()) for d in (10, 15, 20)}
    best_d = max(d_scores, key=lambda k: d_scores[k])
    print(f"cc sweep pds (seed11, both lines): {cc_scores} -> best_cc={best_cc}")
    print(f"deflate sweep pds (step7 p99): {d_scores} -> best_deflate={best_d}")
    return best_cc, best_d


def phase2(best_cc: int, best_d: int) -> None:
    for line in LINES:
        run(line, "22,33", ["step1:blend:0:0:0:none"], {"PDS_TOPLINE_SOURCE3": "1", "PDS_TOPLINE_WEIGHTS": "equal"})
        run(line, "22,33", [
            "step1b:blend:0:0:0:none",
            "step2:blend:0:0:0:none",
            "step3:vote:0:0:0:none",
            "step4:vote:4:0:0:none",
            f"step5_cc{best_cc}:vote:4:{best_cc}:0:none",
            f"step6_cc{best_cc}_d{best_d}:vote:4:{best_cc}:{best_d}:none",
            f"step7_cc{best_cc}_d{best_d}_p99:vote:4:{best_cc}:{best_d}:p99",
        ])
        # if best_cc != 10, seed-11 rows for the locked step5/6/7 don't exist yet
        if best_cc != 10:
            run(line, "11", [
                f"step5_cc{best_cc}:vote:4:{best_cc}:0:none",
                f"step6_cc{best_cc}_d{best_d}:vote:4:{best_cc}:{best_d}:none",
                f"step7_cc{best_cc}_d{best_d}_p99:vote:4:{best_cc}:{best_d}:p99",
            ])


def report() -> None:
    subprocess.run(["uv", "run", "--no-sync", "python", str(REPO_ROOT / "scripts" / "pds_topline_report.py")],
                   check=True, cwd=REPO_ROOT)


def main() -> None:
    phase = sys.argv[sys.argv.index("--phase") + 1] if "--phase" in sys.argv else "all"
    if phase in ("0", "all"):
        phase0()
    if phase in ("1", "all"):
        phase1()
    if phase in ("2", "all"):
        best_cc, best_d = pick_locked()
        phase2(best_cc, best_d)
    if phase in ("report", "all"):
        report()


if __name__ == "__main__":
    main()
