"""Run one bounded synthetic-only pytest attempt and preserve original output."""
from __future__ import annotations

import argparse
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

from .common import HERE, binding, sha_file, write_new


def limits():
    resource.setrlimit(resource.RLIMIT_AS, (1 << 30, 1 << 30))
    resource.setrlimit(resource.RLIMIT_CPU, (600, 600))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTEST_DISABLE_PLUGIN_AUTOLOAD="1",
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    command = [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "--basetemp", str(a.out.resolve()/"tmp"), str(HERE/"tests")]
    start = time.monotonic()
    try:
        p = subprocess.run(command, env=env, cwd=HERE.parent, text=True, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, timeout=600, preexec_fn=limits)
        code, output = p.returncode, p.stdout
    except subprocess.TimeoutExpired as e:
        code = 124
        output = (e.stdout or b"").decode() if isinstance(e.stdout, bytes) else (e.stdout or "")
        output += "\nSTOP: synthetic suite exceeded600s\n"
    (a.out/"original_pytest_output.txt").write_text(output)
    elapsed = time.monotonic()-start
    rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    status = "PASS" if code == 0 and elapsed <= 600 and rss <= 1048576 else "FAIL"
    write_new(a.out/"result.json", {"status": status, "returncode": code, "scope": "SYNTHETIC_ONLY",
        "command": command, "wall_s": elapsed, "child_peak_rss_kib": rss, "cap_bytes": 1 << 30,
        "limits": "RLIMIT_AS1GiB; RLIMIT_CPU600s; wall600s; BLAS1", "runtime_binding": binding(),
        "real_fit_count": 0, "real_metric_count": 0, "output_sha256": sha_file(a.out/"original_pytest_output.txt"),
        "output_bytes_before_result": sum(p.stat().st_size for p in a.out.rglob("*") if p.is_file())})
    print(output, end="")
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
