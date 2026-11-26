"""Invariant check for concentrate_mass: column sums (= group mean) must be
EXACTLY preserved for every touched gene, at every (frac, push) combo in the
sweep -- this is what "PDS/MSE untouched" rests on. Run before any harness
time is spent.

CLI: uv run --no-sync python scripts/mass_concentration_invariant_check.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from mass_concentration_emitter import concentrate_mass  # noqa: E402


def main() -> None:
    rng = np.random.default_rng(0)
    n_cells, n_genes = 400, 2000
    # realistic-ish sparse counts: mostly 0/1/2, a few genes with real signal
    final = rng.poisson(0.3, size=(n_cells, n_genes)).astype(np.int64)
    delta = rng.normal(0, 1.0, size=n_genes)
    delta[rng.random(n_genes) < 0.3] = 0.0  # some genes untouched
    called = np.ones(n_genes, dtype=bool)
    called[::7] = False  # a few excluded genes to check they're untouched

    all_ok = True
    for frac in (0.03, 0.05, 0.10):
        for push in (0.4, 0.6, 0.8):
            out = concentrate_mass(final, delta, called, np.random.default_rng(1), frac, push)
            col_before = final.sum(0)
            col_after = out.sum(0)
            diff = np.abs(col_before.astype(np.int64) - col_after.astype(np.int64))
            max_diff = int(diff.max())
            # untouched genes (called=False) must be byte-identical
            untouched_changed = not np.array_equal(final[:, ~called], out[:, ~called])
            # nonnegativity
            neg = (out < 0).any()
            print(f"frac={frac:.2f} push={push:.1f}  max|Δcolsum|={max_diff}  "
                  f"untouched_changed={untouched_changed}  any_negative={neg}  "
                  f"total_cells_changed={(final != out).any(axis=1).sum()}/{n_cells}")
            if max_diff != 0 or untouched_changed or neg:
                all_ok = False

    print("\n" + ("ALL INVARIANTS HOLD" if all_ok else "INVARIANT VIOLATION"))

    # --- direction-correctness check (2026-09-15, added after the push-not-
    # anchored-to-frac bug: the down branch must actually CRUSH the
    # currently-highest cells, not spike them) ---
    print("\n=== direction check ===")
    dir_ok = True
    rng2 = np.random.default_rng(2)
    col0 = rng2.poisson(3.0, size=n_cells).astype(np.int64)  # one gene, moderate expression
    final1 = np.tile(col0[:, None], (1, 2))  # 2 "genes": [up-test, down-test]
    delta1 = np.array([2.0, -2.0])
    called1 = np.array([True, True])
    for frac in (0.05, 0.10):
        for push in (0.2, 0.5, 0.8):
            out = concentrate_mass(final1, delta1, called1, np.random.default_rng(3), frac, push)
            k = max(1, min(n_cells - 1, round(frac * n_cells)))
            order = np.argsort(-col0.astype(np.float64))
            hot, cold = order[:k], order[k:]
            up_hot_mean = out[hot, 0].mean()
            up_cold_mean = out[cold, 0].mean()
            down_hot_mean = out[hot, 1].mean()
            down_cold_mean = out[cold, 1].mean()
            up_ok = up_hot_mean > up_cold_mean  # up: hot bucket should be ABOVE cold
            down_ok = down_hot_mean < down_cold_mean  # down: hot bucket should be BELOW cold
            print(f"frac={frac:.2f} push={push:.1f}  UP: hot_mean={up_hot_mean:.3f} "
                  f"cold_mean={up_cold_mean:.3f} ok={up_ok}  |  DOWN: hot_mean={down_hot_mean:.3f} "
                  f"cold_mean={down_cold_mean:.3f} ok={down_ok}")
            if not (up_ok and down_ok):
                dir_ok = False
    print("\n" + ("DIRECTION CORRECT" if dir_ok else "DIRECTION BUG"))
    sys.exit(0 if (all_ok and dir_ok) else 1)


if __name__ == "__main__":
    main()
