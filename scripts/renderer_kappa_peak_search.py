"""Measurement 1 (2026-08-28): top-tier kappa peak search, per line, per
explicit user instruction after tiered-kappa's kappa=0.30 was rejected
(NMAE catastrophe) and the cross-line high-|z| check
(reports/hct116_hek293t_crossline_zband.md) showed sign agreement PLATEAUS
at ~0.66 (|z| 3-5) and then DECLINES at |z|>7/>10 -- there is no
higher-confidence sub-tier to lean on; 0.658-0.66 is the ceiling.

Sweeps top-tier (|z|>3) kappa in {0.02, 0.05, 0.08, 0.12, 0.15}, with the
2-3 and 1-2 tiers scaled PROPORTIONALLY to the original design ratio
(2-3 tier = 0.5x top, 1-2 tier = top/6, matching 0.15/0.30=0.5 and
0.05/0.30=1/6 from the rejected tiered config); |z|<1 stays a literal copy.
group_alloc REMOVED per user instruction (stochastic_round only -- the
"faithful transfer of both correct and wrong signal" diagnosis is accepted,
and independent per-cell rounding noise is an accidental buffer against the
34% wrong-signed fraction that group_alloc removes).
"""

from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
sys.path.insert(0, str(REPO_ROOT / "src"))
import build_vcc_submission_v4 as v4  # noqa: E402
from build_evaluation_bundle import score_against_bundle  # noqa: E402
from renderer_no_poisson import stochastic_round  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402

LINE = sys.argv[1] if len(sys.argv) > 1 else "Jurkat"
TOP_KAPPA = float(sys.argv[2]) if len(sys.argv) > 2 else 0.05
SEEDS = [int(s) for s in sys.argv[3].split(",")] if len(sys.argv) > 3 else [11, 22, 33]

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / f"kpeak_{TOP_KAPPA}"
REPORT_PATH = REPO_ROOT / "reports" / f"renderer_kpeak_{LINE}_{TOP_KAPPA}.md"
REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "real.h5ad"
BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / LINE / "bundle"

CLIP = (-3.0, 3.0)
ALPHA_HIGH = 0.7
MID_KAPPA = TOP_KAPPA * 0.5
LOW_KAPPA = TOP_KAPPA / 6.0
TIERS = [(3.0, np.inf, TOP_KAPPA), (2.0, 3.0, MID_KAPPA), (1.0, 2.0, LOW_KAPPA), (0.0, 1.0, None)]

SCORE_METRICS = ["de_wilcoxon_lfc_nmae", "expr_mse_unbiased_capped_norm",
                  "de_wilcoxon_direction_fidelity_yield_raw", "de_wilcoxon_direction_reach_raw",
                  "de_wilcoxon_sig_jaccard", "pds_cosine", "avg_score"]


def tiered_downstream_and_mask(d, zg):
    abs_z = np.abs(zg)
    downstream = np.zeros_like(d)
    apply_mask = np.zeros_like(d, dtype=bool)
    top_mask = np.zeros_like(d, dtype=bool)
    for lo, hi, kappa in TIERS:
        sel = (abs_z >= lo) & (abs_z < hi)
        if kappa is None:
            continue
        downstream[sel] = np.clip(d[sel] * kappa, *CLIP)
        apply_mask[sel] = True
        if kappa == TOP_KAPPA:
            top_mask[sel] = True
    return downstream, apply_mask, top_mask


def build_prediction(real: ad.AnnData, seed: int) -> ad.AnnData:
    genes = list(real.var_names)
    gene_pos = {g: i for i, g in enumerate(genes)}
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]
    delta, z, self_log2fc = compute_signals_ensembl(genes, targets)

    rng_master = np.random.default_rng(seed)
    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl

    for pert in targets:
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        gi = gene_pos.get(pert)
        non_self_mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            non_self_mask[gi] = False

        downstream, apply_mask, top_mask = tiered_downstream_and_mask(delta[pert], z[pert])
        apply_mask &= non_self_mask
        top_mask &= non_self_mask

        natural = base.astype(np.float64).copy()
        natural[:, apply_mask] *= 2.0 ** downstream[apply_mask][None, :]

        alpha = np.where(top_mask, ALPHA_HIGH, 0.0)
        group_mean = natural.mean(axis=0, keepdims=True)
        modified = alpha[None, :] * group_mean + (1.0 - alpha[None, :]) * natural

        if gi is not None:
            per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=n)
            per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
            modified[:, gi] = base[:, gi] * (2.0 ** per_cell_log2fc)

        original_total = base.sum(axis=1)
        new_total = modified.sum(axis=1)
        restore_factor = np.where(new_total > 0, original_total / np.maximum(new_total, 1e-12), 1.0)
        modified *= restore_factor[:, None]

        final = stochastic_round(modified, rng)
        rows.append(final)
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.int64)
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    real = ad.read_h5ad(REAL_PATH)
    print(f"[{LINE}] TOP_KAPPA={TOP_KAPPA} MID={MID_KAPPA:.4f} LOW={LOW_KAPPA:.4f} seeds={SEEDS}")

    rows = []
    for seed in SEEDS:
        pred = build_prediction(real, seed=seed)
        pred_path = OUT_DIR / f"pred_s{seed}.h5ad"
        pred.write_h5ad(pred_path)
        scored = score_against_bundle(f"s{seed}", pred_path, REAL_PATH, BUNDLE_DIR, OUT_DIR)
        pred_path.unlink()
        row = {"seed": seed}
        for m in SCORE_METRICS:
            sub = scored[scored["metric"] == m]
            if len(sub):
                row[m] = float(sub["from_replicate"].iloc[0])
        rows.append(row)
        print(f"  seed={seed} avg={row.get('avg_score'):.4f} pds={row.get('pds_cosine'):.4f} "
              f"nmae={row.get('de_wilcoxon_lfc_nmae'):.4f}")

    df = pd.DataFrame(rows)
    df.to_csv(REPO_ROOT / "reports" / f"renderer_kpeak_{LINE}_{TOP_KAPPA}.csv", index=False)
    lines = [f"# Kappa peak search: {LINE}, top_kappa={TOP_KAPPA} (mid={MID_KAPPA:.4f}, low={LOW_KAPPA:.4f})\n"]
    lines.append(df.to_string(index=False))
    lines.append("")
    lines.append("| metric | mean | std |")
    lines.append("|---|---|---|")
    for m in SCORE_METRICS:
        lines.append(f"| {m} | {df[m].mean():.4f} | {df[m].std():.4f} |")
    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")


if __name__ == "__main__":
    main()
