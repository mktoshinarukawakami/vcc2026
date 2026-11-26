"""Sign-accuracy -> FID/REACH oracle simulation (2026-08-27).

Question: sig_jaccard/direction_fidelity ("significant AND sign-matched")
and direction_reach ("depth at which 90% sign-match is maintained") are
both gated on sign accuracy. Measured transfer sign accuracy is ~48.7%
(coinflip). How much would FID/REACH improve if sign accuracy were
improved to 60/70/80/90/100%, holding magnitude at the REAL (oracle)
value wherever sign is correct?

Method: build a synthetic "delta" per (target, gene) directly from
Jurkat's OWN real DE table (log2_fold_change) -- this is an oracle
signal, not orion transfer. For a target sign-accuracy p, flip the sign
of a (1-p) fraction of the SIGNIFICANT (target, gene) pairs (globally
sampled, seeded), leaving magnitude unchanged. Non-significant genes keep
their real (near-zero) lfc untouched. Render via the same bootstrap x
exp(delta) x Poisson mechanism as the plain renderer (no z-shrink/kappa
damping -- delta IS the real lfc, so kappa=1.0 effectively), recompute DE
with compute_de_vcc2026, and score against the real Jurkat bundle to read
off NMAE/PDS/FID/REACH/sig_jaccard at each accuracy level.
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
from build_evaluation_bundle import score_against_bundle  # noqa: E402
from vcc2026.de.recompute import compute_de_vcc2026  # noqa: E402

OUT_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "sign_accuracy_sim"
REPORT_PATH = REPO_ROOT / "reports" / "sign_accuracy_fid_reach_simulation.md"
JURKAT_REAL_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad"
JURKAT_BUNDLE_DIR = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "bundle"
JURKAT_DE_PATH = REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "de.parquet"

SIGN_ACCURACIES = [0.487, 0.6, 0.7, 0.8, 0.9, 1.0]
SEED = 424242


def build_oracle_delta_matrix(real_de: pd.DataFrame, genes: list[str], targets: list[str],
                               sign_accuracy: float, rng: np.random.Generator) -> dict[str, np.ndarray]:
    gene_pos = {g: i for i, g in enumerate(genes)}
    de_indexed = real_de.set_index(["target", "feature"])["log2_fold_change"]
    sig_pairs = real_de[real_de["p_adj"] < 0.05][["target", "feature"]]
    sig_pairs = sig_pairs[sig_pairs["target"].isin(targets) & sig_pairs["feature"].isin(gene_pos)]

    n_sig = len(sig_pairs)
    n_flip = int(round((1.0 - sign_accuracy) * n_sig))
    flip_idx = rng.choice(n_sig, size=n_flip, replace=False) if n_flip > 0 else np.array([], dtype=int)
    flip_set = set(map(tuple, sig_pairs.iloc[flip_idx][["target", "feature"]].to_numpy()))

    delta = {t: np.zeros(len(genes), dtype=np.float64) for t in targets}
    for (t, f), lfc in de_indexed.items():
        if t not in delta or f not in gene_pos:
            continue
        val = -lfc if (t, f) in flip_set else lfc
        delta[t][gene_pos[f]] = val
    return delta, n_sig, n_flip


def build_oracle_prediction(real: ad.AnnData, real_de: pd.DataFrame, sign_accuracy: float,
                             seed: int) -> tuple[ad.AnnData, int, int]:
    genes = list(real.var_names)
    ntc_mask = (real.obs["target_gene"] == "non-targeting").to_numpy()
    ntc_X = np.asarray(real.X[ntc_mask].todense() if hasattr(real.X, "todense") else real.X[ntc_mask], dtype=np.float64)
    n_ctrl = ntc_X.shape[0]
    targets = [t for t in real.obs["target_gene"].unique() if t != "non-targeting"]

    rng_master = np.random.default_rng(seed)
    delta, n_sig, n_flip = build_oracle_delta_matrix(real_de, genes, targets, sign_accuracy, rng_master)

    rows, target_col = [ntc_X.astype(np.int64)], ["non-targeting"] * n_ctrl
    for pert in targets:
        n = int((real.obs["target_gene"] == pert).sum())
        rng = np.random.default_rng(rng_master.integers(0, 2**31 - 1))
        idx = rng.integers(0, n_ctrl, size=n)
        base = ntc_X[idx].copy()
        d = np.clip(delta[pert], -3.0, 3.0)
        modified = base * (2.0 ** d[None, :])
        final = rng.poisson(modified).astype(np.float64)
        rows.append(final.astype(np.int64))
        target_col += [pert] * n

    X = np.vstack(rows).astype(np.int64)
    obs = pd.DataFrame({"target_gene": target_col})
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes)), n_sig, n_flip


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("loading Jurkat v2 real data + DE table...")
    real = ad.read_h5ad(JURKAT_REAL_PATH)
    real_de = pd.read_parquet(JURKAT_DE_PATH)

    rows = []
    for acc in SIGN_ACCURACIES:
        print(f"sign_accuracy={acc}...")
        pred, n_sig, n_flip = build_oracle_prediction(real, real_de, acc, seed=SEED)
        pred_path = OUT_DIR / f"pred_acc{acc}.h5ad"
        pred.write_h5ad(pred_path)
        label = f"acc_{acc}"
        score_against_bundle(label, pred_path, JURKAT_REAL_PATH, JURKAT_BUNDLE_DIR, OUT_DIR)
        run_dir = OUT_DIR / f"run_{label}"
        agg = pd.read_csv(run_dir / "agg_results.csv")
        mean_row = agg[agg["statistic"] == "mean"].iloc[0]
        rows.append({
            "sign_accuracy": acc,
            "n_sig_pairs": n_sig,
            "n_flipped": n_flip,
            "nmae_raw": mean_row["de_wilcoxon_lfc_nmae"],
            "pds_cosine": mean_row["pds_cosine"],
            "reach_raw": mean_row["de_wilcoxon_direction_reach_raw"],
            "fid_raw": mean_row["de_wilcoxon_direction_fidelity_yield_raw"],
            "sig_jaccard_raw": mean_row["de_wilcoxon_sig_jaccard"],
        })
        pred_path.unlink()
        print(f"  nmae={rows[-1]['nmae_raw']:.4f} pds={rows[-1]['pds_cosine']:.4f} "
              f"reach={rows[-1]['reach_raw']:.4f} fid={rows[-1]['fid_raw']:.4f} "
              f"jaccard={rows[-1]['sig_jaccard_raw']:.4f}")

    df = pd.DataFrame(rows)
    lines = ["# Sign-accuracy -> FID/REACH oracle simulation (Jurkat real bundle)\n"]
    lines.append("Synthetic delta built directly from Jurkat's own real DE table (oracle magnitude); "
                 "sign of a controlled fraction of significant (target,gene) pairs is flipped to hit "
                 "each target accuracy. 0.487 = measured orion-transfer sign accuracy (anchor); "
                 "1.0 = perfect oracle (upper bound).\n")
    lines.append(df.to_string(index=False))
    lines.append("")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"\nwritten {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
