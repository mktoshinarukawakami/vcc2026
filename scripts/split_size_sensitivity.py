"""Diagnostic item 3 (2026-08-27): is Jurkat/RPE-1's real mean n_real
(667-717) inflated by having ~72-250 cells/target (v2 panel, capped >=200)
vs whatever depth the production 400-cell/200+200-split scoring implies?
Downsample cells/target to several caps and recompute real Wilcoxon DE at
each, tracking how n_real scales with cell count.
"""

from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))
from vcc2026.de.recompute import compute_de_vcc2026  # noqa: E402

REPORT_PATH = REPO_ROOT / "reports" / "split_size_sensitivity.md"
CAPS = [20, 40, 72, 100, 150, 200]
SEED = 2026
MIN_CELLS = 3


def downsample_cap(real: ad.AnnData, cap: int, rng: np.random.Generator) -> ad.AnnData:
    obs = real.obs["target_gene"]
    keep_idx = []
    for t in obs.unique():
        idx = np.flatnonzero((obs == t).to_numpy())
        if t == "non-targeting":
            keep_idx.append(idx)  # keep control cells at full size
            continue
        if len(idx) > cap:
            idx = rng.choice(idx, size=cap, replace=False)
        keep_idx.append(idx)
    keep_idx = np.sort(np.concatenate(keep_idx))
    sub = real[keep_idx].copy()
    counts = sub.obs["target_gene"].value_counts()
    too_few = counts[(counts < MIN_CELLS) & (counts.index != "non-targeting")]
    if len(too_few):
        keep = set(counts[counts >= MIN_CELLS].index) | {"non-targeting"}
        sub = sub[sub.obs["target_gene"].isin(keep)].copy()
    return sub


def main() -> None:
    rng = np.random.default_rng(SEED)
    lines = ["# n_real sensitivity to cells/target (split-size proxy)\n"]
    lines.append("Downsampling Jurkat/RPE-1's v2 real data (>=200 cells/target) to smaller caps and "
                 "recomputing real Wilcoxon DE at each -- tests whether the 667-717 mean n_real reported "
                 "earlier is an artifact of having more cells/target than a 400-cell/200+200-split "
                 "production scenario would give.\n")

    for label, path in [
        ("Jurkat", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad"),
        ("RPE1", REPO_ROOT / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "real.h5ad"),
    ]:
        print(f"=== {label} ===")
        real = ad.read_h5ad(path)
        rows = []
        for cap in CAPS:
            sub = downsample_cap(real, cap, rng)
            de = compute_de_vcc2026(sub, groupby="target_gene").to_pandas()
            n_real = de[de["p_adj"] < 0.05].groupby("target").size()
            all_t = de["target"].unique()
            n_real = n_real.reindex(all_t, fill_value=0)
            rows.append({"cap": cap, "n_targets": len(all_t), "mean_n_real": n_real.mean(),
                         "median_n_real": n_real.median(), "max_n_real": n_real.max()})
            print(f"cap={cap}: mean={n_real.mean():.1f}, median={n_real.median():.0f}, max={n_real.max()}")
        df = pd.DataFrame(rows)
        lines.append(f"## {label}\n")
        lines.append(df.to_string(index=False))
        lines.append("")
        df.to_csv(REPO_ROOT / "reports" / f"split_size_sensitivity_{label}.csv", index=False)

    REPORT_PATH.write_text("\n".join(lines))
    print(f"written {REPORT_PATH}")


if __name__ == "__main__":
    main()
