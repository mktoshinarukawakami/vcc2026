"""2026-10-02 user spec, item 3: estimate the n_real distribution from
already-on-disk real perturbed-cell data (Jurkat/RPE1/H1 harness bundles),
using the SAME pdex procedure as production -- reusing the ALREADY-COMPUTED
real DE tables (data/interim/eval_bundle_v2/{line}/de.parquet, built
2026-09-09 with the pdex backend, per the pdex-harness-scoring memory), not
recomputing. Also checks whether each target's OWN effect strength in the
source vote data (Orion HCT116 delta norm) rank-correlates with its n_real,
to inform a future per-target K choice.

CLI: uv run --no-sync python scripts/n_real_distribution_check.py
  (no pdex needed here -- just reading parquet + rpt.load_sources, works
  in the main locked env)
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import polars as pl
from scipy.stats import spearmanr

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference, resolve_active_axis  # noqa: E402
import renderer_pds_topline as rpt  # noqa: E402

LINES = ["Jurkat", "RPE1", "H1"]


def main() -> None:
    sym2ens = load_symbol_to_ensembl_reference()
    axis = resolve_active_axis()
    gene_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}

    all_n_real = []
    per_line_targets_ens = {}
    report_lines = ["# n_real distribution from real perturbed-cell data (2026-10-02)\n"]

    for line in LINES:
        df = pl.read_parquet(REPO / "data" / "interim" / "eval_bundle_v2" / line / "de.parquet")
        n_real = (df.filter(pl.col("p_adj") < 0.05).group_by("target").len()
                 .rename({"len": "n_real"}))
        all_targets_in_table = df.select("target").unique()
        n_real = all_targets_in_table.join(n_real, on="target", how="left").fill_null(0)
        s = n_real["n_real"].to_numpy()
        targets = n_real["target"].to_list()
        print(f"[{line}] n={len(s)} targets. n_real stats: "
              f"p10={np.percentile(s,10):.1f} p50={np.percentile(s,50):.1f} "
              f"p90={np.percentile(s,90):.1f} p99={np.percentile(s,99):.1f} max={s.max():.0f}", flush=True)
        report_lines.append(f"\n## {line} (n={len(s)} targets)\n\n"
                            f"n_real: p10={np.percentile(s,10):.1f} p50={np.percentile(s,50):.1f} "
                            f"p90={np.percentile(s,90):.1f} p99={np.percentile(s,99):.1f} max={s.max():.0f}\n")
        all_n_real.append(pd.DataFrame({"line": line, "target": targets, "n_real": s}))

        # resolve to Ensembl for the rank-correlation check
        ens_targets = []
        for t in targets:
            if t.startswith("ENSG"):
                ens_targets.append(t)
            else:
                ens_targets.append(sym2ens.get(t))
        per_line_targets_ens[line] = ens_targets

    pooled = pd.concat(all_n_real, ignore_index=True)
    s_all = pooled["n_real"].to_numpy()
    print(f"\n[POOLED, n={len(s_all)}] n_real: p10={np.percentile(s_all,10):.1f} "
          f"p50={np.percentile(s_all,50):.1f} p90={np.percentile(s_all,90):.1f} "
          f"p99={np.percentile(s_all,99):.1f} max={s_all.max():.0f}", flush=True)
    report_lines.append(f"\n## Pooled (n={len(s_all)})\n\n"
                        f"n_real: p10={np.percentile(s_all,10):.1f} p50={np.percentile(s_all,50):.1f} "
                        f"p90={np.percentile(s_all,90):.1f} p99={np.percentile(s_all,99):.1f} max={s_all.max():.0f}\n")

    # rank correlation: n_real vs Orion HCT116 delta norm, per line + pooled
    print("\nloading Orion HCT116 source deltas for rank-correlation check...", flush=True)
    report_lines.append("\n## Rank correlation: n_real vs source (Orion HCT116) delta norm\n")
    all_pairs_x, all_pairs_y = [], []
    for line in LINES:
        ens_targets = per_line_targets_ens[line]
        valid_mask = [e is not None for e in ens_targets]
        valid_ens = [e for e, v in zip(ens_targets, valid_mask) if v]
        src = rpt.load_sources(["orion_HCT116"], valid_ens, axis.ensembl_ids, gene_pos, pseudo_count=1e5)["orion_HCT116"]
        n_real_line = pooled[pooled.line == line]["n_real"].to_numpy()[valid_mask]
        norms, nreals = [], []
        for e, nr in zip(valid_ens, n_real_line):
            if e in src:
                norms.append(float(np.linalg.norm(src[e])))
                nreals.append(nr)
        if len(norms) >= 10:
            rho, pval = spearmanr(norms, nreals)
            print(f"  [{line}] n={len(norms)} spearman(n_real, |Orion HCT116 delta|) = {rho:.4f} (p={pval:.2e})", flush=True)
            report_lines.append(f"\n{line}: n={len(norms)}, spearman rho={rho:.4f} (p={pval:.2e})\n")
            all_pairs_x.extend(norms)
            all_pairs_y.extend(nreals)
        else:
            print(f"  [{line}] only {len(norms)} targets with Orion coverage, skipping", flush=True)

    if len(all_pairs_x) >= 10:
        rho, pval = spearmanr(all_pairs_x, all_pairs_y)
        print(f"\n[POOLED] n={len(all_pairs_x)} spearman(n_real, |Orion HCT116 delta|) = {rho:.4f} (p={pval:.2e})", flush=True)
        report_lines.append(f"\nPooled: n={len(all_pairs_x)}, spearman rho={rho:.4f} (p={pval:.2e})\n")

    out = REPO / "reports" / "n_real_distribution_check.md"
    out.write_text("\n".join(report_lines))
    print(f"\nwritten {out}", flush=True)
    print("=== ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
