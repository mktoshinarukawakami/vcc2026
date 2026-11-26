"""K562-GWPS-uncovered target check (2026-09-15, user spec).

The v5 production recipe (K562:HCT:HEK=3:1:1, "sukiyaki") gives K562-GWPS
weight 3 in the vote -- but K562-GWPS covers only 271/300 official targets;
for the other 29, `combine_vote` effectively falls back to Orion HCT116+
HEK293T alone (K562's contribution is zero for those rows, so the weighted
vote degenerates to just the 1:1 Orion pair). Concern (external memo
"detection calibration extending unsupported targets", relayed by user):
these 29 targets get a qualitatively different treatment than the other 271
under v5's high K562 weight, and may be a net drag -- worth checking
(1) whether their predicted profiles look structurally different,
(2) whether their sign-accuracy (on the harness, where we have real DE
ground truth) is worse than K562-covered targets, and (3) their PDS
contribution.

Render-free for (1)/(2): compares RAW source deltas (pc=1e5, pre-vote) sign
against harness real DE, split by whether each harness target is K562-GWPS
-covered or not -- this is a proxy using targets we DO have ground truth
for, standing in for the 29 official (ground-truth-free) targets.

CLI: uv run --no-sync python scripts/k562_uncovered29_check.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import renderer_pds_topline as rpt  # noqa: E402
import bidirectional_ridge_transfer as brt  # noqa: E402
from vcc2026.harmonize.genes import resolve_active_axis, load_symbol_to_ensembl_reference  # noqa: E402

PC = 1e5
ALPHA = 0.05
V5_WEIGHTS = {"orion_HCT116": 1.0, "orion_HEK293T": 1.0, "replogle_K562gwps": 3.0}


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    sym2ens = load_symbol_to_ensembl_reference()

    def to_ens(t):
        return t.split(".")[0] if str(t).startswith("ENSG") else sym2ens.get(t)

    for LINE in ["Jurkat", "RPE1"]:
        de_path = REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "de.parquet"
        de = pd.read_parquet(de_path)
        targets = sorted(de["target"].unique())
        target_ens = [to_ens(t) for t in targets]
        genes = sorted(de["feature"].unique())
        gene_pos = {g: i for i, g in enumerate(genes)}

        k562 = rpt.load_sources(["replogle_K562gwps"], targets, genes, axis_pos, pseudo_count=PC)["replogle_K562gwps"]
        arrs = brt.load_orion_delta_arrays(pseudo_count=PC)
        posh = {t: i for i, t in enumerate(arrs["HCT116"][0])}
        posk = {t: i for i, t in enumerate(arrs["HEK293T"][0])}
        loc2ax = np.array([axis_pos.get(g, -1) for g in genes])
        ok = loc2ax >= 0

        def remap(canon):
            out = {}
            for e, arr in canon.items():
                v = np.zeros(len(genes))
                v[ok] = arr[loc2ax[ok]]
                out[e] = v
            return out

        hct = remap({e: arrs["HCT116"][1][posh[e]].astype(np.float64) for e in target_ens if e in posh})
        hek = remap({e: arrs["HEK293T"][1][posk[e]].astype(np.float64) for e in target_ens if e in posk})
        k562_by_t = {t: k562[t] for t in targets if t in k562}
        hct_by_t = {t: hct[to_ens(t)] for t in targets if to_ens(t) in hct}
        hek_by_t = {t: hek[to_ens(t)] for t in targets if to_ens(t) in hek}

        k562_covered = {t for t in targets if t in k562_by_t and np.any(k562_by_t[t] != 0)}
        k562_uncovered = [t for t in targets if t not in k562_covered]
        print(f"\n[{LINE}] {len(targets)} harness targets: {len(k562_covered)} K562-covered, "
              f"{len(k562_uncovered)} K562-UNCOVERED ({len(k562_uncovered)/len(targets):.1%})", flush=True)

        sources3 = {"orion_HCT116": {t: hct_by_t[t] for t in hct_by_t},
                    "orion_HEK293T": {t: hek_by_t[t] for t in hek_by_t},
                    "replogle_K562gwps": {t: k562_by_t[t] for t in k562_by_t}}
        sv = rpt.donor_svd({s: dict(d) for s, d in sources3.items()}, targets, 4)
        D5, covered = rpt.combine_vote(targets, sv, len(genes), V5_WEIGHTS)
        d5_by_t = {t: D5[i] for i, t in enumerate(targets) if covered[i]}

        # structural check: called-gene count and |delta| norm, covered vs uncovered
        def row_stats(group):
            n_called, norms = [], []
            for t in group:
                v = d5_by_t.get(t)
                if v is None:
                    continue
                n_called.append(int((v != 0).sum()))
                norms.append(float(np.abs(v).sum()))
            return (np.mean(n_called) if n_called else float("nan"),
                    np.mean(norms) if norms else float("nan"), len(n_called))

        nc_cov, norm_cov, n_cov = row_stats(k562_covered)
        nc_unc, norm_unc, n_unc = row_stats(k562_uncovered)
        print(f"  v5 (K562w3) row stats -- covered (n={n_cov}): mean n_called={nc_cov:.1f}, "
              f"mean |D| L1={norm_cov:.2f}", flush=True)
        print(f"  v5 (K562w3) row stats -- UNCOVERED (n={n_unc}): mean n_called={nc_unc:.1f}, "
              f"mean |D| L1={norm_unc:.2f}", flush=True)

        real = de[["target", "feature", "log2_fold_change", "p_adj"]].rename(
            columns={"log2_fold_change": "lr", "p_adj": "par"})
        real = real[real.par < ALPHA]

        def score(name, group):
            n_match = n_denom = 0
            for t in group:
                vec = d5_by_t.get(t)
                if vec is None:
                    continue
                sub = real[real.target == t]
                for feat, lr in zip(sub.feature, sub.lr):
                    gi = gene_pos.get(feat)
                    if gi is None or feat == to_ens(t):
                        continue
                    dv = vec[gi]
                    if dv == 0:
                        continue
                    n_denom += 1
                    if np.sign(dv) == np.sign(lr):
                        n_match += 1
            acc = n_match / n_denom if n_denom else float("nan")
            print(f"  v5 sign-acc [{name}]: {acc:.4f}  (n={n_denom})", flush=True)
            return acc

        score("K562-covered", k562_covered)
        score("K562-UNCOVERED (Orion-solo effectively)", k562_uncovered)


if __name__ == "__main__":
    main()
