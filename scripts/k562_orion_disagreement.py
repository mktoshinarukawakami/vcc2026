"""K562-GWPS vs Orion (2-line merged vote) disagreement analysis (2026-09-11,
user spec): when the two sides disagree on sign, which one is more often right
against real Jurkat/RPE1 DE? Directly derives the empirical vote weight ratio.

Render-free -- uses the same donor_svd(k=4)-cleaned per-source deltas the
production vote consumes, compared directly against ref-significant real DE.

CLI: uv run --no-sync python scripts/k562_orion_disagreement.py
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


def orion_vote(hct_t, hek_t):
    vs = [v for v in (hct_t, hek_t) if v is not None]
    if not vs:
        return None
    st = np.stack(vs)
    sg = np.sign(st)
    win = np.sign(sg.sum(0))
    agree = (sg == win[None, :]) & (win[None, :] != 0)
    mag = (agree * np.abs(st)).sum(0) / len(vs)
    return win * mag


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    sym2ens = load_symbol_to_ensembl_reference()

    def to_ens(t):
        return t.split(".")[0] if str(t).startswith("ENSG") else sym2ens.get(t)

    for LINE in ["Jurkat", "RPE1"]:
        de = pd.read_parquet(REPO / "data" / "interim" / "eval_bundle_v2" / LINE / "de.parquet")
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

        def remap(arr):
            v = np.zeros(len(genes))
            v[ok] = arr[loc2ax[ok]]
            return v

        hct_by_t = {t: remap(arrs["HCT116"][1][posh[e]].astype(np.float64))
                    for t, e in zip(targets, target_ens) if e in posh}
        hek_by_t = {t: remap(arrs["HEK293T"][1][posk[e]].astype(np.float64))
                    for t, e in zip(targets, target_ens) if e in posk}

        # donor_svd(k=4) clean, same as production, on all 3 raw sources jointly
        sources3 = {"orion_HCT116": hct_by_t, "orion_HEK293T": hek_by_t, "replogle_K562gwps": k562}
        sv = rpt.donor_svd({s: dict(d) for s, d in sources3.items()}, targets, 4)

        real = de[["target", "feature", "log2_fold_change", "p_adj"]].rename(
            columns={"log2_fold_change": "lr", "p_adj": "par"})
        real = real[real.par < ALPHA]

        n_agree = n_dis = n_k562_win = n_orion_win = n_both_wrong = 0
        n_k562_only = n_orion_only = n_neither = 0
        for t, sub in real.groupby("target"):
            kv = sv["replogle_K562gwps"].get(t)
            ov = orion_vote(sv["orion_HCT116"].get(t), sv["orion_HEK293T"].get(t))
            tens = to_ens(t)
            for feat, lr in zip(sub.feature, sub.lr):
                if feat == tens:
                    continue
                gi = gene_pos.get(feat)
                if gi is None:
                    continue
                kd = kv[gi] if kv is not None else 0.0
                od = ov[gi] if ov is not None else 0.0
                k_speaks, o_speaks = kd != 0, od != 0
                if k_speaks and o_speaks:
                    if np.sign(kd) == np.sign(od):
                        n_agree += 1
                    else:
                        n_dis += 1
                        k_right = np.sign(kd) == np.sign(lr)
                        o_right = np.sign(od) == np.sign(lr)
                        if k_right and not o_right:
                            n_k562_win += 1
                        elif o_right and not k_right:
                            n_orion_win += 1
                        else:
                            n_both_wrong += 1
                elif k_speaks:
                    n_k562_only += 1
                elif o_speaks:
                    n_orion_only += 1
                else:
                    n_neither += 1

        print(f"\n=== {LINE} ===", flush=True)
        print(f"both speak, AGREE: {n_agree}", flush=True)
        print(f"both speak, DISAGREE: {n_dis}  "
              f"(K562-right-only={n_k562_win}, Orion-right-only={n_orion_win}, "
              f"both-wrong={n_both_wrong}, both-right=impossible-by-construction)", flush=True)
        decided = n_k562_win + n_orion_win
        if decided:
            print(f"  -> of DECIDED disagreements: K562 right {n_k562_win/decided:.1%}  "
                  f"Orion right {n_orion_win/decided:.1%}  "
                  f"=> implied weight ratio K562:Orion = {n_k562_win/decided:.2f}:{n_orion_win/decided:.2f}", flush=True)
        print(f"K562-only speaks: {n_k562_only}   Orion-only speaks: {n_orion_only}   neither: {n_neither}", flush=True)


if __name__ == "__main__":
    main()
