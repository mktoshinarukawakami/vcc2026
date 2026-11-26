"""K562-GWPS solo sign-accuracy check (2026-09-11 user spec, item ①).

Render-free: compares RAW source deltas (pc=1e5, pre-vote, pre-zramp,
pre-clip) directly against the harness real DE tables' reference-significant
genes. No prediction/render needed -- this measures whether each source's OWN
delta sign agrees with ground truth on genes we know are truly perturbed.

Sources compared, each restricted to genes/targets where it actually "speaks"
(nonzero delta -- an abstention is excluded, not counted as wrong):
  K562-GWPS alone
  Orion (HCT116+HEK293T unweighted mean sign-vote, 2-source) alone
  3-source vote (current production recipe: donor_svd(k=4) then combine_vote)

If K562-GWPS is near 0.5 (chance), it is actively diluting the vote.

CLI: uv run --no-sync python scripts/k562_solo_sign_acc.py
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

        # K562-GWPS + Orion, canonical -> local (this line's DE-table gene axis)
        k562 = rpt.load_sources(["replogle_K562gwps"], targets, genes, axis_pos, pseudo_count=PC)["replogle_K562gwps"]
        arrs = brt.load_orion_delta_arrays(pseudo_count=PC)
        posh = {t: i for i, t in enumerate(arrs["HCT116"][0])}
        posk = {t: i for i, t in enumerate(arrs["HEK293T"][0])}
        loc2ax = np.array([axis_pos.get(g, -1) for g in genes])
        ok = loc2ax >= 0
        e2i = {e: i for i, e in enumerate(target_ens)}

        def remap(canon):
            out = {}
            for e, arr in canon.items():
                v = np.zeros(len(genes))
                v[ok] = arr[loc2ax[ok]]
                out[e] = v
            return out

        hct = remap({e: arrs["HCT116"][1][posh[e]].astype(np.float64) for e in target_ens if e in posh})
        hek = remap({e: arrs["HEK293T"][1][posk[e]].astype(np.float64) for e in target_ens if e in posk})
        k562_by_ens = {e2i and to_ens(t): k562[t] for t in targets if t in k562}  # keyed by ens for lookup below
        # (rebuild cleanly keyed by target label, not ens, to match de['target'])
        k562_by_t = {t: k562[t] for t in targets if t in k562}
        hct_by_t = {t: hct[to_ens(t)] for t in targets if to_ens(t) in hct}
        hek_by_t = {t: hek[to_ens(t)] for t in targets if to_ens(t) in hek}

        # orion 2-source unweighted sign vote (mirrors combine_vote logic, 2 sources equal weight)
        def orion_vote(t):
            vs = [v for v in (hct_by_t.get(t), hek_by_t.get(t)) if v is not None]
            if not vs:
                return None
            st = np.stack(vs)
            sg = np.sign(st)
            win = np.sign(sg.sum(0))
            agree = (sg == win[None, :]) & (win[None, :] != 0)
            mag = (agree * np.abs(st)).sum(0) / len(vs)
            return win * mag

        # 3-source vote via the real pipeline function (donor_svd + combine_vote)
        sources3 = {"orion_HCT116": {t: hct_by_t[t] for t in hct_by_t},
                    "orion_HEK293T": {t: hek_by_t[t] for t in hek_by_t},
                    "replogle_K562gwps": {t: k562_by_t[t] for t in k562_by_t}}
        sv = rpt.donor_svd({s: dict(d) for s, d in sources3.items()}, targets, 4)
        weights = {s: 1.0 for s in sv}
        D3, covered = rpt.combine_vote(targets, sv, len(genes), weights)
        d3_by_t = {t: D3[i] for i, t in enumerate(targets) if covered[i]}

        real = de[["target", "feature", "log2_fold_change", "p_adj"]].rename(
            columns={"log2_fold_change": "lr", "p_adj": "par"})
        real = real[real.par < ALPHA]

        def score(name, get_vec):
            n_match = n_denom = 0
            for t, sub in real.groupby("target"):
                vec = get_vec(t)
                if vec is None:
                    continue
                for feat, lr in zip(sub.feature, sub.lr):
                    gi = gene_pos.get(feat)
                    if gi is None or feat == to_ens(t):
                        continue
                    dv = vec[gi]
                    if dv == 0:
                        continue  # abstention, excluded
                    n_denom += 1
                    if np.sign(dv) == np.sign(lr):
                        n_match += 1
            acc = n_match / n_denom if n_denom else float("nan")
            print(f"[{LINE}] {name:20s} sign-acc={acc:.4f}  (n={n_denom})", flush=True)
            return acc

        print(f"\n=== {LINE}: ref-sig genes={len(real)} across {real.target.nunique()} targets ===", flush=True)
        score("K562-GWPS alone", lambda t: k562_by_t.get(t))
        score("Orion (2src vote)", orion_vote)
        score("Orion HCT116 alone", lambda t: hct_by_t.get(t))
        score("Orion HEK293T alone", lambda t: hek_by_t.get(t))
        score("3-source vote", lambda t: d3_by_t.get(t))


if __name__ == "__main__":
    main()
