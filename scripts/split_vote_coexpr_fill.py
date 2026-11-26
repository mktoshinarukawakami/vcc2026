"""Task 2 sizing (2026-09-08): quantify the 3-source split-vote genes that
`renderer_pds_topline.combine_vote` currently drops to exactly 0, and measure
how well the recipient's own control co-expression sign fills them.

combine_vote, per (target, gene): win = sign(sum_j w_j * sign(delta_j)) over
the covered sources. Genes where win == 0 (a 1-vs-1 sign tie, or two sources
with opposite sign) get `final = win * mag = 0` -- no contribution. This
script classifies every (target, gene) of the harness panels into:

  full     : all covered sources share a nonzero sign
  partial  : win != 0 but >=1 covered source dissents / is zero
  SPLIT    : win == 0 AND >=1 covered source carried a nonzero signal  <-- fill target
  null     : all covered sources are 0 (genuine no-signal)

and, on the real-significant subset (each line's own Wilcoxon DE, p_adj<0.05,
target != gene), reports for the SPLIT class:
  - how many real-sig SPLIT pairs there are (coverage the fill would add)
  - co-expression fill sign accuracy on them  (-sign(r(t,g)), r across the
    line's own NTC cells, log1p CPM)          -- vs the 0.5 they get now
  - for comparison, the same on `partial` and `full`.

Run at pseudo_count 0 and 1e5 to see whether shrinkage grows the SPLIT class
(smaller magnitudes -> more near-zero sign ties).

CLI: uv run --no-sync python scripts/split_vote_coexpr_fill.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
sys.path.insert(0, str(REPO / "src"))
import anndata as ad  # noqa: E402
import renderer_pds_topline as rpt  # noqa: E402
from coexpression_sign_predict import compute_target_rows_corr  # noqa: E402
from transfer_hit_rate import compute_signals_ensembl  # noqa: E402  (unused but keeps import parity)
from vcc2026.harmonize.genes import resolve_active_axis  # noqa: E402

REPORT = REPO / "reports" / "split_vote_coexpr_fill.md"
PSEUDO_COUNTS = [0.0, 1e5]
LINES = [
    ("Jurkat", REPO / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "de.parquet",
     REPO / "data" / "interim" / "eval_bundle_v2" / "Jurkat" / "real.h5ad"),
    ("RPE1", REPO / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "de.parquet",
     REPO / "data" / "interim" / "eval_bundle_v2" / "RPE1" / "real.h5ad"),
]


def classify(sources: dict, targets: list[str], genes: list[str], weights: dict):
    """Per (target i, gene g): 0 null, 1 full, 2 partial, 3 SPLIT.  + the voted sign."""
    active = list(sources.keys())
    w = np.array([weights.get(s, 1.0) for s in active], dtype=np.float64)
    w = w / w.sum()
    G = len(genes)
    klass = np.zeros((len(targets), G), dtype=np.int8)
    win_sign = np.zeros((len(targets), G), dtype=np.int8)
    for i, t in enumerate(targets):
        idx = [j for j, s in enumerate(active) if t in sources[s]]
        if not idx:
            continue
        st = np.stack([sources[active[j]][t] for j in idx], axis=0)     # (k, G)
        wi = w[idx][:, None]
        sg = np.sign(st)
        any_sig = (sg != 0).any(axis=0)
        win = np.sign((wi * sg).sum(axis=0))
        win_sign[i] = win.astype(np.int8)
        n_nonzero_src = (sg != 0).sum(axis=0)
        all_agree = (n_nonzero_src == len(idx)) & (np.abs((sg == sg[0:1]).all(axis=0)))  # all covered sources nonzero & same sign
        # simpler: full = win!=0 and every covered source's sign == win and nonzero
        full = (win != 0) & ((sg == win[None, :]).all(axis=0))
        split = (win == 0) & any_sig
        partial = (win != 0) & ~full
        klass[i] = np.where(split, 3, np.where(full, 1, np.where(partial, 2, 0))).astype(np.int8)
    return klass, win_sign


def main() -> None:
    axis = resolve_active_axis()
    axis_pos = {g: i for i, g in enumerate(axis.ensembl_ids)}
    out = ["# Split-vote genes and co-expression fill (harness)\n",
           "combine_vote drops win==0 genes to exactly 0. This measures the "
           "real-significant SPLIT pairs a co-expression fill would add, and its "
           "sign accuracy on them.\n"]

    for pc in PSEUDO_COUNTS:
        out.append(f"\n## pseudo_count = {pc:g}\n")
        for label, de_path, real_path in LINES:
            de = pd.read_parquet(de_path)
            sig = de[(de["p_adj"] < 0.05) & (de["target"] != de["feature"])][
                ["target", "feature", "log2_fold_change"]]
            targets = sig["target"].unique().tolist()
            real = ad.read_h5ad(real_path)
            genes = list(real.var_names)
            gpos = {g: i for i, g in enumerate(genes)}
            weights = {s: 1.0 for s in rpt.SOURCE3}
            sources = rpt.load_sources(rpt.SOURCE3, targets, genes, axis_pos, pseudo_count=pc)
            klass, win = classify(sources, targets, genes, weights)
            r_rows = compute_target_rows_corr(real, targets, genes)
            tpos = {t: i for i, t in enumerate(targets)}

            # over ALL genes: class fractions (mean per covered target)
            cov = np.array([any(t in sources[s] for s in sources) for t in targets])
            fr = {}
            for name, kv in (("full", 1), ("partial", 2), ("SPLIT", 3), ("null", 0)):
                fr[name] = float((klass[cov] == kv).mean())
            gpp_split = float((klass[cov] == 3).sum(axis=1).mean())

            # real-sig subset
            rows = []
            for t, g, lfc in sig.itertuples(index=False):
                ti, gi = tpos.get(t), gpos.get(g)
                if ti is None or gi is None:
                    continue
                rs = np.sign(lfc)
                if rs == 0:
                    continue
                rr = r_rows.get(t)
                rval = rr[gi] if rr is not None else 0.0
                cx_sign = -np.sign(rval) if rval != 0 else np.nan
                rows.append((int(klass[ti, gi]), int(win[ti, gi]), rs, cx_sign, abs(rval)))
            df = pd.DataFrame(rows, columns=["klass", "win", "real_sign", "cx_sign", "abs_r"])

            out.append(f"### {label}  ({len(df)} real-sig pairs; {int(cov.sum())} covered targets)\n")
            out.append(f"- all-gene class mix (mean/target): full {fr['full']*100:.1f}%  "
                       f"partial {fr['partial']*100:.1f}%  **SPLIT {fr['SPLIT']*100:.2f}%**  null {fr['null']*100:.1f}%  "
                       f"| SPLIT genes/target = {gpp_split:.0f}")
            out.append("| class | n real-sig | % of real-sig | vote-sign acc | coexpr-fill acc | coexpr yield (2a-1)*cov |")
            out.append("|---|---|---|---|---|---|")
            n_tot = len(df)
            for name, kv in (("full", 1), ("partial", 2), ("SPLIT", 3)):
                sub = df[df["klass"] == kv]
                if not len(sub):
                    out.append(f"| {name} | 0 | - | - | - | - |")
                    continue
                vs = sub[sub["win"] != 0]
                vacc = float((vs["win"] == vs["real_sign"]).mean()) if len(vs) else float("nan")
                cf = sub[sub["cx_sign"].notna()]
                cacc = float((cf["cx_sign"] == cf["real_sign"]).mean()) if len(cf) else float("nan")
                covfrac = len(sub) / n_tot
                yld = (2 * cacc - 1) * covfrac if np.isfinite(cacc) else float("nan")
                out.append(f"| {name} | {len(sub)} | {covfrac*100:.1f}% | "
                           f"{vacc:.3f} | **{cacc:.3f}** | {yld:.4f} |")
            out.append("")
            print(f"[pc={pc:g}] {label}: SPLIT real-sig = {int((df['klass']==3).sum())} "
                  f"({(df['klass']==3).mean()*100:.1f}%), coexpr-fill acc = "
                  f"{float((df[df.klass==3].cx_sign.dropna() == df[df.klass==3].real_sign[df[df.klass==3].cx_sign.notna()]).mean()):.3f}",
                  flush=True)
            del real, sources, r_rows

    REPORT.write_text("\n".join(out))
    print(f"\nwritten {REPORT}", flush=True)


if __name__ == "__main__":
    main()
