"""Follow-up to nmae_diagnosis.py: isolate self_log2fc's mass-loss + uniform
total-restore from the downstream delta, via a 2x2 ablation on the CURRENT
v4 renderer (restore step stays ON in all four cells of the design -- we are
diagnosing whether restore's uniform redistribution is what's biasing
non-target genes, not removing restore itself; that redesign is step 2).

  A: self_log2fc OFF / downstream delta OFF  (pure resample+Poisson baseline)
  B: self_log2fc ON  / downstream delta OFF  <- primary suspect: does
     restoring total after ONLY the target gene's own knockdown smear a
     systematic bias across all 18,532 untouched genes?
  C: self_log2fc OFF / downstream delta ON   (downstream signal alone)
  D: self_log2fc ON  / downstream delta ON   (= v4-k015's actual renderer)

For each condition: gate-eligible (real control CPM >= 5) NON-TARGET genes'
pred_lfc median / p5 / p95 / fraction positive, pooled across the same
40-pert x 3-context subsample used in nmae_diagnosis.py (seed 777) for
direct comparability with that run's kappa=0 numbers (which correspond to
condition B here, since that run left self_log2fc on and only zeroed delta).

Correction carried over from user feedback: VCC2026's contexts A/B/C are NOT
H1 hESC -- H1 is the 2025 challenge line only; 2026's three contexts are six
undisclosed tissue-derived lines. Do not reason about cross-cell-line
transfer using an H1 assumption anywhere downstream of this script.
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
from nmae_diagnosis import (  # noqa: E402
    CONTROLS_DIR, GATE_CPM_MIN, CELLS_PER_PERT, N_SUBSAMPLE_PERTS,
    real_control_cpm_mean, group_cpm_mean,
)

REPORT_PATH = REPO_ROOT / "reports" / "nmae_diagnosis_b.md"
KAPPA = 0.15  # matches v4-k015, so condition D reproduces that run's magnitude


def build_conditioned(genes, perts, contexts, self_on: bool, delta_on: bool, self_log2fc, delta, z, seed_master: int):
    gene_pos = {g: i for i, g in enumerate(genes)}
    rng_master = np.random.default_rng(seed_master)

    def gen():
        for ctx in contexts:
            a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
            assert list(a.var_names) == genes
            ctrl_X = a.X.tocsr()
            n_ctrl = ctrl_X.shape[0]
            for pert in perts:
                seed = rng_master.integers(0, 2**31 - 1)
                rng = np.random.default_rng(seed)
                idx = rng.integers(0, n_ctrl, size=CELLS_PER_PERT)
                base = ctrl_X[idx].toarray().astype(np.float64)
                original_total = base.sum(axis=1)
                modified = base.copy()
                gi = gene_pos.get(pert)

                if self_on and gi is not None:
                    per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=CELLS_PER_PERT)
                    per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
                    modified[:, gi] *= 2.0 ** per_cell_log2fc

                if delta_on:
                    d, zg = delta[pert], z[pert]
                    shrink = (zg**2) / (zg**2 + v4.LAMBDA)
                    downstream_log2fc = np.clip(d * shrink * KAPPA, *v4.DOWNSTREAM_LOG2FC_CLIP)
                    modified *= 2.0 ** downstream_log2fc[None, :]

                # restore stays ON in every condition -- that mechanic itself is what's
                # under test, not something to ablate away here (step 2 redesigns it).
                new_total = modified.sum(axis=1)
                with np.errstate(divide="ignore", invalid="ignore"):
                    restore_factor = np.where(new_total > 0, original_total / new_total, 1.0)
                modified *= restore_factor[:, None]

                noisy = rng.poisson(modified).astype(np.float64)
                yield pert, ctx, noisy

    return gen()


def summarize_condition(label, group_iter, ctrl_cpm, genes, gene_pos):
    non_target_gate_lfc = []
    for pert, ctx, counts in group_iter:
        pred_cpm, _ = group_cpm_mean(counts)
        lfc = np.log2((pred_cpm + 1e-9) / (ctrl_cpm[ctx] + 1e-9))
        gi = gene_pos.get(pert)
        mask = np.ones(len(genes), dtype=bool)
        if gi is not None:
            mask[gi] = False
        gate_mask = mask & (ctrl_cpm[ctx] >= GATE_CPM_MIN)
        non_target_gate_lfc.append(lfc[gate_mask])
    arr = np.concatenate(non_target_gate_lfc)
    return {
        "label": label,
        "n": len(arr),
        "median": float(np.median(arr)),
        "p5": float(np.percentile(arr, 5)),
        "p95": float(np.percentile(arr, 95)),
        "frac_positive": float((arr > 0).mean()),
        "frac_negative": float((arr < 0).mean()),
        "mean": float(arr.mean()),
    }


def main() -> None:
    genes_ctrl = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    all_perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    contexts = ["A", "B", "C"]
    gene_pos = {g: i for i, g in enumerate(genes_ctrl)}

    print("loading real control CPM means per context...")
    ctrl_cpm = {}
    for ctx in contexts:
        m, genes_c, _ = real_control_cpm_mean(ctx)
        assert genes_c == genes_ctrl
        ctrl_cpm[ctx] = m

    print("computing orion transfer signals (self_log2fc, delta, z)...")
    self_log2fc, delta, z = v4.compute_signals(genes_ctrl, all_perts)

    rng = np.random.default_rng(777)  # same seed as nmae_diagnosis.py's kappa0 subsample
    sub_perts = list(rng.choice(all_perts, size=N_SUBSAMPLE_PERTS, replace=False))
    print(f"using the same {N_SUBSAMPLE_PERTS}-pert subsample as nmae_diagnosis.py for comparability")

    conditions = [
        ("A: self OFF / delta OFF", False, False, 9101),
        ("B: self ON  / delta OFF", True, False, 9102),
        ("C: self OFF / delta ON ", False, True, 9103),
        ("D: self ON  / delta ON  (= v4-k015-like)", True, True, 9104),
    ]

    results = []
    for label, self_on, delta_on, seed in conditions:
        print(f"running {label} ...")
        gen = build_conditioned(genes_ctrl, sub_perts, contexts, self_on, delta_on, self_log2fc, delta, z, seed)
        res = summarize_condition(label, gen, ctrl_cpm, genes_ctrl, gene_pos)
        results.append(res)
        print(res)

    lines = []
    lines.append("# NMAE diagnosis, part B: self_log2fc vs downstream delta ablation\n")
    lines.append(f"gate該当 = 実測対照 CPM >= {GATE_CPM_MIN}. 全て non-target 遺伝子限定。")
    lines.append(f"サブサンプル: 同一の {N_SUBSAMPLE_PERTS} 摂動 x 3 コンテキスト (seed=777, nmae_diagnosis.py と同一)。")
    lines.append(f"kappa={KAPPA} (v4-k015 と同一)。restore ステップは全条件で ON (今回はこの機構自体を検証対象とし、まだ外していない)。\n")
    lines.append("**訂正**: VCC2026 の A/B/C は H1 hESC ではない。H1 は2025チャレンジの株。"
                  "2026 の3コンテキストは非公開の6組織由来株。以前の報告書の当該記述は誤り、以後使用しない。\n")

    lines.append("| condition | n | median | p5 | p95 | frac_positive | frac_negative | mean |")
    lines.append("|---|---|---|---|---|---|---|---|")
    for r in results:
        lines.append(f"| {r['label']} | {r['n']} | {r['median']:.5f} | {r['p5']:.4f} | {r['p95']:.4f} | "
                      f"{r['frac_positive']*100:.2f}% | {r['frac_negative']*100:.2f}% | {r['mean']:.5f} |")
    lines.append("")

    a, b, c, d = results
    lines.append("## 判定\n")
    if abs(b["median"]) > 3 * max(abs(a["median"]), 1e-6) and (b["frac_positive"] > 0.55 or b["frac_positive"] < 0.45):
        lines.append(f"**条件Bで中央値が0から明確に離れ ({b['median']:.5f})、符号分布も偏っている "
                      f"(positive={b['frac_positive']*100:.1f}%)。仮説は支持される**: "
                      "self_log2fc による質量ロスの一律 total 復元が、全 non-target 遺伝子に系統的な"
                      "バイアスを注入している。")
    else:
        lines.append(f"条件Bの中央値は {b['median']:.5f} (条件Aは {a['median']:.5f})、"
                      f"positive比率は {b['frac_positive']*100:.1f}% (条件Aは {a['frac_positive']*100:.1f}%)。"
                      "仮説通りの明確な系統バイアスは確認できなかった。")
    lines.append(f"\n参考: 条件A(何もしない基準)の中央値={a['median']:.5f}, positive比率={a['frac_positive']*100:.2f}%。"
                 f"条件C(downstreamのみ)の中央値={c['median']:.5f}, positive比率={c['frac_positive']*100:.2f}%。"
                 f"条件D(実際のv4-k015相当)の中央値={d['median']:.5f}, positive比率={d['frac_positive']*100:.2f}%。")

    text = "\n".join(lines)
    REPORT_PATH.write_text(text)
    print(f"written {REPORT_PATH}")
    print(text)


if __name__ == "__main__":
    main()
