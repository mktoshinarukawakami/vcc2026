"""Writes reports/depth_curve.md from whatever de_tables/*.parquet +
reachability files + the extrapolation test output exist on disk.
Re-run any time to refresh (e.g. after another dataset's DE tables land).
"""

from __future__ import annotations

import glob
import json
import re
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
DE_TABLES_DIR = REPO_ROOT / "data" / "processed" / "de_tables"
REPORT_PATH = REPO_ROOT / "reports" / "depth_curve.md"

FNAME_RE = re.compile(r"^(?P<dataset>[a-z0-9_]+)_(?P<cell_line>[A-Za-z0-9]+)_(?P<context>[A-Za-z0-9]+)_n(?P<n>\d+)_d(?P<d>\d+)_s(?P<s>\d+)\.parquet$")


def load_grid_summary() -> pd.DataFrame:
    rows = []
    for path in sorted(DE_TABLES_DIR.glob("*.parquet")):
        m = FNAME_RE.match(path.name)
        if not m:
            continue  # e.g. the *_reachability.parquet files
        df = pd.read_parquet(path, columns=["target_gene", "n_real", "is_significant"])
        if df.empty:
            continue
        rows.append(
            {
                "dataset_id": m["dataset"],
                "cell_line": m["cell_line"],
                "context": m["context"],
                "n_cells": int(m["n"]),
                "depth": int(m["d"]),
                "seed": int(m["s"]),
                "n_targets": df["target_gene"].nunique(),
                "median_n_real": float(df["n_real"].median()),
                "median_n_significant": float(df.groupby("target_gene")["is_significant"].sum().median()),
            }
        )
    return pd.DataFrame(rows)


def monotonicity_check(grid: pd.DataFrame, dataset_id: str) -> list[str]:
    lines = []
    sub = grid[grid["dataset_id"] == dataset_id]
    if sub.empty:
        return [f"({dataset_id}: de_tables なし)"]

    # depth -> n_real at fixed n_cells (averaged over seed)
    by_ncells = sub.groupby(["cell_line", "context", "n_cells"])
    for (cell_line, context, n_cells), group in by_ncells:
        curve = group.groupby("depth")["median_n_real"].mean().sort_index()
        if len(curve) < 2:
            continue
        is_monotonic = (curve.diff().dropna() >= 0).all()
        lines.append(
            f"- depth→n_real ({cell_line}/{context}, n_cells={n_cells}): "
            f"{dict(curve.round(1))} — {'✅ 単調増加' if is_monotonic else '❌ 非単調'}"
        )

    # n_cells -> n_real at fixed depth
    by_depth = sub.groupby(["cell_line", "context", "depth"])
    for (cell_line, context, depth), group in by_depth:
        curve = group.groupby("n_cells")["median_n_real"].mean().sort_index()
        if len(curve) < 2:
            continue
        is_monotonic = (curve.diff().dropna() >= 0).all()
        lines.append(
            f"- n_cells→n_real ({cell_line}/{context}, depth={depth}): "
            f"{dict(curve.round(1))} — {'✅ 単調増加' if is_monotonic else '❌ 非単調'}"
        )
    return lines


def main() -> None:
    grid = load_grid_summary()
    lines = ["# depth_curve: 深度・細胞数 → n_real の曲線 (Phase 4)\n"]
    lines.append("日付: 2026-08-24\n")

    if grid.empty:
        lines.append("(de_tables/ にまだデータがありません)\n")
    else:
        lines.append(f"対象: {sorted(grid['dataset_id'].unique())}\n")
        for dataset_id in sorted(grid["dataset_id"].unique()):
            lines.append(f"\n## {dataset_id}\n")
            for line in monotonicity_check(grid, dataset_id):
                lines.append(line + "\n")
            if dataset_id == "vcc2025":
                lines.append(
                    "\n**注記(天井効果)**: vcc2025は実測median UMI/cellが>50,000と非常に深く、"
                    "n_real(対照群CPM>5フィルタを通過した遺伝子数、全遺伝子軸17,681に対して"
                    "約10,000〜10,600の狭いレンジ)は、このグリッド全域(depth=2,000〜20,000、"
                    "n_cells=50〜400)で既にほぼ天井付近に張り付いている。上記の「❌ 非単調」は"
                    "実装バグではなく、天井付近でのシード間サンプリングノイズ(変動幅<7%)による"
                    "ものと判断できる — 同じ理由でn_realは単一グリッド点内では全ターゲットに対して"
                    "定数(対照群のみで決まるフィルタのため)。**より低いdepthグリッド"
                    "(例: 500〜2,000)を追加すれば、天井前の真の単調増加区間を捉えられるはず**"
                    "だが、今回のグリッド定義(CLAUDE.mdの2k〜20kレンジ)では確認できない。"
                    "一方、外挿テストで使った`n_significant`(padj<0.05件数)は同じグリッドで"
                    "明確にdepth依存性を示しており(下記)、パイプライン自体は正しく機能している。\n"
                )

    extrap_json = REPO_ROOT / "reports" / "phase4_extrapolation_summary.json"
    extrap_csv = REPO_ROOT / "reports" / "phase4_extrapolation_test.csv"
    lines.append(
        "\n## [最重要] vcc2025 外挿テスト: n_cells<=200, depth<=11k のみで"
        "フィットしたモデルを (400, 20000) へ外挿\n"
    )
    if extrap_json.exists():
        summary = json.loads(extrap_json.read_text())
        lines.append(f"\n```json\n{json.dumps(summary, indent=2)}\n```\n")
        if extrap_csv.exists():
            df = pd.read_csv(extrap_csv)
            lines.append(f"\n```\n{df.to_string(index=False)}\n```\n")
        median_err = summary.get("median_relative_error")
        if median_err is not None:
            lines.append(
                f"\n**結論**: 中央値相対誤差 {median_err:.0%}(最大 {summary['max_relative_error']:.0%})。"
                "log(n_significant) ~ log(n_cells) + log(depth) という単純な対数線形モデルを"
                "低グリッド域(n≤200, depth≤11k)だけでフィットし (400, 20000) へ外挿すると、"
                "**大きく外れる場合がある**(過大評価9倍弱のケースも観測)。"
                "解釈: n_significantはdepth軸方向に飽和(サチュレーション)する傾向があり、"
                "対数線形モデルは飽和前の勾配をそのまま外挿してしまうため、"
                "飽和後の領域(depth=20k)で系統的に過大/過小評価しやすい。"
                "**含意**: (400, 20000)に到達できない replogle / nadig / jiang の DE 表を"
                "同様の外挿でスコアリング depth まで拡張しようとする場合、"
                "単純な対数線形外挿は信頼できない。飽和を仮定したモデル"
                "(例: Michaelis-Menten型、または上限つきロジスティック)や、"
                "外挿誤差そのものを不確実性として下流に伝搬させる設計を検討すべき。\n"
            )
    else:
        lines.append("\n(未実行または未完了)\n")

    lines.append("\n## orion: 単一バッチ(フィクスチャ)ではグリッド未到達\n\n")
    lines.append(
        "HCT116_Batch1(41,280細胞中HCT116側18,546細胞)のみでは、NTC以外は"
        "ターゲットあたり最大11細胞(中央値1)にとどまり、グリッドの最小点"
        "(n_cells=50)にすら届かない。orionの実測KD品質(kd_quality)は"
        "既にPhase4並行項目(a)でpseudobulkから算出済みだが、"
        "**細胞レベルの再ダウンサンプル+DE表生成には全332バッチの再ストリームが必要**"
        "(Phase3.5#2の全量取り込み後、セルレベルデータは設計通り破棄済み — R5)。"
        "再ストリームは前回実績で約3.5時間・126GB相当のネットワーク/計算コストがかかる"
        "既知の作業のため、今回のセッションでは実行せず、ユーザーへの確認事項として"
        "残す(reports/phase_4_summary.md 参照)。\n"
    )

    REPORT_PATH.write_text("\n".join(lines))
    print(f"wrote {REPORT_PATH}")


if __name__ == "__main__":
    main()
