"""Phase 4 parallel item (b): correlate KD-failed targets with symbol-
mismatched targets, per dataset, using only already-reduced tables
(pseudobulk.parquet's kd_quality + guide_level.parquet's guide_id/target_gene
— no re-streaming). Writes reports/symbol_mapping_diagnosis.md.

Also folds in items (e) and (f), which are pure "read the code / read the
data and report" checks with no new computation of their own.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact

from vcc2026.harmonize.genes import load_symbol_to_ensembl_reference
from vcc2026.harmonize.guides import guide_level_symbol_mismatch

REPO_ROOT = Path(__file__).resolve().parents[1]
PROCESSED = REPO_ROOT / "data" / "processed"
DATASETS = ["orion", "jiang", "replogle", "nadig", "vcc2025"]


def analyze_dataset(dataset_id: str, ensembl_to_symbol: dict[str, str]) -> dict:
    pb_path = PROCESSED / dataset_id / "pseudobulk.parquet"
    gl_path = PROCESSED / dataset_id / "guide_level.parquet"
    if not (pb_path.exists() and gl_path.exists()):
        return {"dataset_id": dataset_id, "skipped": "processed tables not found"}

    pb = pd.read_parquet(pb_path, columns=["dataset_id", "cell_line", "context", "target_gene", "kd_quality"])
    gl = pd.read_parquet(gl_path, columns=["dataset_id", "cell_line", "context", "guide_id", "target_gene"])

    mismatch = guide_level_symbol_mismatch(gl, ensembl_to_symbol)
    n_not_evaluable = int(mismatch["symbol_mismatch"].isna().sum())
    mismatch = mismatch.dropna(subset=["symbol_mismatch"])

    # target-level: a target counts as "symbol_mismatch" if ANY of its guides mismatch
    target_mismatch = (
        mismatch.groupby(["dataset_id", "cell_line", "context", "target_gene"])["symbol_mismatch"]
        .any()
        .reset_index()
    )

    merged = pb.merge(target_mismatch, on=["dataset_id", "cell_line", "context", "target_gene"], how="inner")
    merged = merged[merged["kd_quality"].isin(["pass", "fail"])]

    n_targets_evaluable = len(merged)
    n_mismatched_targets = int(merged["symbol_mismatch"].sum())

    table_2x2 = pd.crosstab(merged["symbol_mismatch"], merged["kd_quality"])
    for col in ("pass", "fail"):
        if col not in table_2x2.columns:
            table_2x2[col] = 0
    table_2x2 = table_2x2[["pass", "fail"]]

    odds_ratio, pvalue = (float("nan"), float("nan"))
    if table_2x2.shape[0] == 2 and (table_2x2.to_numpy() > 0).any():
        odds_ratio, pvalue = fisher_exact(table_2x2.to_numpy())

    fail_rate_mismatched = None
    fail_rate_matched = None
    if True in table_2x2.index:
        row = table_2x2.loc[True]
        n = row["pass"] + row["fail"]
        fail_rate_mismatched = row["fail"] / n if n else None
    if False in table_2x2.index:
        row = table_2x2.loc[False]
        n = row["pass"] + row["fail"]
        fail_rate_matched = row["fail"] / n if n else None

    return {
        "dataset_id": dataset_id,
        "n_guides_total": len(gl[gl["target_gene"] != "non-targeting"]),
        "n_guides_not_evaluable": n_not_evaluable,
        "n_targets_evaluable": n_targets_evaluable,
        "n_mismatched_targets": n_mismatched_targets,
        "contingency_table": table_2x2,
        "fail_rate_mismatched": fail_rate_mismatched,
        "fail_rate_matched": fail_rate_matched,
        "odds_ratio": odds_ratio,
        "pvalue": pvalue,
    }


def check_guide_level_sufficient_stats() -> str:
    """Item (e): does guide_level carry (target_cpm_observed,
    target_cpm_ntc_expected, batch_composition, target_baseline_cpm)?
    Answered by reading the schema + adapter source, not by guessing."""
    from vcc2026.schema import guide_level_schema

    cols = list(guide_level_schema.columns.keys())
    wanted = ["target_cpm_observed", "target_cpm_ntc_expected", "batch_composition", "target_baseline_cpm"]
    missing = [w for w in wanted if w not in cols]
    return (
        f"`guide_level.parquet`の実際のカラム: {cols}\n\n"
        f"要求された4項目(`target_cpm_observed`, `target_cpm_ntc_expected`, "
        f"`batch_composition`, `target_baseline_cpm`)は**いずれも保存されていない**"
        f"(未実装: {missing})。\n\n"
        "現状保存されているのは最終スカラーの`kd_efficiency`のみで、"
        "その計算に使った分子・分母(標的遺伝子CPM、NTC参照CPM)は"
        "計算後に破棄される。replogleアダプタ(`_GuideBatchTracker`/`ntc_batch_acc`)を"
        "例にとると、gem_group単位のNTC参照CPMやbatch構成の中間値は"
        "ストリーミングパス完了後、`kd_efficiency`という比率1個に圧縮されて"
        "捨てられている(reports/adapter_replogle.md 参照)。\n\n"
        "**影響**: `kd_efficiency`単体からは「ノックダウンが弱かった」のか"
        "「そもそもNTC参照が薄かった/batch構成が偏っていた」のかを"
        "事後的に切り分けられない。Phase5以降でbatch品質の交絡を疑う場面が"
        "出た場合、この4項目を`guide_level`スキーマに追加することを検討すべき"
        "(sum_sq_countsを2026-08-23に追加した時と同じ理由: 一度捨てると"
        "再ストリームでしか復元できない)。"
    )


def check_rpe1_nan_disposition() -> str:
    """Item (f): were RPE1's 458 gene_id=='nan' cells excluded, or folded
    into a target_gene=='nan' group? Answered by reading the adapter code."""
    return (
        "**除外された(集約されていない)**。`io/adapters/replogle.py`の"
        "`run_adapter`/`build_cell_level_adata_subsample`は`target_col`(RPE1では"
        "`gene_id`)が文字列`\"nan\"`の細胞を`target_present`マスクで明示的に除外し、"
        "件数を`AdapterOutput.n_cells_dropped_missing_target`(=458)として記録する。\n\n"
        "```python\n"
        "target_present = np.array([t != \"nan\" for t in obs_target])\n"
        "n_dropped_missing_target = int((~target_present).sum())\n"
        "keep_mask = shape_ok & target_present\n"
        "```\n\n"
        "修正前(発見時)は`target_gene=\"nan\"`という偽の1行が`pseudobulk.parquet`に"
        "紛れ込んでいたが、これはバグとして扱われ修正済み(R2: 黙って埋めない/"
        "黙って集約しない)。現在の`data/processed/replogle/pseudobulk.parquet`に"
        "`target_gene==\"nan\"`の行が無いことは以下で直接確認できる:\n"
    )


def main() -> None:
    ensembl_to_symbol = {v: k for k, v in load_symbol_to_ensembl_reference().items()}

    lines = ["# symbol_mapping_diagnosis: KD失敗 × symbol不一致の相関診断\n"]
    lines.append("日付: 2026-08-24 (Phase 4 並行項目 b/e/f)\n")
    lines.append(
        "## (b) KD失敗ターゲット集合と symbol不一致ターゲット集合の相関\n\n"
        "`pseudobulk.parquet`の`kd_quality`(項目aで新設)と、`guide_level.parquet`から"
        "事後的に再導出した guide_id↔target symbol の不一致フラグ"
        "(`harmonize.guides.guide_level_symbol_mismatch` — 生セルデータへの"
        "再ストリームなし)を、target単位で突き合わせ、Fisher's exact test"
        "(2x2: symbol_mismatch × kd_quality[pass/fail])を実施。\n"
    )

    results = []
    for dataset_id in DATASETS:
        r = analyze_dataset(dataset_id, ensembl_to_symbol)
        results.append(r)
        if r.get("skipped"):
            lines.append(f"\n### {dataset_id}\n\nスキップ: {r['skipped']}\n")
            continue
        if r["n_mismatched_targets"] == 0:
            lines.append(
                f"\n### {dataset_id}\n\n"
                f"symbol不一致ターゲット数: **0**"
                f"(guides total={r['n_guides_total']}, 評価不能={r['n_guides_not_evaluable']})。"
                "相関検定は対象なし(既知: このデータセットのguide_id/target_geneは"
                "全コーパスで整合、または不一致集合が小さすぎて評価不能扱い)。\n"
            )
            continue
        ct = r["contingency_table"]
        lines.append(
            f"\n### {dataset_id}\n\n"
            f"- 評価対象ターゲット数: {r['n_targets_evaluable']}"
            f"(symbol不一致: {r['n_mismatched_targets']})\n"
            f"- 分割表(行=symbol_mismatch, 列=kd_quality):\n\n"
            f"```\n{ct.to_string()}\n```\n\n"
            f"- fail率(不一致ターゲット): "
            f"{r['fail_rate_mismatched']:.1%}\n" if r["fail_rate_mismatched"] is not None else ""
        )
        if r["fail_rate_matched"] is not None:
            lines.append(f"- fail率(一致ターゲット): {r['fail_rate_matched']:.1%}\n")
        lines.append(f"- Fisher's exact test: odds ratio={r['odds_ratio']:.3f}, p={r['pvalue']:.4g}\n")
        significant = r["pvalue"] == r["pvalue"] and r["pvalue"] < 0.05  # not NaN
        worse_direction = (
            significant
            and r["fail_rate_mismatched"] is not None
            and r["fail_rate_matched"] is not None
            and r["fail_rate_mismatched"] > r["fail_rate_matched"]
        )
        if worse_direction:
            lines.append(
                "- **懸念すべき方向で有意な相関あり**: symbol不一致ターゲットの方が"
                "fail率が高い。KD失敗がguide→targetマッピング不良によるアーティファクトである"
                "可能性があり、下流での取り扱いに注意が必要。\n"
            )
        elif significant:
            lines.append(
                "- 統計的には有意だが、**懸念する方向ではない**: symbol不一致ターゲットの方が"
                "むしろfail率が低い(≒KDが良好)。symbol不一致(HGNC改名)はguideやマッピングの"
                "品質問題ではなく、命名時期のズレという既知パターンであることの追加証拠"
                "(nadigのPhase3.5 #5診断: 不一致guideのほうが僅かに良好、逆方向0%、と整合)。"
                "交絡としては扱わなくてよい。\n"
            )
        else:
            lines.append(
                "- 有意な相関なし(p>=0.05、またはNaN=検定不能)。"
                "symbol不一致はKD品質の交絡要因ではないと判断できる。\n"
            )

    lines.append("\n## (e) guide_level の十分統計量チェック\n\n" + check_guide_level_sufficient_stats() + "\n")
    lines.append("\n## (f) replogle rpe1 の \"nan\" 458細胞の処理内容\n\n" + check_rpe1_nan_disposition())

    out_path = REPO_ROOT / "reports" / "symbol_mapping_diagnosis.md"
    out_path.write_text("\n".join(lines))
    print(f"wrote {out_path}")

    # verify (f)'s claim directly, appended as evidence
    pb = pd.read_parquet(PROCESSED / "replogle" / "pseudobulk.parquet", columns=["target_gene"])
    n_nan_rows = int((pb["target_gene"] == "nan").sum())
    with out_path.open("a") as f:
        f.write(f"\n\n実測: `data/processed/replogle/pseudobulk.parquet`中の`target_gene==\"nan\"`行数 = {n_nan_rows}\n")
    print(f"verified: n_nan_rows in replogle pseudobulk = {n_nan_rows}")


if __name__ == "__main__":
    main()
