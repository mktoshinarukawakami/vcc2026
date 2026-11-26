# symbol_mapping_diagnosis: KD失敗 × symbol不一致の相関診断

日付: 2026-08-24 (Phase 4 並行項目 b/e/f)

## (b) KD失敗ターゲット集合と symbol不一致ターゲット集合の相関

`pseudobulk.parquet`の`kd_quality`(項目aで新設)と、`guide_level.parquet`から事後的に再導出した guide_id↔target symbol の不一致フラグ(`harmonize.guides.guide_level_symbol_mismatch` — 生セルデータへの再ストリームなし)を、target単位で突き合わせ、Fisher's exact test(2x2: symbol_mismatch × kd_quality[pass/fail])を実施。


### orion

symbol不一致ターゲット数: **0**(guides total=39663, 評価不能=6)。相関検定は対象なし(既知: このデータセットのguide_id/target_geneは全コーパスで整合、または不一致集合が小さすぎて評価不能扱い)。


### jiang

symbol不一致ターゲット数: **0**(guides total=921, 評価不能=0)。相関検定は対象なし(既知: このデータセットのguide_id/target_geneは全コーパスで整合、または不一致集合が小さすぎて評価不能扱い)。


### replogle

- 評価対象ターゲット数: 3929(symbol不一致: 42)
- 分割表(行=symbol_mismatch, 列=kd_quality):

```
kd_quality       pass  fail
symbol_mismatch            
False            3395   492
True               42     0
```

- fail率(不一致ターゲット): 0.0%

- fail率(一致ターゲット): 12.7%

- Fisher's exact test: odds ratio=0.000, p=0.007649

- 統計的には有意だが、**懸念する方向ではない**: symbol不一致ターゲットの方がむしろfail率が低い(≒KDが良好)。symbol不一致(HGNC改名)はguideやマッピングの品質問題ではなく、命名時期のズレという既知パターンであることの追加証拠(nadigのPhase3.5 #5診断: 不一致guideのほうが僅かに良好、逆方向0%、と整合)。交絡としては扱わなくてよい。


### nadig

- 評価対象ターゲット数: 4252(symbol不一致: 68)
- 分割表(行=symbol_mismatch, 列=kd_quality):

```
kd_quality       pass  fail
symbol_mismatch            
False            3633   551
True               67     1
```

- fail率(不一致ターゲット): 1.5%

- fail率(一致ターゲット): 13.2%

- Fisher's exact test: odds ratio=0.098, p=0.001547

- 統計的には有意だが、**懸念する方向ではない**: symbol不一致ターゲットの方がむしろfail率が低い(≒KDが良好)。symbol不一致(HGNC改名)はguideやマッピングの品質問題ではなく、命名時期のズレという既知パターンであることの追加証拠(nadigのPhase3.5 #5診断: 不一致guideのほうが僅かに良好、逆方向0%、と整合)。交絡としては扱わなくてよい。


### vcc2025

symbol不一致ターゲット数: **0**(guides total=158, 評価不能=0)。相関検定は対象なし(既知: このデータセットのguide_id/target_geneは全コーパスで整合、または不一致集合が小さすぎて評価不能扱い)。


## (e) guide_level の十分統計量チェック

`guide_level.parquet`の実際のカラム: ['dataset_id', 'cell_line', 'context', 'guide_id', 'target_gene', 'n_cells', 'counts', 'sum_sq_counts', 'kd_efficiency']

要求された4項目(`target_cpm_observed`, `target_cpm_ntc_expected`, `batch_composition`, `target_baseline_cpm`)は**いずれも保存されていない**(未実装: ['target_cpm_observed', 'target_cpm_ntc_expected', 'batch_composition', 'target_baseline_cpm'])。

現状保存されているのは最終スカラーの`kd_efficiency`のみで、その計算に使った分子・分母(標的遺伝子CPM、NTC参照CPM)は計算後に破棄される。replogleアダプタ(`_GuideBatchTracker`/`ntc_batch_acc`)を例にとると、gem_group単位のNTC参照CPMやbatch構成の中間値はストリーミングパス完了後、`kd_efficiency`という比率1個に圧縮されて捨てられている(reports/adapter_replogle.md 参照)。

**影響**: `kd_efficiency`単体からは「ノックダウンが弱かった」のか「そもそもNTC参照が薄かった/batch構成が偏っていた」のかを事後的に切り分けられない。Phase5以降でbatch品質の交絡を疑う場面が出た場合、この4項目を`guide_level`スキーマに追加することを検討すべき(sum_sq_countsを2026-08-23に追加した時と同じ理由: 一度捨てると再ストリームでしか復元できない)。


## (f) replogle rpe1 の "nan" 458細胞の処理内容

**除外された(集約されていない)**。`io/adapters/replogle.py`の`run_adapter`/`build_cell_level_adata_subsample`は`target_col`(RPE1では`gene_id`)が文字列`"nan"`の細胞を`target_present`マスクで明示的に除外し、件数を`AdapterOutput.n_cells_dropped_missing_target`(=458)として記録する。

```python
target_present = np.array([t != "nan" for t in obs_target])
n_dropped_missing_target = int((~target_present).sum())
keep_mask = shape_ok & target_present
```

修正前(発見時)は`target_gene="nan"`という偽の1行が`pseudobulk.parquet`に紛れ込んでいたが、これはバグとして扱われ修正済み(R2: 黙って埋めない/黙って集約しない)。現在の`data/processed/replogle/pseudobulk.parquet`に`target_gene=="nan"`の行が無いことは以下で直接確認できる:


実測: `data/processed/replogle/pseudobulk.parquet`中の`target_gene=="nan"`行数 = 0
