# official_final adapter readiness — synthetic prototype

**VERIFIED: isolated synthetic contract tests 38 PASS。official_final adapterは未完成、実データは未確認、productionへの接続は未実施。** 本prototypeは新しい報告領域だけにあり、Safe/main production code・config・旧報告を変更していない。今回のreport-only commit対象外の未commit codeである。

## 確認できた契約

既存Safeの`official_final.py`（adapter version `0-placeholder`）は10/22のrelease formatをUNKNOWNとしている。各context固有のordered target list、context-targetごとのoutput_cells、releaseどおりのordered gene axis、読んだ全fileのhashをNormalizedSubmissionSpecへ写すことが契約である。非canonical cellsを400へ修復する仕様ではない。

`synthetic_contract.py`はSHA固定の既存`spec.py`だけをメモリ内でloadし、実際の`ContextSpec`、`NormalizedSubmissionSpec`、seal/hash、structural check、noncanonical checkを再利用する。package init・pandas・numpy・h5ad・本番preflightはimportしない。final profileの既存`keyed_v1`/global seed 111101/`uniform_cis_cap_v1`/empty m_initialを保持し、validation legacy profileやA/B/C固定値は持ち込まない。

新schemaの名前は **`vcc-final-readiness-synthetic-description-v1`**、scopeは **`SYNTHETIC_ONLY`**。これは内部テスト専用schemaであり、外部official JSON/CSV/h5adのformat案ではない。control fixtureも明示したsynthetic JSON metadataだけで、発現matrix・現実のcontrol生物学を検証していない。

検証するのは以下である。

- top/context/control metadataの未知field、必須field欠如、duplicate JSON fieldはtyped STOP。
- context/target/gene orderを保持し、context間でtargetをunionしない。target/gene listのduplicate・hash/order差はSTOP。
- output_cellsはpositive integerまたはcontext内target-keyed map。384/400/512等をそのままparseし、400以外は`STOP_NONCANONICAL_OUTPUT_CELL_COUNT`。bool/float/stringの暗黙変換はしない。
- metadataのordered axis、control metadata axis、実際のfixture byte hashes、source_input_hashes集合が一致しない場合STOP。description自身を含め、実際に読んだinputのhash receiptを保持する。
- missing file、path traversal、symlink escape、malformed JSON、NaN/InfはSTOP。1 MiBのbounded fixture I/Oはprototypeの誤使用防止で、本番resource設定ではない。
- 正常fixtureでも`official_adapter_complete=false`、`heavy_build_ready=false`、`render_allowed=false`、`submit_allowed=false`。canonical-count checkはrender許可を意味しない。

## 実行した検証

同directoryをcwdにして実行した。

```bash
/home/user/vcc/.venv/bin/python -I -B test_synthetic_contract.py
```

最終attempt 03: **38 tests PASS**、test body 0.107秒、whole-command wall 0.18秒、peak RSS 23,344 KiB、swap 0、exit 0。全fixturesはこの新directory配下の一時directoryだけに作成し、終了時削除する。Safeworktreeにpycacheを書かない。

attempt 01は36 PASS。その後の入力型/エラー処理レビューで2つのmeaningful negative-case testsを追加し、attempt 02で3 subtest failuresと3 errorsが出た。原因はaxis_fileの型チェック前のset利用と、missing spec.pyの未変換FileNotFoundError。早期name checkと`SPEC_SOURCE_READ_ERROR`へ修正し、38 testsがPASSした。失敗ログを上書き・削除していない。

既存`tests/production/test_final_spec.py`はimport時にvalidation specを読み、fixtureがreal controlをfull-loadし、renderを起動する。そのsuiteは今回実行していない。今回の38 PASSは既存production suite全体のPASSでも、official adapter完成でもない。

## 10/22以降に残る作業

1. R1に従って実際に公開されたfilesのnames、hashes、columns/dtypes/value ranges、gene order、contextごとのtargets/output counts、control provenanceをinspectして記録する。
2. 実データに基づき、承認された別worktreeのofficial adapterへ正確なmappingを実装する。本内部fixture schemaを外部releaseのschemaと見なさない。
3. 未知field・文書と不一致・missing axis/control provenanceはSTOPし、推測fallbackしない。
4. 実NormalizedSubmissionSpecとcontrol integrity/source coverage/gene mapping/neighbor tablesを実preflightで確認し、400以外のrenderはモデルレビューまで停止する。
5. backup operator、re-authentication、m>1.7 review、watchdog/resource矛盾等、別のformal blockersを解消する。synthetic PASSで免除しない。

Safeはproduction-valcheck-v1で凍結、PBは`closed_rejected_by_preregistered_gates`、seed-onlyは禁止、今日の提出はNO_GOのまま。heavy jobs、downloads、D build/render/prep、submit/upload、Safe changesは0。

Source auditは`SOURCE_AUDIT.json`、新sourceの二次的な状態整理は`NEW_SOURCE_METADATA_STATUS.md`、作業記録は`WORKLOG.md`を参照。
