# 10/22 本番データ公開への準備（文書のみ）

作成日: 2026-10-19 JST。対象: VCC2026 final D/E/F。担当: Codex / release_prep_docs。
この文書は実装計画と質問案であり、実装・取得・build・render・prep・提出の承認記録ではない。

## 根拠と現在の状態

- **VERIFIED（今回のローカル読取）**: `/home/user/vcc/AGENTS.md`、`CODEX_HANDOVER_2026-10-19.md`、`CLAUDE.md` を全文読了した。Safe `/home/user/vcc_mock_rehearsal` は読取専用として扱い、本作業は main repo の新規報告ファイルだけを作成した。
- **UNVERIFIED（引継書に記載された日程。今回、主催者の最新発表は未確認）**: 10/21 backup operator 期限、10/22 final D/E/F・新300標的公開、11/2 凍結、11/4 最終提出、11/5 23:59 UTC（11/6 08:59 JST）締切。10/22 の正確な公開時刻・配布形式・ファイル名は **UNKNOWN**。
- **VERIFIED**: Safe の `src/vcc2026/production/adapters/official_final.py` は `0-placeholder` で、最終的に `NotImplementedError` を送出する。今回の SHA-256 は `2de83b92e4cd07f94e2e3a976cae16f0af611dc0c9a81a35b94bb1f9cedda7c3`。実データの列名・context名・target表形式は **UNKNOWN**。
- **VERIFIED**: `configs/submit_account.yaml` の `backup_operator_status` は `unresolved`、期限は `2026-10-21`。`scripts/production/account_check.py` は final adapter による正式提出で status が `resolved` でなければ STOP する。アカウント照会・token利用は今回行っていない。
- **VERIFIED**: `configs/production.yaml` は canonical output 400 cells、期待3 context、18,533 genes、`m_policy.mode: calibrate_b_claim`、target B/claim=0.95、accepted 0.94–0.96、`m_cap: 1.7`。これらは現行実装の期待値であり、未公開 final ファイルの事実ではない。
- **UNVERIFIED（引継書の実測記録。今回は再実行せず）**: Safe `production-valcheck-v1` Overall 0.149434、mock derived m D/E/F=1.5354/1.5910/1.6597、data/ 約400 GB。実 final の m・score・データ容量は **UNKNOWN**。
- **VERIFIED（現行文書の未確定事項）**: `docs/production_schedule.md` は final entry 選択規則を未確認としている。final score の締切前可視性、final期提出上限、外部データと STATE 使用可否について、今回主催者への確認はしていない。すべて **UNKNOWN** を維持する。

## official_final adapter 実装計画（コードは未作成）

### 1. 取得と作業場所の確定

**計画／未実行**: 主催者の公開を確認し、取得元・公式規則・ライセンス・配布 manifest と checksum を記録する。大容量 download と disk 200 GB超の扱いは人間の事前承認を受ける。Safe とは別の承認済み作業場所に final release 用の新しい入力ディレクトリ、cache root、run id、output を設ける。Safe のコード・設定・D・seed・m・cache・成果物を変更しない。既存 Safe cache を challenger が暗黙参照する構成を作らない。新規 branch/worktree の起点候補は引継書指定の `2745444` だが、作成・実装は本タスクの対象外。

### 2. R1 の実ファイル検査を先行

**計画／未実行**: adapter を書く前に、公開された実 h5ad に対して `scripts/inspect_dataset.py` を実行し、実際の `.obs` / `.var` の列名・dtype・値域、`.X` の shape/encoding/dtype、NTC表現、context記録を確認する。大容量 `.X` は full-load せず、backed / chunk 読取を使う。実行前に読み出し規模を確認し、1 GB超見込みなら指定 memory scope を使う。CSV/JSON等は実ファイルの header・型・順序・重複・欠損を検査する。

結果は実装する新作業場所の `docs/dataset_notes/official_final.md`（新規）と、新規 evidence directory の検査ログに保存する。最低限、以下を確定する。

1. 公開contextの正確なIDと順序、各contextのcontrolファイル、そのsha256。
2. **contextごとの固有のordered target list**。全contextの和集合やvalidationの300標的を流用しない。
3. 各context-targetの要求 output_cells。400と違っても400へ書き換えない。
4. 公開された順序付きgene軸、ID体系、重複・欠損・control軸との対応。内部 Ensembl と最終提出軸の対応を記録し、同じID体系だと推測しない。
5. NTC/controlの指定と件数、空context・欠損ファイル・不明guide/targetの件数。R2に従い欠損を黙って補完しない。
6. manifest、targets、genes、controlなど、実際に読んだ全入力のファイルhashと provenance。

実ファイルにguide/target情報がなく解釈不能、公式記載とライセンス/URLが不一致、またはR3異常の原因不明なら STOP して報告する。control-only release に KD truth を要求・創作せず、R3 の KD/摂動サニティを直接実施できない範囲は NOT_CHECKED または適用不可と根拠付きで記録する。hidden VCC truth は使わない。

### 3. 実データの対応表を承認可能な形にする

**計画／未実行**: 検査後、実際のファイル/列から以下の `NormalizedSubmissionSpec` への対応表を作成する。`official_final.py` の既存 docstring と `spec.py` の契約を基準にし、未観測の列名を計画段階で仮定しない。

| spec項目 | 検査後に記録する根拠 | 不一致時の扱い |
|---|---|---|
| `contexts[].context_id` | 公開IDと順序 | IDをD/E/F等へ自動置換しない |
| `control_file`, `control_sha256` | 実ファイル・checksum | missing/hash mismatch は停止 |
| `targets`, `target_list_sha256` | 各context固有の順序 | union化・無断sort・重複削除をしない |
| `output_cells` | 各context-targetの公開要求 | 非canonical値は保持し preflight STOP |
| `gene_axis` | 公開順序・n_genes・list hash | 無警告のzero-fillをしない |
| `source_input_hashes` | adapterが読んだ全ファイル | 入力の取りこぼしを解消してからseal |
| `expected_output` | spec順にcontext→target→cells | 行数とブロック順を監査 |
| `profile` | `mock_final.FINAL_PROFILE` | legacy policyや明示mを持ち込まない |

**VERIFIED（現行契約）**: `FINAL_PROFILE` は `seed_policy=keyed_v1`、`global_seed=111101`、`neighbor_policy=uniform_cis_cap_v1`、`m_initial={}`。`official_final_spec` は別neighbor policyおよび明示mを拒否する。`NormalizedSubmissionSpec.seal()` はcanonical JSONのSHAで識別する。公開値が現行の期待3 context / 18,533 genes / 400 cellsから外れてもadapterで値を偽装しない。preflight/モデルレビューで止める。

### 4. 実装後の軽量検証と次段階の境界

**計画／未実行**: 実ファイル検査・記録の後、承認された新しい作業場所で adapter の読取と正規化のみを実装する。releaseに基づく小さなfixtureで、context固有target、順序、非canonical cell数保持、重複・欠損、hash/serialization、許可profileと明示m拒否を確認する。既存 final spec / stage gate / neighbor / m policy の関連テストを行い、実データのpreflightを新規出力先に保存する。

現行 `preflight.py` は構造、control、gene軸、cell数、policy、cache整合を確認する。PASSは build の承認を代替しない。full D build、calibrationを含むrender、`vcc prep`、submit/upload、commit/tag/pushはそれぞれ人間の明示承認まで実行しない。frozen split/selection/evidence/planは上書きしない。重い処理は直列とし、1 GB超のジョブは `systemd-run --user --scope -p MemoryMax=6G -p MemorySwapMax=2G` で包む。

## 主催者への質問案（未送信）

以下は確認文案であり、Codex は送信していない。回答URL・回答日・回答者を残し、旧文書の推測を回答で置き換える。

1. **final scoreの可視性**: 10/22公開のD/E/Fに対する採点結果は11/5締切前に参加者が確認できますか。Overallと6 componentのどこまで表示され、公開/非公開 leaderboard のどちらですか。validationとfinalのscore表示を区別して教えてください。
2. **finalとして採用されるentry**: 締切時点のlatest、best、明示指定entry、または別規則のどれですか。entryを指定/変更する方法、締切、採用確認方法を教えてください。CLI statusの `is_final` の意味と、upload完了・published・最終採用の違いも確認したいです。
3. **final期間の提出上限**: final期の1日上限・通算上限・UTCリセット時刻、validationとの枠共有、failed/中断uploadの扱い、同じentryへのresumeの枠消費を教えてください。現在の「2件/UTC日」という運用前提がfinalにも適用されるか確認したいです。
4. **外部データとSTATE**: final panel公開後に許される公開外部データの利用条件・公開日時制約・出典記録・再配布/重み公開義務を教えてください。KOLF2.1J等の候補は別途データ名/ライセンスを示して確認します。ArcInstitute/stateのコード/weights/checkpointを使う学習・推論は本参加形態で許されますか。コードのCC BY-NC-SA 4.0およびmodel noncommercial license/AUPの大会側適合性と、権利者への別確認が必要かも教えてください。STATEライセンス内容は引継書記載に基づき、今回再監査していません。

回答待ちの間にfinal leaderboardから訓練/tuningしない。STATE本学習、外部データの新規利用や大容量取得は、この質問案だけでは許可されない。

## ユーザー判断待ち（実行しない）

| 判断事項 | 確認済み根拠・現在値 | 必要な決定と期限 |
|---|---|---|
| backup operator | **VERIFIED**: config `unresolved`、正式submitはコードでblock | **10/21まで**に担当者、アクセス/引継ぎ経路、`resolved` と判断する証拠を決定。Safe configは本作業で編集しない |
| derived m > 1.7 | **VERIFIED**: `m_policy.py` は `MPolicyStop`、無断clampなし | 発生時は停止。別policy/別候補にするか、cap/target ratio変更を別実験として再登録するかを人間が決定。現行Safe成果物をfinal panelへ流用できるとは仮定しない。fallback未定は **UNKNOWN** |
| 最終prepのwatchdog経路 | **VERIFIED**:通常の `prep_and_submit.sh` はwait/pollするが成功したwatchdogを内包しない | 既存watchdogのロジックを新作業場所へ移し final用の独立承認・attempt recordで走らせる経路、担当者、停止/再開手順を決定。Safeのmock orchestratorをそのまま再実行しない |
| disk 200 GB超 | **UNVERIFIED（引継書記録）**: data/ 約400 GB。今回容量の再走査はしていない | 追加使用上限、必要空き、削除可能物、保管先を明示承認。既存データは勝手に削除しない。大容量download/build前に空きと増分を見積もる |

**VERIFIED（watchdog source）**: `/home/user/vcc_mock_rehearsal/reports/mock_def/attempt2_resume/orchestrate.py` のSHA-256は `3fb2b3f738227b9bf08f50ec1061c94170a1b9d12f16f0e8ea84cfb3619522a5`。同ファイルは旧ルールと修正後ルールを含むため、冒頭の旧 `MemAvailable <1 GiB` 停止条件をコピーしない。修正後 `a2_prepare` / `a2_watch` を参照する。

final用に移す経路で保持すべき根拠付き条件は、OOM、swap使用90%以上、SwapFree <8 GiB、prep cgroup PSI full avg60 ≥50%が300秒連続、30分のno-progressとswap増加、AC喪失>60秒、clock jump、monitor gap>30秒でSTOP、MemAvailable <1 GiBはOBSERVEDのみ。開始前は空きswap ≥45 GiB、AC、reboot pending、他heavy jobなし、監視可能性を確認する。詳細なno-progress条件は元sourceに従い、値だけを簡略化しない。

**VERIFIED（現行prep経路の設定）**: TMPDIRは大容量disk上の `data/interim/_preptmp`、最低空き80 GB。`/tmp` をprepの作業先にしない。**UNVERIFIED（引継書の過去実測）**: prep 22–27分、約35 GiB swap。**ESTIMATE**: 同等panelのclean pipelineは過去の7–10時間を仮の計画材料にできるが、final実データでの時間・RAM・disk増分は **UNKNOWN**。本タスクでは資源利用見積を実測値へ昇格しない。

## 承認境界と完了範囲

本タスクで許可された範囲はread-only調査と新規文書作成のみ。実行したheavy job=0、Safeのコード/config/D/seed/m/cache/artifact変更=0、download=0、prep=0、submit/upload=0、外部送信=0、commit/tag/push=0。tokenの取得・保存・出力はしていない。

将来のsubmit/uploadにはユーザーの明示承認とユーザー指定messageが必須で、`-m`のみを使い `-d`は使わない。1件の承認を再提出の承認と解釈しない。中断uploadは同一entryのresumeを検討する。tokenは必要時にユーザーが渡し、inline環境指定のみ、ファイル・ログ・echoに残さない。

track Aのsealed結果はguide定義未決の暫定証拠であり、この準備文書はtrack BのSTOP、gate、データ採用を解除しない。10/22 R1検査前のadapter実装は開始しない。

## 参照したローカル根拠

今回のsource検証はファイル読取と小さいsourceのSHA計算のみで、pipelineは実行していない。

- `/home/user/vcc/{AGENTS.md,CODEX_HANDOVER_2026-10-19.md,CLAUDE.md}`（全文）
- Safe: `src/vcc2026/production/adapters/{official_final,validation_abc,mock_final,mock_def_rehearsal}.py`（全文）
- Safe: `src/vcc2026/production/spec.py`（全文）、`preflight.py`（冒頭110行）、`m_policy.py`（m_cap停止箇所）、`stage_gate.py`（stage境界検索）
- Safe: `configs/production.yaml`（全文）、`configs/submit_account.yaml`（backup項目検索）
- Safe: `scripts/production/account_check.py`（全文）、`prep_and_submit.sh`（read + watchdog欠如確認）、`run_pipeline.py`（stage/adapter/resolve/render関連検索）
- Safe: `scripts/inspect_dataset.py`（冒頭135行）、`docs/production_schedule.md`（全文）
- Safe: `reports/mock_def/attempt2_resume/orchestrate.py`（修正後watchdog部分、定数・停止条件検索、SHA確認）

作業記録は同じディレクトリの `RELEASE_PREP_WORK_LOG.json`。上記引継書にある外部主張は今回ネット照合していない。
