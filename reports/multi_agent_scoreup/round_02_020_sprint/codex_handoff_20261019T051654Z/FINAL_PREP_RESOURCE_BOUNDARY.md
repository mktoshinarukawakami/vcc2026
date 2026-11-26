# 最終prepの資源設定と人間の承認境界

作成: 2026-10-19T15:29:21.186117+09:00。文書作成のみ。既存release plan、Safe、設定、watchdog、成果物は変更していない。

## 結論

**VERIFIED（固定source/configの今回の読取）:** 過去の成功経路として引継書が指定するprepコードは、現行ユーザー指定の **MemoryMax=6G / MemorySwapMax=2G** とは異なる設定である。prep自身は別scopeでメモリ・swap上限を明示せず、起動元runnerの既定scopeも **23G / 8G** である。

**承認境界:** この旧設定のまま過去の成功経路を再現する実行は、現在の6G/2Gの許可範囲には含まれない。旧資源設定を用いるには、ユーザーによる**新たな明示的な資源例外承認**が必要である。あるいは、現行6G/2Gを守る別経路を人間が選定するまで、最終prepの実行には進まない。prep自体にも別途明示承認が必要であり、過去mockの承認をfinalへ持ち越さない。

これは実行可能性の断定ではない。**UNKNOWN:** 6G/2G下で同じfull prepまたは小さい入力の処理が完了するかは今回計測していない。「小さいrunも不可能」とは主張しない。過去の成功を、現行上限でも成功するという証拠にしない。

## 今回確認した正確な設定と経路

以下の相対pathはすべてSafe `/home/user/vcc_mock_rehearsal/` 内。今回行ったのはsource/configの読取と小さいsourceのSHA計算であり、ファイル内の処理を呼び出していない。

| 固定source | 今回確認した値・コード | 意味 |
|---|---|---|
| `configs/production_resources.yaml:8–11` | `dmat` / `render`: `memory_max: 23G`, `memory_swap_max: 8G`; `prep`: `memory_max: none`, `memory_swap_max: none` | 現行ユーザー指定6G/2Gとは一致しない旧production資源定義 |
| `scripts/production/run_pipeline.py:162–168` | scoped stepの `memory_max != "none"` のときだけMemoryMax/MemorySwapMaxを付加し、そのstep用 `systemd-run --scope` を起動 | prepでは両上限指定を省略するコードである |
| `scripts/production/mock_def_rehearsal.py:76–83` | `pipeline(..., outer_cap="23G")`; runnerに `MemoryMax={outer_cap}`, `MemorySwapMax=8G`; `--scoped` | 起動元runnerの既定上限も6G/2Gを超える |
| `reports/mock_def/attempt2_resume/j_attempt2/j_prep_only.py:29` | `drv.pipeline(st, "J_prep_attempt2", ["prep"])` | finalではなく過去mock attempt用の同じdriver経路を呼ぶ |
| `reports/mock_def/attempt2_resume/orchestrate.py:221–224` | `prep ... own uncapped scope`; runner outer `MemoryMax 23G, MemorySwapMax 8G` | 当時の経路設計がprep scopeとrunner scopeを区別している |
| 同 `orchestrate.py:226–230` | `swap_free_required_gib=45.0`; SwapFree≥45 GiB | host全体の開始前free swap条件であり、scopeのswap上限ではない |

**VERIFIED（解釈の範囲）:** `none` はこのPython launcherが上限引数を付けないことを意味する。ホストや上位cgroupの実効上限が無限だったことまでは、固定sourceだけでは証明できない。過去runtimeの実効cgroup値は今回再取得しておらず **UNKNOWN**。外側に6G/2Gのwrapperを付けるだけで、別途起動されるprep scopeも同じ上限になるとは扱わない。最終経路の設計時には、実際に処理が所属するscopeと実効上限の一致を確認する必要がある。

## 過去の記録、現在の上限、見積りを区別する

- **UNVERIFIED（引継書§5の過去実測記録。今回は再検証しない）:** 成功したmock prepは22–27分、約35 GiB swapを使用した。今回、当時の出力・実行ログ・現在のプロセスを確認していない。
- **VERIFIED（固定watchdog sourceの開始条件）:** hostのfree swap≥45 GiBを要求している。
- **VERIFIED（現在のユーザー指示）:** 1 GB超のjobは直列、MemoryMax=6G / MemorySwapMax=2Gで包む。
- **VERIFIED（設定コメントの存在）:** `production_resources.yaml` と `production.yaml` にprep 61 GiBという過去基準/estimateがある。**UNVERIFIED:** この値を現在のfinal入力での実測必要量とは扱わない。
- **UNKNOWN:** final D/E/Fの実ファイル形式、最終prepの資源ピーク、所要時間、現行6G/2Gでの成功可否。小さい入力への一般化も未計測である。

hostに45 GiBのfree swapがあっても、処理scopeのMemorySwapMax=2Gは2Gのままである。両条件を併記するだけでは、過去の約35 GiB swap使用を再現できるという説明にはならない。

## 決定待ちの内容（今回、実行承認は求めず文書化のみ）

ユーザーが判断すべき対象は、最終prepの処理経路と資源設定である。旧経路を使う場合は、対象run、許可するMemoryMax/MemorySwapMaxまたは上限省略の範囲、watchdog、停止条件、試行数、担当者を明示した資源例外承認を別途残す。6G/2Gを維持する別経路の場合も、旧コードをそのまま実行可能とせず、必要な調査・検証とprepの承認を分ける。

旧 `j_prep_only.py` / `orchestrate.py` はSafeを固定pathとして過去mockのstateやlogを書き換える設計であり、最終prepへそのまま再実行してはいけない。引継書上、mockのlocal prep試行は使い切っている。新しいfinal経路はSafeの外に独立した作業場所と承認・attempt記録を持つ計画とする。既存Safe configやwatchdogの編集はこの文書では許可されない。

## sourceのSHA-256

**VERIFIED（今回計算）:**

| source | SHA-256 |
|---|---|
| `configs/production_resources.yaml` | `3dbfc1dc5f5b2ae815a404df5ed541fa365a2829815b93dccf9b996dddc073b2` |
| `scripts/production/mock_def_rehearsal.py` | `6c48aa0c81ae42a5d83698a27bde67b3a57755c22174055dde04f4584ccc8f2b` |
| `reports/mock_def/attempt2_resume/j_attempt2/j_prep_only.py` | `4094925fe3c5001fdcc8dd9991b7a0e08d258fb74d77ef34927af23a413b94ae` |
| `scripts/production/run_pipeline.py` | `2ec6b435ce8fa2e8f03c299f24a4eddda220f4902364cd0a51560f8e8a4109c1` |

## この文書の作業記録

読取対象は上表4ファイル、`configs/production.yaml` の資源コメント、旧 `orchestrate.py` の資源条件部分。`rg -n`、`cat`、`sed -n`、`sha256sum` を明示pathにだけ使用し、すべてexit 0。最後にPython標準ライブラリでこの新規ファイルをexclusive-createした。live process、decide log/output、PB、cacheは参照していない。

この文書の生成開始: 2026-10-19T06:29:21.186117+00:00。生成processの最大RSS: 17304 KiB。読取コマンドの最大RSS・全作業所要時間は未計測のため **UNKNOWN**。新規heavy job=0、Safe変更=0、prep=0、download=0、submit/upload=0。既存release planは上書きしていない。
