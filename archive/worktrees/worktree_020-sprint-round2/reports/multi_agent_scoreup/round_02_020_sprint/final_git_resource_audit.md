# 最終集約用Git・resource読取専用snapshot

初回計測UTC: 2026-10-18T04:24:32.179272+00:00。対象はresearch `/home/user/vcc/worktrees/020-sprint-round2` とSafe `/home/user/vcc_mock_rehearsal`。**全task PASS、実装完成、実データ評価PASSは宣言しない**。

JSON SHA-256: `0cfc6bcc96ab86dd993ff09e9bd14ba2efc468c6fef7ef1fe7f00e80b44778de`。実行argv、Git short/porcelain全文、XY別件数、HEAD/branch/base、対象directory byte内訳を `final_git_resource_audit.json` に保存。

## Git状態

| 範囲 | 結果 |
|---|---|
| Safe | HEAD `2745444872fc8f68910bd55a35364b4f925f84bf`、branch `production/mock-def-rehearsal`。対象内tracked dirty0、`src/scripts/configs` のHEAD対tracked差分0。 |
| Safe status | short/porcelain一致=True。全行366、tracked dirty0、untracked366。untrackedは現在の列挙であり、このtaskが作成したfile件数ではない。 |
| Research | HEADとintake original baseとmerge-baseは上記Safe SHA、branch `research/020-sprint-round2`。`src/scripts/configs` tracked差分0。 |
| Research status | short/porcelain一致=True。全行289、tracked dirty0、untracked289。今回2つのaudit出力path作成後のsnapshot。 |
| Commit | `git rev-list --count <original-base>..HEAD` は0、同範囲logは空。現在branchに新規reachable commitなし。 |

初回のresearch statusはtracked0/untracked282。新規audit2path作成後の値を上に別記した。statusは `--untracked-files=all`、対象外 `pulmonary*` 全pathをexcludeし、ignored filesを列挙していない。全parent worktree statusは取得しておらず、他プロジェクトのGit statusやsourceを読んでいない。

research branch/worktree登録は承認済み共有Git metadataの追加であり、Safe branch/source変更ではない。本A5によるGit mutationは0。既存 `handoff_intake.json` のbase/record hashとworktree登録をJSONに保存した。

## 新規research領域のcurrent byte計測

| 重複しない計測領域 | regular files | logical bytes | MB（10⁶bytes） | allocated regular blocks bytes |
|---|---:|---:|---:|---:|
| .venv（隔離環境） | 2892 | 193,839,465 | 193.839 | 200,617,984 |
| Round2 reports/evidence/new implementation（inherited除外） | 133 | 4,478,601 | 4.479 | 4,804,608 |
| inherited保存copy | 139 | 2,940,849 | 2.941 | 3,305,472 |
| .research_cache | 0 | 0 | 0.000 | 0 |
| research_outputs | 0 | 0 | 0.000 | 0 |
| AGENTS.md | 1 | 2,436 | 0.002 | 4,096 |
| 合計 | 3165 | **201,261,351** | **201.261** | **208,732,160** |

環境bootstrapのpackage-copy receiptは **193,659,859 bytes（193.660 MB）**。今回の `.venv` 全体193,839,465 bytesにはconfig/shim/launcher等が加わる。この値を新規download量やsystem environment変更量と読み替えない。

Round2内の参考内訳（上の合計へ再加算しない）:

| 下位scope | current logical bytes | files |
|---|---:|---:|
| agents | 411,939 | 15 |
| cross_review | 50,874 | 6 |
| evidence_pack | 1,159,694 | 43 |
| implementation | 77,771 | 11 |
| implementation_checks | 2,403,373 | 36 |
| logs | 0 | 0 |

容量は指定directory/fileのcurrent inventoryであり、full pre-task disk baselineからの正確な増分ではない。regular file logical bytesとst_blocks×512を区別し、hardlink/shared storageをdeduplicateしていない。directory metadata/symlink referent、base checkout、read-only共有data/external/raw等を計測せず、symlinkを追わない。

A4修正中の `implementation/` と `implementation_checks/` はstatによる容量snapshotのみ。hash/freeze/test/完成検証は行っておらず、計測中・計測後に変化し得る。この2つの `final_git_resource_audit.*` は容量snapshot時に存在せず、表のbytesに含めない。

## 可視資源と保存receiptの限界

Disk: total 1,081,101,176,832 bytes、used 554,292,371,456、free **471,816,450,048 bytes（439.41 GiB）**。RAM/swapはsandbox-visible /proc snapshotでJSONに記録。host heavy jobsなしはuser attestationであり、host全process/deviceの再検証ではない。

`final_preservation_review.json` receipt SHA-256 `e013562854f6b9a8524eb82d5bc87b49b07c1a8a5300b9cc2785297e6b5871d8` を参照。大容量Safe3件/NPZ8件のroot full-hash receiptを再利用し、新しい巨大hashは0。元receiptは過去mtime_ns値を保存していないため、過去hash時と現在mtimeの同一性は証明しない。保存確認は旧Round1/pack/intake等のinventory対象に限り、Safe全untracked report/cache/env tree不変や全package byte integrityを保証しない。

本auditの書込みは新規JSON/Markdownの2件だけ。production/source/model/oldinput/cache/env書込み、Git変更、fit/tests/training/D/render/prep/submit/upload/download、他project traversalは0。主要Git/stat容量passは約1.55秒、peak RSS約19.7MiB（tool overhead・報告作成除外）。
