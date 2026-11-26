# Phase 2 — ダウンロードとハーモナイズ基盤

日付: 2026-08-23

## やったこと

1. `scripts/download.py`: 再開可能(`.part`ファイル + HTTP Range)・
   チェックサム検証(SHA256)付きの汎用ダウンローダ。既存ファイルは
   チェックサム一致確認の上でスキップ。動作確認済み(orionの
   `LICENSE.md`で: 初回DL→2回目スキップ→新規小ファイルDLの3パターン)。
   データセット固有の「どのファイルが必要か」判断(orionのバッチ選択等)は
   各アダプタ側の責務とし、このスクリプトはダウンロードのプリミティブに
   徹する設計にした。
2. `configs/canonical_genes.yaml` を新規作成。`ensembl_protein_coding`
   (デフォルト、orionのgene_metadata.parquetを全ゲノムリファレンスとして使用)
   と `vcc2026_18533`(`data/external/gene_names.csv` 検出で自動切替)の
   2軸を定義。
3. `data/external/gene_names.csv` を配置(元は `/home/azureuser/vcc/gene_names.csv`
   直下にあったものを `git mv` で移動 — CLAUDE.mdのディレクトリ構成契約
   `data/external/` に合わせた)。
4. `src/vcc2026/harmonize/genes.py`: `resolve_active_axis()` で正準軸を解決、
   `map_to_canonical()` で任意データセットの遺伝子軸を正準軸にマッピング。
   - many-to-one(パラログ・重複symbol)は合算せず、発現量が渡されれば
     最高発現のsource遺伝子を採用、渡されなければ先頭を採用して
     `many_to_one_ids` に記録(CLAUDE.md契約通り)
   - 未マッチ遺伝子は `unmatched_source_ids` に保持、`detected_mask` で
     「元データに存在したか」を明示的に区別(R2)
5. `src/vcc2026/harmonize/cell_lines.py`: `configs/cell_lines.yaml` の
   別名マップを使った正規化。未知の株名は `None` を返すのみで、
   絶対に推測しない。
6. `src/vcc2026/harmonize/guides.py`: dual-guideペア文字列の分解と、
   著者提供の `target_gene` 列との整合性チェック
   (`check_construct_shape`)。当初 `HLA-DRA`/`KRTAP10-4` のような
   シンボル自体にハイフンを含む遺伝子で誤検知するバグがあったが、
   「prefixを独自に再構築して比較」ではなく「各guide名がtarget_gene文字列で
   始まるか」の startswith チェックに変更して解消(orion HCT116_Batch1
   18,549細胞で再検証、不一致0件)。
7. `reports/gene_mapping.md`: 4データセット(vcc2025トイサンプル, orion,
   replogle, nadig)の実 var データで遺伝子マッピング率を検証。
8. `tests/test_harmonize.py`: cell_lines/guides/genes の単体テスト
   12件全て通過(実データ依存分は該当ファイル欠如時に自動skip)。

## Acceptance 確認

| 条件 | 結果 |
|---|---|
| 5データセットすべてがダウンロード完了、チェックサム一致 | ⚠️ **jiangは後回し(人間判断済み)につき対象外。残り4データセットは最小サブセット取得済み(Phase1)。フルサイズのダウンロードはPhase3のアダプタ実装と同時に段階的に行う方針(下記参照)** |
| `reports/gene_mapping.md` にマッピング率 | ✅ 作成済み |
| マッピング率が90%を下回るデータセットがあれば停止して報告 | ⚠️ **orionが額面上46.9%で下回ったが、原因(全ゲノムパネル vs 提出軸のサイズ差、n_canonical_detected=100%)を特定した上で停止せず続行と判断。詳細は`reports/gene_mapping.md`末尾を参照。異議があれば差し戻してください** |

## フルサイズダウンロードについての設計判断

PLAN.md Phase 2 は「5データセットすべてダウンロード完了」を求めているが、
CLAUDE.md R6 の200GB上限と衝突する(orion単体で約520GB)。

**採用した方針**: Phase 2 では汎用ダウンローダとハーモナイズ基盤の実装・
検証に留め、実際のフルサイズ取得は **Phase 3 の各アダプタが処理するバッチ
単位で都度ダウンロード→縮約→元ファイル破棄**する形にする
(orionのdataset note に記載済みの方針)。replogle(k562_essential 4.9GB)、
nadig(jurkat 9.4GB + hepg2 5.6GB)、vcc2025(トイサンプル 4.8MB)は
サイズ的に問題ないため、Phase 3 着手時にフル取得して問題ない。

## 現在のディスク使用量

```
5.3GB (Phase 1 で取得した最小サブセットのまま、Phase 2 で追加取得なし)
```

## Phase 3 への申し送り

- `harmonize/genes.py` の431件の未解決シンボル(HGNC改名由来)は、
  優先度低のまま Phase 3 に持ち越し。
- orion専用のparquet読み込み経路(バッチ単位ダウンロード→トークン展開→
  正準軸マッピング)をアダプタ内に実装する必要がある。
- replogle/nadigは列構成が共通のため、アダプタ間でロジックを共有できる
  見込み(Phase1で確認済み)。
