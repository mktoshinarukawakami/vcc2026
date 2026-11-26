# 10/22 本番データ公開準備（文書のみ）

VERIFIED: 実装・download・build・render・prep・submitは行わず、以下を新規文書にまとめた。

- [実データ確認から始めるofficial_final adapter計画、主催者への未送信質問、ユーザー判断事項](codex_handoff_20261019T051654Z/FINAL_RELEASE_PREPARATION.md)
- [最終prepの資源設定・承認境界の補足](codex_handoff_20261019T051654Z/FINAL_PREP_RESOURCE_BOUNDARY.md)

VERIFIED: backup operatorは既存設定でunresolved、期限10/21。m_cap 1.7超過時は現行コードがSTOPし、fallbackはUNKNOWN。最終prepのwatchdog移植経路と、既に200 GBを超えるデータ保有への追加容量判断が必要。主催者にはfinal scoreの可視性・final採用entry・final期間の提出上限・外部データ/STATE可否を質問する案で、送信はしていない。

VERIFIED: 既存prep資源設定はmemory_max/memory_swap_maxともnoneで、過去のrunnerも23G/8Gだった。現在の6G/2G承認枠で同じ経路をそのまま再現することは認められていない。人間が資源例外または別経路を明示決定する必要がある。6G/2G内の小規模またはfull prepが成功するかはUNKNOWN。

official_finalの列名・ファイル構造は10/22の実データをR1で検査してから確定する。Safeと凍結ファイルを変更せず、新規作業場所を使う。full D・render・prep・STATE本学習・大容量download・commit/tag/pushは明示承認まで実行しない。submit/uploadにはユーザー指定messageも必要で、-mのみ、-dは禁止。
