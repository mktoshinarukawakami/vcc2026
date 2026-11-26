# VCC2026 — team Toshi(最終提出 "Cell Ninja")

Arc Institute **Virtual Cell Challenge 2026** への参加記録です。コード、設計文書、検証記録をまとめています。
最終提出は 2026-10-28 の "Cell Ninja"(entry `OrFk0xzx2RpE45QLoLHg`)です。

*English summary: code and records of team Toshi's Virtual Cell Challenge 2026 entry. The final prediction transfers
measured CRISPRi responses from three public Perturb-seq sources (Replogle K562 GWPS, Orion HCT116/HEK293T) to the
unseen test contexts by weighted sign voting, and renders 400 cells per target from real control cells with a
dual-moment IPF emitter. No deep-learning model is used. Start with `docs/vcc2026_final_methods.md` (Japanese).*

## まず読むもの

- **[docs/vcc2026_final_methods.md](docs/vcc2026_final_methods.md)**:方法論のまとめです(論文形式、追試手順つき)。
  内容は、テスト細胞株 D/E/F の同定(MOLM-13 / U-87 MG / 線維芽細胞)、最終予測の構築法、検証の経緯、提出物のハッシュです。
- `docs/chatgpt_consult_2026-10-13.md`:評価指標の仕組みと、10 月中旬時点の戦略の全体像です。
- `reports/final_submission_ledger.yaml`:最終提出の台帳です。

## 構成

| パス | 内容 |
| --- | --- |
| `src/vcc2026/` | ライブラリ。本番パイプライン(`production/`)、遺伝子軸、縮約、QC |
| `scripts/` | D 行列ビルダー、描画、各種検証スクリプト |
| `scripts/production/` | 最終提出を作ったパイプライン(`final_safe_build.py`、`run_pipeline.py`、`render_contexts.py`) |
| `configs/` | 本番設定(`production.yaml`)、データセット登録簿、細胞株 |
| `tests/` | 単体テストとサニティチェック |
| `docs/` | 方法論、仕様、データセットノート |
| `reports/` | 検証提出・診断・判断の記録(10 MiB 以下のテキストのみ) |
| `archive/` | 未統合の作業記録(下記) |

## このスナップショットの出どころ

元の git 履歴は公開していません。このリポジトリは 1 コミットのスナップショットで、2026-11-26 に次を合成して作りました。

1. コード一式:元リポジトリの commit `94b1b61cf380237d57a5d6806793ae15c4047c41`(branch `production/final-official`)。最終提出 "Cell Ninja" を作ったコードです。
2. master `57bc39db7588e47de2be7d1e2d65e8be8e424da6` にだけあった検証記録。
3. 元リポジトリと最終ビルド用 worktree にあった未コミットの記録(最終提出の台帳、細胞株同定、`reports/final_official/` など)。
4. `archive/worktrees/<名前>/`:その他の作業ツリーの未コミット記録。
5. `archive/branches/exp-vcc-next-20261013/`:最終版に統合されなかった実験ブランチ(14 コミット)のファイル。コミット一覧は `COMMITS.txt` にあります。
6. `archive/vcc_state_sandbox/`:STATE モデルの CPU 実行可否を調べた検証環境のスクリプトとログ。

`docs/vcc2026_final_methods.md` などに出てくるコミットハッシュは、元リポジトリのものです。
`94b1b61` のコードは、このリポジトリのルートにそのまま入っています。

## 含めていないもの

- **データ一式(約 380 GB)**:生データ、中間ファイル、予測 h5ad、提出用 `.vcc` などです。
  取得元と再構築の手順は方法論文書の第 7 節にあります。データのライセンスは `THIRD_PARTY_NOTICES.md` を見てください。
- **チャレンジの配布ファイル**:対照細胞、遺伝子リスト、標的リスト、manifest と、対照細胞から計算した遺伝子別統計です。
  再配布の条件を確認できなかったため除外しました。参加者は `vcc datasets download` で入手できます。
- **作業中に取得した第三者のファイル**:モデルカード、他リポジトリのコード、論文 XML など。
- **個人情報**:提出ログ中のメールアドレスと、文書の署名を除去しました。記録中のパスに含まれていたローカルのユーザー名は `user` に置き換えています。

除外したファイルは、すべて [`EXCLUDED_FILES.tsv`](EXCLUDED_FILES.tsv) に一覧があります(元の場所、バイト数、理由)。

## 注意

- 記録の多くは元の作業環境の絶対パス(`/home/user/...`、`/home/azureuser/...`)を含みます。追試では自分の環境に合わせて読み替えてください。
- 本番パイプラインは約 25 GB の RAM と大きなスワップを前提にしています。所要時間は一晩程度です(方法論文書 7.1 節)。
- 移植したコードのライセンス表示は [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md) にあります。

## ライセンス

このリポジトリのコードと文書は [MIT License](LICENSE) で公開します。
移植部分は元の MIT ライセンスに従います(`THIRD_PARTY_NOTICES.md`)。
データセットはこのリポジトリに含まれず、それぞれのライセンスに従います。
