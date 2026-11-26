# Submissions since 2026-10-05 (for the advisor) — compiled 2026-10-09

Sources: `reports/self_best_checksums.md`, saved status JSONs (`reports/kaiun_status_raw.json`,
`reports/igano_tennensui_status_raw.json`, `reports/tokis315_status_raw.json`), and the user's
pre-registered predictions in `reports/instructions_log.md` / the session transcript.
Raw values are 4-decimal unrounded server values where a status JSON was saved; otherwise the
ledger's 3-decimal values (marked †). doctorpepper (10/4) is included as the reference point
because every later line descends from it.

| # | 日付 | モデル名 | 土台 | 変えた 1 変数 | Overall | PDS | MSE | NMAE | FID | REACH | JAC | 事前予測 | 当否 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ref | 10/4 | doctorpepper | fire oneday black (0.1421) | 候補X: 検定対象外遺伝子を k=100 で集約 + pb ノルム ×1.386 | 0.1472† | 0.818† | 0.933† | 0.952† | 0.505† | 0.135† | 0.031† | MSE 0.933–0.947, PDS 0.818±0.005 | **当たり** (MSE 0.933, 下端) |
| 1 | 10/5 | posterior wall | doctorpepper | pb 側だけ donor SVD-4 を外す (K=0) | 0.1261† | 0.775† | 0.956† | 不変† | 不変† | 不変† | 不変† | MSE 0.85–0.925, PDS 0.78–0.82, 判定 Overall>0.1472 | **外れ** (MSE・PDS とも範囲外で逆方向。不採用) |
| 2 | 10/5 | otafuku sauce | doctorpepper | 近傍抑制を 2–50kb に拡張 (2–10kb 上限 −0.22、10–50kb 上限 −0.12) | 0.1473† | 0.818† | 0.933† | 0.953† | 0.505† | 0.136† | 0.031† | PDS・MSE ほぼ不変、REACH 0.14–0.17、FID 0.505–0.512、NMAE 0.945–0.952 | **一部外れ**: PDS/MSE 当たり、FID 端で当たり、REACH 外れ (0.136<0.14)、NMAE わずかに外れ (0.953) |
| 3 | 10/7 | 開運 | otafuku | K562 未収載 29 標的の pb 振幅 λ=0.78 (B は otafuku と一致させる) | 0.14725 | 0.8183 | 0.9334 | 0.9528 | 0.5046 | 0.1380 | 0.0309 | 数値予測なし (判定基準のみ: MSE<0.930 有望 / >0.936 不採用) | **保留帯** (0.9334) |
| 4 | 10/7 | 伊賀の天然水 | otafuku | コンテキスト別 m を推定 B/claim≈0.95 に合わせる (下記) | 0.14833 | 0.8182 | 0.9268 | 0.9526 | 0.5048 | 0.1370 | 0.0309 | 数値予測なし (基準のみ) | **基準上「有望」** (0.9268<0.930)。採用 |
| 5 | 10/8 | とき315号 | 伊賀の天然水 | 検定対象外の集約 k=100→200 (m を再適合 A 1.54 / B 1.595 / C 1.6607)。**ただし下の訂正を参照** | 0.14863 | 0.8180 | 0.9191 | 0.9534 | 0.5046 | 0.1339 | 0.0309 | 数値予測なし (基準のみ)。参考: 同趣旨の旧 Slot A 予測 (10/5) MSE 0.918–0.926、DE 不変 | MSE **当たり**、「DE 不変」は**外れ** (REACH −0.003、NMAE +0.0008)。暫定採用 |

## 伊賀の天然水で何を変えたか

otafuku sauce は全コンテキスト共通の m=1.3863 で、そのときの B/claim は A 0.951 / B 0.789 / C 0.796
でした。伊賀の天然水は m をコンテキストごとに `m_ctx = sqrt(0.95 × claim / B(m=1))` で決め、
A 1.3857 / B 1.5210 / C 1.5148 にしました。A はほぼそのまま (1.3863→1.3857)、**B と C の pb 振幅を
約 +10% 上げた**のが実質的な変更です。k=100、λ=1、他は otafuku と同一。

## 配分の探り (w = (n/中央値)², 旧 Slot B) は提出したか

**未提出・未ビルド**。10/5 夜に指示、`scripts/slotB_reweight_build.py` だけ用意して 10/6 に保留
(K562 未収載の振幅実験を優先)。その後も保留のまま。

## 訂正 (2026-10-09 発見): とき315号は純粋な 1 変数変更ではなかった

とき315号のコンテキスト **B と C** は、CPM 側の D に **2–50kb 近傍抑制を含まない版**
(`v11_D_final_{ctx}_{CPM_TAG}.npy`) を読んでいました。コンテキスト A (Slot A から再利用) と
pb 側、およびそれ以前の otafuku / 伊賀の天然水は全コンテキストで近傍抑制入りの版
(`..._nb50.npy`) を使っています。原因は `scripts/mctx_b095_k200_build.py` と
`scripts/mctx_b095_k200_fixB.py` のファイル名の書き間違い。

差の大きさ: 1 コンテキストあたり 134–135 要素 (91–94 標的)、最大 |ΔD| 0.36–0.54、D 全体の
エネルギー比 約 1.5e-5。小さいが、近傍遺伝子の DE に直接効く場所なので、とき315号の REACH 低下の
一部に関わっている可能性は否定できません (断定はしません)。

10/8 に「比較元から他の設定は変わっていない」と報告したのは誤りでした。

## 補足: 提出アカウント

とき315号は 10/8 に受け取ったトークンのアカウント (team "Toshi") で提出されました。このトークンで
は 10/7 以前の entry は `not_found` になり、それ以前の提出とは別アカウントです。
