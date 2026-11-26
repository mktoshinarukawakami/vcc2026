# A6 Red Team — Round 2 独立 INITIAL review

作成日: 2026-10-18 JST。対象: `research/020-sprint-round2` の軽量 PB 研究。**判定: HOLD_NEEDS_DATA**。候補モデルの実データ性能は UNKNOWN。継承実装をそのまま fit/evaluation に使う経路には、外側応答を使った選択、未確認の guide/cell 証拠、license 入口、評価資源の具体的な阻害要因がある。これらを直した新しい研究実装と、結果を見る前の固定を確認した後に再審査する。

## Evidence Pack と独立性

- Evidence Pack `evidence_pack/MANIFEST.json` SHA-256: **`41b51553a9573465ef4068da9a51317566f637f08abe0e3c69ea16b6e01d008b`**。
- VERIFIED: 当該 JSON の SHA-256 は指定値と一致。記載 42 ファイル、合計 1,151,585 bytes の size と SHA-256 を独立した stdlib audit で確認し、不一致 0。
- `AGENTS.md` と `evidence_pack/USER_HANDOFF.txt` 全仕様を確認。凍結 Safe evidence、継承 A2/A3/A4 の source/config/metadata、継承 hardware metadata、歴史的な dataset docs と production source に限定した。
- 他の新しい agent report、結論、新実装は読んでいない。subdelegation、model fit、evaluation、tests、model code 変更、Git 操作、Safe への書込み、PB 応答配列の読出しは **0**。小さな hash/metadata 算術だけを実行。実測した challenger metric は **なし**。
- 本監査の「VERIFIED」はコピーされた evidence/source の byte 内容とコード動作の静的確認を表す。実 PB、原 raw の全 hash、現在の Safe worktree の状態をこの role が検証したという意味ではない。
- 継承 source は上記 Evidence Pack MANIFEST の対象外。以下に今回読んだ byte の hash を固定し、凍結 baseline の真正性と継承コードの静的所見を区別する。

| 継承ファイル | 今回の SHA-256 |
|---|---|
| `A4_sealed/a4sealed/evaluate.py` | `7a68651853fda4286be07149ba1726ee38ad49c2bdc3721b846c7f6eb73bb12d` |
| `A4_sealed/a4sealed/gates.py` | `761d9b18d7aad1f4b1c34b7525a876cf6a13e572747e86622d8116c8f722c44b` |
| `A4_sealed/a4sealed/data.py` | `f7f5820e776f4bfe18c9f8d4ba463cbc6c85356578f69ee8594eb8de71eb428f` |
| `A4_sealed/a4sealed/metrics.py` | `0b33d66527d28f758c127c75ae2ab27b61cbec674de89448c1394cacf74f474b` |
| `A4_sealed/freeze_split.py` | `92759ab8f429c714e042a5efd6e32a7f0ddb079441b993200a62b78c3719e15f` |
| `A2_linear/linear_tensor_pb.py` | `030d7d1403e98e04b06c0d81236dd0bb4a291ab65567ec5622b7e6f8e6e47bd8` |
| `A2_linear/grid_v1.json` | `72a6e00e6ebc0a15a66ec7e84ac42f53192e95841fa727db60e5fdc8d05dd3cb` |
| `A3_data/source_registry.yaml` | `fa9dfcdf3d62f07e5d09b39fcfd4416efea93cec3d803fdec9015907da54d925` |
| `A3_data/build_pb.py` | `a74f73ccd34eb6212167c1e25ccd7a1136031c704a3980a65f0ad94107e3df46` |
| `hardware_preflight.json` | `1937b29004ff2168f84bd0364f7400183efd185c37260d024fb3ff2c25f8c9a1` |

上表の相対 root は `reports/multi_agent_scoreup/round_02_020_sprint/inherited/`。

## VERIFIED facts

1. 現行仕様は PB direction だけを候補変更とし、Safe CPM D/emitter/collapse/neighbor/seed/source fallback/B-claim を固定する。hyperparameter は訓練文脈内の nested validation で選び、外側 held-out 応答を選択に使わない。full STATE training、Candidate 3、full candidate D/render/prep/submission は今回の許可範囲外。
2. Safe frozen record は code SHA `2745444872fc8f68910bd55a35364b4f925f84bf`、Overall `0.14943430570404284`、raw MSE `0.919139672388138`、PDS `0.8182422891118544`、REACH `0.13667428900154888`、FID `0.5048579622032493` を保存している。これは baseline evidence であり、新候補の結果ではない。
3. A2 `run_select` は各 outer fold の held-out 文脈の VAL `lfc` を `load_eval_labels` で読み、`choose_config` は **全 outer folds を集約**して global winner を選ぶ。`linear_tensor_pb.py:1219–1235,1302–1328,1331–1371`。TEST を開かないことは、entire-context holdout を守ったことの十分条件にならない。
4. A4 `sealed_decision` は全 outer folds の VAL truth で alpha を選ぶ。`evaluate.py:57–65`、`gates.py:128–165`。同じ held-out 文脈の TEST は後で開くが、文脈固有の応答は既に選択へ入る。
5. A4 `audit_leakage` の guide 検査は optional。`guide_ids` が無ければ `_guide_set` は空集合を返し、そのまま guide count 0、total 0 になり得る。`data.py:230–237,260–267`。A3 `np.savez_compressed` の出力項目には guide ID、cell ID、control membership がない。`build_pb.py:160–170`。
6. A4 eligibility は `qc` の PASS と role の部分文字列だけで判定し、license/provenance を必須 gate として読まない。`freeze_split.py:218–243`。A3 registry の H1/Jurkat/HepG2 は license UNVERIFIED のまま QC PASS/training role を持つ。
7. A4 MSE 主指標は held-out truth から fold ごとに `s*=max(0,<P,T>/<P,P>)` を得る oracle 最小 MSE。`metrics.py:82–101,166–194`。`mse_proxy_unit` は診断値に留まる。target norm correlation と target cell-count confounding は `all_metrics` に存在しない。
8. A4 は統計 gate ごとに 3/4 folds を数えるが、全 gate を同時に通った folds の数は PASS 判定に使わない。`gates.py:114–125`。3-fold 時は 3/3 のため、この差は 4-fold 時に現れる。
9. A3 は compressed NPZ を書く。A4 loader の memmap は ZIP_STORED だけに対応し、compressed member は full load に戻る。`build_pb.py:161`、`data.py:52–94`。`load_contexts` は全 input contexts を同時に保持する。`evaluate.py:26–33`。
10. split に code SHA が記録される一方、A4 `load_manifest`/`load_contexts` の実行入口で確認するのは manifest 自身と NPZ の hash で、記録された runtime code hash との照合がない。`freeze_split.py:195–197,259`、`evaluate.py:16–33`。

## SOURCE_DERIVED facts

以下は継承 metadata/docs に明示された事実。今回 PB/guide/cell 元データを開いて再計測したものではない。

| source | license 記録・主な証拠 | 今回の扱い |
|---|---|---|
| Replogle K562_essential / RPE1 | figshare article 20029387 の CC BY 4.0 が確認済みという記録。K562_essential は CZI reprocessed mirror。raw は size+mtime のみ、NPZ hash は記録済み | 既存記録を出発点にした provenance audit は可。guide/cell 境界が確認できるまで sealed fit/eval HOLD |
| K562_gwps | 同 article の CC BY 4.0。著者 condition-level mean counts を再構築。`total_umi`/control count は推定。K562_essential と同じ cell line | F1 では **K562 family 全部**を除外。別名の Nadig DESeq2 K562-GW は同 screen の再解析であり、独立 replicate と数えない |
| Orion HCT116 / HEK293T | CC BY-NC-SA 4.0、2026-08-23 human OK の記録あり。共通 processed file の別 cell-line rows | 既承認の利用範囲を保持。共通 upstream file だけを理由に duplicate と判定しない。guide/cell の実体証拠は別に必要 |
| H1 VCC2025 | GCS 本番データの license UNVERIFIED。MIT の cell-eval2 toy license は本番へ移せない。train/val/test を統合済み | license と control reuse が未解決のため今回の model 依存から除外候補 |
| Nadig Jurkat / HepG2 | GEO raw の license UNVERIFIED。別配布の DE summary は CC BY 4.0 という記録 | DE summary の license を GEO raw へ転用しない。現行 raw-derived NPZ を fit/eval に使わない |

出典: `inherited/A3_data/source_registry.yaml`、`configs/datasets.yaml`、`docs/dataset_notes/{replogle,nadig,vcc2025,orion}.md`。

- Replogle/K562_essential/RPE1 と Nadig は同一 dual-sgRNA library 設計という記録がある。guide 配列の実際の重複数は UNKNOWN。同一設計という文章から「guide leakage 0」も「全対象で漏洩」とも決めない。
- H1 歴史資料は 3 partition の NTC が各 38,176 cells、validation/test の total_umi が一致し、control の同一 pool を排除できないと明記。一方で NTC を 114,528 cells として足している。`scripts/merge_vcc2025_partitions.py:69–87` は単純加算し、source_partition を最後に落とす (`:99–103`)。guide_level/noise_model は train-only のまま (`:24–27`)。PB の 300 targets と guide sidecar の範囲を無条件に同一と扱えない。
- 歴史的 `reports/k562_norm_ncells_audit.md` は K562 GWPS の norm–n_cells 関係、低 count 側の推定雑音、単純 null の限界を記録している。単一の biological amplitude とみなす根拠はない。Safe の既存係数を変更する許可にもならない。
- A3 registry は 18,533 gene 軸、18,102 resolved、431 常時 undetected とする。K562_essential/RPE1 の detected は 7,795/8,116。common held-out mask は K562_essential を使えば **最大でも 7,795/18,533 (42.1%)**。実際の intersection 数は UNKNOWN。
- K562_essential/RPE1 の当時 VCC300 overlap は 0、K562_gwps は 271、Orion は 300、H1 は 25。最初の二つの essential-panel fold は別の perturbation universe を検証する。0 overlap は将来 final panel の情報ではない。
- 継承 hardware preflight (2026-10-17) は local CUDA GPU なし、RAM 約 26 GiB、swap 48 GiB と記録。現在の available memory、active process、disk、環境同一性は本 role では UNKNOWN。host heavy jobs なしという user steering は、今回の current measured log と区別する。

## INFERENCES と具体的な blocker

### C1: 外側を pooled selection に使う経路は再利用不可

現行 user/AGENTS の「訓練文脈内」と、継承 A2/A4 の全 outer VAL pooling は一致しない。outer TEST targets を隔離していても、同一 held-out context の他 perturbation response で model/alpha を調整すれば unseen-context 検証ではなくなる。さらに別 outer fold では当該文脈を訓練に戻すため、全 folds の winner 共有は各 fold の独立な除外条件を弱める。

必要な修正: 各 outer fold の訓練文脈だけから inner context/target splits を作り、lambda/factors/feature/grid/alpha/scale 等を内側で決める。outer 文脈の全 perturbation truth は評価時まで隔離。内側が不足なら、予め固定した最小モデル/固定 alpha として評価し、外側 VAL で代用しない。deployment に向けた global config の選択と、その選択を評価する outer estimates を混ぜない。

### C2: guide/cell UNKNOWN を 0 にしてしまう integrity gate

optional guide 欠損は今のコードで検出済み 0 と区別されない。cell 検査は object の extras 名と宣言された `label_pairs_used` が中心であり、source/control arrays を生成した実 cell membership を証明しない。context 別ファイルの hash 不一致も cell 集合の非重複証明にはならない。row Pearson >0.95 の canary はコピー疑いの検出であり、細胞重複の不存在証明ではない。

必要な修正: `VERIFIED_ZERO / DETECTED / UNKNOWN / NA_WITH_JUSTIFICATION` を区別し、UNKNOWN は zero-gate PASS にしない。original source→cell-line/screen/batch/guide construct/perturbed-cell/control membership の sidecar を bounded metadata で固定し、同一 source alias と再処理版を family にまとめる。barcode だけでは別 dataset の偶然一致があるため source namespace と batch が必要。dual-guide pair の順序や表記差を正規化して照合する。actual shared guide が禁止境界を跨ぐなら、依存入力を除外し coverage を事前記録する。共通 library を読み替えて規則を緩めない。

### C3: license と provenance の入口が fail closed でない

H1/Jurkat/HepG2 の現行 registry は fitting 候補になるが、license UNKNOWN で止める現行仕様が適用されていない。記事・論文・toy repository・DE summary の license を、別 raw ファイルの permission に外挿できない。

必要な修正: source 単位で承認根拠/hash/permission state と使用 role を whitelist。未解決 source は train/eval/features/latent basis/means/normalizers 全てから除外。H1/Nadig を除く監査経路は継続可能であり、全面停止や新たな大規模取得は必要ない。CD4/VIP/KOLF は registry で今回未列挙だが、将来 parser 入力に来ても hard deny とする。

### C4: MSE の oracle amplitude を方向改善・実運用改善と同一視できない

現在の reference-amplitude rescale は PB-only 条件を近似する有用な発想。しかし production `neighbors.pb_final` は **anti-share → CPM norm へ rescale → neighbor cap** の順序で、cap 後の norm は rescale 前の値と完全同一ではない (`src/vcc2026/production/neighbors.py:173–186`)。SafeAnalogV0 は promoter/caps/NTC bounds/z-ramp を省略する。さらに gate の MSE は held-out truth からモデルごとに scale を最適化し、固定 B/claim と m の実装差を吸収してしまう。

非零で <P,T> が正の場合、oracle MSE は `1 - c_E²`。20% 相対低減条件は `c_E,new² >= 0.2 + 0.8*c_E,safe²` であり、official raw MSE を 20% 減らしたという意味ではない。振幅や cell noise が固定された pipeline への保証にもならない。これは選択用の可変係数として使わず、**oracle lower-bound 診断**として明示する。

必要な修正: gate MSE を predeclared unit scale または内側だけで固定した scale として定義し、既存 B/claim を保持する production-compatible amplitude の評価と併記。own-amplitude/unit/reference/oracle を分け、target norm correlation と source n_cells/depth に対する confounding を必須出力にする。scale の truth fitting、n_cells feature、norm だけの改善を direction の改善と数えない。gate 数値は変えない。

### C5: target mask・強応答集合・joint folds を固定してから評価する

per-target own-gene exclusion と retrieval の全 panel-target-gene exclusion が実装されている点は有用。ただし centered cosine/top-100 の `center(P/T)` は own gene を除く前に across-target mean を計算する (`metrics.py:20–43,65–78`)。target j の self-KD が gene j の列平均に入り、他 target i の centered feature に残る。これは直接 self-gene を除外しただけでは消えない。A2 selection metrics は own-gene/panel mask がなく、strong quartile も A4 の raw-norm top-ceil(N/4) と違い centered norm の quantile (`linear_tensor_pb.py:1238–1262`)。

必要な修正: 採用する mask と centering order を事前固定し、候補・Safe・selection/evaluator の全経路で一致。全 evaluation-target genes を feature columns から除いてから center する主解析、または masked column-mean の厳密な定義が必要。strong quartile は固定 mask 上の truth norm に基づく同一集合を両モデルへ適用し、結果後に別 quartile/rank 定義へ変えない。truth による評価時 quartile 定義自体は適法で、selection に outer truth を使う行為と区別する。

4-fold では各 gate が異なる fold で落ちると「各 gate 3/4」でも joint PASS は 0 になり得る。現行の「少なくとも 3/4 folds で改善」は、**同じ 3 folds が全数値 gate を満たす**条件として freeze すべき。3-fold は全 3 folds。NaN/Inf/leakage/axis/license/provenance は全 folds、Safe と候補の双方で満たす。`evaluate_gates` は候補 integrity しか PASS に使わないため、参照 integrity の failure も明示的に止める。

### C6: Safe analog の勝利を Safe production の勝利と呼ばない

継承 `PROTOCOL.md` fidelity table は、NTC-only ctrl-cov k20、z-ramp、NTC inter-guide clip、promoter override、2–50kb cap、stochastic emission/collapse/B-claim/self-KD、target set の差を認めている。A3 NPZ 出力には ctrl_basis/control cells がなく、`predictors.py` は差を SKIPPED と返す。primitive の random-data parity は full chain parity を証明しない。

必要な修正: source/fold 特有の必須除外と本物の implementation 差を分ける。held-out control のみから作れる extras の閉鎖可否を整理し、漏洩しない範囲で deterministic reference chain を production source と照合する。Orion を hold out した fold に、production neighbor gate が両 Orion truth を読み込む経路を持ち込まない。閉鎖できない差は fidelity limitation とし、sealed gate PASS でも lightweight evidence の範囲を越えた production adoption/score forecast を認めない。

### C7: 圧縮 PB の全ロードは inherited 6 GiB cap と整合しない

metadata の n_targets × 18,533 × 2(lfc,dcpm) × 4 bytes から、全 8 contexts の配列だけで **8,301,301,360 bytes (約 7.73 GiB)**。NPZ stored bytes は 5,746,558,003 で、disk size を RAM estimate として使えない。Orion 2 contexts だけで 5,427,055,456 bytes (約 5.05 GiB)。A4 full-load path は全 inputs を同時保持し、6 GiB 上限を評価開始前に超える構成になる。float64 query/render/center/metric copies、SVD workspace、N×N retrieval はさらに必要。

必要な修正: 明示する query rows と training rows の bounded streaming、別研究 cache の uncompressed/memmap 等を選び、peak RSS を小さな代表 slice で測る。cap を黙って引き上げない。source hashes を保持し、Safe NPZ/cache を上書きしない。6 GiB + swap 2 GiB を無効化する full-load 作業は veto。

### C8: freeze record は実行時コードと結びつける

manifest の自己 hash と NPZ hash は有効だが、runtime の metric/model/reference/grid/license sidecar/code が freeze された hash と一致するかを検証しなければ、ルールを変えた実行が同一 sealed manifest を名乗れる。source snapshot SHA、dependency lock、feature/factor fit scope、selection log と query membership の hash を plan と出力に結び、結果前変更のみを許す。継承 A2 が期待する gene_mask mapping と A4 が出す `{indices,n,sha256,rule}` の schema も一致しておらず (`linear_tensor_pb.py:203–218`)、adapter contract を synthetic に確認する必要がある。

## proposed method

1. 現行仕様優先の新しい研究 protocol を作り、継承コードは immutable evidence として保持する。全 blocker を first metric 前に処理する。
2. license 記録がある Replogle/Orion core を起点とし、source aliases、guide/cell/control sidecar、mask、folds/target hash/query counts/除外理由を固定。RPE1 suitability は metric を見る前に決め、利用不能なら理由を添え 3 folds とし、4th fold を捏造しない。
3. linear は最小で安定した ridge または固定の単純 donor mean から。166-config 全探索を初回の前提にしない。source responses の同一 target 行は許可された入力として扱うが、outer perturbed rows と query targets のラベル利用は区別する。fixed gene factors/normalizers は inner training labels のみで fit。
4. 各 outer fold 内で利用可能な training contexts を使った inner context/target validation に限り選択。内側に独立文脈が不足する場合は固定構成・固定 alpha を事前登録し、弱い識別力を報告する。全 outer を pooled winner へ使わない。
5. production-compatible reference norm を固定し、同じ masks/targets/strong quartile で Safe analog・linear・STATE を評価。MSE amplitude と target-cell-count 診断を主 gate と別名で保存する。
6. hard gates: centered cosine +0.15、strong quartile +0.20、top-100 sign +0.05、PB MSE proxy 20% reduction、same-target retrieval 非悪化、PDS-like -0.01 以内を同一 3/4 または 3/3 folds で要求。integrity は全 folds。小標本 bootstrap/target-block uncertainty は判断補助で、threshold を緩和しない。
7. STATE は許可された synthetic small smoke の feasibility と PB model evidence を分ける。STATE 採用には全 hard gates、linear に対して MSE median ≥10% 良化、centered cosine +0.05、resources fit、Red Team critical 0 が必要。synthetic smoke PASS を cross-context predictive PASS と扱わない。

## leakage risks / resource estimate

leakage の具体的経路は C1–C3/C5/C8。control-only held-out access は設計上許可されている。control representation 自体を一律に漏洩扱いしないが、control の lineage/count/reuse と perturbation cells が混じらない証拠は必要。H1 の繰返し NTC は representation/uncertainty の重みを過大にし得る。vector が少し違うことだけで独立 cell pool と決めない。

継承 grid の JSON だけから数えた configurations は mean 6、ridge_stack 96、rrr 32、tensor 32、合計 **166**。4 outer folds だけでも 664 model runs、inner repeats が増える。各 fit の実測時間は UNKNOWN。この規模は「軽量」という語だけでは正当化されない。

初回は serial、bounded representative slice、BLAS threads 明示、research-local cache/output/temp/venv と、予め固定した wall/RAM/swap/disk log で予算を立てる。linear peak と full time は未測定。STATE CPU-only synthetic smoke は user の 60 min、unexpected download 5 GiB、output 10 GiB、memory risk 停止条件を維持。local full STATE training は GPU 不在の継承記録に加え、今回明示禁止。cloud/HPC availability は UNKNOWN であり実行しない。

## expected MSE / PDS / REACH・FID impact

| metric | 期待できる仕組み・限界 | 初期 evidence 判定 |
|---|---|---|
| MSE | held-out response の方向が改善すれば PB log mean error が減る仮説。CPM norm/B-claim 固定により自由な amplitude correction はできない。oracle scale、source n_cells/depth、mask 縮小だけの利得を排除する必要がある | 大きさ・符号とも UNKNOWN。実 measured delta なし |
| PDS | PB target-specific direction の改善は cosine retrieval へ寄与する可能性。共通 target gene を除き同じ query panel で判断 | UNKNOWN。-0.01 guard を緩和しない |
| REACH | DEG/regulon/response feature の改善は仮説。PB cosine や source retrieval の改善だけでは real-cell 判定を保証しない | UNKNOWN。今回 PB proxy から数値 forecast 不可 |
| FID | cell distribution と covariance、固定 emitter/collapse/CPM が支配する部分がある。PB mean が改善しても FID が連動するとは限らない | UNKNOWN。PB-only に大幅 FID gain を仮定しない |

## D/E/F transfer rationale と Overall 0.175 / 0.20 claims

entire-context holdout は D/E/F の未観測 response に近い比較軸だが、訓練元の cell line/assay/depth と、将来 official final context/panel の分布は異なる。K562 essential/RPE1 と Orion の query universe 差、共通 mask の狭さ、源泉再構築品質が transfer evidence を制限する。final target list で fit/feature 選択をしない。KOLF や context-conditioned Candidate C の POST_FINAL_ONLY 判断を今回の証拠不足を埋めるために混ぜない。

VERIFIED な frozen component scores の平均から、Overall 0.175 には component-score 合計の **+0.1533941658**、0.20 には **+0.3033941658** が必要。他 component が不変なら MSE component 単独でその改善が必要である。これは必要条件の算術で、達成確率ではない。

HYPOTHESIS として歴史的 A6 算術 source の local linear MSE slope -1.0528 を frozen point 周辺で仮定すると、他成分不変で 0.175 は raw MSE 約 0.77344、0.20 は約 0.63096 に相当する。同 slope 自体は official current scoring formula の確認にならず、今回の実 model evidence でもない。仮に **official raw MSE** が 20% 減って 0.73531 になっても、その仮定では Overall 約 0.18169 に留まる。**A4 oracle PB MSE の 20% reduction はこの raw-MSE 仮定を満たした証拠ではない。**

現時点で 0.175 の projected PASS、0.20 の expected reach を表明する根拠はない。0.20 は aspirational のまま。Stage 1 threshold に用いる official metric/score mapping と、reference fidelity/uncertainty を別に確認する必要がある。validation leaderboard を slope/alpha/grid の tuning に利用しない。

## HYPOTHESES

- control-conditioned ridge が単純 Safe analog を上回る可能性。ただし独立 training contexts が少なく、文脈識別・assay confounding の方が強い可能性もある。
- source count/energy を reliability として扱うと改善する可能性。ただし inherited K562 reconstruction の雑音を生物学的 target strength と学習する逆方向もある。training-only n_cells ablation が必要。
- STATE は control context embedding の非線形性から利得があり得るが、synthetic smoke、checkpoint license、real-data transfer、deadline/resources は別の検証事項。

## UNKNOWNS

- real PB の guide/cell/control disjointness、alias normalization の完全性、実 guide 交差件数。
- H1/Nadig raw の利用条件、H1 NTC 同一 cell pool の membership、merged partition の guide sidecar completeness。
- 実 common gene mask/query counts と fold に十分な target 数があるか。3/4 folds の evidence が training chemistry の偏りだけでないか。
- current Safe source/worktree/artifact の live integrity、現在の RAM/disk/process と研究環境の dependency lock。これらは Coordinator の current audit と照合する対象。
- 新しい model/reference/evaluator 実装と freeze hashes。初回の独立性のため未読。
- real model MSE/cosine/PDS/norm/count/REACH/FID、official score の新候補予測、final D/E/F truth。欠測を NA/UNKNOWN として保持する。

## falsification tests — 実行提案のみ

本 role は以下を実行していない。修正担当が synthetic と bounded metadata から、real outer truth 開封前に確認する。

1. Outer truth を禁止しても grid/alpha/normalizer が決まるか。outer PB read audit で ctrl-only keys と許可された evaluator-only access を区別し、全 outer pooling を検出する canary。
2. guide/cell sidecar を除去したとき UNKNOWN/HOLD になるか。別名・pair-order reversal・再処理同 source・shared cell/control membership の canary を 0 件扱いしないか。
3. license UNVERIFIED source に QC PASS/training role を与えても loader/selector が停止するか。DE-summary/toy の license を raw へ移さないか。
4. norm-only/positive scalar multiplication/zero prediction が方向 gate を通らないか。main fixed-scale MSE と oracle bound の差を保存し、outer-truth rescaling を選択に使わないか。
5. self-target-gene だけに巨大変化を入れた canary が centered cosine/top100/strong quartile/retrieval を押し上げないか。mask→center order と strong subset が両モデル共通か。
6. 4 folds で各 gate だけ 3/4、joint 0 の fabricated gate table を overall FAIL とするか。Safe integrity failure も FAIL にするか。
7. alpha=0 が fixed reference と同一か。production postprocess の順序/cap を含む tiny analytic parity と、適用不可部分の fidelity flag が一致するか。
8. source target shuffle、control-context shuffle、n_cells/energy ablation、training-only gene-factor fit scope を確認。効果が feature count/recovery の代理だけなら biological transfer 仮説を棄却する。
9. 6 GiB scope 内で representative slice の peak RSS/log/timeout/output path を計測し、compressed full-load と SVD/retrieval の copy を検出する。Safe cache を write path に持つ設定を拒否する。
10. freeze 後に runtime code/grid/mask/sidecar/dependency を一つ変えると拒否されるか。複数 candidate/alpha/test 再閲覧の回数を登録し、outer metrics で追加探索しないか。

## hard vetoes / STOP scope

- 外側 held-out perturbation truth による model/grid/features/alpha/scale 選択、leaderboard tuning、hidden truth、final-target fit。
- guide/cell UNKNOWN の zero-gate PASS、禁じられた guide/cell 重複、unknown license/provenance source の dependent fitting/evaluation。
- 現行 hard thresholds または fold joint 条件を結果後に緩和、対象 gene/target/strong quartile を metric を見て変更。
- oracle-amplitude PB gain を official MSE/Overall 0.175/0.20 の実測・予測証拠として報告。
- memory cap を超える full-load、無承認 full training/large download/production D/render/prep/submission、Safe source/config/cache/env の変更。
- Candidate 3 を Stage 1 前に実装、closed CD4/VIP/KOLF の混入、runtime freeze hash の不一致。

STOP CONDITION: stage = inherited-path reuse before first real fit/evaluation; expected = nested training-only selection、verified provenance/license/guide/cell gates、bounded resource; observed = C1–C3/C7 の静的な反例。affected files は上記 hash table の A2/A3/A4。logs = 本 report のコード行参照・42-file hash audit・metadata resource 算術。実 model fit/eval/tests/PB read は未実行。repository status は本 role の Git 操作禁止により未測定。推奨 = Coordinator が新しい研究実装で入口を修正し、独立 cross-review 後に必要な段階だけ再開。source/license/leakage に依存しない read-only audit/documentation は継続可能。

## verdict / confidence / change conditions

**HOLD_NEEDS_DATA**: sealed performance と採用判断を保留。**GO_LIGHTWEIGHT** の範囲は read-only provenance/metadata audit、既承認の隔離された synthetic contract/resource smoke、結果前の新 protocol/source 修正まで。linear/STATE をモデル能力の理由で REJECT したのではなく、現行 inherited evaluator/selection 経路を採用の根拠として使えないという判定。STATE と linear の実性能 confidence は **UNKNOWN**。具体的な code blocker の confidence は **high**、D/E/F transfer と projected score は **low/unknown**。

変更条件: C1–C8 の処理を結果前に新 protocol/hash として確認、source/license/guide/cell/control provenance を verified 状態へ、資源実測が既定 budget 内、mask/reference/gate/inner-selection の synthetic falsification が PASS。その後、同一 folds/masks の one-shot outer metrics と全 hard gates を確認できれば GO_LIGHTWEIGHT を検討する。source の証拠が取得不能なら当該 source を事前除外し、残った folds/coverage に対して同じ gates を適用する。両 candidate FAIL なら PB sprint STOP。0.20 に合わせた gate の読み替えは変更条件に含めない。
