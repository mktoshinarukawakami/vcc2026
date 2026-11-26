# A2 Linear / Tensor Modeler — Round 2 独立初期分析

作成日: 2026-10-18 JST。対象: `linear_tensor_pb_v1` の軽量 PB direction generator。
結論: **HOLD_NEEDS_DATA**。継承コードの CPU scalar ridge / 2係数 stack は再利用可能だが、guide provenance の監査と学習内 nested selection の実装確認を終えるまで実データ fit / evaluation を開始しない。166候補 grid と外側 held-out `val` による既存 `select` は今回使用しない。

この報告は初期分析であり、他の新しい `agents/` 報告・結論は読んでいない。モデルの import、fit、metric 計算、Safe producer helper の読込み・import、Git 操作、外部データ取得は行っていない。Safe / accepted / inherited artifacts は変更していない。

## Evidence Pack と根拠の範囲

- authoritative specification: `evidence_pack/USER_HANDOFF.txt`。現行 `AGENTS.md` と併読した。
- Evidence Pack `MANIFEST.json` SHA-256: `41b51553a9573465ef4068da9a51317566f637f08abe0e3c69ea16b6e01d008b`。指定値と一致。manifest 内42ファイルの bytes / SHA-256 も、この research worktree のコピーに対して全件一致した。
- Safe execution SHA: `2745444872fc8f68910bd55a35364b4f925f84bf` は上記 pack と `safe_frozen/BASELINE_FACTS.yaml` の記録。Safe 原本の全 cache / producer / environment の再監査を A2 が行ったという意味ではない。
- 読んだ継承資料: `inherited/A2_linear/{linear_tensor_pb.py,grid_v1.json,DESIGN.md,test_linear_tensor_pb.py}`、`inherited/A3_data/{DATA_REPORT.md,source_registry.yaml,build_stats.json,shared_targets.json,SHA256SUMS.txt}`。A3 は accepted metadata として扱い、新規 A3 の結論は参照していない。
- 過去の否定証拠: 元からある `reports/asym_ridge_transfer.md`、`reports/loco_benchmark.md`、pack 内 `ROUND1_COORDINATOR_SYNTHESIS.md`。過去の metric は今回の sealed gate や選択用 score に流用しない。
- PB 原本は `/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A3_data/pb/` の指定8ファイルだけを、ZIP directory と各 `.npy` header に限って read-only で確認した。配列 payload / response truth は読んでいない。現在の PB 全体の SHA-256 は A2 では再計算していない。

確認した小さな source file の SHA-256:

| file | SHA-256 |
|---|---|
| `inherited/A2_linear/linear_tensor_pb.py` | `030d7d1403e98e04b06c0d81236dd0bb4a291ab65567ec5622b7e6f8e6e47bd8` |
| `inherited/A2_linear/grid_v1.json` | `72a6e00e6ebc0a15a66ec7e84ac42f53192e95841fa727db60e5fdc8d05dd3cb` |
| `inherited/A2_linear/DESIGN.md` | `f023d33ef54aca553b25f7ba92e2eeaf24a96bd1a5d923206158cb12ff162644` |
| `inherited/A2_linear/test_linear_tensor_pb.py` | `6708559f3199f59da95360227f7136c2800344523571f2a52e02b7bce1022c5e` |
| `inherited/A3_data/DATA_REPORT.md` | `6adf9c80d956973384a6eeaa83da9d95caf5e5918beb41cccf8a02a3a327fe5f` |
| `inherited/A3_data/source_registry.yaml` | `fa9dfcdf3d62f07e5d09b39fcfd4416efea93cec3d803fdec9015907da54d925` |

## VERIFIED — 今回直接確認した事実

1. grid JSON の直積を標準ライブラリだけで数えると、`mean:6`, `ridge_stack:96`, `rrr:32`, `tensor:32`、合計 **166 configs**。モデル module は import していない。
2. 8 PB はすべて指定絶対パスに存在する。`genes` は header 上 `[18533]`、`lfc` / `dcpm` は C-order float32 の `[target数,18533]`、`detected` は `[18533]` bool、`n_cells` は target 数と同じ int64 vector。全 member は ZIP deflate 圧縮されている。
3. PB member 名に guide ID、guide sequence、guide-to-target mapping はない。`kd_self_lfc`、depth metadata、target の Ensembl / symbol metadata はある。guide membership はこの PB だけでは検証できない。
4. 現在の header / file byte size は、読み取った A3 registry の target 数 / 出力 byte size と一致する。これは payload integrity、gene 名の一致、NaN 数、license の直接検証ではない。

| context | target数（header） | file bytes（stat） | 今回の初期案での扱い |
|---|---:|---:|---|
| K562_essential | 2,057 | 138,463,564 | K562 outer truth 候補。training 側には GWPS と同時投入しない |
| K562_gwps | 9,853 | 639,078,686 | 1つだけの K562 source 候補。K562 holdout では全除外 |
| HCT116 | 18,293 | 2,165,885,566 | train / outer holdout 候補 |
| HEK293T | 18,311 | 2,250,173,946 | train / outer holdout 候補 |
| RPE1 | 2,390 | 168,325,170 | 第4 fold 候補。guide audit が必要 |
| H1 | 300 | 36,096,538 | license 未確認のため本案から除外 |
| Jurkat | 2,393 | 167,577,195 | license 未確認のため本案から除外 |
| HepG2 | 2,393 | 180,957,338 | 現行 handoff の使用候補リスト外かつ license 未確認。本案から除外 |

## SOURCE_DERIVED — コード / 記録から導いた事実

- `linear_tensor_pb.py:168` の manifest loader は target の train/val/test 重複と「同じ context ID の held-out / train 重複」を拒否する。cell-line equivalence / guide set の検査はない。したがって `K562_essential` と `K562_gwps` を別IDにしただけでは同一 cell line holdout を守れない。
- `FoldProblem` (`:301`) と `DataView` (`:483`) は fit 用 target rows を train に制限し、fit/predict の held-out NPZ の array access を `genes`, `ctrl_cpm`, `detected` に制限する。source の val/test target responses は query INPUT として使える。held-out perturbation response の学習使用とは区別される。
- `max_label_per_context` (`:376`) は `SHA256("A2cap|" + target)` の順序で label rows を cap する。cap は存在 target に対して適用され、query rows は cap されない。mean、target statistics、moments は残された train labels から作る。
- `MeanTransfer` (`:894`) は全 source 共有の scalar ridge。`RidgeStack` (`:823`) は gene/control features と任意の source deviation / per-gene deviation を持つ。`lam_dev=None` と `lam_gene=None` で小さな共有係数モデルに制限できる。
- ridge の fitting (`:714–805`) は training contexts の leave-one-context-out pseudo-tasks。各 pseudo-task の label row weight は `1/n_rows`。loss の gene mask は label context の `detected` で掛ける。missing source gene / row は0表現となるため、mask と coverage を外から厳密に固定する必要がある。
- **既存 selection は現行仕様に不適合。** `load_eval_labels` (`:1219`) は指定 held-out context の `val` LFC を読み、`run_select` (`:1331`) は outer folds に直接適用してその truth を candidate ranking に使う。test row を読まない canary だけでは、outer-heldout validation truth で hyperparameter を選んだ問題は防げない。`DESIGN.md` §4 の「sealed fold の held-out val だけで選ぶ」も修正対象。
- `run_select` は `n_sources > 0` の query だけ scoring する。coverage failure を有利な評価母集団に変えないため、これを authoritative evaluation に流用しない。
- `npz_rows` (`:111`) は選択 rows / columns の resident RAM を抑える。しかし deflated ZIP member の先頭からの seek/read で、散在する rows に到達するまで非選択 rows も展開する。512 label cap は RAM / fitting cost を抑えても、Orion file の I/O を512行分に抑える保証はない。
- moment builder は `target_features=["one"]` の scalar / stack でも全3 target features 用 sufficient statistics を作る。grid を小さくするだけではこの余分な moment cost は消えない。一方、同じ `FoldProblem` の cache を使えば同一 `rho` / feature set の candidates の moments を共有できる。
- synthetic exact-recovery、fingerprint canaries、streaming、determinism tests は source 内に存在する。`DESIGN.md` は2026-10-17に20 passedと記録している。**今回A2は tests を実行していないため、現在のPASSは未検証。**
- A3記録は Replogle CC BY 4.0、Orion CC BY-NC-SA-4.0（2026-08-23 human approval の記録）、H1 / Nadig license UNVERIFIED とする。これは A3 記録からの引用であり、A2による現在の公式 license / challenge permission の独立確認ではない。
- A3記録では 431 unresolved genes は全 context で undetected、Orion は弱い KD を含み、CPM denominator は source 間で異なる。K562_essential / RPE1 / Jurkat / HepG2 は共有 Replogle guide design。PB に含まれる source cells の exact guide set / overlap は未検証。
- A3の4-way共通targetは essential 2,002 / GWPS 2,326、official 300 panel overlap はどちらも0。検出 gene intersection は essential版6,721 / GWPS版6,596。この common-target benchmark のPASSは final-panel coverageの証拠にならない。
- Safe pack は Overall 0.149434、PDS 0.818242、MSE 0.919140、FID 0.504858、REACH 0.136674、self_best / not strong_pass を記録する。toki315差の約69%が REACH、MSE はほぼ不変。3変更が同時なので個別効果の帰属は禁止。
- 過去の asymmetric ridge report は K562→HCT116 R² −2.878、same-target median cosine 0.0041、同技術 Orion↔Orion R² +0.144 を記録する。Round 1 synthesis は PB-side 一様 scalar gain が B/claim calibration で相殺されると記録する。いずれも今回の dataset/mask/split 上で再測定した値ではない。

## INFERENCES — 方法選択と解釈

1. simplest mandatory baseline は既存 `mean` の fitted scalar。真の cross-context direction 改善を試す最小の拡張は、source/held controls の発現差で gene ごとに source contributions を変える2係数 shared stack。SVD、RRR、tensor、energy/n_cells gating、per-gene fitted weights は最初の20分枠に不要。
2. 正の一様 scalar は centered direction / sign を改善しない。scalarによる raw MSE 低下だけでは sprint のPB direction premiseを満たさず、downstream B/claim calibrationでも相殺され得る。scalar は STATE が単なる shrinkage を学んだだけかを測る対照として価値がある。
3. 平均 target response / source mixture の寄与と target固有 direction を別々に評価する必要がある。低応答 target 多数に対する縮小で良い MSE が出ても、strong quartile / retrieval を失えば採用しない。
4. 主な当面の障害は新しい大規模データではなく、guide sets の既存資料との対応、outer/inner split の分離、現在の input integrity の確認である。これを欠いたPB-only benchmarkは「sealed」の証拠にならない。

## HYPOTHESES — 未測定の機序と期待

- `expr_absdiff` gate は source と held controls の発現差が大きい gene の response を減らし、異なる context にそのまま source LFC を転写した誤差を軽減し得る。
- source間の downstream response 信号が弱い場合、2係数でも centered cosine +0.15 / strong quartile +0.20 のゲートは通らない可能性が高い。過去のnear-zero transferはこの負の仮説を支持するが、現行PBを反証する測定ではない。
- 全般的 amplitude shrink は MSE proxy を改善し得るが、direction が変わらなければ PDS / REACH / FID の改善にはつながらない。

| outcome | 初期期待（結果ではない） | 採用判断への含意 |
|---|---|---|
| PB MSE | scalar / stack による低下はあり得る。20%減を予測できる証拠はない | rawとcentered、scale-optimal diagnosticを併記し、global scale効果を区別 |
| PDS / retrieval | shared-response shrinkや重み変更で悪化し得る。改善量 UNKNOWN | same-target非悪化、PDS-like低下 ≤0.01 を要求 |
| REACH / FID | direction変更があれば間接的改善はあり得る。PBだけで数値推定できない | cell distribution / emitter / calling-rateは今回未実測。改善を宣言しない |
| Overall 0.175 / 0.20 | numerical projection UNKNOWN | PB gate通過は最初の必要条件。Overall保証やlinear superiorityを主張しない |

## UNKNOWNS — fit / 評価開始前に埋める事項

- exact guide ID / sequence / dual-guide pair → target → source row の対応と、outer / inner 各foldの overlap。共通 library という記述だけで leakage=0 としない。
- Replogle / Orionについて現在の authoritative license・許諾記録との対応。H1 / Nadig はUNVERIFIEDのまま本案から外す。HepG2、CD4、VIP、KOLF、Jiang、hidden truth は本案へ追加しない。
- 原本 PB の現在の full-file hash と accepted registry hash の一致。headerとbyte size一致だけでは足りない。
- split / target group / gene mask / guide exclusion / source availability manifest の最終内容とSHA。
- gene labels の current equality、detected gene payload、NaN/Inf、適用後のtarget coverage。初期分析ではresponseを開いていない。
- isolated research environment での NumPy availability と current synthetic checks、hard memory/time enforcement の実行可能性。
- 実際の cold deflate I/O、CPU/RSS、inner-selected configs、outer metrics、uncertainty、D/E/F のcontrols/target distribution。すべてNA。

## Proposed method — 評価前に固定する軽量案

以下はA2の事前登録案であり、まだ実装・実行されていない。cross-reviewとprovenance / leakage gateを通した後、Coordinatorが結果を見る前に plan と manifests へ固定する。

### 1. Source / context と target block

- 候補source set は `K562_gwps`, `HCT116`, `HEK293T`, `RPE1` の4 cell lines。K562 outer truth は、既存A3案どおり `K562_essential` を主候補として事前固定する。GWPSを使うtraining-runにessentialを同時投入しない。K562 heldoutでは双方と他のK562由来inputs/labels/cacheを除く。
- 4 fold の eligibility はmetadata/provenance段階で固定。RPE1が適合しないと事前に判明した場合だけ3 fold化を事前登録する。4fold中の不良metricを見て3foldへ変更しない。
- target key はcanonical target / Ensembl identityで統一し、同じgeneのaliasesと全guidesを1 blockに束ねる。NTCは response labels に含めない。
- outer train / val / test membership をstable hashで先に固定し、val / test targetは全sourceで fit labels、means、statistics、feature/basis learning から除外する。sourceでの同target responseはguide audit済みのquery INPUTとしてのみ使用する。outer val / test response truthはhyperparameter選択で一切開かない。
- label cap は各training context最大 **512**、既存 `A2cap|target` hash orderを固定。capはcontext label availabilityにのみ依存させ、response energy / KD値 / leaderboardでtargetを選ばない。
- inner selection queries はouter-train target blockの独立固定hash splitの20%から最大 **128**。outer evaluation target集合は全モデルで同一の事前登録hash cohort、最大 **256**。cohortはresponse strengthを見ずに作り、source coverageがないtargetを結果後にdropしない。全target coverage表も別途出す。
- label fitting / query use の source eligibility はguide overlap / provenanced membershipだけで事前に固定する。guide exclusionで利用不能となったsource rowはmetadata上 unavailable とする。source fallback / mean-only対象を全モデル共通の母集団で報告する。
- KD response を使った post-hoc filtering / strong targetのみのfitは行わない。depth・KD diagnosticsはevaluationに残す。現在のコードはfitで `kd_self_lfc` を読まない。

### 2. Fixed gene mask

- 最初の軽量lossは、事前登録source / outer truthで測定されるgenesの固定intersectionを使用する。maskはtarget response値から作らず、axis / measured panel / control-only情報から作る。outer truthがessential、trainingでGWPSを使うため、両K562 panelを含むintersectionを計算・freezeする。最終gene数は現時点 UNKNOWN。
- 同一gene mask / target cohortを Safe analog、scalar、stack、STATEに適用する。innerでも既に固定したmaskを使い、metrics後のfeature/gene pruningをしない。
- outside-mask出力は18533軸へ0で拡張して `pred_mask=False` を付ける。0を測定結果と解釈しない。数値上の0填めを失われたmeasurementとしてlossに含めない。
- held context のcontrolsはcontext表現とLFC→delta conversionだけに使える。held perturbation cell由来の平均・feature・response-based QC・depthはfit/selectionへ入れない。

### 3. Six-config grid と mechanism

共通固定値: `response="lfc"`, `kappa=1.0`, `rho=1.0`, `mean_mode="avg"`, `tau=0.0`, `seed=20261018`, `t_chunk=256`, `g_chunk=512`。mean termはtraining label meanの等重み平均。`avg_fit`、κ=0.25、target energy / cell count gating、RRR、tensor、gene-specific residual は使用しない。

| configs | family | parameters | learned degrees of freedom |
|---|---|---|---:|
| M01 / M1 / M10 | `mean` | `lam_shared` = 0.01 / 1 / 10 | 1 scalar |
| S01 / S1 / S10 | `ridge_stack` | `gene_features=["bias","expr_absdiff"]`, `target_features=["one"]`, `lam_dev=null`, `lam_gene=null`, 同じ3 `lam_shared` | 2共有係数 |

中心化 source response を `x_s[t,g] = lfc_s[t,g] − mu_s[g]`、availabilityを `n_avail(t)` とすると、scalarは `gamma * sum_s x_s / n_avail`。stackは `sum_s x_s * (theta0 + theta1 * abs(log2(1+ctrl_held[g]) − log2(1+ctrl_s[g])) / train_control_sd) / n_avail`。これにtraining-only mean termを加える。

source別自由係数を学ばず、gene/controlの発現差だけで平均のdirectionを変える。Safe productionのsource weights / source set / emitter / seeds は変更しない。learned PB candidateの機序として研究outputに記録する。

### 4. Nested TRAINING-context selection

各outer fold `c*` について、training cell lines `S` 内の各 `c_inner` を丸ごと inner heldout にする。inner fit sourcesは `S minus c_inner`、fit targetはouter-trainのinner-train blocks、selection truthは **c_inner の inner-val target responsesだけ**。outer `c*` の応答arrayはこの全工程からアクセス不能にする。

- 全6 configsを同じinner problemsで評価する。選択基準は各inner contextでtruth energyに正規化した raw PB MSE、context等重みのmedian最小。tie（絶対差 ≤1e-12）は高いmedian centered cosine、scalar優先、強いregularization優先、stable config IDの順で解消する。
- same inner `FoldProblem` のmoment cacheを6 configsで共有する。選択済みconfigだけをouter-training contextsでrefitし、outer query predictionを生成する。
- outer-foldごとのconfig差は同じnested procedureの結果として記録する。outer scoresを合算して1 global configを選ぶこと、外側valを「inner」と呼び替えること、outer metricを見てgrid/familyを追加することは禁止。
- 新context向け最終configが必要になれば、同じ凍結したselection algorithmを許可されたsource TRAINING contexts内だけで適用する。outer評価結果 / A/B/C board / final target listで選ばない。最終panelへのfitやproduction manifestは今回作らない。
- 既存 `load_eval_labels` / `choose_config` / `run_select` はこのnested hierarchyを強制しないため、outermanifestを直接渡さない。research内の明示wrapper / inner manifestsとauditが必要。outer scorerはpredictionとselection recordのfreeze後に別責務で動かす。
- blend αは今回のA2初期案では未選択。後で {0.25,0.50,0.75,1.00} を検討する場合もselectionのtraining-only inner hierarchyへ置き、outer結果を使ったα選択による楽観評価を避ける。生PB候補のouter gateに失敗した後のα探索でgateを救済しない。

### 5. Output contract と uncertainty

held context-target PB `lfc`, `dcpm`, fixed measured gene mask、target / axis order、source availability / guide exclusion理由、zero-source count、model / split / input / array SHA、inner config selection record、read-member audit、wall time / RSSを記録する。`dcpm=(ctrl_held+1)*(2^lfc−1)` はcontrol-based conversionに限定し、PBをraw countとして出力しない。

不確実性はprediction source間のspread、source数、inner-selected configの安定性などのdiagnosticとして記録する。外側truthに合わせてreliability coefficientsをfitしない。uncalibrated spreadをconfidence intervalと呼ばない。

## Leakage / resource assessment

| risk | required control / stop |
|---|---|
| outer truthでmodel / α選択 | inner manifests + outer-response deny-list; accessした時点でSTOP |
| duplicate K562 lineage | line-level groupingをouter/innerで強制。現行ID guardだけでは不足 |
| shared guide / off-target | exact guide membership audit。unknownをzero leakageへ置換しない。overlapがquery INPUTに残る場合もSTOP |
| query targetsがstatisticsへ混入 | mean/target stats/cap/momentsはinnerまたはouter train labelsのみ。query mutation fingerprint canary |
| unavailable genesをzero labels扱い | fixed measured-gene intersection + strict finite check。outside maskはunmeasured |
| coverageによるmetric対象選別 | fixed cohortの全targetを同じruleで評価。zero-source対象も件数/fallback/metricsに残す |
| cell count confounding | cell-count featureを使用しない。target norm / n_cells相関とstrata diagnosticsを報告 |
| final-panel dependence | final target listでfit / tuningしない。panel overlapはcoverage情報に限定 |
| resource / Safe integrity | independent process/cache/output/environment、read-only absolute PB、no Safe helper import |

**予算はproposal / ESTIMATEであり測定値ではない。** CPUのみ、GPU不要。全nested selection + selected outer refits + prediction + input checksを **wall ≤1,200秒（20分）** の1 jobとする。thread数4をimport前に固定、hard RSS 4 GiB / swap 0、研究output上限512 MiB、download 0。resource monitor / watchdogを実行前に確保し、上限超過ではSTOPする。未完gridからwinnerを選ばず、partial outputsはINCOMPLETEとする。

- 4 outer × (3 inner + 1 outer refit) = 最大16 distinct fitting problems。6 configs ×12 inner =72 small fitsと4選択済みrefits。config間で共有するdata/momentsを毎回再読込しない。
- training source最大3、label最大512/context、inner query128/outer query256、mask ≤6,721なら、主float32 response arraysは上限およそ3×(512+256)×6,721×4 = 59 MiB。現行moment cacheは3 source ×全3 target featureを使い、3 taskで約12.5 MiB + temporary arrays / BLAS / axis出力。RSS 4 GiBに収まるという見積りだが実測はNA。
- 4 outer ×256 query ×18,533 genes ×2 response arrays ×4 bytes は約145 MiB。diagnostic / selection recordsは小さく、512 MiB output capに余裕を残す。original PBをcopy / rebuildしない。
- deflated LFCの反復展開とhashingがruntimeの主な不確実性。16 problemsでOrionを何度も開けば、選択rowが少なくても展開総量は数十GBになり得る。20分成功は保証しない。既存accepted hashを根拠なく現在のhash確認へ代用しない。
- raw PBを1回だけ読み必要rowをresearch memoryで共有する最適化は、outer/inner DataViewとlabelsの境界を維持できる場合に限る。全gene whole-Orion両responseのresident loadはしない。実装変更もresource budget / leakage canariesを固定してから行う。
- inherited DESIGNのsynthetic4-source×1,600-target実測（scalar/stack約10秒、~0.84GiB）は**継承記録**でありreal-data runtimeではない。そこにある166-gridの1–3時間/fold見積りは今回の20分枠と不整合。6-config以外へ展開せず、large SVD / ALSを開始しない。

## D/E/F transfer rationale と限界

predictionにheld controlsだけを使い、同targetのsource responseとtraining-only mappingからPB deltaを作るので、D/E/Fのperturbation truth不要というインターフェース条件は満たせる。cell line丸ごとのholdout、target block holdout、libraryを跨ぐguide auditは、未観測context/targetへのtransferを試す適切な反証条件である。

一方、共通target集合はessential geneに偏りofficial panel overlap 0、common gene maskは~6–7kに狭い。これをTF/chromatinを含む未知final panelや18533軸へそのまま外挿する証拠はない。K562 GWPSのcondition-level mean reconstruction、Orionのweak KD、assay / CPM denominator差、context数の少なさも残る。PB-onlyでREACH/FIDやproduction emitterの改善を確認できず、SafeのB/claim / mがamplitude差を相殺し得る。Stage 1に到達してもfull D / render / prep / submissionの承認にはならない。

## Falsification tests — 実装後、metricsを見る前に固定

1. held outerの全response memberをNaN/別canaryに置換してもinner selection record、fit fingerprint、outer predictionsが一致すること。outer truth読込みはscorer以外0。held controlsは変更しない。
2. 全contextのouter query target rowsを極端値にしてもfit fingerprints / selected configは不変、同target query predictionだけは変わること。inner-val source INPUTとselection truthはinnerfit statisticsへ混ぜない。
3. IDが異なる同cell-line source、重複target alias、guide collision、同target train/query重複、detected NaN、axis mismatchを入力するとSTOPすること。欠測metadataをPASSにしない。
4. fixed source responsesのtarget対応をhash permutationしたnegative controlはretrievalを失うこと。scalarは正の一様scaleならcentered metricsを変えないことを解析的対照として確認する。negative controlの結果を見てfit/gridを変えない。
5. 同manifest / environment / seedで2回の小さなsynthetic executionがarray hashes / selections一致、moment cache reuseでも非reuse referenceと一致すること。real benchmarkの無条件再実行はしない。
6. untouched Safe analogと同mask/targets/normalizationで下記のuser hard gatesを測る。raw MSEだけが改善しdirection/strong responseに失敗すれば反証成立。

| user hard gate versus Safe | threshold |
|---|---|
| held-out centered cosine | +0.15以上 |
| strong-response quartile cosine | +0.20以上 |
| top-100 sign agreement | +0.05以上 |
| PB MSE proxy | 20%以上低下 |
| same-target retrieval | 非悪化 |
| PDS-like retrieval | 低下0.01以内 |
| NaN / Inf | 0 |
| leakage | 0 |

改善は4foldなら最低3/4、事前登録3foldなら3/3。単一context、scalar MSEだけ、missing-target除外後の指標、平均だけの改善でPASSにしない。target bootstrap等のCIはcontext-independent sample数を増やした証拠としない。gateと不足項目は正直にFAIL / NAとする。

## Hard vetoes / verdict / confidence / change conditions

**Hard veto:** guide/provenance/license unknownのsource依存fit、source/PB integrity不一致、outer truth tuning、held perturbation cells/guide leakage、Safe producer/helper/production設定の依存変更、post-hoc splits/genes/target filtering、leaderboard/A/B/C/final-panel tuning、time/RAM/output cap超過、full training / full D / render / prep / submit / large downloadが必要になった場合。Dependent fitting / evaluationを停止し、read-only documentationだけ継続する。

**Verdict: HOLD_NEEDS_DATA。** CPU ridge mechanism・immutable code reuse・6-config nested procedure自体は軽量研究に適する。現在のPB-only metadataでは「no guide leakage」を証明できず、外側valを使う継承selectorもそのままでは使えないため、real-data fitのGOを出さない。design / small isolated synthetic checksはこのholdと独立して準備可能。

**Confidence:** selectorの不適合とheader/sourceauditは高。実装の再利用可能性は中〜高。20分内完了は中〜低。MSE20%減・centered cosine gates・D/E/F transfer・Overall0.20への寄与は低 / UNKNOWN。測定されたlinear candidate resultは0件。

**Verdictを変える条件:** metricを見ない段階で、(a)許諾・current input hashes、(b)exact guide mappingと全inner/outer leakage audit、(c)fixed source / target / gene / cap / grid / selection-rule SHA、(d)outer responseを禁止したnested wrapperと意味のあるcanaries、(e)20分/4GiB watchdogとisolated environmentが揃えば **GO_LIGHTWEIGHT** へ変更できる。guideが解決不能またはruntimeが超過したらholdを維持し、原因を記録して次の別計画を提案する。gateの緩和、unverified sourceの黙認、166候補探索への復帰はchange conditionに含めない。

今回の実行数: model fit 0 / evaluation 0 / heavy training 0 / data download 0 / D build 0 / render 0 / prep 0 / submit・upload 0 / Safe production change 0。新規書込みはこのA2初期分析レポートだけ。
