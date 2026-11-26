# A4 Sealed Validation & Statistics — 独立初回監査

作成日: 2026-10-18 JST。判定: **HOLD_NEEDS_DATA**。現行の継承ハーネスによる実データfit、alpha選択、sealed benchmark、ゼロリークPASSは認めない。仕様修正と合成データによる検証は軽量研究として進められるが、今回の担当範囲では実装・fit・split freeze・benchmarkを実行していない。

Evidence Pack `evidence_pack/MANIFEST.json` のSHA-256を独立照合した結果:

`41b51553a9573465ef4068da9a51317566f637f08abe0e3c69ea16b6e01d008b`

監査ルートは `/home/user/vcc/worktrees/020-sprint-round2`。`AGENTS.md`、`evidence_pack/USER_HANDOFF.txt` 全文、継承 `A4_sealed` のprotocol/code/tests、継承 `A2_linear` のdesign/code/interface、継承 `A3_data` のregistry/build code/report、Safeの保存済みidentityとresearch側production sourceを読んだ。他の今回の `agents/` 初回レポートは読んでいない。外部取得・ネットワーク・他プロジェクト探索・Git mutationは行っていない。

補助証拠は [A4_evidence/metadata_audit.json](A4_evidence/metadata_audit.json)。SHA-256は `a547a8c26a527007f4b7bfc31171c8c8c2fc4133e4b50fc57e6b6cf960267368`。これはNPZヘッダと軽量配列の監査であり、split manifestでもmetric artifactでもない。

## VERIFIED facts — 今回直接確認した事実

- Evidence Pack manifestの実ファイルhashは指定値と一致した。Pack内の全大型artifactのhash再計算までは担当していない。
- 保存された8つのPB NPZは実在し、各ファイルサイズはregistryの値と一致した。読み取った配列は `targets`, `genes`, `detected`, `n_cells` のみ。`lfc`, `dcpm`, `kd_self_lfc` の値、held-out response指標、candidate指標は読んでいない。全memberの `.npy` ヘッダからshape/dtype/compressionを確認した。
- 全8ファイルのgene axisは既存 `gene_names.csv` の18,533 symbolsと順序まで一致した。target重複、負のcell count、非有限cell countはこの軽量確認では0。
- 全NPZの全memberが圧縮されている。`guide_ids`, cell identity一覧、`ctrl_basis` は全8ファイルに存在しない。`total_umi`, `ctrl_total_umi`, `ctrl_n_cells` は存在し、ヘッダ上はint64。
- Registryは `contexts` の下にcontext IDをキーとするmappingを持ち、QCは `qc.status`、NPZ path/hashは `output.npz` / `output.sha256`、roleは文章型 `allowed_role` に入っている。`guide_definition` / `control_definition` の専用fieldは存在しない。
- 継承 `freeze_split.py` の `_get(..., "npz")` はこのschemaでは `output` のdict自体を返す。`main()` の `Path(r["npz"])` と整合しない。現物registryに対するfreeze成功を想定してはいけない。この結論はsource照合であり、freeze実行はしていない。
- 継承A4はsame-cell-line全contextをouter入力から除外し、target symbolのSHA-256先頭64 bitによってtest 20%、val 20%、train 60%を決める。`K562_essential` をholdoutすれば `K562_gwps` も除外する構造がある。
- 継承A4の `audit_leakage()` はguide IDが欠けると空集合として扱い、guide件数を0のまま返す。未知のguide provenanceをPASSへ変換する実装である。
- 継承A2の `run_select()` は `load_eval_labels(..., prob.held, ..., "val")` を呼び、outer held-out contextのval responseをhyperparameter選択に使う。継承A4の `sealed_decision()` もouter valでalphaを選ぶ。現在の承認仕様にあるtraining-fold内nested selectionに適合しない。
- 継承A4 `all_metrics()` はnorm correlation、cell-count confounding、実際のprediction measured-gene coverageを出力しない。`Prediction` に `pred_mask` がなく、`evaluate_fold()` のmask hash比較はmanifestから再構築したmask同士の比較である。model出力側maskの監査になっていない。
- 継承A4 `evaluate_gates()` は統計gateごとに必要fold数を数え、全統計gateを同時に通ったfold数は報告するだけ。Safe側integrityをgate条件として要求せずcandidate側だけを判定する。

| Context | target数 | `n_cells >= 25` | measured genes | registry QC | 現物guide/cell証拠 |
|---|---:|---:|---:|---|---|
| H1 | 300 | 300 | 17,681 | PASS | NPZにない |
| K562_essential | 2,057 | 2,003 | 7,795 | PASS | NPZにない |
| RPE1 | 2,390 | 2,119 | 8,116 | PASS | NPZにない |
| Jurkat | 2,393 | 2,201 | 8,125 | PASS | NPZにない |
| HepG2 | 2,393 | 2,010 | 8,866 | PASS | NPZにない |
| K562_gwps | 9,853 | 9,730 | 7,541 | PASS | NPZにない |
| HCT116 | 18,293 | 17,585 | 18,102 | PASS | NPZにない |
| HEK293T | 18,311 | 17,856 | 18,102 | PASS | NPZにない |

ここでのQC PASSはregistryにその文字列が存在することの確認であり、今回のindependent reliability PASS、license PASS、leakage PASSではない。NPZの大型本体hashも今回再計算していない。ファイルサイズ一致をhash一致とは扱わない。

## SOURCE_DERIVED facts — 保存資料・sourceから得た事実

- `USER_HANDOFF.txt` §12–14と `AGENTS.md` はentire context/cell-line holdout、target-block holdout、guide leakage 0、held-out perturbation cellsの訓練混入0、held-out controlsはcontext表現のみ、outer response truthによるmodel選択禁止を要求する。unknown license/provenance/leakage/resource/Safe-integrityは依存するfit/evaluationを止める。
- 保存Safe identityのexecution SHAは `2745444872fc8f68910bd55a35364b4f925f84bf` でhandoff期待値と一致する。Coordinatorは今回Safe full artifact hash照合PASSを報告した。A4自身は全量再検証しておらず、独立再検証完了とは主張しない。
- A3 registryのlicense記載は、ReplogleがCC BY 4.0、OrionがCC-BY-NC-SA-4.0かつ既存human-approved、H1とNadigのJurkat/HepG2がUNVERIFIED。法的利用条件を今回独立に確定したものではない。H1/Jurkat/HepG2をQC PASSだけで自動採用することは現行STOP規則に反する。
- 継承A3 `DATA_REPORT.md` §5.5はK562_essential/RPE1/Jurkat/HepG2がReplogle dual-sgRNA設計を共有すると記載する。単なるcell-line別holdoutではguide独立性を証明できない。
- 同reportはK562_gwpsのcell count/UMI depthをbulk再構成に由来するESTIMATEと明記する。`total_umi` memberが存在することだけでexact pseudocount parityを証明できない。
- A3の `detected` はexpression強度ではなく各rowのsource var panelのANDである。H1にはpartition間panel不一致がある。heldoutへ渡す `detected` をcontrol-only/structural metadataと呼ぶには、その由来を明記してresponse-driven feature selectionでないことを固定する必要がある。
- A3はF1 truthをK562_essential、K562_gwpsをsource/input contextとして登録している。継承A4のGWPS優先順位とregistry roleを黙って上書きしない。F1の選択理由・exact source IDは指標を見る前に明示する。
- 継承A4のsynthetic 34 tests、継承A2のsynthetic 20 testsというPASS記録は過去資料に存在する。今回testを再実行していない。現物schema互換性・missing-guide UNKNOWN・nested selection適合性を検証した記録ではない。

## INFERENCES — 監査からの推論

1. 現在のA4コードに実データをそのまま渡すと、registry schemaで失敗するか、schemaを場当たり的に直した後にprovenance不明sourceを採用し、欠けたguide監査を0と誤認する経路が残る。**有効なsealed PASSを出せる状態ではない。**
2. Outer valだけを用いてtest targetを見ない場合でも、未知contextのresponse truthを調整に使っている。同じcontextのtest targetが未見でも、D/E/Fがcontrols-onlyであるという一般化条件を満たすouter context holdoutとは言えない。
3. 全outer foldのinner結果をpoolして単一hyperparameter/alphaを選び、その同じouter foldに対してgateを出す方法も危険である。あるouter holdout contextが別outer foldではinner訓練・検証contextになるため、そのcontextのresponseが自分自身の選択へ回り込む。
4. 同一file hashなし、sampled response相関が0.95以下、NPZにcell IDsなし、という組合せではcell leakage 0を証明できない。少数rowのcontent-duplicate検査は補助検査であり、原cell集合とprovenanceの独立性を置き換えない。
5. 現在の8 contextの `lfc` + `dcpm` を全展開するだけで8,301,301,360 bytes、約7.73 GiB。継承A4はcompressed fallbackで両memberをloadし、`load_contexts()` は全contextを保持するため6 GiB capを超える。model/SVD/float64コピー等の余地はさらに必要。
6. 継承A2の `lfc` は `log2((CPM_t+1)/(CPM_ntc+1))`、A4 `Prediction.lfc` はproduction Dのlog2 ratioを想定する。key名・shapeが同じでも意味が違う。無変換で `ctrl * 2**D` とするadapterは低発現geneで不公平な比較を生む。

## HYPOTHESES — 未検証の研究仮説

- Nested選択を備えた最小ridgeは、共有方向の丸写しやpure amplitude shrinkを避けながらMSE proxyを改善する可能性がある。ただし+0.15/+0.20の方向gateを3以上のcontextで超える実データ根拠はない。
- Measured mask・source-depth・fixed downstream normの適用を統一すると、own-amplitudeによる見かけの改善の一部が消える可能性がある。
- 原guide/cell provenanceを読むことで厳密なno-guide/no-cell-leakage条件を満たすsubsetが見つかる可能性はあるが、共有設計を持つpooled target PBだけからguide別の独立splitを復元することはできない。

## UNKNOWNS — PASSへ置き換えてはいけない項目

- 全sourceのguide identity/sequence、library namespace、guide pairとtargetの対応、cell ID namespace、raw file/partition/run由来、原cell集合の重複。
- 共有sgRNA設計について、実際に同一guideがouter heldout truthと訓練側に存在するか。現行gateの厳密なguide同一性で重複するならvetoになる。cellが別であることだけでguide gateを自動免除しない。
- H1/Nadigのchallenge-compatible licenseと完全provenance。Unknown sourceを入れた実行には進まない。
- 現在のPB file SHA-256のA4による全量照合、control-only extrasのraw由来証明。Safe full artifact hashはCoordinatorの別監査でPASSと報告されている。
- 適格source限定後のinner split成立性、各outer foldの最終eval target数、最小sample要件、retrieval panel maskの非空性。ここではmembershipをfreezeしていない。
- STATE/linearの真のfold指標、paired uncertainty、official MSE/PDS/REACH/FID、D/E/Fへの効果。数値を補ってはいけない。

## Proposed method — 指標露出前に必要な最小実装

### 1. Provenanceとeligibilityを先に閉じる

新しいimplementation directoryに明示的なregistry adapterを作り、`qc.status` と `output.npz` / `sha256` を型検証する。status substringだけで通す仕組みをやめ、QC、license、provenance、guide/cell evidence、train/eval roleをそれぞれ `PASS / FAIL / UNKNOWN / NA` と理由・証拠hash付きで保持する。`--assume-roles both` 等でunknownを通してはいけない。source-specific監査の不足をA4が推測で埋めない。

Guide/cell監査は原metadataのcell-line・dataset・run・partition・barcode namespaceとguide sequence/pairを記録する。entire-context exclusionはcell-line groupの別名を明示して全sourceに適用し、cell集合のoverlap 0を確認する。guide同一性のruleと必要なdisjointnessをpre-registerし、共有guideが判明したらpooled PBのままPASSにせず、独立source/guide subsetを再設計する。欠落はUNKNOWN、衝突はFAIL。いずれも実データfit/evaluationを開始しない。

### 2. Outer/innerの役割を分離する

Outer F1–F4はK562/HCT116/HEK293T/RPE1のcell-line group holdoutを固定する。F1ではK562_essential/GWPSの両方を入力から除く。RPE1の適格性が成立すれば4-fold、不適格・未利用なら理由付き3-foldを指標露出前に決める。4th foldやsampleを後から作らない。

Target canonical IDとalias対応、control label除外を固定してからstable hashを適用する。継承ruleを使うなら `SHA256(strip(symbol UTF-8))`、先頭64 bit、test `<.20`、val `[.20,.40)`、train `>=.40` を固定し、全contextで同じmembershipにする。source file、target/context membership、gene mask、excluded targetsと理由、seed（hash ruleにはsaltなし）、code/protocol/grid hash、split hash、leakage auditをmanifest JSON/TSVへ記録する。動的な「成績が悪いtargetを除く」変更は禁止。

各outer fold fの訓練context集合だけから、inner leave-one-cell-line-group-outを作る。Inner heldout groupのresponseはinner fitから完全除外し、inner training-target labelsだけでbasis/mean/feature統計/ridgeをfitする。inner validationはglobal val-target blockのみで行い、outer heldout groupのresponseと全test-target labelsはhyperparameter/alpha選択へ一切届かない。query targetの**他sourceにあるresponseを入力featureとして読む**ことと、それをfit labelに使うことを別々に記録する。

外側を無偏に評価する最低条件は、fごとのhyperparameter/alphaをfのinner結果だけで選ぶこと。これは新contextのtruthでper-context調整する手順ではなく、訓練集合から選ぶalgorithmのnested検証である。別outer foldのinner結果を混ぜてfの選択を変えない。選択rule/tie rule/gridは前もって固定し、outer prediction hashとmodel fingerprintを保存した後、一回の外側評価へ進む。

最終deployment用に一つのrecipe/alphaが必要なら、その解決ruleも先に決める。選択algorithmをnestedで評価し、後段の全approved-source訓練では同じsource-only選択algorithmを使う、または一つのconfig/alphaをresponse truthによる選択なしで最初から固定する。**同じouter結果で単一recipeを最適化し、そのouter結果を未見評価として再利用する経路は認めない。** 今回production plan・production fitは作成しない。

### 3. Data accessとA2→A4 adapterを実際に接続する

- fit processはouter heldout response pathを開けない構造にし、control-only summaryと承認済みsource row readerだけを受け取る。label pairの自己申告だけでなく、実アクセスlog、file/member/row provenance、basis・centering・statisticsのlabel membershipを記録する。
- 継承A2のmask parserはA4の `{indices,n,sha256,rule}` をそのまま受け取れない。新adapterはindicesとbool maskを正規化して同一hashを検証し、A2が返す全test rowsをfoldの固定eval target順へ明示的に整列する。source coverageを理由にcandidateだけsampleを落とさない。
- Predictionに実測 `pred_mask`、source per-row mask、source coverage、label pairs、inner selection evidence、input/code/model/prediction hash、control-member access logを追加する。A4のmask assertionに実prediction maskを渡す。
- `lfc` / `dcpm` / production Dの境界を固定する。A2 contractの候補CPMは `max(ctrl + dcpm_pred, 0)`、または `(ctrl+1)*2**lfc_pred - 1` から復元する。production Dへ渡すならSafeと同じepsilon/clip/normalizationの定義で変換する。モデルごとに都合のよい評価spaceを選ばない。
- 圧縮NPZはA2のrow streaming方式等で必要row/columnだけ読み、heldout truth readerはevaluatorにのみ置く。両full matrixのfallback loadは禁止。フルPBのコピー・上書き・rebuildを必要としない方法を選ぶ。

### 4. Safe analogを正式Safeと区別して固定する

現在の `safe_analog_v0` は、source pseudocount、donor SVD-4、3:1:1 vote、PB agreement shrink .5、shrink .6、clip ±3、anti-share .75、CPM参照norm×1.15をsource上で再現するproxyである。research側production sourceのconstantsと照合した。過去のrandom parity記録はcomponent parityであり、whole production Safe parityではない。

| Fidelity項目 | 現状 | 指標前に固定すべき扱い |
|---|---|---|
| K562 source / Orion row QC | A3再構成とproduction loaderは同一保証なし | exact loader/filter/source IDを記録。Safe GWPSとF1 essentialを混同しない |
| pseudocount depth | 全NPZにtotal_umiあり、GWPSはestimate | member有無ではなくdepth定義を記録。exact parity/estimateを分ける |
| SVD/mean/anti-shareの対象集合 | fold eval targets。productionは300 panel | 同じ固定query集合を全predictorへ渡す。真値を使って集合を変更しない |
| ctrl covariance k=20 | ctrl_basis欠落でskip | controls-only由来のbasisを供給できる場合のみ閉じる。truthから作らない |
| z-ramp / NTC bound / promoter / 2–50kb cap | skip | 影響を明記しversionを前もって固定。候補だけ有効にしない |
| stochastic emitter / collapse / m / self-KD | analytic PB代理 | official MSE/PDS/REACH/FIDと同値とは主張しない |
| PB final norm | proxyのCPM-side norm参照 | Stage 1はPB方向のみ。own amplitudeと参照norm modeを分ける |

欠落fidelityを補う場合はcandidate評価前に別versionとして固定する。candidate結果を見てSafe analogのfidelity/versionを変更しない。gate PASSの名称は「fixed Safe analogに対するPB proxy gate PASS」であり、production Safeを置換できる証拠ではない。

## Metrics / fixed gates

Safe・linear・STATEは同じfold、同じtarget順、同じgene axis、同じmeasured mask、同じtruth space、同じamplitude/downstream処理で比較する。feature universeはcontrol/structural assay metadataから指標前に固定する。欠測geneを「測定済み0」と扱わない。

| Metric | 固定する定義・監査 |
|---|---|
| mean-centered cosine | geneごとにeval target平均をprediction/truth別々に引く。per-target cosineのmedian。shared meanだけの予測に方向改善を与えない。ゼロnormのpolicyを記録 |
| energy-weighted cosine | 継承のFrobenius dot/normと、truth-energyで重み付けしたrow cosineを混同しない。主定義・centered/rawを事前明記し、補助定義には別keyを付ける |
| strong-response quartile | 全eval setでcenteringし、固定mask上のtrue raw response norm上位ceil(N/4)に限定。tiesは固定row順。真値による順位はevaluatorだけで計算し選択へ返さない |
| top-100 sign | centered truthの絶対値上位100 measured/nonzero genes、固定tie rule、prediction zeroは不一致。gene不足・全zeroは件数とNAを記録しnanmedianで黙って隠さない |
| same-target retrieval | centered cosine distanceの全query×truth行列。own target rank、denominator N−1、midrank ties、panel-wide target-gene exclusion。候補間でquery数を変えない |
| PDS-like retrieval | uncentered effect対real-controlのcosine/midrank。PB代理でありcell-evalの正式PDSではない。行列をblock計算してメモリを制限 |
| MSE proxy | 同一truth CP50K/log1p space・同一mask・ratio of sums。PB参照normを固定したprimary値とown-amplitude診断を分離。式とamplitude ruleを指標前にhash固定 |
| target norm correlation | mask上のpredicted/true raw row normのPearsonとSpearman、n/zero/constant/NA理由を記録。参照norm前後を区別 |
| target cell-count confounding | heldout/sourceのlog1p(n_cells)とtrue norm・pred norm・per-target error・cosineのSpearman、fixed cell-count strataのpaired差を報告。source数も併記。新しいgate数値を結果後に追加しない |
| NaN/Inf / coverage | raw D、converted response、truth、metricに対するcount。actual pred/source mask、共同maskのgene数/割合、sample/source coverage、各metricのvalid denominatorを記録 |

継承MSEはouter truthから `s*=max(0,<P,T>/<P,P>)` を計算するscale-optimal proxyであり、unit-scale proxyも持つ。これを採用するなら**事前定義されたscale不変の診断統計**として扱い、得られたsをmodel/alpha/deployment mへ戻してはいけない。固定norm下のunit-scale/frozen-inner-scale MSEと併記し、global shrinkだけをStage 1方向改善と呼ばない。primary gateにどのMSE定義を使うかを指標前に決め、20%閾値自体を変更しない。現在の資料だけでは公式MSE 20%減を意味しない。

Own-gene除外をcentering後だけに適用すると、自己KDのcolumn平均が他targetのcentered scoreへ回り込む可能性がある。少なくともself-gene-spike canaryとpanel-wide exclusion sensitivityを事前検証し、centering/maskの順序を固定する。結果を見て有利な順序へ切り替えない。

| Hard gate versus fixed Safe analog | 閾値 |
|---|---:|
| centered cosine delta | >= +0.15 |
| strong-response quartile cosine delta | >= +0.20 |
| top-100 sign agreement delta | >= +0.05 |
| PB MSE proxy relative reduction | >= 20% |
| same-target retrieval delta | >= 0 |
| PDS-like retrieval delta | >= −0.01 |
| raw/converted NaN・Inf | 0 |
| leakage | 0かつ必要auditが全てVERIFIED PASS |

改善は4-foldなら3/4、3-foldなら3/3。3未満は無効。現行user要件を弱めないため、運用上は**同じ3つ以上のfoldで六つの統計gateを同時に満たす**ことを指標前に固定する。継承の「各gateが別々の3-foldでPASS」は、joint 3-foldの証明にならない。NaN/Inf、axis/mask、license/provenance、leakageはSafeと全candidateの**全fold**で満たす。UNKNOWN/NAの監査はleakage 0へ加算して通さず、判定をHOLD/INVALIDとして停止する。

STATE選択は全hard gateに加え、linearに対しmedian MSE proxy >=10%改善、centered cosine >=+.05、resource適合、Red Team critical 0。どちらもFAILならPB sprint停止。threshold・fold数・選択ruleを結果後に緩和しない。

## Leakage risks / hard vetoes

次のいずれかが残れば依存する実データfit/evaluationを実行しない。監査文書と合成データによる修正検証だけを継続できる。

1. guide/cell provenance、license、originがUNKNOWN、または禁止source/hidden truthを含む。
2. heldout cell-line groupの別名source、同じ原cell、同じfile/content duplicateが訓練側に存在する。source target responseをfeatureとして許すことを理由にheldout responseを許さない。
3. outer responseによるhyperparameter・alpha・feature・mask・target除外・seed・mの選択。全outer内のinner結果をpoolした自分自身への回り込みも含む。
4. predictorのlabel/access provenanceを示せず自己申告だけでゼロリークにする、ctrl-only extrasのnameだけを信じてperturbed-derived情報を通す。
5. schema不一致、実prediction mask未監査、candidate/Safeでfold・target・mask・response spaceが異なる、未固定proxy fidelity。
6. 現物hash不一致、Safe read-only違反、production source/weights/adapter/emitter/seed変更が必要になる。
7. 圧縮NPZ全展開等によりmemory capを超える、full build/render/prep/full trainingや大規模downloadが必要になる。
8. 結果後に閾値、fold数、source set、primary MSE定義を変更しないとPASSできない。

## Resource estimate / 実施記録

今回のmetadata監査はwall 0.098秒、process peak RSS 43,380 KiB。ヘッダとlight arraysのみで、補助JSONは20,540 bytes。数値はそのaudit processの計測であり全agent作業時間ではない。

新規fit 0、benchmark 0、freeze 0、training 0、download 0、D build 0、render 0、prep 0、submit/upload 0、Safe write 0、Git mutation 0。Safeの既存PBをread-only参照した。

今後の修正ハーネスはCPUのみ、MemoryMax=6 GiB / MemorySwapMax=2 GiB、foldを逐次、必要source/queryだけrow streaming、truthをmetric batch単位、retrievalをblock計算する。row数R・mask gene数Gに対しfloat32 response1枚は `4RG` bytes、truth/predのfloat64 copyは各 `8NG`、full retrievalは `8N²` bytesなので、実行前にmanifest metadataから予算を計算する。全8 context両responseの7.73 GiB loadはveto。nested探索のwall timeはgrid・inner fold数依存で未計測。最初は事前固定した最小ridge/gridのみとし、166-config full gridを軽量と自動認定しない。

## Expected impacts / D・E・F transfer rationale

- **MSE:** pipelineを揃えたPB proxyの方向改善には可能性があるが、改善率はUNKNOWN。参照norm、CPM basis、source欠測、emitterの条件に依存する。+20% gateを通ったとしてもofficial MSEの同率改善を保証しない。
- **PDS:** nested selectionとsame-mask retrievalはguardの信用を高める。改善方向・量はUNKNOWN。Safeの強いPDSを落とさないことを優先する。
- **REACH/FID:** analytic PB指標からdistribution/calling-rate改善を直接推定できない。ここではUNKNOWN。PB方向候補がgateを通った後の別承認されたintegration stageで検証する。
- **D/E/F:** entire-context holdoutとcontrols-only新context表現は転移状況に近い。target-block holdoutはquery targetのsource responseをfeatureとして利用するVCC設定を模す。ただし実screen間のassay shift、essential target偏り、guide共有、測定gene subset、known-sourceとfinalの分布差が残る。F1/F4 essentialのみの結果をfinal panel全体へ外挿しない。

## Falsification tests — 実データ指標を開く前の必要条件

1. 実物registry schemaのsmall fixtureを使い、QC PASS + license UNKNOWN、missing `guide_ids` / cell provenanceを必ずHOLDにする。guide overlap、same-cell-line alias、duplicate raw file/cell collectionをinjectしFAILする。
2. Outer heldout responseをNaN・巨大canary・permutationへ置換しても、そのouter foldのconfig/alpha/basis/model fingerprint/predictionが完全不変。Inner選択に別outer foldのresponseが入る実装も検出する。
3. Global test-target labelsを全contextで変更してもfit/selection fingerprintは不変。同じtest targetのsource query featureだけを変更すれば、そのquery predictionは変わり得ることを確認し、禁止labelと許可featureを区別する。
4. Heldout perturbation arrays、derived summaryをcontrol-only extrasへ混入させるとaccess auditで拒否。control metadataのみを変えた場合の許可変化も記録する。
5. Shared-mean-only predictorはcentered改善0。Own/self/panel target-gene spike、pure scalar shrink、all-zero truth、zero norm、欠測、sign ties、rank ties、NaN/Infに対して手計算と一致する。
6. Exact production component parityをapproved Safe SHAのread-only sourceで再確認する。A2のlfc/dcpm/production D変換のround tripとheldout ctrl normalizationを低発現geneでも確認する。whole Safe parityとは区別する。
7. CandidateとSafeのactual mask/row orderを意図的に変えたら停止。Safe側integrity failureもgate不可。各statistical gateが異なる3-foldで通るがjointが2-foldだけのfixtureはPASS不可。
8. 圧縮NPZのstreaming readerと少量synthetic full loadが一致し、RAM cap内で実物サイズのheader予算に適合する。実物metric truthをsynthetic resource testへ流用しない。
9. Split/inputs/code/grid/model/predictionをfreeze後に改変するとhash検査で停止。全出力のnonfiniteとmeasured coverageを監査し、有効sample不足をNA理由付きで出す。

## Verdict / confidence / change conditions

STOP CONDITION:

- stage: real-data fit / nested selection / sealed evaluationの前提監査。
- expected: training-only nested選択、guide/cell/provenance/licenseの全必要監査PASS、actual mask照合、6 GiB以内。
- observed: outer valによる選択、missing guide/cell証拠、UNVERIFIED licenseを持つregistry entry、schema/mask不整合、約7.73 GiBの全response load経路。
- affected files: immutable `inherited/A4_sealed/`、`inherited/A2_linear/linear_tensor_pb.py`、`inherited/A3_data/source_registry.yaml` とそのread-only NPZ inputs。
- relevant hashes: Evidence Pack `41b51553a9573465ef4068da9a51317566f637f08abe0e3c69ea16b6e01d008b`、その他small-file hashは補助audit JSON。
- logs: `agents/A4_evidence/metadata_audit.json` と本reportのsource照合記録。
- what was not run: freeze、fit、benchmark、full training、download、D build、render、prep、submission。
- repository status: A4はGit mutation、Safe write、継承artifact変更0。全体Git statusはCoordinator監査の管轄。
- recommended next action: 新しいimplementation directoryでschema/nested/access/mask/resourceを修正し合成canaryを検証。実source provenance不足を閉じるまでreal-data実行はHOLD。

**HOLD_NEEDS_DATA。** 継承codeをそのまま使うreal-data sealed評価は不適格。主要理由はmissing guide/cell証拠、unknown license sourceの自動採用可能性、outer val truthを使う選択、actual mask監査不足、representation/schema不整合、compressed full-loadによるresource違反である。これはモデルの実力に対するREJECTではない。

信頼度は高い（sourceと現物headerで確認したimplementation不整合）、実データ効果予測は低い（候補指標を見ていない）。Audit-only初回reportとしての独立性を保った。

判定を **GO_LIGHTWEIGHT** に変えるには、適格source限定と完全なguide/cell provenanceを証拠hash付きで閉じ、outer truthがselectionへ届かないnested手順を固定し、representation/mask/schema/fidelityを統一し、上記合成canaryとbounded-resource検証を通す必要がある。license/provenanceが未解決なら、合成データのimplementation/testは可能でもreal-data benchmarkはHOLDのまま。欠けたauditを0へ置き換えること、成績を見てgateを緩めることは変更条件にならない。

Coordinatorが新implementation directoryを割り当て、依存preconditionと許可範囲を満たした段階で、A4実装担当へ移行できる。初回のこの担当ではレポートと小さなaudit JSONだけを書き、継承artifact・Safe・split・modelは変更していない。
