STATE Engineer 初回独立分析 — A1 / 2026-10-18 JST

**結論と verdict: HOLD_NEEDS_DATA。** 既存 CPU synthetic smoke は、固定した環境における機構確認の証拠として再利用できる。再学習して同じ smoke を繰り返す必要はない。しかし、現在の checkpoint は合成遺伝子 SG0000…SG0399 専用であり、実データ STATE benchmark の候補モデルにはならない。実データ学習に必要な細胞単位の入力、遺伝子・摂動特徴の対応、source/guide provenance、利用条件との適合、および sealed train/inner-val の証明が不足している。品質 PASS は認定しない。資料の監査・出力契約の設計は GO_LIGHTWEIGHT 相当だが、STATE に依存する実データ fitting/evaluation は HOLD とする。full training は現行承認範囲で禁止であり、この判定はその禁止を緩和しない。

Evidence Pack MANIFEST SHA-256: `41b51553a9573465ef4068da9a51317566f637f08abe0e3c69ea16b6e01d008b`。実ファイルを SHA-256 で照合し、MANIFEST の 42 件について size/hash 不一致 0 を確認した。これはコピーされた証拠パックの整合性であり、巨大な Safe 元データ全体を今回再ハッシュしたという意味ではない。authoritative fullspec は `evidence_pack/USER_HANDOFF.txt`（SHA-256 `aafabd275e5ada18450fbe73a00c21695e2a7aabd91d5a5dce3ee6a371a9485d`）。AGENTS.md を最初に読み、他の新しい agent report、Round 2 の新しい benchmark 結果は読んでいない。先行 A1 の結論ではなく、raw JSON、resolved config、生成・検証 script、installed source、公式資料を根拠にした。

**VERIFIED facts — 今回の read-only 照合。**

- Safe frozen pack は `production-valcheck-v1`、code SHA `2745444872fc8f68910bd55a35364b4f925f84bf`、Overall `0.14943430570404284`、raw MSE `0.919139672388138`、PDS `0.8182422891118544`、REACH `0.13667428900154888`、FID `0.5048579622032493` を記録する。classification は `self_best / production_sanity_pass / not strong_pass`。これらは保存された baseline 値であり、今回のモデル改善結果ではない。Safe source、CPM D、emitter、collapse、B/claim、neighbor、seed、adapter、cache を変更していない。
- `/home/user/vcc_state_sandbox/.venv` の package metadata は arc-state `0.11.1`、Python 3.11 系、torch `2.14.1+cpu`、lightning `2.6.6`、cell-load `0.10.4`、cell-eval `0.8.2`、transformers `5.20.1`、anndata `0.12.19`、numpy `2.4.6`。STATE source 108 ファイルの hash は installed `RECORD` と全件一致した。RECORD は package 内部の整合性を示し、GitHub commit との暗号学的な対応証明にはならない。
- inherited の `verify.json`、`cmp_AB.json`、`cmp_AC.json`、runA resolved config、requirements lock 2 件、`make_synth.py`、`train_smoke.sh` の計 8 件は sandbox の対応原本と byte hash が一致した。synthetic raw h5ad は 5,173,978 bytes、SHA-256 `e972c3ab4f9bdba5463bb77d18ad48143e984f1b2fb14951c21e1ac17f312b40` で、先行記録と一致する。
- 生成 script は乱数 seed `20261017`、3 contexts、400 synthetic genes、15 perturbations、各 context 150 controls と各 perturbation 40 cells を作る。実データを読み込む処理はない。train script は batch 4、hidden 64、cell-set length 16、2 transformer layers、4 heads、workers 0、CPU threads 4、train seed 42、300 steps を指定する。resolved config は `embed_key=null`、`output_space=all`、`pert_rep=onehot`、pretrained `checkpoint=null / init_from=null` を記録する。
- installed `cell_load/data_modules/perturbation_dataloader.py:438` は val subset が空の場合に test subset を val dataloader に流す。installed STATE checkpoint callback は `val_loss` で best checkpoint を選ぶ。実データで inner-val が空なら、outer response truth が checkpoint 選択に入りうる。設定名が zeroshot であるだけでは sealed を保証しない。
- installed `_cli/_tx/_predict.py` は AnnData の作成時に `var` を渡さず、値を `[0,14]` に clip する。`_infer.py:440` は `load_from_checkpoint` に `weights_only=False` を明示しない。`_train.py` は既存 `final.ckpt` を上書き保存しない。これらは先行 smoke の gene-name 欠落、自己生成 checkpoint の読込回避策、resume 後の stale final に対応する source evidence である。

**SOURCE_DERIVED facts — 記録・公式資料からの事実。**

公式候補は [ArcInstitute/state](https://github.com/ArcInstitute/state) のみ。前回取得した GitHub metadata は main を `9bbfe78a434a55205e4de834e1ea99f85f7a3add`（2026-07-24、pyproject `0.11.3`）、release/tag `v0.11.1` を `cc22e694f9d16b2a817fc91d115d58650b69c745`（2026-06-29）に対応させる。今回開いた公式 [commit history](https://github.com/ArcInstitute/state/commits/main/) と [release](https://github.com/ArcInstitute/state/releases/tag/v0.11.1) も同じ SHA を表示したが、web cache の crawl は約 1 か月前／約 1 週間前である。shell からの live API は DNS 制限、web の GitHub API は取得不能だった。したがって「2026-10-18 の live latest SHA」は UNKNOWN と明記する。既存 smoke の package version と前回 pinned main を混同せず、main へ自動更新しない。

前回 PyPI JSON の `arc_state-0.11.1-py3-none-any.whl` は 224,563 bytes、SHA-256 `087a8c12ac4931dd5cb5275cf0eaef8b6d660cf2b422ec769a86859fcd463bf2` で、requirements CPU hash lock に含まれる。公式 README も `arc-state` を配布 package として案内する。一方、前回 PyPI provenance endpoint はこの wheel の provenance がないと返した。release と version の対応、および hash lock はあるが、取得 wheel と repository tag が bitwise に同一 source から作られたとの attestation はない。「公式 GitHub commit で実行した smoke」とは表現しない。

コードは [pinned LICENSE](https://raw.githubusercontent.com/ArcInstitute/state/cc22e694f9d16b2a817fc91d115d58650b69c745/LICENSE) の CC BY-NC-SA 4.0。公開 pretrained model/weights には別の [State Model Non-Commercial License](https://raw.githubusercontent.com/ArcInstitute/state/main/MODEL_LICENSE.md) と [Acceptable Use Policy](https://raw.githubusercontent.com/ArcInstitute/state/main/MODEL_ACCEPTABLE_USE_POLICY.md) がある。model license の entity/purpose 条件は commercial entity による・そのための sponsored research を含めて制限する。AUP は Output の for-profit 条項に例外を設け、生成 Output の利用目的を広く認める一方、model の利用主体・目的の制限と再配布時の論文 citation を残す。Output の例外から model execution の許可を逆算しない。random-init の自己学習 weights と各 Output にどの条項が適用されるかも、公開 pretrained model と一括して決めつけない。利用主体・雇用/スポンサー関係・challenge 利用目的を現在の証拠は特定しないため、実データ利用への適合は UNKNOWN。既知の不適合を観測したわけではなく、現時点で REJECT とはしない。

公式 [README](https://github.com/ArcInstitute/state#readme) は ST の `preprocess_train / train / predict / infer`、TOML の datasets/training/zeroshot/fewshot、および [VCC Colab](https://colab.research.google.com/drive/1QKOtYP7bMpdgDJEipDxaJqOchv7oQ-_l) を案内する。前回保存された notebook の source は ESM2 perturbation features、40,000 steps、cell-line/target labels の利用を示し、metadata は T4/GPU を記録する。今回 Colab は login page のみで notebook の最新内容を取得できなかった。この tutorial は技術的な VCC 例の存在を示すが、2026 panel 専用例でも、当チームへの利用許諾でも、必要 VRAM の保証でもない。notebook の sudo/prep/upload/download セルは今回実行禁止。

前回保存された official HF metadata の `arcinstitute/ST-HVG-Replogle` revision は `bb6a9562cbbf1fd152df14cc53b4cc7517c77175`、`SE-600M` は `5a9a80f44f7ce32ce57059933ef0d735d7c10ce5`。今回 HF の一部公開ページは読めたが、pinned raw model-card/AUP の再取得は失敗した。これらは「前回取得 revision」であり、現在の revision、各 checkpoint の full training composition、guide exclusions、2026 held-out overlap は UNKNOWN。weights は取得・利用していない。

**既存 smoke の再利用判定。**

raw verifier は preprocess、train、predict、infer、checkpoint reload の exit success を記録する。runA/runB の同一 seed では 42 weight tensors が bitwise 一致し、同じ checkpoint と同じ seed の infer、および同一 seed の再学習 infer が一致した。異なる seed の weights/output は一致しない。infer は `(750,400)`、SG labels と ctC label を保存し、NaN/Inf 0、gene order は入力と一致した。これは CPU 4 threads/workers 0 に限る。GPU determinism、別の dependency version、実遺伝子の axis/missingness、guide provenance、実データ learnability は検証していない。checkpoint のファイル hash 差と weight tensor 一致は別の事実として扱う。

split raw JSON では ctC perturbed training cells は 0、ctC controls は 150 あり、train/test index overlap 150 は controls である。ctA の val targets は ctA train から除かれるが、別 context ctB には残る。この smoke は context 内 fewshot と unseen-context の機構試験であり、global target-block holdout の証拠にはならない。synthetic guide ID はそもそも存在せず、実 guide leakage 0 の根拠には使えない。loss が減っても先行 signal check は perturbation-specific direction/KD を回復しなかったと記録する。300–500 steps の合成 smoke に quality PASS、sealed gate PASS、実データ benchmark PASS を付けない。

再利用は「この exact smoke が実施され、上記の制約下で機構が動いた」という証拠に限定する。`predict` の匿名 var index は `var_dims` の gene-name order と対応を証明してからしか PB に変換できない。自己生成 checkpoint に対する `TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1` は先行回避策の記録として残すが、未知の外部 checkpoint への一般設定にはしない。resume は checkpoint basename を信用せず、global_step と正確な file path/hash を新しい manifest に固定する。既存 sandbox、configs、checkpoints、cache は変更しない。

**INFERENCES。**

1. この toy checkpoint は synthetic gene axis と one-hot target map しか持たず、real gene symbol への改名や zero padding で実データ STATE の代用にはならない。実データでの予測精度を評価するには、適合した実データ学習済み checkpoint、または正式に許可された bounded fitting が必要である。現状は両方ない。
2. Official ST は細胞の basal expression と perturbation feature を入力し、cell-set 単位で応答を学ぶ。既存 PB response/control summary のみでは細胞分布と cell-set training を復元できない。PB row を細胞として複製しても同じ手法の検証にはならない。公式 `pseudobulk` baseline を動かすことと STATE を動かすことも区別する。
3. one-hot は訓練 context で反応を見た target の cross-context transfer を試せるが、全訓練 context から除いた target の反応は学んでいない。global target-block generalization を求める場合、独立な固定 target features が必要になる。ESM2 等の既存特徴も file/source/license/hash/gene mapping の証明が先であり、新たな weights/feature download を当然の前提にはできない。未知 target を control one-hot に fallback した結果は STATE coverage に数えない。
4. pretrained Replogle ST を K562/RPE1 held-out fold に適用する場合、当該 context の response truth を事前学習で見ていない証明が必要である。checkpoint の公開 provenance が不十分なら、その fold を sealed と呼べない。
5. 400-gene smoke の短さから全遺伝子 model の軽さは推定できない。installed ST の `output_space=all` は `G → floor(G/8) → G` の層を持ち、その weights は概ね `G²/4`。18,533 genes ではこの層だけで約 85.9M parameters になる。hidden 64 に縮めてもこの負荷は残る。

**HYPOTHESES と expected metric impact。**

control-state が応答差を予測でき、訓練 source 間の batch/source shift を適切に分離できれば、STATE の context-conditioned PB direction は Safe の source transfer より MSE proxy を下げうる。現時点の expected MSE impact は方向のみの仮説で、改善率 UNKNOWN。0.175/0.20 の到達確率や公式 MSE 改善率を数値予測しない。Safe との差は候補の同一 fold/mask 比較で検証する。

PDS は target identity/order が保たれれば維持しうるが、弱い応答、norm collapse、shared-response の過剰学習により悪化しうる。expected PDS impact は UNKNOWN。PB-only の mean shift が現行 cell emission と整合すれば REACH/FID にも波及する可能性はあるが、CPM D と emitter を固定するため distribution 改善は保証できない。PB MSE proxy の成功を公式 REACH/FID の成功へ換算しない。expected REACH/FID impact も UNKNOWN。

D/E/F transfer の根拠は、held-out context controls だけから表現を作り、training contexts の perturbation response に基づいて予測するというモデル構造にある。K562/HCT116/HEK293T の 3/3、または suitable RPE1 を含む 4 folds の 3/4 で成立する証拠が必要である。mock D/E/F が A/B/C validation copy と対応した事実は、未知 final biological contexts の transfer 性能を証明しない。H1/Jurkat が手元にあることも final D/E/F への成功の代用にはならない。

**提案 method — 設計のみ、今回未実行。**

第一段階は existing synthetic smoke を mechanics evidence として登録し、既存資料から STATE→PB の出力契約を作る。contract は `context, target, gene axis hash, measured-gene mask, model/checkpoint hash, coverage/fallback, PB delta, uncertainty` を含む。STATE output を raw-count submission として使わず、Safe の dual-moment PB estimator と同じ単位・control 基準への変換を一つに固定する。mean(log1p expression) と log1p(mean expression) を交換しない。今回の smoke preprocess は `scanpy.normalize_total` の target_sum 未指定であり、median library size に依存するので Safe PB 単位との同一性を仮定しない。

実データ fitting 前に、exact input files、source/data license、cell/guide identities、control definitions、axis/masks、既存 target feature の provenance と hash を全て固定する。preprocessing statistics/HVG/gene factors は training-only から決め、held-out perturbed cells の発現・library size を normalization choice や HVG に使用しない。held-out controls は context representation の許可範囲だけで扱う。outer context と stable target blocks を固定し、checkpoint/HP は training contexts 内の inner-val のみで選ぶ。outer response の値、outer metrics、A/B/C leaderboard、final target list を model/feature selection に使わない。Stage 1 の alpha は current fullspec の sealed policy をそのまま適用し、外側 holdout を HP 探索へ混入させない具体的 selection/evaluation 境界を事前 plan に書く。

これらが満たされても今回の A1 には再学習権限を与えていない。後続で実施するなら別の承認済み isolated output/environment で、固定 budget の小規模 STATE と mandatory ridge/reduced-rank baseline を同一 fold/mask に揃える。100–500 steps の実データ smoke は install/schema/axis/resource 確認にとどめ、未収束なら performance evidence を NA に保つ。full training に到達しないと gate 判定ができない場合は HOLD のまま停止する。Safe full D / render / prep / submission へは進めない。

**Leakage risks と falsification tests。**

| リスク／反証 | 事前に要求する試験と fail の意味 |
|---|---|
| inner-val 空による outer test の val 流入 | 実際の loaded subsets と val dataloader を照合。inner-val が空、outer pert response を val/early-stop に使う場合は即 veto。 |
| global target-block を context 内 fewshot と誤認 | target/guide/screen の membership を全 context で監査。目的が unseen-target なら当該 target/guide response を全訓練 context から除く。目的が shared-target context transfer なら別の結果として登録する。 |
| control/perturbation template への truth 混入 | control-only template と固定 target labels で推論。held-out perturbed expression を shuffle/zero 化しても予測が不変であることを確認。 |
| pretrained response leakage | checkpoint の学習 dataset/context/target manifest を要求。未知なら fold を sealed と認定しない。 |
| wrong gene axis / missing genes を 0 と誤認 | gene permutation と named reindex の round-trip、duplicate/alias/Ensembl version、measured mask を照合。未測定を biological zero に変換しない。 |
| control fallback を successful target prediction に数える | one-hot/feature coverage を全 target に記録し、未知 target fallback を検知。fallback は Safe の固定 policy のみ、model coverage とは別にする。 |
| PB units / clipping の見かけ上の成功 | normalized/log/CPM estimator を固定し、control delta 0、同一 axis/scale の reference、clip 前後差を監査。outer data で変換係数を fit しない。 |
| generic mean / norm shrinkage だけの改善 | centered cosine、strong-response quartile、top-100 sign、same-target/PDS-like retrieval、norm correlation、cell-count confounding を MSE と並行評価。 |
| version/seed/checkpoint の混同 | exact package lock と checkpoint path/hash/global_step を固定。CPU smoke の再現性を GPU 保証にしない。 |

gate は current fullspec のまま、Safe 比 centered cosine `+0.15`、strong-response quartile `+0.20`、top-100 sign `+0.05`、PB MSE proxy `20%` reduction、same-target retrieval 非悪化、PDS-like retrieval 下落 `0.01` 以内、NaN/Inf `0`、leakage `0`。3-fold は 3/3、4-fold は 3/4 が必要。STATE 選択にはさらに linear 比 median MSE proxy `10%` 改善、centered cosine `+0.05`、期限内 resource、Red Team critical issue `0` が必要。今回は全て未測定であり NA。先行 smoke で満たしたと扱わない。

**Resource estimate。**

先行 hardware preflight は CUDA GPU 0、Intel integrated GPU、RAM 約 26 GiB と記録する。今回 installed torch は CPU build と確認できたが、host GPU の追加・cloud/HPC allocation の現在値は再確認していない。full local STATE training を開始しない。公式 tutorial の T4 metadata から当チームの VRAM requirement や completion time を断定しない。

| 作業 | 証拠または推計 | 判定 |
|---|---|---|
| 今回の監査 | 小さな source/config/JSON と 5.17 MB synthetic raw の hash 照合。学習 0、install 0、weight/dataset download 0。 | 実施済み read-only |
| 先行 tiny CPU smoke | runA 300 steps: wall 30.09 s、peak RSS 737,192 KiB（約 0.703 GiB）、CPU 144%、exit 0。infer/predict は約 6–8 s。 | 同じ小型機構の証拠として再利用 |
| 先行 full-axis throughput probe | 18,533 genes、batch 16、state_sm、30 steps 315.02 s / 5.379 GiB、別 20 steps 561.85 s / 5.686 GiB。optimizer 付き checkpoint 記録は約 1.80 GB。 | CPU 全規模へ toy 時間を外挿不可 |
| 40,000 steps の粗い CPU projection | wall/step 外挿は 1 run 約 117–312 h。progress rate のみなら約 32–159 h。load/startup/checkpoint の影響が大きく、実データ・複数 folds の保証ではない。 | full training 禁止に加え、実用性不足 |
| GPU/cloud | 実機、allocation、data-transfer、VRAM、epoch 数、deadline 未確定。 | 計画のみ、時間/費用 UNKNOWN |

上記 probe は inherited JSON が「NOT training」と呼ぶが、raw command は `state tx train ... max_steps=30/20` である。正確には先行の短い synthetic training/throughput probe であり、full training や quality benchmark ではない。今回それを再実行していない。systemd `MemoryMax=6G / MemorySwapMax=2G` は先行 smoke_report の申告で、今回その過去 cgroup enforcement 自体は再証明していない。5.686 GiB RSS は 6G cap 近傍なので、real data loader/HVG/output が増えた際の余裕を推定しない。先行 footprint の venv 約 2.2 GiB、sandbox 約 2.6 GiB、smoke runs 約 176 MB は過去測定値である。

**UNKNOWNS と hard vetoes。**

未確定なのは live latest repo/HF revision、PyPI wheel と tag の attestation、当チームの code/model 利用条件適合、random-init weights/outputs の条件整理、実データ source/data license と guide provenance、細胞単位 STATE input の利用可能性、遺伝子・target-feature mapping、pretrained fold contamination、real resource/quality、final D/E/F transfer である。これらを inherited report の推測や公式 tutorial の存在で埋めない。

license/provenance UNKNOWN、guide leakage 未解消、outer truth の val 流入、checkpoint overlap 不明、Safe integrity 不一致、hidden truth/leaderboard tuning、resource cap risk、sudo/system package 要求、無断外部データ、unexpected download >5 GiB、output >10 GiB、smoke >60 min、full training が必要、Safe/adapter/seed/weights 変更が必要、hard gate 緩和が必要になった時点で dependent fitting/evaluation を停止する。CD4/VIP/KOLF を自動復活させない。Candidate 3 CPM-direction は今回実装しない。新しい資料監査は independent に続けられるが、停止を学習再開の黙認にしない。

STOP CONDITION は stage=`real-data STATE fitting/evaluation 前`、expected=`license/provenance、適合した real checkpoint/input、sealed inner-val の証明`、observed=`UNKNOWN/未提供`、affected=`未作成の state_pb_v1 candidate/benchmark`、hashes=`上記 Evidence Pack と provenance JSON`、logs=`既存 smoke raw logs および今回 metadata 取得失敗`、not run=`real-data training/inference/benchmark、full training、D build、render、prep、submission`。Safe と sandbox は read-only のまま。recommended next action は source/guide/license の独立監査と output contract を完成し、linear の許可済み軽量 track を優先することである。

**Confidence と change conditions。** 機構 evidence の再利用可に高い確信、実データ candidate HOLD に高い確信、性能の改善仮説には低い確信。利用条件と細胞/guide provenance が明示され、適合した checkpoint または許可された bounded fitting が用意され、training-only preprocessing と inner-val が監査され、同一 fold/mask の全 gate と mandatory linear 比条件を満たすと verdict を GO_LIGHTWEIGHT に変更できる。既知の license incompatibility、修復できない leakage、coverage/axis mismatch、linear を上回らない sealed evidence が出れば REJECT。full training/cloud は別の明示承認と実 resource 見積りが必要であり、今回の smoke success だけでは開始条件にならない。

今回の新規出力は本 report と `agents/A1_evidence/provenance.json` のみ。新規 training/full training/install/clone/checkpoint-download/dataset-download/D-build/render/prep/submit/upload/Git mutation/Safe change はいずれも 0。
