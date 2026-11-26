# A2 → A3 cross-review — 2026-10-18 JST

**結論: A3の HOLD_NEEDS_DATA に同意。** canonical metadataとguide provenanceの改善は進められるが、licensed sourceを列挙しただけでreal fit/evaluationへ進めない。label-disjointnessとall-input guide-disjointnessを別々に監査する必要がある。

Reviewed report: [data_adapter.md](../agents/data_adapter.md)、SHA-256 `18ceb00e7f260838412b3a37d36bc0749360b54891b9ecc0d39ce8d3771bd86b`。Evidence Pack SHAは `41b51553a9573465ef4068da9a51317566f637f08abe0e3c69ea16b6e01d008b`。

対象はA3 report、同担当の6 small metadata JSON、継承A4 `PROTOCOL.md` §5と現行handoffの該当条件だけ。新たにraw obs/response/X/countsを開いていない。network、fit、test、benchmark、Git、初期報告/コード変更は0。本reviewが直接確認したのは保存JSONの内容・整合・hashであり、A3のraw decoderを独立再実行したという意味ではない。

## AGREED — 同意する判断

- **aliasを跨ぐguide→target矛盾は実在する。** [guide_assignment_audit.json](../agents/A3_evidence/guide_assignment_audit.json)は46 atomic IDsについてEnsembl/symbol差を記録する。ARHGAP11Bの `ENSG00000284906` / `ENSG00000285077`、MACIR / C5orf30等が具体例。symbol文字列だけのstable hashは同じguideを別target blockへ分け得る。canonical targetとatomic-guideのconnected componentでgroupを先に固定するか、未解決componentを全sourceで保守的に除外する案は妥当。注釈差だけで生物学的mis-targetingを断定しない点も適切。
- **共有guideの存在は同じ細胞/response truthの流入とは別。** [metadata_audit.json](../agents/A3_evidence/metadata_audit.json)のK562_essential↔RPE1 2,171 pairs、HCT116↔HEK293T 19,812 pairsは、保存guide IDsの一致を示す。whole-targetを全sourceのfit labelsから除外すればlabelに関するguide overlapを避ける構成は可能。ただし同target source responseをquery INPUTとして残すなら、共有guideのoff-target / reagent効果も入力に残り得る。
- **現行all-input gateのPASSへ読み替えない。** 継承 [A4 PROTOCOL §5](../inherited/A4_sealed/PROTOCOL.md) は「held-out contextのguide IDがinput contextにも存在」をguide leakageとし、target(label) leakageとは別に数える。A3がこの違いを明記した点を支持する。global target-blockだけの対処ではこのgateは通らない。
- **H1は3独立control poolsではない。** [H1_full_guide_metadata.json](../agents/A3_evidence/H1_full_guide_metadata.json)のsummaryは全3partitionに同じ38,176 `(cell,batch,guide)` tuplesを記録し、[raw_obs_provenance.json](../agents/A3_evidence/raw_obs_provenance.json)のNTC-ID hashも一致する。114,528を独立control cell数としてreliabilityへ使うことは支持されない。control reuseだけからheld-out perturbation leakageを断定しない判断は正しい。
- **Orion/GWPSの証明範囲を限定する。** OrionのBatch1 fixture約4.1万cellsは、全約794万cellsのlineage証明にならない。GWPS `gene_transcript` のP1/P2を実pair/sequenceへ推測変換しない。保存guide表のtarget-count一致は有用だが、個々のcell/sample帰属やguide sequence対応の代替ではない。A3 report:45、[raw_obs_provenance.json](../agents/A3_evidence/raw_obs_provenance.json) `Orion_retained_batch_metadata`。
- **Nadig license UNKNOWNを維持。** 論文/公開アクセス/DE-summary licenseをraw H5ADのlicenseに拡張しない。Nadigを外すと主要4-fold内で観測されたannotation conflictは減るが、それはOrionのguide共有やlineage不足を解消しない。

## DISPUTED / UNSUPPORTED — 留保と表現上の修正点

1. **文字列一致・不一致と物理guide identityの証明は異なる。** Replogle/NadigのIDは同じlibrary由来で強い共有証拠だが、JSONには塩基配列を用いたcross-library同一性検査がない。Orion/Replogle/H1間のID交差0を「物理的guide sequence交差0」とは言えない。ID naming namespaceだけでdisjointを認証しない。A3もcanonical dictionaryをUNKNOWNに残しており、結論は整合する。
2. **full cell ledgerは十分条件の一つ。** 現行handoffはno-held-out-perturbation-cells / provenanceを要求するが、保存された全cell ledgerだけを唯一の証明形式と明記してはいない。信頼できるsample namespace、完全なingest source/partition記録、cell/guide membershipのdigestなどが同じ条件を証明できれば、小さなmetadata remediationでよい。ただしBatch1や推定cell countだけを同等と扱うことはcriteriaの実質緩和。現在その代替証拠は示されていないのでHOLDは妥当。
3. **H1 CPM/deltaの変更量はUNKNOWN。** 同一tupleの3回poolingはmetadata上の重複として確実だが、3partitionのcount matrix一致を読んでいない。すべて同じならCPM比で相殺される可能性があるものの、現時点でLFC不変、MSE改善、dedup後のeffective varianceを主張できない。新sidecarでreuseを明示することと、PB/control再計算は別作業。
4. **H1 CC0の一次根拠はA3 source-derivedとして扱う。** A3 report:52の公式Arc URL対応は、初期A2のlicense UNKNOWNを見直す根拠となる。ただし本reviewはnetwork禁止のため公式本文を再取得していない。JSON群にはlicense本文snapshotがないので、A2による独立license VERIFIEDではない。exact release/partition/file scopeへの対応と取得記録をsource ledgerに保存してから使用可判定へ反映する。
5. **原典全file hashが全桁記録される、という表現は限定が必要。** A3 report:49–50は直後にraw >2 GBがsize+mtimeだけと説明する。processed PB / NPZにはhash記録があるが、全原典rawのcryptographic integrityが揃っているわけではない。今回のcurrent full NPZ hashも未再計算である。

## CRITICAL ISSUES — licensed four-foldの実際の成立条件

4 foldはK562 / HCT116 / HEK293T / RPE1の4 cell lines。H1を加えて4番目のfoldの代替にすることや、同じK562を2contextとして数えることは不可。RPE1が適合しないと結果を見る前に確定した場合だけ、ユーザー指定の3-fold / 3-of-3へ事前登録する。

| source / role | 許諾候補の状態 | 実行前に残る条件 |
|---|---|---|
| K562_essential / K562 truth・source | Replogle CC BY4.0、再処理配布の系譜を保持 | current hash、sample namespace、RPE1との共有guide入力の扱い、canonical split |
| RPE1 / 第4 fold | Replogle CC BY4.0 | 上記と同じ。source row/component exclusion後の十分なcoverageをmetadataで固定 |
| HCT116 / HEK293T | Orion licenseと2026-08-23人間承認の記録 | 全対象のsource/cell来歴を説明する証拠、19,812共有pairをall-input gate下で排除したsource availability |
| K562_gwps | Replogle license候補 | 実guide/cell lineage不足。essentialへの置換はmetadata段階で明示した別source planとしてfreeze |
| H1 | A3に公式CC0の根拠あり | shared control semanticsとsource scope。追加sourceであり主要4-fold証明の代替にならない |
| Jurkat / HepG2 | raw license UNKNOWN | 本案から除外。HepG2は現行使用候補リスト外でもある |

**source除外 / sidecar付与は、結果を見る前に既存gateを適用する作業ならcriteria変更ではない。** ただしsource set、mask、guide availability、target cohort、Safe analogとの同一条件を新manifestへ記録し、既存8-context planのPASSとして流用しない。GWPS/H1/Nadigを外すだけではOrionの欠落と主4-foldの共有guide入力が残る。

**substantive criteria changeとなる例:** all-input guide-overlapをlabel-onlyへ変更する、共有guide source query rowsを許可してleakage=0と呼ぶ、missing ledgerをprovenance PASSへ置換する、RPE1のmetricを見てfoldを削る、H1 control triplicationを独立nとして認める。これらを補完metadataの名目で実行しない。

all-input gateを文字どおりcontext全体へ適用する場合、shared libraryのcontextは同時に使えない。row/component単位の除外で満たす場合は、predictorに実際に渡る全rowとそのatomic-guide集合に対し交差0を記録する必要がある。library違いのID文字列だけでは不足。どちらの粒度を採用するかは結果前にfreezeし、継承auditを無断でlabel-onlyへ書き換えない。

## EVIDENCE NEEDED / WHAT CAN PROCEED

必要証拠は、canonical-target/atomic-guide membership ledgerとsource namespace、全actual input↔heldout guide交差、全fit-label↔query target-component交差、Orion/GWPSの対象PB全体を説明するsample/cell系譜、H1 control reuse policy、exact license scope、current input hashes、source/mask/availability/split SHA。inner foldsにも同じ制約を適用する。

今進められるのは、既存small metadataの読み取り、source exclusion案とcanonical sidecarの文書化、拒否条件を持つsplit/interfaceの準備、STOP checkpoint。real-data fit/evaluation、response/countsを使う修復、PB rebuild、new dataset downloadはこのreviewで許可しない。gate解消後に同一mask/foldsでユーザーのhard thresholdsを評価し、3/4または事前登録3/3の条件を維持する。

Evidence snapshot SHA-256:

- `metadata_audit.json`: `67d6c5eb1efb829b82405503b95492dc17e754749a5ec29fd10573b9508637f9`
- `guide_assignment_audit.json`: `c78b0700bd6b4091511ace5db2504b99969974f1573831bbf22969624c62820d`
- `raw_obs_provenance.json`: `13c8ef78c9b3a766c8b1b992f0f71e51734d8c7f71f62d37aaaff9a202f1c69a`
- `H1_full_guide_metadata.json`: `0f09b38902e4c4086c5cdaf78af64d84546e6c8dd1e0c7f10bc2004ec4827b92`

A2 cross-review confidence: metadataの記録内容と判断の論理は高。raw源への独立再照合、cross-library physical sequence証明、license本文再確認、current large-file integrityはこのpassでは未実施。A3のHOLDを解除する新しい実行証拠は得ていない。
