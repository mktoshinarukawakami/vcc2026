# A3 Data Adapter & Provenance — 独立初回分析

判定: **HOLD_NEEDS_DATA**。現在の8-context PBを使う実データfit/evaluationは停止する。既存データの小さいメタデータ監査と、失敗時に閉じるsplit設計の文書化は可能。ライセンスが確認できたsourceの存在は、ユーザーの全体STOP条件を解除しない。

実施日: 2026-10-18 JST。Evidence Pack `evidence_pack/MANIFEST.json` のSHA-256は実測で `41b51553a9573465ef4068da9a51317566f637f08abe0e3c69ea16b6e01d008b`、指定値と一致。AGENTS.mdとUSER_HANDOFF.txtを先に読み、他roleの新規agent reportを読まずに分析した。Safe/source/data/config/Gitを変更していない。新規出力は本reportと同じ担当の `A3_evidence/` 内のJSONメタデータだけ。

## VERIFIED facts — 保存物を直接確認した事実

- frozen Evidence PackのBASELINE_FACTSはSafe実行SHA `2745444872fc8f68910bd55a35364b4f925f84bf`、Overall `0.14943430570404284`、FROZENを記録する。本A3はSafe全binaryの再hash監査を担当しておらず、Safe全体の新しい整合性PASSは宣言しない。
- 実在する8個のNPZについてZIP directoryと全NPY headerを確認した。各16キーに `guide_id(s)`、cell ID/barcode、batch、partitionはない。`lfc`/`dcpm`はfloat32 `[n_targets,18533]`。PBで集約後のguide不在を、漏洩がない証拠として扱えない。詳細は [npz_zip_headers.json](A3_evidence/npz_zip_headers.json)。応答配列は一度も展開していない。
- NPZから小さい `targets/target_ensembl/genes/detected/n_cells/control summary` だけを読み、全contextのgene axisが公式 `gene_names.csv` と完全一致すること、target symbolとtarget_ensemblの重複が0であることを確認した。[metadata_audit.json](A3_evidence/metadata_audit.json)

| context | PB targets | n_cells≥20 | detected genes /18,533 | 現行300-panel targets | PB NTC cells | NPZ bytes |
|---|---:|---:|---:|---:|---:|---:|
| K562_essential | 2,057 | 2,021 | 7,795 | 0 | 10,691 | 138,463,564 |
| K562_gwps | 9,853 | 9,782 | 7,541 | 271 | 77,484推定 | 639,078,686 |
| HCT116 | 18,293 | 17,768 | 18,102 | 300 | 165,777 | 2,165,885,566 |
| HEK293T | 18,311 | 17,978 | 18,102 | 300 | 218,838 | 2,250,173,946 |
| RPE1 | 2,390 | 2,201 | 8,116 | 0 | 11,485 | 168,325,170 |
| Jurkat | 2,393 | 2,270 | 8,125 | 0 | 12,013 | 167,577,195 |
| HepG2 | 2,393 | 2,160 | 8,866 | 0 | 4,976 | 180,957,338 |
| H1 | 300 | 300 | 17,681 | 25 | 114,528記録、後述の重複あり | 36,096,538 |

- 独立再計算の4-way `K562_essential/HCT116/HEK293T/RPE1` は2,002 targets、全context n≥20なら1,689、共通gene mask6,721、現行300-panel overlap0。K562_gwpsに置換すると2,326/1,987 targets、共通genes6,596、panel overlapはやはり0。Orion2株だけなら18,285共通targets、n≥20で17,699、共通genes18,102、panel300。これらはresponseを見ずに計算したcoverageであり、最終panelをfit選択に使用していない。
- 公式axis18,533中18,102がOrion referenceの一意なsymbol→Ensembl mappingで解決し、mappingはinjective。431未解決geneが残る。raw H5ADのvar列のみでsource maskを再構成し、K562_essential/RPE1/Jurkat/HepG2/K562_gwpsのNPZ `detected` と不一致0。H1 raw train17,681、val/test17,697のAND17,681もNPZと不一致0。[source_mask_audit.json](A3_evidence/source_mask_audit.json)

実在するguide parquetを `cell_line/context/guide_id/target_gene/n_cells` に限定して読み、countsを読まずに監査した。

| context | 非control dual-guide pairs | 対応するPB target未収載数 | guide n_cells合計とPBのtarget別不一致 |
|---|---:|---:|---:|
| K562_essential | 2,176 | 0 | 0 |
| RPE1 | 2,544 | 0 | 0 |
| Jurkat | 2,549 | 0 | 0 |
| HepG2 | 2,549 | 0 | 0 |
| HCT116 | 19,821 | 0 | 0 |
| HEK293T | 19,842 | 0 | 0 |
| H1の保存済みguide表 | 158 | 150 /300 | 収載150 targetsでは0 |

- 各context内部の1 pair→複数stored targetsの矛盾は0。ただし同一guide pairのcontext間overlapは実在する: K562_essential↔RPE1 **2,171 pairs /4,342 atomic guide IDs**、HCT116↔HEK293T **19,812/39,624**。この2組では共通pairのstored target assignment不一致0。K562_essential↔Jurkat/HepG2は各2,171 pairs、RPE1↔Jurkat/HepG2は各2,543 pairs、Jurkat↔HepG2は2,548 pairs。
- 全sourceで共通guide→現在のtargetラベルが一意、とは言えない。Replogle↔Nadigで20–23 pair、Jurkat↔HepG2で3 pairのEnsembl/symbol assignment差があり、atomic guide単位では46 IDs。例: 同じARHGAP11B pairがReplogleでは `ENSG00000284906`、Nadigでは `ENSG00000285077`。HepG2のC5orf30とJurkatのMACIRも同じguideを指す。これはannotation/alias差の直接証拠であり、生物学的mis-targetingの証明ではない。[guide_assignment_audit.json](A3_evidence/guide_assignment_audit.json)
- Replogle K562/RPE1とNadig2株の既存raw H5ADでobsだけを復号した。modern/legacy `__categories` encodingを扱い、raw sgID_ABと保存guide表の全ID・全guide cell数が完全一致。K562 raw310,385 cells、RPE1 raw247,914（missing target458を除く）、Jurkat262,956、HepG2145,473。各raw file内のcell ID重複0。NTC count/UMI summaryもPBと一致。[raw_obs_provenance.json](A3_evidence/raw_obs_provenance.json)
- 異なる実験のliteral cell_barcodeはK562/RPE1間で379など重複する。10x barcodeの再利用がありうるため、sample/gem_group/source namespaceなしの文字列比較だけで同じ細胞とも、別細胞とも断定しない。細胞同一性はnamespaceを含めて証明する必要がある。
- H1 raw train/validation/testのobsを全部読んだ。各partitionの非control targets150/50/100、非control guides158/54/105。pairwise perturbation-guide overlap0。raw guide metadataをcanonical mappingで照合すると全300 PB targetsに対応し、target別cell数不一致0（raw TAZ→PB TAFAZZINもvar/gene_id経由で解決）。410 guide/partition行の小さいmetadata ledgerを保存した。[H1_full_guide_metadata.json](A3_evidence/H1_full_guide_metadata.json)
- **H1の3partitionは38,176 NTCについてcell ID・batch・guideのtupleが全て同じ**。sorted NTC-ID SHA-256は全partitionで `8a78bbd979caa07d49fe9b88532d35a1be8b58325d5a003d8c4e27c55488b996`。同一IDプールを現行PBが114,528 cellsとして3回足している。Xを読んでいないのでcount matrix自体の同一性はUNKNOWN。独立control poolsという扱いは証拠と両立しない。controlsの再利用だけではheld-out perturbation response leakageは証明されないが、n_cells/reliability/provenanceの扱いを要修正。
- Orionは元の332 batchesを集約後に原則削除する既存ingest設計で、現存rawはHCT116_Batch1（18,549 cells）とHEK293T_Batch1（22,731 cells）のfixtureのみ。全7,943,468 cellsのcell ledgerは保存guide/PB表にない。K562-GWPS raw bulkの11,258 obs行には `gene_transcript`（例 `0_A1BG_P1_ENSG00000121410`）、cell数/mean UMI等はあるが、実際のsgID_AB pair/sequenceやcell IDsはない。raw singlecellは取得されていない。よって8-context全体のcell/guide完全証明は現在の小さい保存物だけでは完成しない。

## SOURCE_DERIVED facts — 出典・既存実装から確認した事実

- 入力系譜: existing NPZは `inherited/A3_data/build_pb.py`、`DATA_REPORT.md`、`source_registry.yaml`、`input_hashes.txt` により、既存processed PBからCPM/lfc/dcpmを作ったもの。原典file hash、PB hash、サイズはregistryに全桁記録されている。今回は大容量PB/NPZのfull SHAを再計算していないので、古い記録値を新たな実測値と呼ばない。
- processed PB hash記録: Replogle `283b5468…acb36`、Nadig `0c6dc9cd…947ba`、Orion `8e90f385…0d8e1`、H1 `c596bd3d…86b8`。raw H5AD >2 GBはinherited inputhashesでsize+mtimeのみ、cryptographic hashではない。
- Replogle CC BY4.0は今回も[著者のFigshare article API](https://api.figshare.com/v2/articles/20029387)で確認した。既存RPE1/GWPS filesが公式recordのfile listにある。K562 essentialはCZIの再処理配布を経ているため、original rawと同一bytesではないという系譜を保つ。
- **H1 license unknownは解消可能**。公式[Arc Virtual Cell Atlas](https://arcinstitute.org/tools/virtualcellatlas)はVCC2025のH1 train/validation/held-out testを明示してCC0 1.0を付ける。[公式dataset README](https://raw.githubusercontent.com/ArcInstitute/arc-virtual-cell-atlas/main/virtual-cell-challenge/README.md)は同じ2025 partitionとGCS pathを対応づける。toy cell-evalのMITを本物datasetへ流用していない。
- Orionは保存済み `data/raw/orion/LICENSE.md` がCC BY-NC-SA4.0、configs/datasets.yamlに2026-08-23の人間による利用承認が記録される。既存承認を保持し、新しい法的結論や未記録のcouncil判断を作らない。
- NadigのJurkat/HepG2 raw/PB licenseは依然UNKNOWN。公式[最終論文のData Availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC13063516/)はGSE264667への系譜を確認できるが、公開アクセスの事実をdataset-specific licenseと見なさない。Nature/GEO live本文は取得時redirect/reCAPTCHA、Figshare29498366 APIは取得不可。biorxiv記事のNC-NDと、inheritedで記録された**DE summaryだけ**のCC BY4.0をraw H5ADへ拡張しない。DE summaryはcount-based PB契約を満たさず、rawのlicense問題の代替にならない。
- inherited DATA_REPORTのR3 median自家KD: K562−2.37、RPE1−3.11、Jurkat−2.65、HepG2−2.80、H1−3.79、HCT116−0.83、HEK293T−0.60。後2者の弱いKD、GWPS推定depth、異なるCPM denominator、Nadig union-mask修正は継承された注意点。これは今回の独立response再評価ではない。
- H1 merge scriptはguide_level/noise_modelを意図的にtrain-onlyのまま残し、3partitionのNTCをプールし、`source_partition`を最終schemaから落とす。今回観測したguide欠損とcontrol triplicationの説明になる。
- CD4=closed_rejected、VIP=closed_rejected_reproducibility、KOLF=metadata-only、Jiangは今回のallowed source外。これらを読み込み・再利用していない。VCC2026 response truth/control Xは読まず、gene_names.csvとpert_counts.csvの公開metadataだけ使用した。

## INFERENCES — 証拠に基づく推論

同一library/guideの存在だけでは、異なるcell lineの同じresponse truthがtrainingに流入した証明にならない。一方、requested no-guide-leakageを満たすには実際のtrain-label/validation/test guide集合を固定後に比較する必要がある。4主foldではpair→targetが一致するため、**global target-block**で同じcanonical targetの全source labelsを除外すれば、label同士のguide-disjoint splitは理論上構成可能。現在の8-source target文字列を単純hashするだけではannotation差46 atomic IDsを跨げず、保証にならない。

このlabel限定の構成可能性を、inheritedの厳密な**all-input guide-overlap gate**のPASSに読み替えない。query targetの他context responseをinput featuresとして残す場合、そのguideがheld-out guideと重なる可能性は上記の直接証拠で高い。allowed query-source featureとtraining labelsを別概念として説明できても、現行ruleをその場で緩和できない。fit/evalは未実施で、leakage=0の宣言はしていない。

ライセンスが明確なcontext候補はReplogle K562_essential/RPE1/K562_gwps、既存人間承認のOrion HCT116/HEK293T、今回CC0を確認したH1。**全てが現在のstrict leakage/provenance gateを通った「即使用可」の集合ではない**。Nadig2株はlicense veto。GWPSは実cell/guide provenance不足、H1はcontrol provenance、Orionは全cell ledgerが残っていないという個別問題がある。

## HYPOTHESES — 未検証の研究仮説

- corrected measured maskとtraining内だけで選んだreliabilityを用いるPB方向モデルは、構造的zeroや低KDによる方向誤りを減らせる可能性がある。
- essential-only 4-way評価で良い結果が出ても、現行panel overlap0なので、非essential targetやD/E/Fへ十分転移するとは限らない。
- H1の広いmeasured panelはcontext表現の補助になるかもしれないが、25/300 overlapとchemistry差から主要なpanel direction改善は未保証。

## UNKNOWNS

Nadig raw dataset license、全sourceでguideの配列/座標まで同一性を保証するcanonical dictionary、Orion全cell ledger、GWPS実cell/dual-guide ledger、H1重複NTCのcount matrix同一性、all-input gateで許されるsource query featuresの定義、new splitのguide intersection、NPZ response exactnessの今回独立再検証、D/E/F final panel/response、および全metric改善量はUNKNOWN/NA。

## Proposed method — source別の実行可能な修復案

1. **今は文書化だけ**。使用file、license scope、canonical target/atomic-guide membership、source/context/sample namespace、control reuseをsplit前に固定する。current Safeとaccepted PBを修復対象として上書きしない。
2. K562_essential/RPE1: 既存guide表とraw obsの完全一致が確認できたため、小さいprovenance sidecarを付けることは軽量。whole-targetを除外する方式ならPB response再生成なしにtrain-label guide disjointnessを監査可能。guideの一部だけ除外して新PBを作る場合、guide表にwhole-transcriptome `total_umi`がないため、raw obsのguide別UMIを必要とし、count列の再集約も別途必要。今回実行しない。
3. Nadig: dataset固有licenseが公式一次出典で確定するまで依存fit/evalを停止。alias/Ensembl差はguide-connected componentで保守的にまとめるか、全矛盾guideのtargetsを全sourceで除外し、正式pre-registration後に監査する。許諾確認をschema修復で代用しない。
4. H1: 全300 targetsのguide metadataは今回のobs-only ledgerで軽量復元できた。ただし114,528を独立control countとして利用しない。将来の別research artifactで、重複NTCを明示してreference/control uncertaintyを決める必要がある。Xを読む修正やPB再計算は本passで行わない。
5. Orion: guide表のcoverage/n_cells一致は確認済みだが、full cell-ledgerを現存metadataだけでは復元できない。retained Batch1を全datasetの証明に使わない。著者の小さい全cell metadataが別途正式に使えるかを検討するのが次の独立audit候補であり、約126 GB再取得/再ingestは今回の範囲外。
6. K562_gwps: bulk `gene_transcript`のP1/P2ラベルを実sgID_AB/sequenceへ推測変換しない。source library manifestとの一意なmappingとcell-level provenanceが得られるまでstrict certification不可。65.8 GB raw downloadは実行しない。

## Leakage risks / hard vetoes

license UNKNOWN、guide/cell lineage UNKNOWN、aliasによりglobal target hashを跨ぐ同一guide、held-out perturbation cells/responseをtrainingまたは未承認inputへ残すこと、H1 shared controlsを独立と扱うこと、Orion Batch1だけで全dataを認証すること、context holdout時に別K562 sourceを残すこと、NaNをzeroと解釈すること、leaderboard/final targetsでsource・mask・HPを選ぶことはhard veto。4th foldにusable provenanceがなければ4fold PASSを捏造しない。全体STOPが有効な間、licensed-source-onlyのreal-data fitも開始しない。

## Resource estimate

今回の最大メタデータpass: wall25.30秒、peak RSS196.4 MiB（8 NPZ小配列＋guide投影）。raw obs補正pass:1.02秒、peak344.3 MiB。mask監査:0.29秒、peak190.9 MiB。H1 full guide ledger:0.29秒、peak121.9 MiB。GPU使用0。初期raw decoderでlegacy category未対応を発見し修正後、全raw↔guide一致を再確認した。応答NPY/counts/X/layersを読んでいない。各Orion response NPYは約1.36 GB、lfc+dcpm同時展開は約2.71 GB/core contextなので、その読み込みは本監査で行っていない。source-specific metadata sidecarは数十KiB〜数MiB規模が見込まれるが、全cell/guide修復やPB rebuildのwall/RAMは未計測。

## Expected metric impact / D/E/F transfer

MSE: **NA、改善量を見積もる証拠なし**。PB MSE proxyの20%以上低減を満たすかは、解消後のsealed evaluationでのみ判定する。PDS: **NA**、target数/gene mask減少やlabel/input定義変更でretrievalが悪化し得るためnoninferiorityを保持。REACH/FID: **NA**、PB方向改善とcell-distribution指標は別なので無条件の改善を主張しない。Overall0.175/0.20への数値的根拠は現時点なし。

D/E/F転移の合理性はwhole-cell-line holdoutでcontext依存response方向の一般化を検証する点にある。ただしprimary4-way共通targetsが全て現行panel外、maskは6,721 genesであり、Orion以外のmeasured panelの狭さも大きい。D/E/F control表現だけからこれを保証できない。Safe emitter/calibration/source fallbackは固定し、provenanceを改善したPB生成器だけを比較するというcandidate定義を保持する。

## Falsification tests

- 固定split後、実際のatomic-guide/pair集合のtrain-label↔val/test交差、および現行all-inputルールでinput↔held-out交差が0でないならFAIL。symbol hashだけで代用しない。
- raw sample/cell/batch/guide ledgerのcoverageが対象PB全rowsを説明しない、guide cell/UMI集計がPBと一致しない、H1 control reuseを独立に扱うならFAIL。
- licenseをexact source/file scopeで確認できなければFAIL。
- measured masksのraw-var整合、unresolved431、NaN handlingが守れなければFAIL。
- provenance gate解消後だけ、ユーザー指定の同じfold/maskでcentered cosine +0.15、strong quartile +0.20、sign +0.05、MSE proxy20%低減、retrieval noninferiority、NaN/Inf0、leakage0を評価する。3/4または3/3という要求を変更しない。

## STOP report / verdict / confidence / change conditions

STOP CONDITION:
- stage: available-training-data audit → sealed split / real fit-evaluation
- expected: exact source/file license、complete guide/cell provenance、frozen split上のno-guide/no-held-out-response leakage
- observed: Nadig raw license UNKNOWN、NPZにguide/cell metadata不在、同一guide多数、跨context target annotation差、H1共有NTC triplication、Orion全cell ledgerとGWPS実pair/cell ledger不足
- affected files: existing `A3_data/pb/*.npz`、processed `*/guide_level.parquet`、processed H1 PB、source registry。既存物は変更しない。
- relevant hashes: Evidence Pack `41b51553…d008b`、Safe recorded SHA `27454448…84bf`、H1 NTC ID hash `8a78bbd9…b996`、担当JSON内のmask/target/cell/guide metadata digests
- logs: `A3_evidence/metadata_audit.json`, `guide_assignment_audit.json`, `raw_obs_provenance.json`, `source_mask_audit.json`, `H1_full_guide_metadata.json`, `npz_zip_headers.json`
- what was not run: model fit/eval、STATE smoke、response/counts large load、PB rebuild、dataset/checkpoint download、D build、render、prep、submit/upload、Git mutation
- repository status: A3のwritesは本reportと担当metadataのみ。rootがGit状態/Safe-integrityの責任を持つ。
- recommended next action: STOPを明記したcheckpointとfailclosed sealed-code/documentationを完成。sourceごとの小さいprovenance補完ができる部分と、license/全cell ledger/strict input definitionの未解決部分を分離して提示する。

**Verdict: HOLD_NEEDS_DATA。Confidence: high**（保存PBのmetadata欠損、実guide overlap、H1 control-ID reuse、raw guide-count一致、mask/coverageについて直接証拠あり）。現行license/all-input/provenance条件を満たす証拠が揃い、正式にfreezeされたsplitで全guide/cell分離が検証されればGO_LIGHTWEIGHTへ変更可能。licensed contextsがあること、同libraryが同cellとは限らないこと、label限定global target splitが構成可能なことだけでは判定を変更しない。
