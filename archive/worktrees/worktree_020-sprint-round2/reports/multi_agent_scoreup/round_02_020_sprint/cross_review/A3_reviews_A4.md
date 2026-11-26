# A3 → A4 cross-review

2026-10-18 JST。reviewed report: `agents/sealed_validation.md`、SHA-256 **`d6f5f48ab8d4b140df244869c308b85fa7861b2557d03698e12a2a85aaca078f`**。Evidence Pack SHA-256 `41b51553a9573465ef4068da9a51317566f637f08abe0e3c69ea16b6e01d008b`。read-onlyでA4初回reportと継承protocol/sourceを照合した。今回のwriteは本reviewだけ。fit/test/benchmark/data/code/Git変更なし。

**判定はA4と合意: HOLD_NEEDS_DATA。** missing guideを空集合へ変換する実装、registry schemaの不整合、outer truthによるHP/alpha選択、prediction mask未監査を閉じるまで実データ評価を認めない。QC文字列やfile size一致をlicense/provenance/hash PASSへ昇格しない方針にも合意する。根拠は[継承registry parser](../inherited/A4_sealed/freeze_split.py:40)、[missing-guide処理](../inherited/A4_sealed/a4sealed/data.py:260)、[継承outer-val alpha規則](../inherited/A4_sealed/PROTOCOL.md:95)。

## 合意・定義上のcritical issue

共有library設計だけでは同じ細胞やresponse truthの再利用を証明しない。一方、A3の実guide表監査でK562_essential/RPE1は**2,171 exact pairs**、HCT116/HEK293Tは**19,812 pairs**の共有を確認済み。A4の「実際に同一guideがあるかUNKNOWN」は、少なくともこの2組では更新可能。[実測guide overlap](../agents/A3_evidence/metadata_audit.json:487)、[Orion overlap](../agents/A3_evidence/metadata_audit.json:619)

ここには重要な定義衝突が残る。継承[protocol §5](../inherited/A4_sealed/PROTOCOL.md:49)は全input contextとのguide共有をvetoし、同時に他contextのtest/val responseをfeaturesとして許す。[実装](../inherited/A4_sealed/a4sealed/data.py:230)もheldoutと全sourceの全guide集合を比較する。A4の[labelsとquery-source featuresを区別する提案](../agents/sealed_validation.md:89)は統計的整理として妥当だが、**strict all-input gateをlabel限定gateへ変更する承認にはならない**。明示的な定義承認までは旧条件を保持し、global target-label splitだけでleakage=0を宣言しない。共有guideを含むsource-input構成は旧条件ではFAIL、guide証拠欠損はUNKNOWN/HOLD。

## A4初回後の事実更新と限定

| 項目 | A3の追加証拠・review判断 |
|---|---|
| H1 license | 公式[Arc Virtual Cell Atlas](https://arcinstitute.org/tools/virtualcellatlas)は2025 H1 train/validation/held-out testにCC0 1.0を明示。[公式README](https://raw.githubusercontent.com/ArcInstitute/arc-virtual-cell-atlas/main/virtual-cell-challenge/README.md)が同じGCS/partitionを対応づける。A4初回のH1 license UNKNOWNは解消できる。Nadig raw license UNKNOWNと全体STOPは継続。 |
| 独立field欠損とtruth-cell provenance | `guide_definition/control_definition`専用fieldの不在は、原資料の定義自体の不在ではない。guide表/raw obsからK562/RPE1/Jurkat/HepG2の全guide IDsとper-guide cell数は照合一致。NPZだけでの証明は不足だが、別metadata sidecarによるsource-specific検証は可能。[raw照合結果](../agents/A3_evidence/raw_obs_provenance.json:2) |
| H1 guide coverage | 保存guide表はtrain-onlyだが、既存raw obsから全300 targetsを410 guide/partition行に軽量復元済み。canonical mapping後のPB cell-count不一致0。初回A4の「pooled PBだけでは復元不可」は正しいが、全sourceで再download/rebuildが不可避とは推論しない。[H1 ledger summary](../agents/A3_evidence/H1_full_guide_metadata.json:2)、[train-only保存の理由](../../../../scripts/merge_vcc2025_partitions.py:23) |
| H1 controls | 三partitionの38,176 NTC `(cell ID,batch,guide)` tuplesは同一。現行114,528を独立control cellsとして扱えない。これはcontrol由来/reliability問題で、held-out perturbation leakageの証明ではない。X同一性は未検証。[直接証拠](../agents/A3_evidence/H1_full_guide_metadata.json:13) |
| Cell IDs | 別実験のliteral barcodeは再利用され得る。raw barcode交差だけでleakage判定せずdataset/run/sample namespaceを含める。Orion全cell ledgerは残っておらず、Batch1で全dataを証明しない。GWPS bulkには実pair/cell IDsがない。[namespace上の限界](../agents/A3_evidence/raw_obs_provenance.json:216) |

## Target aliasとtraining-label分離

A4のcanonical ID/alias固定後にhashする提案に合意する。**現在の全source canonicalizationのPASSは出せない。** ReplogleとNadigの同じpairに20–23 annotation差、Jurkat/HepG2に3差、atomic-guideで46差が実在する。ARHGAP11Bには異なるEnsembl ID、C5orf30/MACIRなどにはalias差がある。[差分の全記録](../agents/A3_evidence/guide_assignment_audit.json:2)、[46 atomic IDs](../agents/A3_evidence/guide_assignment_audit.json:1319)

このreviewではsplitをfreeze/hash再配置していないため、これらが実際にtrain対val/testへ分かれる件数は**UNKNOWN**。annotation差を実漏洩発生と断定することも、単純symbol hashでlabel leakage PASSとすることも避ける。4主foldの共有pair→stored targetは一致しており、metadataに基づくglobal target-block **label限定**分離は構成可能性がある。H1 raw TAZ→PB TAFAZZINも実var mappingで解決済み。ただし全sourceのalias/guide-connected componentとmembershipを固定し、実際のlabel-guide交差0を監査するまでは未検証。これができてもstrict all-input gateは別に残る。

## 必要な証拠・critical veto

- exact source/file licenseとcontrol/guide/cell namespace、canonical target/atomic-guide対応、global target membershipを証拠hash付きで固定する。standalone fieldを追加しただけで証拠完成としない。
- 原cell ledger、PB rowのcell membership、実アクセスlogによりouter perturbation truthをfit/selectionから遮断したことを示す。metadata欠損を0で埋めず、sampled response相関で原cell独立性を代用しない。
- strict all-input guide条件とquery-source featuresの衝突は明示的な定義承認まで未解決とする。label-only gateへの暗黙移行はcritical veto。
- unresolved Nadig license、Orion/GWPS全provenance不足、全source alias未確定、H1 shared-control countを独立とする扱いが残ればreal fit/evalはSTOP。licenseが閉じたsubsetの存在だけでglobal STOPを解除しない。

A4のnested selection・representation/mask整合・全fold integrityという修正方針を支持する。source別に軽量補完可能な証拠と、現存metadataだけでは閉じない証拠を区別し、上記更新をcross-reviewの事実として統合する。初回report、現行source set、input policy、thresholdは変更しない。
