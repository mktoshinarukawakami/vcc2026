"""Format the requested 21-item report after sealed collection and cache cleanup.

This program reads small persisted reports and exclusively creates a new report.
It does not inspect live jobs or perform model evaluation.
"""
from pathlib import Path
import argparse
import datetime
import hashlib
import json
import re
import resource
import time
HERE = Path(__file__).resolve().parent
OUTPUT = HERE.parent / 'ROUND2_TRACK_A_REPORT.md'
METRICS = ('centered_cosine', 'strong_quartile_cosine', 'top100_sign', 'mse_proxy', 'same_target_retrieval', 'pds_like')
INTEGRITY = ('nonfinite_zero', 'axis_mask_exact', 'leakage_zero')

def fmt(value):
    return 'UNKNOWN' if value is None else f'{value:.8f}'

def metrics_table(gate, key):
    lines = ['| fold | centered cosine | strong quartile | top-100 sign | MSE proxy | same-target retrieval | PDS-like |', '|---|---:|---:|---:|---:|---:|---:|']
    for fold in ('F1', 'F2', 'F3', 'F4'):
        values = [gate['per_fold'][fold][m].get(key) for m in METRICS]
        lines.append('| ' + fold + ' | ' + ' | '.join((fmt(v) for v in values)) + ' |')
    return '\n'.join(lines)

def gates_table(gate):
    lines = ['| gate | F1 | F2 | F3 | F4 | PASS folds / required | result |', '|---|---|---|---|---|---|---|']
    for name in METRICS + INTEGRITY:
        row = []
        for fold in ('F1', 'F2', 'F3', 'F4'):
            cell = gate['per_fold'][fold][name]
            flag = 'PASS' if cell['pass'] else 'FAIL'
            row.append(f"{fmt(cell.get('delta'))}; {flag}" if name in METRICS else flag)
        summary = gate['gates'][name]
        lines.append('| ' + name + ' | ' + ' | '.join(row) + f" | {summary['folds_passed']}/{summary['required']} | {('PASS' if summary['pass'] else 'FAIL')} |")
    lines.append(f"\n全統計gate同時PASSは{gate['joint_folds_all_statistical']}/4 folds（参考値）。")
    return '統計gate欄はcandidate−Safeの差で、MSEのみ(Safe−candidate)/Safeの相対低下率を示す（0.20=20%低下）。以下は絶対metric値ではない。\n\n' + '\n'.join(lines)

def main():
    started = time.monotonic()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sealed', type=Path, required=True)
    parser.add_argument('--cleanup', type=Path, required=True)
    parser.add_argument('--verification', type=Path, required=True)
    args = parser.parse_args()
    if not not OUTPUT.exists():
        raise RuntimeError(f'Refusing overwrite: {OUTPUT}')
    report = json.loads(args.sealed.read_text())
    cleanup = json.loads(args.cleanup.read_text())
    verification = json.loads(args.verification.read_text())
    if not cleanup['status'] == 'REMOVED_AUTHORIZED_TEMP_CACHE':
        raise RuntimeError('Required report invariant failed')
    if not verification['status'] == 'PASS':
        raise RuntimeError('Required report invariant failed')
    if not cleanup['path'] == '/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear/_tmp_uncompressed':
        raise RuntimeError('Required report invariant failed')
    if not Path(verification['cleanup_record']).resolve() == args.cleanup.resolve():
        raise RuntimeError('Required report invariant failed')
    if not hashlib.sha256(args.sealed.read_bytes()).hexdigest() == verification['installed_reports']['sealed_results.json']['sha256']:
        raise RuntimeError('Required report invariant failed')
    if not Path(verification['installed_reports']['sealed_results.json']['destination']).read_bytes() == args.sealed.read_bytes():
        raise RuntimeError('Required report invariant failed')
    best = report['decisions']['best']['source']['result']
    alpha = best['alpha_selection']['alpha']
    info = best['gates_alpha1_info']
    gate = best['gates_at_selected_alpha'] if alpha is not None else info
    mode = f'選択alpha={alpha}' if alpha is not None else 'alpha=1（参考用。VALで選択されていない）'
    root = Path('/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint')
    sealed_link = f'[SEALED_RESULTS.md]({root}/A2_linear/SEALED_RESULTS.md)'
    summary = f"**VERIFIED:** 既存decideは7候補を完了し、凍結済み主比較`best`は **{best['verdict']}**。VAL選択alphaは **{('None（eligibleなし）' if alpha is None else alpha)}**。" + '\n\n' + report['route_statement'] + '\n\n' + f'集計は{sealed_link}と同じディレクトリのsealed_results.jsonを参照。TEST結果から候補・gateを変更していない。'
    linear = '**VERIFIED（保存済みTEST出力）:** 以下は' + mode + '。' + ('主比較の選択alphaにおけるTEST metricsはNOT_APPLICABLEである。' if alpha is None else '') + '\n\n' + metrics_table(gate, 'cand') + '\n\nSafe/zero/meanとの差、他候補の診断、全alpha表、integrityは' + sealed_link + 'に収録。'
    gate_text = f"主比較の選択alphaでの判定は **{best['verdict']}**。" + ('理由はno eligible VAL alpha。選択alphaのfold判定はNOT_APPLICABLE。以下はalpha=1の参考判定で、選択結果へ昇格しない。' if alpha is None else f'以下は選択alpha={alpha}のTEST判定。') + '\n\n' + gates_table(gate) + '\n\n' + report['route_statement']
    alpha_lines = ['| candidate | VAL alpha | selected verdict | alpha=1 informational verdict |', '|---|---|---|---|']
    resource_lines = ['| candidate | persisted runtime (seconds) |', '|---|---:|']
    for name, row in report['decisions'].items():
        result = row['source']['result']
        a = result['alpha_selection']['alpha']
        alpha_lines.append(f"| {name} | {('None' if a is None else a)} | {result['verdict']} | {result['gates_alpha1_info']['verdict']} |")
        resource_lines.append(f"| {name} | {row['source']['runtime_s']} |")
    resource_lines += ['', 'runtimeはcmd_decide内でcontexts読込後から計測された値で、全command wall timeとは異なる。', '初回ホスト観測（14:17:48 JST）のbest scopeはmemory.current=4,000,067,584 bytes、memory.peak=6,442,414,080 bytes、oom=0、oom_kill=0。その後の完了時resourceは作業記録の既存timeログ採取を参照。']
    cleanup_text = f"**VERIFIED（明示承認済み例外）:** 集計保存・稼働終了確認後、`{cleanup['path']}`を削除した。削除前のapparent bytes={cleanup['apparent_bytes']:,}、allocated bytes={cleanup['allocated_bytes']:,}。このZIP_STORED cacheは再生成可能で、元のA3 PBを削除していない。[削除記録]({args.cleanup.resolve()})"
    final_checks = f'**VERIFIED:** 最終検証PASS。split/selection/grid、A2/A4 code、Safe evidence MANIFEST/planのhashは初回観測と一致し、Safe HEADは2745444、tracked diffは空。大容量元データの全hash再計算は行っていない。[検証記録]({args.verification.resolve()})、[作業記録]({HERE}/WORK_LOG.jsonl)、[10/22準備文書]({HERE}/FINAL_RELEASE_PREPARATION.md)。今回の例外的書込みは指定集計2ファイルだけ、一時cache削除は第19項のとおり。'
    values = {'SEALED_SUMMARY': summary, 'LINEAR_METRICS': linear, 'SAFE_ANALOG_METRICS': '**VERIFIED（同じTEST fold/mask）:**\n\n' + metrics_table(gate, 'safe'), 'GATE_TABLE': gate_text, 'ALPHA': '\n'.join(alpha_lines), 'DECIDE_RESOURCES': '\n'.join(resource_lines), 'CACHE_CLEANUP': cleanup_text, 'FINAL_CHECKS': final_checks}
    template = (HERE / 'ROUND2_REPORT_TEMPLATE.md').read_text()
    template = template.replace('# Round 2 Track A 報告 — 暫定・集計待ち', '# Round 2 Track A 報告 — guide定義未決の暫定結果', 1)
    staging = '2026-10-19 JST。本ファイルは文書組み立て用の新規テンプレートであり、sealed decisionの完了報告ではない。`[[...]]` はcoordinatorが実測証拠で置換し、別の新規最終報告へ保存する。'
    template = template.replace(staging, '作成: ' + datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=9))).isoformat() + '。既存sealed decisionを集計した報告。新しいfit・評価・提出は行っていない。')
    template = template.replace('全K562をtraining labelsから除外', '全K562を入力・training labelsから除外')
    template = template.replace('grid追加理由はtraining-label KD filter、missing-gene処理、memory handling、nested selectionへの置換である。', 'grid拡張理由はtraining-label KD filterで、同じphase-2ではmissing-gene処理・memory handling・nested selectionも改訂された。過去に先行metricが一切存在しなかったことの独立証明はUNVERIFIEDである。')
    template = template.replace('## 19. 実行したheavy jobとresource', '過去inner workerごとのwrapper source identityは **UNKNOWN**。JSONLにsource hash/launch timestampはなく、model fingerprintはfamilyとfitted stateのhashである。現行a2_sealed.pyのmtimeは一部worker開始後だが、mtimeだけで意味変更を断定できない。凍結時の現行code hash一致を各worker起動版の証明とは扱わない。過去並列実行の承認有無も **UNKNOWN**。[監査記録](' + str(HERE / 'SOURCE_TIMELINE_AUDIT.md') + ')。\n\n## 19. 実行したheavy jobとresource', 1)
    winner_text = ('**VERIFIED 採用winner:** Safe維持（新PB候補の採用なし）。主比較bestはFAILでPB route停止。STATE対linearの実測優劣はNOT_DETERMINED。' if best['verdict'] == 'FAIL' else '**VERIFIED 暫定gate winner:** 事前登録best。ただしguide定義未決でproduction採用はHOLD。STATE対linearの実測優劣はNOT_DETERMINED。')
    template = template.replace('## 14. Alpha', winner_text + '\n\n## 14. Alpha', 1)
    resource_path = HERE / 'DECIDE_RESOURCE_SUMMARY.json'
    if resource_path.exists():
        resources = json.loads(resource_path.read_text())
        if resources.get('schema') != 'vcc-existing-decide-resources-v1' or set(resources.get('candidates', {})) != {'best','mean_of_other_contexts','zero','ridge_stack','tensor','rrr','mean'}:
            raise RuntimeError('Resource audit schema/candidate set mismatch')
        for data in resources['candidates'].values():
            for field in ('elapsed','max_rss_kib','exit_status'):
                if data.get(field) is None:
                    data[field] = 'UNKNOWN'
        extra = ['\n\n完了済み既存commandのtime -v記録（RSSとcgroup memory.peakは別指標）:', '', '| candidate | command elapsed | maximum RSS KiB | exit |', '|---|---:|---:|---:|']
        for name, data in resources['candidates'].items():
            extra.append('| ' + name + ' | ' + str(data.get('elapsed', 'UNKNOWN')) + ' | ' + str(data.get('max_rss_kib', 'UNKNOWN')) + ' | ' + str(data.get('exit_status', 'UNKNOWN')) + ' |')
        values['DECIDE_RESOURCES'] += '\n'.join(extra) + '\n\n[resource記録](' + str(resource_path) + ')。'
    resource_boundary = HERE / 'FINAL_PREP_RESOURCE_BOUNDARY.md'
    if not resource_boundary.is_file():
        raise RuntimeError('Missing final prep resource boundary note')
    prep_block = '**VERIFIED（固定source/config）:** 旧prepの設定は上限指定なし、runnerは23G/8Gで、現行6G/2Gの承認枠と異なる。旧経路を再現するには新たな資源例外承認または別経路の人間判断が必要。6G/2G下の小規模/full prepの成功可否はUNKNOWN。[資源境界補足](' + str(resource_boundary) + ')。'
    template = template.replace('## 19. 実行したheavy jobとresource', prep_block + '\n\n## 19. 実行したheavy jobとresource', 1)
    comparison_path = HERE / 'BASELINE_COMPARISON_VERIFICATION.json'
    comparison = json.loads(comparison_path.read_text())
    if comparison.get('schema') != 'independent-persisted-baseline-comparison-v1' or set(comparison.get('inputs', {})) != {'best', 'zero', 'mean_of_other_contexts'}:
        raise RuntimeError('Independent baseline audit schema/input set mismatch')
    audit = comparison.get('arithmetic_verification', {})
    receipts = audit.get('artifact_scalar_delta_checks', [])
    expected_receipts = {(c, f, m) for c in ('best', 'zero', 'mean_of_other_contexts') for f in ('F1','F2','F3','F4') for m in METRICS}
    actual_receipts = {(r.get('candidate'), r.get('fold'), r.get('metric')) for r in receipts}
    if audit.get('status') != 'PASS' or audit.get('scalar_delta_checks') != 72 or len(receipts) != 72 or actual_receipts != expected_receipts or any(r.get('residual') != 0.0 for r in receipts):
        raise RuntimeError('Independent 72-difference audit not passed')
    if audit.get('max_abs_delta_residual') != 0.0 or audit.get('safe_reference_max_abs_difference_across_three_artifacts') != 0.0 or audit.get('zero_properties_all_exact') is not True or audit.get('zero_properties_exact_checks') != 24 or len(audit.get('zero_property_checks', [])) != 24:
        raise RuntimeError('Independent baseline/zero property audit failed')
    for name, source in comparison['inputs'].items():
        if report['source_sha256'].get(source['path']) != source['sha256']:
            raise RuntimeError('Independent baseline audit source mismatch: ' + name)
    values['LINEAR_METRICS'] += '\n\n[独立baseline照合](' + str(HERE / 'BASELINE_COMPARISON_VERIFICATION.md') + ')：保存済み72差分とSafe参照値の一致を確認（新規評価なし）。'
    values['FINAL_CHECKS'] += '\n\n[10/22準備の入口・資源枠補足](' + str(HERE.parent / 'FINAL_RELEASE_PREPARATION.md') + ')。'
    input_hash_note = '元PBの全SHA再計算は今回NOT_PERFORMED。既存decideは--no-verify-shaで、cache作成時のSHA確認記録と実行時のCRC/size・contract確認に依存する。現時点の元PB全SHA一致はUNVERIFIED。[入力hash検証範囲](' + str(HERE / 'INPUT_HASH_VERIFICATION_SCOPE.md') + ')。'
    template = template.replace('## 8. Linear design', input_hash_note + '\n\n## 8. Linear design', 1)
    for key, value in values.items():
        if not template.count('[[' + key + ']]') == 1:
            raise RuntimeError('Required report invariant failed')
        template = template.replace('[[' + key + ']]', value)
    if not not re.search('\\[\\[[A-Z_]+\\]\\]', template):
        raise RuntimeError('Required report invariant failed')
    headings = re.findall('^## (\\d+)\\.', template, re.MULTILINE)
    if not headings == [str(i) for i in range(1, 22)]:
        raise RuntimeError('Required report invariant failed')
    with OUTPUT.open('x') as handle:
        handle.write(template)
    result = {'at_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'status': 'PASS', 'action': 'exclusive-create final 21-item Round2 report', 'output': str(OUTPUT), 'sha256': hashlib.sha256(OUTPUT.read_bytes()).hexdigest(), 'headings': 21, 'elapsed_s': time.monotonic() - started, 'maxrss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, 'safe_production_changes': 0, 'new_heavy_jobs': 0, 'submissions': 0}
    with (HERE / 'WORK_LOG.jsonl').open('a') as handle:
        handle.write(json.dumps(result, ensure_ascii=False) + '\n')
    print(json.dumps(result, ensure_ascii=False))
if __name__ == '__main__':
    main()
