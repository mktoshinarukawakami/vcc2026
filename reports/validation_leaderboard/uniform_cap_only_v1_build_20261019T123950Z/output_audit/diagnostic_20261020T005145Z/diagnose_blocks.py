"""Read-only evidence capture around the frozen output auditor; gates unchanged."""
import argparse
import csv
import datetime as dt
import hashlib
import importlib.util
import json
from pathlib import Path
import resource
import sys
import time
import uuid

HERE = Path(__file__).resolve().parent
BUILD = HERE.parent.parent
ORIGINAL = BUILD / 'output_audit/audit_prediction.py'
ORIGINAL_SHA = 'bf8f9fecf24e39287cf831e75aa618f0ef32d8f9859516c9c5daf407ec7c2008'
RECEIPT = BUILD / 'render_readiness/attempt_real_03/RENDER_COMPLETION.json'
RECEIPT_SHA = '14f256257f0cdc7c7d31adfa91c6d6a1fa4b846978f4594c31c60a673bc1c59a'


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 2**20), b''):
            h.update(block)
    return h.hexdigest()


def save(path, value):
    with path.open('x') as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2, allow_nan=False)
        handle.write('\n')
    path.chmod(0o444)


def save_rows(path, rows):
    with path.open('x', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    path.chmod(0o444)


def load_original():
    if sha(ORIGINAL) != ORIGINAL_SHA:
        raise RuntimeError('FROZEN_AUDITOR_BYTES_CHANGED')
    spec = importlib.util.spec_from_file_location('diagnostic_original_' + uuid.uuid4().hex, ORIGINAL)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def comparison_detail(candidate, parent, expected):
    if len(candidate) != len(parent):
        raise RuntimeError('DIAGNOSTIC_PARENT_BLOCK_COUNT_MISMATCH')
    contexts = tuple(expected)
    actual = {c: [] for c in contexts}
    rows = []
    for current, prior in zip(candidate, parent):
        if any(current[k] != prior[k] for k in ('context', 'target', 'rows')):
            raise RuntimeError('DIAGNOSTIC_PARENT_BLOCK_KEY_MISMATCH')
        equal = current['sha256'] == prior['sha256']
        if not equal:
            actual[current['context']].append(current['target'])
        rows.append(dict(current, parent_sha256=prior['sha256'], parent_total=prior['total'],
                         parent_nnz=prior['nnz'], equal=equal))
    per_context = {}
    for context in contexts:
        a, e = set(actual[context]), set(expected[context])
        per_context[context] = dict(expected_count=len(e), actual_count=len(a),
            expected_targets=sorted(e), actual_targets=sorted(a),
            missing_targets=sorted(e-a), extra_targets=sorted(a-e),
            missing_count=len(e-a), extra_count=len(a-e), exact_set_equal=a == e,
            total_blocks=sum(r['context'] == context for r in rows),
            unchanged_blocks=sum(r['context'] == context and r['equal'] for r in rows))
    return dict(per_context=per_context, changed_blocks=sum(not r['equal'] for r in rows),
                unchanged_blocks=sum(r['equal'] for r in rows),
                A_all_blocks_equal=not actual['A'],
                exact_changed_target_sets=all(p['exact_set_equal'] for p in per_context.values())), rows


def install_capture(module, output, captured):
    original_scan, original_compare = module.scan_prediction, module.compare_blocks

    def scan(*args, **kwargs):
        result = original_scan(*args, **kwargs)
        captured['scan'] = result
        captured['prediction'] = str(args[0])
        save(output / 'SCAN_RESULT.json', result)
        save_rows(output / 'CANDIDATE_BLOCK_HASHES.tsv', result['blocks'])
        return result

    def compare(candidate, parent, expected):
        detail, rows = comparison_detail(candidate, parent, expected)
        captured['comparison'] = detail
        save(output / 'BLOCK_COMPARISON.json', detail)
        save_rows(output / 'BLOCK_AUDIT.tsv', rows)
        # Preserve the original comparator, including strict exact-set and A gates.
        return original_compare(candidate, parent, expected)

    module.scan_prediction, module.compare_blocks = scan, compare


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--render-receipt', required=True, type=Path)
    parser.add_argument('--output-dir', required=True, type=Path)
    args = parser.parse_args()
    if args.render_receipt != RECEIPT or sha(RECEIPT) != RECEIPT_SHA:
        raise RuntimeError('DIAGNOSTIC_RENDER_RECEIPT_MISMATCH')
    if args.output_dir.parent.resolve() != HERE or args.output_dir.exists():
        raise RuntimeError('NEW_DIRECT_DIAGNOSTIC_OUTPUT_REQUIRED')
    args.output_dir.mkdir()
    started = time.monotonic()
    module = load_original()
    captured = {}
    install_capture(module, args.output_dir, captured)
    original_result = None
    try:
        result = module.audit_production(args.render_receipt)
        original_result = dict(status=result['status'], eligible_for_prep=result['eligible_for_prep'])
    except Exception as exc:
        original_result = dict(status='FAIL', eligible_for_prep=False,
                               failure_type=type(exc).__name__, failure=str(exc))
    save(args.output_dir / 'ORIGINAL_GATE_REPLAY.json', original_result)
    file_evidence = {'status': 'NOT_CHECKED'}
    if 'prediction' in captured:
        prediction = Path(captured['prediction'])
        before = prediction.stat()
        digest = sha(prediction)
        after = prediction.stat()
        stable = all(getattr(before, k) == getattr(after, k)
                     for k in ('st_dev', 'st_ino', 'st_size', 'st_mtime_ns', 'st_ctime_ns'))
        expected = json.loads(RECEIPT.read_text())['prediction_sha256']
        sidecar = prediction.with_name('prediction.sha256').read_text().strip()
        file_evidence = dict(status='PASS' if stable and digest == expected == sidecar else 'FAIL',
            path=str(prediction), bytes=after.st_size, sha256=digest, expected_sha256=expected,
            sidecar_sha256=sidecar, stable_during_hash=stable, mode=oct(after.st_mode & 0o777))
    save(args.output_dir / 'PREDICTION_FILE_AUDIT.json', file_evidence)
    scan = captured.get('scan', {})
    complete = 'comparison' in captured and file_evidence['status'] == 'PASS'
    result = dict(schema='uniform_cap_readonly_block_diagnosis/1',
        diagnostic_status='COMPLETE' if complete else 'INCOMPLETE',
        candidate_status='STOP_ONE_VARIABLE_OUTPUT_AUDIT_FAIL', eligible_for_prep=False,
        original_gate_replay=original_result, previous_FAIL_preserved=True,
        comparison=captured.get('comparison', 'UNKNOWN'),
        semantic_sha256=scan.get('semantic_sha256', 'UNKNOWN'),
        total_umi_per_context={c: sum(b['total'] for b in scan.get('blocks', []) if b['context'] == c)
                               for c in ('A', 'B', 'C')} if scan else 'UNKNOWN',
        prediction_file=file_evidence, plan_sha256=module.PLAN_SHA,
        original_auditor_sha256=ORIGINAL_SHA, diagnostic_sha256=sha(__file__),
        render_receipt_sha256=RECEIPT_SHA,
        elapsed_s=time.monotonic()-started, maxrss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        checked_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
        auth_calls=0, credentials_read=0, submit_count=0, upload_count=0,
        render_count=0, prep_count=0, gate_changes=0, production_code_changes=0, safe_changes=0,
        historical_parent_rescanned=False,
        note='Original frozen production audit and comparator replayed unchanged; detail saved before strict gate failure. No candidate promotion is authorized.')
    save(args.output_dir / 'DIAGNOSTIC_RESULT.json', result)
    print(json.dumps({k: result[k] for k in ('diagnostic_status', 'candidate_status', 'eligible_for_prep', 'elapsed_s', 'maxrss_kib')}))
    return 0 if complete and original_result['status'] == 'PASS' else 1


if __name__ == '__main__':
    raise SystemExit(main())
