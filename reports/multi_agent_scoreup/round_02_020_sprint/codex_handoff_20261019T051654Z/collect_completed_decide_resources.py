"""Collect existing completed time-v records; never run a model or restart a job."""
from pathlib import Path
import datetime
import hashlib
import json
import resource
import time

HERE = Path(__file__).resolve().parent
A2 = Path('/home/user/vcc_mock_rehearsal/reports/multi_agent_scoreup/round_02_020_sprint/A2_linear')
NAMES = ('best', 'mean_of_other_contexts', 'zero', 'ridge_stack', 'tensor', 'rrr', 'mean')


def main():
    start = time.monotonic()
    output = HERE / 'DECIDE_RESOURCE_SUMMARY.json'
    if output.exists():
        raise RuntimeError('Refusing existing resource summary overwrite')
    log = (A2 / 'work/logs/decide.log').read_text()
    if 'DECIDE DONE' not in log or not all(f'end decide {name} rc=0' in log for name in NAMES):
        raise RuntimeError('Existing serial runner is not fully complete with seven zero exits')
    rows = {}
    for name in NAMES:
        path = A2 / 'work/logs' / f'decide_{name}.log'
        raw = path.read_bytes()
        elapsed, rss, status = [], [], []
        for raw_line in raw.decode(errors='replace').splitlines():
            line = raw_line.strip()
            if line.startswith('Elapsed (wall clock) time '):
                elapsed.append(line.rsplit(': ', 1)[-1])
            elif line.startswith('Maximum resident set size (kbytes):'):
                rss.append(int(line.split(':', 1)[1]))
            elif line.startswith('Exit status:'):
                status.append(int(line.split(':', 1)[1]))
        decision_path = A2 / 'work/decide' / f'{name}.json'
        decision_raw = decision_path.read_bytes()
        decision = json.loads(decision_raw)
        rows[name] = {
            'elapsed': elapsed[-1] if elapsed else 'UNKNOWN',
            'max_rss_kib': rss[-1] if rss else 'UNKNOWN',
            'exit_status': status[-1] if status else 'UNKNOWN',
            'all_elapsed_records': elapsed, 'all_max_rss_records_kib': rss,
            'all_exit_status_records': status,
            'reported_decide_runtime_s_excluding_context_load': decision.get('runtime_s', 'UNKNOWN'),
            'persisted_verdict': decision['result']['verdict'],
            'selected_val_alpha': decision['result']['alpha_selection']['alpha'],
            'source_log': str(path), 'source_log_sha256': hashlib.sha256(raw).hexdigest(),
            'source_decision': str(decision_path),
            'source_decision_sha256': hashlib.sha256(decision_raw).hexdigest(),
            'multiple_time_records': len(elapsed) > 1 or len(rss) > 1 or len(status) > 1,
        }
    record = {
        'schema': 'vcc-existing-decide-resources-v1',
        'created_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'scope': 'Previously launched coordinator jobs; zero new evaluations by this collector',
        'runner_log_sha256': hashlib.sha256(log.encode()).hexdigest(),
        'runner_done': True, 'runner_all_seven_exit_zero': True,
        'candidates': rows,
        'collector_elapsed_s': time.monotonic() - start,
        'collector_maxrss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'notes': [
            'Reported runtime starts after context loading; time-v elapsed covers the entire command.',
            'RSS is time-v maximum resident set size, distinct from cgroup memory.peak.',
            'Missing measurements remain UNKNOWN; no sum-of-peaks or current source-PB hash is inferred.',
            'Existing successful job observations do not authorize future heavy jobs.',
        ],
    }
    with output.open('x') as handle:
        json.dump(record, handle, indent=2, ensure_ascii=False, allow_nan=False)
        handle.write('\n')
    with (HERE / 'WORK_LOG.jsonl').open('a') as handle:
        handle.write(json.dumps({
            'at_utc': record['created_utc'], 'action': 'Collect existing completed decide resources',
            'output': str(output), 'elapsed_s': record['collector_elapsed_s'],
            'maxrss_kib': record['collector_maxrss_kib'],
            'new_heavy_jobs': 0, 'safe_mutations': 0, 'submissions': 0,
        }) + '\n')
    print(json.dumps({'status': 'PASS', 'path': str(output),
                      'candidates': {n: {k: v[k] for k in ('elapsed', 'max_rss_kib', 'exit_status', 'persisted_verdict', 'selected_val_alpha')} for n, v in rows.items()},
                      'collector_maxrss_kib': record['collector_maxrss_kib']}))


if __name__ == '__main__':
    main()
