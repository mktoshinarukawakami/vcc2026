"""Install the two authorized reports, remove the authorized disposable cache.

Run only after reviewing completed staged reports. The only writes outside the
main report directory are the exact two requested outputs and cache removal.
"""
from pathlib import Path
import argparse
import datetime
import hashlib
import json
import os
import resource
import shutil
import stat
import subprocess
import time
HERE = Path(__file__).resolve().parent
SAFE = Path('/home/user/vcc_mock_rehearsal')
ROOT = SAFE / 'reports/multi_agent_scoreup/round_02_020_sprint'
A2 = ROOT / 'A2_linear'
EXPECTED = {ROOT / 'A4_sealed/split_manifest.json': '22a4950e50a282fd0e018384212621f3293d69add5606bad3301571e3929ad60', A2 / 'selection_frozen.json': 'ed3536db9c8de8e082757c8e59edb1a511027826be467d86b1eb2b3f089b3de4', A2 / 'grid_v1a.json': '63758c57d78823c67109f78119240b8ae09131d48dc9e48207edd0fc20ae4576', SAFE / 'reports/multi_agent/round1/evidence_pack/production-valcheck-v1/MANIFEST.json': '41537e38a53414a1ef6facc0617065a0f8bc78fc0cbf305af22ac7068cdcd476', SAFE / 'reports/multi_agent/round1/evidence_pack/production-valcheck-v1/result/production_valcheck_v1_plan.yaml': '633e07af51db2f3cef5347120929480553fecebf45c3c154fecb0f4cf2bf3428'}

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def no_active_decide():
    for proc in Path('/proc').iterdir():
        if not proc.name.isdigit():
            continue
        try:
            args = (proc / 'cmdline').read_bytes().split(b'\x00')
            names = {Path(s.decode(errors='replace')).name for s in args if s}
            if names & {'a2_sealed.py', 'run_decide.sh'}:
                raise RuntimeError(f'Refusing cache removal: decide still active, pid={proc.name}')
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue

def frozen_check():
    values = {str(path): sha(path) for path in EXPECTED}
    if not all((values[str(path)] == expected for path, expected in EXPECTED.items())):
        raise RuntimeError(values)
    return values

def exclusive_json(path, value):
    with path.open('x') as f:
        json.dump(value, f, indent=2, ensure_ascii=False, allow_nan=False)
        f.write('\n')

def git_check():
    env = dict(os.environ, GIT_OPTIONAL_LOCKS='0')
    head = subprocess.check_output(['git', '-C', str(SAFE), 'rev-parse', 'HEAD'], env=env, text=True).strip()
    diff = subprocess.check_output(['git', '-C', str(SAFE), 'diff', '--no-ext-diff', '--name-only', 'HEAD'], env=env, text=True).splitlines()
    if not (head == '2745444872fc8f68910bd55a35364b4f925f84bf' and (not diff)):
        raise RuntimeError((head, diff))
    return {'head': head, 'tracked_diff': diff}

def main():
    start = time.monotonic()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', type=Path, required=True)
    args = parser.parse_args()
    stage = args.stage.resolve()
    if not (stage.parent == HERE and stage.is_dir()):
        raise RuntimeError('Required report invariant failed')
    cleanup_record = HERE / 'CACHE_CLEANUP_RECORD.json'
    verify_record = HERE / 'FINAL_VERIFICATION.json'
    if not (not cleanup_record.exists() and (not verify_record.exists())):
        raise RuntimeError('Required report invariant failed')
    expected_names = ('SEALED_RESULTS.md', 'sealed_results.json')
    if not all(((stage / name).is_file() for name in expected_names)):
        raise RuntimeError('Required report invariant failed')
    if not not any(((A2 / name).exists() for name in expected_names)):
        raise RuntimeError('Refusing existing destination overwrite')
    summary = json.loads((stage / 'sealed_results.json').read_text())
    if not len(summary['decisions']) == 7:
        raise RuntimeError('Required report invariant failed')
    if not 'DECIDE DONE' in (A2 / 'work/logs/decide.log').read_text():
        raise RuntimeError('Required report invariant failed')
    no_active_decide()
    before = frozen_check()
    git_before = git_check()
    cache = A2 / '_tmp_uncompressed'
    if not (cache.resolve() == cache and cache.is_dir() and (not cache.is_symlink())):
        raise RuntimeError('Required report invariant failed')
    entries = [cache] + list(cache.rglob('*'))
    stats = [p.lstat() for p in entries]
    if not all((stat.S_ISREG(s.st_mode) or stat.S_ISDIR(s.st_mode) for s in stats)):
        raise RuntimeError('Unexpected cache entry type')
    apparent = sum((s.st_size for s in stats))
    allocated = sum((s.st_blocks * 512 for s in stats))
    if not (len(entries) > 1 and all((p.suffix in ('.npz', '.json') or p.is_dir() for p in entries))):
        raise RuntimeError('Unexpected disposable-cache contents')
    manifest = json.loads((ROOT / 'A4_sealed/split_manifest.json').read_text())
    selection = json.loads((A2 / 'selection_frozen.json').read_text())
    code_checks = {str(ROOT / 'A4_sealed' / rel): sha(ROOT / 'A4_sealed' / rel) == expected for rel, expected in manifest['code_sha256'].items()}
    code_checks.update({str(A2 / rel): sha(A2 / rel) == expected for rel, expected in selection['code_sha256'].items()})
    if not all(code_checks.values()):
        raise RuntimeError('Required report invariant failed')
    installed = {}
    for name in expected_names:
        content = (stage / name).read_bytes()
        with (A2 / name).open('xb') as f:
            f.write(content)
        if not sha(A2 / name) == sha(stage / name):
            raise RuntimeError('Required report invariant failed')
        installed[name] = {'destination': str(A2 / name), 'bytes': len(content), 'sha256': sha(A2 / name)}
    shutil.rmtree(cache)
    if not not cache.exists():
        raise RuntimeError('Required report invariant failed')
    cleaned = {'at_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'status': 'REMOVED_AUTHORIZED_TEMP_CACHE', 'path': str(cache), 'apparent_bytes': apparent, 'allocated_bytes': allocated, 'entries_removed': len(entries), 'regenerable': True, 'permission_source': 'User task1 explicitly permits removal after collection', 'source_pb_removed': False, 'reports_installed_before_removal': installed}
    exclusive_json(cleanup_record, cleaned)
    manifest = json.loads((ROOT / 'A4_sealed/split_manifest.json').read_text())
    selection = json.loads((A2 / 'selection_frozen.json').read_text())
    code_checks = {str(ROOT / 'A4_sealed' / rel): sha(ROOT / 'A4_sealed' / rel) == expected for rel, expected in manifest['code_sha256'].items()}
    code_checks.update({str(A2 / rel): sha(A2 / rel) == expected for rel, expected in selection['code_sha256'].items()})
    if not all(code_checks.values()):
        raise RuntimeError('Required report invariant failed')
    after = frozen_check()
    if not before == after:
        raise RuntimeError('Required report invariant failed')
    git_after = git_check()
    verified = {'at_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'status': 'PASS', 'frozen_sha256_before': before, 'frozen_sha256_after': after, 'code_hash_matches': code_checks, 'git_before': git_before, 'git_after': git_after, 'installed_reports': installed, 'cleanup_record': str(cleanup_record), 'new_evaluations': 0, 'safe_production_changes': 0, 'authorized_report_files_added': 2, 'authorized_temp_cache_removed': 1, 'new_submissions': 0, 'elapsed_s': time.monotonic() - start, 'maxrss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, 'limits': 'Large original data/artifact hashes not recalculated; no exhaustive audit of external actors.'}
    exclusive_json(verify_record, verified)
    with (HERE / 'WORK_LOG.jsonl').open('a') as f:
        f.write(json.dumps(verified, ensure_ascii=False) + '\n')
    print(json.dumps({'status': 'PASS', 'cache_apparent_bytes_removed': apparent, 'cache_allocated_bytes_removed': allocated, 'installed': installed, 'verification': str(verify_record), 'maxrss_kib': verified['maxrss_kib']}))
if __name__ == '__main__':
    main()
