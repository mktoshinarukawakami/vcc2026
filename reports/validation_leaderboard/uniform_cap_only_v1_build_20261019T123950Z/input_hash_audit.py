"""Read-only serial SHA audit. Does not import VCC/auth or read credentials."""
from __future__ import annotations

import hashlib
import json
import resource
import time
from datetime import datetime, timezone
from pathlib import Path

REPORT = Path(__file__).resolve().parent
LOCK = Path('/home/user/vcc_item2/baselines/toki315/baseline_artifacts.lock.json')
EXPECTED_LOCK = '948448d88aa3b7672a1698ba9a37bd995b7aae3bd78afff9b40642f1b92ea0fc'
CHUNK = 8 * 1024 * 1024


def sha_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as stream:
        while data := stream.read(CHUNK):
            h.update(data)
    return h.hexdigest()


def main() -> int:
    started = time.monotonic()
    lock_hash = sha_file(LOCK)
    if lock_hash != EXPECTED_LOCK:
        raise RuntimeError('STOP: baseline lock hash mismatch')
    lock = json.loads(LOCK.read_text())
    objects: dict[str, dict] = {}

    def visit(value, location='lock'):
        if isinstance(value, dict):
            if 'path' in value and 'sha256' in value:
                path = value['path']
                expected = {'sha256': value['sha256'], 'bytes': value['bytes']}
                if path in objects:
                    assert all(objects[path][k] == v for k, v in expected.items())
                    objects[path]['references'].append(location)
                else:
                    objects[path] = {**expected, 'references': [location]}
            for k, child in value.items():
                visit(child, f'{location}.{k}')
        elif isinstance(value, list):
            for i, child in enumerate(value):
                visit(child, f'{location}[{i}]')

    visit(lock)
    assert len(objects) == 31
    results = []
    for index, (name, expected) in enumerate(objects.items(), 1):
        before = time.monotonic()
        path = Path(name)
        result = {'path': name, 'expected': expected}
        try:
            stat0 = path.stat()
            actual_hash = sha_file(path)
            stat1 = path.stat()
            result.update(actual_sha256=actual_hash, actual_bytes=stat1.st_size,
                          stable_during_read=(stat0.st_ino, stat0.st_size, stat0.st_mtime_ns)
                          == (stat1.st_ino, stat1.st_size, stat1.st_mtime_ns))
            result['pass'] = (result['stable_during_read']
                              and actual_hash == expected['sha256']
                              and stat1.st_size == expected['bytes'])
        except OSError as exc:
            result.update(error=type(exc).__name__, pass_=False)
            result['pass'] = False
        result['elapsed_s'] = time.monotonic() - before
        results.append(result)
        print(f"{index}/{len(objects)} {'PASS' if result['pass'] else 'FAIL'} "
              f"{path.name} {result['elapsed_s']:.3f}s", flush=True)

    # These immutable, small provenance records were identified in the Item1/Item2 audits.
    extra_expected = {
        '/home/user/vcc_item2/reports/item2_neighbor_cap_diff.json': 'ec892fff9480188e11270e1209cb08f1a969e1189de7932c5a9213f5e76b5445',
        '/home/user/vcc_item2/reports/item2_neighbor_cap_entries.tsv': 'a99b85bdd5423a12abe5ca65de72cd066a725ffee60da4ad58568c8db8fee3b9',
        '/home/user/vcc_item2/reports/final_source_coverage.tsv': 'dc4872e99d9ad488b40d6ec1b0f4c31058b074f7e694bf4d4da3588cb0510b3d',
        '/home/user/vcc_item2/reports/final_context_targets.tsv': 'f946814a31796e80046a28bd5ca131d9c1fd44a646b761729461ac5925dbc730',
        '/home/user/vcc/data/interim/production_runs/item1_full_compat/seed_map.tsv': '42e029b827f82782ed00b60d04575d9a4b4c9b86ffb951eb726aa9d722ad9ced',
        '/home/user/vcc/data/interim/production_runs/item1_full_compat/rows.json': 'b20ab3deb08a4cf3d6d7da1489a8611d3dc210486eb3a97a627eec2fb8c5a982',
        '/home/user/vcc_item2/reports/final_spec/item1_full_render_compat.json': '8240de43329aad28dd36d8260c0b954612eac7800f9805587d5d1f9d2ab7be20',
        '/home/user/vcc_item2/reports/final_spec/item1_full_render_block_hashes.tsv': '99d52cda33688e64687fd5ee2a908b65fdbcf6cdf55a237a2f63600f16b35943',
    }
    extras = []
    for name, expected in extra_expected.items():
        actual = sha_file(Path(name))
        extras.append({'path': name, 'expected_sha256': expected,
                       'actual_sha256': actual, 'pass': actual == expected})

    passed = all(x['pass'] for x in results + extras)
    audit = {
        'status': 'PASS' if passed else 'STOP_INPUT_HASH_MISMATCH',
        'checked_utc': datetime.now(timezone.utc).isoformat(),
        'baseline_lock_path': str(LOCK), 'baseline_lock_sha256': lock_hash,
        'unique_baseline_lock_objects': len(results),
        'passed_baseline_objects': sum(x['pass'] for x in results),
        'objects': results, 'extra_provenance': extras,
        'parent_semantic_sha256': lock['toki315_semantic_sha256'],
        'semantic_evidence': 'Fresh full parent byte SHA matched lock; semantic value is from the separately SHA-verified historical Item1 full compatibility audit. No fresh semantic scan performed.',
        'diagnostic_only': 'Raw PB files and raw builder sources were checksum-read solely to verify the complete lock. They are not candidate render inputs.',
        'bytes_hashed_baseline': sum(x.get('actual_bytes', 0) for x in results),
        'elapsed_s': time.monotonic() - started,
        'maxrss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'credentials_read': 0, 'network_requests': 0, 'data_mutations': 0,
    }
    with (REPORT / 'INPUT_HASH_AUDIT.json').open('x') as stream:
        json.dump(audit, stream, indent=2)
        stream.write('\n')
    print(f"AUDIT {audit['status']} {len(results)} lock objects; "
          f"{audit['elapsed_s']:.3f}s; RSS {audit['maxrss_kib']}KiB", flush=True)
    return 0 if passed else 1


if __name__ == '__main__':
    raise SystemExit(main())
