"""Bounded read-only support check for missing output changes; no model execution."""
from pathlib import Path
import datetime as dt
import hashlib
import importlib.util
import json
import resource
import time

HERE = Path(__file__).resolve().parent
BUILD = HERE.parent.parent
UNIT = 'uniform-cap-only-v1-control-support-20261020t012800-c3d0.scope'
OUT = HERE / 'control_support_03'
GUARD = BUILD / 'render_readiness/scope_guard.py'
GUARD_SHA = '02bd66d2aa6a1790aadb3c61fd00a4acff4b6d0b980add4a91ce2923ecac58b9'
RUN = Path('/home/user/vcc/worktrees/uniform-cap-only-v1/production_runs/validation_leaderboard/uniform_cap_only_v1')
SPEC_SHA = '561d8babede4e7ca4393c8b89a1ab5835b50be75eb74f7da6420bdbca5072486'


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 2**20), b''):
            h.update(block)
    return h.hexdigest()


def save(name, value):
    path = OUT / name
    with path.open('x') as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2, allow_nan=False)
        handle.write('\n')
    path.chmod(0o444)


def main():
    import h5py
    import numpy as np
    start = time.monotonic()
    OUT.mkdir(exist_ok=False)
    assert sha(GUARD) == GUARD_SHA, 'guard source hash'
    spec = importlib.util.spec_from_file_location('control_support_limits', GUARD)
    guard = importlib.util.module_from_spec(spec); spec.loader.exec_module(guard)
    cg = [r.split('::', 1)[1] for r in Path('/proc/self/cgroup').read_text().splitlines() if r.startswith('0::')]
    assert len(cg) == 1 and Path(cg[0]).name == UNIT, 'actual own scope identity'
    effective, ancestors = guard.effective_limits(Path('/sys/fs/cgroup') / cg[0].lstrip('/'), Path('/sys/fs/cgroup'))
    assert effective['memory.max'] == 6 * 2**30 and effective['memory.swap.max'] == 2 * 2**30, 'effective6G2G'
    save('SCOPE_GUARD.json', {'unit': UNIT, 'effective': effective, 'ancestors': ancestors})
    assert sha(RUN / 'validation_spec.json') == SPEC_SHA, 'spec bytes'
    contract = json.loads((RUN / 'validation_spec.json').read_text())
    genes = contract['gene_axis']['genes']
    comparison = json.loads((HERE / 'result_01/BLOCK_COMPARISON.json').read_text())
    vector_source = BUILD / 'output_audit/audit_prediction.py'
    assert sha(vector_source) == 'bf8f9fecf24e39287cf831e75aa618f0ef32d8f9859516c9c5daf407ec7c2008', 'vector decoder source'
    decoder_spec = importlib.util.spec_from_file_location('frozen_control_index_decoder', vector_source)
    decoder = importlib.util.module_from_spec(decoder_spec); decoder_spec.loader.exec_module(decoder)
    receipts = []
    for context in ('B', 'C'):
        missing = set(comparison['per_context'][context]['missing_targets'])
        coordinate_path = BUILD / f'coordinate_audit/attempt_01/CHANGED_COORDINATES_{context}.json'
        coordinates = [r for r in json.loads(coordinate_path.read_text()) if r['target'] in missing]
        cs = next(c for c in contract['contexts'] if c['context_id'] == context)
        path = Path(cs['control_file'])
        before = path.stat()
        digest = sha(path)
        assert digest == cs['control_sha256'], 'control file hash'
        wanted = sorted({r['gene_idx'] for r in coordinates})
        assert all(genes[r['gene_idx']] == r['gene'] and r['gene'] != r['target'] for r in coordinates), 'gene/coordinate mapping'
        lookup = np.full(len(genes), -1, dtype=np.int32)
        lookup[wanted] = np.arange(len(wanted), dtype=np.int32)
        totals = np.zeros(len(wanted), dtype=np.int64)
        positive_entries = np.zeros(len(wanted), dtype=np.int64)
        max_chunk_bytes = 0
        with h5py.File(path, 'r') as h:
            var = h['var']; index = var[var.attrs['_index']]
            if isinstance(index, h5py.Group) and index.attrs.get('encoding-type') == 'nullable-string-array':
                assert set(index) == {'mask', 'values'}, 'nullable control index layout'
                mask = index['mask'][:]
                assert mask.shape == (len(genes),) and mask.dtype.kind == 'b' and not np.any(mask), 'no missing control gene names'
                names = decoder._vector(index['values'], len(genes))
            else:
                names = decoder._vector(index, len(genes))
            assert names == genes, 'control gene axis'
            x = h['X']
            assert x.attrs['encoding-type'] == 'csr_matrix', 'CSR controls required'
            shape = list(map(int, x.attrs['shape']))
            assert shape[1] == len(genes), 'control columns'
            for left in range(0, shape[0], 400):
                ptr = x['indptr'][left:min(left+400, shape[0])+1]
                lo, hi = int(ptr[0]), int(ptr[-1])
                idx = x['indices'][lo:hi]; values = x['data'][lo:hi]
                max_chunk_bytes = max(max_chunk_bytes, idx.nbytes + values.nbytes + ptr.nbytes)
                assert np.all(np.isfinite(values)) and np.all(values >= 0) and np.all(values == np.rint(values)), 'nonnegative integer controls'
                assert np.all(idx >= 0) and np.all(idx < len(genes)), 'valid indices'
                selected = lookup[idx]
                mask = selected >= 0
                np.add.at(totals, selected[mask], values[mask].astype(np.int64))
                np.add.at(positive_entries, selected[mask], (values[mask] > 0).astype(np.int64))
        after = path.stat()
        assert all(getattr(before,k) == getattr(after,k) for k in ('st_dev','st_ino','st_size','st_mtime_ns','st_ctime_ns')), 'stable control file'
        support = {g: (int(totals[i]), int(positive_entries[i])) for i,g in enumerate(wanted)}
        for row in coordinates:
            total, positive = support[row['gene_idx']]
            receipts.append(dict(row, context_control_total_umi=total, context_control_positive_entries=positive,
                zero_control_support=total == positive == 0,
                mechanism='VERIFIED_ZERO_CONTROL_SUPPORT' if total == positive == 0 else 'UNKNOWN_OTHER_MECHANISM'))
        save(f'CONTROL_{context}.json', {'path':str(path), 'sha256':digest, 'shape':shape,
            'stable_during_read':True, 'all_counts_finite_nonnegative_integer':True,
            'max_input_CSR_chunk_bytes':max_chunk_bytes, 'targeted_coordinates':[r for r in receipts if r['context']==context]})
    result = {'status':'PASS', 'scope':'read-only zero control-support diagnosis; no emitter/model execution',
        'coordinates':receipts, 'all_missing_targets_have_only_zero_support_changes':
            bool(receipts) and all(r['zero_control_support'] for r in receipts)
            and {(r['context'],r['target']) for r in receipts} ==
                {(c,t) for c in ('B','C') for t in comparison['per_context'][c]['missing_targets']},
        'original_FAIL_preserved':True, 'eligible_for_prep':False,
        'source_sha256':sha(__file__), 'elapsed_s':time.monotonic()-start,
        'maxrss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'checked_utc':dt.datetime.now(dt.timezone.utc).isoformat(), 'auth_calls':0,
        'render_count':0,'prep_count':0,'submit_count':0,'upload_count':0,'safe_changes':0}
    save('CONTROL_SUPPORT_RESULT.json',result)
    print(json.dumps({k:result[k] for k in ('status','all_missing_targets_have_only_zero_support_changes','elapsed_s','maxrss_kib')}))


if __name__ == '__main__':
    main()
