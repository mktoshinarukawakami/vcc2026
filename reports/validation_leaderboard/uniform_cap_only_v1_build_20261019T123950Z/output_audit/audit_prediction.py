"""Independent, bounded-memory audit for the fresh uniform-cap-only-v1 render.

This module never renders, preps, authenticates, or submits. Production constants
are fixed below; only the low-level scanner accepts small synthetic contracts.
The historical semantic byte stream groups rows in chunks of exactly 6000:
lengths for the chunk, all indices, then all int64 values. Reading each 400-row
block twice reproduces that stream without materialising a 6000-row CSR array.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

BASE = Path('/home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_build_20261019T123950Z')
PLAN = BASE.parent / 'uniform_cap_only_v1_plan.yaml'
PLAN_SHA = '68a2aa03fdda876785e36e3e66ce6c9093ed232c795279f00284e272cfa0f162'
META_SHA = 'e7236bbcb2474df69710520d2e3b79c912a7b85180b23aa0f49c47d1e34f33ff'
PARENT_SHA = 'd02e64934c77ca6340ca725ba1d4ef7fe0196b7b3ea730f33ed155503be001b2'
PARENT_SEMANTIC = '00cdb4f6bfd497c5ecc1e87c243a71ca9384dfe0fd196aba4d8a91fb4e5d054d'
PARENT_REPORT = Path('/home/user/vcc_item2/reports/final_spec/item1_full_render_compat.json')
PARENT_BLOCKS = PARENT_REPORT.with_name('item1_full_render_block_hashes.tsv')
M_FIXED = {'A': 1.54, 'B': 1.595, 'C': 1.6607}
SEMANTIC_ROWS = 6000
BLOCK_CELLS = 400
CONTEXTS = ('A', 'B', 'C')
STAGE_FILES = ['scripts/production/render_contexts.py', 'scripts/build_v11_dualmoment_render.py',
               'scripts/dual_moment_emitter.py', 'scripts/collapse_test_contextA.py',
               'scripts/build_voteagree_punchnorm_and_norm13.py', 'scripts/build_vcc_submission_v4.py',
               'src/vcc2026/production/seeds.py', 'src/vcc2026/production/m_policy.py']


class AuditStop(Exception):
    """A failed audit; callers must never continue to prep after this error."""


def require(condition, message):
    if not condition:
        raise AuditStop(message)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda: f.read(8 * 2**20), b''):
            h.update(b)
    return h.hexdigest()


def canonical_json(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':'), ensure_ascii=False).encode()


def joined_sha(values):
    return hashlib.sha256('\n'.join(values).encode()).hexdigest()


def pinned_json(path, expected):
    require(sha(path) == expected, f'checksum mismatch: {path}')
    return json.loads(Path(path).read_text())


def _text(value):
    return value.decode('utf-8') if isinstance(value, bytes) else str(value)


def _vector(node, expected_length):
    """Read an H5AD string/category vector. No missing category is accepted."""
    import h5py
    import numpy as np
    if isinstance(node, h5py.Dataset):
        require(node.ndim == 1 and len(node) == expected_length, 'metadata vector length')
        require(node.dtype.kind in ('O', 'S', 'U'), 'metadata vector must contain strings')
        return [_text(v) for v in node[:]]
    require(isinstance(node, h5py.Group) and set(node.keys()) == {'codes', 'categories'},
            'unsupported metadata encoding')
    require(node['codes'].ndim == 1 and len(node['codes']) == expected_length,
            'categorical metadata length')
    require(node['codes'].dtype.kind in ('i', 'u'), 'categorical codes must be integers')
    categories = [_text(v) for v in node['categories'][:]]
    require(len(categories) == len(set(categories)), 'duplicate categorical labels')
    codes = np.asarray(node['codes'][:], dtype=np.int64)
    require(bool(np.all((codes >= 0) & (codes < len(categories)))), 'missing/invalid category code')
    return [categories[int(code)] for code in codes]


def _canonical_block(x, start, end, n_genes, max_cell, allow_exact_float=False):
    """Return canonical CSR arrays for at most400 rows; stop on corrupt CSR."""
    import numpy as np
    ptr = np.asarray(x['indptr'][start:end + 1], dtype=np.int64)
    require(len(ptr) == end - start + 1 and bool(np.all(ptr[1:] >= ptr[:-1])), 'bad CSR indptr')
    left, right = int(ptr[0]), int(ptr[-1])
    require(0 <= left <= right <= len(x['data']), 'CSR segment out of bounds')
    lens = np.diff(ptr).astype(np.int64)
    require(bool(np.all(lens <= n_genes)), 'CSR row contains too many stored entries')
    require(right - left <= (end - start) * n_genes, 'CSR block size exceeds dense bound')
    raw_indices = np.asarray(x['indices'][left:right])
    require(raw_indices.dtype.kind in ('i', 'u'), 'CSR indices must be integers')
    require(bool(np.all((raw_indices >= 0) & (raw_indices < n_genes))), 'CSR gene index out of bounds')
    idx = raw_indices.astype(np.int32)
    del raw_indices
    raw = np.asarray(x['data'][left:right])
    require(raw.dtype.kind in ('i', 'u') or (allow_exact_float and raw.dtype.kind == 'f'),
            'X must have integer dtype (float/NaN/Inf is rejected)')
    if raw.dtype.kind == 'f':
        require(bool(np.all(np.isfinite(raw))), 'nonfinite count')
        require(bool(np.all(raw == np.rint(raw))), 'noninteger count value')
    require(bool(np.all(raw >= 0)), 'negative count')
    require(bool(np.all(raw <= max_cell)), 'stored count exceeds per-cell maximum')
    di = raw.astype(np.int64)
    del raw
    local = ptr - left
    max_seen = 0
    for r in range(end - start):
        a, b = int(local[r]), int(local[r + 1])
        if b - a > 1 and not bool(np.all(idx[a + 1:b] > idx[a:b - 1])):
            order = np.argsort(idx[a:b], kind='stable')
            idx[a:b], di[a:b] = idx[a:b][order], di[a:b][order]
            require(bool(np.all(idx[a + 1:b] > idx[a:b - 1])), 'duplicate CSR coordinate')
        total = int(di[a:b].sum(dtype=np.int64))
        require(total <= max_cell, 'per-cell total exceeds maximum')
        max_seen = max(max_seen, total)
    return lens, idx, di, max_seen


def scan_prediction(path, genes, context_targets, *, block_cells=BLOCK_CELLS,
                    semantic_rows=SEMANTIC_ROWS, max_cell=1000000,
                    allow_exact_float=False, obs_index_mode='context'):
    """Scan only the given fixture/file. Production CLI supplies the frozen spec.

    Small block/chunk arguments are for synthetic tests only. The production
    wrapper always requires400 cells,6000 semantic rows,900 blocks,18533 genes.
    For independent auditing of the installed prep's decompressed payload only,
    allow_exact_float=True accepts finite, exact integer-valued floats, and
    obs_index_mode='numeric' requires the prep's exact0..n-1 string index.
    These options never change the production raw-prediction checker defaults.
    """
    import h5py
    import numpy as np
    require(isinstance(block_cells, int) and 0 < block_cells <= BLOCK_CELLS, 'invalid block bound')
    require(semantic_rows > 0 and semantic_rows % block_cells == 0, 'semantic chunk must divide blocks')
    require(0 < len(genes) <= 18533 and len(genes) == len(set(genes)), 'invalid gene axis')
    require(0 < len(context_targets) <= 3 and len({c for c, _ in context_targets}) == len(context_targets),
            'invalid contexts')
    expected = [(c, t, block_cells) for c, ts in context_targets for t in ts]
    require(len(expected) <= 900 and len({(c, t) for c, t, _ in expected}) == len(expected),
            'duplicate/too many expected blocks')
    n_cells = len(expected) * block_cells
    n_genes = len(genes)
    h = hashlib.sha256()
    h.update('\n'.join(genes).encode())
    blocks = []
    stored = max_seen = 0
    before = Path(path).stat()
    with h5py.File(path, 'r') as f:
        require(isinstance(f['X'], h5py.Group), 'X must be CSR, not dense')
        x = f['X']
        require(_text(x.attrs.get('encoding-type', '')) == 'csr_matrix', 'X must be CSR')
        require(tuple(map(int, x.attrs['shape'])) == (n_cells, n_genes), 'prediction shape mismatch')
        require(set(x.keys()) == {'data', 'indices', 'indptr'}, 'unexpected CSR members')
        require(all(x[k].ndim == 1 for k in x), 'CSR members must be vectors')
        require(x['indptr'].dtype.kind in ('i', 'u'), 'CSR indptr must be integers')
        require(len(x['indptr']) == n_cells + 1 and int(x['indptr'][0]) == 0,
                'CSR indptr length/start mismatch')
        require(int(x['indptr'][-1]) == len(x['data']) == len(x['indices']), 'CSR final offset mismatch')
        require(x['data'].dtype.kind in ('i', 'u') or (allow_exact_float and x['data'].dtype.kind == 'f'),
                'X must have integer dtype')
        obs, var = f['obs'], f['var']
        require([_text(v) for v in obs.attrs.get('column-order', [])] == ['target_gene', 'context'],
                'obs column order changed')
        require(list(var.attrs.get('column-order', [])) == [], 'var columns changed')
        got_genes = _vector(var[_text(var.attrs.get('_index', '_index'))], n_genes)
        require(got_genes == genes, 'gene order changed')
        targets = _vector(obs['target_gene'], n_cells)
        contexts = _vector(obs['context'], n_cells)
        obs_names = _vector(obs[_text(obs.attrs.get('_index', '_index'))], n_cells)
        require(obs_index_mode in ('context', 'numeric'), 'unsupported obs-index contract')
        expected_names = ([f'{c}_{i}' for c, ts in context_targets for i in range(len(ts) * block_cells)]
                          if obs_index_mode == 'context' else [str(i) for i in range(n_cells)])
        require(obs_names == expected_names, 'cell order/obs index changed')
        expected_targets = [t for _, t, n in expected for _ in range(n)]
        expected_contexts = [c for c, _, n in expected for _ in range(n)]
        require(targets == expected_targets and contexts == expected_contexts, 'target/context block order changed')
        layout = '\n'.join(f'{t}\t{c}' for t, c in zip(targets, contexts))
        h.update(layout.encode())
        metadata = dict(shape=[n_cells, n_genes], x_dtype=str(x['data'].dtype),
                        var_names_sha256=joined_sha(got_genes), obs_names_sha256=joined_sha(obs_names),
                        obs_layout_sha256=hashlib.sha256(layout.encode()).hexdigest())
        # Preserve historical6000-row byte grouping without loading6000 rows.
        for chunk_start in range(0, n_cells, semantic_rows):
            chunk_end = min(n_cells, chunk_start + semantic_rows)
            ptr = np.asarray(x['indptr'][chunk_start:chunk_end + 1], dtype=np.int64)
            require(bool(np.all(ptr[1:] >= ptr[:-1])), 'nonmonotone CSR chunk pointers')
            h.update(np.diff(ptr).astype(np.int64).tobytes())
            for start in range(chunk_start, chunk_end, block_cells):
                end = min(n_cells, start + block_cells)
                lens, idx, di, block_max = _canonical_block(x, start, end, n_genes, max_cell, allow_exact_float)
                h.update(idx.tobytes())
                hb = hashlib.sha256()
                hb.update(lens.tobytes())
                hb.update(idx.tobytes())
                hb.update(di.tobytes())
                c, t, n = expected[start // block_cells]
                blocks.append(dict(block=len(blocks), context=c, target=t, rows=n,
                                   sha256=hb.hexdigest(), total=int(di.sum()), nnz=int(len(di))))
                stored += len(di)
                max_seen = max(max_seen, block_max)
                del lens, idx, di
            for start in range(chunk_start, chunk_end, block_cells):
                end = min(n_cells, start + block_cells)
                lens, idx, di, _ = _canonical_block(x, start, end, n_genes, max_cell, allow_exact_float)
                h.update(di.tobytes())
                del lens, idx, di
    after = Path(path).stat()
    require((before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns) ==
            (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns), 'prediction changed during scan')
    return dict(metadata, semantic_sha256=h.hexdigest(), blocks=blocks, stored_entries=stored,
                max_counts_per_cell=max_seen, negative_values=0, non_integer_values=0,
                nan_values=0, inf_values=0, streaming_max_rows=block_cells,
                semantic_chunk_rows=semantic_rows, file_stable_during_scan=True,
                exact_float_counts_allowed=allow_exact_float, obs_index_mode=obs_index_mode)


def compare_blocks(candidate, parent, expected_changed):
    require(len(candidate) == len(parent), 'block count differs from parent')
    changed = {c: [] for c in expected_changed}
    rows = []
    for i, (x, y) in enumerate(zip(candidate, parent)):
        key = (x['context'], x['target'], x['rows'])
        require(key == (y['context'], y['target'], y['rows']), f'parent block order mismatch at{i}')
        equal = x['sha256'] == y['sha256']
        if not equal:
            require(x['context'] in changed, 'unexpected context')
            changed[x['context']].append(x['target'])
        rows.append(dict(x, parent_sha256=y['sha256'], parent_total=y['total'],
                         parent_nnz=y['nnz'], equal=equal))
    require({c: set(ts) for c, ts in changed.items()} ==
            {c: set(ts) for c, ts in expected_changed.items()},
            'changed block target set differs from preregistered D changed-target set')
    require(not changed.get('A'), 'A blocks must all be byte-identical')
    return dict(status='PASS', changed_targets=changed, rows=rows,
                unchanged_blocks=len(rows) - sum(map(len, changed.values())),
                changed_blocks=sum(map(len, changed.values())))


def load_parent_blocks(path, expected_sha):
    require(sha(path) == expected_sha, 'parent block table SHA mismatch')
    with Path(path).open(newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    out = []
    for i, r in enumerate(rows):
        require(int(r['block']) == i and r['context'] == r['base_context']
                and r['target'] == r['base_target'] and r['rows'] == r['base_rows']
                and r['sha256'] == r['base_sha256'] and r['total'] == r['base_total']
                and r['nnz'] == r['base_nnz']
                and all(r[k] == 'True' for k in ('key_equal', 'sha_equal', 'total_equal')),
                'historical parent block record was not an exact compatibility PASS')
        out.append(dict(context=r['base_context'], target=r['base_target'], rows=int(r['base_rows']),
                        sha256=r['base_sha256'], total=int(r['base_total']), nnz=int(r['base_nnz'])))
    return out


def verify_seed_rows(rows, context_targets):
    import numpy as np
    expected = []
    master = np.random.default_rng(111101)
    for c, ts in context_targets:
        for i, t in enumerate(ts, 1):
            ipf = (int.from_bytes(hashlib.sha256(f'{c}:{t}'.encode()).digest()[:4], 'little') + 111101) % 2**32
            expected.extend([
                dict(context=c, target=t, stage='render_cells', kind='rng_master_draw',
                     value=str(int(master.integers(0, 2**31 - 1)))),
                dict(context=c, target=t, stage='ipf', kind='seed_for', value=str(ipf)),
                dict(context=c, target=t, stage='collapse', kind='context_stream_call',
                     value=f"default_rng(111101+1000+ord('{c}'))#{i}")])
    require(rows == expected, 'seed map differs from independent legacy RNG reconstruction')
    return len(rows)


def verify_render_metadata(meta, spec, cfg, run, context_targets):
    """Only input-amplitude proof is claimed for PB; realised CPM/PB may interact."""
    require(spec['profile'] == dict(seed_policy='legacy_toki315_v0', global_seed=111101,
                                  neighbor_policy='uniform_cis_cap_v1', m_initial=M_FIXED,
                                  neighbor_measured_reference_context='A', compat_baseline='toki315_20261013'),
            'profile/fixed m changed')
    require(spec['adapter']['name'] == 'validation_abc_adapter', 'wrong adapter')
    require(cfg['canonical_output_cells'] == 400 and cfg['render']['k_collapse'] == 200
            and cfg['render']['pb_amplitude_abs'] == 0.2 and cfg['render']['pb_reference_shrink'] == 0.6,
            'render amplitude/collapse constants changed')
    require(sha(run / 'seed_map.tsv') == meta['legacy_seed_map_file_sha256'], 'actual seed TSV SHA mismatch')
    with (run / 'seed_map.tsv').open(newline='') as f:
        seeds = list(csv.DictReader(f, delimiter='\t'))
    seed_count = verify_seed_rows(seeds, context_targets)
    require(hashlib.sha256(json.dumps(seeds, sort_keys=True).encode()).hexdigest() ==
            meta['legacy_seed_rows_canonical_json_sha256'], 'seed rows canonical JSON mismatch')
    stage_sha = joined_sha([f'{rel}:{sha(Path(meta["worktree"]) / rel)}' for rel in sorted(STAGE_FILES)])
    metrics = {}
    for cs in spec['contexts']:
        c = cs['context_id']
        art = meta['render_inputs'][c]
        for side in ('cpm', 'pb'):
            require(sha(art[f'd_{side}']) == art[f'd_{side}_sha256'], f'{c}/{side} input hash changed')
            require(sha(art[f'd_{side}_rows']) == meta['rows_file_sha256'], f'{c}/{side} rows changed')
        wrapper = json.loads((run / f'part_{c}.render_key.json').read_text())
        key = wrapper['key']
        require(hashlib.sha256(canonical_json(key)).hexdigest() == wrapper['render_key_sha256'],
                f'{c} render key seal mismatch')
        expected = dict(stage='render', spec_sha256=meta['spec_sha256'], context_id=c,
                        target_list_sha256=cs['target_list_sha256'], gene_axis_sha256=meta['gene_axis_sha256'],
                        control_sha256=cs['control_sha256'], cpm_d_sha256=art['d_cpm_sha256'],
                        pb_d_sha256=art['d_pb_sha256'], seed_policy='legacy_toki315_v0', global_seed=111101,
                        neighbor_policy='uniform_cis_cap_v1', m_mode='fixed_explicit_validation_only', m=M_FIXED[c],
                        calibration_artifact_sha256=None,
                        render_config_sha256=hashlib.sha256(canonical_json(cfg['render'])).hexdigest(),
                        git_sha=meta['head'], stage_code_sha256=stage_sha, first_n=None)
        require(key == expected, f'{c} render key differs from frozen design')
        met = json.loads((run / f'part_{c}.metrics.json').read_text())
        require(met['m_mode'] == 'fixed_explicit_validation_only' and met['calibration_artifact_sha256'] is None,
                f'{c} calibration mode changed')
        require(len(met['history']) == 1 and dict(met['final'], phase='final') == met['history'][0],
                f'{c} multiple/amplitude calibration renders')
        m = met['final']
        require(m['m'] == M_FIXED[c] and m['n_targets'] == 300 and m['collapse_pb_max_diff'] == 0
                and m['negative_counts'] == 0, f'{c} fixed render metrics mismatch')
        require(all(isinstance(m[k], (int, float)) and not isinstance(m[k], bool) and math.isfinite(m[k])
                    for k in ('B', 'claim', 'b_over_claim', 'diffcos_median', 'diffcos_n_low')),
                f'{c} nonfinite metrics')
        require(m['B'] > 0 and m['claim'] > 0
                and math.isclose(m['B'] / m['claim'], m['b_over_claim'], rel_tol=1e-12)
                and m['b_over_claim'] <= cfg['gates']['b_over_claim_max']
                and m['diffcos_median'] >= cfg['gates']['diffcos_median_min']
                and m['diffcos_n_low'] <= cfg['gates']['diffcos_low_max'], f'{c} existing render gates failed')
        metrics[c] = m
    require(not list(run.glob('calibration_*.json')), 'unexpected calibration artifact')
    return dict(status='PASS', seed_rows=seed_count, seed_map_sha256=sha(run / 'seed_map.tsv'),
                metrics=metrics, pb_input_and_amplitude_fixed=True,
                pb_proof_scope='Frozen downstream PB input hashes, amplitude, seeds, source code and render keys. '
                'This does not assert exact equality of realised bulk counts under changed CPM constraints.')


def audit_production(render_receipt):
    import yaml
    require(sha(PLAN) == PLAN_SHA, 'immutable plan hash mismatch')
    require(PLAN.stat().st_mode & 0o222 == 0, 'plan is not read-only')
    plan = yaml.safe_load(PLAN.read_text())
    require(plan['input_metadata_sha256'] == META_SHA and plan['candidate'] == 'uniform-cap-only-v1', 'wrong plan')
    meta = pinned_json(BASE / 'CANDIDATE_METADATA.json', META_SHA)
    ia = pinned_json(meta['input_hash_audit_path'], meta['input_hash_audit_sha256'])
    require(ia['status'] == 'PASS' and ia['unique_baseline_lock_objects'] == ia['passed_baseline_objects'] == 31
            and len(ia['objects']) == 31 and all(o['pass'] and o['stable_during_read'] for o in ia['objects']),
            'fresh31-object lock audit did not pass')
    parent_objects = [o for o in ia['objects'] if 'lock.toki315_prediction' in o['expected']['references']]
    require(len(parent_objects) == 1 and parent_objects[0]['actual_sha256'] ==
            parent_objects[0]['expected']['sha256'] == PARENT_SHA, 'parent file SHA unbound')
    extra = {r['path']: r for r in ia['extra_provenance']}
    require(all(r['pass'] and r['actual_sha256'] == r['expected_sha256'] for r in extra.values()),
            'historical provenance verification failed')
    historical = pinned_json(PARENT_REPORT, extra[str(PARENT_REPORT)]['actual_sha256'])
    require(historical['verdict'] == 'PASS' and historical['semantic']['new'] ==
            historical['semantic']['baseline_rescan'] == PARENT_SEMANTIC and
            historical['new_prediction']['baseline_file_sha256'] == PARENT_SHA,
            'historical parent evidence not bound to expected prediction')
    parent = load_parent_blocks(PARENT_BLOCKS, extra[str(PARENT_BLOCKS)]['actual_sha256'])
    coordinate = pinned_json(meta['coordinate_audit_path'], meta['coordinate_audit_sha256'])
    require(coordinate['status'] == 'PASS' and coordinate['checksum_evidence']['sha256'] ==
            meta['input_hash_audit_sha256'], 'coordinate audit not bound to root input audit')
    changed = {c: coordinate['per_context'][c]['changed_targets'] for c in CONTEXTS}
    require({c: len(v) for c, v in changed.items()} == {'A': 0, 'B': 91, 'C': 94}, 'unexpected changed-target counts')
    for c in CONTEXTS:
        require(joined_sha(sorted(changed[c])) == plan['expected_changed_targets'][c]['sorted_newline_sha256'],
                f'{c} changed-target seal mismatch')
    worktree, run = Path(meta['worktree']), Path(meta['run_dir'])
    require(run.resolve() == worktree / 'production_runs/validation_leaderboard/uniform_cap_only_v1',
            'wrong candidate output path')
    require(not run.is_symlink() and worktree.resolve() == worktree, 'candidate worktree/output symlink')
    require(sha(meta['spec_path']) == meta['spec_file_sha256'] and sha(meta['artifacts_path']) ==
            meta['artifacts_file_sha256'], 'spec/artifact file hashes changed')
    spec = json.loads(Path(meta['spec_path']).read_text())
    spec_body = {k: v for k, v in spec.items() if k != 'spec_sha256'}
    require(hashlib.sha256(canonical_json(spec_body)).hexdigest() == spec['spec_sha256'] == meta['spec_sha256'],
            'spec seal mismatch')
    require(json.loads(Path(meta['artifacts_path']).read_text()) == meta['render_inputs'], 'art manifest changed')
    require(sha(meta['source_coverage_path']) == meta['source_coverage_sha256'], 'source coverage changed')
    code = {rel: sha(worktree / rel) for rel in meta['code_sha256']}
    require(code == meta['code_sha256'], 'production source/config bytes changed')
    for leaf in meta['input_leaf_references']:
        require(Path(leaf['path']).resolve() == Path(leaf['source']) and sha(leaf['path']) ==
                leaf['source_sha256'], 'legacy science input leaf changed')
    head = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=worktree, capture_output=True, text=True, check=True).stdout.strip()
    dirty = subprocess.run(['git', 'diff', '--name-only', 'HEAD', '--'], cwd=worktree,
                           capture_output=True, text=True, check=True).stdout.strip()
    require(head == meta['head'] and not dirty, 'worktree HEAD/tracked files changed')
    contexts = [(c['context_id'], c['targets']) for c in spec['contexts']]
    require(tuple(c for c, _ in contexts) == CONTEXTS and all(len(ts) == 300 for _, ts in contexts)
            and len(spec['gene_axis']['genes']) == 18533 and all(
                set(c['output_cells']) == set(c['targets']) and set(c['output_cells'].values()) == {400}
                for c in spec['contexts']), 'production dimensions differ from preregistration')
    require(all(joined_sha(ts) == meta['target_list_sha256'] for _, ts in contexts) and
            joined_sha(spec['gene_axis']['genes']) == meta['gene_axis_sha256'], 'target/gene axis mismatch')
    receipt = json.loads(Path(render_receipt).read_text())
    require(receipt.get('rc') == 0 and type(receipt.get('rc')) is int, 'render completion rc!=0 or missing')
    prediction = run / 'prediction.h5ad'
    require(prediction.is_file() and not prediction.is_symlink() and prediction.stat().st_nlink == 1,
            'fresh prediction missing/symlink/hardlink')
    require(prediction.stat().st_mtime_ns > PLAN.stat().st_mtime_ns, 'prediction predates immutable plan')
    require(not any(p.is_file() and any(s in p.name.lower() for s in ('.tmp', 'incomplete', '.part'))
                    for p in run.iterdir()), 'incomplete output file')
    cfg = yaml.safe_load((worktree / 'configs/production.yaml').read_text())
    render = verify_render_metadata(meta, spec, cfg, run, contexts)
    sc = scan_prediction(prediction, spec['gene_axis']['genes'], contexts)
    require(len(sc['blocks']) == 900 and sc['shape'] == [360000, 18533], 'full output contract failed')
    for key in ('var_names_sha256', 'obs_names_sha256', 'obs_layout_sha256'):
        require(sc[key] == historical['baseline'][key], f'parent metadata mismatch:{key}')
    comparison = compare_blocks(sc['blocks'], parent, changed)
    require(comparison['unchanged_blocks'] == 715 and comparison['changed_blocks'] == 185,
            'unexpected changed block counts')
    prediction_sha = sha(prediction)
    require((run / 'prediction.sha256').read_text().strip() == prediction_sha, 'prediction SHA sidecar mismatch')
    per_context_totals = {c: sum(b['total'] for b in sc['blocks'] if b['context'] == c) for c in CONTEXTS}
    return dict(status='PASS', eligible_for_prep=True, candidate='uniform-cap-only-v1', plan_sha256=PLAN_SHA,
                input_metadata_sha256=META_SHA, input_hash_audit_sha256=meta['input_hash_audit_sha256'],
                coordinate_audit_sha256=meta['coordinate_audit_sha256'], worktree=head,
                parent_prediction_sha256=PARENT_SHA, parent_semantic_sha256=PARENT_SEMANTIC,
                parent_hash_evidence='Fresh root31-object SHA audit; historical SHA-pinned semantic/block audit. '
                'The parent prediction was not semantically rescanned by this output checker.',
                prediction=str(prediction), prediction_sha256=prediction_sha,
                render_receipt_sha256=sha(render_receipt), render=render,
                output={k: v for k, v in sc.items() if k != 'blocks'}, block_comparison=comparison,
                total_umi_per_context=per_context_totals,
                future_auth_status='UNKNOWN; no credential/account/quota check performed',
                artifact_status='RENDER_AUDITED_PENDING_PREP', submit_count=0, upload_count=0,
                production_source_sha256=code)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--render-receipt', required=True, type=Path,
                    help='launcher completion JSON containing integer rc=0; no credentials')
    ap.add_argument('--output-dir', required=True, type=Path, help='new directory under output_audit/')
    args = ap.parse_args()
    allowed = BASE / 'output_audit'
    require(args.output_dir.resolve().is_relative_to(allowed.resolve()) and args.output_dir.resolve() != allowed.resolve(),
            'output receipt must be a new child of output_audit')
    args.output_dir.mkdir(parents=True, exist_ok=False)
    t0 = time.monotonic()
    try:
        result = audit_production(args.render_receipt)
    except Exception as e:
        result = dict(status='FAIL', eligible_for_prep=False, failure_type=type(e).__name__,
                      failure=str(e), plan_sha256=PLAN_SHA, submit_count=0, upload_count=0)
    result.update(checked_utc=dt.datetime.now(dt.timezone.utc).isoformat(), elapsed_s=time.monotonic() - t0,
                  maxrss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  auditor_sha256=sha(__file__), credentials_read=0, auth_calls=0,
                  semantic_definition='6000-row chunks; var UTF8, target TAB context UTF8, CSR int64lens/int32idx/int64data')
    (args.output_dir / 'OUTPUT_AUDIT.json').write_text(json.dumps(result, indent=2, ensure_ascii=False) + '\n')
    if result['status'] == 'PASS':
        rows = result['block_comparison']['rows']
        with (args.output_dir / 'BLOCK_AUDIT.tsv').open('w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
            writer.writeheader()
            writer.writerows(rows)
    print(json.dumps({k: result[k] for k in ('status', 'eligible_for_prep', 'elapsed_s', 'maxrss_kib')}))
    return 0 if result['status'] == 'PASS' else 1


if __name__ == '__main__':
    sys.exit(main())
