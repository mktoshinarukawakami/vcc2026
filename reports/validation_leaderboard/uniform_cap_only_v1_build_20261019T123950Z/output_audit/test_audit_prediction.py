"""Negative and parity tests using only tiny synthetic H5AD files."""
from __future__ import annotations

import copy
import csv
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import h5py
import numpy as np

import audit_prediction as audit


GENES = ['g0', 'g1', 'g2']
PANELS = [('A', ['t0', 't1']), ('B', ['t0', 't1']), ('C', ['t0', 't1'])]


def write_fixture(path, *, dtype='int32', numeric_index=False, reverse_indices=False):
    """Write a minimal real H5AD encoding; no package or scientific data imports."""
    matrix = np.asarray([[1 + (i % 5), 0, 2] for i in range(12)], dtype=dtype)
    rows, idx, data, ptr = [], [], [], [0]
    for row in matrix:
        columns = np.flatnonzero(row)
        if reverse_indices:
            columns = columns[::-1]
        idx.extend(columns)
        data.extend(row[columns])
        ptr.append(len(idx))
    with h5py.File(path, 'w') as f:
        x = f.create_group('X')
        x.attrs['encoding-type'] = 'csr_matrix'
        x.attrs['encoding-version'] = '0.1.0'
        x.attrs['shape'] = matrix.shape
        x.create_dataset('indptr', data=np.asarray(ptr, dtype=np.int64))
        x.create_dataset('indices', data=np.asarray(idx, dtype=np.int32))
        x.create_dataset('data', data=np.asarray(data, dtype=dtype))
        stype = h5py.string_dtype(encoding='utf-8')
        obs = f.create_group('obs')
        obs.attrs['_index'] = '_index'
        obs.attrs['column-order'] = np.asarray(['target_gene', 'context'], dtype=stype)
        names = ([str(i) for i in range(12)] if numeric_index else
                 [f'{c}_{i}' for c, targets in PANELS for i in range(len(targets) * 2)])
        obs.create_dataset('_index', data=np.asarray(names, dtype=stype))
        tg = obs.create_group('target_gene')
        tg.create_dataset('categories', data=np.asarray(['t0', 't1'], dtype=stype))
        tg.create_dataset('codes', data=np.asarray([0, 0, 1, 1] * 3, dtype=np.int8))
        obs.create_dataset('context', data=np.asarray([c for c, ts in PANELS for t in ts for _ in range(2)], dtype=stype))
        var = f.create_group('var')
        var.attrs['_index'] = '_index'
        var.attrs['column-order'] = np.asarray([], dtype=stype)
        var.create_dataset('_index', data=np.asarray(GENES, dtype=stype))
    return matrix


def reference_semantic(matrix, chunk=4):
    """Independent whole-fixture reference, preserving the historical byte order."""
    h = hashlib.sha256()
    h.update('\n'.join(GENES).encode())
    h.update('\n'.join(f'{t}\t{c}' for c, ts in PANELS for t in ts for _ in range(2)).encode())
    for left in range(0, len(matrix), chunk):
        part = matrix[left:left + chunk]
        lens, idx, data = [], [], []
        for row in part:
            nz = np.flatnonzero(row)
            lens.append(len(nz))
            idx.extend(nz)
            data.extend(row[nz])
        for vals, dtype in ((lens, np.int64), (idx, np.int32), (data, np.int64)):
            h.update(np.asarray(vals, dtype=dtype).tobytes())
    return h.hexdigest()


class ScannerTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='synthetic_output_audit_', dir=Path(__file__).parent)
        self.root = Path(self.tmp.name)
        self.path = self.root / 'prediction.h5ad'
        self.matrix = write_fixture(self.path)

    def tearDown(self):
        self.tmp.cleanup()

    def scan(self, **kwargs):
        return audit.scan_prediction(self.path, GENES, PANELS, block_cells=2, semantic_rows=4, **kwargs)

    def test_historical_chunk_semantic_parity(self):
        result = self.scan()
        self.assertEqual(result['semantic_sha256'], reference_semantic(self.matrix))
        self.assertEqual(result['streaming_max_rows'], 2)
        self.assertEqual(result['stored_entries'], 24)
        self.assertEqual(len(result['blocks']), 6)

    def test_default_6000_semantic_parity(self):
        result = audit.scan_prediction(self.path, GENES, PANELS, block_cells=2)
        self.assertEqual(result['semantic_sha256'], reference_semantic(self.matrix, 6000))

    def test_sorting_indices_preserves_canonical_semantic_and_blocks(self):
        before = self.scan()
        write_fixture(self.path, reverse_indices=True)
        after = self.scan()
        self.assertEqual(before['semantic_sha256'], after['semantic_sha256'])
        self.assertEqual(before['blocks'], after['blocks'])

    def test_semantic_chunking_matters_but_block_hash_does_not(self):
        four = self.scan()
        six = audit.scan_prediction(self.path, GENES, PANELS, block_cells=2, semantic_rows=6)
        self.assertNotEqual(four['semantic_sha256'], six['semantic_sha256'])
        self.assertEqual(four['blocks'], six['blocks'])

    def test_raw_float_dtype_rejected(self):
        write_fixture(self.path, dtype='float32')
        with self.assertRaises(audit.AuditStop):
            self.scan()

    def test_prepped_float_and_numeric_index_semantic_parity(self):
        raw = self.scan()
        write_fixture(self.path, dtype='float32', numeric_index=True)
        prepped = self.scan(allow_exact_float=True, obs_index_mode='numeric')
        self.assertEqual(raw['semantic_sha256'], prepped['semantic_sha256'])
        self.assertEqual(raw['blocks'], prepped['blocks'])
        self.assertNotEqual(raw['obs_names_sha256'], prepped['obs_names_sha256'])

    def test_prepped_options_do_not_relax_raw_default(self):
        write_fixture(self.path, dtype='float32', numeric_index=True)
        with self.assertRaises(audit.AuditStop):
            self.scan()

    def test_numeric_index_requires_exact_full_order(self):
        write_fixture(self.path, dtype='float32', numeric_index=True)
        with h5py.File(self.path, 'r+') as f:
            f['obs/_index'][7] = '6'
        with self.assertRaises(audit.AuditStop):
            self.scan(allow_exact_float=True, obs_index_mode='numeric')

    def test_nan_inf_fractional_prepped_counts_fail(self):
        for value in (float('nan'), float('inf'), 1.25):
            with self.subTest(value=value):
                write_fixture(self.path, dtype='float32', numeric_index=True)
                with h5py.File(self.path, 'r+') as f:
                    f['X/data'][0] = value
                with self.assertRaises(audit.AuditStop):
                    self.scan(allow_exact_float=True, obs_index_mode='numeric')

    def test_negative_and_overcap_stored_count_fail(self):
        for value in (-1, 1000001):
            with self.subTest(value=value):
                write_fixture(self.path)
                with h5py.File(self.path, 'r+') as f:
                    f['X/data'][0] = value
                with self.assertRaises(audit.AuditStop):
                    self.scan()

    def test_cell_sum_overcap_fails_even_if_each_value_bounded(self):
        with h5py.File(self.path, 'r+') as f:
            f['X/data'][0:2] = [600000, 600000]
        with self.assertRaises(audit.AuditStop):
            self.scan()

    def test_cell_sum_exact_cap_passes(self):
        with h5py.File(self.path, 'r+') as f:
            f['X/data'][0:2] = [500000, 500000]
        self.assertEqual(self.scan()['max_counts_per_cell'], 1000000)

    def test_shape_mismatch_fails_before_loading(self):
        with h5py.File(self.path, 'r+') as f:
            f['X'].attrs['shape'] = [360000000000, 3]
        with self.assertRaises(audit.AuditStop):
            self.scan()

    def test_wrong_gene_order_fails(self):
        with h5py.File(self.path, 'r+') as f:
            f['var/_index'][0] = 'g1'
        with self.assertRaises(audit.AuditStop):
            self.scan()

    def test_target_order_and_category_missing_fail(self):
        for replacement in (1, -1):
            write_fixture(self.path)
            with h5py.File(self.path, 'r+') as f:
                f['obs/target_gene/codes'][0] = replacement
            with self.assertRaises(audit.AuditStop):
                self.scan()

    def test_context_order_fails(self):
        with h5py.File(self.path, 'r+') as f:
            f['obs/context'][0] = 'B'
        with self.assertRaises(audit.AuditStop):
            self.scan()

    def test_cell_order_fails(self):
        with h5py.File(self.path, 'r+') as f:
            f['obs/_index'][0] = 'A_1'
        with self.assertRaises(audit.AuditStop):
            self.scan()

    def test_obs_column_order_fails(self):
        with h5py.File(self.path, 'r+') as f:
            f['obs'].attrs['column-order'] = ['context', 'target_gene']
        with self.assertRaises(audit.AuditStop):
            self.scan()

    def test_bad_indptr_and_index_and_duplicate_fail(self):
        for kind in ('indptr', 'out_of_axis', 'duplicate'):
            write_fixture(self.path)
            with h5py.File(self.path, 'r+') as f:
                if kind == 'indptr':
                    f['X/indptr'][2] = 1
                elif kind == 'out_of_axis':
                    f['X/indices'][0] = 3
                else:
                    f['X/indices'][1] = 0
            with self.subTest(kind=kind), self.assertRaises(audit.AuditStop):
                self.scan()

    def test_invalid_chunk_and_large_block_fail(self):
        for block, chunk in ((401, 6000), (2, 3)):
            with self.assertRaises(audit.AuditStop):
                audit.scan_prediction(self.path, GENES, PANELS, block_cells=block, semantic_rows=chunk)

    def test_exact_scope_pass_and_changed_target_totals(self):
        parent = self.scan()['blocks']
        with h5py.File(self.path, 'r+') as f:
            f['X/data'][8] += 1   # B/t0
            f['X/data'][20] += 1  # C/t1
        candidate = self.scan()['blocks']
        result = audit.compare_blocks(candidate, parent, {'A': [], 'B': ['t0'], 'C': ['t1']})
        self.assertEqual(result['changed_blocks'], 2)
        self.assertEqual(result['unchanged_blocks'], 4)

    def test_extra_or_missing_changed_target_fails(self):
        parent = self.scan()['blocks']
        for actual, allowed in ((0, {'A': [], 'B': ['t0'], 'C': []}),
                                (8, {'A': [], 'B': [], 'C': []}),
                                (8, {'A': [], 'B': ['t0'], 'C': ['t1']})):
            write_fixture(self.path)
            with h5py.File(self.path, 'r+') as f:
                f['X/data'][actual] += 1
            with self.subTest(actual=actual, allowed=allowed), self.assertRaises(audit.AuditStop):
                audit.compare_blocks(self.scan()['blocks'], parent, allowed)

    def test_parent_order_and_missing_block_fail(self):
        blocks = self.scan()['blocks']
        for bad in (blocks[:-1], list(reversed(blocks))):
            with self.assertRaises(audit.AuditStop):
                audit.compare_blocks(blocks, bad, {'A': [], 'B': [], 'C': []})


def render_fixture(root):
    """Synthetic metadata contract without prediction matrices or real inputs."""
    run, work = root / 'run', root / 'work'
    run.mkdir()
    work.mkdir()
    for rel in audit.STAGE_FILES:
        p = work / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text('synthetic source fixture\n')
    contexts = [(c, [f't{i}' for i in range(300)]) for c in audit.CONTEXTS]
    cfg = dict(canonical_output_cells=400, render=dict(k_collapse=200, pb_amplitude_abs=0.2,
               pb_reference_shrink=0.6), gates=dict(b_over_claim_max=1.0, diffcos_median_min=0.98,
               diffcos_low_max=10))
    profile = dict(seed_policy='legacy_toki315_v0', global_seed=111101, neighbor_policy='uniform_cis_cap_v1',
                   m_initial=copy.deepcopy(audit.M_FIXED), neighbor_measured_reference_context='A',
                   compat_baseline='toki315_20261013')
    spec = dict(profile=profile, adapter={'name': 'validation_abc_adapter'}, contexts=[
        dict(context_id=c, targets=ts, target_list_sha256=audit.joined_sha(ts), control_sha256='control')
        for c, ts in contexts])
    rows = []
    master = np.random.default_rng(111101)
    for c, ts in contexts:
        for i, t in enumerate(ts, 1):
            ipf = (int.from_bytes(hashlib.sha256(f'{c}:{t}'.encode()).digest()[:4], 'little') + 111101) % 2**32
            rows += [dict(context=c, target=t, stage='render_cells', kind='rng_master_draw',
                          value=str(int(master.integers(0, 2**31 - 1)))),
                     dict(context=c, target=t, stage='ipf', kind='seed_for', value=str(ipf)),
                     dict(context=c, target=t, stage='collapse', kind='context_stream_call',
                          value=f"default_rng(111101+1000+ord('{c}'))#{i}")]
    with (run / 'seed_map.tsv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=['context', 'target', 'stage', 'kind', 'value'], delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    row_path = root / 'rows.json'
    row_path.write_text(json.dumps(contexts[0][1]))
    meta = dict(worktree=str(work), spec_sha256='spec', gene_axis_sha256='gene', head='head',
                rows_file_sha256=audit.sha(row_path), render_inputs={},
                legacy_seed_map_file_sha256=audit.sha(run / 'seed_map.tsv'),
                legacy_seed_rows_canonical_json_sha256=hashlib.sha256(json.dumps(rows, sort_keys=True).encode()).hexdigest())
    stage_sha = audit.joined_sha([f'{rel}:{audit.sha(work / rel)}' for rel in sorted(audit.STAGE_FILES)])
    for cs in spec['contexts']:
        c = cs['context_id']
        art = {}
        for side in ('cpm', 'pb'):
            p = root / f'{c}_{side}.npy'
            p.write_bytes(b'fixture-input' + c.encode() + side.encode())
            art.update({f'd_{side}': str(p), f'd_{side}_sha256': audit.sha(p), f'd_{side}_rows': str(row_path)})
        meta['render_inputs'][c] = art
        key = dict(stage='render', spec_sha256='spec', context_id=c, target_list_sha256=cs['target_list_sha256'],
                   gene_axis_sha256='gene', control_sha256='control', cpm_d_sha256=art['d_cpm_sha256'],
                   pb_d_sha256=art['d_pb_sha256'], seed_policy='legacy_toki315_v0', global_seed=111101,
                   neighbor_policy='uniform_cis_cap_v1', m_mode='fixed_explicit_validation_only', m=audit.M_FIXED[c],
                   calibration_artifact_sha256=None, render_config_sha256=hashlib.sha256(audit.canonical_json(cfg['render'])).hexdigest(),
                   git_sha='head', stage_code_sha256=stage_sha, first_n=None)
        (run / f'part_{c}.render_key.json').write_text(json.dumps(dict(key=key,
            render_key_sha256=hashlib.sha256(audit.canonical_json(key)).hexdigest())))
        final = dict(m=audit.M_FIXED[c], n_targets=300, collapse_pb_max_diff=0, negative_counts=0,
                     B=0.95, claim=1.0, b_over_claim=0.95, diffcos_median=0.99, diffcos_n_low=0)
        (run / f'part_{c}.metrics.json').write_text(json.dumps(dict(final=final, history=[dict(final, phase='final')],
            m_mode='fixed_explicit_validation_only', calibration_artifact_sha256=None)))
    return meta, spec, cfg, run, contexts


class MetadataTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='synthetic_render_contract_', dir=Path(__file__).parent)
        self.root = Path(self.tmp.name)
        self.args = render_fixture(self.root)

    def tearDown(self):
        self.tmp.cleanup()

    def test_fixed_m_and_seeds_pass_without_calibration(self):
        result = audit.verify_render_metadata(*self.args)
        self.assertEqual(result['status'], 'PASS')
        self.assertEqual(result['seed_rows'], 2700)
        self.assertTrue(result['pb_input_and_amplitude_fixed'])

    def test_seed_file_change_rejected(self):
        (self.args[3] / 'seed_map.tsv').write_text('changed\n')
        with self.assertRaises(audit.AuditStop):
            audit.verify_render_metadata(*self.args)

    def test_independent_seed_reconstruction_rejects_wrong_seed_and_order(self):
        with (self.args[3] / 'seed_map.tsv').open() as f:
            rows = list(csv.DictReader(f, delimiter='\t'))
        for altered in (list(reversed(rows)), [dict(rows[0], value='0')] + rows[1:]):
            with self.assertRaises(audit.AuditStop):
                audit.verify_seed_rows(altered, self.args[-1])

    def test_m_profile_mutation_rejected(self):
        self.args[1]['profile']['m_initial']['B'] = 1.596
        with self.assertRaises(audit.AuditStop):
            audit.verify_render_metadata(*self.args)

    def test_input_pb_change_rejected(self):
        Path(self.args[0]['render_inputs']['A']['d_pb']).write_bytes(b'changed')
        with self.assertRaises(audit.AuditStop):
            audit.verify_render_metadata(*self.args)

    def test_amplitude_and_collapse_changes_rejected(self):
        for key, val in (('pb_amplitude_abs', 0.21), ('k_collapse', 100)):
            cfg = copy.deepcopy(self.args[2])
            cfg['render'][key] = val
            with self.assertRaises(audit.AuditStop):
                audit.verify_render_metadata(self.args[0], self.args[1], cfg, *self.args[3:])

    def test_render_key_change_rejected_even_with_valid_reseal(self):
        path = self.args[3] / 'part_A.render_key.json'
        obj = json.loads(path.read_text())
        obj['key']['m'] = 1.6
        obj['render_key_sha256'] = hashlib.sha256(audit.canonical_json(obj['key'])).hexdigest()
        path.write_text(json.dumps(obj))
        with self.assertRaises(audit.AuditStop):
            audit.verify_render_metadata(*self.args)

    def test_calibration_artifact_rejected(self):
        (self.args[3] / 'calibration_A.json').write_text('{}')
        with self.assertRaises(audit.AuditStop):
            audit.verify_render_metadata(*self.args)

    def test_metrics_gate_and_multiple_history_rejected(self):
        path = self.args[3] / 'part_A.metrics.json'
        original = json.loads(path.read_text())
        cases = []
        for k, v in (('m', 1.6), ('negative_counts', 1), ('b_over_claim', 1.1),
                     ('B', float('nan')), ('diffcos_median', 0.97), ('diffcos_n_low', 11)):
            obj = copy.deepcopy(original)
            obj['final'][k] = v
            obj['history'] = [dict(obj['final'], phase='final')]
            cases.append(obj)
        obj = copy.deepcopy(original)
        obj['history'].append(dict(obj['final'], phase='calibration'))
        cases.append(obj)
        for obj in cases:
            path.write_text(json.dumps(obj))
            with self.subTest(obj=obj), self.assertRaises(audit.AuditStop):
                audit.verify_render_metadata(*self.args)


if __name__ == '__main__':
    unittest.main(verbosity=2)
