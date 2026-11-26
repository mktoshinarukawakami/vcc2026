"""Tiny synthetic archives only; no real artifact, auth, or heavy job."""
from __future__ import annotations

import copy
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import types
import unittest
from unittest import mock

import h5py
import numpy as np

import audit_vcc_v2 as av


ZSTD = av.load_zstandard()
GENES = ['g0', 'g1', 'g2']
PANELS = [('A', ['t0', 't1']), ('B', ['t0', 't1']), ('C', ['t0', 't1'])]


def mini_h5ad(path, *, numeric=False, floating=False):
    dtype = np.float32 if floating else np.int32
    st = h5py.string_dtype(encoding='utf-8')
    with h5py.File(path, 'w') as f:
        x = f.create_group('X')
        x.attrs['shape'] = [12, 3]
        x.attrs['encoding-type'] = 'csr_matrix'
        x.create_dataset('data', data=np.asarray([1, 2] * 12, dtype=dtype))
        x.create_dataset('indices', data=np.asarray([0, 2] * 12, dtype=np.int32))
        x.create_dataset('indptr', data=np.arange(0, 25, 2, dtype=np.int64))
        obs = f.create_group('obs')
        obs.attrs['_index'] = '_index'
        obs.attrs['column-order'] = np.asarray(['target_gene', 'context'], dtype=st)
        names = [str(i) for i in range(12)] if numeric else [f'{c}_{i}' for c, ts in PANELS for i in range(len(ts) * 2)]
        obs.create_dataset('_index', data=np.asarray(names, dtype=st))
        obs.create_dataset('target_gene', data=np.asarray([t for c, ts in PANELS for t in ts for _ in range(2)], dtype=st))
        obs.create_dataset('context', data=np.asarray([c for c, ts in PANELS for t in ts for _ in range(2)], dtype=st))
        var = f.create_group('var')
        var.attrs['_index'] = '_index'
        var.attrs['column-order'] = np.asarray([], dtype=st)
        var.create_dataset('_index', data=np.asarray(GENES, dtype=st))
        for name in ('uns', 'layers', 'obsm', 'obsp', 'varm', 'varp'):
            f.create_group(name)


def add_member(tar, name, data=b'x', *, kind=tarfile.REGTYPE, pax=None):
    info = tarfile.TarInfo(name)
    info.size = len(data)
    info.type = kind
    if kind in (tarfile.LNKTYPE, tarfile.SYMTYPE):
        info.linkname = 'outside'
    info.pax_headers = pax or {}
    tar.addfile(info, io.BytesIO(data) if kind == tarfile.REGTYPE else None)


def archive(path, data, *, meta=None, extra=None, compressed=None, order=None):
    meta = {'schema': 1, 'nnz': 24, 'n_obs': 12, 'n_vars': 3, 'cli_version': '0.2.0'} if meta is None else meta
    payloads = {'meta.json': json.dumps(meta).encode(), 'pred.h5ad.zst':
                ZSTD.ZstdCompressor(level=3).compress(data) if compressed is None else compressed}
    with tarfile.open(path, 'w') as tar:
        for name in order or ['meta.json', 'pred.h5ad.zst']:
            add_member(tar, name, payloads[name])
        if extra:
            add_member(tar, **extra)
    return meta


class ArchiveTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='synthetic_vcc_', dir=Path(__file__).parent)
        self.root = Path(self.tmp.name)
        self.vcc, self.out = self.root / 'fixture.vcc', self.root / 'decoded.h5ad'

    def tearDown(self):
        self.tmp.cleanup()

    def decode(self, **kwargs):
        return av.decode_archive(self.vcc, self.out, ceiling=kwargs.pop('ceiling', 100000),
                                 zstd_module=ZSTD, **kwargs)

    def test_valid_archive_decodes_and_hashes(self):
        data = b'tiny synthetic payload' * 100
        meta = archive(self.vcc, data)
        result = self.decode()
        self.assertEqual(self.out.read_bytes(), data)
        self.assertEqual(result['metadata'], meta)
        self.assertEqual(result['decoded_file_sha256'], hashlib.sha256(data).hexdigest())
        self.assertEqual(result['decoded_bytes'], len(data))

    def test_member_order_does_not_matter(self):
        archive(self.vcc, b'tiny', order=['pred.h5ad.zst', 'meta.json'])
        self.decode()
        self.assertEqual(self.out.read_bytes(), b'tiny')

    def test_duplicate_and_traversal_and_extra_members_rejected(self):
        for name in ('meta.json', '../outside', '/absolute', './meta.json', 'finalDEF.json'):
            archive(self.vcc, b'tiny', extra={'name': name})
            with self.subTest(name=name), self.assertRaises(av.ArtifactStop):
                self.decode()
            self.assertFalse((self.root.parent / 'outside').exists())

    def test_symlink_hardlink_and_directory_rejected(self):
        for kind in (tarfile.SYMTYPE, tarfile.LNKTYPE, tarfile.DIRTYPE):
            with tarfile.open(self.vcc, 'w') as tar:
                add_member(tar, 'meta.json', b'{}')
                add_member(tar, 'pred.h5ad.zst', kind=kind)
            with self.subTest(kind=kind), self.assertRaises(av.ArtifactStop):
                self.decode()

    def test_missing_payload_rejected(self):
        with tarfile.open(self.vcc, 'w') as tar:
            add_member(tar, 'meta.json', b'{}')
        with self.assertRaises(av.ArtifactStop):
            self.decode()

    def test_extended_and_oversized_metadata_rejected(self):
        for extra in (False, True):
            with tarfile.open(self.vcc, 'w') as tar:
                add_member(tar, 'meta.json', b'x' * (av.META_LIMIT + 1) if extra else b'{}',
                           pax=None if extra else {'comment': 'unapproved metadata'})
                add_member(tar, 'pred.h5ad.zst', ZSTD.ZstdCompressor().compress(b'tiny'))
            with self.subTest(extra=extra), self.assertRaises(av.ArtifactStop):
                self.decode()

    def test_nonzero_tar_tail_and_missing_end_markers_rejected(self):
        for tail in ('extra', 'missing'):
            archive(self.vcc, b'tiny')
            if tail == 'extra':
                with self.vcc.open('ab') as f:
                    f.write(b'unapproved appended payload')
            else:
                with self.vcc.open('r+b') as f:
                    f.truncate(2048)
            with self.subTest(tail=tail), self.assertRaises((av.ArtifactStop, tarfile.TarError)):
                self.decode()

    def test_decompression_ceiling_preserves_bounded_partial(self):
        archive(self.vcc, b'0' * (2 * av.BUFFER))
        with self.assertRaises(av.ArtifactStop):
            self.decode(ceiling=av.BUFFER + 1)
        self.assertTrue(not self.out.exists() or self.out.stat().st_size <= av.BUFFER + 1)

    def test_streaming_unknown_content_size_enforces_byte_ceiling(self):
        stream = io.BytesIO()
        ZSTD.ZstdCompressor(level=3).copy_stream(io.BytesIO(b'0' * (2 * av.BUFFER)), stream)
        archive(self.vcc, b'', compressed=stream.getvalue())
        with self.assertRaises(av.ArtifactStop):
            self.decode(ceiling=av.BUFFER + 1)
        self.assertLessEqual(self.out.stat().st_size, av.BUFFER + 1)

    def test_existing_decoded_file_never_overwritten(self):
        archive(self.vcc, b'tiny')
        self.out.write_bytes(b'KEEP')
        with self.assertRaises(av.ArtifactStop):
            self.decode()
        self.assertEqual(self.out.read_bytes(), b'KEEP')

    def test_bad_zstd_and_extra_bad_frame_fail(self):
        for payload in (b'notzstd', ZSTD.ZstdCompressor().compress(b'valid') + b'garbage'):
            archive(self.vcc, b'', compressed=payload)
            with self.subTest(payload=payload), self.assertRaises((av.ArtifactStop, ZSTD.ZstdError)):
                self.decode()
            if self.out.exists():
                self.out.unlink()

    def test_truncated_zstd_frame_rejected(self):
        payload = ZSTD.ZstdCompressor(write_checksum=True).compress(b'valid' * 100)
        archive(self.vcc, b'', compressed=payload[:-1])
        with self.assertRaises((av.ArtifactStop, ZSTD.ZstdError)):
            self.decode()

    def test_frame_header_flags_and_checksum_variants(self):
        for n in (1, 255, 256, 65536, 2 * av.BUFFER):
            for checksum in (False, True):
                payload = ZSTD.ZstdCompressor(write_checksum=checksum).compress(b'1' * n)
                frame = av.validate_zstd_frame(io.BytesIO(payload), len(payload), n)
                self.assertEqual(frame['frame_content_size'], n)
                self.assertEqual(frame['checksum_present'], checksum)

    def test_streaming_format_without_content_size_passes(self):
        stream = io.BytesIO()
        ZSTD.ZstdCompressor(level=3).copy_stream(io.BytesIO(b'tiny'), stream)
        payload = stream.getvalue()
        framing = av.validate_zstd_frame(io.BytesIO(payload), len(payload), 100)
        self.assertIsNone(framing['frame_content_size'])
        archive(self.vcc, b'', compressed=payload)
        self.decode()
        self.assertEqual(self.out.read_bytes(), b'tiny')

    def test_concatenated_frames_rejected(self):
        payload = ZSTD.ZstdCompressor().compress(b'first') + ZSTD.ZstdCompressor().compress(b'second')
        archive(self.vcc, b'', compressed=payload)
        with self.assertRaises(av.ArtifactStop):
            self.decode()

    def test_duplicate_json_keys_and_nonfinite_json_rejected(self):
        for content in (b'{"schema":1,"schema":1}', b'{"nnz":NaN}'):
            with self.assertRaises(av.ArtifactStop):
                av.json_bytes(content)


class MetadataTests(unittest.TestCase):
    def test_exact_metadata_pass(self):
        meta = {'schema': 1, 'nnz': 24, 'n_obs': 12, 'n_vars': 3, 'cli_version': '0.2.0'}
        self.assertEqual(av.validate_meta(meta, nnz=24, n_obs=12, n_vars=3), meta)

    def test_wrong_schema_counts_bools_extra_metadata_rejected(self):
        base = {'schema': 1, 'nnz': 24, 'n_obs': 12, 'n_vars': 3, 'cli_version': '0.2.0'}
        changes = [('schema', True), ('schema', 2), ('nnz', 23), ('nnz', True), ('n_obs', 13),
                   ('n_vars', 4), ('cli_version', 'unknown'), ('mock_only', True), ('contexts', ['D', 'E', 'F'])]
        for key, value in changes:
            with self.subTest(key=key, value=value), self.assertRaises(av.ArtifactStop):
                av.validate_meta(dict(base, **{key: value}), nnz=24, n_obs=12, n_vars=3)

    def test_byte_ceiling_uses_header_and_bounds_metadata(self):
        h = dict(nnz=100, n_obs=10, n_vars=3, raw_bytes=100, data_itemsize=4, indices_itemsize=4)
        self.assertEqual(av.decoded_byte_ceiling(h), 1200 + 88 + 256 * 2**20)
        h['raw_bytes'] = 1000000
        self.assertEqual(av.decoded_byte_ceiling(h), 1000000 + 256 * 2**20)

    def test_bad_header_and_disk_shortfall_rejected(self):
        h = dict(nnz=100, n_obs=10, n_vars=3, raw_bytes=100, data_itemsize=4, indices_itemsize=4)
        for bad in (False, -1, 0):
            with self.assertRaises(av.ArtifactStop):
                av.decoded_byte_ceiling(dict(h, nnz=bad))
        with self.assertRaises(av.ArtifactStop):
            av.require_disk(Path('.'), 100, disk_usage=lambda p: types.SimpleNamespace(free=99), reserve=0)
        self.assertEqual(av.require_disk(Path('.'), 100, disk_usage=lambda p: types.SimpleNamespace(free=100), reserve=0)['free_bytes'], 100)


class PayloadAndFreezeTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='synthetic_vcc_payload_', dir=Path(__file__).parent)
        self.root = Path(self.tmp.name)
        self.raw, self.prepped = self.root / 'raw.h5ad', self.root / 'prepped.h5ad'
        mini_h5ad(self.raw)
        mini_h5ad(self.prepped, numeric=True, floating=True)
        self.scanner = av.load_scanner()
        raw = self.scanner.scan_prediction(self.raw, GENES, PANELS, block_cells=2, semantic_rows=4)
        self.raw_audit = {'output': {k: v for k, v in raw.items() if k != 'blocks'},
                          'block_comparison': {'rows': raw['blocks']}}
        self.meta = {'schema': 1, 'nnz': 24, 'n_obs': 12, 'n_vars': 3, 'cli_version': '0.2.0'}

    def tearDown(self):
        self.tmp.cleanup()

    def decoded_scan(self):
        return self.scanner.scan_prediction(self.prepped, GENES, PANELS, block_cells=2, semantic_rows=4,
                                            allow_exact_float=True, obs_index_mode='numeric')

    def test_complete_mini_archive_payload_semantic_block_metadata_parity(self):
        vcc, decoded = self.root / 'mini.vcc', self.root / 'decoded.h5ad'
        archive(vcc, self.prepped.read_bytes())
        result = av.decode_archive(vcc, decoded, ceiling=1000000, zstd_module=ZSTD)
        av.require_empty_auxiliary_groups(decoded)
        scan = self.scanner.scan_prediction(decoded, GENES, PANELS, block_cells=2, semantic_rows=4,
                                            allow_exact_float=True, obs_index_mode='numeric')
        check = av.check_decoded(scan, self.raw_audit, result['metadata'])
        self.assertEqual(check['status'], 'PASS')
        self.assertEqual(check['blocks_verified'], 6)

    def test_decoded_count_change_rejected(self):
        with h5py.File(self.prepped, 'r+') as f:
            f['X/data'][0] += 1
        with self.assertRaises(av.ArtifactStop):
            av.check_decoded(self.decoded_scan(), self.raw_audit, self.meta)

    def test_block_hash_total_and_nnz_mismatches_fail(self):
        for key, value in (('sha256', 'wrong'), ('total', 99), ('nnz', 99), ('target', 'wrong')):
            bad = copy.deepcopy(self.raw_audit)
            bad['block_comparison']['rows'][0][key] = value
            with self.subTest(key=key), self.assertRaises(av.ArtifactStop):
                av.check_decoded(self.decoded_scan(), bad, self.meta)

    def test_decoded_nonfinite_fractional_negative_rejected(self):
        for value in (float('nan'), float('inf'), 0.5, -1):
            mini_h5ad(self.prepped, numeric=True, floating=True)
            with h5py.File(self.prepped, 'r+') as f:
                f['X/data'][0] = value
            with self.subTest(value=value), self.assertRaises(self.scanner.AuditStop):
                self.decoded_scan()

    def test_mock_final_auxiliary_metadata_rejected(self):
        with h5py.File(self.prepped, 'r+') as f:
            f['uns'].create_dataset('mock_only', data=True)
        with self.assertRaises(av.ArtifactStop):
            av.require_empty_auxiliary_groups(self.prepped)

    def test_freeze_success_creates_complete_and_requires_human_auth(self):
        artifact = self.root / 'freeze.vcc'
        artifact.write_bytes(b'only a tiny synthetic artifact')
        sidecar = self.root / 'freeze.vcc.sha256'
        sidecar.write_text(av.sha(artifact) + '\n')
        record = self.root / 'freeze.vcc.record.json'
        record.write_text('{"independent_artifact_audit":"PENDING"}')
        old = record.read_bytes()
        out = self.root / 'result'
        out.mkdir()
        result = av.freeze_success(artifact, [sidecar, record], out,
                                  {'status': 'PASS', 'independent_payload_status': 'PASS', 'vcc_sha256': av.sha(artifact)})
        self.assertEqual(result['artifact_status'], 'READY_FOR_HUMAN_AUTH_AND_SUBMIT')
        self.assertEqual(result['operator_status'], 'STOP_PENDING_HUMAN_EPHEMERAL_AUTH')
        self.assertEqual(record.read_bytes(), old)
        self.assertTrue((out / 'COMPLETE').is_file())
        for path in (artifact, sidecar, record, out / 'COMPLETE', out / 'COMPLETE.json'):
            self.assertEqual(path.stat().st_mode & 0o222, 0)
        metadata = json.loads((out / 'validation_metadata.json').read_text())
        self.assertFalse(metadata['mock_only'])
        self.assertTrue(metadata['submission_allowed'])
        self.assertTrue(metadata['human_ephemeral_auth_required'])

    def test_freeze_refuses_fail_or_changed_artifact(self):
        artifact = self.root / 'freeze.vcc'
        artifact.write_bytes(b'KEEP')
        mode = artifact.stat().st_mode
        for result in ({'status': 'FAIL'}, {'status': 'PASS', 'independent_payload_status': 'PASS', 'vcc_sha256': 'wrong'}):
            with self.assertRaises(av.ArtifactStop):
                av.freeze_success(artifact, [], self.root, result)
            self.assertEqual(artifact.stat().st_mode, mode)
            self.assertFalse((self.root / 'COMPLETE').exists())

    def test_default_cli_never_starts_real_audit(self):
        completed = subprocess.run([sys.executable, str(Path(av.__file__))], capture_output=True, text=True, check=True)
        result = json.loads(completed.stdout)
        self.assertEqual(result['status'], 'CHECK_ONLY_NO_REAL_AUDIT_OR_FREEZE')
        self.assertEqual(result['auth_calls'] if 'auth_calls' in result else result['credentials_read'], 0)


class PhysicalTarRegressionTests(unittest.TestCase):
    setUp = ArchiveTests.setUp
    tearDown = ArchiveTests.tearDown
    decode = ArchiveTests.decode

    def test_hidden_gnu_longname_before_each_member_rejected(self):
        for extension_before in ('meta.json', 'pred.h5ad.zst'):
            with tarfile.open(self.vcc, 'w', format=tarfile.GNU_FORMAT) as tar:
                payloads = [('meta.json', json.dumps({'schema': 1}).encode()),
                            ('pred.h5ad.zst', ZSTD.ZstdCompressor().compress(b'tiny'))]
                for name, data in payloads:
                    if name == extension_before:
                        info = tarfile.TarInfo('././@LongLink')
                        info.type = tarfile.GNUTYPE_LONGNAME
                        longname = name.encode() + b'\0'
                        info.size = len(longname)
                        tar.addfile(info, io.BytesIO(longname))
                        name = 'placeholder'
                    add_member(tar, name, data)
            with self.subTest(extension_before=extension_before), self.assertRaisesRegex(
                    av.ArtifactStop, 'hidden/extended/noncontiguous'):
                self.decode()

    def test_hidden_empty_pax_extension_rejected_by_physical_offset(self):
        with tarfile.open(self.vcc, 'w', format=tarfile.PAX_FORMAT) as tar:
            extension = tarfile.TarInfo('././@PaxHeader')
            extension.type = tarfile.XHDTYPE
            extension.size = 0
            tar.addfile(extension, io.BytesIO(b''))
            add_member(tar, 'meta.json', b'{}')
            add_member(tar, 'pred.h5ad.zst', ZSTD.ZstdCompressor().compress(b'tiny'))
        with self.assertRaisesRegex(av.ArtifactStop, 'hidden/extended/noncontiguous'):
            self.decode()


class StrictMetadataRegressionTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='metadata_v2_', dir=Path(__file__).parent)
        self.root = Path(self.tmp.name)
        self.fixture = self.root / 'fixture.h5ad'
        mini_h5ad(self.fixture, numeric=True, floating=True)

    def tearDown(self):
        self.tmp.cleanup()

    def require_pass(self):
        self.assertEqual(av.require_empty_auxiliary_groups(self.fixture)['status'], 'PASS')

    def test_original_minimal_fixture_accepted(self):
        self.require_pass()

    def test_installed_anndata_writer_fixture_accepted(self):
        installed = Path(__file__).parent / 'installed_writer_fixture_01.h5ad'
        self.assertEqual(av.sha(installed),
                         'e67161cf30cdcea94d8bbe7c0d6486e65dc85284aaca862dceed18c9035c86c7')
        self.assertEqual(av.require_empty_auxiliary_groups(installed)['status'], 'PASS')
        scan = av.load_scanner().scan_prediction(installed, GENES,
                [('A', ['t0']), ('B', ['t0']), ('C', ['t0'])], block_cells=2,
                semantic_rows=4, allow_exact_float=True, obs_index_mode='numeric')
        self.assertEqual(scan['shape'], [6, 3])

    def test_extra_root_attributes_rejected(self):
        for name in ('final_contexts', 'mock_only', 'submission_allowed'):
            mini_h5ad(self.fixture, numeric=True, floating=True)
            with h5py.File(self.fixture, 'r+') as f:
                f.attrs[name] = 'D,E,F'
            with self.subTest(name=name), self.assertRaises(av.ArtifactStop):
                av.require_empty_auxiliary_groups(self.fixture)

    def test_extra_obs_var_and_x_datasets_rejected(self):
        for group in ('obs', 'var', 'X'):
            mini_h5ad(self.fixture, numeric=True, floating=True)
            with h5py.File(self.fixture, 'r+') as f:
                f[group].create_dataset('final_context_label', data=[1])
            with self.subTest(group=group), self.assertRaises(av.ArtifactStop):
                av.require_empty_auxiliary_groups(self.fixture)

    def test_unknown_attributes_at_all_nested_nodes_rejected(self):
        for node in ('X', 'X/data', 'X/indices', 'X/indptr', 'obs', 'obs/_index',
                     'obs/context', 'obs/target_gene', 'var', 'var/_index', 'uns', 'layers'):
            mini_h5ad(self.fixture, numeric=True, floating=True)
            with h5py.File(self.fixture, 'r+') as f:
                f[node].attrs['final_contexts'] = 'D,E,F'
            with self.subTest(node=node), self.assertRaises(av.ArtifactStop):
                av.require_empty_auxiliary_groups(self.fixture)

    def test_invalid_standard_encoding_value_rejected(self):
        for node in ('/', '/X', '/obs', '/var', '/obs/_index', '/uns'):
            mini_h5ad(self.fixture, numeric=True, floating=True)
            with h5py.File(self.fixture, 'r+') as f:
                f[node].attrs['encoding-type'] = 'final-D-E-F'
            with self.subTest(node=node), self.assertRaises(av.ArtifactStop):
                av.require_empty_auxiliary_groups(self.fixture)

    def test_unlisted_column_order_rejected(self):
        with h5py.File(self.fixture, 'r+') as f:
            del f['obs'].attrs['column-order']
            f['obs'].attrs['column-order'] = np.asarray(['target_gene', 'context', 'final'],
                                                       dtype=h5py.string_dtype())
        with self.assertRaises(av.ArtifactStop):
            av.require_empty_auxiliary_groups(self.fixture)

    def make_categorical_context(self, categories):
        with h5py.File(self.fixture, 'r+') as f:
            del f['obs/context']
            node = f['obs'].create_group('context')
            node.attrs['encoding-type'] = 'categorical'
            node.attrs['encoding-version'] = '0.2.0'
            node.attrs['ordered'] = False
            node.create_dataset('codes', data=np.repeat(np.arange(3, dtype=np.int8), 4))
            node.create_dataset('categories', data=np.asarray(categories, dtype=h5py.string_dtype()))

    def test_valid_categorical_context_accepted(self):
        self.make_categorical_context(['A', 'B', 'C'])
        self.require_pass()

    def test_unused_final_context_categories_rejected(self):
        for categories in (['A', 'B', 'C', 'D'], ['A', 'B', 'D']):
            mini_h5ad(self.fixture, numeric=True, floating=True)
            self.make_categorical_context(categories)
            with self.subTest(categories=categories), self.assertRaises(av.ArtifactStop):
                av.require_empty_auxiliary_groups(self.fixture)

    def test_extra_categorical_metadata_rejected(self):
        self.make_categorical_context(['A', 'B', 'C'])
        with h5py.File(self.fixture, 'r+') as f:
            f['obs/context'].create_dataset('final', data=[1])
        with self.assertRaises(av.ArtifactStop):
            av.require_empty_auxiliary_groups(self.fixture)

    def test_soft_external_and_aliased_links_rejected(self):
        for kind in ('soft', 'external', 'alias'):
            mini_h5ad(self.fixture, numeric=True, floating=True)
            with h5py.File(self.fixture, 'r+') as f:
                del f['obs/_index']
                if kind == 'soft':
                    f['obs/_index'] = h5py.SoftLink('/obs/target_gene')
                elif kind == 'external':
                    f['obs/_index'] = h5py.ExternalLink('not_read.h5ad', '/obs/_index')
                else:
                    f['obs/_index'] = f['obs/target_gene']
            with self.subTest(kind=kind), self.assertRaises(av.ArtifactStop):
                av.require_empty_auxiliary_groups(self.fixture)

    def test_virtual_and_external_dataset_storage_rejected(self):
        for kind in ('virtual', 'external'):
            mini_h5ad(self.fixture, numeric=True, floating=True)
            with h5py.File(self.fixture, 'r+') as f:
                del f['X/data']
                if kind == 'virtual':
                    layout = h5py.VirtualLayout(shape=(24,), dtype=np.float32)
                    layout[:] = h5py.VirtualSource('not_read.h5ad', '/data', shape=(24,))
                    f['X'].create_virtual_dataset('data', layout)
                else:
                    f['X'].create_dataset('data', shape=(24,), dtype=np.float32,
                        external=[(str(self.root / 'not_read.bin'), 0, h5py.h5f.UNLIMITED)])
            with self.subTest(kind=kind), self.assertRaises(av.ArtifactStop):
                av.require_empty_auxiliary_groups(self.fixture)


class ProvenanceBindingRegressionTests(unittest.TestCase):
    def test_all_controller_source_and_result_hashes_must_match_manifest(self):
        manifest = {'runtime_bindings': {'prep_controller': '/fixture/controller.py',
                    'prep_helper': '/fixture/helper.py', 'power_helper': '/fixture/power.py'},
                    'sources': {'/fixture/controller.py': 'a' * 64,
                                '/fixture/helper.py': 'b' * 64, '/fixture/power.py': 'c' * 64}}
        receipt = {'prep_result_sha256': 'd' * 64, 'controller_sha256': 'a' * 64,
                   'prep_helper_sha256': 'b' * 64, 'power_helper_sha256': 'c' * 64}
        av.require_controller_source_bindings(receipt, manifest, 'd' * 64)
        for key in receipt:
            with self.subTest(key=key), self.assertRaises(av.ArtifactStop):
                av.require_controller_source_bindings(dict(receipt, **{key: 'wrong'}), manifest, 'd' * 64)

    def test_source_manifest_requires_resolved_immutable_current_bindings(self):
        with tempfile.TemporaryDirectory(prefix='manifest_v2_', dir=Path(__file__).parent) as tmp:
            root = Path(tmp)
            bindings = {}
            for name in sorted(av.RUNTIME_ROLES):
                path = root / (name + '.py')
                path.write_text('# synthetic source fixture only\n' + name + '\n')
                bindings[name] = str(path)
            sources = {str(Path(av.__file__).resolve()): av.sha(av.__file__),
                       str(av.SCANNER): av.SCANNER_SHA,
                       str(av.CLASSIFICATION_EVIDENCE): av.CLASSIFICATION_EVIDENCE_SHA,
                       **{path: av.sha(path) for path in bindings.values()}}
            manifest = {'status': 'FROZEN_SOURCE_SNAPSHOT', 'sources': sources,
                        'runtime_bindings': bindings}
            manifest_path = root / 'SOURCE_MANIFEST.json'
            manifest_path.write_text(json.dumps(manifest))
            manifest_path.chmod(0o444)
            with mock.patch.object(av, 'HERE', root):
                av.source_manifest(av.sha(manifest_path))
                Path(bindings['prep_helper']).write_text('# source changed after freeze\n')
                with self.assertRaisesRegex(av.ArtifactStop, 'source changed'):
                    av.source_manifest(av.sha(manifest_path))

    def test_pending_manifest_and_unresolved_bindings_fail_before_source_reads(self):
        with tempfile.TemporaryDirectory(prefix='pending_manifest_v2_', dir=Path(__file__).parent) as tmp:
            root = Path(tmp)
            path = root / 'SOURCE_MANIFEST.json'
            base = {'status': 'FROZEN_SOURCE_SNAPSHOT', 'sources': {
                        str(Path(av.__file__).resolve()): av.sha(av.__file__),
                        str(av.SCANNER): av.SCANNER_SHA,
                        str(av.CLASSIFICATION_EVIDENCE): av.CLASSIFICATION_EVIDENCE_SHA}}
            variants = [dict(base, status='PENDING_RUNTIME_BINDINGS'), base,
                        dict(base, runtime_bindings={name: None for name in av.RUNTIME_ROLES})]
            with mock.patch.object(av, 'HERE', root):
                for variant in variants:
                    path.chmod(0o644) if path.exists() else None
                    path.write_text(json.dumps(variant)); path.chmod(0o444)
                    with self.subTest(status=variant.get('status')), self.assertRaises(av.ArtifactStop):
                        av.source_manifest(av.sha(path))


class PrepSafetyReceiptRegressionTests(unittest.TestCase):
    def setUp(self):
        self.unit = 'vcc-mock-def-full-prep-uco-full-20261020010203.scope'
        bindings = {name: '/fixture/' + name + '.py' for name in av.RUNTIME_ROLES}
        sources = {path: hashlib.sha256(name.encode()).hexdigest() for name, path in bindings.items()}
        self.manifest = {'runtime_bindings': bindings, 'sources': sources}
        self.full = {'effective_scope': {'membership': '/user.slice/app.slice/' + self.unit},
                     'thresholds': dict(av.EXPECTED_PREP_THRESHOLDS)}
        self.safety = {'schema': 'uniform_cap_lifecycle_safety_v2/1', 'kind': 'prep',
            'real_execute_requested': True, 'underlying_returncode': 0,
            'safe_to_restore': True, 'power_restore_deferred': False,
            'cleanup_status': 'OWNED_SCOPE_VERIFIED_INACTIVE_AND_EMPTY', 'scope_unit': self.unit,
            'cleanup_evidence': [{'unit': self.unit, 'status': 'OWNED_SCOPE_VERIFIED_INACTIVE_AND_EMPTY',
                'verified_state': {'LoadState': 'not-found', 'ActiveState': 'inactive',
                                   'ControlGroup': '', 'query_returncode': 4}}],
            'wrapper_sha256': sources[bindings['lifecycle_wrapper']],
            'lifecycle_safety_sha256': sources[bindings['lifecycle_safety']],
            'original_source_sha256': {
                'prep_readiness/prep_controller.py': sources[bindings['prep_controller']],
                'prep_readiness/candidate_prep.py': sources[bindings['prep_helper']],
                'render_readiness/render_launcher.py': sources[bindings['power_helper']]},
            'numerical_threshold_changes': 0, 'resource_limit_changes': 0, 'model_argv_changes': 0,
            'heavy_process_exemptions_added_by_this_wrapper': 0,
            'submit_count': 0, 'upload_count': 0, 'credential_reads': 0}

    def check(self, safety=None, full=None):
        return av.require_prep_safety_receipt(self.safety if safety is None else safety,
                                            self.full if full is None else full, self.manifest)

    def test_successful_actual_full_prep_safety_receipt_accepted(self):
        self.assertEqual(self.check()['scope_unit'], self.unit)

    def test_unsafe_deferred_check_only_and_nonzero_exit_rejected(self):
        changes = [('safe_to_restore', False), ('power_restore_deferred', True),
                   ('real_execute_requested', False), ('underlying_returncode', 1),
                   ('underlying_returncode', False), ('kind', 'render'),
                   ('cleanup_status', 'NO_SCOPE_LAUNCHED')]
        for name, value in changes:
            with self.subTest(name=name, value=value), self.assertRaises(av.ArtifactStop):
                self.check(dict(self.safety, **{name: value}))

    def test_wrong_dryrun_or_unrelated_scope_rejected(self):
        for unit in (self.unit.replace('-full-', '-dryrun-'), 'safe-prep.scope',
                     self.unit.replace('010203', '010204')):
            with self.subTest(unit=unit), self.assertRaises(av.ArtifactStop):
                self.check(dict(self.safety, scope_unit=unit))

    def test_missing_cleanup_evidence_and_active_scope_rejected(self):
        for evidence in ([], None, [{'unit': self.unit, 'status': 'CLEANUP_PENDING'}]):
            with self.subTest(evidence=evidence), self.assertRaises(av.ArtifactStop):
                self.check(dict(self.safety, cleanup_evidence=evidence))
        bad = copy.deepcopy(self.safety)
        bad['cleanup_evidence'][-1]['verified_state']['ActiveState'] = 'active'
        with self.assertRaises(av.ArtifactStop):
            self.check(bad)

    def test_loaded_inactive_own_scope_accepted(self):
        good = copy.deepcopy(self.safety)
        good['cleanup_evidence'][-1]['verified_state'] = {'LoadState': 'loaded', 'ActiveState': 'inactive',
            'ControlGroup': '/user.slice/app.slice/' + self.unit, 'query_returncode': 0}
        self.assertEqual(self.check(good)['status'], 'PASS')

    def test_loaded_wrong_cgroup_or_failed_query_rejected(self):
        for group, rc in (('/other.scope', 0), ('/user.slice/app.slice/' + self.unit, 1)):
            bad = copy.deepcopy(self.safety)
            bad['cleanup_evidence'][-1]['verified_state'] = {'LoadState': 'loaded',
                'ActiveState': 'inactive', 'ControlGroup': group, 'query_returncode': rc}
            with self.subTest(group=group, rc=rc), self.assertRaises(av.ArtifactStop):
                self.check(bad)

    def test_wrapper_lifecycle_and_original_source_hash_mismatches_rejected(self):
        for key in ('wrapper_sha256', 'lifecycle_safety_sha256', 'original_source_sha256'):
            with self.subTest(key=key), self.assertRaises(av.ArtifactStop):
                self.check(dict(self.safety, **{key: 'wrong'}))

    def test_threshold_resource_argv_and_auth_counters_must_be_exact_zero(self):
        keys = ('numerical_threshold_changes', 'resource_limit_changes', 'model_argv_changes',
                'heavy_process_exemptions_added_by_this_wrapper', 'submit_count', 'upload_count',
                'credential_reads')
        for name in keys:
            for value in (1, False, None):
                with self.subTest(name=name, value=value), self.assertRaises(av.ArtifactStop):
                    self.check(dict(self.safety, **{name: value}))

    def test_changed_actual_watchdog_thresholds_rejected(self):
        changed = copy.deepcopy(self.full)
        changed['thresholds']['GAP_S'] = 31
        with self.assertRaises(av.ArtifactStop):
            self.check(full=changed)


class RootExecutionBindingRegressionTests(unittest.TestCase):
    def setUp(self):
        roles = {name: str(av.BASE / 'synthetic_only' / (name + '.py')) for name in av.RUNTIME_ROLES}
        sources = {path: hashlib.sha256(name.encode()).hexdigest() for name, path in roles.items()}
        self.manifest = {'runtime_bindings': roles, 'sources': sources}
        self.identity = {'pid': 123, 'ppid': 122, 'uid': 1000,
                         'exe': '/home/user/.vscode-server/bin/synthetic/node', 'start_ticks': 100}
        self.observation = {'after': dict(self.identity)}
        self.binding = {'kind': 'prep', 'execute_requested': True, 'underlying_returncode': 0,
            'driver_sha256': sources[roles['root_driver']],
            'source_pins': {str(Path(roles[name]).relative_to(av.BASE)): sources[roles[name]]
                           for name in ('lifecycle_wrapper', 'lifecycle_safety', 'process_classifier')},
            'classification_evidence_sha256': av.CLASSIFICATION_EVIDENCE_SHA,
            'classification_events': [], 'build_waste_risk': 'OPERATOR_ACCEPTED_RISK',
            'account': 'UNKNOWN', 'quota': 'UNKNOWN', 'credential_reads': 0,
            'submit_count': 0, 'upload_count': 0, 'safe_mutations': 0, 'plan_changes': 0,
            'scientific_threshold_changes': 0, 'watchdog_threshold_changes': 0,
            'resource_limit_changes': 0}

    def check(self, binding=None):
        return av.require_execution_binding(self.binding if binding is None else binding,
                                             self.manifest, self.observation)

    def event(self):
        return {'event': 'RESIDENT_IDE_PROCESS_CLASSIFIED', 'identity': dict(self.identity),
                'evidence_sha256': av.CLASSIFICATION_EVIDENCE_SHA, 'cpu_core_fraction': 0.10,
                'read_bytes_delta': 0, 'write_bytes_delta': 0}

    def test_root_binding_without_needed_ide_classification_accepted(self):
        self.assertEqual(self.check()['classification_events_verified'], 0)

    def test_root_binding_with_exact_evidenced_ide_event_accepted(self):
        good = dict(self.binding, classification_events=[self.event()])
        self.assertEqual(self.check(good)['classification_events_verified'], 1)

    def test_driver_sources_or_evidence_pin_mismatch_rejected(self):
        for name in ('driver_sha256', 'source_pins', 'classification_evidence_sha256'):
            with self.subTest(name=name), self.assertRaises(av.ArtifactStop):
                self.check(dict(self.binding, **{name: 'wrong'}))

    def test_root_execution_auth_science_resource_or_watchdog_changes_rejected(self):
        for name in ('credential_reads', 'submit_count', 'upload_count', 'safe_mutations', 'plan_changes',
                     'scientific_threshold_changes', 'watchdog_threshold_changes', 'resource_limit_changes'):
            with self.subTest(name=name), self.assertRaises(av.ArtifactStop):
                self.check(dict(self.binding, **{name: 1}))

    def test_root_nonexecute_failed_or_wrong_kind_rejected(self):
        for name, value in (('execute_requested', False), ('underlying_returncode', 1), ('kind', 'render')):
            with self.subTest(name=name), self.assertRaises(av.ArtifactStop):
                self.check(dict(self.binding, **{name: value}))

    def test_ide_event_identity_and_activity_mismatches_rejected(self):
        variants = [('identity', dict(self.identity, pid=999)), ('evidence_sha256', 'wrong'),
                    ('cpu_core_fraction', .51), ('cpu_core_fraction', float('nan')),
                    ('read_bytes_delta', 2**20 + 1), ('write_bytes_delta', -1)]
        for name, value in variants:
            event = self.event(); event[name] = value
            with self.subTest(name=name, value=value), self.assertRaises(av.ArtifactStop):
                self.check(dict(self.binding, classification_events=[event]))

    def test_operator_accepted_quota_risk_required(self):
        with self.assertRaises(av.ArtifactStop):
            self.check(dict(self.binding, build_waste_risk='not accepted'))


if __name__ == '__main__':
    unittest.main(verbosity=2)


