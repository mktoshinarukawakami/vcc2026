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

import h5py
import numpy as np

import audit_vcc as av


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


if __name__ == '__main__':
    unittest.main(verbosity=2)
