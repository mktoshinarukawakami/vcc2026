"""Independent .vcc payload audit, revision V2. Default invocation performs no real audit.

Only --execute-real-audit reads a real artifact or creates decoded temporary data.
No vcc/auth/API code is imported. No archive member is extracted by pathname.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import resource
import shutil
import stat
import sys
import tarfile
import time

HERE = Path(__file__).resolve().parent
BASE = HERE.parent.parent
WORKTREE = Path('/home/user/vcc/worktrees/uniform-cap-only-v1')
RUN = WORKTREE / 'production_runs/validation_leaderboard/uniform_cap_only_v1'
PLAN = BASE.parent / 'uniform_cap_only_v1_plan.yaml'
PLAN_SHA = '68a2aa03fdda876785e36e3e66ce6c9093ed232c795279f00284e272cfa0f162'
META_SHA = 'e7236bbcb2474df69710520d2e3b79c912a7b85180b23aa0f49c47d1e34f33ff'
AUTHORIZATION_SHA = '08aeeb87da6b417fde0d5af126de6081dbbf3761866b438be91ddea1ed721183'
WATCHDOG = Path('/home/user/vcc_mock_rehearsal/reports/mock_def/attempt2_resume/orchestrate.py')
WATCHDOG_SHA = '3fb2b3f738227b9bf08f50ec1061c94170a1b9d12f16f0e8ea84cfb3619522a5'
SCANNER = BASE / 'output_audit/audit_prediction.py'
SCANNER_SHA = 'bf8f9fecf24e39287cf831e75aa618f0ef32d8f9859516c9c5daf407ec7c2008'
CLASSIFICATION_EVIDENCE = BASE / 'resume_20261020_01/IDE_IDLE_OBSERVATION.json'
CLASSIFICATION_EVIDENCE_SHA = '3a7bf400d33ee75057129ce6554111e9172fc83fff153428f60b1af3a8deb313'
CLI_SITE = Path('/home/user/.local/share/uv/tools/vcc-cli/lib/python3.11/site-packages')
JSON_LIMIT = 16 * 2**20
META_LIMIT = 64 * 2**10
BUFFER = 2**20
GIB = 2**30
META_KEYS = {'schema', 'nnz', 'n_obs', 'n_vars', 'cli_version'}
RUNTIME_ROLES = {'prep_controller', 'prep_helper', 'power_helper',
                 'lifecycle_wrapper', 'lifecycle_safety', 'process_classifier', 'root_driver'}
EXPECTED_PREP_THRESHOLDS = dict(E_PSI_FULL=50.0, E_PSI_SECONDS=300, GAP_S=30.0,
    F_WINDOW_S=1800, F_CPU_S=60.0, F_IO_BYTES=64 * 2**20,
    F_SWAP_GROW=0.25 * 2**30, SWAP_STOP=4.0)


class ArtifactStop(Exception):
    pass


def require(condition, reason):
    if not condition:
        raise ArtifactStop(reason)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda: f.read(8 * BUFFER), b''):
            h.update(b)
    return h.hexdigest()


def timestamp():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def _unique_object(pairs):
    out = {}
    for key, val in pairs:
        require(key not in out, 'duplicate JSON key')
        out[key] = val
    return out


def json_bytes(data):
    return json.loads(data, object_pairs_hook=_unique_object,
                      parse_constant=lambda value: (_ for _ in ()).throw(ArtifactStop('nonfinite JSON value')))


def read_json(path, expected_sha=None):
    path = Path(path)
    require(path.is_file() and path.stat().st_size <= JSON_LIMIT, 'missing/oversized JSON receipt')
    if expected_sha is not None:
        require(sha(path) == expected_sha, 'receipt/source hash mismatch:' + str(path))
    value = json_bytes(path.read_bytes())
    require(isinstance(value, dict), 'JSON object required')
    return value


def write_new(path, value):
    with Path(path).open('x') as f:
        json.dump(value, f, indent=2, ensure_ascii=False, allow_nan=False)
        f.write('\n')


def regular_local(path, root):
    path, root = Path(path), Path(root)
    require(path.is_relative_to(root) and path.resolve() == path and path.resolve().is_relative_to(root.resolve()),
            'artifact path escaped private candidate tree/symlink')
    info = path.stat()
    require(stat.S_ISREG(info.st_mode) and info.st_nlink == 1 and info.st_size > 0,
            'artifact must be nonempty regular file with no hardlinks')
    return info


def source_manifest(expected_sha):
    manifest_path = HERE / 'SOURCE_MANIFEST.json'
    require(not manifest_path.is_symlink() and manifest_path.stat().st_mode & 0o222 == 0,
            'runtime source manifest must be immutable regular local file')
    data = read_json(manifest_path, expected_sha)
    require(data.get('status') == 'FROZEN_SOURCE_SNAPSHOT', 'source manifest not frozen')
    sources = data.get('sources', {})
    require(isinstance(sources, dict) and str(Path(__file__).resolve()) in sources
            and sources.get(str(SCANNER)) == SCANNER_SHA and
            sources.get(str(CLASSIFICATION_EVIDENCE)) == CLASSIFICATION_EVIDENCE_SHA,
            'incomplete source manifest')
    bindings = data.get('runtime_bindings')
    require(isinstance(bindings, dict) and set(bindings) == RUNTIME_ROLES,
            'runtime source bindings unresolved')
    require(all(isinstance(value, str) for value in bindings.values()),
            'runtime source bindings require path strings')
    require(len(set(bindings.values())) == len(RUNTIME_ROLES), 'runtime source binding aliases')
    for name, value in bindings.items():
        require(isinstance(value, str) and value in sources, 'runtime binding not pinned:' + name)
        path = Path(value)
        require(path.is_absolute() and path.resolve() == path and path.is_relative_to(BASE),
                'runtime helper binding escaped candidate build report')
    for path, expected in sources.items():
        require(sha(path) == expected, 'auditor/prep source changed:' + path)
    return data


def load_scanner():
    require(sha(SCANNER) == SCANNER_SHA, 'bounded scanner source changed')
    spec = importlib.util.spec_from_file_location('uniform_cap_bounded_scanner', SCANNER)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_zstandard():
    # Append only the existing package location, importing zstandard alone.
    # Never import vcc, vcc.auth, or any account/credential module.
    if importlib.util.find_spec('zstandard') is None:
        sys.path.append(str(CLI_SITE))
    import zstandard
    require(Path(zstandard.__file__).resolve().parent == CLI_SITE / 'zstandard',
            'unexpected zstandard package location')
    return zstandard


def validate_meta(meta, *, nnz, n_obs, n_vars):
    require(isinstance(meta, dict) and set(meta) == META_KEYS, 'unexpected .vcc metadata keys')
    require(type(meta['schema']) is int and meta['schema'] == 1, '.vcc meta schema must be integer1')
    require(type(meta['nnz']) is int and 0 < meta['nnz'] == nnz, '.vcc metadata nnz mismatch')
    require(type(meta['n_obs']) is int and meta['n_obs'] == n_obs, '.vcc metadata n_obs mismatch')
    require(type(meta['n_vars']) is int and meta['n_vars'] == n_vars, '.vcc metadata n_vars mismatch')
    require(meta['cli_version'] == '0.2.0', 'unexpected prep CLI version')
    return meta


def archive_members(tar, archive_size):
    """Strict two-member uncompressed tar; no pathname extraction."""
    members = {}
    physical_offset = 0
    for i, member in enumerate(tar):
        require(i < 2, 'extra archive member')
        # tarfile transparently consumes GNU LongLink/PAX extension headers.
        # Installed prep writes two direct regular headers only. These physical
        # offsets detect hidden headers before/between the visible members.
        require(member.offset == physical_offset and member.offset_data == member.offset + 512,
                'hidden/extended/noncontiguous physical tar header')
        require(member.type in (tarfile.REGTYPE, tarfile.AREGTYPE),
                'noncanonical tar member type')
        physical_offset = member.offset_data + ((member.size + 511) // 512) * 512
        require(member.name in ('meta.json', 'pred.h5ad.zst') and member.name not in members,
                'duplicate/unsafe/unexpected archive member')
        require(member.isfile() and not member.linkname and member.sparse is None,
                'archive member is not a regular nonsparse file')
        require(not member.pax_headers, 'unsupported extended archive metadata')
        require(type(member.size) is int and 0 < member.size <= archive_size, 'invalid archive member size')
        if member.name == 'meta.json':
            require(member.size <= META_LIMIT, 'oversized .vcc metadata')
        members[member.name] = member
    require(set(members) == {'meta.json', 'pred.h5ad.zst'}, 'required archive members missing')
    return members


def validate_tar_tail(handle, members, archive_size):
    end = max(m.offset_data + ((m.size + 511) // 512) * 512 for m in members.values())
    require(archive_size >= end + 1024, 'tar end markers missing')
    handle.seek(end)
    while True:
        data = handle.read(BUFFER)
        if not data:
            break
        require(not any(data), 'unexpected nonzero data after tar members')


def decoded_byte_ceiling(raw_header):
    """Header-derived CSR upper bound plus bounded HDF5/obs metadata allowance."""
    for name in ('nnz', 'n_obs', 'n_vars', 'raw_bytes', 'data_itemsize', 'indices_itemsize'):
        require(type(raw_header.get(name)) is int and raw_header[name] > 0, 'invalid prediction header:' + name)
    payload = (raw_header['nnz'] * (max(4, raw_header['data_itemsize']) +
                                  max(8, raw_header['indices_itemsize'])) + (raw_header['n_obs'] + 1) * 8)
    return max(payload, raw_header['raw_bytes']) + 256 * 2**20


def require_disk(temp_parent, ceiling, *, disk_usage=shutil.disk_usage, reserve=8 * GIB):
    require(type(ceiling) is int and ceiling > 0, 'invalid decompression ceiling')
    free = disk_usage(temp_parent).free
    require(free >= ceiling + reserve, 'insufficient disk for bounded decoded payload and reserve')
    return dict(free_bytes=free, decoded_ceiling_bytes=ceiling, reserve_bytes=reserve)


def validate_zstd_frame(stream, compressed_size, decoded_ceiling):
    """Prove a complete single ordinary zstd frame before bounded decoding.

    stream_reader does not expose an EOF flag and silently accepts an incomplete
    final checksum in the installed package. Parse only the format's bounded
    header and3-byte block headers, seeking over payload bytes. The real decoder
    still validates compressed block content/checksum; this proves exact frame
    completion and excludes an ignored/truncated suffix or extra frame.
    """
    stream.seek(0)

    def read_exact(n):
        require(n <= 8 and stream.tell() + n <= compressed_size, 'truncated zstd frame/header/checksum')
        value = stream.read(n)
        require(len(value) == n, 'truncated zstd frame/header/checksum')
        return value

    require(read_exact(4) == b'\x28\xb5\x2f\xfd', 'one ordinary zstd frame required')
    descriptor = read_exact(1)[0]
    require(descriptor & 0x18 == 0, 'reserved/unused zstd descriptor bit')
    fcs_flag, single = descriptor >> 6, bool(descriptor & 0x20)
    checksum = bool(descriptor & 4)
    dict_flag = descriptor & 3
    require(dict_flag == 0, 'dictionary-compressed artifact is not the installed prep format')
    window = None
    if not single:
        wd = read_exact(1)[0]
        base = 1 << (10 + (wd >> 3))
        window = base + (base >> 3) * (wd & 7)
    fcs_bytes = (1 if single else 0) if fcs_flag == 0 else (2, 4, 8)[fcs_flag - 1]
    content_size = int.from_bytes(read_exact(fcs_bytes), 'little') if fcs_bytes else None
    if fcs_flag == 1:
        content_size += 256
    if single:
        window = content_size
    require(window is not None and 0 <= window <= 64 * 2**20, 'zstd window exceeds64MiB bound')
    require(content_size is None or content_size <= decoded_ceiling, 'zstd announced content exceeds ceiling')
    blocks = 0
    # Installed level3 copy_stream writes normal-size blocks. Bound parser work
    # as well as bytes; this ceiling does not tune any scientific metric.
    max_blocks = max(1024, 4 * (decoded_ceiling // (128 * 2**10) + 1) + 1024)
    while True:
        header = int.from_bytes(read_exact(3), 'little')
        last, kind, size = bool(header & 1), (header >> 1) & 3, header >> 3
        require(kind != 3 and size <= 128 * 2**10, 'reserved/oversized zstd block')
        payload_size = 1 if kind == 1 else size
        destination = stream.tell() + payload_size
        require(destination <= compressed_size, 'truncated zstd block payload')
        stream.seek(destination)
        require(stream.tell() == destination, 'zstd payload seek incomplete')
        blocks += 1
        require(blocks <= max_blocks, 'zstd block-header count exceeds bounded parser work')
        if last:
            break
    if checksum:
        read_exact(4)
    require(stream.tell() == compressed_size, 'unexpected extra zstd frame/trailing compressed data')
    stream.seek(0)
    return dict(status='PASS', frames=1, blocks=blocks, checksum_present=checksum,
                frame_content_size=content_size, window_size_bytes=window)


def decode_archive(path, decoded_path, *, ceiling, zstd_module=None):
    """Decompress a single checked member in bounded buffers; never extractall."""
    path, decoded_path = Path(path), Path(decoded_path)
    before = path.stat()
    require(not decoded_path.exists(), 'decoded destination already exists')
    zstd = zstd_module or load_zstandard()
    digest = hashlib.sha256()
    written = 0
    with path.open('rb') as raw:
        with tarfile.open(fileobj=raw, mode='r:') as tar:
            members = archive_members(tar, before.st_size)
            validate_tar_tail(raw, members, before.st_size)
            mf = tar.extractfile(members['meta.json'])
            require(mf is not None, 'metadata member unreadable')
            with mf:
                data = mf.read(META_LIMIT + 1)
            require(len(data) == members['meta.json'].size and len(data) <= META_LIMIT, 'metadata size mismatch')
            meta = json_bytes(data)
            require(isinstance(meta, dict), 'metadata JSON object required')
            compressed = tar.extractfile(members['pred.h5ad.zst'])
            require(compressed is not None, 'payload member unreadable')
            framing = validate_zstd_frame(compressed, members['pred.h5ad.zst'].size, ceiling)
            with compressed, decoded_path.open('xb') as dest:
                # Installed backend forwards this value to
                # ZSTD_DCtx_setMaxWindowSize (bytes), despite its stale KiB
                # docstring. A2MiB-frame regression test catches unit mistakes.
                decompressor = zstd.ZstdDecompressor(max_window_size=64 * 2**20)
                with decompressor.stream_reader(compressed, read_across_frames=True, closefd=False) as reader:
                    while True:
                        block = reader.read(BUFFER)
                        if not block:
                            break
                        require(written + len(block) <= ceiling, 'decoded payload exceeds header-derived byte ceiling')
                        dest.write(block)
                        digest.update(block)
                        written += len(block)
                require(compressed.tell() == members['pred.h5ad.zst'].size, 'compressed payload not completely consumed')
                require(framing['frame_content_size'] is None or framing['frame_content_size'] == written,
                        'decoded bytes differ from zstd announced content size')
                dest.flush()
                os.fsync(dest.fileno())
    require(written > 0, 'empty decoded prediction')
    after = path.stat()
    require((before.st_dev, before.st_ino, before.st_size, before.st_mtime_ns) ==
            (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns), 'archive changed while decoding')
    return dict(metadata=meta, decoded_bytes=written, decoded_file_sha256=digest.hexdigest(),
                ceiling_bytes=ceiling, max_buffer_bytes=BUFFER, archive_stable_during_decode=True,
                zstd_frame_completion=framing)


def check_decoded(scan, raw_audit, meta):
    """Exact semantic/block/value proof; obs indices intentionally follow prep."""
    raw = raw_audit['output']
    require(scan['shape'] == raw['shape'], 'decoded shape mismatch')
    require(scan['semantic_sha256'] == raw['semantic_sha256'], 'decoded semantic mismatch')
    require(scan['var_names_sha256'] == raw['var_names_sha256'] and
            scan['obs_layout_sha256'] == raw['obs_layout_sha256'], 'decoded axis/target/context order mismatch')
    expected = raw_audit['block_comparison']['rows']
    require(len(scan['blocks']) == len(expected), 'decoded block count mismatch')
    for actual, baseline in zip(scan['blocks'], expected):
        require(all(actual[k] == baseline[k] for k in ('block', 'context', 'target', 'rows', 'sha256', 'total', 'nnz')),
                'decoded block differs from fresh raw prediction')
    require(scan['stored_entries'] == raw['stored_entries'], 'decoded stored entries changed')
    require(scan['max_counts_per_cell'] == raw['max_counts_per_cell'] and
            all(scan[k] == 0 for k in ('negative_values', 'non_integer_values', 'nan_values', 'inf_values')),
            'decoded count/value contract failed')
    validate_meta(meta, nnz=scan['stored_entries'], n_obs=scan['shape'][0], n_vars=scan['shape'][1])
    return dict(status='PASS', blocks_verified=len(expected), semantic_sha256=scan['semantic_sha256'],
                stored_entries=scan['stored_entries'], shape=scan['shape'],
                total_umi_per_context={c: sum(b['total'] for b in scan['blocks'] if b['context'] == c)
                                       for c in sorted({b['context'] for b in scan['blocks']})})


def read_raw_header(path, raw_audit):
    import h5py
    with h5py.File(path, 'r') as f:
        x = f['X']
        shape = list(map(int, x.attrs['shape']))
        require(shape == [360000, 18533] == raw_audit['output']['shape'], 'raw header shape differs')
        nnz = len(x['data'])
        require(nnz == len(x['indices']) == raw_audit['output']['stored_entries'], 'raw header nnz differs')
        require(len(x['indptr']) == shape[0] + 1, 'raw header CSR pointers differ')
        return dict(nnz=nnz, n_obs=shape[0], n_vars=shape[1], raw_bytes=path.stat().st_size,
                    data_itemsize=x['data'].dtype.itemsize, indices_itemsize=x['indices'].dtype.itemsize)


def require_empty_auxiliary_groups(path):
    """Validate the installed prep writer's complete metadata key contract.

    No X values are loaded here. The bounded scanner separately proves values,
    dimensions, indices, row order and exact target/context vectors. Standard
    encoding annotations may be absent in old tiny hand-built fixtures; any
    present annotation must match the installed AnnData writer. This does not
    allow extra arbitrary metadata keys, attributes or external dependencies.
    """
    import h5py
    import numpy as np

    seen = set()

    def attrs(node, allowed, encoding=None):
        require(set(node.attrs) <= set(allowed), 'unexpected metadata attributes:' + node.name)
        if encoding is not None:
            for key, expected in zip(('encoding-type', 'encoding-version'), encoding):
                if key in node.attrs:
                    value = node.attrs[key]
                    require(isinstance(value, (str, bytes)), 'nonscalar encoding metadata:' + node.name)
                    value = value.decode('utf-8') if isinstance(value, bytes) else value
                    require(value == expected, 'unexpected encoding metadata:' + node.name)

    def child(group, name, *, group_expected=False):
        require(isinstance(group.get(name, getlink=True), h5py.HardLink),
                'soft/external HDF5 link:' + group.name + '/' + name)
        node = group[name]
        require(isinstance(node, h5py.Group if group_expected else h5py.Dataset),
                'unexpected HDF5 node kind:' + node.name)
        address = h5py.h5o.get_info(node.id).addr
        require(address not in seen, 'aliased HDF5 object:' + node.name)
        seen.add(address)
        if isinstance(node, h5py.Dataset):
            require(not node.is_virtual and not node.external,
                    'external/virtual HDF5 dataset:' + node.name)
        return node

    def strings(node):
        require(isinstance(node, h5py.Dataset) and node.ndim == 1
                and node.dtype.kind in ('O', 'S', 'U'), 'metadata string vector required:' + node.name)
        attrs(node, {'encoding-type', 'encoding-version'}, ('string-array', '0.2.0'))

    def vector(group, name):
        require(isinstance(group.get(name, getlink=True), h5py.HardLink),
                'soft/external HDF5 metadata link:' + group.name + '/' + name)
        is_group = isinstance(group[name], h5py.Group)
        node = child(group, name, group_expected=is_group)
        if not is_group:
            strings(node)
            return
        require(set(node) == {'codes', 'categories'}, 'unlisted categorical metadata:' + node.name)
        attrs(node, {'encoding-type', 'encoding-version', 'ordered'}, ('categorical', '0.2.0'))
        if 'ordered' in node.attrs:
            require(isinstance(node.attrs['ordered'], (bool, np.bool_)),
                    'categorical ordered attribute must be boolean')
        codes = child(node, 'codes')
        categories = child(node, 'categories')
        require(codes.ndim == 1 and codes.dtype.kind in ('i', 'u'), 'categorical integer codes required')
        attrs(codes, {'encoding-type', 'encoding-version'}, ('array', '0.2.0'))
        strings(categories)
        if name == 'context':
            require(len(categories) <= 3, 'nonvalidation/extra unused context categories')
            values = [v.decode('utf-8') if isinstance(v, bytes) else str(v) for v in categories[:]]
            require(set(values) <= {'A', 'B', 'C'}, 'nonvalidation/unused final context category')

    with h5py.File(path, 'r') as f:
        require({'X', 'obs', 'var'} <= set(f) <=
                {'X', 'obs', 'var', 'uns', 'obsm', 'obsp', 'varm', 'varp', 'layers'},
                'unexpected decoded H5AD top-level metadata')
        attrs(f, {'encoding-type', 'encoding-version'}, ('anndata', '0.1.0'))
        seen.add(h5py.h5o.get_info(f.id).addr)
        x = child(f, 'X', group_expected=True)
        require(set(x) == {'data', 'indices', 'indptr'}, 'unlisted CSR dataset/metadata')
        attrs(x, {'encoding-type', 'encoding-version', 'shape'}, ('csr_matrix', '0.1.0'))
        for key in ('data', 'indices', 'indptr'):
            node = child(x, key)
            attrs(node, {'encoding-type', 'encoding-version'}, ('array', '0.2.0'))
        for group_name, columns in (('obs', ['target_gene', 'context']), ('var', [])):
            group = child(f, group_name, group_expected=True)
            require(set(group) == {'_index', *columns}, 'unlisted dataframe dataset:' + group.name)
            attrs(group, {'_index', 'column-order', 'encoding-type', 'encoding-version'},
                  ('dataframe', '0.2.0'))
            index = group.attrs.get('_index', '_index')
            require(isinstance(index, (str, bytes)) and index in ('_index', b'_index'),
                    'unexpected dataframe index field:' + group.name)
            column_order = [v.decode('utf-8') if isinstance(v, bytes) else str(v)
                            for v in group.attrs.get('column-order', [])]
            require(column_order == columns, 'unexpected dataframe column order:' + group.name)
            strings(child(group, '_index'))
            for name in columns:
                vector(group, name)
        for key in ('uns', 'obsm', 'obsp', 'varm', 'varp', 'layers'):
            if key in f:
                group = child(f, key, group_expected=True)
                require(not list(group), 'nonempty decoded auxiliary/final/mock metadata')
                attrs(group, {'encoding-type', 'encoding-version'}, ('dict', '0.1.0'))
    return dict(status='PASS', metadata_contract='installed_prep_slim_h5ad_v2',
                unknown_metadata_keys=0, external_links=0, aliased_objects=0,
                unused_final_context_categories=0)


def require_controller_source_bindings(controller, manifest, full_prep_result_sha256):
    bindings = manifest['runtime_bindings']
    require(controller.get('prep_result_sha256') == full_prep_result_sha256,
            'prep controller internal full-result SHA mismatch')
    require(controller.get('controller_sha256') == manifest['sources'][bindings['prep_controller']] and
            controller.get('prep_helper_sha256') == manifest['sources'][bindings['prep_helper']] and
            controller.get('power_helper_sha256') == manifest['sources'][bindings['power_helper']],
            'prep controller/helper code mismatch')


def require_prep_safety_receipt(safety, full, manifest):
    """Verify actual lifecycle cleanup evidence without touching live scopes."""
    require(safety.get('schema') == 'uniform_cap_lifecycle_safety_v2/1' and
            safety.get('kind') == 'prep' and safety.get('real_execute_requested') is True and
            type(safety.get('underlying_returncode')) is int and safety['underlying_returncode'] == 0,
            'actual full-prep lifecycle safety receipt missing/failed')
    require(safety.get('safe_to_restore') is True and safety.get('power_restore_deferred') is False and
            safety.get('cleanup_status') == 'OWNED_SCOPE_VERIFIED_INACTIVE_AND_EMPTY',
            'full-prep scope cleanup/power safety not proved')
    membership = full.get('effective_scope', {}).get('membership')
    require(isinstance(membership, str) and membership.startswith('/'), 'full-prep membership unknown')
    unit = membership.rsplit('/', 1)[-1]
    require(re.fullmatch(r'vcc-mock-def-full-prep-uco-full-\d{14}\.scope', unit) is not None
            and safety.get('scope_unit') == unit, 'full-prep safety scope identity mismatch')
    evidence = safety.get('cleanup_evidence')
    require(isinstance(evidence, list) and evidence and isinstance(evidence[-1], dict),
            'full-prep cleanup evidence missing')
    last = evidence[-1]
    require(last.get('unit') == unit and last.get('status') == 'OWNED_SCOPE_VERIFIED_INACTIVE_AND_EMPTY',
            'full-prep final cleanup proof mismatch')
    state = last.get('verified_state', {})
    require(isinstance(state, dict) and state.get('ActiveState') == 'inactive',
            'full-prep final scope not observed inactive')
    if state.get('LoadState') == 'not-found':
        require(state.get('ControlGroup') == '', 'collected full-prep scope state inconsistent')
    else:
        require(state.get('LoadState') == 'loaded' and state.get('query_returncode') == 0 and
                isinstance(state.get('ControlGroup'), str) and
                (not state['ControlGroup'] or state['ControlGroup'].endswith('/' + unit)),
                'full-prep cleanup scope observation inconsistent')
    bindings, sources = manifest['runtime_bindings'], manifest['sources']
    require(safety.get('wrapper_sha256') == sources[bindings['lifecycle_wrapper']] and
            safety.get('lifecycle_safety_sha256') == sources[bindings['lifecycle_safety']],
            'full-prep lifecycle code SHA mismatch')
    expected_original = {
        'prep_readiness/prep_controller.py': sources[bindings['prep_controller']],
        'prep_readiness/candidate_prep.py': sources[bindings['prep_helper']],
        'render_readiness/render_launcher.py': sources[bindings['power_helper']],
    }
    require(safety.get('original_source_sha256') == expected_original,
            'full-prep original source bindings mismatch')
    for name in ('numerical_threshold_changes', 'resource_limit_changes', 'model_argv_changes',
                 'heavy_process_exemptions_added_by_this_wrapper', 'submit_count', 'upload_count',
                 'credential_reads'):
        require(type(safety.get(name)) is int and safety[name] == 0, 'nonzero lifecycle counter:' + name)
    require(full.get('thresholds') == EXPECTED_PREP_THRESHOLDS,
            'full-prep accepted watchdog thresholds changed')
    return dict(status='PASS', scope_unit=unit, cleanup_status=safety['cleanup_status'],
                safe_to_restore=True, power_restore_deferred=False)


def require_execution_binding(binding, manifest, observation):
    """Bind the exact credential-free root driver and evidenced IDE classifier."""
    require(binding.get('kind') == 'prep' and binding.get('execute_requested') is True and
            type(binding.get('underlying_returncode')) is int and binding['underlying_returncode'] == 0,
            'actual full-prep execution binding missing/failed')
    roles, sources = manifest['runtime_bindings'], manifest['sources']
    require(binding.get('driver_sha256') == sources[roles['root_driver']],
            'root driver source identity mismatch')
    expected_pins = {str(Path(roles[name]).relative_to(BASE)): sources[roles[name]]
                     for name in ('lifecycle_wrapper', 'lifecycle_safety', 'process_classifier')}
    require(binding.get('source_pins') == expected_pins and
            binding.get('classification_evidence_sha256') == CLASSIFICATION_EVIDENCE_SHA,
            'root driver operational/evidence source pins mismatch')
    for name in ('credential_reads', 'submit_count', 'upload_count', 'safe_mutations', 'plan_changes',
                 'scientific_threshold_changes', 'watchdog_threshold_changes', 'resource_limit_changes'):
        require(type(binding.get(name)) is int and binding[name] == 0, 'nonzero execution counter:' + name)
    require(binding.get('build_waste_risk') == 'OPERATOR_ACCEPTED_RISK' and
            binding.get('account') == binding.get('quota') == 'UNKNOWN',
            'root execution build/auth policy mismatch')
    events = binding.get('classification_events')
    require(isinstance(events, list), 'root classification evidence missing')
    identity_keys = ('pid', 'ppid', 'uid', 'exe', 'start_ticks')
    pinned = observation.get('after')
    require(isinstance(pinned, dict) and all(key in pinned for key in identity_keys),
            'pinned IDE observation identity missing')
    for event in events:
        require(isinstance(event, dict) and event.get('event') == 'RESIDENT_IDE_PROCESS_CLASSIFIED' and
                event.get('evidence_sha256') == CLASSIFICATION_EVIDENCE_SHA and
                event.get('identity') == {key: pinned[key] for key in identity_keys},
                'root IDE classification identity/evidence mismatch')
        cpu = event.get('cpu_core_fraction')
        require(type(cpu) in (int, float) and math.isfinite(cpu) and 0 <= cpu <= 0.50,
                'root IDE classification activity invalid')
        for key in ('read_bytes_delta', 'write_bytes_delta'):
            require(type(event.get(key)) is int and 0 <= event[key] <= 2**20,
                    'root IDE classification IO invalid')
    return dict(status='PASS', driver_sha256=binding['driver_sha256'],
                operational_source_pins=expected_pins, classification_events_verified=len(events),
                classification_evidence_sha256=CLASSIFICATION_EVIDENCE_SHA)


def validate_proofs(args):
    manifest = source_manifest(args.source_manifest_sha256)
    require(sha(PLAN) == PLAN_SHA and PLAN.stat().st_mode & 0o222 == 0, 'immutable plan mismatch')
    metadata = read_json(BASE / 'CANDIDATE_METADATA.json', META_SHA)
    authorization = read_json(BASE / 'RESOURCE_AUTHORIZATION.json', AUTHORIZATION_SHA)
    require(authorization['explicit_user_approval'] is True and authorization['plan_sha256'] == PLAN_SHA,
            'resource approval mismatch')
    require(sha(WATCHDOG) == WATCHDOG_SHA, 'accepted watchdog source changed')
    raw = read_json(args.output_audit, args.output_audit_sha256)
    require(raw.get('status') == 'PASS' and raw.get('eligible_for_prep') is True and
            raw.get('candidate') == 'uniform-cap-only-v1' and raw.get('plan_sha256') == PLAN_SHA
            and raw.get('input_metadata_sha256') == META_SHA and raw.get('auditor_sha256') == SCANNER_SHA,
            'fresh raw output audit missing/wrong provenance')
    require(raw['block_comparison']['status'] == 'PASS' and raw['block_comparison']['changed_blocks'] == 185
            and raw['block_comparison']['unchanged_blocks'] == 715
            and len(raw['block_comparison']['rows']) == 900, 'one-variable output audit not complete')
    require(raw['output']['shape'] == [360000, 18533] and raw['output']['stored_entries'] <= 2520000000,
            'raw output dimensions/resource admission mismatch')
    prediction = RUN / 'prediction.h5ad'
    regular_local(prediction, RUN)
    require(raw.get('prediction') == str(prediction), 'wrong raw prediction path')
    require(sha(prediction) == raw['prediction_sha256'], 'fresh raw prediction bytes changed')
    require((RUN / 'prediction.sha256').read_text().strip() == raw['prediction_sha256'], 'raw SHA sidecar mismatch')
    full = read_json(args.full_prep_result, args.full_prep_result_sha256)
    require(args.full_prep_result.resolve() == RUN / 'prep_watch/full/RESULT.json', 'wrong full prep result path')
    require(full.get('status') == 'PASS' and full.get('mode') == 'full' and full.get('candidate') ==
            'uniform-cap-only-v1' and full.get('plan_sha256') == PLAN_SHA and
            full.get('prediction_sha256') == raw['prediction_sha256'] and full.get('watchdog_sha256') == WATCHDOG_SHA,
            'full prep PASS identity mismatch')
    require(full.get('watch', {}).get('wrapper_rc') == 0 and not full['watch'].get('stops') and
            not full['watch'].get('journal_oom_lines') and full.get('scope_result', {}).get('rc') == 0,
            'full prep watchdog/exit gate did not pass')
    scope = full.get('effective_scope', {})
    require(scope.get('effective_memory_max') == scope.get('effective_memory_swap_max') == 'max',
            'full prep effective resource scope not proved')
    controller = read_json(args.prep_controller_receipt, args.prep_controller_receipt_sha256)
    require(controller.get('status') == 'PREP_PASS_PENDING_INDEPENDENT_ARTIFACT_AUDIT' and
            controller.get('mode') == 'full' and controller.get('plan_sha256') == PLAN_SHA and
            controller.get('prediction_sha256') == raw['prediction_sha256'] and
            controller.get('authorization_sha256') == AUTHORIZATION_SHA and controller.get('prep_result_status') == 'PASS'
            and controller.get('prep_result_path') == str(args.full_prep_result), 'prep controller identity mismatch')
    require_controller_source_bindings(controller, manifest, args.full_prep_result_sha256)
    require(args.prep_safety_receipt.resolve().parent == args.prep_controller_receipt.resolve().parent
            and args.prep_safety_receipt.name == 'SAFETY_V2_RESULT.json',
            'full-prep safety receipt must accompany actual controller receipt')
    safety = read_json(args.prep_safety_receipt, args.prep_safety_receipt_sha256)
    lifecycle_proof = require_prep_safety_receipt(safety, full, manifest)
    require(args.prep_execution_binding.resolve().parent == args.prep_controller_receipt.resolve().parent
            and args.prep_execution_binding.name == 'EXECUTION_BINDING.json',
            'full-prep execution binding must accompany actual controller receipt')
    execution_binding = read_json(args.prep_execution_binding, args.prep_execution_binding_sha256)
    observation = read_json(CLASSIFICATION_EVIDENCE, CLASSIFICATION_EVIDENCE_SHA)
    execution_proof = require_execution_binding(execution_binding, manifest, observation)
    require(args.vcc == RUN / 'uniform_cap_only_v1.vcc', 'wrong candidate .vcc path')
    vstat = regular_local(args.vcc, RUN)
    digest = sha(args.vcc)
    sidecar, record_path = Path(str(args.vcc) + '.sha256'), Path(str(args.vcc) + '.record.json')
    regular_local(sidecar, RUN)
    regular_local(record_path, RUN)
    record = read_json(record_path)
    require(sidecar.read_text().strip() == record.get('vcc_sha256') == full.get('vcc_sha256') == digest,
            '.vcc SHA differs across actual bytes/sidecar/prep receipts')
    require(vstat.st_size == record.get('bytes') == full.get('vcc_bytes'), '.vcc byte size mismatch')
    require(record.get('vcc') == str(args.vcc) and record.get('prediction_sha256') == raw['prediction_sha256']
            and record.get('plan_sha256') == PLAN_SHA and record.get('watchdog_sha256') == WATCHDOG_SHA
            and record.get('prep_contexts') == 'A,B,C' and record.get('prep_cells_per_pert') == 400
            and record.get('prep_gene_dim') == 18533, 'prep record panel/identity mismatch')
    require(all(rec.get('submit_count') == rec.get('upload_count') == 0 for rec in (record, full, raw, controller)),
            'candidate submission/upload count is not zero')
    require(not list(RUN.glob('*.submit*')) and not list(RUN.glob('*.entry*')), 'candidate entry/submission evidence exists')
    require(sha(metadata['spec_path']) == metadata['spec_file_sha256'], 'spec file changed')
    for rel, digest_source in metadata['code_sha256'].items():
        require(sha(WORKTREE / rel) == digest_source, 'production code/config hash changed')
    spec = read_json(metadata['spec_path'])
    contexts = [(c['context_id'], c['targets']) for c in spec['contexts']]
    require([c for c, _ in contexts] == ['A', 'B', 'C'] and all(len(ts) == 300 for _, ts in contexts)
            and len(spec['gene_axis']['genes']) == 18533, 'wrong validation spec')
    require(spec['extra'].get('mock_only') is not True and spec['extra'].get('submission_allowed') is not False
            and spec['extra'].get('submit_allowed') is not False,
            'spec contains mock/final submission prohibition')
    return dict(source_manifest=manifest, raw=raw, full=full, record=record, controller=controller,
                safety=safety, lifecycle_proof=lifecycle_proof,
                execution_binding=execution_binding, execution_proof=execution_proof,
                metadata=metadata, spec=spec, contexts=contexts, vcc_sha256=digest,
                vcc_bytes=vstat.st_size, prediction=prediction)


def freeze_success(vcc, sidecars, output_dir, result):
    """Called only after every independent check has passed; no old bytes edited."""
    require(result.get('status') == 'PASS' and result.get('independent_payload_status') == 'PASS',
            'cannot freeze a failing/incomplete audit')
    targets = [Path(vcc), *map(Path, sidecars)]
    before = {str(p): sha(p) for p in targets}
    require(before[str(vcc)] == result['vcc_sha256'], 'artifact changed before freeze')
    metadata = dict(candidate='uniform-cap-only-v1', validation_experiment=True,
                    contexts=['A', 'B', 'C'], targets_per_context=300, cells_per_target=400, genes=18533,
                    mock_only=False, submission_allowed=True, not_final_def_artifact=True,
                    human_ephemeral_auth_required=True, account='UNKNOWN', quota='UNKNOWN',
                    candidate_status='READY_FOR_HUMAN_AUTH_AND_SUBMIT',
                    operator_status='STOP_PENDING_HUMAN_EPHEMERAL_AUTH',
                    vcc_sha256=result['vcc_sha256'], plan_sha256=PLAN_SHA,
                    submit_count=0, upload_count=0,
                    meaning='Content/admissibility checks passed; this receipt never bypasses human auth, team ID, quota or validation acceptance.')
    validation_path = output_dir / 'validation_metadata.json'
    write_new(validation_path, metadata)
    for p in targets:
        p.chmod(0o444)
        require(p.stat().st_mode & 0o222 == 0, 'artifact freeze permission verification failed')
        require(sha(p) == before[str(p)], 'artifact/sidecar bytes changed during freeze')
    validation_path.chmod(0o444)
    result.update(artifact_status='READY_FOR_HUMAN_AUTH_AND_SUBMIT',
                  operator_status='STOP_PENDING_HUMAN_EPHEMERAL_AUTH',
                  frozen_files_sha256=before, validation_metadata_sha256=sha(validation_path),
                  frozen_utc=timestamp(), full_prep_record_independent_field='Historical PENDING preserved; superseded only by this new independent audit')
    audit_path = output_dir / 'ARTIFACT_AUDIT.json'
    write_new(audit_path, result)
    audit_path.chmod(0o444)
    complete_path = output_dir / 'COMPLETE.json'
    write_new(complete_path, dict(status='COMPLETE', candidate='uniform-cap-only-v1',
        candidate_status='READY_FOR_HUMAN_AUTH_AND_SUBMIT', operator_status='STOP_PENDING_HUMAN_EPHEMERAL_AUTH',
        artifact_audit_sha256=sha(audit_path), validation_metadata_sha256=sha(validation_path),
        vcc_sha256=result['vcc_sha256'], plan_sha256=PLAN_SHA, submit_count=0, upload_count=0))
    complete_path.chmod(0o444)
    with (output_dir / 'COMPLETE').open('x') as f:
        f.write(sha(complete_path) + '\n')
    (output_dir / 'COMPLETE').chmod(0o444)
    return result


def execute_real(args):
    require(args.output_dir is not None and args.output_dir.parent.resolve() == HERE
            and args.output_dir.resolve().is_relative_to(HERE), 'new direct artifact_audit child required')
    args.output_dir.mkdir(exist_ok=False)
    started = time.monotonic()
    result = dict(status='FAIL', independent_payload_status='NOT_EVALUATED',
                  artifact_status='INDEPENDENT_AUDIT_PENDING', submit_count=0, upload_count=0,
                  credentials_read=0, network_requests=0, auth_calls=0, started_utc=timestamp())
    decoded = None
    try:
        proof = validate_proofs(args)
        header = read_raw_header(proof['prediction'], proof['raw'])
        ceiling = decoded_byte_ceiling(header)
        # All decoded data is on the private candidate's large disk, never /tmp.
        temp_parent = RUN / 'artifact_audit_tmp'
        require(not temp_parent.is_symlink() and temp_parent.resolve().is_relative_to(RUN.resolve()), 'bad audit temp root')
        temp_parent.mkdir(exist_ok=True)
        require(temp_parent.stat().st_dev == RUN.stat().st_dev, 'audit temp disk differs from candidate disk')
        disk = require_disk(temp_parent, ceiling)
        temp = temp_parent / args.output_dir.name
        temp.mkdir(exist_ok=False)
        decoded = temp / 'decoded_prediction.h5ad'
        stream = decode_archive(args.vcc, decoded, ceiling=ceiling)
        validate_meta(stream['metadata'], nnz=header['nnz'], n_obs=360000, n_vars=18533)
        require_empty_auxiliary_groups(decoded)
        scanner = load_scanner()
        scan = scanner.scan_prediction(decoded, proof['spec']['gene_axis']['genes'], proof['contexts'],
                                       allow_exact_float=True, obs_index_mode='numeric')
        comparison = check_decoded(scan, proof['raw'], stream['metadata'])
        require(comparison['blocks_verified'] == 900 and comparison['shape'] == [360000, 18533],
                'full decoded panel not verified')
        require(sha(args.vcc) == proof['vcc_sha256'] and sha(PLAN) == PLAN_SHA,
                'artifact or plan changed during independent audit')
        source_manifest(args.source_manifest_sha256)
        result.update(status='PASS', independent_payload_status='PASS',
            plan_sha256=PLAN_SHA, vcc=str(args.vcc), vcc_sha256=proof['vcc_sha256'], vcc_bytes=proof['vcc_bytes'],
            prediction_sha256=proof['raw']['prediction_sha256'], output_audit_sha256=args.output_audit_sha256,
            full_prep_result_sha256=args.full_prep_result_sha256,
            prep_controller_receipt_sha256=args.prep_controller_receipt_sha256,
            prep_safety_receipt_sha256=args.prep_safety_receipt_sha256,
            lifecycle_safety_proof=proof['lifecycle_proof'],
            prep_execution_binding_sha256=args.prep_execution_binding_sha256,
            root_execution_proof=proof['execution_proof'],
            source_manifest_sha256=args.source_manifest_sha256, scanner_sha256=SCANNER_SHA,
            watchdog_sha256=WATCHDOG_SHA, raw_header=header, disk=disk, decompression=stream,
            payload_comparison=comparison, decoded_path=str(decoded), decoded_payload_deleted_after_success=True,
            account='UNKNOWN', quota='UNKNOWN', human_auth_required=True,
            elapsed_s=time.monotonic() - started, maxrss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            finished_utc=timestamp())
        # Delete only the successful audit's own newly created temporary decode.
        decoded.unlink()
        temp.rmdir()
        return freeze_success(args.vcc, [Path(str(args.vcc) + '.sha256'), Path(str(args.vcc) + '.record.json')],
                              args.output_dir, result)
    except Exception as error:
        result.update(status='FAIL', artifact_status='INDEPENDENT_ARTIFACT_AUDIT_FAILED_NO_SUBMIT',
                      failure_type=type(error).__name__, failure=str(error),
                      decoded_partial_preserved=str(decoded) if decoded and decoded.exists() else None,
                      elapsed_s=time.monotonic() - started,
                      maxrss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, finished_utc=timestamp())
        failure_path = args.output_dir / 'ARTIFACT_AUDIT_FAILED.json'
        write_new(failure_path, result)
        return result


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--execute-real-audit', action='store_true')
    parser.add_argument('--vcc', type=Path)
    for name in ('full-prep-result', 'output-audit', 'prep-controller-receipt',
                 'prep-safety-receipt', 'prep-execution-binding'):
        parser.add_argument('--' + name, type=Path)
        parser.add_argument('--' + name + '-sha256')
    parser.add_argument('--source-manifest-sha256')
    parser.add_argument('--output-dir', type=Path)
    args = parser.parse_args()
    if args.execute_real_audit:
        required = ('vcc', 'full_prep_result', 'full_prep_result_sha256', 'output_audit', 'output_audit_sha256',
                    'prep_controller_receipt', 'prep_controller_receipt_sha256', 'source_manifest_sha256', 'output_dir')
        required += ('prep_safety_receipt', 'prep_safety_receipt_sha256')
        required += ('prep_execution_binding', 'prep_execution_binding_sha256')
        for name in required:
            if getattr(args, name) is None:
                parser.error('--execute-real-audit requires --' + name.replace('_', '-'))
    return args


if __name__ == '__main__':
    arguments = parse_args()
    if not arguments.execute_real_audit:
        print(json.dumps(dict(status='CHECK_ONLY_NO_REAL_AUDIT_OR_FREEZE', execution_opt_in_required=True,
                              implementation_status='PROVISIONAL_UNTIL_REAL_INTEGRATION_VERIFIED',
                              credentials_read=0, network_requests=0, submit_count=0, upload_count=0)))
        raise SystemExit(0)
    result = execute_real(arguments)
    print(json.dumps({k: result[k] for k in ('status', 'artifact_status', 'elapsed_s', 'maxrss_kib')}))
    raise SystemExit(0 if result['status'] == 'PASS' else 1)
