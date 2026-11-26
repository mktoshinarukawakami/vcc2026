"""Path A: fresh D differences and the exact pinned emitter control moments.

No real computation runs at import. compute_expected is called once by the
separate scoped operator audit. No prediction/production/Safe file is written.
"""
import ast
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import uuid

import h5py
import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
BUILD = HERE.parent / 'uniform_cap_only_v1_build_20261019T123950Z'
META = BUILD / 'CANDIDATE_METADATA.json'
META_SHA = 'e7236bbcb2474df69710520d2e3b79c912a7b85180b23aa0f49c47d1e34f33ff'
AUDIT = BUILD / 'coordinate_audit/attempt_01/COORDINATE_AUDIT.json'
AUDIT_SHA = '6a046fd2c00f79bbfd5b633b92b5295e126e8329ad7274521784ec40576b1c20'
SOURCE = Path('/home/user/vcc/worktrees/uniform-cap-only-v1/scripts/build_v11_dualmoment_render.py')
SOURCE_SHA = '3163571b932eb449505a29f6822f7594a5e1b45aaa43ad88384f482458a36756'
DECODER = BUILD / 'output_audit/audit_prediction.py'
DECODER_SHA = 'bf8f9fecf24e39287cf831e75aa618f0ef32d8f9859516c9c5daf407ec7c2008'
COORD_SHA = {
    'A': '37517e5f3dc66819f61f5a7bb8ace1921282415f10551d2defa5c3eb0985b570',
    'B': '194c01c1a064ba98e904dd0b618bb4082de2e13217d718608d6066bcdd3f769f',
    'C': '8d4596a014e57081342249894b58f8614c495fe060c84669a4b40ffe3fc0fde9',
}


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 2**20), b''):
            h.update(block)
    return h.hexdigest()


def snapshot(path):
    s = Path(path).stat()
    return tuple(getattr(s, key) for key in ('st_dev', 'st_ino', 'st_size', 'st_mtime_ns', 'st_ctime_ns'))


def frozen_json(path, expected, require_immutable=True):
    path = Path(path)
    require(path.is_file() and not path.is_symlink()
            and (not require_immutable or path.stat().st_mode & 0o222 == 0),
            'IMMUTABLE_METADATA_REQUIRED:' + str(path))
    require(path.stat().st_size <= 16 * 2**20, 'METADATA_SIZE_INVALID')
    raw = path.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == expected, 'METADATA_SHA_MISMATCH:' + str(path))
    return json.loads(raw)


def save(path, value):
    with Path(path).open('x') as handle:
        json.dump(value, handle, indent=2, allow_nan=False); handle.write('\n')
    Path(path).chmod(0o444)


def bits(value):
    return f'{int(np.asarray(value, dtype=np.float64).view(np.uint64)):016x}'


def load_control_moments():
    require(sha(SOURCE) == SOURCE_SHA, 'CONTROL_MOMENTS_SOURCE_SHA_MISMATCH')
    tree = ast.parse(SOURCE.read_text())
    matches = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == 'control_moments']
    require(len(matches) == 1 and not matches[0].decorator_list, 'CONTROL_MOMENTS_AST_MISMATCH')
    namespace = {'np': np}
    code = compile(ast.Module(body=matches, type_ignores=[]), str(SOURCE), 'exec', dont_inherit=True)
    exec(code, namespace)
    return namespace['control_moments']


class BackedControls:
    """Dense int64 semantics, with each materialized slice at most256 rows.

    Integer reductions are exact, with conservative count bounds preventing
    overflow. CSR densification precedes int64 conversion, just as in the actual
    caller (including float-typed duplicate-index summation, if present).
    The exact extracted source determines all float64 moment arithmetic.
    """
    def __init__(self, group):
        require(group.attrs.get('encoding-type') == 'csr_matrix', 'CONTROL_CSR_REQUIRED')
        self.group = group
        self.shape = tuple(map(int, group.attrs['shape']))
        require(len(self.shape) == 2 and min(self.shape) > 0, 'CONTROL_SHAPE_INVALID')
        require(set(group) >= {'indptr', 'indices', 'data'}, 'CONTROL_CSR_LAYOUT_INVALID')
        require(group['indptr'].shape == (self.shape[0] + 1,), 'CONTROL_INDPTR_SHAPE_INVALID')
        require(group['indices'].shape == group['data'].shape and len(group['data'].shape) == 1,
                'CONTROL_CSR_ENTRY_SHAPE_INVALID')
        require(group['indptr'].dtype.kind in 'iu' and group['indices'].dtype.kind in 'iu',
                'CONTROL_CSR_INDEX_TYPE_INVALID')
        require(int(group['indptr'][0]) == 0 and int(group['indptr'][-1]) == len(group['data']),
                'CONTROL_CSR_ENDPOINT_INVALID')
        self.safe_count_bound = np.iinfo(np.int64).max // (4 * max(1, len(group['data']), self.shape[0]*self.shape[1]))
        self.max_dense_rows = self.max_dense_bytes = 0
        self.slice_calls = 0

    def __getitem__(self, selection):
        require(isinstance(selection, slice) and selection.step in (None, 1), 'ONLY_BOUNDED_ROW_SLICES_ALLOWED')
        left, right, _ = selection.indices(self.shape[0])
        require(0 <= left < right <= self.shape[0] and right-left <= 256, 'CONTROL_SLICE_EXCEEDS256ROWS')
        ptr = np.asarray(self.group['indptr'][left:right+1])
        require(np.all(ptr[1:] >= ptr[:-1]), 'CONTROL_INDPTR_NOT_MONOTONIC')
        lo, hi = int(ptr[0]), int(ptr[-1])
        require(0 <= lo <= hi <= len(self.group['data']), 'CONTROL_CSR_ENTRY_BOUNDS_INVALID')
        values = np.asarray(self.group['data'][lo:hi])
        indices = np.asarray(self.group['indices'][lo:hi])
        require(np.all(indices < self.shape[1]) and np.all(indices >= 0), 'CONTROL_CSR_GENE_INDEX_INVALID')
        require(np.all(np.isfinite(values)) and np.all(values >= 0) and np.all(values == np.rint(values)),
                'CONTROL_COUNTS_NOT_FINITE_NONNEGATIVE_INTEGER')
        require(not values.size or np.max(values) <= self.safe_count_bound, 'CONTROL_INTEGER_OVERFLOW_BOUND')
        dense_raw = sparse.csr_matrix((values, indices, ptr-ptr[0]),
                                      shape=(right-left, self.shape[1])).toarray(order='C')
        require(np.all(np.isfinite(dense_raw)) and np.all(dense_raw >= 0)
                and np.all(dense_raw == np.rint(dense_raw))
                and np.all(dense_raw < 2**63), 'DENSE_CONTROL_COUNTS_INVALID')
        dense = np.asarray(dense_raw, dtype=np.int64)
        self.max_dense_rows = max(self.max_dense_rows, right-left)
        self.max_dense_bytes = max(self.max_dense_bytes, dense.nbytes)
        self.slice_calls += 1
        return dense

    def sum(self, axis):
        require(axis in (0, 1), 'CONTROL_SUM_AXIS_INVALID')
        result = np.zeros(self.shape[axis ^ 1], dtype=np.int64)
        for left in range(0, self.shape[0], 256):
            block = self[left:left+256]
            if axis == 1:
                part = block.sum(axis=1)
                require(np.all(part > 0), 'CONTROL_ZERO_LIBRARY_INVALID')
                result[left:left+len(part)] = part
            else:
                result += block.sum(axis=0)
        return result


def load_decoder():
    require(sha(DECODER) == DECODER_SHA, 'FROZEN_DECODER_SHA_MISMATCH')
    spec = importlib.util.spec_from_file_location('support_decoder_' + uuid.uuid4().hex, DECODER)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def control_gene_names(handle, genes, decoder):
    var = handle['var']
    index = var[var.attrs['_index']]
    require(isinstance(index, h5py.Group) and index.attrs.get('encoding-type') == 'nullable-string-array'
            and set(index) == {'mask', 'values'}, 'VERIFIED_NULLABLE_CONTROL_GENE_ENCODING_REQUIRED')
    mask = index['mask'][:]
    require(mask.shape == (len(genes),) and mask.dtype.kind == 'b' and not np.any(mask),
            'MISSING_CONTROL_GENE_NAMES_FORBIDDEN')
    require(decoder._vector(index['values'], len(genes)) == genes, 'CONTROL_GENE_AXIS_MISMATCH')


def classify_differences(context, before, after, targets, genes, control_p, approved):
    require(before.dtype == after.dtype == np.dtype('float64') and before.shape == after.shape == (len(targets), len(genes)),
            'D_TYPE_SHAPE_MISMATCH')
    require(control_p.shape == (len(genes),) and np.all(np.isfinite(control_p)) and np.all(control_p >= 0),
            'EXACT_CONTROL_P_INVALID')
    lookup = {(int(row['row_idx']), int(row['gene_idx'])): row for row in approved}
    require(len(lookup) == len(approved), 'DUPLICATE_APPROVED_COORDINATE')
    changed, effective, zero_only, rows = set(), set(), set(), []
    seen = set()
    for i, target in enumerate(targets):
        left, right = np.asarray(before[i]), np.asarray(after[i])
        require(np.all(np.isfinite(left)) and np.all(np.isfinite(right)), 'D_NAN_INF_FORBIDDEN')
        numeric = left != right
        require(np.array_equal(numeric, left.view(np.uint64) != right.view(np.uint64)), 'NUMERIC_BITWISE_D_DIFF_MISMATCH')
        indices = np.flatnonzero(numeric)
        if not len(indices):
            continue
        changed.add(target)
        positive = False
        for raw_j in indices:
            j = int(raw_j); key = (i,j)
            require(key in lookup, 'CPM_CHANGE_OUTSIDE_APPROVED_COORDINATES')
            approved_row = lookup[key]
            require(approved_row['context'] == context and approved_row['target'] == target
                    and approved_row['gene'] == genes[j], 'APPROVED_COORDINATE_AXIS_MISMATCH')
            require(bits(left[j]) == bits(approved_row['before']) and bits(right[j]) == bits(approved_row['after']),
                    'APPROVED_COORDINATE_FLOAT_BITS_MISMATCH')
            supported = bool(control_p[j] > 0)
            positive |= supported
            rows.append(dict(context=context, target=target, row_idx=i, gene_idx=j, gene=genes[j],
                before=float(left[j]), after=float(right[j]), before_float64_bits=bits(left[j]),
                after_float64_bits=bits(right[j]), control_p=float(control_p[j]),
                control_p_float64_bits=bits(control_p[j]), effective_changed_coordinate=supported,
                zero_support_changed_coordinate=bool(control_p[j] == 0)))
            seen.add(key)
        (effective if positive else zero_only).add(target)
    require(seen == set(lookup), 'APPROVED_COORDINATE_NOT_REPRODUCED')
    return dict(d_changed_targets=sorted(changed), expected_effective_changed_targets=sorted(effective),
                zero_support_only_targets=sorted(zero_only), changed_coordinates=rows)


def compute_expected(output_dir):
    """Independently derive expected sets; caller invokes once inside owned scope."""
    output_dir = Path(output_dir)
    require(output_dir.parent.resolve() == HERE and not output_dir.exists(), 'NEW_REVIEW_OUTPUT_DIRECTORY_REQUIRED')
    output_dir.mkdir()
    meta, audit = frozen_json(META, META_SHA), frozen_json(AUDIT, AUDIT_SHA)
    require(audit['status'] == 'PASS', 'FROZEN_COORDINATE_AUDIT_NOT_PASS')
    spec = frozen_json(meta['spec_path'], meta['spec_file_sha256'])
    targets = frozen_json(meta['rows_path'], meta['rows_file_sha256'])
    genes = spec['gene_axis']['genes']
    require(isinstance(targets, list) and len(targets) == len(set(targets)) == 300 and len(genes) == len(set(genes)) == 18533,
            'FROZEN_TARGET_GENE_AXIS_INVALID')
    require(targets == audit['fixed_semantics']['target_order'], 'D_ROW_ORDER_MISMATCH')
    gene_sha = hashlib.sha256('\n'.join(genes).encode()).hexdigest()
    target_sha = hashlib.sha256('\n'.join(targets).encode()).hexdigest()
    require(gene_sha == meta['gene_axis_sha256'] == spec['gene_axis']['sha256'] == audit['fixed_semantics']['gene_axis_sha256']
            and target_sha == meta['target_list_sha256'] == audit['fixed_semantics']['target_list_sha256'],
            'FROZEN_AXIS_HASH_MISMATCH')
    moments, decoder = load_control_moments(), load_decoder()
    contexts = {row['context_id']: row for row in spec['contexts']}
    require(set(contexts) == {'A','B','C'}, 'VALIDATION_ABC_ONLY')
    result = dict(schema='uniform_cap_support_math_path_a/1', status='PASS',
        expected_effective_changed_target_set={}, zero_support_only_target_set={}, d_changed_target_set={},
        changed_coordinates=[], context_provenance={}, source_sha256=SOURCE_SHA,
        coordinate_audit_sha256=AUDIT_SHA, metadata_sha256=META_SHA,
        exact_control_p_definition='Pinned production control_moments callable on dense-int64-equivalent bounded CSR adapter; exact float64 >0 and ==0, no tolerance')
    for context in ('A','B','C'):
        fixed = audit['per_context'][context]
        require(fixed['status'] == 'PASS' and fixed['nan'] == fixed['inf'] == fixed['changed_outside_gated'] == fixed['changed_at_promoter'] == fixed['changed_at_non_neighbor'] == 0,
                'FROZEN_D_COORDINATE_FLAGS_INVALID')
        require(all(fixed[key] is True for key in ('unchanged_bits_exact','independent_min_cap_bits_exact','original_function_bits_exact','saved_item2_coordinate_values_exact')),
                'FROZEN_D_COORDINATE_EXACTNESS_INVALID')
        require(contexts[context]['targets'] == targets, 'CONTEXT_TARGET_ORDER_MISMATCH')
        approved_path = AUDIT.parent / ('CHANGED_COORDINATES_' + context + '.json')
        # Historical coordinate sidecars are644; do not alter them. Their exact
        # bytes are independently pinned here, unlike the444 parent audit.
        approved = frozen_json(approved_path, COORD_SHA[context], require_immutable=False)
        parent_path, candidate_path = Path(fixed['parent_cpm_path']), Path(fixed['candidate_cpm_path'])
        parent_state, candidate_state = snapshot(parent_path), snapshot(candidate_path)
        require(sha(parent_path) == fixed['parent_sha256'] and sha(candidate_path) == fixed['candidate_sha256']
                == meta['render_inputs'][context]['d_cpm_sha256'], 'FRESH_FULL_D_SHA_MISMATCH')
        control = contexts[context]; control_path = Path(control['control_file']); control_state = snapshot(control_path)
        require(sha(control_path) == control['control_sha256'], 'FRESH_CONTROL_SHA_MISMATCH')
        with h5py.File(control_path, 'r') as handle:
            control_gene_names(handle, genes, decoder)
            backed = BackedControls(handle['X'])
            require(backed.shape[1] == len(genes), 'CONTROL_SHAPE_GENE_MISMATCH')
            p, bulk_p = moments(backed)
            require(np.all(np.isfinite(p)) and np.all(p >= 0) and np.all(np.isfinite(bulk_p)) and np.all(bulk_p >= 0)
                    and float(p.sum()) > 0 and float(bulk_p.sum()) > 0, 'PRODUCTION_CONTROL_MOMENTS_INVALID')
        require(snapshot(control_path) == control_state, 'CONTROL_CHANGED_DURING_READ')
        npy = output_dir / ('CONTROL_P_' + context + '.npy')
        with npy.open('xb') as handle: np.save(handle, p, allow_pickle=False)
        npy.chmod(0o444)
        parent = np.load(parent_path, mmap_mode='r', allow_pickle=False)
        candidate = np.load(candidate_path, mmap_mode='r', allow_pickle=False)
        classified = classify_differences(context, parent, candidate, targets, genes, p, approved)
        require(snapshot(parent_path) == parent_state and snapshot(candidate_path) == candidate_state,
                'D_CHANGED_DURING_READ')
        require(classified['d_changed_targets'] == sorted(fixed['changed_targets'])
                and len(classified['changed_coordinates']) == fixed['changed_entries_vs_parent'],
                'FRESH_D_DIFF_DISAGREES_FROZEN_AUDIT')
        pb = meta['render_inputs'][context]
        require(sha(pb['d_pb']) == pb['d_pb_sha256'] == audit['pb_inputs'][context]['expected_sha256'], 'FRESH_PB_SHA_MISMATCH')
        result['expected_effective_changed_target_set'][context] = classified['expected_effective_changed_targets']
        result['zero_support_only_target_set'][context] = classified['zero_support_only_targets']
        result['d_changed_target_set'][context] = classified['d_changed_targets']
        result['changed_coordinates'].extend(classified['changed_coordinates'])
        result['context_provenance'][context] = dict(control_file=str(control_path), control_sha256=control['control_sha256'],
            control_shape=list(backed.shape), control_p_npy=str(npy), control_p_npy_sha256=sha(npy),
            control_p_float64_bytes_sha256=hashlib.sha256(p.astype('<f8', copy=False).tobytes()).hexdigest(),
            control_bulk_p_float64_bytes_sha256=hashlib.sha256(bulk_p.astype('<f8', copy=False).tobytes()).hexdigest(),
            max_dense_rows=backed.max_dense_rows, max_dense_bytes=backed.max_dense_bytes,
            parent_cpm_sha256=fixed['parent_sha256'], candidate_cpm_sha256=fixed['candidate_sha256'],
            pb_sha256=pb['d_pb_sha256'], approved_coordinates_sha256=COORD_SHA[context],
            d_numeric_bitwise_diff_identical=True, full_control_p_arithmetic_from_pinned_source=True)
        del parent, candidate, p, bulk_p
    save(output_dir / 'EXPECTED_SETS_PATH_A.json', result)
    return result
