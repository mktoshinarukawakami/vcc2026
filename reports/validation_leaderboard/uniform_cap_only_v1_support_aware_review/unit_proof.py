"""Four isolated proofs using exact AST-extracted, SHA-pinned production code.

No production module import, real controls/D/prediction, auth or model job.
"""
from __future__ import annotations

import ast
import datetime as dt
import hashlib
import json
from pathlib import Path
import resource
import time

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = Path('/home/user/vcc/worktrees/uniform-cap-only-v1/scripts/dual_moment_emitter.py')
SOURCE_SHA = 'eda3a22ab80e5edb21ca38c6b9d3a1fcf29f5d6773a2bfb7abfca9ee000c7281'
SEED = 111101
CLIP = 2.0


def digest(data):
    return hashlib.sha256(data).hexdigest()


def load_functions():
    raw = SOURCE.read_bytes()
    if digest(raw) != SOURCE_SHA:
        raise RuntimeError('production source SHA mismatch')
    text = raw.decode()
    names = ('repair_bulk_totals', 'dual_moment_counts', 'desired_profile')
    functions = {node.name: node for node in ast.parse(text).body
                 if isinstance(node, ast.FunctionDef) and node.name in names}
    if set(functions) != set(names):
        raise RuntimeError('missing production functions')
    namespace = {'np': np, '__name__': 'isolated_pinned_production_functions'}
    # Execute the original function nodes only; none of the module's imports,
    # caller/data-loading paths or top-level statements can run.
    module = ast.Module(body=[functions[name] for name in names], type_ignores=[])
    exec(compile(module, str(SOURCE), 'exec'), namespace)
    return namespace, {name: digest(ast.get_source_segment(text, functions[name]).encode())
                       for name in names}


def check(condition, reason):
    if not condition:
        raise AssertionError(reason)


def main():
    started = time.monotonic()
    result = {'schema': 'uniform_cap_support_aware_unit_proofs/1',
              'status': 'FAIL', 'synthetic_only': True, 'case_count': 4,
              'seed': SEED, 'source': str(SOURCE), 'source_sha256': SOURCE_SHA,
              'proof_script_sha256': digest(Path(__file__).read_bytes()),
              'real_control_D_prediction_reads': 0, 'production_source_changes': 0,
              'auth_calls': 0, 'network_requests': 0, 'render_or_prep_jobs': 0,
              'submit_count': 0, 'upload_count': 0, 'cases': []}
    try:
        functions, hashes = load_functions()
        result['extracted_function_source_sha256'] = hashes
        profile = functions['desired_profile']
        emitter = functions['dual_moment_counts']
        control_p = np.array([0.3, 0.0, 0.7], dtype=np.float64)
        before = np.array([0.0, 0.0, 0.0], dtype=np.float64)
        zero_after = np.array([0.0, 1.5, 0.0], dtype=np.float64)
        positive_after = np.array([1.0, 0.0, 0.0], dtype=np.float64)
        template = np.array([[3, 0, 7], [6, 0, 14], [9, 0, 21], [12, 0, 28]], dtype=np.int32)
        depths = np.full(4, 41, dtype=np.int64)

        def weighted(delta):
            return control_p * np.exp2(np.clip(delta, -CLIP, CLIP))

        def toy_emit(delta):
            desired = profile(control_p, delta, clip=CLIP)
            block = emitter(template, desired, desired, depths=depths, seed=SEED)
            check(block.dtype.kind in ('i', 'u') and np.all(block >= 0),
                  'toy counts must be nonnegative integers')
            check(np.array_equal(block.sum(axis=1), depths), 'toy cell depths changed')
            return desired, block

        numerator_before, numerator_after = weighted(before), weighted(zero_after)
        p_before, p_zero = profile(control_p, before, clip=CLIP), profile(control_p, zero_after, clip=CLIP)
        check(before[1] != zero_after[1] and control_p[1] == 0, 'case1 setup invalid')
        check(np.array_equal(numerator_before, numerator_after), 'zero-support weighted numerator changed')
        check(numerator_before.sum().tobytes() == numerator_after.sum().tobytes(),
              'zero-support denominator changed')
        check(p_before.tobytes() == p_zero.tobytes(), 'zero-support normalized profile changed')
        result['cases'].append({'case': 1, 'status': 'PASS',
            'name': 'zero_support_exact_numerator_denominator_profile_invariance',
            'numerator_before': numerator_before.tolist(), 'numerator_after': numerator_after.tolist(),
            'denominator_before': float(numerator_before.sum()),
            'denominator_after': float(numerator_after.sum()),
            'profile_before': p_before.tolist(), 'profile_after': p_zero.tolist(),
            'comparison': 'exact array/byte equality; no tolerance'})

        p_positive = profile(control_p, positive_after, clip=CLIP)
        check(control_p[0] > 0 and before[0] != positive_after[0], 'case2 setup invalid')
        check(not np.array_equal(p_before, p_positive), 'positive support did not change desired profile')
        result['cases'].append({'case': 2, 'status': 'PASS',
            'name': 'positive_support_production_desired_profile_changes',
            'profile_before': p_before.tolist(), 'profile_after': p_positive.tolist()})

        toy_before, counts_before = toy_emit(before)
        toy_zero, counts_zero = toy_emit(zero_after)
        check(toy_before.tobytes() == toy_zero.tobytes(), 'toy zero-support desired profile changed')
        check(counts_before.dtype == counts_zero.dtype and counts_before.shape == counts_zero.shape
              and counts_before.tobytes() == counts_zero.tobytes(), 'same-seed toy output block changed')
        result['cases'].append({'case': 3, 'status': 'PASS',
            'name': 'same_seed_production_toy_emitter_zero_support_block_exact',
            'block_before_sha256': digest(counts_before.tobytes()),
            'block_after_sha256': digest(counts_zero.tobytes()),
            'shape': list(counts_before.shape), 'dtype': str(counts_before.dtype),
            'nonnegative_integer': True, 'same_seed_and_other_inputs': True,
            'counts_before': counts_before.tolist(), 'counts_after': counts_zero.tolist()})

        toy_positive, counts_positive = toy_emit(positive_after)
        check(not np.array_equal(toy_before, toy_positive), 'toy positive-support desired profile unchanged')
        result['cases'].append({'case': 4, 'status': 'PASS',
            'name': 'support_positive_toy_emitter_desired_profile_changes',
            'profile_before': toy_before.tolist(), 'profile_after': toy_positive.tolist(),
            'nonnegative_integer': True, 'counts_after': counts_positive.tolist(),
            'block_after_sha256': digest(counts_positive.tobytes())})
        check(digest(SOURCE.read_bytes()) == SOURCE_SHA, 'production source changed during proofs')
        check(len(result['cases']) == 4, 'four proofs required')
        result.update(status='PASS', passed=4, failed=0,
            conclusion='Isolated exact-zero support proofs only; no real candidate or support-aware audit verdict is inferred.')
    except Exception as error:
        result.update(status='FAIL', passed=len(result['cases']), failed=4-len(result['cases']),
                      failure_type=type(error).__name__, failure=str(error))
    result.update(elapsed_s=time.monotonic()-started,
                  maxrss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  finished_utc=dt.datetime.now(dt.timezone.utc).isoformat())
    path = HERE / 'SUPPORT_AWARE_UNIT_TESTS.json'
    with path.open('x') as handle:
        json.dump(result, handle, indent=2, allow_nan=False); handle.write('\n')
    path.chmod(0o444)
    print(json.dumps({key: result[key] for key in ('status', 'passed', 'failed', 'elapsed_s', 'maxrss_kib')}))
    return 0 if result['status'] == 'PASS' else 1


if __name__ == '__main__':
    raise SystemExit(main())
