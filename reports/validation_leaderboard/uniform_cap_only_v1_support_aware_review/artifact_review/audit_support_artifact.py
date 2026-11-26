"""Explicit operator-exception admission over the unchanged frozen artifact V2.

Default invocation is check-only. Real artifact execution is root/operator only.
Only validate_proofs' two raw-admission assertions are replaced in memory.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
REVIEW = HERE.parent
BUILD = REVIEW.parent / 'uniform_cap_only_v1_build_20261019T123950Z'
ORIGINAL = BUILD / 'artifact_audit/revision_v2/audit_vcc_v2.py'
ORIGINAL_SHA = '9a31ade04ba4535405c4657e93010e30dfdc1d5932daf9f253f7c92647b84bf9'
OLD_MANIFEST = ORIGINAL.parent / 'SOURCE_MANIFEST.json'
OLD_MANIFEST_SHA = '3f162c96e7d059a525ce2fe709dc6b8bd1e977b464c36838bd73768e59ffa33a'
OLD_FAIL = BUILD / 'output_audit/attempt_real_01/OUTPUT_AUDIT.json'
OLD_FAIL_SHA = '005bed007f1b57775e82bbbae92d85bb83156719bb329e662a84566ea91e025e'
PREDICTION_SHA = 'bfa81530c616ed3b1f33d9d07ffc3d1c4c8c8c3d0687e13942b9558d854522a8'
SEMANTIC_SHA = 'c6cc893b960d7d997f85d98db9dc3bc13e01e6763026e4a1baca67ed0b394af0'
DIRECTIVE = Path('/home/user/.codex/attachments/a2259247-8676-4b2d-adf0-55dbf111820c/Pasted text.txt')
DIRECTIVE_SHA = 'd2a51aee400a0b2306f8d1716fb7f5a28435afd52b55b5cbbd39a5e4986f21c0'
HOTFIX = REVIEW / 'prep_integration/HOTFIX_20261020_prep_controller_sha_path.json'
HOTFIX_SHA = 'c6461c35000fe02a1b7065b4f5d1d9e990e4ab33221cd9f155a0fbc363b1a742'
HOTFIX_ROLES = {'controller': 'prep_controller', 'launch': 'lifecycle_wrapper', 'driver': 'root_driver'}
REPLACEMENTS = {'fresh raw output audit missing/wrong provenance': 'admission',
                'one-variable output audit not complete': 'blocks'}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_original():
    if sha(ORIGINAL) != ORIGINAL_SHA:
        raise RuntimeError('frozen artifact V2 source changed')
    spec = importlib.util.spec_from_file_location('support_operator_frozen_artifact_v2', ORIGINAL)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def validate_flags(raw, av):
    av.require(raw.get('status') == 'PASS' and raw.get('eligible_for_prep') is True and
        raw.get('candidate') == 'uniform-cap-only-v1' and
        raw.get('candidate_status') == 'ELIGIBLE_FOR_PREP_BY_OPERATOR_EXCEPTION' and
        raw.get('original_preregistered_verdict') == 'FAIL' and
        raw.get('post_hoc_rule_correction') is True and raw.get('score_seen') is False and
        raw.get('model_or_prediction_changed') is False,
        'support-aware operator exception missing/failed')


def validate_blocks(raw, av):
    comparison = raw['block_comparison']
    rows = comparison['rows']
    av.require(comparison.get('status') == 'PASS' and len(rows) == 900,
               'support-aware900 block proof incomplete')
    changed = 0
    contexts = {c: [] for c in ('A', 'B', 'C')}
    for i, row in enumerate(rows):
        av.require(row['block'] == i and row['context'] in contexts and row['rows'] == 400,
                   'support-aware block order/dimensions invalid')
        equal = row['sha256'] == row['parent_sha256']
        av.require(row.get('equal') is equal, 'support-aware block equality flag mismatch')
        changed += not equal
        contexts[row['context']].append(row)
    av.require(all(len(rows_c) == 300 and len({r['target'] for r in rows_c}) == 300
                   for rows_c in contexts.values()), 'support-aware context/target blocks incomplete')
    av.require(all(row['equal'] for row in contexts['A']), 'A300 byte equality failed')
    av.require(comparison.get('changed_blocks') == changed and
               comparison.get('unchanged_blocks') == 900-changed,
               'support-aware persisted block counts disagree with hashes')


def hotfixed_sources(av, prior):
    """Only the recorded 2026-10-20 one-token prep-controller fix and its pin re-chain.

    Each changed file must equal its immutable pre-fix backup (whose SHA is the
    original manifest pin) with exactly the recorded substitutions applied.
    """
    av.require(not HOTFIX.is_symlink() and HOTFIX.stat().st_mode & 0o222 == 0, 'hotfix record not immutable')
    record = av.read_json(HOTFIX, HOTFIX_SHA)
    old, new = record.get('old_sha256', {}), record.get('new_sha256', {})
    paths = {key: Path(prior['runtime_bindings'][role]) for key, role in HOTFIX_ROLES.items()}
    paths['frontend'] = REVIEW / 'prep_integration/launch_support_prep.py'
    av.require(set(old) == set(new) == set(paths), 'hotfix record file set changed')
    av.require(all(prior['sources'][str(paths[key])] == old[key] for key in HOTFIX_ROLES),
               'hotfix original digest differs from original manifest')
    edits = {'controller': [(b'controller_sha256=cp.sha(__file__),', b'controller_sha256=cp.sha(Path(__file__)),')],
             'launch': [(old['controller'].encode(), new['controller'].encode())],
             'driver': [(old['launch'].encode(), new['launch'].encode())],
             'frontend': [(old[k].encode(), new[k].encode()) for k in ('driver', 'launch', 'controller')]}
    result = {}
    for key, path in paths.items():
        backup = path.with_name(path.name + '.pre_fix_20261020')
        av.require(not backup.is_symlink() and backup.stat().st_mode & 0o222 == 0 and
                   av.sha(backup) == old[key], 'hotfix backup changed:' + key)
        expected = backup.read_bytes()
        for before, after in edits[key]:
            av.require(expected.count(before) == 1, 'hotfix substitution not unique:' + key)
            expected = expected.replace(before, after)
        av.require(path.read_bytes() == expected and av.sha(path) == new[key],
                   'hotfixed source differs from exact recorded edit:' + key)
        result[str(path)] = new[key]
    return result


def make_module():
    av = load_original()
    original_validate = av.validate_proofs

    def source_manifest(expected_sha):
        path = HERE / 'SOURCE_MANIFEST.json'
        av.require(not path.is_symlink() and path.stat().st_mode & 0o222 == 0,
                   'support artifact source manifest not immutable')
        current = av.read_json(path, expected_sha)
        prior = av.read_json(OLD_MANIFEST, OLD_MANIFEST_SHA)
        av.require(current.get('status') == 'FROZEN_SOURCE_SNAPSHOT' and
                   current.get('runtime_bindings') == prior['runtime_bindings'],
                   'original runtime source roles changed')
        sources = current.get('sources', {})
        hotfixed = hotfixed_sources(av, prior)
        av.require(all(sources.get(p) == hotfixed.get(p, digest) for p, digest in prior['sources'].items()) and
                   all(sources.get(p) == digest for p, digest in hotfixed.items()) and
                   sources.get(str(HOTFIX)) == HOTFIX_SHA and
                   sources.get(str(ORIGINAL)) == ORIGINAL_SHA and
                   sources.get(str(OLD_FAIL)) == OLD_FAIL_SHA and
                   sources.get(str(DIRECTIVE)) == DIRECTIVE_SHA and
                   sources.get(str(Path(__file__).resolve())) == sha(__file__),
                   'original/source adapter pins incomplete')
        roles = current.get('operator_bindings', {})
        av.require(set(roles) == {'support_audit_source', 'prep_frontend'} and
                   all(isinstance(p, str) and Path(p).resolve().is_relative_to(REVIEW)
                       and p in sources for p in roles.values()),
                   'support artifact operator bindings unresolved')
        for p, digest in sources.items():
            av.require(av.sha(p) == digest, 'support artifact source/record changed:' + p)
        return current

    def operator_check(raw, args, manifest, kind):
        if kind == 'blocks':
            validate_blocks(raw, av)
            return
        validate_flags(raw, av)
        roles = manifest['operator_bindings']
        av.require(args.output_audit.resolve() == REVIEW / 'SUPPORT_AWARE_AUDIT.json' and
            args.output_audit.stat().st_mode & 0o222 == 0 and
            manifest['sources'].get(str(args.output_audit)) == args.output_audit_sha256 and
            raw.get('schema') == 'support_aware_output_audit/1' and
            raw.get('auditor_sha256') == manifest['sources'][roles['support_audit_source']] and
            raw.get('plan_sha256') == av.PLAN_SHA and raw.get('input_metadata_sha256') == av.META_SHA and
            raw.get('prediction_sha256') == PREDICTION_SHA and
            raw.get('output', {}).get('semantic_sha256') == SEMANTIC_SHA,
            'support-aware audit/source/fixed-artifact binding mismatch')
        old_ref = raw.get('original_failure_receipt')
        av.require(old_ref == {'path': str(OLD_FAIL), 'sha256': OLD_FAIL_SHA},
                   'original failure reference changed')
        failure = av.read_json(OLD_FAIL, OLD_FAIL_SHA)
        av.require(failure.get('status') == 'FAIL' and failure.get('eligible_for_prep') is False,
                   'original strict FAIL not preserved')
        av.require(raw.get('original_strict_gate_replay', {}).get('status') == 'FAIL',
                   'support-aware review must retain original strict replay FAIL')
        exception = raw.get('operator_exception_record', {})
        exception_path = Path(exception.get('path', ''))
        av.require(exception_path == REVIEW / 'OPERATOR_EXCEPTION_RECORD.yaml' and
                   exception.get('sha256') == manifest['sources'].get(str(exception_path)) and
                   exception_path.stat().st_mode & 0o222 == 0,
                   'immutable operator exception record not bound')
        av.require(av.sha(exception_path) == exception['sha256'], 'operator exception record changed')

    # Transform only the two specifically identified assertions in the original
    # validate_proofs AST. Every remaining statement comes from the locked V2.
    tree = ast.parse(ORIGINAL.read_text())
    node = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == 'validate_proofs')
    replaced = []
    class AdmissionOnly(ast.NodeTransformer):
        def visit_Expr(self, item):
            call = item.value
            if (isinstance(call, ast.Call) and isinstance(call.func, ast.Name)
                and call.func.id == 'require' and len(call.args) == 2
                and isinstance(call.args[1], ast.Constant) and call.args[1].value in REPLACEMENTS):
                kind = REPLACEMENTS[call.args[1].value]; replaced.append(kind)
                return ast.copy_location(ast.Expr(value=ast.Call(func=ast.Name(id='_operator_check', ctx=ast.Load()),
                    args=[ast.Name(id='raw', ctx=ast.Load()), ast.Name(id='args', ctx=ast.Load()),
                          ast.Name(id='manifest', ctx=ast.Load()), ast.Constant(value=kind)], keywords=[])), item)
            return item
    node = AdmissionOnly().visit(node)
    av.require(replaced == ['admission', 'blocks'], 'expected exactly two original admission assertions')
    av._operator_check = operator_check
    exec(compile(ast.fix_missing_locations(ast.Module(body=[node], type_ignores=[])),
                 str(ORIGINAL), 'exec'), av.__dict__)
    adapted_validate = av.validate_proofs

    def validate_proofs(args):
        proof = adapted_validate(args)
        validate_prep_binding(args, proof, av)
        return proof

    av.validate_proofs = validate_proofs
    av.source_manifest = source_manifest
    av.HERE = HERE
    av._original_validate_proofs = original_validate
    av._admission_replacements = replaced
    return av


def validate_prep_binding(args, proof, av):
    """Additional pre-exec admission evidence; actual V2 prep PASS stays required."""
    path = args.prep_operator_binding
    av.require(path.name == 'PREP_OPERATOR_EXCEPTION_BINDING.json' and not path.is_symlink() and
               path.resolve().is_relative_to(REVIEW / 'prep_integration') and
               path.stat().st_mode & 0o222 == 0, 'immutable support-aware prep binding required')
    binding = av.read_json(path, args.prep_operator_binding_sha256)
    manifest, raw = proof['source_manifest'], proof['raw']
    av.require(binding.get('schema') == 'uniform_cap_support_aware_prep_binding/1' and
               binding.get('status') == 'EXCEPTION_ADMISSION_VERIFIED_BEFORE_DRIVER' and
               binding.get('mode') == 'full' and
               binding.get('execute_requested') is True and
               binding.get('candidate') == 'uniform-cap-only-v1' and
               binding.get('controller_attempt_dir') == str(args.prep_controller_receipt.parent),
               'support-aware full-prep admission binding mismatch')
    av.require(binding.get('support_audit') == {'path': str(args.output_audit), 'sha256': args.output_audit_sha256}
               and binding.get('operator_exception') == raw['operator_exception_record'] and
               binding.get('original_failure') == raw['original_failure_receipt'],
               'support-aware prep input/exception references changed')
    av.require(binding.get('frontend_sha256') ==
               manifest['sources'][manifest['operator_bindings']['prep_frontend']] and
               binding.get('original_driver_sha256') ==
               manifest['sources'][manifest['runtime_bindings']['root_driver']],
               'support-aware prep frontend/driver source identity changed')
    av.require(binding.get('source_pins') ==
               {str(Path(p).relative_to(BUILD)): manifest['sources'][p]
                for p in manifest['runtime_bindings'].values()} and
               binding.get('source_attachment_sha256') == DIRECTIVE_SHA and
               binding.get('prediction_sha256') == PREDICTION_SHA and
               binding.get('plan_sha256') == av.PLAN_SHA,
               'support-aware prep source/directive/fixed-artifact pins changed')
    av.require(binding.get('original_preregistered_verdict') == 'FAIL' and
               binding.get('support_aware_review') == 'PASS' and
               binding.get('post_hoc_rule_correction') is True and binding.get('score_seen') is False and
               binding.get('model_or_prediction_changed') is False and
               binding.get('submit_count') == binding.get('upload_count') == 0,
               'support-aware prep exception flags/counts changed')
    request_path = args.prep_controller_receipt.parent / 'PREP_REQUEST.json'
    request = av.read_json(request_path, proof['full']['request_sha256'])
    av.require(request.get('mode') == 'full' and request.get('prediction_sha256') == PREDICTION_SHA and
               request.get('plan_sha256') == av.PLAN_SHA and
               request.get('one_variable_audit') == binding['support_audit'],
               'actual prep request not bound to support-aware exception')
    argv = ['/usr/bin/python3', '-B', manifest['runtime_bindings']['root_driver'], 'prep',
            '--mode', 'full', '--prediction', raw['prediction'], '--prediction-sha256', PREDICTION_SHA]
    for name in ('render_audit', 'one_variable_audit', 'input_audit'):
        ref = request[name]
        argv += ['--'+name.replace('_', '-'), ref['path'],
                 '--'+name.replace('_', '-')+'-sha256', ref['sha256']]
    dry = request['dryrun_receipt']
    argv += ['--dryrun-receipt', dry['path'], '--dryrun-receipt-sha256', dry['sha256'],
             '--attempt-dir', str(args.prep_controller_receipt.parent), '--execute']
    av.require(binding.get('approved_driver_argv') == argv,
               'support-aware admission argv differs from actual prep request')


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--execute-real-audit', action='store_true')
    parser.add_argument('--vcc', type=Path)
    for name in ('full-prep-result', 'output-audit', 'prep-controller-receipt',
                 'prep-safety-receipt', 'prep-execution-binding', 'prep-operator-binding'):
        parser.add_argument('--'+name, type=Path)
        parser.add_argument('--'+name+'-sha256')
    parser.add_argument('--source-manifest-sha256')
    parser.add_argument('--output-dir', type=Path)
    args = parser.parse_args()
    if args.execute_real_audit:
        for name, value in vars(args).items():
            if name != 'execute_real_audit' and value is None:
                parser.error('--execute-real-audit requires --'+name.replace('_', '-'))
    return args


if __name__ == '__main__':
    args = parse_args()
    if not args.execute_real_audit:
        print(json.dumps({'status': 'CHECK_ONLY_NO_REAL_AUDIT_OR_FREEZE',
                          'original_preregistered_verdict': 'FAIL', 'auth_calls': 0,
                          'submit_count': 0, 'upload_count': 0}))
        raise SystemExit(0)
    module = make_module()
    result = module.execute_real(args)
    print(json.dumps({k: result[k] for k in ('status', 'artifact_status', 'elapsed_s', 'maxrss_kib')}))
    raise SystemExit(0 if result['status'] == 'PASS' else 1)
