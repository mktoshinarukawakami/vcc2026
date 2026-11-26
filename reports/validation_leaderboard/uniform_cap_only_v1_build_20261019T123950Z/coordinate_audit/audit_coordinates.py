#!/usr/bin/env python3
"""Bounded independent audit; immutable inputs, new report directory only.

No Orion reload, PB reconstruction, authentication, render, or prep is performed.
The existing production apply_cap function is AST-extracted after SHA pinning;
the independent expectation uses row-wise min(D, cap) and bit comparisons.
"""
from __future__ import annotations

import argparse
import ast
import csv
import gc
import hashlib
import json
import math
from pathlib import Path
import resource
import sys
import time
import traceback

import numpy as np
import pandas as pd

MAIN = Path('/home/user/vcc')
ITEM2 = Path('/home/user/vcc_item2')
LOCK = ITEM2 / 'baselines/toki315/baseline_artifacts.lock.json'
SPEC = ITEM2 / 'reports/final_spec/validation_spec.json'
SOURCE = ITEM2 / 'src/vcc2026/production/neighbors.py'
LOCK_SHA = '948448d88aa3b7672a1698ba9a37bd995b7aae3bd78afff9b40642f1b92ea0fc'
SOURCE_SHA = 'abfae27f088cb2bf45bac6820a72779063c47130623e3254b5de6229b25209e3'
SPEC_FILE_SHA = '9fa675e8cfecdec2b068a24f298bf5f053a938790a0b4a545ab16cec3ade447b'
CAP = {'2-10kb': -0.22, '10-50kb': -0.12}
M = {'A': 1.54, 'B': 1.595, 'C': 1.6607}
SEED_TSV = MAIN / 'data/interim/production_runs/item1_full_compat/seed_map.tsv'
COVERAGE = ITEM2 / 'reports/final_source_coverage.tsv'
CONTEXT_TARGETS = ITEM2 / 'reports/final_context_targets.tsv'
ENTRIES = ITEM2 / 'reports/item2_neighbor_cap_entries.tsv'
ITEM2_AUDIT = ITEM2 / 'reports/item2_neighbor_cap_diff.json'
EXPECTED_SMALL = {
    str(COVERAGE): 'dc4872e99d9ad488b40d6ec1b0f4c31058b074f7e694bf4d4da3588cb0510b3d',
    str(CONTEXT_TARGETS): 'f946814a31796e80046a28bd5ca131d9c1fd44a646b761729461ac5925dbc730',
    str(ENTRIES): 'a99b85bdd5423a12abe5ca65de72cd066a725ffee60da4ad58568c8db8fee3b9',
    str(ITEM2_AUDIT): 'ec892fff9480188e11270e1209cb08f1a969e1189de7932c5a9213f5e76b5445',
    str(SEED_TSV): '42e029b827f82782ed00b60d04575d9a4b4c9b86ffb951eb726aa9d722ad9ced',
}


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def digest(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda: f.read(8 << 20), b''):
            h.update(block)
    return h.hexdigest()


def read_table(p, delimiter=','):
    with Path(p).open(newline='') as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def truth(value):
    require(value in {'True', 'False'}, f'noncanonical boolean {value!r}')
    return value == 'True'


def number(value):
    return float(value) if value else float('nan')


def same_bits(a, b):
    return a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes()


def encoded_hash(values):
    return hashlib.sha256('\n'.join(values).encode()).hexdigest()


def main(args, result):
    require(digest(LOCK) == LOCK_SHA, 'baseline lock SHA mismatch')
    require(digest(SOURCE) == SOURCE_SHA, 'audited production source SHA mismatch')
    require(digest(SPEC) == SPEC_FILE_SHA, 'frozen validation spec file SHA mismatch')
    for path, expected in EXPECTED_SMALL.items():
        require(digest(path) == expected, f'provenance SHA mismatch: {path}')
    checksums = json.loads(args.checksum_evidence.read_text())
    require(checksums['status'] == 'PASS', 'root checksum audit not PASS')
    require(checksums['baseline_lock_sha256'] == LOCK_SHA, 'root lock differs')
    require(checksums['unique_baseline_lock_objects'] == checksums['passed_baseline_objects'] == 31,
            'root baseline lock must pass all 31 objects')
    hashed = {r['path']: r for r in checksums['objects']}
    require(all(r['pass'] is True and r['actual_sha256'] == r['expected']['sha256']
                for r in checksums['objects']), 'root checksum record inconsistency')
    lock = json.loads(LOCK.read_text())
    spec = json.loads(SPEC.read_text())
    old_audit = json.loads(ITEM2_AUDIT.read_text())
    require(old_audit['verdict'] == 'PASS', 'Item2 audit not PASS')
    require(spec['profile']['m_initial'] == M, 'legacy explicit m mismatch')
    require(spec['profile']['seed_policy'] == 'legacy_toki315_v0', 'legacy seed policy mismatch')
    require(spec['profile']['global_seed'] == 111101, 'global seed mismatch')
    genes = spec['gene_axis']['genes']
    contexts = spec['contexts']
    require([cs['context_id'] for cs in contexts] == list('ABC'), 'context order mismatch')
    targets = contexts[0]['targets']
    require(len(targets) == len(set(targets)) == 300, 'target axis cardinality')
    require(all(cs['targets'] == targets for cs in contexts), 'per-context target order mismatch')
    require(len(genes) == len(set(genes)) == 18533, 'gene axis cardinality')
    require(encoded_hash(targets) == lock['target_list_sha256'], 'semantic target SHA mismatch')
    require(encoded_hash(genes) == lock['gene_axis_sha256'], 'semantic gene SHA mismatch')
    seeds = read_table(SEED_TSV, '\t')
    seed_json_sha = hashlib.sha256(json.dumps(seeds, sort_keys=True).encode()).hexdigest()
    require(seed_json_sha == old_audit['invariants']['seed_map_legacy'] == old_audit['invariants']['seed_map_uniform'],
            'seed semantic SHA mismatch')
    require(len(seeds) == 2700, 'seed map cardinality')
    result['fixed_semantics'] = dict(
        target_list_sha256=encoded_hash(targets), gene_axis_sha256=encoded_hash(genes),
        target_order=targets, gene_count=len(genes), m=M, seed_policy='legacy_toki315_v0', global_seed=111101,
        seed_map_tsv_sha256=digest(SEED_TSV), seed_map_canonical_json_sha256=seed_json_sha,
        coverage_sha256=digest(COVERAGE), context_targets_sha256=digest(CONTEXT_TARGETS))

    # Extract only the already-audited CAP assignment and pure apply_cap function.
    # No project package import or source top-level execution occurs.
    source_text = SOURCE.read_text()
    tree = ast.parse(source_text)
    cap_node = next(n for n in tree.body if isinstance(n, ast.Assign)
                    and any(isinstance(t, ast.Name) and t.id == 'CAP' for t in n.targets))
    require(ast.literal_eval(cap_node.value) == CAP, 'cap constants changed')
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == 'apply_cap')
    module = ast.Module(body=[ast.ImportFrom(module='__future__', names=[ast.alias(name='annotations')], level=0),
                              cap_node, fn], type_ignores=[])
    ast.fix_missing_locations(module)
    namespace = {'np': np, 'pd': pd}
    exec(compile(module, str(SOURCE), 'exec'), namespace)
    existing_apply_cap = namespace['apply_cap']
    source_fn = ast.get_source_segment(source_text, fn)
    result['production_function'] = dict(
        source_path=str(SOURCE), source_sha256=SOURCE_SHA,
        extracted_apply_cap_source_sha256=hashlib.sha256(source_fn.encode()).hexdigest(),
        cap_values=CAP, function_executed_without_project_import=True,
        threshold_rule='2000 < dist <= 50000; 2-10kb if dist <= 10000 else 10-50kb',
        sign_gate='saved raw Orion HCT116 < 0 and saved raw Orion HEK293T < 0',
        weaker_than_cap_rule='replace only if D[target,gene_idx] > CAP[band]',
        orion_arrays_reloaded=False, pb_reconstructed=False)

    pair_rec = lock['downstream_pb_inputs']['pairs_2_50kb_gated']
    prom_rec = lock['downstream_pb_inputs']['promoter_pairs']
    for rec in (pair_rec, prom_rec):
        require(digest(rec['path']) == rec['sha256'], 'frozen pair-table SHA mismatch')
    pairs = read_table(pair_rec['path'])
    promoters = read_table(prom_rec['path'])
    tpos = {t: i for i, t in enumerate(targets)}
    candidate_coords, gated_coords, promoter_coords, caps = set(), set(), set(), {}
    for r in pairs:
        i, j = tpos[r['target']], int(r['gene_idx'])
        require(genes[j] == r['neighbour'], 'neighbor gene index/axis mismatch')
        dist = int(r['dist'])
        require(2000 < dist <= 50000, 'distance outside frozen 2-50kb rule')
        require(r['band'] == ('2-10kb' if dist <= 10000 else '10-50kb'), 'distance band mismatch')
        gate = truth(r['gate'])
        require(gate == (number(r['orion_hct_raw']) < 0 and number(r['orion_hek_raw']) < 0),
                'frozen sign gate inconsistent with saved Orion deltas')
        candidate_coords.add((i, j))
        if gate:
            gated_coords.add((i, j))
            caps[(i, j)] = min(caps.get((i, j), math.inf), CAP[r['band']])
    for r in promoters:
        i, j = tpos[r['target']], int(r['gene_idx'])
        require(genes[j] == r['neighbour'], 'promoter gene axis mismatch')
        require(int(r['dist']) <= 2000, 'promoter distance outside <=2kb')
        promoter_coords.add((i, j))
    require(len(pairs) == len(candidate_coords) == 489, 'candidate coordinate count mismatch')
    require(len(gated_coords) == 227, 'gated coordinate count mismatch')
    require(len(promoter_coords) == 66 and not (gated_coords & promoter_coords), 'promoter overlap/count mismatch')
    result['pairs'] = dict(candidate_coordinates=489, gated_coordinates=227,
                           promoter_coordinates=66, gated_promoter_overlap=0,
                           frozen_pairs_sha256=pair_rec['sha256'], promoter_pairs_sha256=prom_rec['sha256'],
                           sign_gate_checked_from_saved_raw_values=True)
    gated_df = pd.DataFrame([dict(target=r['target'], gene_idx=int(r['gene_idx']), band=r['band'], gate=truth(r['gate']))
                             for r in pairs])
    entries = read_table(ENTRIES, '\t')
    result['per_context'] = {}
    result['pb_inputs'] = {}
    for c in 'ABC':
        cpm_rec = lock['frozen_cpm_render_D'][c]
        new_rec = cpm_rec if c == 'A' else lock['not_used_by_toki315_render']['cpm_prom_nb50_B_C'][c]
        old_rec = lock['downstream_pb_inputs']['cpm_prom'][c] if c == 'A' else cpm_rec
        for rec in (cpm_rec, new_rec, old_rec, lock['frozen_pb_render_D'][c]):
            row = hashed[rec['path']]
            require(row['actual_sha256'] == rec['sha256'] and row['pass'] is True,
                    f'root checksum disagreement for {rec["path"]}')
        touched = {r['path']: (Path(r['path']).stat().st_size, Path(r['path']).stat().st_mtime_ns)
                   for r in (cpm_rec, new_rec, old_rec)}
        old = np.load(old_rec['path'], mmap_mode='r', allow_pickle=False)
        parent = np.load(cpm_rec['path'], mmap_mode='r', allow_pickle=False)
        new = np.load(new_rec['path'], mmap_mode='r', allow_pickle=False)
        require(old.shape == parent.shape == new.shape == (300, 18533), f'{c}: matrix shape mismatch')
        require(old.dtype == parent.dtype == new.dtype == np.dtype('float64'), f'{c}: dtype mismatch')
        reproduced, changed_by_function = existing_apply_cap(old, targets, gated_df)
        changed_parent, changed_prom, rows_changed = set(), set(), set()
        outside, at_promoter, at_nonneighbor = 0, 0, 0
        for i in range(300):
            expected = np.array(old[i], copy=True)
            for (ti, j), cap in caps.items():
                if ti == i:
                    expected[j] = min(float(old[i, j]), cap)
            require(same_bits(expected, new[i]), f'{c}: independent min-cap bit mismatch at row {i}')
            require(same_bits(reproduced[i], new[i]), f'{c}: production function bit mismatch at row {i}')
            require(np.isfinite(new[i]).all(), f'{c}: NaN/Inf')
            bitdiff = np.flatnonzero(parent[i].view(np.uint64) != new[i].view(np.uint64))
            numericdiff = np.flatnonzero(parent[i] != new[i])
            require(np.array_equal(bitdiff, numericdiff), f'{c}: hidden signed-zero/bit-only difference at row {i}')
            promdiff = np.flatnonzero(old[i].view(np.uint64) != new[i].view(np.uint64))
            changed_prom.update((i, int(j)) for j in promdiff)
            for j in bitdiff:
                ij = (i, int(j))
                changed_parent.add(ij)
                rows_changed.add(i)
                outside += int(ij not in gated_coords)
                at_promoter += int(ij in promoter_coords)
                at_nonneighbor += int(ij not in candidate_coords and ij not in promoter_coords)
            # Exact byte comparison of every unchanged coordinate, beyond numeric equality.
            keep = np.ones(18533, dtype=bool)
            keep[bitdiff] = False
            require(same_bits(parent[i, keep], new[i, keep]), f'{c}: unchanged bits differ at row {i}')
        require(len(changed_parent) == (0 if c == 'A' else 135), f'{c}: parent changed-coordinate count')
        require(len(rows_changed) == {'A': 0, 'B': 91, 'C': 94}[c], f'{c}: parent changed-target count')
        require(outside == at_promoter == at_nonneighbor == 0, f'{c}: out-of-scope coordinates')
        require(len(changed_prom) == old_audit['per_context'][c]['uniform_vs_prom_changed_entries'],
                f'{c}: Item2 promoter-relative change count mismatch')
        require(changed_by_function == len(changed_prom), f'{c}: original function change count mismatch')
        ectx = [r for r in entries if r['context'] == c]
        require(len(ectx) == 592, f'{c}: Item2 entry row count')
        audit_coords = set()
        for r in ectx:
            if not truth(r['on_gene_axis']):
                require(not truth(r['changed']), f'{c}: off-axis entry marked changed')
                continue
            i, j = tpos[r['target']], int(float(r['gene_idx']))
            require(genes[j] == r['neighbor_gene'], f'{c}: audit gene index mismatch')
            before, after = float(old[i, j]), float(new[i, j])
            require(before == float(r['value_before']) and after == float(r['value_after']),
                    f'{c}: Item2 TSV value differs at {i},{j}')
            require(after == float(r['expected_after']), f'{c}: Item2 TSV expected value differs')
            require(truth(r['changed']) == (before != after), f'{c}: Item2 TSV changed flag differs')
            if truth(r['changed']):
                audit_coords.add((i, j))
        require(audit_coords == changed_prom, f'{c}: exact changed coordinates differ from audited TSV')
        changed_targets = sorted(targets[i] for i in rows_changed)
        detail = [dict(context=c, target=targets[i], row_idx=i, gene_idx=j, gene=genes[j],
                       before=float(parent[i, j]), after=float(new[i, j]), cap=caps[(i, j)])
                  for i, j in sorted(changed_parent)]
        with (args.output / f'CHANGED_COORDINATES_{c}.json').open('x') as f:
            json.dump(detail, f, indent=2); f.write('\n')
        result['per_context'][c] = dict(
            status='PASS', parent_cpm_path=cpm_rec['path'], candidate_cpm_path=new_rec['path'],
            parent_sha256=cpm_rec['sha256'], candidate_sha256=new_rec['sha256'],
            changed_entries_vs_parent=len(changed_parent), changed_targets_count=len(changed_targets),
            changed_targets=changed_targets, changed_targets_sorted_newline_sha256=encoded_hash(changed_targets),
            changed_entries_vs_uncapped_prom=len(changed_prom), changed_outside_gated=outside,
            changed_at_promoter=at_promoter, changed_at_non_neighbor=at_nonneighbor,
            unchanged_bits_exact=True, independent_min_cap_bits_exact=True, original_function_bits_exact=True,
            saved_item2_coordinate_values_exact=True, nan=0, inf=0,
            whole_matrix_same_bits_as_parent=(not changed_parent))
        for path, stamp in touched.items():
            p = Path(path)
            require(stamp == (p.stat().st_size, p.stat().st_mtime_ns), f'input changed during audit: {path}')
        pb = lock['frozen_pb_render_D'][c]
        result['pb_inputs'][c] = dict(path=pb['path'], expected_sha256=pb['sha256'],
                                    verified_sha256=hashed[pb['path']]['actual_sha256'],
                                    verification='root streaming checksum evidence; not loaded or rebuilt')
        del old, parent, new, reproduced
        gc.collect()
    result['checksum_evidence'] = dict(path=str(args.checksum_evidence), sha256=digest(args.checksum_evidence))
    result['source_provenance'] = dict(lock_path=str(LOCK), lock_sha256=LOCK_SHA,
                                      item2_audit_path=str(ITEM2_AUDIT), item2_audit_sha256=digest(ITEM2_AUDIT),
                                      entries_path=str(ENTRIES), entries_sha256=digest(ENTRIES),
                                      spec_path=str(SPEC), spec_file_sha256=SPEC_FILE_SHA)
    result['prohibited_actions'] = dict(render=0, prep=0, submit=0, upload=0, credential_reads=0,
                                         network_requests=0, production_mutations=0, safe_mutations=0,
                                         orion_rebuilds=0, pb_reconstructions=0)
    result['status'] = 'PASS'


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--checksum-evidence', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    started = time.perf_counter()
    result = {'status': 'FAIL', 'claim_label': 'VERIFIED', 'scope': 'input coordinate audit only'}
    code = 0
    try:
        main(args, result)
    except Exception as exc:
        code = 1
        result['failure_type'] = type(exc).__name__
        result['failure'] = str(exc)
        traceback.print_exc()
    result['elapsed_s'] = time.perf_counter() - started
    result['maxrss_kib'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if result['maxrss_kib'] >= 1024 * 1024:
        result['status'] = 'FAIL'
        result['resource_failure'] = 'max RSS >= 1GiB'
        code = 1
    with (args.output / 'COORDINATE_AUDIT.json').open('x') as f:
        json.dump(result, f, indent=2, allow_nan=False); f.write('\n')
    print(json.dumps({k: result.get(k) for k in ['status', 'failure', 'elapsed_s', 'maxrss_kib']}))
    sys.exit(code)
