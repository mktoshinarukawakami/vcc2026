"""Create only new candidate metadata and leaf input references; never render."""
from __future__ import annotations

import csv
import hashlib
import json
import os
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

REPORT = Path(__file__).resolve().parent
ROOT = Path('/home/user/vcc/worktrees/uniform-cap-only-v1')
RUN = ROOT / 'production_runs/validation_leaderboard/uniform_cap_only_v1'
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / 'src'))


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        while b := f.read(8 * 1024 * 1024):
            h.update(b)
    return h.hexdigest()


def write_new(path, data):
    with Path(path).open('x') as f:
        json.dump(data, f, indent=2, ensure_ascii=False)
        f.write('\n')


def main():
    from vcc2026.production.adapters.validation_abc import validation_abc_spec
    from vcc2026.production.spec import structural_problems, list_sha256
    from vcc2026.production.m_policy import resolve_mode, FIXED_VALIDATION
    import yaml

    checksum = json.loads((REPORT / 'INPUT_HASH_AUDIT.json').read_text())
    assert checksum['status'] == 'PASS'
    assert checksum['passed_baseline_objects'] == 31
    coordinate = REPORT / 'coordinate_audit/attempt_01/COORDINATE_AUDIT.json'
    coord = json.loads(coordinate.read_text())
    # The coordinate receipt uses an explicit top-level verdict; reject any non-PASS.
    assert coord.get('status', coord.get('verdict')) == 'PASS'
    head = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip()
    assert head == '5b780a8ce50bda5f1c1053a88082d9d73ce1b00c'
    assert not subprocess.check_output(['git', 'diff', '--name-only'], cwd=ROOT, text=True).strip()
    assert not subprocess.check_output(['git', 'diff', '--cached', '--name-only'], cwd=ROOT, text=True).strip()
    lock = json.loads((ROOT / 'baselines/toki315/baseline_artifacts.lock.json').read_text())
    assert sha(ROOT / 'baselines/toki315/baseline_artifacts.lock.json') == checksum['baseline_lock_sha256']

    RUN.mkdir(parents=True, exist_ok=False)
    cache = ROOT / 'private_cache/uniform_cap_only_v1'
    cache.mkdir(parents=True, exist_ok=False)
    prep_tmp = RUN / 'prep_tmp'
    prep_tmp.mkdir(exist_ok=False)
    references = []
    for relative, source in [
        ('data/processed/orion/pseudobulk.parquet', '/home/user/vcc/data/processed/orion/pseudobulk.parquet'),
        ('data/raw/orion/metadata/gene_metadata.parquet', '/home/user/vcc/data/raw/orion/metadata/gene_metadata.parquet'),
    ]:
        link = ROOT / relative
        assert not link.exists() and not link.is_symlink()
        assert Path(source).is_file()
        link.parent.mkdir(parents=True, exist_ok=True)
        link.symlink_to(source)
        references.append({'path': str(link), 'source': source, 'kind': 'leaf_symlink_read_only_input',
                           'source_sha256': sha(source)})

    spec = validation_abc_spec(ROOT, controls_dir='/home/user/vcc/data/external/vcc_2026_controls',
                               neighbor_policy='uniform_cis_cap_v1')
    assert not structural_problems(spec)
    assert spec.context_ids == ['A', 'B', 'C']
    assert spec.gene_axis['n_genes'] == 18533
    assert spec.gene_axis['sha256'] == lock['gene_axis_sha256']
    m = {'A': 1.54, 'B': 1.595, 'C': 1.6607}
    assert spec.profile['m_initial'] == m
    assert spec.profile['seed_policy'] == 'legacy_toki315_v0'
    assert spec.profile['global_seed'] == 111101
    cfg = yaml.safe_load((ROOT / 'configs/production.yaml').read_text())
    assert resolve_mode(spec, cfg['render'], full_panel=True) == FIXED_VALIDATION
    assert cfg['render']['k_collapse'] == 200
    targets = list(spec.contexts[0].targets)
    for c in spec.contexts:
        assert len(c.targets) == 300 and c.targets == targets
        assert all(n == 400 for n in c.output_cells.values())
        assert c.target_list_sha256 == lock['target_list_sha256']
        assert c.control_sha256 == lock['controls'][c.context_id]['sha256']
    spec_path = RUN / 'validation_spec.json'
    assert not spec_path.exists()
    spec.save(spec_path)
    rows = RUN / 'rows.json'
    with rows.open('x') as f:
        f.write(json.dumps(targets))
    assert sha(rows) == 'b20ab3deb08a4cf3d6d7da1489a8611d3dc210486eb3a97a627eec2fb8c5a982'

    art = {}
    for c in spec.context_ids:
        d = lock['frozen_cpm_render_D']['A'] if c == 'A' else lock['not_used_by_toki315_render']['cpm_prom_nb50_B_C'][c]
        p = lock['frozen_pb_render_D'][c]
        assert '_pc300000_voteagree0.5.npy' not in p['path']
        art[c] = {'d_cpm': d['path'], 'd_cpm_rows': str(rows), 'd_cpm_sha256': d['sha256'],
                  'd_pb': p['path'], 'd_pb_rows': str(rows), 'd_pb_sha256': p['sha256']}
    write_new(RUN / 'art.json', art)

    code_names = [
        'configs/production.yaml', 'configs/production_resources.yaml', 'configs/canonical_genes.yaml',
        'data/external/gene_names.csv',
        'scripts/production/render_contexts.py', 'scripts/production/full_render_compat.py',
        'src/vcc2026/production/adapters/validation_abc.py', 'src/vcc2026/production/spec.py',
        'src/vcc2026/production/m_policy.py', 'src/vcc2026/production/seeds.py',
        'src/vcc2026/production/neighbors.py', 'src/vcc2026/harmonize/genes.py',
        'scripts/build_vcc_submission_v4.py', 'scripts/build_v11_dualmoment_render.py',
        'scripts/dual_moment_emitter.py', 'scripts/collapse_test_contextA.py',
        'scripts/build_voteagree_punchnorm_and_norm13.py', 'scripts/renderer_pds_topline.py',
    ]
    receipt = {
        'status': 'METADATA_AND_INPUTS_PREPARED_NO_RENDER',
        'utc': datetime.now(timezone.utc).isoformat(),
        'candidate': 'uniform-cap-only-v1', 'worktree': str(ROOT), 'head': head,
        'branch': 'validation/uniform-cap-only-v1', 'run_dir': str(RUN),
        'private_cache': str(cache), 'private_prep_tmp': str(prep_tmp),
        'spec_path': str(spec_path), 'spec_file_sha256': sha(spec_path), 'spec_sha256': spec.spec_sha256,
        'rows_path': str(rows), 'rows_file_sha256': sha(rows),
        'target_list_sha256': list_sha256(targets), 'gene_axis_sha256': spec.gene_axis['sha256'],
        'artifacts_path': str(RUN / 'art.json'), 'artifacts_file_sha256': sha(RUN / 'art.json'),
        'render_inputs': art, 'input_leaf_references': references,
        'metadata_reference_note': 'gene_metadata.parquet is additionally SHA-pinned here; it is not covered by the 31-object legacy lock. Historical parent hash for this extra reference is UNKNOWN; exact output equality gates remain mandatory.',
        'code_sha256': {name: sha(ROOT / name) for name in code_names},
        'input_hash_audit_path': str(REPORT / 'INPUT_HASH_AUDIT.json'),
        'input_hash_audit_sha256': sha(REPORT / 'INPUT_HASH_AUDIT.json'),
        'coordinate_audit_path': str(coordinate), 'coordinate_audit_sha256': sha(coordinate),
        'frozen_legacy_m': m, 'm_mode': FIXED_VALIDATION,
        'seed_policy': 'legacy_toki315_v0', 'global_seed': 111101,
        'legacy_seed_map_path': '/home/user/vcc/data/interim/production_runs/item1_full_compat/seed_map.tsv',
        'legacy_seed_map_file_sha256': '42e029b827f82782ed00b60d04575d9a4b4c9b86ffb951eb726aa9d722ad9ced',
        'legacy_seed_rows_canonical_json_sha256': 'f6aefbe871452be5a9ea516c2c9107317f20202f997f9f69bcb30578889bf7d9',
        'source_coverage_path': '/home/user/vcc_item2/reports/final_source_coverage.tsv',
        'source_coverage_sha256': 'dc4872e99d9ad488b40d6ec1b0f4c31058b074f7e694bf4d4da3588cb0510b3d',
        'path_only_metadata_change': 'Absolute controls_dir changes spec paths and hashes; control bytes/axis/targets/m/seeds remain fixed.',
        'render_argv': ['/home/user/vcc/.venv-ce/bin/python3', str(ROOT / 'scripts/production/render_contexts.py'),
                        '--root', str(ROOT), '--spec', str(spec_path), '--config', str(ROOT / 'configs/production.yaml'),
                        '--artifacts', str(RUN / 'art.json'), '--run-dir', str(RUN), '--fixed-m'],
        'resource_preflight': 'PENDING; do not launch this argv directly',
        'render_count': 0, 'prep_count': 0, 'submit_count': 0, 'upload_count': 0,
        'raw_pb_input': False, 'old_prediction_reused_as_candidate': False,
        'safe_mutations': 0,
    }
    write_new(REPORT / 'CANDIDATE_METADATA.json', receipt)
    for path in [spec_path, rows, RUN / 'art.json']:
        path.chmod(0o444)
    print(json.dumps({'status': receipt['status'], 'head': head, 'spec_sha256': spec.spec_sha256,
                      'render_argv_recorded_only': True, 'render_count': 0}))


if __name__ == '__main__':
    main()
