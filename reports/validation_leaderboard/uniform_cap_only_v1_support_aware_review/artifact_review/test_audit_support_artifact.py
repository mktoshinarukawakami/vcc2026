"""Small admission-only tests; no prediction, prep, archive or auth work."""
import copy
import json
from pathlib import Path
import subprocess
import sys
import unittest

import audit_support_artifact as adapter


def raw_fixture():
    rows = []
    for c in 'ABC':
        for j in range(300):
            equal = not (c == 'B' and j < 5 or c == 'C' and j < 3)
            rows.append({'block': len(rows), 'context': c, 'target': 't'+str(j), 'rows': 400,
                         'sha256': ('a' if equal else 'b')*64, 'parent_sha256': 'a'*64,
                         'equal': equal, 'total': 1, 'nnz': 1})
    return {'status': 'PASS', 'eligible_for_prep': True, 'candidate': 'uniform-cap-only-v1',
            'candidate_status': 'ELIGIBLE_FOR_PREP_BY_OPERATOR_EXCEPTION',
            'original_preregistered_verdict': 'FAIL', 'post_hoc_rule_correction': True,
            'score_seen': False, 'model_or_prediction_changed': False,
            'block_comparison': {'status': 'PASS', 'rows': rows, 'changed_blocks': 8, 'unchanged_blocks': 892}}


class AdmissionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.original = adapter.load_original()

    def test_explicit_flags_accepted(self):
        adapter.validate_flags(raw_fixture(), self.original)

    def test_old_fail_score_and_immutable_model_flags_required(self):
        for key, value in (('original_preregistered_verdict', 'PASS'), ('score_seen', True),
                           ('post_hoc_rule_correction', False), ('model_or_prediction_changed', True),
                           ('eligible_for_prep', False)):
            raw = raw_fixture(); raw[key] = value
            with self.subTest(key=key), self.assertRaises(self.original.ArtifactStop):
                adapter.validate_flags(raw, self.original)

    def test_counts_come_from_all900_hashes_without_old185_expectation(self):
        adapter.validate_blocks(raw_fixture(), self.original)

    def test_A_changed_block_rejected(self):
        raw = raw_fixture(); row = raw['block_comparison']['rows'][0]
        row.update(sha256='b'*64, equal=False)
        with self.assertRaises(self.original.ArtifactStop):
            adapter.validate_blocks(raw, self.original)

    def test_missing_row_and_wrong_persisted_counts_rejected(self):
        for kind in ('missing', 'wrong_counts', 'wrong_equal'):
            raw = raw_fixture()
            if kind == 'missing': raw['block_comparison']['rows'].pop()
            elif kind == 'wrong_counts': raw['block_comparison']['changed_blocks'] = 185
            else: raw['block_comparison']['rows'][0]['equal'] = False
            with self.subTest(kind=kind), self.assertRaises(self.original.ArtifactStop):
                adapter.validate_blocks(raw, self.original)

    def test_only_two_admission_assertions_replaced_and_payload_functions_unchanged(self):
        changed = adapter.make_module()
        self.assertEqual(changed._admission_replacements, ['admission', 'blocks'])
        names = ('archive_members', 'validate_tar_tail', 'validate_zstd_frame', 'decode_archive',
                 'check_decoded', 'read_raw_header', 'require_empty_auxiliary_groups',
                 'require_controller_source_bindings', 'require_prep_safety_receipt',
                 'require_execution_binding', 'freeze_success', 'execute_real')
        for name in names:
            with self.subTest(name=name):
                self.assertEqual(getattr(changed, name).__code__.co_code,
                                 getattr(self.original, name).__code__.co_code)

    def test_hotfix_exactly_bound_to_backups_and_record(self):
        prior = self.original.read_json(adapter.OLD_MANIFEST, adapter.OLD_MANIFEST_SHA)
        fixed = adapter.hotfixed_sources(self.original, prior)
        self.assertEqual(len(fixed), 4)
        for path, digest in fixed.items():
            self.assertEqual(self.original.sha(path), digest)
        self.assertEqual(sum(prior['sources'].get(p) not in (None, d) for p, d in fixed.items()), 3)

    def test_hotfix_wrong_record_or_original_pin_rejected(self):
        prior = self.original.read_json(adapter.OLD_MANIFEST, adapter.OLD_MANIFEST_SHA)
        saved = adapter.HOTFIX_SHA
        try:
            adapter.HOTFIX_SHA = '0' * 64
            with self.assertRaises(self.original.ArtifactStop):
                adapter.hotfixed_sources(self.original, prior)
        finally:
            adapter.HOTFIX_SHA = saved
        bad = copy.deepcopy(prior)
        bad['sources'][bad['runtime_bindings']['prep_controller']] = 'f' * 64
        with self.assertRaises(self.original.ArtifactStop):
            adapter.hotfixed_sources(self.original, bad)

    def test_default_cli_performs_no_real_audit(self):
        p = subprocess.run([sys.executable, '-B', str(Path(adapter.__file__))],
                           capture_output=True, text=True, check=True)
        result = json.loads(p.stdout)
        self.assertEqual(result['status'], 'CHECK_ONLY_NO_REAL_AUDIT_OR_FREEZE')
        self.assertEqual(result['original_preregistered_verdict'], 'FAIL')
        self.assertEqual(result['auth_calls'], 0)


if __name__ == '__main__':
    unittest.main(verbosity=2)
