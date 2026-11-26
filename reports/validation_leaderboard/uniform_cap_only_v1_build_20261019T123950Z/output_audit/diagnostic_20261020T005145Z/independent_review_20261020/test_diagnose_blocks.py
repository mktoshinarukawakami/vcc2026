"""Small in-memory block records only; no production data scan or execution."""
from copy import deepcopy
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from unittest import mock

DRIVER = Path(__file__).resolve().parents[1] / 'diagnose_blocks.py'
spec = importlib.util.spec_from_file_location('independent_block_diagnosis', DRIVER)
diagnosis = importlib.util.module_from_spec(spec)
spec.loader.exec_module(diagnosis)


def records():
    return [dict(block=i * 2 + j, context=context, target='T' + str(j), rows=400,
                 sha256='0' * 64, total=20, nnz=3)
            for i, context in enumerate(('A', 'B', 'C')) for j in range(2)]


class DiagnosticTests(unittest.TestCase):
    def test_missing_extra_and_a_equal_reported_without_promotion(self):
        parent = records(); candidate = deepcopy(parent)
        candidate[3]['sha256'] = '1' * 64
        detail, rows = diagnosis.comparison_detail(candidate, parent, {'A': [], 'B': ['T0'], 'C': ['T0']})
        self.assertEqual(['T0'], detail['per_context']['B']['missing_targets'])
        self.assertEqual(['T1'], detail['per_context']['B']['extra_targets'])
        self.assertEqual(['T0'], detail['per_context']['C']['missing_targets'])
        self.assertEqual([], detail['per_context']['C']['actual_targets'])
        self.assertTrue(detail['A_all_blocks_equal'])
        self.assertFalse(detail['exact_changed_target_sets'])
        self.assertEqual(1, detail['changed_blocks'])
        self.assertEqual(5, detail['unchanged_blocks'])
        self.assertEqual(6, len(rows))

    def test_a_difference_is_explicit(self):
        parent = records(); candidate = deepcopy(parent)
        candidate[0]['sha256'] = '1' * 64
        detail, rows = diagnosis.comparison_detail(candidate, parent, {'A': [], 'B': [], 'C': []})
        self.assertFalse(detail['A_all_blocks_equal'])
        self.assertEqual(['T0'], detail['per_context']['A']['extra_targets'])
        self.assertFalse(detail['exact_changed_target_sets'])

    def test_parent_alignment_or_length_change_fails(self):
        parent = records(); candidate = deepcopy(parent)
        candidate[2]['target'] = 'WRONG'
        with self.assertRaisesRegex(RuntimeError, 'KEY_MISMATCH'):
            diagnosis.comparison_detail(candidate, parent, {'A': [], 'B': [], 'C': []})
        with self.assertRaisesRegex(RuntimeError, 'COUNT_MISMATCH'):
            diagnosis.comparison_detail(parent[:-1], parent, {'A': [], 'B': [], 'C': []})

    def test_scan_and_comparison_saved_before_real_strict_comparator_fail(self):
        original_sha = diagnosis.sha(diagnosis.ORIGINAL)
        module = diagnosis.load_original()
        parent = records(); candidate = deepcopy(parent)
        candidate[3]['sha256'] = '1' * 64
        scan = dict(semantic_sha256='a' * 64, blocks=candidate, shape=[2400, 3])
        module.scan_prediction = mock.Mock(return_value=scan)
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary); captured = {}
            diagnosis.install_capture(module, output, captured)
            self.assertIs(module.scan_prediction('SYNTHETIC_NEVER_OPENED'), scan)
            with self.assertRaisesRegex(module.AuditStop, 'changed block target set differs'):
                module.compare_blocks(candidate, parent, {'A': [], 'B': ['T0'], 'C': ['T0']})
            for name in ('SCAN_RESULT.json', 'CANDIDATE_BLOCK_HASHES.tsv', 'BLOCK_COMPARISON.json', 'BLOCK_AUDIT.tsv'):
                self.assertTrue((output / name).is_file(), name)
                self.assertEqual(0, (output / name).stat().st_mode & 0o222)
            detail = json.loads((output / 'BLOCK_COMPARISON.json').read_text())
            self.assertEqual(['T0'], detail['per_context']['B']['missing_targets'])
            self.assertEqual(['T1'], detail['per_context']['B']['extra_targets'])
            self.assertEqual(detail, captured['comparison'])
        self.assertEqual(original_sha, diagnosis.sha(diagnosis.ORIGINAL))

    def test_matching_comparison_still_calls_real_original(self):
        module = diagnosis.load_original()
        parent = records(); candidate = deepcopy(parent)
        candidate[2]['sha256'] = '1' * 64
        with tempfile.TemporaryDirectory() as temporary:
            diagnosis.install_capture(module, Path(temporary), {})
            result = module.compare_blocks(candidate, parent, {'A': [], 'B': ['T0'], 'C': []})
            self.assertEqual('PASS', result['status'])
            self.assertEqual(1, result['changed_blocks'])

    def test_capture_reexecution_cannot_overwrite_evidence(self):
        module = diagnosis.load_original()
        parent = records(); candidate = deepcopy(parent)
        module.scan_prediction = mock.Mock(return_value={'blocks': candidate})
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary)
            diagnosis.install_capture(module, output, {})
            module.scan_prediction('SYNTHETIC_NEVER_OPENED')
            before = (output / 'SCAN_RESULT.json').read_bytes()
            with self.assertRaises(FileExistsError):
                module.scan_prediction('SYNTHETIC_NEVER_OPENED')
            self.assertEqual(before, (output / 'SCAN_RESULT.json').read_bytes())


if __name__ == '__main__':
    unittest.main()
