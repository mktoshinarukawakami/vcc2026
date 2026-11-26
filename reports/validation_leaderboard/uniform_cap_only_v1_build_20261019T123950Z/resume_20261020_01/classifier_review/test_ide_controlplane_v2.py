"""Small synthetic tests; never inspect live processes or change power."""
from copy import deepcopy
import hashlib
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace
import unittest
from unittest.mock import patch

HELPER = Path(__file__).resolve().parents[1] / 'ide_controlplane_v2.py'
spec = importlib.util.spec_from_file_location('classifier_review_v2', HELPER)
helper = importlib.util.module_from_spec(spec)
spec.loader.exec_module(helper)
OBSERVED = json.loads((HELPER.parent / 'IDE_IDLE_OBSERVATION.json').read_text())


class ClassifierTests(unittest.TestCase):
    def invoke(self, change=None, original=None, error=None):
        observed = deepcopy(OBSERVED)
        raw = json.dumps(observed).encode()
        before = deepcopy(observed['after'])
        after = deepcopy(before)
        after['monotonic'] += 1
        after['cpu_ticks'] += 15
        parent_before = dict(before, pid=483, ppid=479, start_ticks=5)
        parent_after = deepcopy(parent_before)
        ancestors = {1, 483, 1229, 1256, 9999}
        if change:
            change(before, after, parent_before, parent_after, ancestors)
        original = original if original is not None else [dict(pid=601, rss_bytes=2**30 + 1)]
        module = SimpleNamespace(other_heavy_processes=lambda: deepcopy(original))
        events = []
        reader = SimpleNamespace(read_bytes=lambda: raw)
        effects = error if error else [before, parent_before, after, parent_after]
        with patch.object(helper, 'EVIDENCE', reader), patch.object(helper, 'read_process', side_effect=effects), \
                patch.object(helper, 'ancestor_ids', return_value=ancestors), patch.object(helper.os, 'getuid', return_value=1000), \
                patch.object(helper.time, 'sleep'):
            helper.install(module, hashlib.sha256(raw).hexdigest(), events.append)
            result = module.other_heavy_processes()
        return result, events

    def reject(self, change):
        result, events = self.invoke(change)
        self.assertEqual([601], [row['pid'] for row in result])
        self.assertEqual([], events)

    def test_actual_evidence_valid(self):
        self.assertEqual(601, helper.validate_observation(deepcopy(OBSERVED))['pid'])

    def test_exact_resident_classified(self):
        result, events = self.invoke()
        self.assertEqual([], result)
        self.assertEqual(1, len(events))
        self.assertEqual(.15, events[0]['cpu_core_fraction'])

    def test_unrelated_heavy_retained(self):
        result, _ = self.invoke(original=[dict(pid=601, rss_bytes=2**30 + 1), dict(pid=4321, rss_bytes=2**31)])
        self.assertEqual([4321], [row['pid'] for row in result])

    def test_missing_pinned_pid_returns_original(self):
        result, events = self.invoke(original=[dict(pid=777, rss_bytes=2**31)])
        self.assertEqual([777], [row['pid'] for row in result])
        self.assertEqual([], events)

    def test_pid_reuse_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: b.update(start_ticks=999))

    def test_uid_mismatch_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: b.update(uid=1001))

    def test_exe_change_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: b.update(exe='/usr/bin/node'))

    def test_parent_change_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: b.update(ppid=1))

    def test_parent_exe_mismatch_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: q.update(exe='/usr/bin/node'))

    def test_parent_uid_mismatch_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: q.update(uid=0))

    def test_parent_reuse_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: q.update(start_ticks=888))

    def test_not_own_ancestor_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: ancestors.remove(483))

    def test_cpu_busy_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: b.update(cpu_ticks=a['cpu_ticks'] + 51))

    def test_read_busy_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: b.update(read_bytes=a['read_bytes'] + 2**20 + 1))

    def test_write_busy_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: b.update(write_bytes=a['write_bytes'] + 2**20 + 1))

    def test_zero_elapsed_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: b.update(monotonic=a['monotonic']))

    def test_negative_elapsed_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: b.update(monotonic=a['monotonic'] - 1))

    def test_slow_sampling_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: b.update(monotonic=a['monotonic'] + 5.001))

    def test_nan_elapsed_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: b.update(monotonic=float('nan')))

    def test_cpu_regression_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: b.update(cpu_ticks=a['cpu_ticks'] - 1))

    def test_read_regression_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: b.update(read_bytes=a['read_bytes'] - 1))

    def test_write_regression_rejected(self):
        self.reject(lambda a, b, p, q, ancestors: b.update(write_bytes=a['write_bytes'] - 1))

    def test_process_disappeared_rejected(self):
        result, events = self.invoke(error=FileNotFoundError())
        self.assertEqual([601], [row['pid'] for row in result])
        self.assertEqual([], events)

    def test_permission_failure_rejected(self):
        result, events = self.invoke(error=PermissionError())
        self.assertEqual([601], [row['pid'] for row in result])
        self.assertEqual([], events)

    def test_observation_summary_tampering_rejected(self):
        for key, value in [('cpu_core_fraction', -.1), ('read_bytes_delta', -1), ('write_bytes_delta', 0)]:
            with self.subTest(key=key):
                observed = deepcopy(OBSERVED)
                observed[key] = value
                with self.assertRaises(ValueError):
                    helper.validate_observation(observed)

    def test_observation_identity_change_rejected(self):
        observed = deepcopy(OBSERVED)
        observed['before']['start_ticks'] += 1
        with self.assertRaises(ValueError):
            helper.validate_observation(observed)

    def test_observation_too_short_rejected(self):
        observed = deepcopy(OBSERVED)
        observed['before']['monotonic'] = observed['after']['monotonic'] - 29
        with self.assertRaises(ValueError):
            helper.validate_observation(observed)

    def test_observation_too_long_rejected(self):
        observed = deepcopy(OBSERVED)
        observed['before']['monotonic'] = observed['after']['monotonic'] - 61
        with self.assertRaises(ValueError):
            helper.validate_observation(observed)

    def test_wrong_evidence_sha_rejected(self):
        module = SimpleNamespace(other_heavy_processes=lambda: [])
        with self.assertRaises(RuntimeError):
            helper.install(module, '0' * 64, lambda event: None)


if __name__ == '__main__':
    unittest.main()
