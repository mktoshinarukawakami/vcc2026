"""Mock-only safety tests. No systemd, Windows commands, arrays or render."""
import copy
import importlib.util
import json
from pathlib import Path
import signal
from types import SimpleNamespace
import tempfile
import unittest
from unittest.mock import Mock, patch

HERE = Path(__file__).resolve().parent


def load(name):
    s = importlib.util.spec_from_file_location('uniform_cap_' + name, HERE / (name + '.py'))
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


L = load('render_launcher')
G = load('scope_guard')


def authorization():
    return {'schema': 'uniform_cap_render_authorization/1', 'candidate': L.CANDIDATE,
            'plan_sha256': L.PLAN_SHA, 'explicit_user_approval': True,
            'approved_actions': ['candidate_render', 'temporary_ac_sleep_change_restore', 'candidate_prep'],
            'render': {'MemoryMax': '23G', 'MemorySwapMax': '8G', 'OOMPolicy': 'continue'},
            'power': {'ac_sleep_minutes': 0, 'restore_original_ac_sleep': True,
                      'dc_changes': False, 'lid_changes': False},
            'approval_evidence': 'SYNTHETIC_TEST_ONLY_NEVER_REAL_APPROVAL'}


class FakePower(L.WindowsPower):
    def __init__(self):
        self.value = {'scheme_guid': '381b4222-f694-41f0-9685-ff5bb260df2e',
                      'active_guid': '381b4222-f694-41f0-9685-ff5bb260df2e',
                      'sleep_ac_seconds': 180, 'sleep_dc_seconds': 180,
                      'hibernate_ac_seconds': 0, 'hibernate_dc_seconds': 0x7fffffff,
                      'lid_ac': 0, 'lid_dc': 0}
        self.calls = []
        self.fail_after_first_mutation = False

    def snapshot(self, guid=None):
        return dict(self.value)

    def set_ac_sleep(self, guid, seconds):
        self.calls.append((guid, seconds))
        self.value['sleep_ac_seconds'] = seconds
        if seconds == 0 and self.fail_after_first_mutation:
            raise RuntimeError('synthetic apply failed after write')


class AuthorizationTests(unittest.TestCase):
    def test_exact_approval_with_extra_prep_action_passes(self):
        L.require_authorization(authorization())

    def test_refuses_missing_or_false_user_approval(self):
        for value in [False, None, 'true', 1]:
            with self.subTest(value=value), self.assertRaises(L.Stop):
                d = authorization(); d['explicit_user_approval'] = value
                L.require_authorization(d)

    def test_wrong_candidate_plan_action_or_envelope_refused(self):
        mutations = [('candidate', 'another'), ('plan_sha256', '0' * 64),
                     ('approved_actions', ['candidate_render']),
                     ('render', {'MemoryMax': '6G', 'MemorySwapMax': '2G', 'OOMPolicy': 'continue'}),
                     ('approval_evidence', '')]
        for key, value in mutations:
            with self.subTest(key=key), self.assertRaises(L.Stop):
                d = authorization(); d[key] = value
                L.require_authorization(d)

    def test_dc_lid_or_missing_restore_permission_refused(self):
        for key, value in [('dc_changes', True), ('lid_changes', True),
                           ('restore_original_ac_sleep', False), ('ac_sleep_minutes', True)]:
            with self.subTest(key=key), self.assertRaises(L.Stop):
                d = authorization(); d['power'][key] = value
                L.require_authorization(d)

    def test_refused_approval_never_touches_power(self):
        power = FakePower(); d = authorization(); d['explicit_user_approval'] = False
        with self.assertRaises(L.Stop):
            with L.temporary_ac_sleep(power, d, lambda x: None):
                self.fail('must not enter')
        self.assertEqual(power.calls, [])


class RestorationTests(unittest.TestCase):
    def test_normal_exit_restores_exact_guid_and_value(self):
        power = FakePower(); before = dict(power.value); events = []
        with L.temporary_ac_sleep(power, authorization(), events.append):
            self.assertEqual(power.value['sleep_ac_seconds'], 0)
            self.assertEqual(events[0]['event'], 'POWER_ORIGINAL_BEFORE_MUTATION')
        self.assertEqual(power.value, before)
        self.assertEqual(power.calls, [(before['scheme_guid'], 0), (before['scheme_guid'], 180)])
        self.assertEqual(events[-1]['event'], 'POWER_RESTORED_VERIFIED')

    def test_body_failure_restores(self):
        power = FakePower()
        with self.assertRaisesRegex(RuntimeError, 'body failed'):
            with L.temporary_ac_sleep(power, authorization(), lambda x: None):
                raise RuntimeError('body failed')
        self.assertEqual(power.value['sleep_ac_seconds'], 180)

    def test_partial_apply_failure_still_restores(self):
        power = FakePower(); power.fail_after_first_mutation = True
        with self.assertRaisesRegex(RuntimeError, 'synthetic apply failed'):
            with L.temporary_ac_sleep(power, authorization(), lambda x: None):
                self.fail('must not enter')
        self.assertEqual(power.value['sleep_ac_seconds'], 180)
        self.assertEqual(len(power.calls), 2)

    def test_actual_signal_handler_paths_restore_and_restore_handlers(self):
        for s in (signal.SIGINT, signal.SIGTERM):
            with self.subTest(signal=s):
                power = FakePower(); old = signal.getsignal(s)
                with self.assertRaises(L.StopRequested):
                    with L.temporary_ac_sleep(power, authorization(), lambda x: None):
                        signal.getsignal(s)(s, None)  # invoke installed handler without sending an OS signal
                self.assertEqual(power.value['sleep_ac_seconds'], 180)
                self.assertEqual(signal.getsignal(s), old)

    def test_changed_original_sleep_or_lid_never_mutated(self):
        for key, value in [('sleep_ac_seconds', 42), ('lid_ac', 1), ('hibernate_ac_seconds', 600)]:
            with self.subTest(key=key):
                power = FakePower(); power.value[key] = value
                with self.assertRaises(L.Stop):
                    with L.temporary_ac_sleep(power, authorization(), lambda x: None):
                        self.fail('must not enter')
                self.assertEqual(power.calls, [])

    def test_external_active_scheme_change_preserved_on_restore(self):
        power = FakePower()
        with L.temporary_ac_sleep(power, authorization(), lambda x: None):
            power.value['active_guid'] = '11111111-1111-1111-1111-111111111111'
        self.assertEqual(power.value['active_guid'], '11111111-1111-1111-1111-111111111111')
        self.assertEqual(power.value['sleep_ac_seconds'], 180)

    def test_non_sleep_mutation_makes_restore_verification_fail_honestly(self):
        power = FakePower(); events = []
        with self.assertRaisesRegex(L.Stop, 'power restoration mismatch'):
            with L.temporary_ac_sleep(power, authorization(), events.append):
                power.value['lid_dc'] = 1
        self.assertEqual(power.value['sleep_ac_seconds'], 180)
        self.assertEqual(events[-1]['event'], 'POWER_RESTORE_FAILED')
        self.assertEqual(power.value['lid_dc'], 1)  # never silently repairs unapproved DC/lid settings

    def test_child_scope_stops_before_power_restoration_on_signal(self):
        power = FakePower(); order = []; receipt = {}
        original_set = power.set_ac_sleep
        def set_sleep(guid, seconds):
            order.append(('sleep', seconds)); original_set(guid, seconds)
        power.set_ac_sleep = set_sleep
        proc = Mock(); proc.poll.return_value = None
        def stop(unit):
            order.append(('stop_scope', unit)); return {'stop_returncode': 0}
        unit = 'uniform-cap-only-v1-render-test.scope'
        before = {'LoadState': 'loaded', 'ActiveState': 'active', 'ControlGroup': '', 'query_returncode': 0}
        after = {'LoadState': 'not-found', 'ActiveState': 'inactive', 'ControlGroup': '', 'query_returncode': 1}
        with self.assertRaises(L.StopRequested), patch.object(L, 'stop_owned_scope', side_effect=stop), patch.object(L, 'owned_unit_state', side_effect=[before, after]):
            with L.temporary_ac_sleep(power, authorization(), lambda x: None):
                try:
                    signal.getsignal(signal.SIGTERM)(signal.SIGTERM, None)
                finally:
                    L.stop_child_before_restore(unit, proc, receipt)
        self.assertEqual(order, [('sleep', 0), ('stop_scope', unit), ('sleep', 180)])
        proc.wait.assert_called_once_with(timeout=30)

    def test_exited_driver_still_stops_actual_loaded_scope(self):
        proc = Mock(); proc.poll.return_value = 0
        before = {'LoadState': 'loaded', 'ActiveState': 'active', 'ControlGroup': '', 'query_returncode': 0}
        after = {'LoadState': 'not-found', 'ActiveState': 'inactive', 'ControlGroup': '', 'query_returncode': 1}
        with patch.object(L, 'owned_unit_state', side_effect=[before, after]), patch.object(L, 'stop_owned_scope', return_value={'stop_returncode': 0}) as stop:
            L.stop_child_before_restore('uniform-cap-only-v1-render-test.scope', proc, {})
        stop.assert_called_once()
        proc.wait.assert_not_called()

    def test_collected_scope_is_verified_without_spurious_stop_failure(self):
        proc = Mock(); proc.poll.return_value = 0
        absent = {'LoadState': 'not-found', 'ActiveState': 'inactive', 'ControlGroup': '', 'query_returncode': 1}
        receipt = {}
        with patch.object(L, 'owned_unit_state', return_value=absent), patch.object(L, 'stop_owned_scope') as stop:
            L.stop_child_before_restore('uniform-cap-only-v1-render-test.scope', proc, receipt)
        stop.assert_not_called()
        self.assertEqual(receipt['scope_stop']['status'], 'COLLECTED_SCOPE_ABSENCE_VERIFIED')

    def test_repeat_signal_during_restore_is_deferred(self):
        power = FakePower(); original_restore = power.restore_snapshot; events = []
        def restore(original):
            signal.getsignal(signal.SIGTERM)(signal.SIGTERM, None)
            return original_restore(original)
        power.restore_snapshot = restore
        with L.temporary_ac_sleep(power, authorization(), events.append):
            pass
        self.assertEqual(power.value['sleep_ac_seconds'], 180)
        self.assertEqual(events[-1]['deferred_signals'], [signal.SIGTERM])


class GuardTests(unittest.TestCase):
    def test_exact_approved_numeric_limits_pass(self):
        G.require_approved_limits({'memory.max': G.MEMORY, 'memory.swap.max': G.SWAP, 'memory.high': 'max'})

    def test_any_effective_mismatch_unknown_or_tighter_high_stops(self):
        for values in [
            {'memory.max': 6 * 2**30, 'memory.swap.max': G.SWAP, 'memory.high': 'max'},
            {'memory.max': G.MEMORY, 'memory.swap.max': 2 * 2**30, 'memory.high': 'max'},
            {'memory.max': 'max', 'memory.swap.max': G.SWAP, 'memory.high': 'max'},
            {'memory.max': G.MEMORY, 'memory.swap.max': G.SWAP, 'memory.high': 1}, {},
        ]:
            with self.subTest(values=values), self.assertRaises(G.GuardStop):
                G.require_approved_limits(values)

    def test_effective_limits_obey_tighter_ancestor(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp); own = base / 'parent' / 'child'; own.mkdir(parents=True)
            for directory, memory in [(base, 'max'), (own.parent, str(22 * 2**30)), (own, str(G.MEMORY))]:
                for key, val in [('memory.max', memory), ('memory.swap.max', str(G.SWAP)), ('memory.high', 'max')]:
                    (directory / key).write_text(val)
            effective, _ = G.effective_limits(own, base)
            self.assertEqual(effective['memory.max'], 22 * 2**30)
            with self.assertRaises(G.GuardStop):
                G.require_approved_limits(effective)

    def test_realistic_hierarchy_root_has_no_controller_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp); own = base / 'parent' / 'child'; own.mkdir(parents=True)
            for directory, memory, swap in [(own.parent, 'max', 'max'), (own, str(G.MEMORY), str(G.SWAP))]:
                for key, val in [('memory.max', memory), ('memory.swap.max', swap), ('memory.high', 'max')]:
                    (directory / key).write_text(val)
            effective, rows = G.effective_limits(own, base)
            G.require_approved_limits(effective)
            self.assertEqual(len(rows), 2)
            self.assertNotIn(str(base), [r['cgroup'] for r in rows])

    def test_missing_nonroot_ancestor_controller_still_stops(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp); own = base / 'parent' / 'child'; own.mkdir(parents=True)
            for key, val in [('memory.max', str(G.MEMORY)), ('memory.swap.max', str(G.SWAP)), ('memory.high', 'max')]:
                (own / key).write_text(val)
            with self.assertRaises(G.GuardStop):
                G.effective_limits(own, base)

    def test_guard_main_never_execs_on_mismatched_same_scope_limits(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); metadata = root / 'metadata.json'
            metadata.write_text(json.dumps({'render_argv': ['/usr/bin/python3', '--fixed-m']}))
            args = SimpleNamespace(metadata=metadata, metadata_sha256=L.sha(metadata),
                                   unit='uniform-cap-only-v1-render-test.scope', receipt=root / 'guard.json')
            original = Path.read_text
            def read_text(path, *a, **kw):
                return '0::/' + args.unit if str(path) == '/proc/self/cgroup' else original(path, *a, **kw)
            executor = Mock()
            with patch.object(Path, 'read_text', new=read_text), patch.object(G, 'effective_limits', return_value=({'memory.max': 6 * 2**30, 'memory.swap.max': G.SWAP, 'memory.high': 'max'}, [])):
                self.assertEqual(G.main(args, executor), 12)
            executor.assert_not_called()
            self.assertFalse(json.loads(args.receipt.read_text())['render_exec_attempted'])

    def test_scope_stop_cannot_target_safe_or_broad_patterns(self):
        for unit in ['app.slice', '*.scope', 'safe-render.scope', 'uniform-cap-only-v1-render-*.scope']:
            with self.subTest(unit=unit), self.assertRaises(L.Stop):
                L.require_owned_unit(unit)


if __name__ == '__main__':
    unittest.main(verbosity=2)
