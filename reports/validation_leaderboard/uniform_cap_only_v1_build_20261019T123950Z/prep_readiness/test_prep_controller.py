"""Small mocked lifecycle tests; never invokes real power/systemd/prep."""
import argparse
from contextlib import contextmanager
import json
from pathlib import Path
import signal
import subprocess
import tempfile
import types
import unittest
from unittest import mock

import candidate_prep as cp
import prep_controller as pc


class Tests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.run = self.root / "run"; self.run.mkdir()
        self.attempt = self.root / "outer"; self.attempt.mkdir()
        self.unit = "vcc-mock-def-full-prep-uco-dryrun-20261019140000.scope"

    def test_real_authorization_and_helper_source_are_pinned_without_power_calls(self):
        helper = pc.load_power_helper()
        with mock.patch.object(helper.WindowsPower, "_run", side_effect=AssertionError("power command")):
            document = pc.load_authorization(helper)
        self.assertTrue(document["explicit_user_approval"])
        self.assertEqual(cp.sha(pc.AUTHORIZATION), pc.AUTHORIZATION_SHA)

    def test_authorization_hash_mismatch_refused(self):
        with mock.patch.object(cp, "sha", return_value="wrong"):
            with self.assertRaisesRegex(cp.Refusal, "AUTHORIZATION_HASH_MISMATCH"):
                pc.load_authorization(types.SimpleNamespace())

    def test_60s_ac_samples_without_wallclock_wait(self):
        clock = [0.0]
        samples = []
        def ac(): samples.append(clock[0]); return 1
        helper = types.SimpleNamespace(ac_online=ac)
        result = pc.ac_stable_60s(helper, monotonic=lambda: clock[0],
                                sleep=lambda seconds: clock.__setitem__(0, clock[0] + seconds))
        self.assertEqual(samples, list(range(0, 61, 5)))
        self.assertEqual(result["elapsed_monotonic_s"], 60)

    def test_ac_drop_during60s_refuses_before_prep(self):
        values = iter([1, 1, 0])
        helper = types.SimpleNamespace(ac_online=lambda: next(values))
        clock = [0.0]
        with self.assertRaisesRegex(cp.Refusal, "AC_OFFLINE"):
            pc.ac_stable_60s(helper, monotonic=lambda: clock[0],
                            sleep=lambda seconds: clock.__setitem__(0, clock[0] + seconds))

    def fake_preflight(self, *, swap=45*cp.GIB, disk=100*cp.GIB, power=None, reboot=None,
                       heavy=None, psi="some avg10=0.00 avg60=0.00 avg300=0.00 total=0\nfull avg10=0.00 avg60=0.00 avg300=0.00 total=0\n"):
        memory = self.root / "meminfo"
        memory.write_text("MemTotal: 26000000 kB\nMemAvailable: 23000000 kB\nSwapTotal: 50331648 kB\nSwapFree: " + str(swap // 1024) + " kB\n")
        psi_path = self.root / "memory.pressure"; psi_path.write_text(psi)
        helper = types.SimpleNamespace(ac_online=lambda:1,
                    reboot_state=lambda: reboot if reboot is not None else {"cbc_reboot_pending":False,"wu_reboot_required":False},
                    other_heavy_processes=lambda: heavy if heavy is not None else [])
        snapshot = power if power is not None else {"sleep_ac_seconds":0,"hibernate_ac_seconds":0,"lid_ac":0}
        power = types.SimpleNamespace(snapshot=lambda: snapshot)
        request = {"mode":"dryrun","prediction_sha256":"a"*64}
        with mock.patch.object(pc.shutil,"disk_usage",return_value=types.SimpleNamespace(free=disk)):
            return pc.fresh_preflight(helper,power,request,ac_checker=lambda helper:{"status":"PASS"},
                                     meminfo_path=memory,psi_path=psi_path)

    def test_fresh_preflight_exact45_swap100_disk_passes(self):
        # Separate local power variable to avoid closure confusion in fixture.
        memory=self.root/"meminfo"; memory.write_text("MemTotal: 26000000 kB\nMemAvailable: 23000000 kB\nSwapTotal: 50331648 kB\nSwapFree: 47185920 kB\n")
        psi=self.root/"pressure";psi.write_text("full avg10=0.00 avg60=0.00 avg300=0.00 total=0\n")
        helper=types.SimpleNamespace(ac_online=lambda:1,reboot_state=lambda:{"cbc_reboot_pending":False,"wu_reboot_required":False},other_heavy_processes=lambda:[])
        power=types.SimpleNamespace(snapshot=lambda:{"sleep_ac_seconds":0,"hibernate_ac_seconds":0,"lid_ac":0})
        with mock.patch.object(pc.shutil,"disk_usage",return_value=types.SimpleNamespace(free=100*cp.GIB)):
            result=pc.fresh_preflight(helper,power,{"mode":"dryrun","prediction_sha256":"a"*64},ac_checker=lambda h:{"status":"PASS"},meminfo_path=memory,psi_path=psi)
        self.assertFalse(result["auth_required"])
        self.assertEqual(result["swap_free_bytes"],45*cp.GIB)

    def test_fresh_preflight_rejects_sleep_lid_reboot_heavy_low_swap_disk(self):
        cases=[{"power":{"sleep_ac_seconds":180,"hibernate_ac_seconds":0,"lid_ac":0}},
               {"power":{"sleep_ac_seconds":0,"hibernate_ac_seconds":1,"lid_ac":0}},
               {"power":{"sleep_ac_seconds":0,"hibernate_ac_seconds":0,"lid_ac":1}},
               {"reboot":{"cbc_reboot_pending":True,"wu_reboot_required":False}},
               {"heavy":[{"pid":9999,"rss_bytes":2*cp.GIB}]},
               {"swap":45*cp.GIB-1024},{"disk":100*cp.GIB-1},{"psi":"UNKNOWN"}]
        for case in cases:
            with self.subTest(case=case),self.assertRaises(cp.Refusal):self.fake_preflight(**case)

    def config(self):
        path=self.root/"launch_config.json"
        path.write_text(json.dumps({"unit":self.unit.removesuffix(".scope")}))
        return path

    def test_cleanup_stops_loaded_actual_unit_even_without_driver_object(self):
        config=self.config();states=iter([{"LoadState":"loaded","ActiveState":"active","ControlGroup":"/x/"+self.unit,"query_returncode":0},
                                         {"LoadState":"not-found","ActiveState":"inactive","ControlGroup":"","query_returncode":4}])
        commands=[];events=[]
        def run(command,**kwargs):commands.append(command);return types.SimpleNamespace(returncode=0)
        result=pc.cleanup_prep(config,events.append,state_reader=lambda unit:next(states),runner=run)
        self.assertEqual(commands,[["systemctl","--user","stop",self.unit]])
        self.assertEqual(result["status"],"PREP_SCOPE_STOPPED_AND_EMPTY")

    def test_cleanup_accepts_verified_collected_unit_without_spurious_stop(self):
        state={"LoadState":"not-found","ActiveState":"inactive","ControlGroup":"","query_returncode":4}
        with mock.patch.object(pc.subprocess,"run",side_effect=AssertionError("stop must not run")):
            result=pc.cleanup_prep(self.config(),lambda e:None,state_reader=lambda u:state,
                                   runner=lambda *a,**k:(_ for _ in()).throw(AssertionError("stop")))
        self.assertEqual(result["status"],"COLLECTED_PREP_SCOPE_ABSENCE_VERIFIED")

    def test_cleanup_missing_config_does_not_query_or_stop(self):
        result=pc.cleanup_prep(self.root/"absent.json",lambda e:None,
                               state_reader=lambda u:(_ for _ in()).throw(AssertionError("query")))
        self.assertEqual(result["status"],"NO_PREP_LAUNCH_CONFIG_CREATED")

    def test_cleanup_wrong_unit_refuses_before_any_command(self):
        for unit in ("vcc-mock-def-full-prep-SAFE.scope","other.scope","*.scope",self.unit+"evil"):
            with self.subTest(unit=unit),self.assertRaises(cp.Refusal):pc.require_owned_prep_unit(unit)

    def test_cleanup_rejects_remaining_processes(self):
        cg=self.root/"cgroup";leaf=cg/"user.slice"/self.unit;leaf.mkdir(parents=True)
        (leaf/"cgroup.procs").write_text("42\n")
        state={"LoadState":"loaded","ActiveState":"inactive","ControlGroup":"/user.slice/"+self.unit,"query_returncode":0}
        with self.assertRaisesRegex(cp.Refusal,"REMAINING_PROCESSES"):pc.require_prep_empty(self.unit,state,cg)

    def test_owned_state_unknown_or_inconsistent_not_found_refused(self):
        with self.assertRaisesRegex(cp.Refusal,"STATE_UNKNOWN"):
            pc.owned_prep_state(self.unit,runner=lambda *a,**k:types.SimpleNamespace(returncode=1,stdout=""))
        with self.assertRaises(cp.Refusal):
            pc.require_prep_empty(self.unit,{"LoadState":"not-found","ActiveState":"active","ControlGroup":""})

    def test_journal_peak_capture_never_defaults_missing_swap_to_zero(self):
        parsed=pc.parse_journal_peaks("scope: Consumed 10min 1s CPU time, 24G memory peak, 35.5G memory swap peak.\n")
        self.assertEqual(parsed["memory_peak_bytes"],24*cp.GIB)
        self.assertEqual(parsed["swap_peak_bytes"],35.5*cp.GIB)
        missing=pc.parse_journal_peaks("scope: Consumed 1s CPU time, 12G memory peak.\n")
        self.assertEqual(missing["swap_peak_bytes"],"UNKNOWN")
        self.assertEqual(pc.parse_journal_peaks("")["memory_peak_bytes"],"UNKNOWN")
        self.assertEqual(pc.parse_journal_peaks("Consumed 1..2G memory peak")["memory_peak_bytes"],"UNKNOWN")

    def test_journal_receipt_is_separate_exclusive_and_unknown_on_query_error(self):
        response=types.SimpleNamespace(returncode=1,stdout="",stderr="synthetic nojournal")
        receipt=pc.journal_receipt(self.config(),self.attempt,runner=lambda *a,**k:response)
        self.assertEqual(receipt["memory_peak_bytes"],"UNKNOWN")
        self.assertEqual(receipt["swap_peak_bytes"],"UNKNOWN")
        self.assertTrue((self.attempt/"JOURNAL_RESOURCES.json").is_file())
        with self.assertRaises(FileExistsError):pc.journal_receipt(self.config(),self.attempt,runner=lambda *a,**k:response)

    def lifecycle(self, action):
        events=[]
        @contextmanager
        def guard(power,auth,sink):
            events.append("power0")
            try:yield
            finally:events.append("restore180")
        helper=types.SimpleNamespace(temporary_ac_sleep=guard,require_authorization=lambda *a,**k:None)
        request={"mode":"dryrun","prediction_sha256":"a"*64}
        def executor(path):
            events.append("executor")
            parsed=json.loads(path.read_text())
            self.assertEqual(parsed["resource_preflight"]["sha256"],cp.sha(Path(parsed["resource_preflight"]["path"])))
            return action()
        def cleaner(config,sink):events.append("stop_actual_scope")
        def preflight(*args):events.append("fresh_preflight");return {"status":"PASS"}
        with mock.patch.object(cp,"RUN",self.run):
            try:result=pc.controlled_prep(helper,None,{},request,self.attempt,lambda e:None,executor=executor,preflight_builder=preflight,cleaner=cleaner)
            finally:self.last_events=events
        return result,events

    def test_normal_lifecycle_stops_scope_before_exact_power_restore(self):
        result,events=self.lifecycle(lambda:{"status":"PASS"})
        self.assertEqual(result["status"],"PASS")
        self.assertEqual(events,["power0","fresh_preflight","executor","stop_actual_scope","restore180"])

    def test_sigterm_exception_lifecycle_cleans_before_power_restore(self):
        error = pc.load_power_helper().StopRequested
        def signal_stop():raise error(signal.SIGTERM)
        with self.assertRaises(error):self.lifecycle(signal_stop)
        self.assertEqual(self.last_events[-2:],["stop_actual_scope","restore180"])

    def test_executor_failure_lifecycle_cleans_before_power_restore(self):
        def fail():raise RuntimeError("synthetic prep failure")
        with self.assertRaisesRegex(RuntimeError,"synthetic"):self.lifecycle(fail)
        self.assertEqual(self.last_events[-2:],["stop_actual_scope","restore180"])

    def test_missing_candidate_permission_never_enters_power_guard(self):
        helper=types.SimpleNamespace(require_authorization=lambda *a,**k:(_ for _ in()).throw(cp.Refusal("permission")),
                                     temporary_ac_sleep=lambda *a:(_ for _ in()).throw(AssertionError("power")))
        with self.assertRaises(cp.Refusal):pc.controlled_prep(helper,None,{}, {"mode":"dryrun"},self.attempt,lambda e:None)


if __name__=="__main__":unittest.main()
