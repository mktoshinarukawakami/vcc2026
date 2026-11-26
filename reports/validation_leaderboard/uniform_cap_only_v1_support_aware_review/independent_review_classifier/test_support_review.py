"""Six tiny synthetic review tests; no actual audit, data or host operations."""
from copy import deepcopy
import importlib.util
from pathlib import Path
from types import SimpleNamespace
import unittest

HERE=Path(__file__).resolve().parents[1]
def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module
audit=load('independent_support_main',HERE/'support_aware_audit.py')
front=load('independent_support_front',HERE/'audit_launcher.py')


def fixture():
    parent=[dict(block=i*300+j,context=c,target=f'T{j:03d}',rows=400,sha256='0'*64,total=20,nnz=3)
            for i,c in enumerate(('A','B','C')) for j in range(300)]
    candidate=deepcopy(parent)
    candidate[301]['sha256']='1'*64
    candidate[603]['sha256']='1'*64
    expected=dict(d_changed_target_set={'A':[],'B':['T001','T002'],'C':['T003']},
        expected_effective_changed_target_set={'A':[],'B':['T001'],'C':['T003']},
        zero_support_only_target_set={'A':[],'B':['T002'],'C':[]},
        changed_coordinates=[dict(context='B',target='T001',effective_changed_coordinate=True,zero_support_changed_coordinate=False),
                             dict(context='B',target='T002',effective_changed_coordinate=False,zero_support_changed_coordinate=True),
                             dict(context='C',target='T003',effective_changed_coordinate=True,zero_support_changed_coordinate=False)])
    return candidate,parent,expected


class Tests(unittest.TestCase):
    def test_valid_support_partition_preserves_all_pass_conditions(self):
        result,targets=audit.compare_support(*fixture())
        self.assertEqual('PASS',result['status']);self.assertEqual(900,len(result['rows']));self.assertEqual(900,len(targets))
        self.assertTrue(all(result['checks'].values()))
        self.assertEqual(['T002'],result['per_context']['B']['zero_support_only_targets'])

    def test_missing_effective_does_not_pass(self):
        candidate,parent,expected=fixture();candidate[301]['sha256']=parent[301]['sha256']
        result,_=audit.compare_support(candidate,parent,expected)
        self.assertEqual('FAIL',result['status'])
        self.assertEqual(['T001'],result['per_context']['B']['missing_effective_targets'])
        self.assertFalse(result['checks']['missing_effective_blocks_zero'])

    def test_unexpected_noncap_and_zero_only_changes_each_fail(self):
        for index,check in [(305,'non_cap_byte_identical'),(302,'zero_support_only_byte_identical')]:
            with self.subTest(index=index):
                candidate,parent,expected=fixture();candidate[index]['sha256']='2'*64
                result,_=audit.compare_support(candidate,parent,expected)
                self.assertEqual('FAIL',result['status'])
                self.assertFalse(result['checks'][check])
                self.assertFalse(result['checks']['unexpected_changed_blocks_zero'])

    def test_a_change_or_key_order_violation_fail(self):
        candidate,parent,expected=fixture();candidate[0]['sha256']='2'*64
        result,_=audit.compare_support(candidate,parent,expected)
        self.assertEqual('FAIL',result['status']);self.assertFalse(result['checks']['A300_byte_identical'])
        candidate,parent,expected=fixture();candidate[0]['target']='WRONG'
        with self.assertRaisesRegex(RuntimeError,'BLOCK_KEY_ORDER_CHANGED'):
            audit.compare_support(candidate,parent,expected)
        candidate,parent,expected=fixture()
        expected['d_changed_target_set']['C'].append('OUTSIDE_PANEL')
        expected['zero_support_only_target_set']['C'].append('OUTSIDE_PANEL')
        with self.assertRaisesRegex(RuntimeError,'D_TARGET_OUTSIDE_CONTEXT_PANEL'):
            audit.compare_support(candidate,parent,expected)

    def test_front_forwards_only_exact_child_frontend_and_manifest(self):
        calls=[];events=[];digest='a'*64
        proxy=front.ScopeProxy(SimpleNamespace(Popen=lambda *a,**kw:calls.append((a,kw))),digest,events)
        command=['systemd-run','--user','--scope','--quiet','--unit=EXACT.scope',
            '-p','MemoryMax=6G','-p','MemorySwapMax=2G','--','/usr/bin/python3','-B',str(front.RUNNER),
            '--scope-child',str(HERE/'audit_execution/synthetic/LAUNCH_CONFIG.json'),'--config-sha256','b'*64]
        before=list(command);proxy.Popen(command,cwd='SYNTHETIC',env={'LANG':'C.UTF-8'})
        expected=list(command);expected[expected.index(str(front.RUNNER))]=str(HERE/'audit_launcher.py')
        expected.extend(['--source-manifest-sha256',digest])
        self.assertEqual(expected,calls[0][0][0]);self.assertEqual(before,command)
        self.assertEqual({'cwd':'SYNTHETIC','env':{'LANG':'C.UTF-8'}},calls[0][1])
        self.assertEqual(1,len(events))

    def test_front_wrong_child_config_or_program_rejected_without_exec(self):
        proxy=front.ScopeProxy(SimpleNamespace(Popen=lambda *a,**kw:self.fail('Popen must not occur')),'a'*64,[])
        command=['systemd-run','--user','--scope','--','/usr/bin/python3','-B',str(front.RUNNER),
            '--scope-child','/tmp/foreign/LAUNCH_CONFIG.json','--config-sha256','b'*64]
        with self.assertRaisesRegex(RuntimeError,'EXACT_REVIEW_CHILD_REQUIRED'):proxy.Popen(command)
        command[command.index(str(front.RUNNER))]='/tmp/foreign.py'
        with self.assertRaisesRegex(RuntimeError,'EXACT_REVIEW_CHILD_REQUIRED'):proxy.Popen(command)


if __name__=='__main__':unittest.main()
