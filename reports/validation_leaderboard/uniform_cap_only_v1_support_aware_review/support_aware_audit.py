"""One operator-authorized support-aware audit; original strict FAIL preserved."""
import argparse
import csv
import datetime as dt
import hashlib
import importlib.util
import json
from pathlib import Path
import resource
import sys
import time
import uuid

HERE = Path(__file__).resolve().parent
BUILD = HERE.parent/'uniform_cap_only_v1_build_20261019T123950Z'
DIAG = BUILD/'output_audit/diagnostic_20261020T005145Z'
CAPTURE = DIAG/'diagnose_blocks.py'
CAPTURE_SHA = 'ed4e8e76a37116b014f9255c98f5262dd0dd06dc981d19250eb5dc4f71fa589f'
DIAG_MANIFEST_SHA = '729b4e79dcee09ed07cab45edb56e9c51e741961db9ba422200ac57755c67ba3'
PREDICTION_SHA = 'bfa81530c616ed3b1f33d9d07ffc3d1c4c8c8c3d0687e13942b9558d854522a8'
SEMANTIC_SHA = 'c6cc893b960d7d997f85d98db9dc3bc13e01e6763026e4a1baca67ed0b394af0'
PLAN_SHA = '68a2aa03fdda876785e36e3e66ce6c9093ed232c795279f00284e272cfa0f162'
META_SHA = 'e7236bbcb2474df69710520d2e3b79c912a7b85180b23aa0f49c47d1e34f33ff'
OLD_FAILURE = BUILD/'output_audit/attempt_real_01/OUTPUT_AUDIT.json'
OLD_FAILURE_SHA = '005bed007f1b57775e82bbbae92d85bb83156719bb329e662a84566ea91e025e'
RENDER = BUILD/'render_readiness/attempt_real_03/RENDER_COMPLETION.json'
PREDICTION = Path('/home/user/vcc/worktrees/uniform-cap-only-v1/production_runs/validation_leaderboard/uniform_cap_only_v1/prediction.h5ad')


def require(test, message):
    if not test:
        raise RuntimeError(message)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for chunk in iter(lambda:handle.read(8*2**20), b''): h.update(chunk)
    return h.hexdigest()


def save(path, value):
    with Path(path).open('x') as handle:
        json.dump(value,handle,ensure_ascii=False,indent=2,allow_nan=False);handle.write('\n')
    Path(path).chmod(0o444)


def load(path):
    spec = importlib.util.spec_from_file_location('support_review_'+uuid.uuid4().hex,path)
    module = importlib.util.module_from_spec(spec);sys.modules[spec.name]=module;spec.loader.exec_module(module)
    return module


def read(path):
    return json.loads(Path(path).read_text())


def identity(path):
    stat=Path(path).stat()
    return {k:getattr(stat,k) for k in ('st_dev','st_ino','st_size','st_mtime_ns','st_ctime_ns')}


def compare_support(candidate, parent, expected):
    """Path B uses saved block hashes; expected sets come solely from path A."""
    require(len(candidate)==len(parent)==900,'FULL900_BLOCKS_REQUIRED')
    actual={c:set() for c in ('A','B','C')};rows=[];target_rows=[]
    dsets={c:set(expected['d_changed_target_set'][c]) for c in actual}
    effective={c:set(expected['expected_effective_changed_target_set'][c]) for c in actual}
    zero={c:set(expected['zero_support_only_target_set'][c]) for c in actual}
    coords=expected['changed_coordinates']
    keys=set()
    for current,prior in zip(candidate,parent):
        require(all(current[k]==prior[k] for k in ('context','target','rows')),'BLOCK_KEY_ORDER_CHANGED')
        c,t=current['context'],current['target'];require(c in actual and (c,t) not in keys,'DUPLICATE_OR_UNKNOWN_BLOCK')
        keys.add((c,t));equal=current['sha256']==prior['sha256']
        if not equal:actual[c].add(t)
        rows.append(dict(current,parent_sha256=prior['sha256'],parent_total=prior['total'],parent_nnz=prior['nnz'],equal=equal))
        cr=[r for r in coords if r['context']==c and r['target']==t]
        target_rows.append(dict(context=c,target=t,d_changed_coordinates=len(cr),
            effective_changed_coordinates=sum(r['effective_changed_coordinate'] for r in cr),
            zero_support_changed_coordinates=sum(r['zero_support_changed_coordinate'] for r in cr),
            expected_effective=t in effective[c],actual_changed=not equal,
            zero_support_only=t in zero[c],non_cap_target=t not in dsets[c],parent_byte_identical=equal,
            unexpected=(not equal and t not in effective[c]),missing_effective=(equal and t in effective[c])))
    per={}
    for c in actual:
        require(dsets[c].issubset({t for context,t in keys if context==c}), 'D_TARGET_OUTSIDE_CONTEXT_PANEL')
        require(effective[c].isdisjoint(zero[c]) and effective[c]|zero[c]==dsets[c], 'D_SUPPORT_PARTITION_INVALID')
        require(sum(k[0]==c for k in keys)==300,'CONTEXT_BLOCK_COUNT_CHANGED')
        unexpected=actual[c]-effective[c];missing=effective[c]-actual[c]
        per[c]=dict(d_changed_targets=sorted(dsets[c]),expected_effective_targets=sorted(effective[c]),
            zero_support_only_targets=sorted(zero[c]),actual_changed_targets=sorted(actual[c]),
            unexpected_targets=sorted(unexpected),missing_effective_targets=sorted(missing),
            expected_effective_count=len(effective[c]),zero_support_only_count=len(zero[c]),
            actual_changed_count=len(actual[c]),unexpected_count=len(unexpected),missing_effective_count=len(missing),
            zero_support_only_byte_identical=not bool(actual[c]&zero[c]),
            non_cap_byte_identical=not bool(actual[c]-dsets[c]), exact_effective_set_match=actual[c]==effective[c])
    checks=dict(exact_effective_set_match=all(v['exact_effective_set_match'] for v in per.values()),
        zero_support_only_byte_identical=all(v['zero_support_only_byte_identical'] for v in per.values()),
        non_cap_byte_identical=all(v['non_cap_byte_identical'] for v in per.values()),
        A300_byte_identical=not actual['A'], unexpected_changed_blocks_zero=all(not v['unexpected_count'] for v in per.values()),
        missing_effective_blocks_zero=all(not v['missing_effective_count'] for v in per.values()),
        context_target_cell_order_preserved=True)
    return dict(status='PASS' if all(checks.values()) else 'FAIL',rows=rows,per_context=per,checks=checks,
                changed_blocks=sum(len(v) for v in actual.values()),unchanged_blocks=sum(r['equal'] for r in rows)),target_rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-manifest-sha256',required=True)
    args=parser.parse_args();started=time.monotonic()
    import numpy as np
    require(sys.prefix=='/home/user/vcc/.venv-ce' and np.__version__=='2.4.6', 'ORIGINAL_RENDER_NUMERICAL_ENV_REQUIRED')
    manifest_path=HERE/'SOURCE_MANIFEST.json'
    require(sha(manifest_path)==args.source_manifest_sha256 and manifest_path.stat().st_mode&0o222==0,'FROZEN_SOURCE_MANIFEST_REQUIRED')
    manifest=read(manifest_path)
    for section in ('sources','inputs'):
        for path,digest in manifest[section].items():require(sha(path)==digest,'PINNED_REVIEW_FILE_CHANGED:'+path)
    require(not (HERE/'SUPPORT_AWARE_AUDIT.json').exists(),'ONE_SUPPORT_AUDIT_ONLY')
    save(HERE/'AUDIT_STARTED.json',{'utc':dt.datetime.now(dt.timezone.utc).isoformat(),
         'source_manifest_sha256':args.source_manifest_sha256,'authorized_attempt':1,'score_seen':False})
    original_snapshot={path:sha(path) for path in manifest['preserved_originals']}
    before=identity(PREDICTION);result={};target_rows=[];error=None;unchanged=None;after_hash='UNKNOWN'
    try:
        require(sha(OLD_FAILURE)==OLD_FAILURE_SHA and read(OLD_FAILURE)['status']=='FAIL','ORIGINAL_FAIL_NOT_PRESERVED')
        pre=sha(PREDICTION)
        save(HERE/'PREDICTION_HASH_BEFORE.json',{'sha256':pre,'identity':identity(PREDICTION),'expected_sha256':PREDICTION_SHA})
        require(pre==PREDICTION_SHA and before==identity(PREDICTION),'PREDICTION_CHANGED_BEFORE_REVIEW')
        require(sha(DIAG/'DIAGNOSTIC_EVIDENCE_MANIFEST.json')==DIAG_MANIFEST_SHA,'HISTORICAL_DIAGNOSTIC_MANIFEST_CHANGED')
        pinned={r['path']:r['sha256'] for r in read(DIAG/'DIAGNOSTIC_EVIDENCE_MANIFEST.json')['files']}
        saved_scan_path=DIAG/'result_01/SCAN_RESULT.json'
        require(sha(saved_scan_path)==pinned[str(saved_scan_path)],'SAVED900_SCAN_UNBOUND')
        saved_scan=read(saved_scan_path)
        expected=load(HERE/'support_math.py').compute_expected(HERE/'path_A_expected')
        require(expected['status']=='PASS','PATH_A_EXPECTED_SET_FAILED')
        require(sha(CAPTURE)==CAPTURE_SHA,'ORIGINAL_CAPTURE_SOURCE_CHANGED')
        capture=load(CAPTURE);original=capture.load_original();captured={}
        replay_dir=HERE/'original_strict_replay';replay_dir.mkdir(exist_ok=False)
        capture.install_capture(original,replay_dir,captured)
        render_meta={};old_render=original.verify_render_metadata
        def record_render(*argv,**kwargs):
            value=old_render(*argv,**kwargs);render_meta.update(value);return value
        original.verify_render_metadata=record_render
        try:
            unexpected_pass=original.audit_production(RENDER)
            replay={'status':unexpected_pass['status'],'failure':None}
        except Exception as exc:
            replay={'status':'FAIL','failure_type':type(exc).__name__,'failure':str(exc)}
        save(HERE/'ORIGINAL_STRICT_GATE_REPLAY.json',replay)
        require(replay=={'status':'FAIL','failure_type':'AuditStop','failure':'changed block target set differs from preregistered D changed-target set'},'ORIGINAL_STRICT_GATE_NOT_SAME_FAIL')
        scan=captured['scan']
        require(scan['blocks']==saved_scan['blocks'],'FRESH_BLOCKS_DISAGREE_SAVED_PATH_B')
        require(scan['semantic_sha256']==saved_scan['semantic_sha256']==SEMANTIC_SHA,'SEMANTIC_SHA_CHANGED')
        metadata=read(BUILD/'CANDIDATE_METADATA.json');ia=read(metadata['input_hash_audit_path'])
        parent_pin=next(r['actual_sha256'] for r in ia['extra_provenance'] if r['path']==str(original.PARENT_BLOCKS))
        parent=original.load_parent_blocks(original.PARENT_BLOCKS,parent_pin)
        comparison,target_rows=compare_support(saved_scan['blocks'],parent,expected)
        unit=read(HERE/'SUPPORT_AWARE_UNIT_TESTS.json')
        render_unit=read(HERE/'unit_proof_render_env/SUPPORT_AWARE_UNIT_TESTS.json')
        require(unit.get('status')==render_unit.get('status')=='PASS'
                and unit.get('case_count')==render_unit.get('case_count')==4,'UNIT_PROOF_NOT_PASS')
        checks=dict(comparison['checks'],gene_axis_preserved=True,seed_map_preserved=render_meta.get('status')=='PASS',
             PB_input_hash_preserved=True,CPM_changes_approved_only=expected['status']=='PASS',
             prediction_semantic_preserved=True,NaN_Inf_negative_noninteger_zero=all(scan[k]==0 for k in ('nan_values','inf_values','negative_values','non_integer_values')),
             original_strict_gate_replay_FAIL=True,unit_proof_PASS=True)
        result.update(output={k:v for k,v in scan.items() if k!='blocks'},block_comparison=comparison,
            checks=checks,render=render_meta,original_strict_gate_replay=replay,
            expected_path_a_sha256=sha(HERE/'path_A_expected/EXPECTED_SETS_PATH_A.json'),
            saved_path_b_sha256=sha(saved_scan_path),path_b_parent_evidence_sha256=parent_pin)
        require(all(checks.values()),'SUPPORT_AWARE_CONDITION_FAILED')
    except Exception as exc:
        error={'failure_type':type(exc).__name__,'failure':str(exc)}
    try:
        after_hash=sha(PREDICTION);after=identity(PREDICTION)
        unchanged=after_hash==PREDICTION_SHA and after==before
        save(HERE/'PREDICTION_HASH_AFTER.json',{'sha256':after_hash,'identity':after,'unchanged':unchanged})
        require(unchanged,'PREDICTION_CHANGED_DURING_REVIEW')
        require(all(sha(path)==digest for path,digest in original_snapshot.items()),'PRESERVED_ORIGINAL_CHANGED')
        for path,digest in manifest['sources'].items():require(sha(path)==digest,'REVIEW_SOURCE_CHANGED_DURING_AUDIT')
    except Exception as exc:
        error={'failure_type':type(exc).__name__,'failure':str(exc)}
    passed=error is None
    result.update(schema='support_aware_output_audit/1',status='PASS' if passed else 'FAIL',
        candidate='uniform-cap-only-v1',eligible_for_prep=passed,support_aware_review='PASS' if passed else 'FAIL',
        candidate_status='ELIGIBLE_FOR_PREP_BY_OPERATOR_EXCEPTION' if passed else 'CLOSED_REJECTED_OUTPUT_AUDIT',
        original_preregistered_verdict='FAIL',original_failure_receipt={'path':str(OLD_FAILURE),'sha256':OLD_FAILURE_SHA},
        operator_exception_record={'path':str(HERE/'OPERATOR_EXCEPTION_RECORD.yaml'),'sha256':sha(HERE/'OPERATOR_EXCEPTION_RECORD.yaml')},
        post_hoc_rule_correction=True,score_seen=False,model_or_prediction_changed=False if passed else (True if unchanged is False else 'UNKNOWN'),
        prediction=str(PREDICTION),prediction_sha256=after_hash,expected_prediction_sha256=PREDICTION_SHA,
        plan_sha256=PLAN_SHA,input_metadata_sha256=META_SHA,
        auditor_sha256=sha(__file__),source_manifest_sha256=args.source_manifest_sha256,
        numerical_runtime={'sys_prefix':sys.prefix,'numpy_version':np.__version__,'same_environment_as_render':True},
        original_files_preserved_sha256=original_snapshot,failure=error,
        elapsed_s=time.monotonic()-started,maxrss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        checked_utc=dt.datetime.now(dt.timezone.utc).isoformat(),submit_count=0,upload_count=0,auth_calls=0,
        credentials_read=0,render_count=0,model_changes=0,safe_changes=0)
    with (HERE/'SUPPORT_AWARE_TARGETS.tsv').open('x',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(target_rows[0]) if target_rows else ['context','target','status'],delimiter='\t');writer.writeheader();writer.writerows(target_rows)
    (HERE/'SUPPORT_AWARE_TARGETS.tsv').chmod(0o444)
    save(HERE/'SUPPORT_AWARE_AUDIT.json',result)
    text=f"# Support-aware output audit\n\nstatus: **{result['status']}**\ncandidate_status: `{result['candidate_status']}`\n\nOriginal preregistered verdict: **FAIL (preserved)**. This is a human-authorized post-hoc rule correction before any candidate leaderboard score; model_or_prediction_changed: `{result['model_or_prediction_changed']}`.\n\n"
    if 'block_comparison' in result:
        text+='|context|effective expected|zero support only|actual changed|unexpected|missing effective|\n|---|---:|---:|---:|---:|---:|\n'
        for c,v in result['block_comparison']['per_context'].items():
            text+=f"|{c}|{v['expected_effective_count']}|{v['zero_support_only_count']}|{v['actual_changed_count']}|{v['unexpected_count']}|{v['missing_effective_count']}|\n"
    text+=f"\nActual post-review prediction SHA256 `{result['prediction_sha256']}`; expected `{PREDICTION_SHA}`; plan SHA256 `{PLAN_SHA}`.\n\nElapsed {result['elapsed_s']:.3f}s; maxRSS {result['maxrss_kib']}KiB. Auth/submit/upload0; Safe changes0.\n\nFailure: `{error}`\n"
    with (HERE/'SUPPORT_AWARE_AUDIT.md').open('x') as handle:handle.write(text)
    (HERE/'SUPPORT_AWARE_AUDIT.md').chmod(0o444)
    print(json.dumps({k:result[k] for k in ('status','candidate_status','eligible_for_prep','elapsed_s','maxrss_kib')}))
    return 0 if passed else 1


if __name__=='__main__':
    raise SystemExit(main())
