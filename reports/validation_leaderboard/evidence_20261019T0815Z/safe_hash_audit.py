from pathlib import Path
import datetime,hashlib,json,os,resource,subprocess,time
BASE=Path('/home/user/vcc')
SAFE=Path('/home/user/vcc_mock_rehearsal')
OUT=BASE/'reports/validation_leaderboard/evidence_20261019T0815Z'
START=time.monotonic()
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()
def git_state():
    env=dict(os.environ,GIT_OPTIONAL_LOCKS='0')
    return {'head':subprocess.check_output(['git','-C',str(SAFE),'rev-parse','HEAD'],env=env,text=True).strip(),'tracked_diff':subprocess.check_output(['git','-C',str(SAFE),'diff','--no-ext-diff','--name-only','HEAD'],env=env,text=True).splitlines()}
previous=json.loads((BASE/'reports/multi_agent_scoreup/round_02_020_sprint/codex_handoff_20261019T051654Z/FINAL_VERIFICATION.json').read_text())
expected=previous['frozen_sha256_after']
small_before={path:sha(Path(path)) for path in expected}
git_before=git_state()
frozen_result=SAFE/'reports/multi_agent/round1/evidence_pack/production-valcheck-v1/result/production_valcheck_v1_result.json'
reference=json.loads(frozen_result.read_text())
artifact=SAFE/'data/interim/production_runs/validation_leaderboard/production_valcheck_v1/production_valcheck_v1.vcc'
record={'started_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'scope':'Fresh streaming SHA256 of Safe validation .vcc; frozen metadata and tracked source/config consistency; no giant matrix load','artifact':str(artifact),'expected_sha256':reference['vcc_sha256'],'expected_from':str(frozen_result),'reference_sha256':sha(frozen_result),'git_before':git_before,'frozen_sha256_expected':expected,'frozen_sha256_before':small_before,'block_bytes':8*1024*1024}
if artifact.is_file():
    b=artifact.stat()
    actual=sha(artifact)
    a=artifact.stat()
    record.update(bytes=b.st_size,actual_sha256=actual,unchanged_stat_during_read=(b.st_size,b.st_mtime_ns,b.st_ino)==(a.st_size,a.st_mtime_ns,a.st_ino),artifact_hash_matches=actual==reference['vcc_sha256'])
else:record.update(artifact_hash_matches=False,failure='MISSING_ARTIFACT')
small_after={path:sha(Path(path)) for path in expected}
git_after=git_state()
record.update(frozen_sha256_after=small_after,frozen_hashes_match=small_before==expected==small_after,git_after=git_after,git_expected_unchanged=git_before==git_after=={'head':'2745444872fc8f68910bd55a35364b4f925f84bf','tracked_diff':[]},ended_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),elapsed_s=time.monotonic()-START,maxrss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,production_code_changes=0,safe_changes_performed=0,submit_count=0,upload_count=0,model_jobs_started=0,limitation='Other large prediction/D/PB artifacts not freshly rehashed; this is not an exhaustive audit of other actors')
record['status']='PASS' if record.get('artifact_hash_matches') and record.get('unchanged_stat_during_read') and record['frozen_hashes_match'] and record['git_expected_unchanged'] else 'FAIL'
with (OUT/'SAFE_HASH_AUDIT.json').open('x') as f:json.dump(record,f,indent=2,ensure_ascii=False);f.write('\n')
print(json.dumps({k:record.get(k) for k in ['status','artifact','bytes','actual_sha256','artifact_hash_matches','frozen_hashes_match','git_expected_unchanged','elapsed_s','maxrss_kib','failure']},ensure_ascii=False))
raise SystemExit(0 if record['status']=='PASS' else 1)
