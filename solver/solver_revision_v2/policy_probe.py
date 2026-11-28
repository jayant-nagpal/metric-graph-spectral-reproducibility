"""Fresh matched spatial comparison with common adaptive verification D."""
from pathlib import Path
from collections import Counter
import argparse,hashlib,json,sys,time,traceback
from study_harness.worker import atomic,graph_for,spectrum_payload
from study_harness.runner import verify_files,supervise,execute_job
from .adaptive_verification import solve_spatial,METHODS

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs/solver_milestone_15'
NAMES=[f'{kind}_4_ratio_2p{ratio}' for kind in ['path','cycle'] for ratio in [0,20,40]]+['path_16_ratio_2p0','cycle_16_ratio_2p0']

def read(p):return json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def previous(task,method):
 milestone,folder=(14,'balanced') if '_16_' in task['case'] else (13,'combined')
 return ROOT/f'outputs/solver_milestone_{milestone}'/folder/task['id']/method/'result.json'


def seal():
 prior_path=ROOT/'outputs/solver_milestone_14/checkpoint_seal.json';prior=read(prior_path);verify_files(ROOT,prior['files'])
 study=read(ROOT/'outputs/solver_milestone_7/study_manifest.json');tasks=[t for t in study['spatial_tasks'] if t['case'] in NAMES and t['realization']=='base'];assert len(tasks)==16
 sources=[ROOT/n for n in prior['files']]+[prior_path,ROOT/'solver_revision_v2/adaptive_verification.py',ROOT/'solver_revision_v2/policy_probe.py',ROOT/'tests/test_adaptive_verification.py',OUT/'Adaptive Verification Amendment.md']
 sources += [previous(t,m) for t in tasks for m in METHODS]
 record=dict(version='adaptive-verification-D',files={str(p.relative_to(ROOT)):digest(p) for p in sources},methods=list(METHODS),planned_attempts=48,case_ids=NAMES)
 path=OUT/'policy_seal.json'
 if path.exists() and read(path)!=record:raise ValueError('Existing seal differs; declare an amendment')
 atomic(path,record);snapshot=OUT/'source_snapshot'
 for name in record['files']:
  p=snapshot/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes((ROOT/name).read_bytes())
 p=snapshot/'outputs/solver_milestone_15/policy_seal.json';p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(path.read_bytes())


def worker(req,event):
 row=dict(status='unexpected_exception',kind='spatial',method=req['method'],task=req['task'],common_verifier='adaptive_D');start=time.perf_counter()
 try:
  atomic(event,dict(stage='graph_setup'));t=time.perf_counter();graph=graph_for(req['case']);setup=time.perf_counter()-t
  result=solve_spatial(graph,req['task']['cutoff'],req['method'],req['settings'],progress=lambda d:atomic(event,d))
  row.update(status=result.status,stage=result.stage,reason=result.reason,discovery_diagnostics=result.discovery_diagnostics,seconds=dict(result.seconds,graph_setup=setup),selected_verifier=result.selected_verifier,verification_attempts=result.verification_attempts)
  if result.spectrum is not None:row['spectrum']=spectrum_payload(result.spectrum)
  if result.spatial is not None:row['spatial']=result.spatial
 except Exception as exc:row.update(status='unexpected_exception',reason=str(exc),traceback=traceback.format_exc())
 row.setdefault('seconds',{})['fresh_solver_total']=time.perf_counter()-start
 return row


def run(output):
 output=Path(output).resolve();output.mkdir(parents=True,exist_ok=True);seal_path=OUT/'policy_seal.json';record=read(seal_path)
 verify_files(ROOT,record['files']);study=read(ROOT/'outputs/solver_milestone_7/study_manifest.json');settings=study['settings']
 tasks=[t for t in study['spatial_tasks'] if t['case'] in NAMES and t['realization']=='base'];rows=[]
 assert len(tasks)==16
 for task in tasks:
  case=next(c for c in study['cases'] if c['id']==task['case'])
  for method in METHODS:
   folder=output/task['id']/method;folder.mkdir(parents=True,exist_ok=True)
   if (folder/'request.json').exists():raise ValueError('Existing attempt preserved; use a new directory')
   req=dict(task=task,case=case,method=method,settings=settings,seal_sha256=digest(seal_path));atomic(folder/'request.json',req)
   row=supervise([sys.executable,'-m','solver_revision_v2.policy_probe','worker','--request',str(folder/'request.json'),'--result',str(folder/'raw_result.json'),'--event',str(folder/'stage.json')],
     ROOT,folder/'raw_result.json',folder/'stage.json',folder/'worker.log',settings['wall_seconds_per_method_attempt'])
   verify_files(ROOT,record['files']);row['seal_sha256']=digest(seal_path);atomic(folder/'result.json',row)
   old=previous(task,method)
   entry=dict(task=task['id'],method=method,status=row['status'],solver_result=str(folder/'result.json'),
     previous_status=read(old)['status'],previous_result=str(old),previous_result_sha256=digest(old))
   if 'spatial' in row:
    refreq=dict(case=case,task=task,method=method,kind='reference',settings=settings,
     solver_result=str(folder/'result.json'),solver_result_sha256=digest(folder/'result.json'))
    ref=execute_job(refreq,folder/'reference',seal_path);entry.update(reference_status=ref['status'],reference_result=str(folder/'reference/result.json'))
   rows.append(entry);summary=dict(status='running',planned_attempts=48,completed=rows,seal_sha256=digest(seal_path),full_registered_study_complete=False);atomic(output/'summary.json',summary)
   print(task['id'],method,row['status'],entry.get('reference_status','no reference'),flush=True)
   if row['status']=='unexpected_exception' or entry.get('reference_status') in ['reference_disagreement','unexpected_exception']:
    summary['status']='paused_for_investigation';atomic(output/'summary.json',summary);return 2
 summary['status']='selected_comparison_finished'
 summary['outcomes']={m:dict(Counter(r['status'] for r in rows if r['method']==m)) for m in METHODS}
 summary['previous_outcomes']={m:dict(Counter(r['previous_status'] for r in rows if r['method']==m)) for m in METHODS}
 atomic(output/'summary.json',summary);return 0


def main():
 p=argparse.ArgumentParser();p.add_argument('command',choices=['seal','run','worker']);p.add_argument('--out');p.add_argument('--request');p.add_argument('--result');p.add_argument('--event');a=p.parse_args()
 if a.command=='seal':seal();print('Adaptive verification comparison sealed');return 0
 if a.command=='worker':
  row=worker(read(a.request),a.event);atomic(a.result,row);return 1 if row['status']=='unexpected_exception' else 0
 return run(a.out)

if __name__=='__main__':sys.exit(main())
