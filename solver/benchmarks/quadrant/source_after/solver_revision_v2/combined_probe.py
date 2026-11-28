"""Fresh matched spatial comparison with one verifier for every backend."""
from pathlib import Path
from collections import Counter
import argparse,hashlib,json,sys,time,traceback
from study_harness.worker import atomic,graph_for,spectrum_payload
from study_harness.runner import verify_files,supervise,execute_job
from .combined import solve_spatial,METHODS

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs/solver_milestone_13'
NAMES=['path_4_ratio_2p0','path_4_ratio_2p20','path_4_ratio_2p40','cycle_4_ratio_2p0','cycle_4_ratio_2p20','cycle_4_ratio_2p40']
OLD_METHOD=dict(phase_adaptive='phase_count',rcond_10='rcond_10',rcond_100='rcond_100')

def read(p):return json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def seal():
 prior=read(ROOT/'outputs/solver_milestone_12/representation_seal.json');verify_files(ROOT,prior['files'])
 sources=[ROOT/name for name in prior['files']]+list((ROOT/'solver_revision_v2').glob('*.py'))
 sources += [ROOT/'tests/test_combined_revision.py',OUT/'Combined Comparison Amendment.md',ROOT/'outputs/solver_milestone_12/representation_seal.json']
 sources += [ROOT/'outputs/solver_milestone_10/four_edge'/f'{name}__{band}/{method}/solver/result.json' for name in NAMES for band in ['low','high'] for method in OLD_METHOD.values()]
 record=dict(version='combined-spatial-C',files={str(p.relative_to(ROOT)):digest(p) for p in sources},methods=list(METHODS),
  common_verifier='retained representation B, full public transfer',case_ids=NAMES)
 path=OUT/'combined_seal.json'
 if path.exists() and read(path)!=record:raise ValueError('Existing combined seal differs; create an explicit amendment')
 atomic(path,record);snapshot=OUT/'combined_source_snapshot'
 for name in record['files']:
  p=snapshot/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes((ROOT/name).read_bytes())
 p=snapshot/'outputs/solver_milestone_13/combined_seal.json';p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(path.read_bytes())


def worker(req,event):
 row=dict(status='unexpected_exception',kind='spatial',method=req['method'],task=req['task'],common_verifier='retained_B');start=time.perf_counter()
 try:
  atomic(event,dict(stage='graph_setup'));t=time.perf_counter();graph=graph_for(req['case']);setup=time.perf_counter()-t
  result=solve_spatial(graph,req['task']['cutoff'],req['method'],req['settings'],progress=lambda d:atomic(event,d))
  row.update(status=result.status,stage=result.stage,reason=result.reason,discovery_diagnostics=result.discovery_diagnostics,seconds=dict(result.seconds,graph_setup=setup))
  if result.spectrum is not None:row['spectrum']=spectrum_payload(result.spectrum)
  if result.spatial is not None:row['spatial']=result.spatial
 except Exception as exc:row.update(status='unexpected_exception',reason=str(exc),traceback=traceback.format_exc())
 row.setdefault('seconds',{})['fresh_solver_total']=time.perf_counter()-start
 return row


def run(output):
 output=Path(output).resolve();output.mkdir(parents=True,exist_ok=True);seal_path=OUT/'combined_seal.json';record=read(seal_path)
 verify_files(ROOT,record['files']);study=read(ROOT/'outputs/solver_milestone_7/study_manifest.json');settings=study['settings']
 tasks=[t for t in study['spatial_tasks'] if t['case'] in NAMES and t['realization']=='base'];rows=[]
 assert len(tasks)==12
 for task in tasks:
  case=next(c for c in study['cases'] if c['id']==task['case'])
  for method in METHODS:
   folder=output/task['id']/method;folder.mkdir(parents=True,exist_ok=True)
   if (folder/'request.json').exists():raise ValueError('Existing attempt preserved; use a new directory')
   req=dict(task=task,case=case,method=method,settings=settings,seal_sha256=digest(seal_path));atomic(folder/'request.json',req)
   row=supervise([sys.executable,'-m','solver_revision_v2.combined_probe','worker','--request',str(folder/'request.json'),'--result',str(folder/'raw_result.json'),'--event',str(folder/'stage.json')],
     ROOT,folder/'raw_result.json',folder/'stage.json',folder/'worker.log',settings['wall_seconds_per_method_attempt'])
   verify_files(ROOT,record['files']);row['seal_sha256']=digest(seal_path);atomic(folder/'result.json',row)
   old=ROOT/'outputs/solver_milestone_10/four_edge'/task['id']/OLD_METHOD[method]/'solver/result.json'
   entry=dict(task=task['id'],method=method,status=row['status'],solver_result=str(folder/'result.json'),
     version_1_method=OLD_METHOD[method],version_1_status=read(old)['status'],version_1_result_sha256=digest(old))
   if 'spatial' in row:
    refreq=dict(case=case,task=task,method=method,kind='reference',settings=settings,
     solver_result=str(folder/'result.json'),solver_result_sha256=digest(folder/'result.json'))
    ref=execute_job(refreq,folder/'reference',seal_path);entry.update(reference_status=ref['status'],reference_result=str(folder/'reference/result.json'))
   rows.append(entry);summary=dict(status='running',planned_attempts=36,completed=rows,seal_sha256=digest(seal_path),full_registered_study_complete=False);atomic(output/'summary.json',summary)
   print(task['id'],method,row['status'],entry.get('reference_status','no reference'),flush=True)
   if row['status']=='unexpected_exception' or entry.get('reference_status') in ['reference_disagreement','unexpected_exception']:
    summary['status']='paused_for_investigation';atomic(output/'summary.json',summary);return 2
 summary['status']='selected_comparison_finished'
 summary['outcomes']={m:dict(Counter(r['status'] for r in rows if r['method']==m)) for m in METHODS}
 summary['version_1_outcomes']={m:dict(Counter(r['version_1_status'] for r in rows if r['method']==m)) for m in METHODS}
 atomic(output/'summary.json',summary);return 0


def main():
 p=argparse.ArgumentParser();p.add_argument('command',choices=['seal','run','worker']);p.add_argument('--out');p.add_argument('--request');p.add_argument('--result');p.add_argument('--event');a=p.parse_args()
 if a.command=='seal':seal();print('Combined matched comparison sealed');return 0
 if a.command=='worker':
  row=worker(read(a.request),a.event);atomic(a.result,row);return 1 if row['status']=='unexpected_exception' else 0
 return run(a.out)

if __name__=='__main__':sys.exit(main())
