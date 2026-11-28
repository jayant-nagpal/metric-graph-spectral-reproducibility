"""Predeclared phase-only repair cohort; preserve historical D and every outcome."""
from pathlib import Path
from collections import Counter
import argparse,hashlib,json,sys,time,traceback
from study_harness.worker import atomic,graph_for,spectrum_payload
from study_harness.runner import verify_files,supervise,execute_job
from .subdivision import solve_spatial
from .stress_batch import worker_request
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs/solver_milestone_18'
NAMES=[f'{kind}_{n}_ratio_2p{ratio}' for kind in ['path','cycle'] for n in [4,16] for ratio in [0,20,40]]
def read(p):return json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def selected(study):
 return [t for t in study['spatial_tasks'] if t['case'] in NAMES and (t['realization']=='base' or '_16_ratio_2p40' in t['case'])]
def historical(task,replay=False):
 if '_16_' in task['case'] and 'ratio_2p0' not in task['case']:
  return ROOT/'outputs/solver_milestone_16'/('stress_replay' if replay else 'stress')/task['id']/'phase_adaptive/result.json'
 return ROOT/'outputs/solver_milestone_15'/('comparison_replay' if replay else 'comparison')/task['id']/'phase_adaptive/result.json'
def seal():
 prior_path=ROOT/'outputs/solver_milestone_17/diagnostic_seal.json';prior=read(prior_path);verify_files(ROOT,prior['files'])
 study=read(ROOT/'outputs/solver_milestone_7/study_manifest.json');tasks=selected(study);assert len(tasks)==26
 sources=[ROOT/n for n in prior['files']]+[prior_path,ROOT/'solver_revision_v2/subdivision.py',ROOT/'solver_revision_v2/subdivision_probe.py',ROOT/'tests/test_subdivision.py',OUT/'Subdivision Amendment.md',OUT/'audit.py']
 # Original D comparison records are preserved with the frozen study.
 sources += [historical(t) for t in tasks]
 record=dict(version='E-exact-subdivision-phase',files={str(p.relative_to(ROOT)):digest(p) for p in sources},tasks=[t['id'] for t in tasks],planned_attempts=26,deadline_seconds=120)
 path=OUT/'repair_seal.json'
 if path.exists() and read(path)!=record:raise ValueError('Existing repair seal differs')
 atomic(path,record)
 for name in record['files']:
  p=OUT/'source_snapshot'/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes((ROOT/name).read_bytes())
 p=OUT/'source_snapshot/outputs/solver_milestone_18/repair_seal.json';p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(path.read_bytes())
def worker(req,event):
 start=time.perf_counter();row=dict(status='unexpected_exception',kind='spatial',method='phase_adaptive',task=req['task'],common_verifier='original_edge_E')
 try:
  atomic(event,dict(stage='graph_setup'));t=time.perf_counter();g=graph_for(worker_request(req)['case']);setup=time.perf_counter()-t
  r=solve_spatial(g,req['task']['cutoff'],settings=req['settings'],progress=lambda d:atomic(event,d))
  row.update(status=r.status,stage=r.stage,reason=r.reason,discovery_diagnostics=r.discovery_diagnostics,seconds=dict(r.seconds,graph_setup=setup),selected_verifier=r.selected_verifier,verification_attempts=r.verification_attempts)
  if r.spectrum is not None:row['spectrum']=spectrum_payload(r.spectrum)
  if r.spatial is not None:row['spatial']=r.spatial
 except Exception as exc:row.update(status='unexpected_exception',reason=str(exc),traceback=traceback.format_exc())
 row.setdefault('seconds',{})['fresh_solver_total']=time.perf_counter()-start
 return row
def run(output):
 output=Path(output).resolve();output.mkdir(parents=True,exist_ok=True);seal_path=OUT/'repair_seal.json';record=read(seal_path);verify_files(ROOT,record['files'])
 study=read(ROOT/'outputs/solver_milestone_7/study_manifest.json');rows=[]
 for task in selected(study):
  case=next(c for c in study['cases'] if c['id']==task['case']);folder=output/task['id']/'phase_adaptive';folder.mkdir(parents=True,exist_ok=True)
  if (folder/'request.json').exists():raise ValueError('Existing attempt preserved')
  req=dict(task=task,case=case,method='phase_adaptive',settings=study['settings']);atomic(folder/'request.json',req)
  row=supervise([sys.executable,'-m','solver_revision_v2.subdivision_probe','worker','--request',str(folder/'request.json'),'--result',str(folder/'raw_result.json'),'--event',str(folder/'stage.json')],ROOT,folder/'raw_result.json',folder/'stage.json',folder/'worker.log',120)
  verify_files(ROOT,record['files']);row['seal_sha256']=digest(seal_path);atomic(folder/'result.json',row)
  old=historical(task);entry=dict(task=task['id'],method='phase_adaptive',status=row['status'],solver_result=str(folder/'result.json'),previous_status=read(old)['status'],previous_result=str(old),previous_result_sha256=digest(old))
  if 'spatial' in row:
   refreq=dict(case=case,task=task,method='phase_adaptive',kind='reference',settings=study['settings'],solver_result=str(folder/'result.json'),solver_result_sha256=digest(folder/'result.json'))
   if task['realization']!='base':
    base=output/(task['case']+'__'+task['band'])/'phase_adaptive/result.json'
    if base.exists():refreq.update(base_result=str(base),base_result_sha256=digest(base))
   ref=execute_job(refreq,folder/'reference',seal_path);entry.update(reference_status=ref['status'],reference_result=str(folder/'reference/result.json'))
  rows.append(entry);summary=dict(status='running',planned_attempts=26,completed=rows,seal_sha256=digest(seal_path));atomic(output/'summary.json',summary)
  print(task['id'],row['status'],entry.get('reference_status'),flush=True)
  if row['status']=='unexpected_exception' or entry.get('reference_status') in ['reference_disagreement','unexpected_exception']:
   summary['status']='paused_for_investigation';atomic(output/'summary.json',summary);return 2
 summary['status']='selected_repair_cohort_finished';summary['outcomes']=dict(Counter(e['status'] for e in rows));summary['historical_D_outcomes']=dict(Counter(e['previous_status'] for e in rows));atomic(output/'summary.json',summary);return 0
def main():
 p=argparse.ArgumentParser();p.add_argument('command',choices=['seal','run','worker']);p.add_argument('--out');p.add_argument('--request');p.add_argument('--result');p.add_argument('--event');a=p.parse_args()
 if a.command=='seal':seal();return 0
 if a.command=='worker':
  row=worker(read(a.request),a.event);atomic(a.result,row);return 1 if row['status']=='unexpected_exception' else 0
 return run(a.out)
if __name__=='__main__':sys.exit(main())
