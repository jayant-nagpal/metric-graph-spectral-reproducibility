"""Fixed diagnostic cohort; unchanged D inside scoped observation."""
from pathlib import Path
from collections import Counter
import argparse,hashlib,json,sys
from study_harness.worker import atomic
from study_harness.runner import verify_files,supervise,execute_job
from .observation import Observation
from .policy_probe import worker as original_worker
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs/solver_milestone_17'
POINTS=[('path_16_ratio_2p40__low','phase_adaptive'),('path_16_ratio_2p40__low','rcond_10'),('cycle_16_ratio_2p20__high','phase_adaptive'),('path_16_ratio_2p40__high','rcond_10')]
def read(p):return json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def seal():
 previous=ROOT/'outputs/solver_milestone_16/stress_seal.json';prior=read(previous);verify_files(ROOT,prior['files'])
 sources=[ROOT/n for n in prior['files']]+[previous,ROOT/'solver_revision_v2/observation.py',ROOT/'solver_revision_v2/diagnostic_probe.py',ROOT/'tests/test_observation.py',OUT/'Diagnostic Plan.md',OUT/'Source Ledger.md']
 record=dict(version='D-observation-only',files={str(p.relative_to(ROOT)):digest(p) for p in sources},points=POINTS,numerical_solver_changed=False)
 path=OUT/'diagnostic_seal.json'
 if path.exists() and read(path)!=record:raise ValueError('Existing diagnostic seal differs')
 atomic(path,record)
 for name in record['files']:
  target=OUT/'source_snapshot'/name;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes((ROOT/name).read_bytes())
 target=OUT/'source_snapshot/outputs/solver_milestone_17/diagnostic_seal.json';target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(path.read_bytes())
def run(output):
 output=Path(output).resolve();output.mkdir(parents=True,exist_ok=True);seal_path=OUT/'diagnostic_seal.json';record=read(seal_path);verify_files(ROOT,record['files'])
 study=read(ROOT/'outputs/solver_milestone_7/study_manifest.json');rows=[]
 for task_id,method in POINTS:
  task=next(t for t in study['spatial_tasks'] if t['id']==task_id);case=next(c for c in study['cases'] if c['id']==task['case']);folder=output/task_id/method;folder.mkdir(parents=True,exist_ok=True)
  if (folder/'request.json').exists():raise ValueError('Existing diagnostic preserved')
  req=dict(task=task,case=case,method=method,settings=study['settings']);atomic(folder/'request.json',req)
  row=supervise([sys.executable,'-m','solver_revision_v2.diagnostic_probe','worker','--request',str(folder/'request.json'),'--result',str(folder/'raw_result.json'),'--event',str(folder/'stage.json'),'--diagnostics',str(folder/'diagnostics.json')],ROOT,folder/'raw_result.json',folder/'stage.json',folder/'worker.log',120)
  verify_files(ROOT,record['files']);row['seal_sha256']=digest(seal_path);atomic(folder/'result.json',row)
  entry=dict(task=task_id,method=method,status=row['status'],solver_result=str(folder/'result.json'),diagnostics=str(folder/'diagnostics.json'))
  if 'spatial' in row:
   ref=execute_job(dict(case=case,task=task,method=method,kind='reference',settings=study['settings'],solver_result=str(folder/'result.json'),solver_result_sha256=digest(folder/'result.json')),folder/'reference',seal_path)
   entry.update(reference_status=ref['status'],reference_result=str(folder/'reference/result.json'))
  rows.append(entry);summary=dict(status='running',planned_attempts=4,completed=rows);atomic(output/'summary.json',summary);print(task_id,method,row['status'],entry.get('reference_status'),flush=True)
  if row['status']=='unexpected_exception' or entry.get('reference_status') in ['reference_disagreement','unexpected_exception']:
   summary['status']='paused_for_investigation';atomic(output/'summary.json',summary);return 2
 summary['status']='diagnostic_cohort_finished';summary['outcomes']=dict(Counter(e['status'] for e in rows));atomic(output/'summary.json',summary);return 0
def main():
 p=argparse.ArgumentParser();p.add_argument('command',choices=['seal','run','worker']);p.add_argument('--out');p.add_argument('--request');p.add_argument('--result');p.add_argument('--event');p.add_argument('--diagnostics');a=p.parse_args()
 if a.command=='seal':seal();return 0
 if a.command=='worker':
  with Observation(a.diagnostics):row=original_worker(read(a.request),a.event)
  atomic(a.result,row);return 1 if row['status']=='unexpected_exception' else 0
 return run(a.out)
if __name__=='__main__':sys.exit(main())
