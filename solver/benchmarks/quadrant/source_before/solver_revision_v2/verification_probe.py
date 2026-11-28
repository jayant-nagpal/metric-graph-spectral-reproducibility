"""One separately sealed unchanged-E verification diagnostic."""
from pathlib import Path
import argparse,hashlib,json,sys
from study_harness.worker import atomic
from study_harness.runner import verify_files,supervise,execute_job
from .subdivision_probe import worker
from .verification_observation import VerificationObservation
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs/solver_milestone_20'
TASK='cycle_64_ratio_2p20__high'
def read(p):return json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def seal():
 prior_path=ROOT/'outputs/solver_milestone_19/checkpoint_seal.json';prior=read(prior_path);verify_files(ROOT,prior['files'])
 sources=[ROOT/n for n in prior['files']]+[prior_path,ROOT/'solver_revision_v2/verification_observation.py',ROOT/'solver_revision_v2/verification_probe.py',ROOT/'tests/test_verification_observation.py',OUT/'Diagnostic Plan.md']
 record=dict(version='E-verification-observation',files={str(p.relative_to(ROOT)):digest(p) for p in sources},task=TASK,numerical_source_changed=False)
 path=OUT/'diagnostic_seal.json'
 if path.exists() and read(path)!=record:raise ValueError('Prior diagnostic seal differs')
 atomic(path,record)
 for name in record['files']:
  p=OUT/'source_snapshot'/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes((ROOT/name).read_bytes())
 p=OUT/'source_snapshot/outputs/solver_milestone_20/diagnostic_seal.json';p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(path.read_bytes())
def run(out):
 folder=Path(out).resolve();folder.mkdir(parents=True,exist_ok=True)
 if (folder/'request.json').exists():raise ValueError('Prior diagnostic preserved')
 seal_path=OUT/'diagnostic_seal.json';record=read(seal_path);verify_files(ROOT,record['files'])
 study=read(ROOT/'outputs/solver_milestone_7/study_manifest.json');task=next(t for t in study['spatial_tasks'] if t['id']==TASK);case=next(c for c in study['cases'] if c['id']==task['case'])
 req=dict(task=task,case=case,method='phase_adaptive',settings=study['settings']);atomic(folder/'request.json',req)
 row=supervise([sys.executable,'-m','solver_revision_v2.verification_probe','worker','--request',str(folder/'request.json'),'--result',str(folder/'raw_result.json'),'--event',str(folder/'stage.json'),'--diagnostics',str(folder/'diagnostics.json')],ROOT,folder/'raw_result.json',folder/'stage.json',folder/'worker.log',120)
 verify_files(ROOT,record['files']);row['seal_sha256']=digest(seal_path);atomic(folder/'result.json',row)
 if 'spatial' in row:
  ref=execute_job(dict(case=case,task=task,method='phase_adaptive',kind='reference',settings=study['settings'],solver_result=str(folder/'result.json'),solver_result_sha256=digest(folder/'result.json')),folder/'reference',seal_path)
  atomic(folder/'reference_status.json',dict(status=ref['status']))
 print(row['status'],row.get('stage'),flush=True)
 return 2 if row['status']=='unexpected_exception' else 0
def main():
 p=argparse.ArgumentParser();p.add_argument('command',choices=['seal','run','worker']);p.add_argument('--out');p.add_argument('--request');p.add_argument('--result');p.add_argument('--event');p.add_argument('--diagnostics');a=p.parse_args()
 if a.command=='seal':seal();return 0
 if a.command=='worker':
  with VerificationObservation(a.diagnostics):row=worker(read(a.request),a.event)
  atomic(a.result,row);return 1 if row['status']=='unexpected_exception' else 0
 return run(a.out)
if __name__=='__main__':sys.exit(main())
