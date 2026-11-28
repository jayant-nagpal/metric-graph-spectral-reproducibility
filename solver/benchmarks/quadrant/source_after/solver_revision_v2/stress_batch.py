"""Registered sixteen-edge stress/orientation execution with unchanged D."""
from pathlib import Path
from collections import Counter
import argparse,hashlib,json,sys
from study_harness.worker import atomic
from study_harness.runner import supervise,execute_job,verify_files
from .adaptive_verification import METHODS
from .policy_probe import worker as combined_worker

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs/solver_milestone_16'
ALL_NAMES=[f'{kind}_16_ratio_2p{ratio}' for kind in ['path','cycle'] for ratio in [0,20,40]]
BALANCED=['path_16_ratio_2p0','cycle_16_ratio_2p0']

def read(p):return json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def select(study,checkpoint):
 if checkpoint not in ['balanced','stress','all']:raise ValueError('Unknown checkpoint')
 names=BALANCED if checkpoint=='balanced' else [n for n in ALL_NAMES if n not in BALANCED] if checkpoint=='stress' else ALL_NAMES
 return [t for t in study['spatial_tasks'] if t['case'] in names]


def worker_request(req):
 if req['task']['realization']=='base':return req
 return dict(req,case=dict(req['case'],edges=req['case']['orientation_variant']))


def prepare():
 old=read(ROOT/'outputs/solver_milestone_15/policy_seal.json');verify_files(ROOT,old['files'])
 study=read(ROOT/'outputs/solver_milestone_7/study_manifest.json')
 assert [len(select(study,k)) for k in ['balanced','stress','all']]==[4,10,14]
 for t in select(study,'all'):
  c=next(c for c in study['cases'] if c['id']==t['case']);assert len(c['edges'])==16
  adjusted=worker_request(dict(task=t,case=c))
  if t['realization']!='base':
   base={e['id']:e for e in c['edges']}
   for e in adjusted['case']['edges']:
    a=base[e['id']];assert (e['start'],e['end'],e['length_exact'])==(a['end'],a['start'],a['length_exact'])
 sources=[ROOT/n for n in old['files']]+[ROOT/'solver_revision_v2/stress_batch.py',OUT/'Stress Execution Plan.md',ROOT/'outputs/solver_milestone_15/policy_seal.json']
 record=dict(version='unchanged-D-sixteen-edge-stress-schedule',files={str(p.relative_to(ROOT)):digest(p) for p in sources},
             checkpoints=dict(balanced=12,stress=30,all=42),solver_changed=False)
 path=OUT/'stress_seal.json'
 if path.exists() and read(path)!=record:raise ValueError('Existing checkpoint seal differs; preserve it and declare a new version')
 atomic(path,record);snapshot=OUT/'source_snapshot'
 for name in record['files']:
  p=snapshot/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes((ROOT/name).read_bytes())
 p=snapshot/'outputs/solver_milestone_16/stress_seal.json';p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(path.read_bytes())
 atomic(OUT/'preparation_checks.json',dict(status='passed',balanced_attempts=12,remaining_stress_attempts=30,full_family_attempts=42,original_solver_hashes_preserved=True,coordinate_records_checked=True))


def run(output,checkpoint):
 if checkpoint!='stress':raise ValueError('This seal schedules the remaining stress checkpoint only')
 output=Path(output).resolve();output.mkdir(parents=True,exist_ok=True);seal_path=OUT/'stress_seal.json';record=read(seal_path)
 verify_files(ROOT,record['files']);study=read(ROOT/'outputs/solver_milestone_7/study_manifest.json');tasks=select(study,checkpoint);rows=[]
 for task in tasks:
  case=next(c for c in study['cases'] if c['id']==task['case'])
  for method in METHODS:
   folder=output/task['id']/method;folder.mkdir(parents=True,exist_ok=True)
   if (folder/'request.json').exists():raise ValueError('Existing attempt retained; use a fresh output directory')
   req=dict(task=task,case=case,method=method,settings=study['settings'],seal_sha256=digest(seal_path));atomic(folder/'request.json',req)
   row=supervise([sys.executable,'-m','solver_revision_v2.stress_batch','worker','--request',str(folder/'request.json'),'--result',str(folder/'raw_result.json'),'--event',str(folder/'stage.json')],
    ROOT,folder/'raw_result.json',folder/'stage.json',folder/'worker.log',study['settings']['wall_seconds_per_method_attempt'])
   verify_files(ROOT,record['files']);row['seal_sha256']=digest(seal_path);atomic(folder/'result.json',row)
   entry=dict(task=task['id'],method=method,status=row['status'],solver_result=str(folder/'result.json'))
   if 'spatial' in row:
    refreq=dict(case=case,task=task,method=method,kind='reference',settings=study['settings'],solver_result=str(folder/'result.json'),solver_result_sha256=digest(folder/'result.json'))
    if task['realization']!='base':
     base=output/(task['case']+'__'+task['band'])/method/'result.json'
     if base.exists():refreq.update(base_result=str(base),base_result_sha256=digest(base))
    ref=execute_job(refreq,folder/'reference',seal_path);entry.update(reference_status=ref['status'],reference_result=str(folder/'reference/result.json'))
   rows.append(entry);summary=dict(status='running',checkpoint=checkpoint,planned_attempts=len(tasks)*len(METHODS),completed=rows,seal_sha256=digest(seal_path),full_registered_study_complete=False);atomic(output/'summary.json',summary)
   print(task['id'],method,row['status'],row.get('stage'),entry.get('reference_status','no reference'),flush=True)
   if row['status']=='unexpected_exception' or entry.get('reference_status') in ['reference_disagreement','unexpected_exception']:
    summary['status']='paused_for_investigation';atomic(output/'summary.json',summary);return 2
 summary['status']='selected_checkpoint_finished';summary['outcomes']={m:dict(Counter(e['status'] for e in rows if e['method']==m)) for m in METHODS};atomic(output/'summary.json',summary);return 0


def main():
 p=argparse.ArgumentParser();p.add_argument('command',choices=['prepare','run','worker']);p.add_argument('--checkpoint',choices=['balanced','stress','all'],default='stress');p.add_argument('--out');p.add_argument('--request');p.add_argument('--result');p.add_argument('--event');a=p.parse_args()
 if a.command=='prepare':prepare();print('Checkpoint selection/coordinates/source hashes checked and sealed');return 0
 if a.command=='worker':
  row=combined_worker(worker_request(read(a.request)),a.event);atomic(a.result,row);return 1 if row['status']=='unexpected_exception' else 0
 return run(a.out,a.checkpoint)

if __name__=='__main__':sys.exit(main())
