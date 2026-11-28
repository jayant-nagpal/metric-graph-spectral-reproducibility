"""Sealed fixed-public-field comparison for four preserved 2^40 cases."""
from pathlib import Path
from fractions import Fraction as Q
import argparse,hashlib,json,sys,time,traceback
from metric_graph_solver import ResolutionError
from study_harness.worker import atomic,restore_spectrum
from study_harness.runner import supervise,verify_files,execute_job
from .retained import certify_retained,fingerprint

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs/solver_milestone_12'
NAMES=['path_4_ratio_2p40','cycle_4_ratio_2p40']

def read(p):return json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def source_path(name,band):
 if band=='low':return ROOT/'outputs/solver_milestone_10/four_edge'/f'{name}__low/phase_count/solver/result.json'
 return ROOT/'outputs/solver_milestone_11/discovery_only'/name/'result.json'


def seal():
 prior=read(ROOT/'outputs/solver_milestone_11/phase_repair_seal.json');verify_files(ROOT,prior['files'])
 sources=[ROOT/n for n in prior['files']]+list((ROOT/'solver_revision_v2').glob('*.py'))
 sources += [ROOT/'tests/test_retained_revision.py',OUT/'Representation Repair Amendment.md',ROOT/'outputs/solver_milestone_11/phase_repair_seal.json']
 sources += [source_path(name,band) for name in NAMES for band in ['low','high']]
 record=dict(version='representation-only-B',files={str(p.relative_to(ROOT)):digest(p) for p in sources},digits=60,
  scientific_scope='fixed public modes; internal refinement plus complete transfer; original operator, cutoff and target')
 path=OUT/'representation_seal.json'
 if path.exists() and read(path)!=record:raise ValueError('Existing representation seal differs; create a new amendment')
 atomic(path,record);snapshot=OUT/'representation_source_snapshot'
 for name in record['files']:
  p=snapshot/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes((ROOT/name).read_bytes())
 p=snapshot/'outputs/solver_milestone_12/representation_seal.json';p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(path.read_bytes())


def worker(req,event):
 row=dict(status='unexpected_exception',kind='spatial',task=req['task'],method='retained_verification_B');start=time.perf_counter()
 try:
  atomic(event,dict(stage='restore_fixed_public_modes'))
  p=Path(req['source_result'])
  if digest(p)!=req['source_result_sha256']:raise ValueError('Fixed-public source hash mismatch')
  source=read(p);spectrum=restore_spectrum(source['spectrum']);before=fingerprint(spectrum)
  row['spectrum']=source['spectrum'];row['original_status']=source['status']
  row['original_max_raw_bound']=max(g['raw_subspace_distance_upper_display'] for g in source['spatial']['groups'])
  atomic(event,dict(stage='retained_representation_and_full_public_transfer'))
  settings=req['settings'];result=certify_retained(spectrum,digits=60,
   coverage_options=dict(max_cells=settings['max_coverage_cells'],max_refinements=settings['max_coverage_refinements']),
   integral_options=dict(tolerance=Q(settings['taylor_tolerance']),max_terms=settings['max_taylor_terms']),
   cluster_gap=float(settings['cluster_gap_scaled']))
  assert fingerprint(spectrum)==before
  row['spatial']=result
  gate=result['status']=='all_spatial_groups_enclosed' and result['all_raw_subspaces_nontrivially_bounded'] and all(Q(g['raw_subspace_distance_upper_exact'])<=Q(settings['raw_span_bound_target']) for g in result['groups'])
  row.update(status='resolved' if gate else 'spatial_bound_not_established',public_spectrum_unchanged=True)
 except ResolutionError as exc:row.update(status='spatial_bound_not_established',reason=str(exc))
 except Exception as exc:row.update(status='unexpected_exception',reason=str(exc),traceback=traceback.format_exc())
 row['seconds']=dict(verification_total=time.perf_counter()-start);return row


def run(output):
 output=Path(output).resolve();output.mkdir(parents=True,exist_ok=True);seal_path=OUT/'representation_seal.json';record=read(seal_path)
 verify_files(ROOT,record['files']);study=read(ROOT/'outputs/solver_milestone_7/study_manifest.json');rows=[]
 for name in NAMES:
  for band in ['low','high']:
   task=next(t for t in study['spatial_tasks'] if t['case']==name and t['band']==band);case=next(c for c in study['cases'] if c['id']==name)
   folder=output/f'{name}__{band}';folder.mkdir(parents=True,exist_ok=True)
   if (folder/'request.json').exists():raise ValueError('Existing attempt preserved; use a new output directory')
   source=source_path(name,band)
   req=dict(task=task,case=case,settings=study['settings'],source_result=str(source),source_result_sha256=digest(source),seal_sha256=digest(seal_path))
   atomic(folder/'request.json',req)
   row=supervise([sys.executable,'-m','solver_revision_v2.retention_probe','worker','--request',str(folder/'request.json'),'--result',str(folder/'raw_result.json'),'--event',str(folder/'stage.json')],
    ROOT,folder/'raw_result.json',folder/'stage.json',folder/'worker.log',study['settings']['wall_seconds_per_method_attempt'])
   verify_files(ROOT,record['files']);row['seal_sha256']=digest(seal_path);atomic(folder/'result.json',row)
   entry=dict(task=task['id'],status=row['status'],solver_result=str(folder/'result.json'))
   if 'spatial' in row:
    request=dict(case=case,task=task,method='retained_verification_B',kind='reference',settings=study['settings'],solver_result=str(folder/'result.json'),solver_result_sha256=digest(folder/'result.json'))
    reference=execute_job(request,folder/'reference',seal_path);entry.update(reference_status=reference['status'],reference_result=str(folder/'reference/result.json'))
   rows.append(entry);summary=dict(status='running',cases=rows,seal_sha256=digest(seal_path),combined_solver_complete=False);atomic(output/'summary.json',summary)
   print(task['id'],row['status'],entry.get('reference_status','no reference'),flush=True)
   if row['status']=='unexpected_exception' or entry.get('reference_status') in ['reference_disagreement','unexpected_exception']:
    summary['status']='paused_for_investigation';atomic(output/'summary.json',summary);return 2
 summary['status']='selected_experiment_finished';atomic(output/'summary.json',summary);return 0


def main():
 p=argparse.ArgumentParser();p.add_argument('command',choices=['seal','run','worker']);p.add_argument('--out');p.add_argument('--request');p.add_argument('--result');p.add_argument('--event');a=p.parse_args()
 if a.command=='seal':seal();print('Representation-only amendment sealed');return 0
 if a.command=='worker':
  row=worker(read(a.request),a.event);atomic(a.result,row);return 1 if row['status']=='unexpected_exception' else 0
 return run(a.out)

if __name__=='__main__':sys.exit(main())
