"""Predeclared four-case discovery-only comparison; separate from v1 harness."""
from fractions import Fraction as Q
from pathlib import Path
import argparse,hashlib,json,sys,time,traceback
from metric_graph_solver import ResolutionError,certify_band_count,certify_spatial
from study_harness.worker import atomic,graph_for,spectrum_payload
from study_harness.runner import supervise,execute_job,verify_files
from .discovery import discover_adaptive

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs/solver_milestone_11'
NAMES=['path_4_ratio_2p20','path_4_ratio_2p40','cycle_4_ratio_2p20','cycle_4_ratio_2p40']

def read(p):return json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def seal():
 old=read(ROOT/'outputs/solver_milestone_8/harness_registration.json');verify_files(ROOT,old['files'])
 sources=[ROOT/n for n in old['files']]+list((ROOT/'solver_revision_v2').glob('*.py'))
 sources += [ROOT/'tests/test_phase_revision.py',OUT/'Discovery Repair Amendment.md',ROOT/'outputs/solver_milestone_8/harness_registration.json']
 sources += [ROOT/'outputs/solver_milestone_10/four_edge'/f'{name}__high/phase_count/solver/result.json' for name in NAMES]
 hashes={str(p.relative_to(ROOT)):digest(p) for p in sources}
 record=dict(version='discovery-only-A',files=hashes,phase_precisions=[60,90],comparison_cases=NAMES,
             assurance='Numerical phase proposals, unchanged independent count and spatial gates')
 path=OUT/'phase_repair_seal.json'
 if path.exists() and read(path)!=record:raise ValueError('Existing revision seal differs; create a new amendment/version')
 atomic(path,record);snapshot=OUT/'phase_source_snapshot'
 for name in hashes:
  p=snapshot/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes((ROOT/name).read_bytes())
 p=snapshot/'outputs/solver_milestone_11/phase_repair_seal.json';p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(path.read_bytes())
 return record


def worker(req,event):
 row=dict(status='unexpected_exception',task=req['task'],method='adaptive_phase_A',kind='spatial');trace={};start=time.perf_counter()
 def stage(name):row['stage']=name;atomic(event,dict(stage=name))
 settings=req['settings']
 try:
  stage('graph_setup');graph=graph_for(req['case'])
  stage('adaptive_discovery_and_shared_recovery')
  s=discover_adaptive(graph,req['task']['cutoff'],frequency_tolerance=float(settings['frequency_tolerance_times_graph_scale'])/graph.scale,
     recovery_tolerance=float(settings['recovery_tolerance']),max_evaluations=settings['max_discovery_evaluations'],
     verify_coverage=False,phase_precisions=(60,90),diagnostics=trace)
  row['spectrum']=spectrum_payload(s);stage('coverage')
  budgets=dict(max_cells=settings['max_coverage_cells'],max_refinements=settings['max_coverage_refinements'])
  certificate=certify_band_count(graph,req['task']['cutoff'],**budgets)
  if certificate.positive_count!=s.count_estimate or certificate.positive_count!=sum(b.size for b in s.blocks):raise ResolutionError('Independent coverage disagrees with returned mode dimension')
  s.coverage_certificate=certificate.report();row['spectrum']=spectrum_payload(s)
  stage('spatial_assurance');spatial=certify_spatial(s,cluster_gap=float(settings['cluster_gap_scaled']),coverage_options=budgets,
     integral_options=dict(tolerance=Q(settings['taylor_tolerance']),max_terms=settings['max_taylor_terms']))
  row['spatial']=spatial
  accepted=spatial['status']=='all_spatial_groups_enclosed' and spatial['all_raw_subspaces_nontrivially_bounded'] and all(Q(g['raw_subspace_distance_upper_exact'])<=Q(settings['raw_span_bound_target']) for g in spatial['groups'])
  row['status']='resolved' if accepted else 'spatial_bound_not_established'
 except ResolutionError as exc:
  row.update(status={'coverage':'coverage_unresolved','spatial_assurance':'spatial_bound_not_established'}.get(row['stage'],'recovery_unresolved' if trace.get('discovery_completed') else 'discovery_unresolved'),reason=str(exc))
 except Exception as exc:row.update(status='unexpected_exception',reason=str(exc),traceback=traceback.format_exc())
 row['phase_diagnostics']=trace;row['seconds']=dict(solver_total=time.perf_counter()-start)
 return row


def run(output):
 output=Path(output).resolve();output.mkdir(parents=True,exist_ok=True);seal_path=OUT/'phase_repair_seal.json';record=read(seal_path)
 verify_files(ROOT,record['files']);study=read(ROOT/'outputs/solver_milestone_7/study_manifest.json');settings=study['settings'];rows=[]
 for name in NAMES:
  case=next(c for c in study['cases'] if c['id']==name);task=next(t for t in study['spatial_tasks'] if t['case']==name and t['band']=='high')
  folder=output/name;folder.mkdir(parents=True,exist_ok=True)
  if (folder/'request.json').exists():raise ValueError('Preserving existing attempt; use a new output directory')
  req=dict(case=case,task=task,settings=settings,seal_sha256=digest(seal_path));atomic(folder/'request.json',req)
  row=supervise([sys.executable,'-m','solver_revision_v2.probe','worker','--request',str(folder/'request.json'),'--result',str(folder/'raw_result.json'),'--event',str(folder/'stage.json')],
       ROOT,folder/'raw_result.json',folder/'stage.json',folder/'worker.log',settings['wall_seconds_per_method_attempt'])
  verify_files(ROOT,record['files']);row['seal_sha256']=digest(seal_path);atomic(folder/'result.json',row)
  entry=dict(case=name,status=row['status'],solver_result=str(folder/'result.json'))
  old=read(ROOT/'outputs/solver_milestone_10/four_edge'/f'{name}__high/phase_count/solver/result.json');entry['version_1_status']=old['status']
  if 'spectrum' in row:
   request=dict(case=case,task=task,method='adaptive_phase_A',kind='reference',settings=settings,
                solver_result=str(folder/'result.json'),solver_result_sha256=digest(folder/'result.json'))
   ref=execute_job(request,folder/'reference',seal_path);entry.update(reference_status=ref['status'],reference_result=str(folder/'reference/result.json'))
  rows.append(entry);summary=dict(status='running',seal_sha256=digest(seal_path),cases=rows,full_solver_revision_complete=False);atomic(output/'summary.json',summary)
  print(name,row['status'],entry.get('reference_status','no reference'),flush=True)
  if row['status']=='unexpected_exception' or entry.get('reference_status') in ['reference_disagreement','unexpected_exception']:
   summary['status']='paused_for_investigation';atomic(output/'summary.json',summary);return 2
 summary['status']='selected_experiment_finished';atomic(output/'summary.json',summary);return 0


def main():
 p=argparse.ArgumentParser();p.add_argument('command',choices=['seal','run','worker']);p.add_argument('--out');p.add_argument('--request');p.add_argument('--result');p.add_argument('--event');args=p.parse_args()
 if args.command=='seal':seal();print('Discovery-only amendment sealed');return 0
 if args.command=='worker':
  row=worker(read(args.request),args.event);atomic(args.result,row);return 1 if row['status']=='unexpected_exception' else 0
 return run(args.out)

if __name__=='__main__':sys.exit(main())
