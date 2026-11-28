"""Staged, separately sealed F/G verification repair study."""
from pathlib import Path
from collections import Counter
import argparse,hashlib,json,sys,time,traceback
from study_harness.worker import atomic,graph_for,spectrum_payload
from study_harness.runner import verify_files,supervise,execute_job
from .bounded_transfer import solve_spatial
from .subdivision_probe import selected as previous_small
from .large_subdivision_batch import selected as previous_large
from .stress_batch import worker_request
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs/solver_milestone_22'
PILOTS=['cycle_64_ratio_2p20__high','cycle_64_ratio_2p40__high']

def read(p):return json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def selected(study,cohort='full'):
    ids=set(PILOTS) if cohort=='pilot' else {t['id'] for t in previous_small(study)+previous_large(study)}
    tasks=[t for t in study['spatial_tasks'] if t['id'] in ids]
    assert len(tasks)==(2 if cohort=='pilot' else 38)
    return tasks

def previous(task):
    return ROOT/'outputs/solver_milestone_21/comparison'/task['id']/'phase_adaptive/result.json'

def seal():
    prior_path=ROOT/'outputs/solver_milestone_21/reuse_seal.json';prior=read(prior_path);verify_files(ROOT,prior['files'])
    study=read(ROOT/'outputs/solver_milestone_7/study_manifest.json')
    sources=[ROOT/n for n in prior['files']]+[prior_path,ROOT/'solver_revision_v2/bounded_transfer.py',ROOT/'solver_revision_v2/bounded_transfer_batch.py',ROOT/'tests/test_bounded_transfer.py',OUT/'Transfer Bound.md',OUT/'Bounded Transfer Plan.md',OUT/'Source Changes.diff',OUT/'audit.py']
    sources += [previous(t) for t in selected(study)]
    sources += [ROOT/'outputs/solver_milestone_21/comparison_replay/cycle_64_ratio_2p40__high/phase_adaptive'/name for name in ['result.json','stage.json']]
    record=dict(version='H-complete-Lipschitz-transfer',files={str(p.relative_to(ROOT)):digest(p) for p in sources},full_tasks=[t['id'] for t in selected(study)],pilot_tasks=PILOTS,deadline_seconds=120)
    path=OUT/'transfer_seal.json'
    if path.exists() and read(path)!=record:raise ValueError('Prior H seal differs')
    atomic(path,record)
    for name in record['files']:
        p=OUT/'source_snapshot'/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes((ROOT/name).read_bytes())
    p=OUT/'source_snapshot/outputs/solver_milestone_22/transfer_seal.json';p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(path.read_bytes())

def worker(req,event):
    start=time.perf_counter();row=dict(status='unexpected_exception',kind='spatial',method='phase_adaptive',task=req['task'],verification_mode=req['verification_mode'],common_verifier='original_edge_bounded_transfer')
    try:
        atomic(event,dict(stage='graph_setup'));t=time.perf_counter();g=graph_for(worker_request(req)['case']);setup=time.perf_counter()-t
        r=solve_spatial(g,req['task']['cutoff'],settings=req['settings'],progress=lambda d:atomic(event,d))
        row.update(status=r.status,stage=r.stage,reason=r.reason,discovery_diagnostics=r.discovery_diagnostics,seconds=dict(r.seconds,graph_setup=setup),selected_verifier=r.selected_verifier,verification_attempts=r.verification_attempts)
        if r.spectrum is not None:row['spectrum']=spectrum_payload(r.spectrum)
        if r.spatial is not None:row['spatial']=r.spatial
    except Exception as exc:row.update(status='unexpected_exception',reason=str(exc),traceback=traceback.format_exc())
    row.setdefault('seconds',{})['fresh_solver_total']=time.perf_counter()-start
    return row

def run(output,mode,cohort,selection=None):
    output=Path(output).resolve();output.mkdir(parents=True,exist_ok=True)
    seal_path=OUT/'transfer_seal.json';record=read(seal_path);verify_files(ROOT,record['files'])
    if cohort=='full':
        trial=read(selection);assert trial['status']=='selected_cohort_finished' and trial['mode']=='bounded_transfer'
        assert len(trial['completed'])==2 and all(e['status']=='resolved' and e.get('reference_status')=='analytical_reference_checked' for e in trial['completed'])
        atomic(output/'pilot_record.json',trial)
    stamp=digest(selection) if selection else None
    study=read(ROOT/'outputs/solver_milestone_7/study_manifest.json');tasks=selected(study,cohort);rows=[]
    for task in tasks:
        case=next(c for c in study['cases'] if c['id']==task['case']);folder=output/task['id']/'phase_adaptive';folder.mkdir(parents=True,exist_ok=True)
        if (folder/'request.json').exists():raise ValueError('Prior attempt preserved; use a fresh directory')
        req=dict(task=task,case=case,method='phase_adaptive',settings=study['settings'],verification_mode=mode)
        if stamp:req['selection_sha256']=stamp
        atomic(folder/'request.json',req)
        row=supervise([sys.executable,'-m','solver_revision_v2.bounded_transfer_batch','worker','--request',str(folder/'request.json'),'--result',str(folder/'raw_result.json'),'--event',str(folder/'stage.json')],ROOT,folder/'raw_result.json',folder/'stage.json',folder/'worker.log',120)
        verify_files(ROOT,record['files']);row['seal_sha256']=digest(seal_path);atomic(folder/'result.json',row)
        old=previous(task);entry=dict(task=task['id'],method='phase_adaptive',status=row['status'],solver_result=str(folder/'result.json'),previous_status=read(old)['status'],previous_result=str(old),previous_result_sha256=digest(old))
        if 'spatial' in row:
            refreq=dict(case=case,task=task,method='phase_adaptive',kind='reference',settings=study['settings'],solver_result=str(folder/'result.json'),solver_result_sha256=digest(folder/'result.json'))
            if task['realization']!='base':
                base=output/(task['case']+'__'+task['band'])/'phase_adaptive/result.json'
                if base.exists():refreq.update(base_result=str(base),base_result_sha256=digest(base))
            ref=execute_job(refreq,folder/'reference',seal_path);entry.update(reference_status=ref['status'],reference_result=str(folder/'reference/result.json'))
        rows.append(entry);summary=dict(status='running',cohort=cohort,mode=mode,planned_attempts=len(tasks),completed=rows,seal_sha256=digest(seal_path));atomic(output/'summary.json',summary)
        print(task['id'],mode,row['status'],entry.get('reference_status','no reference'),flush=True)
        if row['status']=='unexpected_exception' or entry.get('reference_status') in ['reference_disagreement','unexpected_exception','unresolved_output_reference_mismatch']:
            summary['status']='paused_for_investigation';atomic(output/'summary.json',summary);return 2
    summary.update(status='selected_cohort_finished',outcomes=dict(Counter(e['status'] for e in rows)),previous_E_outcomes=dict(Counter(e['previous_status'] for e in rows)))
    atomic(output/'summary.json',summary);return 0

def main():
    p=argparse.ArgumentParser();p.add_argument('command',choices=['seal','run','worker']);p.add_argument('--out');p.add_argument('--cohort',choices=['pilot','full'],default='pilot');p.add_argument('--selection');p.add_argument('--request');p.add_argument('--result');p.add_argument('--event');a=p.parse_args()
    if a.command=='seal':seal();return 0
    if a.command=='worker':
        row=worker(read(a.request),a.event);atomic(a.result,row);return 1 if row['status']=='unexpected_exception' else 0
    return run(a.out,'bounded_transfer',a.cohort,a.selection)
if __name__=='__main__':sys.exit(main())
