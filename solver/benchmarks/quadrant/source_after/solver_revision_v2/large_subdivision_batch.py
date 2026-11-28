"""Schedule unchanged E on twelve registered 64-edge path/cycle tasks."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import argparse,hashlib,json,sys
from study_harness.worker import atomic,graph_for
from study_harness.runner import verify_files,supervise,execute_job
from .subdivision import contract
from .subdivision_probe import worker

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'outputs/solver_milestone_19'
NAMES={f'{kind}_64_ratio_2p{ratio}' for kind in ['path','cycle'] for ratio in [0,20,40]}

def read(path):return json.loads(Path(path).read_text())
def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def selected(study):
    tasks=[t for t in study['spatial_tasks'] if t['case'] in NAMES and t['realization']=='base']
    if len(tasks)!=12 or len({t['id'] for t in tasks})!=12:raise ValueError('Wrong registered selection')
    return tasks

def preparation(study):
    records=[]
    for case in study['cases']:
        if case['id'] not in NAMES:continue
        graph=graph_for(case);r=contract(graph)
        assert len(graph.edges)==64 and len(graph.components)==1
        assert r.changed and len(r.graph.edges)==1 and len(r.graph.components)==1
        assert all(Q(e.length)==Q(z['length_exact']) for e,z in zip(graph.edges,case['edges']))
        total=sum((Q(e.length) for e in graph.edges),Q(0))
        assert total==Q(case['total_length_exact'])==Q(r.graph.edges[0].length)
        assert max(map(Q,graph.lengths))/min(map(Q,graph.lengths))==Q(case['metadata']['length_ratio_exact'])
        assert sorted(p.original for p in r.segments)==list(range(64))
        intervals=[]
        for p in r.segments:
            assert p.reduced==0 and p.direction in [-1,1]
            x,y=p.offset,p.offset+p.direction*Q(graph.edges[p.original].length)
            intervals.append(tuple(sorted((x,y))))
        intervals.sort();assert intervals[0][0]==0 and intervals[-1][1]==total
        assert all(a[1]==b[0] for a,b in zip(intervals,intervals[1:]))
        edge=r.graph.edges[0]
        if case['family']=='cycle':assert edge.start==edge.end and len(r.graph.endpoints[edge.start])==2
        else:assert edge.start!=edge.end and len(graph.endpoints[edge.start])==len(graph.endpoints[edge.end])==1
        records.append(dict(case=case['id'],original_edges=64,reduced_edges=1,total_length_exact=str(total),segment_bijection_and_partition=True,endpoint_topology_preserved=True))
    assert len(records)==6
    return dict(status='passed',tasks=[t['id'] for t in selected(study)],geometries=records,numerical_source_changed=False)

def seal():
    prior_path=ROOT/'outputs/solver_milestone_18/repair_seal.json'
    prior=read(prior_path);verify_files(ROOT,prior['files'])
    study=read(ROOT/'outputs/solver_milestone_7/study_manifest.json')
    check=preparation(study);check_path=OUT/'preparation_checks.json'
    if check_path.exists() and read(check_path)!=check:raise ValueError('Preparation record changed')
    atomic(check_path,check)
    sources=[ROOT/n for n in prior['files']]+[prior_path,check_path,OUT/'Sixty-four-edge Execution Plan.md',OUT/'audit.py',ROOT/'outputs/solver_milestone_8/audit.py',ROOT/'solver_revision_v2/large_subdivision_batch.py']
    record=dict(version='unchanged-E-64-edge-schedule',files={str(p.relative_to(ROOT)):digest(p) for p in sources},tasks=check['tasks'],planned_attempts=12,deadline_seconds=120,numerical_source_changed=False)
    path=OUT/'checkpoint_seal.json'
    if path.exists() and read(path)!=record:raise ValueError('Existing seal differs; use a new amendment')
    atomic(path,record)
    for name in record['files']:
        target=OUT/'source_snapshot'/name;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes((ROOT/name).read_bytes())
    target=OUT/'source_snapshot/outputs/solver_milestone_19/checkpoint_seal.json'
    target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(path.read_bytes())

def run(output):
    output=Path(output).resolve();output.mkdir(parents=True,exist_ok=True)
    seal_path=OUT/'checkpoint_seal.json';record=read(seal_path);verify_files(ROOT,record['files'])
    study=read(ROOT/'outputs/solver_milestone_7/study_manifest.json');rows=[]
    for task in selected(study):
        case=next(c for c in study['cases'] if c['id']==task['case'])
        folder=output/task['id']/'phase_adaptive';folder.mkdir(parents=True,exist_ok=True)
        if (folder/'request.json').exists():raise ValueError('Prior attempt preserved; use a new output directory')
        req=dict(task=task,case=case,method='phase_adaptive',settings=study['settings']);atomic(folder/'request.json',req)
        row=supervise([sys.executable,'-m','solver_revision_v2.large_subdivision_batch','worker','--request',str(folder/'request.json'),'--result',str(folder/'raw_result.json'),'--event',str(folder/'stage.json')],ROOT,folder/'raw_result.json',folder/'stage.json',folder/'worker.log',120)
        verify_files(ROOT,record['files']);row['seal_sha256']=digest(seal_path);atomic(folder/'result.json',row)
        entry=dict(task=task['id'],method='phase_adaptive',status=row['status'],solver_result=str(folder/'result.json'))
        if 'spatial' in row:
            refreq=dict(case=case,task=task,method='phase_adaptive',kind='reference',settings=study['settings'],solver_result=str(folder/'result.json'),solver_result_sha256=digest(folder/'result.json'))
            ref=execute_job(refreq,folder/'reference',seal_path)
            entry.update(reference_status=ref['status'],reference_result=str(folder/'reference/result.json'))
        rows.append(entry)
        summary=dict(status='running',planned_attempts=12,completed=rows,seal_sha256=digest(seal_path),full_registered_study_complete=False)
        atomic(output/'summary.json',summary)
        print(task['id'],row['status'],row.get('stage'),entry.get('reference_status','no reference'),flush=True)
        if row['status']=='unexpected_exception' or entry.get('reference_status') in ['reference_disagreement','unexpected_exception']:
            summary['status']='paused_for_investigation';atomic(output/'summary.json',summary);return 2
    summary.update(status='selected_checkpoint_finished',outcomes=dict(Counter(e['status'] for e in rows)))
    atomic(output/'summary.json',summary);return 0

def main():
    p=argparse.ArgumentParser();p.add_argument('command',choices=['seal','run','worker']);p.add_argument('--out');p.add_argument('--request');p.add_argument('--result');p.add_argument('--event');args=p.parse_args()
    if args.command=='seal':seal();print('Selection, exact geometry and unchanged E sources sealed');return 0
    if args.command=='worker':
        row=worker(read(args.request),args.event);atomic(args.result,row);return 1 if row['status']=='unexpected_exception' else 0
    return run(args.out)

if __name__=='__main__':sys.exit(main())
