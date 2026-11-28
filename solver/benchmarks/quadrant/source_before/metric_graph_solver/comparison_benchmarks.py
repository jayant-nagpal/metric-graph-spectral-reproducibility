"""Predeclared eight-case comparison of labelled local implementations.

Run: python -m metric_graph_solver.comparison_benchmarks
See outputs/solver_milestone_5/Comparison Contract.md before interpreting times.
"""
from dataclasses import dataclass
from pathlib import Path
import hashlib
import json
import platform
import shutil
import statistics
import time

import numpy as np

from . import Edge,Graph,EdgeData,ResolutionError,discover,wave,verify_wave,certify_spatial
from .baseline import discover_baseline
from .poisson_audit import parity_reference
from .stopping_benchmarks import draft_data,serialize_data
from .stress_benchmarks import path_case,path_mode_data


@dataclass
class Case:
    name:str
    graph:Graph
    cutoff:float
    data:dict
    graph_setup_seconds:float
    data_setup_seconds:float
    data_source:str


def cases():
    result=[]
    records={
        'star':[(0,1,1.),(0,2,1.),(0,3,1.)],
        'pumpkin':[(0,1,1.),(0,1,1.),(0,1,1.)],
        'tadpole':[(0,1,1.),(1,1,2.)],
        'circle':[(0,0,2.)],
        'published_pumpkin':[(0,1,float(L)) for L in np.sqrt([2.,3.,5.])],
        'close_pumpkin':[(0,1,1+j*1e-9) for j in range(3)],
        'close_flower':[(0,0,1.),(0,0,1+1e-9)],
    }
    for name,edges in records.items():
        t=time.perf_counter();g=Graph([Edge(f'e{j}',a,b,L) for j,(a,b,L) in enumerate(edges)])
        graph_time=time.perf_counter()-t;t=time.perf_counter()
        if name in ('star','pumpkin','tadpole'):
            f=draft_data(name,g);source='draft-shaped finite data; explicit float-pi parameters'
        elif name=='published_pumpkin':
            k,C,parity=parity_reference(3.)[0]
            f={e.id:EdgeData(sine=((C[j,0],k),),cosine=((C[j,1],k),)) for j,e in enumerate(g.edges)}
            source='independent pumpkin parity calculation constructs input; roots not supplied to discovery'
        elif name=='close_flower':
            f={e.id:EdgeData(sine=(((1 if j==0 else -1),np.pi),)) for j,e in enumerate(g.edges)}
            source='explicit contrasting sine data; no exact-eigenmode assumption'
        else:
            f={e.id:EdgeData(cosine=((1,np.pi),)) for e in g.edges}
            source='explicit common cosine data; no exact-eigenmode assumption'
        data_time=time.perf_counter()-t
        K=8. if name=='published_pumpkin' else 3.25*np.pi/max(g.lengths) if name=='close_flower' else 3.25*np.pi
        result.append(Case(name,g,K,f,graph_time,data_time,source))
    t=time.perf_counter();path=path_case('short_path',[1e-12,.3,2.,.02]);graph_time=time.perf_counter()-t
    t=time.perf_counter();f=path_mode_data(path);data_time=time.perf_counter()-t
    result.append(Case(path.name,path.graph,path.cutoff,f,graph_time,data_time,'explicit globally parametrized cosine datum'))
    return result


METHODS=['phase_count','rcond_10','rcond_100']


def run(case,method):
    t0=time.perf_counter();stage='discovery_recovery_coverage';timings={};row=dict(method=method)
    try:
        t=time.perf_counter()
        if method=='phase_count':
            s=discover(case.graph,case.cutoff)
        else:
            divisor=10 if method=='rcond_10' else 100
            s=discover_baseline(case.graph,case.cutoff,scan_step=np.pi/(divisor*sum(case.graph.lengths)))
        timings[stage]=time.perf_counter()-t
        row.update(spectrum=s.report(),search_settings=getattr(s,'search_diagnostics',dict(implementation='phase-count primary route')))
        stage='spatial_assurance';t=time.perf_counter();spatial=certify_spatial(s)
        timings[stage]=time.perf_counter()-t
        if spatial['status']!='all_spatial_groups_enclosed' or not spatial['all_raw_subspaces_nontrivially_bounded']:
            raise ResolutionError('Requested spatial group assurance not established')
        maximum=max((g['raw_subspace_distance_upper_display'] for g in spatial['groups']),default=0.)
        # Compare exact endpoints, not rounded displays, against the requested gate.
        from fractions import Fraction as F
        if any(F(g['raw_subspace_distance_upper_exact'])>F(1,10**8) for g in spatial['groups']):
            raise ResolutionError('Raw mode-span bound exceeds requested 1e-8 spatial tolerance')
        row['spatial']=dict(status=spatial['status'],max_raw_subspace_bound=maximum,
                            group_dimensions=[g['dimension'] for g in spatial['groups']])
        stage='projection';t=time.perf_counter();zero={e.id:EdgeData() for e in case.graph.edges}
        candidate=wave(s,case.data,zero);timings[stage]=time.perf_counter()-t
        stage='wave_assurance';t=time.perf_counter()
        verified=verify_wave(candidate,case.data,zero,1.,atol=1e-12,rtol=1e-8)
        timings[stage]=time.perf_counter()-t
        row['wave']=verified.certificate
        if verified.certificate['status']!='requested_accuracy_established':
            raise ResolutionError('Requested whole-wave bound not established')
        row['status']='resolved'
    except ResolutionError as exc:
        row.update(status='unresolved',stage=stage,reason=str(exc))
    timings['method_total']=time.perf_counter()-t0
    timings['total_with_shared_graph_setup']=timings['method_total']+case.graph_setup_seconds
    row['seconds']=timings
    return row


def main():
    root=Path(__file__).resolve().parents[1];out=root/'outputs/solver_milestone_5';out.mkdir(exist_ok=True)
    contract=out/'Comparison Contract.md';contract_hash=hashlib.sha256(contract.read_bytes()).hexdigest()
    np.linalg.svd(np.eye(6))
    rows=[]
    for case in cases():
        warmup=[run(case,m) for m in METHODS]
        measured=[]
        for repetition in range(3):
            order=METHODS[repetition:]+METHODS[:repetition]
            for method in order:
                measured.append(dict(repetition=repetition,**run(case,method)))
        summary={}
        for method in METHODS:
            values=[r for r in measured if r['method']==method]
            seconds=[r['seconds']['total_with_shared_graph_setup'] for r in values]
            summary[method]=dict(resolved_runs=sum(r['status']=='resolved' for r in values),runs=len(values),
                minimum_seconds=min(seconds),median_seconds=statistics.median(seconds),maximum_seconds=max(seconds),
                unresolved_reasons=sorted({r.get('reason','') for r in values if r['status']!='resolved'}))
        rows.append(dict(name=case.name,edges=[dict(id=e.id,start=e.start,end=e.end,length=e.length) for e in case.graph.edges],
                         cutoff=case.cutoff,input_data=serialize_data(case.data),data_source=case.data_source,
                         common_graph_setup_seconds=case.graph_setup_seconds,data_preparation_seconds=case.data_setup_seconds,
                         warmup_statuses=[dict(method=r['method'],status=r['status'],reason=r.get('reason')) for r in warmup],
                         measured_runs=measured,summary=summary))
        print(case.name,{m:summary[m]['resolved_runs'] for m in METHODS},flush=True)
    aggregates={}
    for m in METHODS:
        aggregates[m]=dict(cases_resolved_all_repetitions=sum(c['summary'][m]['resolved_runs']==3 for c in rows),
                           declared_cases=len(rows),resolved_measured_runs=sum(c['summary'][m]['resolved_runs'] for c in rows))
    shared=[c for c in rows if all(c['summary'][m]['resolved_runs']==3 for m in METHODS)]
    ratios=[dict(case=c['name'],baseline_10_over_primary=c['summary']['rcond_10']['median_seconds']/c['summary']['phase_count']['median_seconds'],
                 baseline_100_over_primary=c['summary']['rcond_100']['median_seconds']/c['summary']['phase_count']['median_seconds']) for c in shared]
    report=dict(status='descriptive comparison of declared local implementations',contract_sha256=contract_hash,
        cases=rows,aggregate=aggregates,fully_resolved_common_case_time_ratios=ratios,
        timing_scope='common graph setup charged equally; data generation separate; all requested algorithm assurance included; oracle checks excluded',
        limits=['not author code','three repetitions are descriptive, not a statistical theorem',
                'fixed baseline grids and minimizer choices affect outcome','unresolved times are not speed wins',
                'no claim of lower intrinsic fixed-band truncation error or universal superiority'],
        environment=dict(python=__import__('sys').version,numpy=np.__version__,scipy=__import__('scipy').__version__,platform=platform.platform()),
        implementation_sha256={n:hashlib.sha256((root/'metric_graph_solver'/n).read_bytes()).hexdigest() for n in ['core.py','coverage.py','baseline.py','validated.py','spatial_assurance.py','comparison_benchmarks.py']})
    (out/'comparison_results.json').write_text(json.dumps(report,indent=2)+'\n')
    snapshot=out/'source_snapshot';manifest={}
    sources=list((root/'metric_graph_solver').glob('*.py'))+list((root/'tests').glob('*.py'))
    sources+=[contract,root/'metric_graph_solver/requirements.txt',root/'outputs/star_tadpole_pumpkin_draft_v6/main.tex']
    sources+=list(out.glob('*.md'))
    sources+=list((root/'outputs/solver_milestone_3').glob('*Proof.md'))+list((root/'outputs/solver_milestone_4').glob('*Notes.md'))
    sources+=list((root/'outputs/alternative_routes').glob('*Derivation.md'))
    for p in sources:
        target=snapshot/p.relative_to(root);target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
        manifest[str(target.relative_to(snapshot))]=hashlib.sha256(target.read_bytes()).hexdigest()
    paper_candidates=[root/'inputs/brio_published.pdf',Path('/Users/jnagpal/Documents/Academics/Mathematics/SOP - Vaibhav Mehandiratta/Spectral solutions of PDEs on networks.pdf')]
    for paper in paper_candidates:
        if paper.exists():
            target=snapshot/'inputs/brio_published.pdf';target.parent.mkdir(exist_ok=True);shutil.copyfile(paper,target)
            manifest[str(target.relative_to(snapshot))]=hashlib.sha256(target.read_bytes()).hexdigest();break
    (snapshot/'manifest.json').write_text(json.dumps(manifest,sort_keys=True,indent=2)+'\n')
    print('Resolved case totals:',aggregates,flush=True)


if __name__=='__main__':main()
