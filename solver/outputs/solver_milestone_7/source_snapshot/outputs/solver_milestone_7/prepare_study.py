"""Prepare inputs and validate a preregistration. Does not import/run the solver."""
from fractions import Fraction as Q
from pathlib import Path
import json,math

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[1]

def edge(j,a,b,L):
    L=float(L)
    return dict(id=f'e{j}',start=a,end=b,length=L,length_exact=str(Q(L)))

def families(*rows):
    return [dict(first_pi_factor=str(first),step_pi_factor=str(step),multiplicity=m) for first,step,m in rows]

def reference_equal(kind,m=3,L=Q(1)):
    if kind=='star':return families((1/L,1/L,1),(1/(2*L),1/L,m-1))
    if kind=='pumpkin':return families((1/L,1/L,m))
    if kind=='tadpole':return families((1/L,1/L,2),(1/(2*L),1/L,1))

def make_cases():
    cases=[]
    def add(name,kind,edges,reference,**metadata):
        total=sum((Q(e['length']) for e in edges),Q(0))
        cases.append(dict(id=name,family=kind,edges=edges,total_length_exact=str(total),
                          reference_frequency_families=reference,metadata=metadata))
    add('star_3','star',[edge(j,0,j+1,1) for j in range(3)],reference_equal('star'))
    add('pumpkin_3','pumpkin',[edge(j,0,1,1) for j in range(3)],reference_equal('pumpkin'))
    add('tadpole','tadpole',[edge(0,0,1,1),edge(1,1,1,2)],reference_equal('tadpole'))
    for kind in ['path','cycle']:
        for n in [4,16,64]:
            for exponent in [0,20,40]:
                lengths=[2.**(-(exponent*j//(n-1))) for j in range(n)]
                es=[]
                for j,L in enumerate(lengths):
                    a,b=j,((j+1)%n if kind=='cycle' else j+1)
                    if j%2:a,b=b,a
                    es.append(edge(j,a,b,L))
                total=sum((Q(L) for L in lengths),Q(0));factor=(2 if kind=='cycle' else 1)/total
                add(f'{kind}_{n}_ratio_2p{exponent}',kind,es,
                    families((factor,factor,2 if kind=='cycle' else 1)),
                    edge_count=n,length_ratio_exact=str(Q(max(lengths))/Q(min(lengths))),
                    global_coordinate='increasing chain index, reversed on odd edges')
    for kind in ['star','pumpkin']:
        for m in [8,32]:
            add(f'{kind}_{m}',kind,[edge(j,0,j+1 if kind=='star' else 1,1) for j in range(m)],
                reference_equal(kind,m),degree_or_parallel_count=m)
    for label,delta in [('equal',0.),('delta_1em6',1e-6),('delta_1em9',1e-9),('delta_1em12',1e-12)]:
        L=1.+delta;lengths=[Q(1),Q(L)]
        add('flower_'+label,'flower',[edge(0,0,0,1),edge(1,0,0,L)],
            families(*[(2/x,2/x,1) for x in lengths+[sum(lengths)]]),
            requested_delta=delta,actual_second_length_exact=str(Q(L)))
    for n in [4,16]:
        # Dyadic subdivisions preserve tail=1 and circumference=2 exactly.
        es=[edge(j,j,j+1,1/n) for j in range(n)]
        for j in range(n):
            a,b=(n if j==0 else n+j),(n if j==n-1 else n+j+1)
            es.append(edge(n+j,b if j%2 else a,a if j%2 else b,2/n))
        add(f'tadpole_subdivided_{n}','tadpole_subdivided',es,reference_equal('tadpole'),
            tail_edge_ids=[f'e{j}' for j in range(n)],loop_edge_ids=[f'e{n+j}' for j in range(n)])
    for n in [8,16,32]:
        es=[]
        def append(a,b,L):es.append(edge(len(es),a,b,L))
        for j in range(n):append(j,(j+1)%n,.5+(j%5)/8)
        for j in range(0,n,4):append(j,j,math.sqrt(2)*(1+(j%3)/4))
        for j in range(0,n,2):append(j,(j+1)%n,math.sqrt(3)/(1+j%4))
        for j in range(0,n,8):append(j,(j+3)%n,.75)
        add(f'mixed_{n}','mixed',es,None,reference_kind='separately assembled consistent-mass P1 FEM; diagnostic only',vertices=n)
    a=[edge(j,0,j+1,1) for j in range(3)]+[edge(3,10,10,2)]
    add('disconnected_star_circle','disconnected',a,reference_equal('star')+families((Q(1),Q(1),2)),expected_components=2)
    a=[edge(j,0,1,1) for j in range(3)]+[edge(3,10,11,1),edge(4,11,11,2)]
    add('disconnected_pumpkin_tadpole','disconnected',a,reference_equal('pumpkin')+reference_equal('tadpole'),expected_components=2)
    return cases

def build():
    cases=make_cases();bands=dict(low=12.25,high=48.25)
    spatial=[]
    for c in cases:
        for band,factor in bands.items():
            K=float(factor*math.pi/float(Q(c['total_length_exact'])))
            spatial.append(dict(id=c['id']+'__'+band,case=c['id'],band=band,cutoff=K,cutoff_exact=str(Q(K)),realization='base'))
    invariance=['star_3','pumpkin_3','tadpole','path_16_ratio_2p40','cycle_16_ratio_2p40','flower_delta_1em9','mixed_16','disconnected_star_circle']
    for name in invariance:
        c=next(x for x in cases if x['id']==name)
        transformed=[dict(e,start=e['end'],end=e['start']) for e in reversed(c['edges'])]
        c['orientation_variant']=transformed
        base=next(p for p in spatial if p['case']==name and p['band']=='low')
        spatial.append(dict(base,id=name+'__low__reversed',realization='all_coordinates_reversed_and_edge_order_reversed'))
    sentinels=['star_3','pumpkin_3','tadpole','path_64_ratio_2p40','flower_delta_1em9','mixed_16']
    wave=[dict(id=f'{c}__{band}__{data}__T{T}',case=c,band=band,data=data,horizon=T)
          for c in sentinels for band in bands for data in ['bump','rough_trig'] for T in [1,100]]
    timing=[dict(case=c,band=band,data='bump',horizon=1) for c in sentinels for band in bands]
    return dict(version=1,date='2026-11-18',execution_status='not_started',
        cases=cases,spatial_tasks=spatial,wave_tasks=wave,timing_tasks=timing,
        methods=['phase_count','rcond_10','rcond_100'],
        settings=dict(frequency_tolerance_times_graph_scale='2e-10',recovery_tolerance='1e-8',
                      max_discovery_evaluations=20000,max_coverage_cells=4096,max_coverage_refinements=5,
                      cluster_gap_scaled='1e-5',baseline_rcond_acceptance='1e-10',baseline_rank_tolerance='1e-9',
                      baseline_scan_steps='pi/(10*total_length), pi/(100*total_length)',
                      precision_policy='existing automatic local 60-decimal recovery; no silent rescue',
                      max_taylor_terms=256,taylor_tolerance='1e-42',raw_span_bound_target='1e-8',
                      wave_atol='1e-12',wave_rtol='1e-8',wall_seconds_per_method_attempt=120,
                      timing_warmups=1,timing_repetitions=3,parallel_solver_processes=1),
        inputs=dict(bump=dict(displacement='on each edge: (x/L)^2*(1-x/L)^2',velocity='zero'),
                    rough_trig=dict(displacement='on edge index j: (-1)^j*cos(k*x), k=binary64(pi/L)',
                                    velocity='on edge index j: constant (-1)^j/(j+1)',
                                    index='canonical edge index fixed before any orientation/permutation transform')))

def validate(s):
    assert len(s['cases'])==36 and len(s['spatial_tasks'])==80 and len(s['wave_tasks'])==48 and len(s['timing_tasks'])==12
    ids=[c['id'] for c in s['cases']];assert len(set(ids))==len(ids)
    for c in s['cases']:
        es=c['edges'];assert len({e['id'] for e in es})==len(es)
        assert all(math.isfinite(e['length']) and e['length']>0 and Q(e['length'])==Q(e['length_exact']) for e in es)
        assert sum((Q(e['length_exact']) for e in es),Q(0))==Q(c['total_length_exact'])
        vertices={e[k] for e in es for k in ['start','end']}
        unseen=set(vertices);components=0
        while unseen:
            pending=[unseen.pop()];components+=1
            while pending:
                v=pending.pop()
                for e in es:
                    if v in (e['start'],e['end']):
                        for u in (e['start'],e['end']):
                            if u in unseen:unseen.remove(u);pending.append(u)
        assert components==c['metadata'].get('expected_components',1)
        if c['family'] in ['path','cycle']:
            degrees={v:sum((e['start']==v)+(e['end']==v) for e in es) for v in vertices}
            assert sorted(degrees.values())==([1,1]+[2]*(len(vertices)-2) if c['family']=='path' else [2]*len(vertices))
        if c['family']=='tadpole_subdivided':
            assert sum(Q(e['length_exact']) for e in es if e['id'] in c['metadata']['tail_edge_ids'])==1
            assert sum(Q(e['length_exact']) for e in es if e['id'] in c['metadata']['loop_edge_ids'])==2
        if c['reference_frequency_families'] is not None:
            assert all(Q(r['first_pi_factor'])>0 and Q(r['step_pi_factor'])>0 and r['multiplicity']>0 for r in c['reference_frequency_families'])
        if 'orientation_variant' in c:
            original={e['id']:e for e in es}
            for e in c['orientation_variant']:
                old=original[e['id']];assert (e['start'],e['end'],e['length_exact'])==(old['end'],old['start'],old['length_exact'])
    for tasks in [s['spatial_tasks'],s['wave_tasks'],s['timing_tasks']]:assert all(p['case'] in ids for p in tasks)
    for p in s['spatial_tasks']:assert math.isfinite(p['cutoff']) and Q(p['cutoff'])==Q(p['cutoff_exact'])
    assert s['execution_status']=='not_started'

def main():
    study=build();validate(study)
    path=OUT/'study_manifest.json'
    serialized=json.dumps(study,sort_keys=True,indent=2)+'\n'
    if path.exists() and path.read_text()!=serialized:
        raise SystemExit('Refusing to overwrite a different frozen manifest. Create an explicit versioned amendment.')
    path.write_text(serialized)
    counts=dict(base_graphs=36,analytic_reference_graphs=sum(c['reference_frequency_families'] is not None for c in study['cases']),
                mixed_fem_reference_graphs=3,spatial_points_per_method=80,wave_points_per_method=48,timing_points_per_method=12,
                methods=3,spatial_attempts=240,wave_attempts=144,timing_attempts_including_warmups=144,
                status='predeclared; no solver or benchmark execution',solver_imported=False)
    (OUT/'preparation_checks.json').write_text(json.dumps(counts,indent=2)+'\n')
    print(json.dumps(counts,indent=2))

if __name__=='__main__':main()
