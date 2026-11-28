"""Topology, conditioning, spectral assurance and time-horizon experiments.

Run: python -m metric_graph_solver.stress_benchmarks
"""
from dataclasses import dataclass
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import shutil
import time

import mpmath
import numpy as np

from . import Edge,Graph,EdgeData,ResolutionError,discover,wave,project,verify_wave,certify_spatial,solve_wave_verified
from .validated import Integrals
from .benchmarks import quadrature_grid


@dataclass
class Case:
    name: str
    graph: Graph
    cutoff: float
    kind: str
    offsets: tuple=()
    reversed: tuple=()


def path_case(name,lengths,cycle=False):
    edges=[];offsets=[];reversed_edges=[];offset=F(0)
    for j,L in enumerate(lengths):
        a,b=j,((j+1)%len(lengths) if cycle else j+1)
        reverse=bool(j%2)
        edges.append(Edge(f'e{j}',b if reverse else a,a if reverse else b,L))
        offsets.append(offset);reversed_edges.append(reverse);offset+=F(float(L))
    graph=Graph(edges)
    return Case(name,graph,(6.5 if cycle else 3.25)*np.pi/float(offset),
                'cycle' if cycle else 'path',tuple(offsets),tuple(reversed_edges))


def cases():
    flower=lambda name,L:Case(name,Graph([Edge('e0',0,0,1.),Edge('e1',0,0,L)]),3.25*np.pi/max(1.,L),'flower')
    return [path_case('path_regular',[.2,.3,.5]),
            path_case('path_ratio_1e6',[1e-6,.3,2.,.02]),
            path_case('path_ratio_1e12',[1e-12,.3,2.,.02]),
            path_case('cycle_unequal',[.7,np.sqrt(2),.2],True),
            flower('flower_unequal',np.sqrt(2)),flower('flower_close',1+1e-9),flower('flower_equal',1.),
            Case('mixed_loops_parallel_tail',Graph([Edge('e0',0,1,.8),Edge('e1',1,1,np.sqrt(2)),
                 Edge('e2',1,2,.7),Edge('e3',1,2,1.1),Edge('e4',2,2,.4),
                 Edge('e5',2,3,.6),Edge('e6',3,3,1.3)]),3.25*np.pi/np.sqrt(2),'mixed')]


def reference_modes(case):
    """Analytical frequencies as exact rational multiples of pi, plus shapes.

    No trial matrix, SVD or discovery result enters these references. Two-loop
    flower families are derived explicitly in the milestone-4 proof.
    """
    if case.kind=='mixed':
        return None
    graph=case.graph;lengths=[F(e.length) for e in graph.edges];total=sum(lengths,F(0))
    pi=Integrals().pi();cutoff=F(case.cutoff)
    modes=[]
    def family(factor,shape):
        n=1
        while True:
            f=factor*n;k=pi*f
            if k.lo>=cutoff:
                break
            if k.hi>=cutoff:
                raise ResolutionError('Analytical reference cutoff cannot be separated')
            modes.append(dict(factor=f,shape=shape(n,float(f)*np.pi)))
            n+=1
    if case.kind in ('path','cycle'):
        def coordinate(edge,x):
            j=int(edge[1:]);return float(case.offsets[j])+(float(lengths[j])-x if case.reversed[j] else x)
        family((2 if case.kind=='cycle' else 1)/total,
               lambda n,k:lambda edge,x:np.sqrt(2/float(total))*np.cos(k*coordinate(edge,x)))
        if case.kind=='cycle':
            family(2/total,lambda n,k:lambda edge,x:np.sqrt(2/float(total))*np.sin(k*coordinate(edge,x)))
    else:
        for j,L in enumerate(lengths):
            family(2/L,lambda n,k,j=j,L=L:lambda edge,x:np.sqrt(2/float(L))*np.sin(k*x) if int(edge[1:])==j else 0.)
        family(2/total,lambda n,k:lambda edge,x:
               np.sqrt(2/float(total))*(-1 if n%2 and edge=='e0' else 1)*np.cos(k*(x-float(lengths[int(edge[1:])])/2)))
    return sorted(modes,key=lambda row:row['factor'])


def check_reference_enclosures(case,spectrum,assurance):
    reference=reference_modes(case)
    if reference is None:
        return dict(status='no independent analytical spectrum; count/residual enclosures only')
    if len(reference)!=spectrum.count_estimate:
        raise AssertionError('Analytical spectrum dimension mismatch')
    pi=Integrals().pi()
    errors=[];enclosed=0
    for group in assurance['groups']:
        a,b=map(F,group['frequency_group_boundary_exact'])
        exact=[mode for mode in reference if (pi*mode['factor']).lo>a and (pi*mode['factor']).hi<b]
        if len(exact)!=group['dimension']:
            raise AssertionError('Analytical group dimension mismatch')
        if group['status']=='spatial_group_enclosed':
            lo,hi=map(F,group['eigenvalue_enclosure_exact'])
            for mode in exact:
                k=pi*mode['factor'];lam=k*k
                if not lo<=lam.lo<=lam.hi<=hi:
                    raise AssertionError('Spatial enclosure fails an analytical eigenvalue')
            enclosed+=len(exact)
    computed=spectrum.frequencies[len(case.graph.components):]
    errors=[abs(k-float(mode['factor'])*np.pi) for k,mode in zip(computed,reference)]
    # Whole-function-space comparison using independent weighted quadrature.
    subspace=[];grid=quadrature_grid(case.graph,96)
    for group in assurance['groups']:
        a,b=map(F,group['frequency_group_boundary_exact'])
        matched=[r for r in reference if (pi*r['factor']).lo>a and (pi*r['factor']).hi<b]
        indices=group['mode_indices']
        if len(matched)==len(indices):
            B=[];E=[]
            for edge,x,w in grid:
                B.append(np.sqrt(w[:,None])*spectrum.basis(edge.id,x)[:,indices])
                E.append(np.sqrt(w[:,None])*np.array([[r['shape'](edge.id,y) for r in matched] for y in x]))
            QB=np.linalg.qr(np.concatenate(B),mode='reduced')[0]
            QE=np.linalg.qr(np.concatenate(E),mode='reduced')[0]
            subspace.append(float(np.linalg.norm(QB-QE@(QE.T@QB),2)))
    return dict(status='analytical checks passed',positive_modes=len(reference),
                eigenvalues_checked_in_rational_enclosures=enclosed,
                max_frequency_absolute_error=max(errors,default=0.),
                measured_raw_function_subspace_residual=max(subspace,default=None),
                reference_scope='frequency bounds use rational pi enclosure; sampled subspace norms are quadrature estimates')


def path_mode_data(case):
    total=sum((F(e.length) for e in case.graph.edges),F(0));k=np.pi/float(total);data={}
    for j,edge in enumerate(case.graph.edges):
        origin=float(case.offsets[j])+(edge.length if case.reversed[j] else 0.)
        direction=-1 if case.reversed[j] else 1
        data[edge.id]=EdgeData(cosine=((np.cos(k*origin),k),),sine=((-direction*np.sin(k*origin),k),))
    return data


def bump_data(graph):
    result={}
    for j,e in enumerate(graph.edges):
        L=F(e.length);a=F(j+1,len(graph.edges))
        result[e.id]=EdgeData(polynomial=(1,0,a/L**2,-2*a/L**3,a/L**4))
    return result


def fem_crosscheck(case,spectrum):
    """Independent float consistent-mass assembly; a cross-check, not enclosure proof."""
    from scipy.linalg import eigh
    graph=case.graph;vertices={v:j for j,v in enumerate(graph.endpoints)};cells=[];node=len(vertices)
    for e in graph.edges:
        n=max(2,int(np.ceil(24*e.length/graph.scale)))
        points=[vertices[e.start]]+list(range(node,node+n-1))+[vertices[e.end]];node+=n-1
        cells.extend((a,b,e.length/n) for a,b in zip(points[:-1],points[1:]))
    K=np.zeros((node,node));M=np.zeros_like(K)
    for a,b,h in cells:
        ix=np.ix_([a,b],[a,b]);K[ix]+=np.array([[1.,-1.],[-1.,1.]])/h;M[ix]+=h*np.array([[2.,1.],[1.,2.]])/6
    values=eigh(K,M,eigvals_only=True)[len(graph.components):]
    h=max(c[2] for c in cells);lower=values/(1+(h/np.pi)**2*values)
    exact=spectrum.frequencies[len(graph.components):]**2
    n=len(exact)
    passed=bool(np.all(exact>=lower[:n]-1e-8) and np.all(exact<=values[:n]+1e-8))
    if not passed:raise AssertionError('Independent FEM bracket cross-check failed')
    return dict(status='independent floating FEM cross-check passed',degrees_of_freedom=node,
                limitation='evaluated intervals include no floating eigensolver certification')


def main():
    root=Path(__file__).resolve().parents[1];reports=[]
    for case in cases():
        begin=time.perf_counter();timings={}
        row=dict(name=case.name,kind=case.kind,cutoff=case.cutoff,
                 edges=[dict(id=e.id,start=e.start,end=e.end,length=e.length) for e in case.graph.edges])
        try:
            t=time.perf_counter();s=discover(case.graph,case.cutoff,coverage_options=dict(max_cells=768,max_refinements=2))
            timings['discovery_including_band_count']=time.perf_counter()-t
            t=time.perf_counter();a=certify_spatial(s,coverage_options=dict(max_cells=512,max_refinements=2))
            timings['spatial_assurance']=time.perf_counter()-t
            row.update(spectrum=s.report(),spatial=a,reference=check_reference_enclosures(case,s,a))
            if case.kind=='mixed':
                t=time.perf_counter();row['independent_fem']=fem_crosscheck(case,s);timings['independent_fem']=time.perf_counter()-t
            data=path_mode_data(case) if case.kind=='path' else bump_data(case.graph)
            zero={e.id:EdgeData() for e in case.graph.edges}
            t=time.perf_counter();candidate=wave(s,data,zero);timings['projection']=time.perf_counter()-t
            t=time.perf_counter();v=verify_wave(candidate,data,zero,1.,atol=1e-8 if case.kind=='path' else 1e-2)
            timings['wave_verification']=time.perf_counter()-t
            row.update(wave=v.certificate,status='completed bounded experiment')
            row['final_wave_status']=v.certificate['status']
            row['final_wave_bound']=v.certificate['uniform_graph_L2_bound_display']
            if v.certificate['status']!='requested_accuracy_established':
                t=time.perf_counter()
                refined=solve_wave_verified(case.graph,data,zero,
                    [case.cutoff*6.25/3.25,case.cutoff*12.25/3.25],1.,atol=1e-2,
                    discovery_options=dict(coverage_options=dict(max_cells=768,max_refinements=2)))
                timings['wave_refinement']=time.perf_counter()-t
                row['wave_refinement']=dict(status=refined.status,history=refined.history,
                    scope='new wave band gets a whole-band count and full wave bound; base-band group enclosures above do not cover added groups')
                row['final_wave_status']=refined.status
                if refined.solution is not None:
                    row['final_wave_bound']=refined.solution.certificate['uniform_graph_L2_bound_display']
        except ResolutionError as exc:
            row.update(status='unresolved',reason=str(exc))
        timings['total']=time.perf_counter()-begin;row['seconds']=timings;reports.append(row)
        print(case.name,row['status'],row.get('spatial',{}).get('status'),row.get('final_wave_status'),flush=True)
    # Horizon study: keep the same computed spatial data and vary only T.
    graph=Graph([Edge('e0',0,1,1.)]);f={'e0':EdgeData(cosine=((1,np.pi),))};g={'e0':EdgeData()}
    t=time.perf_counter();candidate=wave(discover(graph,3.25*np.pi),f,g);setup=time.perf_counter()-t
    horizons=[]
    for T in [1.37,100.37,1000.37,1000000.37]:
        t=time.perf_counter();v=verify_wave(candidate,f,g,T,atol=1e-8)
        point=v.evaluate_interval('e0',F(3,10),T)
        # Independent exact interval-wave formula: even reflection then period 2.
        mp=mpmath.mp.clone();mp.dps=80;k=mp.mpf(float(np.pi))
        def reflected(y):
            y=y%2
            if y>1:y=2-y
            return mp.cos(k*mp.mpf(y.numerator)/y.denominator)
        error=0.
        for edge,x,w in quadrature_grid(graph,64):
            truth=np.array([float((reflected(F(float(y))+F(T))+reflected(F(float(y))-F(T)))/2) for y in x])
            error+=sum(w*abs(v.evaluate(edge.id,x,T)-truth)**2)
        horizons.append(dict(horizon=T,certificate=v.certificate,point_enclosure=point.report(),
                             measured_absolute_L2_error=float(np.sqrt(error)),seconds=time.perf_counter()-t))
        print('horizon',T,v.certificate['status'],v.certificate['uniform_graph_L2_bound_display'],flush=True)
    # Isolate the endpoint-target policy effect using the same numerical modes.
    case=next(c for c in cases() if c.name=='path_ratio_1e12');s=discover(case.graph,case.cutoff)
    f=path_mode_data(case);g={e.id:EdgeData() for e in case.graph.edges};candidate=wave(s,f,g)
    policy={}
    for name in ['mean','length_aware']:
        t=time.perf_counter();v=verify_wave(candidate,f,g,1.,atol=1e-8,vertex_policy=name)
        policy[name]=dict(certificate=v.certificate,seconds=time.perf_counter()-t)
    # A small internal timing diagnostic, never a comparison with Brio.
    graph=Graph([Edge('e0',0,1,1.)]);s=discover(graph,24.25*np.pi);f={'e0':EdgeData(cosine=((1,24*np.pi),))}
    t=time.perf_counter();project(s,f);projection_seconds=time.perf_counter()-t
    report=dict(cases=reports,horizons=horizons,horizon_setup_seconds=setup,paired_vertex_policy=policy,
        projection_diagnostic=dict(positive_modes=s.count_estimate,seconds=projection_seconds,
              scope='single-run internal diagnostic; historical run differs in code and order, not a formal speedup study'),
        environment=dict(python=__import__('sys').version,numpy=np.__version__,scipy=__import__('scipy').__version__,mpmath=mpmath.__version__),
        implementation_sha256={name:hashlib.sha256((root/'metric_graph_solver'/name).read_bytes()).hexdigest()
            for name in ['core.py','validated.py','spatial_assurance.py','stress_benchmarks.py']},
        limitations=['topology/data test suite is finite','group enclosures do not prove exact degeneracy',
                     'all proof/code need independent review','no matched Brio comparison yet'])
    destination=root/'outputs/solver_milestone_4';destination.mkdir(exist_ok=True)
    # Preserve the runnable sources, not just hashes of files that may change.
    snapshot=destination/'source_snapshot';manifest={}
    sources=list((root/'metric_graph_solver').glob('*.py'))+list((root/'tests').glob('*.py'))
    sources+=[root/'metric_graph_solver/requirements.txt',root/'outputs/star_tadpole_pumpkin_draft_v6/main.tex',
              root/'metric_graph_solver/README.md',root/'tests/README.md',
              root/'outputs/alternative_routes/Phase Count - Working Derivation.md',
              root/'outputs/alternative_routes/FEM Eigenvalue Bounds - Working Derivation.md',
              root/'outputs/solver_milestone_2/Mathematical Assurance.md',
              root/'outputs/solver_milestone_3/Residual Bound and Stopping Proof.md',
              root/'outputs/solver_milestone_4/Spatial Enclosure Proof and Stress Notes.md']
    for source in sources:
        target=snapshot/source.relative_to(root);target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(source,target)
        manifest[str(target.relative_to(snapshot))]=hashlib.sha256(target.read_bytes()).hexdigest()
    manifest_text=json.dumps(manifest,indent=2,sort_keys=True)+'\n'
    (snapshot/'manifest.json').write_text(manifest_text)
    report['source_snapshot']='source_snapshot'
    report['snapshot_manifest_sha256']=hashlib.sha256(manifest_text.encode()).hexdigest()
    (destination/'stress_results.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    main()
