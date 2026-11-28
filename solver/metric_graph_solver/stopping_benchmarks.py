"""Rerun: python -m metric_graph_solver.stopping_benchmarks."""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys
import time

import numpy as np
from scipy.special import zeta

from .validated import EdgeData,solve_wave_verified
from .benchmarks import case,quadrature_grid
from .assurance_benchmarks import draft_reference


def draft_data(name,graph):
    if name=='tadpole':
        return {'e0':EdgeData(cosine=((1,np.pi),(2,np.pi/2))),
                'e1':EdgeData(cosine=((-1,np.pi),),sine=((1,np.pi),(-1,np.pi/2)))}
    if name=='star':
        return {e.id:EdgeData(cosine=((1,np.pi),),sine=(([1,-1,0][j],np.pi/2),)) for j,e in enumerate(graph.edges)}
    return {e.id:EdgeData(polynomial=(1,),cosine=((1,np.pi),),
                          sine=(([1,-1,0][j],np.pi),([1,1,-2][j],2*np.pi))) for j,e in enumerate(graph.edges)}


def serialize_model(verified):
    spectrum=verified.original.spectrum
    return dict(edge_ids=[e.id for e in spectrum.graph.edges],
                attachments=[[repr(e.start),repr(e.end)] for e in spectrum.graph.edges],
                lengths_exact=[str(F(e.length)) for e in spectrum.graph.edges],
                frequencies_exact=[str(k) for k in verified.frequencies],
                displacement_coefficients_exact=[str(a) for a in verified.displacement_coefficients],
                velocity_coefficients_exact=[str(a) for a in verified.velocity_coefficients],
                positive_sine_cosine_coefficients_exact=[[[str(F(float(a))) for a in row] for row in b.coefficients] for b in spectrum.blocks],
                zero_edge_values_exact=[[str(F(float(a))) for a in spectrum.basis(e.id,0.)[:len(spectrum.graph.components)]]
                                       for e in spectrum.graph.edges],
                vertex_targets=verified.vertex_targets,
                point_enclosures=[dict(edge=e.id,x_exact=str(F(e.length)/2),time_exact='1',
                                       reconstruction=verified.evaluate_interval(e.id,F(e.length)/2,1.).report())
                                  for e in spectrum.graph.edges])


def serialize_data(data):
    return {edge:dict(polynomial=[str(a) for a in datum.polynomial],
                      sine=[[str(a),str(k)] for a,k in datum.sine],
                      cosine=[[str(a),str(k)] for a,k in datum.cosine]) for edge,datum in data.items()}


def main():
    started=time.perf_counter()
    root=Path(__file__).resolve().parents[1]
    finite=[]
    for name in ('star','pumpkin','tadpole'):
        graph,_=case(name)
        f=draft_data(name,graph)
        g={e.id:EdgeData() for e in graph.edges}
        result=solve_wave_verified(graph,f,g,[3.25*np.pi],10.,atol=1e-12,rtol=1e-8)
        observed={}
        for t in [0.,.37,1.,10.]:
            error=0.
            for e,x,weights in quadrature_grid(graph,64):
                error+=sum(weights*abs(result.solution.evaluate(e.id,x,t)-draft_reference(name,e.id,x,t))**2)
            observed[str(t)]=float(np.sqrt(error))
        finite.append(dict(graph=name,status=result.status,history=result.history,model=serialize_model(result.solution),
                           input_data=dict(displacement=serialize_data(f),velocity=serialize_data(g)),
                           observed_absolute_L2_errors_against_draft=observed,
                           reference_caveat="certificate uses exact input-float frequencies; true-pi draft data representation error not included"))
        print(name,result.status,'bound',result.solution.certificate['uniform_graph_L2_bound_display'],flush=True)
    graph,_=case('star')
    f={e.id:EdgeData(polynomial=(F(1,90),0,F(-1,12),F(1,12),F(-1,48))) for e in graph.edges}
    g={e.id:EdgeData() for e in graph.edges}
    adaptive=solve_wave_verified(graph,f,g,[3.25*np.pi,6.25*np.pi,12.25*np.pi],1.,atol=1e-5)
    exhausted=solve_wave_verified(graph,f,g,[3.25*np.pi],1.,atol=1e-8)
    reference=float(np.sqrt(1.5*zeta(8,7))/np.pi**4)
    infinite=dict(status=adaptive.status,history=adaptive.history,
                  input_data=dict(displacement=serialize_data(f),velocity=serialize_data(g)),
                  analytical_initial_tail_after_six_common_modes=reference,
                  model=serialize_model(adaptive.solution),
                  insufficient_schedule=dict(status=exhausted.status,history=exhausted.history))
    print('Infinite series',adaptive.status,'history',[(h['positive_modes'],h['uniform_graph_L2_bound_display']) for h in adaptive.history],flush=True)
    report=dict(status='residual-based verified wave stopping for explicit real expressions',
                environment=dict(python=sys.version,numpy=np.__version__,scipy=__import__('scipy').__version__,mpmath=__import__('mpmath').__version__),
                implementation_sha256={name:hashlib.sha256((root/'metric_graph_solver'/name).read_bytes()).hexdigest()
                     for name in ('core.py','coverage.py','validated.py','stopping_benchmarks.py')},
                draft_sha256=hashlib.sha256((root/'outputs/star_tadpole_pumpkin_draft_v6/main.tex').read_bytes()).hexdigest(),
                finite_examples=finite,infinite_series=infinite,elapsed_seconds=time.perf_counter()-started,
                scope=['fixed scalar Kirchhoff-Neumann operator and exact specified real polynomial/trig data',
                       'bound is uniform graph-L2 over declared time horizon for the lifted mathematical reconstruction',
                       'not a pointwise true-solution error certificate or a guarantee for arbitrary callables',
                       'not formal verification or independent external audit of implementation',
                       'no general-reliability or superiority claim over Brio'])
    destination=root/'outputs/solver_milestone_3'
    destination.mkdir(parents=True,exist_ok=True)
    (destination/'stopping_results.json').write_text(json.dumps(report,indent=2)+'\n')
    if any(r['status']!='requested_accuracy_established' for r in finite) or adaptive.status!='requested_accuracy_established' or exhausted.status!='schedule_exhausted_accuracy_not_established':
        raise SystemExit(1)


if __name__=='__main__':
    main()
