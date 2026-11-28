"""Draft-derived checks, close-mode assurance and infinite-tail validation.

Run: python -m metric_graph_solver.assurance_benchmarks
"""
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from scipy.special import zeta

from .core import Edge,Graph,discover,wave,poisson
from .coverage import check_coverage,certify_band_count
from .errors import audit_projection,wave_tail_bound,wave_error_budget,poisson_tail_bound
from .benchmarks import case,quadrature_grid


def draft_reference(name,edge,x,t):
    """Manually transcribed equations, independent of the solver's basis.

    L=1. See the recorded labels/source digest. These are not parsed from TeX:
    changes to the manuscript require review of the corresponding test formulas.
    """
    j=int(edge[1:])
    if name=='star':
        return np.cos(np.pi*x)*np.cos(np.pi*t)+[1,-1,0][j]*np.sin(np.pi*x/2)*np.cos(np.pi*t/2)
    if name=='pumpkin':
        return 1+np.cos(np.pi*t)*(np.cos(np.pi*x)+[1,-1,0][j]*np.sin(np.pi*x))+np.cos(2*np.pi*t)*[1,1,-2][j]*np.sin(2*np.pi*x)
    if name=='tadpole':
        if j==0:
            return np.cos(np.pi*x)*np.cos(np.pi*t)+2*np.cos(np.pi*x/2)*np.cos(np.pi*t/2)
        return (np.cos(np.pi*(x-1))+np.sin(np.pi*x))*np.cos(np.pi*t)-np.cos(np.pi*(x-1)/2)*np.cos(np.pi*t/2)
    raise ValueError(name)


def validate_draft(name):
    graph,_=case(name)
    spectrum=discover(graph,3.25*np.pi)
    coverage=check_coverage(spectrum,max_cells=512,max_refinements=2)
    data={e.id:lambda x,e=e:draft_reference(name,e.id,x,0.) for e in graph.edges}
    zero={e.id:lambda x:0. for e in graph.edges}
    solution=wave(spectrum,data,zero)
    grid=quadrature_grid(graph)
    expected_norm2={'star':2.5,'pumpkin':8.5,'tadpole':5.5}[name]
    expected_energy={'star':7*np.pi**2/8,'pumpkin':29*np.pi**2/4,'tadpole':13*np.pi**2/8}[name]
    error_by_time={}
    energy_errors=[]
    max_continuity,max_flux=0.,0.
    for t in (0.,.37,1.,10.):
        error,norm,energy=0.,0.,0.
        for e,x,weights in grid:
            truth=draft_reference(name,e.id,x,t)
            values=solution.evaluate(e.id,x,t)
            error+=sum(weights*abs(values-truth)**2)
            norm+=sum(weights*abs(truth)**2)
            dx=spectrum.basis(e.id,x,derivative=1)@solution.amplitudes(t)
            dt=solution.evaluate_velocity(e.id,x,t)
            energy+=.5*sum(weights*(abs(dx)**2+abs(dt)**2))
        error_by_time[str(t)]=float(np.sqrt(error/norm))
        energy_errors.append(float(abs(energy-expected_energy)/expected_energy))
        for endpoints in graph.endpoints.values():
            values,fluxes=[],[]
            for j,end in endpoints:
                e=graph.edges[j]
                x=e.length if end else 0.
                values.append(solution.evaluate(e.id,x,t))
                fluxes.append(((-1 if end else 1)*spectrum.basis(e.id,x,derivative=1))@solution.amplitudes(t))
            max_continuity=max(max_continuity,float(max(abs(v-values[0]) for v in values)))
            max_flux=max(max_flux,float(abs(sum(fluxes))))
    norm2=sum(sum(w*abs(draft_reference(name,e.id,x,0.))**2) for e,x,w in grid)
    # Numerical repeated eigenspaces can rotate. Compare block squared norms,
    # which are invariant, rather than comparing individual coefficient signs.
    expected_blocks={'star':{.5:1.,1.:1.5},'pumpkin':{1.:2.5,2.:3.},'tadpole':{.5:3.,1.:2.5}}[name]
    offset=len(graph.components)
    block_errors=[]
    for b in spectrum.blocks:
        expected=expected_blocks.get(round(b.k/np.pi,8),0.)
        block_errors.append(abs(float(np.linalg.norm(solution.displacement.values[offset:offset+b.size])**2)-expected))
        offset+=b.size
    zero_expected=3. if name=='pumpkin' else 0.
    coefficient_error=max(block_errors+[abs(float(abs(solution.displacement.values[0])**2)-zero_expected)])
    return dict(graph=name,coverage=coverage,
                wave_relative_graph_L2_errors=error_by_time,
                initial_norm_squared_error=float(abs(norm2-expected_norm2)),
                max_relative_energy_error=max(energy_errors),
                max_coefficient_block_squared_norm_error=coefficient_error,
                max_continuity_residual=max_continuity,max_outgoing_flux_residual=max_flux,
                passed=max(error_by_time.values())<1e-8 and coefficient_error<1e-9 and
                       max(energy_errors)<1e-9 and max_flux<1e-8 and max_continuity<1e-8)


def infinite_series_validation(N):
    graph,_=case('star')
    def periodic(x):
        y=np.mod(x,2.)
        return np.pi**4*(1/90-y*y/12+y**3/12-y**4/48)
    # This common edge field equals sum cos(n*pi*x)/n**4, including infinitely
    # many positive modes. Its operator-domain conditions hold at both ends.
    data={e.id:lambda x:periodic(x) for e in graph.edges}
    zeros={e.id:lambda x:0. for e in graph.edges}
    spectrum=discover(graph,(N+.25)*np.pi)
    solution=wave(spectrum,data,zeros)
    elliptic=poisson(spectrum,data)
    audit=audit_projection(spectrum,data,solution.displacement)
    wave_errors,poisson_error={},0.
    for t in (0.,.37,1.):
        error=0.
        for e,x,weights in quadrature_grid(graph,192):
            truth=(periodic(x+t)+periodic(x-t))/2
            error+=sum(weights*abs(solution.evaluate(e.id,x,t)-truth)**2)
        wave_errors[str(t)]=float(np.sqrt(error))
    for e,x,weights in quadrature_grid(graph,192):
        truth=np.pi**4*(1/945-x*x/180+x**4/144-x**5/240+x**6/1440)
        poisson_error+=sum(weights*abs(elliptic.evaluate(e.id,x)-truth)**2)
    exact_tail=float(np.sqrt(1.5*zeta(8,N+1)))
    poisson_exact_tail=float(np.sqrt(1.5/np.pi**4*zeta(12,N+1)))
    # Genuine norm uppers, rather than a possibly downward-rounded exact norm:
    # pi<22/7 and sqrt(60)>7 give ||A F||<14. Integral test gives ||F||<2.
    bound=wave_tail_bound(spectrum.cutoff,1.,14.,0.,displacement_order=2)
    return dict(common_cosine_modes_retained=N,positive_directions=spectrum.count_estimate,
                projection_audit=audit,analytic_initial_tail=exact_tail,
                wave_absolute_graph_L2_errors=wave_errors,
                poisson_absolute_graph_L2_error=float(np.sqrt(poisson_error)),
                analytic_poisson_tail=poisson_exact_tail,
                wave_tail_bound=bound,
                poisson_tail_bound=poisson_tail_bound(spectrum.cutoff,2.),
                time_error_budget=wave_error_budget(solution,1.,bound),
                passed=bool(abs(audit['graph_L2_residual']/exact_tail-1)<1e-8 and
                       abs(wave_errors['1.0']/exact_tail-1)<1e-8 and
                       abs(np.sqrt(poisson_error)/poisson_exact_tail-1)<1e-7))


def main():
    start=time.perf_counter()
    root=Path(__file__).resolve().parents[1]
    draft=root/'outputs/star_tadpole_pumpkin_draft_v6/main.tex'
    draft_results=[validate_draft(name) for name in ('star','pumpkin','tadpole')]
    close=[]
    for delta in (1e-6,1e-9,1e-12):
        graph=Graph([Edge(str(j),0,1,1+j*delta) for j in range(3)])
        spectrum=discover(graph,3.25*np.pi)
        close.append(dict(length_perturbation=delta,spectrum=spectrum.report(),
                          global_count=certify_band_count(graph,3.25*np.pi).report()))
    tails=[infinite_series_validation(N) for N in (3,6,12)]
    report=dict(status='independent coverage and error-accounting milestone',
                environment=dict(python=__import__('sys').version,numpy=np.__version__,
                                 scipy=__import__('scipy').__version__,mpmath=__import__('mpmath').__version__),
                implementation_sha256={filename:hashlib.sha256((root/'metric_graph_solver'/filename).read_bytes()).hexdigest()
                    for filename in ('core.py','coverage.py','precision.py','errors.py','assurance_benchmarks.py')},
                draft_source=str(draft),draft_sha256=hashlib.sha256(draft.read_bytes()).hexdigest(),
                draft_equation_labels=['eq:worked-data','eq:worked-solution','eq:tp-worked-f1',
                    'eq:tp-worked-f2','eq:tp-worked-u1','eq:tp-worked-u2','eq:pk-worked-data','eq:pk-worked-wave'],
                draft_checks=draft_results,close_pumpkins=close,infinite_series_checks=tails,
                elapsed_seconds=time.perf_counter()-start,
                limitations=['count proof applies to exact input float graph, not uncertain lengths',
                             'close-cluster exact degeneracy and all computed eigenpair errors not certified',
                             'projection integrals estimated; norm bounds need analytical justification',
                             'no total-error or superiority claim'])
    destination=root/'outputs/solver_milestone_2'
    destination.mkdir(parents=True,exist_ok=True)
    (destination/'assurance_results.json').write_text(json.dumps(report,indent=2)+'\n')
    for r in draft_results:
        print(r['graph'],'draft check',r['passed'],'max wave L2',max(r['wave_relative_graph_L2_errors'].values()))
    for r in tails:
        print('Infinite series N',r['common_cosine_modes_retained'],'tail',r['analytic_initial_tail'],
              'measured',r['projection_audit']['graph_L2_residual'],'passed',r['passed'])
    if not all(r['passed'] for r in draft_results+tails):
        raise SystemExit(1)


if __name__=='__main__':
    main()
