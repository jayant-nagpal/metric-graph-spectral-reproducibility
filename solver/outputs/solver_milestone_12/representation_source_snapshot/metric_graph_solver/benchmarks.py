"""Independent analytic references and an end-to-end, rerunnable validation run.

No analytic frequency or function is passed to discover(). Reference functions
are used afterward as data and for comparison. Run: python -m metric_graph_solver.benchmarks
"""
import json
import math
from pathlib import Path
import time

import numpy as np
from numpy.polynomial.legendre import leggauss

from .core import Edge, Graph, discover, wave, poisson


def case(name, scale=1.):
    """Unit-length references, optionally rescaled by a common positive factor."""
    if name == 'star_plus_circle':
        star, sm = case('star',scale)
        circle, cm = case('circle',scale)
        edges = list(star.edges)+[Edge('c',4,4,2*scale)]
        combined = [(k,lambda e,x,f=f: f(e,x) if e!='c' else 0.) for k,f in sm]+[
            (k,lambda e,x,f=f: f('e0',x) if e=='c' else 0.) for k,f in cm]
        return Graph(edges), sorted(combined,key=lambda m:m[0])
    records = {
        'star': [(0,1,1),(0,2,1),(0,3,1)],
        'pumpkin': [(0,1,1),(0,1,1),(0,1,1)],
        'tadpole': [(0,1,1),(1,1,2)],
        'circle': [(0,0,2)],
    }
    graph = Graph([Edge(f'e{j}',a,b,L*scale) for j,(a,b,L) in enumerate(records[name])])
    total = sum(graph.lengths)
    modes = [(0.,lambda e,x: 1/np.sqrt(total))]
    for n in (1,2,3):
        k = n*np.pi/scale
        if name in ('star','pumpkin'):
            modes.append((k,lambda e,x,k=k: np.sqrt(2/(3*scale))*np.cos(k*x)))
        elif name == 'tadpole':
            modes.extend([
                (k,lambda e,x,k=k: np.sin(k*x)/np.sqrt(scale) if e=='e1' else 0.),
                (k,lambda e,x,k=k: np.sqrt(2/(3*scale))*np.cos(k*(x-(scale if e=='e1' else 0.)))),
            ])
        elif name == 'circle':
            modes.extend([(k,lambda e,x,k=k: np.cos(k*x)/np.sqrt(scale)),
                          (k,lambda e,x,k=k: np.sin(k*x)/np.sqrt(scale))])
        if name == 'pumpkin':
            modes.extend([
                (k,lambda e,x,k=k: np.sin(k*x)*[1,-1,0][int(e[1:])]/np.sqrt(scale)),
                (k,lambda e,x,k=k: np.sin(k*x)*[1,1,-2][int(e[1:])]/np.sqrt(3*scale)),
            ])
    if name in ('star','tadpole'):
        for n in (0,1,2):
            k = (n+.5)*np.pi/scale
            if name == 'star':
                modes.extend([
                    (k,lambda e,x,k=k: np.sin(k*x)*[1,-1,0][int(e[1:])]/np.sqrt(scale)),
                    (k,lambda e,x,k=k: np.sin(k*x)*[1,1,-2][int(e[1:])]/np.sqrt(3*scale)),
                ])
            else:
                modes.append((k,lambda e,x,k=k: (2*np.cos(k*x) if e=='e0' else -np.cos(k*(x-scale)))/np.sqrt(3*scale)))
    return graph, sorted(modes,key=lambda m:m[0])


def quadrature_grid(graph, order=96):
    nodes, weights = leggauss(order)
    return [(e, (nodes+1)*e.length/2, weights*e.length/2) for e in graph.edges]


def validate(name, scale=1., output_directory=None):
    graph, exact = case(name,scale)
    start = time.perf_counter()
    # This is the complete blind search. The exact list is not an input.
    spectrum = discover(graph,3.25*np.pi/scale,frequency_tolerance=2e-10/scale)
    reference_k = np.array([k for k,f in exact])
    if len(reference_k) != len(spectrum.frequencies):
        raise AssertionError('Wrong dimension/count')
    frequency_error = float(max(abs(spectrum.frequencies-reference_k)))
    number = len(exact)
    f = np.array([(-1)**j/(j+1)+.13j/(j+2) for j in range(number)])
    g = np.array([.2*(-1)**j/(j+2)-.07j/(j+1) for j in range(number)])

    def reference(edge,x,t=0.,source=False,mean_zero=False):
        result = 0j
        for j,(k,shape) in enumerate(exact):
            if source:
                amplitude = k*k*f[j]
            elif mean_zero:
                amplitude = f[j] if k else 0.
            else:
                amplitude = f[j]*np.cos(k*t)+g[j]*t*np.sinc(k*t/np.pi)
            result += amplitude*shape(edge,x)
        return result

    displacement = {e.id: lambda x,e=e: reference(e.id,x) for e in graph.edges}
    velocity = {e.id: lambda x,e=e: sum(g[j]*shape(e.id,x) for j,(k,shape) in enumerate(exact)) for e in graph.edges}
    source = {e.id: lambda x,e=e: reference(e.id,x,source=True) for e in graph.edges}
    solution = wave(spectrum,displacement,velocity)
    # Under length rescaling, a normalized source A*f scales as scale**(-2).
    # State its absolute modal compatibility tolerance in those same units.
    compatibility_tolerance = 1e-10/scale**2
    elliptic = poisson(spectrum,source,compatibility_atol=compatibility_tolerance)
    grid = quadrature_grid(graph)
    gram = np.zeros((number,number))
    reference_gram = np.zeros_like(gram)
    for e,x,weights in grid:
        B = spectrum.basis(e.id,x)
        E = np.array([[shape(e.id,y) for k,shape in exact] for y in x])
        gram += B.T@(weights[:,None]*B)
        reference_gram += E.T@(weights[:,None]*E)
    gram_error = float(np.linalg.norm(gram-np.eye(number),2))
    reference_gram_error = float(np.linalg.norm(reference_gram-np.eye(number),2))
    # A projector/subspace comparison, independent of signs and rotations.
    subspace_errors = []
    for block in spectrum.blocks:
        expected = [shape for k,shape in exact if abs(k-block.k)<1e-7/scale]
        if len(expected)!=block.size:
            raise AssertionError('Wrong benchmark eigenspace dimension')
        Bstack, Estack = [], []
        offset = len(graph.components)+sum(b.size for b in spectrum.blocks if b.k<block.k)
        for e,x,weights in grid:
            Bstack.append(np.sqrt(weights[:,None])*spectrum.basis(e.id,x)[:,offset:offset+block.size])
            Estack.append(np.sqrt(weights[:,None])*np.array([[shape(e.id,y) for shape in expected] for y in x]))
        B = np.concatenate(Bstack)
        E = np.concatenate(Estack)
        # Projection residual is stable for angles close to zero; acos is not.
        QE = np.linalg.qr(E,mode='reduced')[0]
        QB = np.linalg.qr(B,mode='reduced')[0]
        subspace_errors.append(float(np.linalg.norm(QB-QE@(QE.T@QB),2)))
    wave_errors = {}
    for t in (0., .37*scale, 2*scale, 10*scale):
        error, norm = 0., 0.
        for e,x,weights in grid:
            truth = np.array([reference(e.id,y,t) for y in x])
            actual = solution.evaluate(e.id,x,t)
            error += np.sum(weights*abs(actual-truth)**2)
            norm += np.sum(weights*abs(truth)**2)
        wave_errors[str(t)] = float(np.sqrt(error/norm))
    error, norm = 0., 0.
    for e,x,weights in grid:
        truth = np.array([reference(e.id,y,mean_zero=True) for y in x])
        error += np.sum(weights*abs(elliptic.evaluate(e.id,x)-truth)**2)
        norm += np.sum(weights*abs(truth)**2)
    elapsed = time.perf_counter()-start
    result = dict(graph=name, length_scale=scale, spectrum=spectrum.report(),
                  max_frequency_absolute_error=frequency_error,
                  max_frequency_error_times_length_scale=frequency_error*scale,
                  independent_graph_gram_error=gram_error,
                  analytic_reference_gram_error=reference_gram_error,
                  max_eigenspace_projection_residual=max(subspace_errors),
                  wave_relative_graph_L2_errors=wave_errors,
                  poisson_relative_graph_L2_error=float(np.sqrt(error/norm)),
                  max_projection_quadrature_error_estimate=float(max(solution.displacement.quadrature_error_estimates)),
                  poisson_compatibility_absolute_modal_tolerance=compatibility_tolerance,
                  elapsed_seconds=elapsed,
                  validation="analytic finite-mode benchmark; integration errors estimated, not certified",
                  target_relative_L2=1e-8)
    result['passed'] = (frequency_error*scale < 1e-8 and gram_error<1e-8 and
                        max(subspace_errors)<1e-8 and max(wave_errors.values())<1e-8 and
                        result['poisson_relative_graph_L2_error']<1e-8 and reference_gram_error<1e-11)
    if output_directory is not None:
        # Save reusable spatial data and actual PDE outputs, not just pass flags.
        # Positive coefficients use rows (A_e0,B_e0,A_e1,B_e1,...).
        payload = dict(frequencies=spectrum.frequencies,
                       edge_ids=np.array([e.id for e in graph.edges]),
                       edge_lengths=graph.lengths,
                       positive_edge_coefficients=np.concatenate([b.coefficients for b in spectrum.blocks],axis=1),
                       zero_edge_values=np.array([spectrum.basis(e.id,0.)[:len(graph.components)] for e in graph.edges]),
                       displacement_projections=solution.displacement.values,
                       velocity_projections=solution.velocity.values,
                       poisson_coefficients=elliptic.coefficients,
                       sample_times=np.array([0.,.37*scale,2*scale,10*scale]))
        for edge in graph.edges:
            x=np.linspace(0.,edge.length,201)
            payload[edge.id+'_x']=x
            payload[edge.id+'_wave']=np.array([solution.evaluate(edge.id,x,t) for t in payload['sample_times']])
            payload[edge.id+'_poisson']=elliptic.evaluate(edge.id,x)
        np.savez_compressed(Path(output_directory)/(name+'.npz'),**payload)
    return result


def main():
    destination = Path(__file__).resolve().parents[1]/'outputs'/'solver_milestone_1'
    destination.mkdir(parents=True,exist_ok=True)
    results = [validate(name,output_directory=destination) for name in ('star','pumpkin','tadpole','circle','star_plus_circle')]
    report = dict(status='experimental finite-band solver benchmark',
                  scope='All retained modes exercised; exact finite-mode input has no omitted tail. Arbitrary data tail remains unbounded.',
                  python=__import__('sys').version, numpy=np.__version__,
                  scipy=__import__('scipy').__version__, results=results)
    (destination/'benchmark_results.json').write_text(json.dumps(report,indent=2)+'\n')
    for r in results:
        print(f"{r['graph']}: {'PASS' if r['passed'] else 'FAIL'}; positive modes={r['spectrum']['positive_count_estimate']}; "
              f"max wave relative L2={max(r['wave_relative_graph_L2_errors'].values()):.3e}; "
              f"Poisson relative L2={r['poisson_relative_graph_L2_error']:.3e}")
    if not all(r['passed'] for r in results):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
