"""Recheck Brio Section 5.2 without changing the printed benchmark to fit it.

Run: python -m metric_graph_solver.poisson_audit
All reported integrals/maxima are numerical estimates unless explicitly stated.
"""
from pathlib import Path
import hashlib
import json
import time

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import erf

from .core import Edge,Graph,discover
from .baseline import discover_baseline,paper_pumpkin_matrix


LENGTHS=np.sqrt([2.,3.,5.]);TOTAL=float(sum(LENGTHS));X0=.865;WIDTH=.15
GRAPH=Graph([Edge(f'e{j}',0,1,float(L)) for j,L in enumerate(LENGTHS)])


def gaussian(x):return np.exp(-((x-X0)/WIDTH)**2)
def forcing(x):return -2*(x-X0)/WIDTH**2*gaussian(x)
MEAN=float((gaussian(LENGTHS[1])-gaussian(0.))/TOTAL)
def primitive(x):return WIDTH*np.sqrt(np.pi)/2*erf((x-X0)/WIDTH)
DH=float(primitive(LENGTHS[1])-primitive(0.))
D=(DH/LENGTHS[1]-gaussian(0.)-MEAN*TOTAL/2)/sum(1/LENGTHS)
SLOPES=(D+MEAN*LENGTHS**2/2-np.array([0.,DH,0.]))/LENGTHS


def exact(edge,x):
    return SLOPES[edge]*x-MEAN*x*x/2+(primitive(x)-primitive(0.) if edge==1 else 0.)


def parity_reference(upper):
    """Independent tan/cot branches for this unequal-length pumpkin only."""
    reference=[]
    for even in [True,False]:
        poles=[]
        for L in LENGTHS:
            n=np.arange(1,int(upper*L/np.pi)+3)
            poles.extend(((2*n-1 if even else 2*n)*np.pi/L).tolist())
        cuts=[0.]+sorted(p for p in poles if p<upper)+[upper]
        def equation(k):
            tangent=np.tan(k*LENGTHS/2)
            return float(sum(tangent if even else 1/tangent))
        for a,b in zip(cuts[:-1],cuts[1:]):
            left,right=a+1e-8,b-1e-8
            if left>=right:continue
            if equation(left)*equation(right)<0:
                k=brentq(equation,left,right,xtol=1e-13,rtol=1e-14)
                half=k*LENGTHS/2
                C=1/(np.cos(half) if even else np.sin(half))
                C/=max(abs(C))
                shape_norm=sum(C*C*(LENGTHS/2+(1 if even else -1)*np.sin(k*LENGTHS)/(2*k)))
                C/=np.sqrt(shape_norm)
                A=C*(np.sin(half) if even else np.cos(half))
                B=C*(np.cos(half) if even else -np.sin(half))
                reference.append((k,np.column_stack([A,B]),'even' if even else 'odd'))
    return sorted(reference,key=lambda row:row[0])


def positive_arrays(spectrum):
    k=spectrum.frequencies[len(spectrum.graph.components):]
    columns=np.concatenate([b.coefficients for b in spectrum.blocks],axis=1)
    return k,columns.T.reshape(-1,len(LENGTHS),2)


def coefficients(k,modes,order):
    x,w=np.polynomial.legendre.leggauss(order);beta=np.zeros(len(k))
    for edge,L in enumerate(LENGTHS):
        y=(x+1)*L/2
        shape=modes[:,edge,0,None]*np.sin(k[:,None]*y)+modes[:,edge,1,None]*np.cos(k[:,None]*y)
        F=(forcing(y) if edge==1 else np.zeros_like(y))-MEAN
        beta+=shape@(F*w*L/2)
    return beta,-beta/k**2


def error_metrics(k,modes,alpha,indices,points=16001):
    errors=[];weights=[];h01=[]
    for edge,L in enumerate(LENGTHS):
        x=np.linspace(0,L,points)
        V=modes[indices,edge,0,None]*np.sin(k[indices,None]*x)+modes[indices,edge,1,None]*np.cos(k[indices,None]*x)
        errors.append(alpha[indices]@V-exact(edge,x))
        trap=np.ones(points)*L/(points-1);trap[[0,-1]]/=2;weights.append(trap)
        coarse=np.linspace(0,L,int(np.ceil(L/.01))+1)
        VV=modes[indices,edge,0,None]*np.sin(k[indices,None]*coarse)+modes[indices,edge,1,None]*np.cos(k[indices,None]*coarse)
        h01.append(alpha[indices]@VV-exact(edge,coarse))
    error=np.concatenate(errors);weight=np.concatenate(weights)
    continuous_shift=float(error@weight/sum(weight))
    equal_sample_shift=float(np.mean(error));h_shift=float(np.mean(np.concatenate(h01)))
    minimax_shift=float((max(error)+min(error))/2)
    return dict(positive_modes=len(indices),mean_aligned_sampled_max=float(max(abs(error-continuous_shift))),
        equal_edge_sample_LS_max=float(max(abs(error-equal_sample_shift))),
        h001_grid_LS_max_on_fine_grid=float(max(abs(error-h_shift))),
        h001_grid_LS_max_on_coarse_grid=float(max(abs(np.concatenate(h01)-h_shift))),
        best_global_constant_sampled_max=float(max(abs(error-minimax_shift))),
        mean_aligned_sampled_max_per_edge=[float(max(abs(e-continuous_shift))) for e in errors],
        mean_aligned_graph_L2=float(np.sqrt(sum(weight*abs(error-continuous_shift)**2))),
        mean_aligned_graph_L2_relative=float(np.sqrt(sum(weight*abs(error-continuous_shift)**2)/sum(weight*abs(np.concatenate([exact(j,np.linspace(0,L,points)) for j,L in enumerate(LENGTHS)])+continuous_shift)**2))),
        primary_grid_points_per_edge=points,
        interpretation='sampled maxima and quadrature estimates; no continuous-sup certificate')


def main():
    root=Path(__file__).resolve().parents[1];out=root/'outputs/solver_milestone_5';out.mkdir(exist_ok=True)
    print('Paper Poisson benchmark: primary discovery to k=60, with independent band count.',flush=True)
    t=time.perf_counter();primary=discover(GRAPH,60.,coverage_options=dict(max_cells=4096,max_refinements=3))
    primary_seconds=time.perf_counter()-t;k,modes=positive_arrays(primary)
    print('Primary found',len(k),'modes; preparing Brio-style fine-scan comparison.',flush=True)
    t=time.perf_counter();baseline=discover_baseline(GRAPH,60.,scan_step=.002,max_evaluations=100000,
                    coverage_options=dict(max_cells=4096,max_refinements=3))
    baseline_seconds=time.perf_counter()-t;kb,mb=positive_arrays(baseline)
    independent=parity_reference(60.)
    kr=np.array([r[0] for r in independent]);mr=np.array([r[1] for r in independent])
    if len(k)!=len(kb) or len(k)!=len(kr) or max(abs(k-kb))>1e-10 or max(abs(k-kr))>1e-10:
        raise AssertionError('Discovery/reference spectra disagree')
    beta,alpha=coefficients(k,modes,360);b240,a240=coefficients(k,modes,240)
    bb,ab=coefficients(kb,mb,360);br,ar=coefficients(kr,mr,360)
    # Basis signs are arbitrary. Compare projections by magnitude and the field.
    coefficient_difference=float(max(abs(abs(alpha)-abs(ar))))
    adaptive=[]
    for i in [0,24,49,50,79,99]:
        A,B=modes[i,1]
        value,estimate=quad(lambda x:forcing(x)*(A*np.sin(k[i]*x)+B*np.cos(k[i]*x)),0,LENGTHS[1],
                            epsabs=1e-13,epsrel=1e-13,limit=300)
        adaptive.append(dict(mode=i+1,difference=float(abs(value-beta[i])),quad_estimate=float(estimate)))
    counts=[20,40,49,50,60,80,100]
    errors=[error_metrics(k,modes,alpha,np.arange(n)) for n in counts]
    paper50=next(r for r in errors if r['positive_modes']==50)
    reference50=error_metrics(kr,mr,ar,np.arange(50))
    baseline50=error_metrics(kb,mb,ab,np.arange(50))
    coarse50=error_metrics(k,modes,alpha,np.arange(50),4001)
    variants=dict(fifty_positive=paper50,fifty_terms_including_zero=next(r for r in errors if r['positive_modes']==49),
        frequency_cutoff_50=error_metrics(k,modes,alpha,np.flatnonzero(k<=50.)),
        fifty_per_parity_family=error_metrics(k,modes,alpha,np.arange(100)),
        largest_fifty_coefficients_among_first_100=error_metrics(k,modes,alpha,np.argsort(abs(alpha[:100]))[-50:]))
    # Exact-basis inequality: ||tail_50||_infinity >= |alpha_51|/sqrt(total L).
    # Evaluated here with approximate coefficients; not a validated certificate.
    diagnostic_lower=float(abs(ar[50])/np.sqrt(TOTAL))
    strongest=50+int(np.argmax(abs(ar[50:])))
    signs=np.diag([-1,-1,1,-1,-1,-1])
    matrix_differences=[float(np.max(abs(GRAPH.matrix(x*GRAPH.scale)-signs@paper_pumpkin_matrix(x,LENGTHS)))) for x in [1.,2.1,5.3]]
    np.savez_compressed(out/'poisson_audit_arrays.npz',frequencies=k,mode_coefficients=modes,beta=beta,alpha=alpha,
                        reference_frequencies=kr,reference_modes=mr,reference_alpha=ar,lengths=LENGTHS)
    report=dict(status='fresh spectral-only Poisson baseline audit',
       equation='Delta u = F; equivalent A u = -(F-graph_mean(F)); no sign ambiguity',
       lengths=LENGTHS.tolist(),x0=X0,width=WIDTH,forcing_integral=float(MEAN*TOTAL),removed_graph_mean=MEAN,
       primary_band_count=primary.coverage_certificate,positive_modes=len(k),
       matrix_eq41_signed_row_identity_max=max(matrix_differences),
       max_frequency_difference_baseline=float(max(abs(k-kb))),max_frequency_difference_parity=float(max(abs(k-kr))),
       solution_coefficient_magnitude_difference_parity=coefficient_difference,
       projection_240_360_max_difference=float(max(abs(beta-b240))),adaptive_projection_checks=adaptive,
       errors=errors,baseline50=baseline50,independent_parity50=reference50,convention_tests=variants,
       omitted_mode_51_Linfinity_lower_diagnostic=diagnostic_lower,
       strongest_omitted_mode=dict(mode=strongest+1,evaluated_lower_diagnostic=float(abs(ar[strongest])/np.sqrt(TOTAL))),
       fifty_mode_max_error_grid_refinement_change=float(abs(coarse50['mean_aligned_sampled_max']-paper50['mean_aligned_sampled_max'])),
       lower_diagnostic_scope='exact projection inequality evaluated with approximate eigenmode/coefficient; not validated lower endpoint',
       figure_reading='Published Fig.12 was visually inspected. Its value around N=50 does not visually support 1e-8; no numerical plot data were available.',
       conclusion='The literal first-fifty-mode 1e-8 statement is not reproduced. Alternate conventions change the experiment and are not evidence of author intent.',
       timings=dict(primary_discovery_recovery_coverage=primary_seconds,baseline_discovery_recovery_coverage=baseline_seconds,
          scope='single-run audit diagnostics, not a controlled performance ranking'),
       baseline_settings=baseline.search_diagnostics,
       limits=['No author implementation identified in checked sources','Neither constant alignment nor changing a counting convention is silently used to force agreement',
               'No claim that the cause of the published text/figure discrepancy is proved','Poisson maxima are sampled and L2 integrals numerical'],
       implementation_sha256={n:hashlib.sha256((root/'metric_graph_solver'/n).read_bytes()).hexdigest() for n in ['core.py','coverage.py','baseline.py','poisson_audit.py']})
    (out/'poisson_audit.json').write_text(json.dumps(report,indent=2)+'\n')
    print('50 positive modes:',paper50,flush=True)
    print('Omitted coefficient lower diagnostic:',diagnostic_lower,'Independent parity error:',reference50['mean_aligned_sampled_max'],flush=True)
    if coefficient_difference>1e-10 or max(matrix_differences)>1e-12 or abs(paper50['mean_aligned_sampled_max']-reference50['mean_aligned_sampled_max'])>1e-10 or max(abs(beta-b240))>1e-11 or max(row['difference'] for row in adaptive)>1e-11:
        raise SystemExit(1)


if __name__=='__main__':main()
