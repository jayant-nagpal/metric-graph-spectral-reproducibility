"""Explicit Brio-style comparison implementation, not the authors' software.

Paper ingredients: exact edge/vertex matrix, reciprocal 1-norm condition
estimate, bracketed derivative-free minimization and SVD recovery. Our uniform
scan, SciPy bounded minimizer, safeguarded SVD polishing and numeric thresholds
are declared implementation choices. Both routes use the same final recovery,
normalization, coverage and PDE verification. See milestone-5 provenance notes.
"""
import math
import numpy as np
from scipy.linalg.lapack import dgetrf,dgecon
from scipy.optimize import minimize_scalar

from .core import ResolutionError,_recover_windows


def paper_pumpkin_matrix(k,lengths):
    """Published equation (41), including its row signs/order, for audit only."""
    s=np.sin(k*np.asarray(lengths));c=np.cos(k*np.asarray(lengths))
    return np.array([[0,1,0,-1,0,0],[0,1,0,0,0,-1],[1,0,1,0,1,0],
                     [s[0],c[0],-s[1],-c[1],0,0],
                     [s[0],c[0],0,0,-s[2],-c[2]],
                     [c[0],-s[0],c[1],-s[1],c[2],-s[2]]],float)


def discover_baseline(graph,cutoff,scan_step=None,frequency_tolerance=2e-10,
                      max_evaluations=20000,rcond_acceptance=1e-10,rank_tolerance=1e-9,
                      recovery_tolerance=1e-8,verify_coverage=True,coverage_options=None):
    """Finite scan baseline with shared recovery; unresolved coverage raises.

    Default step pi/(10*total length) is a declared Weyl-scale heuristic, not
    the authors' graphical gap estimate and not a completeness guarantee.
    """
    if not math.isfinite(cutoff) or cutoff<=0 or not math.isfinite(frequency_tolerance) or frequency_tolerance<=0:
        raise ValueError('Positive finite cutoff and frequency tolerance required')
    step=np.pi/(10*float(sum(graph.lengths))) if scan_step is None else float(scan_step)
    if not math.isfinite(step) or step<=0 or any(not math.isfinite(v) or v<=0 for v in [rank_tolerance,rcond_acceptance,recovery_tolerance]):
        raise ValueError('Positive scan and numerical thresholds required')
    if not isinstance(max_evaluations,int) or max_evaluations<1:
        raise ValueError('A positive integer evaluation budget is required')
    if not np.isfinite(cutoff*graph.scale):
        raise ValueError('Scaled band is not representable')
    # A simple graph Poincare argument gives k1 >= sqrt(2)/total_length on
    # each connected component, hence 0.5/total_length is safely below all
    # positive modes. This avoids the redundant zero-frequency edge kernel.
    lower=.5/float(sum(graph.lengths))
    calls=polish_steps=0;rejected=0;roots=[]
    def objective(k):
        nonlocal calls
        calls+=1
        if calls>max_evaluations:
            raise ResolutionError('Baseline reciprocal-condition evaluation budget exhausted')
        M=graph.matrix(k*graph.scale)
        lu,piv,info=dgetrf(M)
        if info>0:return 0.
        if info<0:raise ResolutionError('Baseline LU factorization failed')
        value,info=dgecon(lu,float(np.linalg.norm(M,1)),norm='1')
        if info or not np.isfinite(value):raise ResolutionError('Baseline condition estimate failed')
        return float(value)

    if lower<cutoff:
        count=int(np.ceil((cutoff-lower)/step))+1
        if count>max_evaluations:
            raise ResolutionError('Baseline scan exceeds evaluation budget')
        grid=np.linspace(lower,cutoff,max(3,count));values=np.array([objective(k) for k in grid])
        valleys=np.where((values[1:-1]<=values[:-2])&(values[1:-1]<=values[2:])&
                         ((values[1:-1]<values[:-2])|(values[1:-1]<values[2:])))[0]+1
        for i in valleys:
            a,b=grid[i-1],grid[i+1]
            fit=minimize_scalar(objective,bounds=(a,b),method='bounded',options=dict(xatol=1e-14,maxiter=200))
            if not fit.success:
                rejected+=1;continue
            k=float(fit.x)
            # The authors' minimizer is unavailable. This declared polishing
            # step removes SciPy bounded's sqrt(eps)-scaled stopping floor;
            # it is not silently attributed to their published implementation.
            for _ in range(12):
                M=graph.matrix(k*graph.scale);U,s,Vh=np.linalg.svd(M)
                slope=U[:,-1]@graph.matrix(k*graph.scale,derivative=True)@Vh[-1]*graph.scale
                if abs(slope)<=np.finfo(float).eps:break
                candidate=k-float(s[-1])/slope
                if not a<candidate<b:break
                if np.linalg.svd(graph.matrix(candidate*graph.scale),compute_uv=False)[-1]>=s[-1]:break
                k=candidate;polish_steps+=1
            singular=np.linalg.svd(graph.matrix(k*graph.scale),compute_uv=False)
            q=int(sum(singular<rank_tolerance*max(1.,singular[0])))
            if q==0 or objective(k)>rcond_acceptance:
                rejected+=1;continue
            if not any(abs(k-r[0])<=2*frequency_tolerance for r in roots):roots.append((k,q))
    roots.sort()
    windows=[]
    for k,q in roots:
        a=max(0.,k-frequency_tolerance/2);b=min(cutoff,k+frequency_tolerance/2)
        if a>=b or (windows and a*graph.scale<windows[-1][1]):
            raise ResolutionError('Baseline recovery neighbourhoods overlap or collapse')
        windows.append((a*graph.scale,b*graph.scale,q))
    result=_recover_windows(graph,cutoff,frequency_tolerance,windows,sum(q for k,q in roots),calls,
                            recovery_tolerance,None,verify_coverage,coverage_options)
    result.discovery_evaluation_kind='reciprocal_condition_estimates'
    result.search_diagnostics=dict(implementation='Brio-style reconstruction with shared recovery; not author code',
        scan_step=step,lower_cutoff=lower,rcond_evaluations=calls,svd_polish_steps=polish_steps,
        rejected_valleys=rejected,distinct_candidates=len(roots),rcond_acceptance=rcond_acceptance,
        rank_tolerance=rank_tolerance,window_meaning='synthetic numerical recovery neighbourhood; not a discovery/count certificate')
    for block in result.blocks:block.diagnostics['window_origin']='baseline synthetic recovery neighbourhood'
    return result
