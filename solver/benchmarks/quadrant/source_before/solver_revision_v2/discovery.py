"""Adaptive-precision phase proposals with unchanged downstream verification.

Agreement of numerical phase counts is NOT a validated phase-count theorem.
Independent rational coverage and spatial checks retain their separate roles.
"""
import math
import numpy as np
from metric_graph_solver.core import ResolutionError,_recover_windows


class _Budget(ResolutionError):pass


class PhaseCounter:
    def __init__(self,graph,cutoff,max_evaluations=20000,precisions=(60,90)):
        if not isinstance(max_evaluations,int) or max_evaluations<1:
            raise ValueError('Positive integer evaluation budget required')
        if len(precisions)!=2 or any(not isinstance(d,int) or d<30 for d in precisions) or precisions[1]<=precisions[0]:
            raise ValueError('Two increasing precision levels, at least 30 digits, required')
        self.graph=graph;self.cutoff=float(cutoff);self.K=self.cutoff*graph.scale
        self.max_evaluations=max_evaluations;self.precisions=tuple(precisions)
        self.calls=self.float_eigensolves=self.mp_eigensolves=self.fallback_queries=0
        self.records=[]

    def charge(self):
        if self.calls>=self.max_evaluations:raise _Budget('Adaptive phase eigensolve budget exhausted')
        self.calls+=1

    def floating(self,w):
        self.charge();self.float_eigensolves+=1
        graph=self.graph;n=len(graph.directed_lengths);eps=np.finfo(float).eps
        eigenvalues=np.linalg.eigvals(graph.scattering*np.exp(1j*w*graph.directed_lengths)[None,:])
        guard=128*eps*n*max(1.,abs(w)*max(graph.directed_lengths))
        if min(abs(1-eigenvalues))<=guard:raise ResolutionError('Floating phase cut is unresolved')
        theta=np.mod(np.angle(eigenvalues),2*np.pi).sum()
        raw=(w*sum(graph.directed_lengths)-theta+np.pi*(n-graph.zero_scattering_dimension))/(2*np.pi)
        integer=round(raw)
        if abs(raw-integer)>128*eps*n*max(1.,abs(raw)) or integer<0:
            raise ResolutionError('Floating phase count is inconsistent')
        return integer

    def unitary(self,mp,w):
        """Rebuild from incidence/rational vertex weights, not rounded S entries."""
        graph=self.graph;n=2*len(graph.edges);S=mp.matrix(n,n)
        for pairs in graph.endpoints.values():
            indices=[2*j+int(end) for j,end in pairs];base=mp.mpf(2)/len(indices)
            for i in indices:
                for j in indices:S[i,j^1]=base-int(i==j)
        # The upper endpoint denotes the original physical cutoff exactly.
        # Other cuts use the exact ratio of their stored scaled coordinate/scale.
        k=mp.mpf(self.cutoff) if w==self.K else mp.mpf(float(w))/mp.mpf(graph.scale)
        lengths=[mp.mpf(e.length) for e in graph.edges]
        phases=[mp.exp(mp.j*k*L) for L in lengths for _ in range(2)]
        U=mp.matrix([[S[i,j]*phases[j] for j in range(n)] for i in range(n)])
        return U,k,lengths

    def high_precision(self,w,digits):
        import mpmath
        self.charge();self.mp_eigensolves+=1
        mp=mpmath.mp.clone();mp.dps=digits
        U,k,lengths=self.unitary(mp,w);n=U.rows
        try:eigenvalues=mp.eig(U,left=False,right=False)
        except (ArithmeticError,ValueError,RuntimeError) as exc:
            raise ResolutionError('Higher-precision phase eigensolve failed: '+str(exc)) from exc
        distance=min(abs(1-z) for z in eigenvalues)
        guard=128*mp.eps*n*max(mp.mpf(1),abs(k)*max(lengths))
        if distance<=guard:raise ResolutionError('Higher-precision phase cut remains unresolved')
        theta=sum((mp.arg(z) if mp.arg(z)>=0 else mp.arg(z)+2*mp.pi) for z in eigenvalues)
        raw=(2*k*sum(lengths)-theta+mp.pi*(n-self.graph.zero_scattering_dimension))/(2*mp.pi)
        integer=int(mp.nint(raw));consistency=128*mp.eps*n*max(mp.mpf(1),abs(raw),abs(2*k*sum(lengths)))
        if integer<0 or abs(raw-integer)>consistency:
            raise ResolutionError('Higher-precision phase count is inconsistent')
        return integer,dict(digits=digits,count=integer,cut_distance=mp.nstr(distance,18),
            arithmetic_guard=mp.nstr(guard,18),integer_residual=mp.nstr(abs(raw-integer),18))

    def query(self,w,force_high_precision=False):
        if w==0:return 0
        if not force_high_precision:
            try:return self.floating(w)
            except _Budget:raise
            except ResolutionError:pass
        self.fallback_queries+=1
        first,a=self.high_precision(w,self.precisions[0]);second,b=self.high_precision(w,self.precisions[1])
        self.records.append(dict(scaled_cut=w,checks=[a,b],counts_agree=first==second))
        if first!=second:raise ResolutionError('Phase count changes across precision levels')
        return first

    def report(self):
        return dict(implementation='experimental adaptive-precision phase discovery',
            eigensolve_evaluations=self.calls,float_eigensolves=self.float_eigensolves,
            higher_precision_eigensolves=self.mp_eigensolves,fallback_queries=self.fallback_queries,
            precision_levels=list(self.precisions),fallback_records=self.records,
            assurance='cross-precision stability only; phase counts/windows not certified by this calculation')


def discover_adaptive(graph,cutoff,frequency_tolerance=2e-10,max_evaluations=20000,
    recovery_tolerance=1e-8,precision_digits=None,verify_coverage=True,coverage_options=None,
    phase_precisions=(60,90),diagnostics=None):
    if any(not math.isfinite(v) or v<=0 for v in [cutoff,frequency_tolerance,recovery_tolerance]):
        raise ValueError('Positive finite cutoff, frequency and recovery tolerances required')
    if precision_digits is not None and (not isinstance(precision_digits,int) or precision_digits<30):
        raise ValueError('Recovery precision must be at least 30 digits')
    K=cutoff*graph.scale;tolerance=frequency_tolerance*graph.scale
    if not math.isfinite(K) or not math.isfinite(tolerance) or tolerance<=0:
        raise ValueError('Scaled frequency range is not representable')
    counter=PhaseCounter(graph,cutoff,max_evaluations,phase_precisions)
    try:
        total=counter.query(K);pending=[(0.,K,0,total)];windows=[]
        while pending:
            a,b,na,nb=pending.pop();q=nb-na
            if not q:continue
            if q<0:raise ResolutionError('Nonmonotone adaptive phase count')
            if b-a<=tolerance:windows.append((a,b,q));continue
            for fraction in [.5,.4375,.5625,.375,.625]:
                middle=a+fraction*(b-a)
                if middle in (a,b):raise ResolutionError('Adaptive subdivision reached floating-point spacing')
                try:nm=counter.query(middle)
                except _Budget:raise
                except ResolutionError:continue
                break
            else:raise ResolutionError(f'Cannot resolve adaptive window [{a/graph.scale}, {b/graph.scale}]')
            if not na<=nm<=nb:raise ResolutionError('Nonmonotone adaptive subdivision count')
            pending.extend([(a,middle,na,nm),(middle,b,nm,nb)])
        if diagnostics is not None:diagnostics.update(discovery_completed=True,positive_count=total)
        result=_recover_windows(graph,cutoff,frequency_tolerance,windows,total,counter.calls,
            recovery_tolerance,precision_digits,verify_coverage,coverage_options)
        result.discovery_evaluation_kind='float_and_higher_precision_unitary_eigensolves'
        result.search_diagnostics=counter.report()
        return result
    finally:
        if diagnostics is not None:diagnostics.update(counter.report())
