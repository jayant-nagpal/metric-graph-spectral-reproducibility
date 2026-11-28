"""Higher-precision verification representation, with transfer to fixed raw modes.

The helper is a numerical proposal. Certificates use the original rational
interval/coverage machinery and include the complete helper-minus-public field.
"""
from fractions import Fraction as Q
from types import SimpleNamespace
import hashlib,json
import mpmath
import numpy as np
from metric_graph_solver.core import ResolutionError
from metric_graph_solver.spatial_assurance import certify_spatial
from metric_graph_solver.validated import (Expression,Interval,Integrals,rational,sqrt_lower,sqrt_upper,_lift)


def physical_matrix(mp,graph,k,derivative=False):
    n=2*len(graph.edges);values={};fluxes={}
    for j,e in enumerate(graph.edges):
        L=mp.mpf(e.length);s,c=mp.sin(k*L),mp.cos(k*L)
        for end in [False,True]:
            v,f=mp.matrix(1,n),mp.matrix(1,n)
            if derivative:
                if end:v[2*j],v[2*j+1],f[2*j],f[2*j+1]=L*c,-L*s,L*s,L*c
            elif end:v[2*j],v[2*j+1],f[2*j],f[2*j+1]=s,c,-c,s
            else:v[2*j+1],f[2*j]=1,1
            values[j,end],fluxes[j,end]=v,f
    rows=[]
    for pairs in graph.endpoints.values():
        rows.extend(values[p]-values[pairs[0]] for p in pairs[1:])
        rows.append(sum((fluxes[p] for p in pairs),mp.matrix(1,n)))
    return mp.matrix([[row[j] for j in range(n)] for row in rows])


def physical_overlap(mp,graph,a,b):
    n=2*len(graph.edges);G=mp.matrix(n,n)
    def sinc(z):return mp.sin(z)/z if z else mp.mpf(1)
    def omc(z):return z*sinc(z/2)**2/2
    for j,e in enumerate(graph.edges):
        L=mp.mpf(e.length);diff=(a-b)*L;add=(a+b)*L
        G[2*j,2*j]=L*(sinc(diff)-sinc(add))/2
        G[2*j+1,2*j+1]=L*(sinc(diff)+sinc(add))/2
        G[2*j,2*j+1]=L*(omc(add)+omc(diff))/2
        G[2*j+1,2*j]=L*(omc(add)-omc(diff))/2
    return G


def refine_block(graph,block,digits=60):
    mp=mpmath.mp.clone();mp.dps=digits;n=2*len(graph.edges);q=block.size
    a,b=map(mp.mpf,block.window);k=mp.mpf(block.k)
    if not a<k<b:k=(a+b)/2
    solves=0
    def svd(k,vectors=True):
        nonlocal solves
        solves+=1
        return mp.svd(physical_matrix(mp,graph,k),compute_uv=vectors)
    for iteration in range(40):
        U,s,V=svd(k);derivative=physical_matrix(mp,graph,k,True)
        slopes=[sum(U[r,i]*derivative[r,c]*V[i,c] for r in range(n) for c in range(n)) for i in range(n-q,n)]
        denom=sum(v*v for v in slopes)
        if not denom:break
        step=sum(s[n-q+i]*d for i,d in enumerate(slopes))/denom;candidate=k-step
        if not a<candidate<b:break
        new=svd(candidate,False)
        if sum(new[i]**2 for i in range(n-q,n))>=sum(s[i]**2 for i in range(n-q,n)):break
        k=candidate
        if abs(step)<mp.mpf(10)**(-digits+10)*max(1,abs(k)):break
    _,singular,V=svd(k)
    if solves>81:raise ResolutionError('Retained representation SVD budget exceeded')
    Z=mp.matrix([[V[i,j] for i in range(n-q,n)] for j in range(n)])
    public=mp.matrix([[mp.mpf(float(v)) for v in row] for row in block.coefficients])
    gram=Z.T*physical_overlap(mp,graph,k,k)*Z
    overlap=Z.T*physical_overlap(mp,graph,k,mp.mpf(block.k))*public
    try:
        columns=[mp.lu_solve(gram,overlap[:,j]) for j in range(q)]
    except (ZeroDivisionError,ValueError) as exc:raise ResolutionError('Retained physical overlap solve failed') from exc
    T=mp.matrix([[columns[j][i] for j in range(q)] for i in range(q)]);W=Z*T
    freq=Q(mp.nstr(k,digits));coeff=np.array([[Q(mp.nstr(W[i,j],digits)) for j in range(q)] for i in range(n)],dtype=object)
    return SimpleNamespace(k=freq,coefficients=coeff,size=q,window=block.window),dict(
        digits=digits,svd_evaluations=solves,overlap_solves=q,frequency_exact=str(freq),
        frequency_displacement_from_public_exact=str(abs(freq-Q(block.k))),
        coefficients_exact=[[str(v) for v in row] for row in coeff],
        retained_singular_max_diagnostic=mp.nstr(max(singular[n-q:]),15),
        proposal='physical L2 projection of fixed public columns into refined near-nullspace; not a certified eigensolve')


def build_retained(spectrum,digits=60):
    if not isinstance(digits,int) or digits<30:raise ValueError('At least 30 decimal digits required')
    blocks=[];records=[]
    for block in spectrum.blocks:
        refined,record=refine_block(spectrum.graph,block,digits);blocks.append(refined);records.append(record)
    frequencies=[Q(0)]*len(spectrum.graph.components)+[b.k for b in blocks for _ in range(b.size)]
    helper=SimpleNamespace(graph=spectrum.graph,cutoff=spectrum.cutoff,count_estimate=spectrum.count_estimate,
        blocks=blocks,frequencies=frequencies,basis=spectrum.basis)
    return helper,records


def raw_fields(spectrum):
    result=[];C=len(spectrum.graph.components)
    for j,e in enumerate(spectrum.graph.edges):
        modes=[Expression([v]) for v in spectrum.basis(e.id,0.)[:C]]
        for block in spectrum.blocks:
            modes.extend(Expression(terms=[('sin',block.k,A),('cos',block.k,B)]) for A,B in block.coefficients[2*j:2*j+2].T)
        result.append(modes)
    return result


def field_norm_squared(fields,graph,engine):
    value=sum((shape.norm_squared(rational(e.length),engine) for shape,e in zip(fields,graph.edges)),Interval.point(0))
    if value.hi<0:raise ResolutionError('Inconsistent retained-transfer squared-norm enclosure')
    return value


def gram_lower(shapes,graph,engine):
    n=len(shapes);diag=[field_norm_squared(s,graph,engine) for s in shapes];rows=[v.lo for v in diag]
    for i in range(n):
        for j in range(i):
            both=field_norm_squared([a+b for a,b in zip(shapes[i],shapes[j])],graph,engine)
            cross=(both-diag[i]-diag[j])/2;size=max(abs(cross.lo),abs(cross.hi));rows[i]-=size;rows[j]-=size
    return min(rows)


def fingerprint(spectrum):
    value=dict(cutoff=spectrum.cutoff,edges=[(e.id,e.length) for e in spectrum.graph.edges],
        endpoint_groups=[list(pairs) for pairs in spectrum.graph.endpoints.values()],
        blocks=[dict(k=b.k,window=list(b.window),coefficients=b.coefficients.tolist()) for b in spectrum.blocks])
    return hashlib.sha256(json.dumps(value,sort_keys=True).encode()).hexdigest()


def certify_retained(spectrum,digits=60,coverage_options=None,integral_options=None,cluster_gap=1e-5):
    before=fingerprint(spectrum)
    helper,records=build_retained(spectrum,digits)
    result=certify_spatial(helper,cluster_gap=cluster_gap,coverage_options=coverage_options,integral_options=integral_options)
    engine=Integrals(**(integral_options or {}));_,corrected,_,_=_lift(helper,engine)
    public=raw_fields(spectrum);graph=spectrum.graph
    for group in result['groups']:
        if group['status']!='spatial_group_enclosed':continue
        indices=group['mode_indices'];shapes=[[e[i] for e in public] for i in indices]
        lower=gram_lower(shapes,graph,engine)
        difference=sum((max(Q(0),field_norm_squared([h[i]+p[i].scaled(-1) for h,p in zip(corrected,public)],graph,engine).hi) for i in indices),Q(0))
        group['internal_raw_transfer']=dict(raw_gram_lower_exact=group['raw_mode_gram_lower_exact'],
            correction_squared_upper_exact=group['correction_frobenius_squared_upper_exact'],
            raw_subspace_distance_upper_exact=group['raw_subspace_distance_upper_exact'])
        raw_distance=None
        if lower>0 and sqrt_lower(lower)>0:
            raw_distance=(sqrt_upper(Q(group['residual_frobenius_squared_upper_exact']))/Q(group['outside_gap_lower_exact'])+sqrt_upper(difference))/sqrt_lower(lower)
        group.update(raw_mode_gram_lower_exact=str(lower),correction_frobenius_squared_upper_exact=str(difference),
            raw_subspace_distance_upper_exact=str(min(Q(1),raw_distance)) if raw_distance is not None else None,
            raw_subspace_distance_upper_display=float(min(Q(1),raw_distance)) if raw_distance is not None else None,
            raw_subspace_nontrivial_bound=raw_distance is not None and raw_distance<1,
            transfer_difference='complete corrected internal field minus fixed public binary64 field; includes frequency/coefficient/polynomial differences',
            reported_frequency_displacement_upper_exact=str(max(abs(helper.frequencies[i]-rational(spectrum.frequencies[i])) for i in indices)))
    if fingerprint(spectrum)!=before:raise ResolutionError('Public spectrum was modified by verification')
    result.update(all_raw_subspaces_nontrivially_bounded=all(g.get('raw_subspace_nontrivial_bound',False) for g in result['groups']),
        representation='retained rational-parameter helper plus full graph-L2 transfer to fixed public binary64 raw spans',
        public_spectrum_sha256=before,public_spectrum_unchanged=True,retained_construction=records,
        limits='conditional original count/Gram/gap/residual theorem; numerical helper is not an exact eigenbasis; independent review pending')
    return result
