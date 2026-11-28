"""References built from analytical channels or separate FEM cell assembly.

No graph trial matrix, numerical roots, or recovered coefficients construct the
analytical reference shapes. Rational pi arithmetic is shared with validation;
function-space errors and all FEM comparisons remain measured diagnostics.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
import math
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh
from metric_graph_solver.validated import Integrals


class ReferenceInconclusive(RuntimeError):pass
class ReferenceDisagreement(RuntimeError):pass
class ReferenceClaimContradiction(ReferenceDisagreement):pass


@dataclass
class Mode:
    factor: Q
    shape: object
    channel: str


def components(case):
    vertices={e[k] for e in case['edges'] for k in ['start','end']};count=0
    while vertices:
        pending=[vertices.pop()];count+=1
        while pending:
            v=pending.pop()
            for e in case['edges']:
                if v in (e['start'],e['end']):
                    for u in (e['start'],e['end']):
                        if u in vertices:vertices.remove(u);pending.append(u)
    return count


def helmert(m):
    out=[]
    for r in range(1,m):
        v=np.zeros(m);v[:r]=1/math.sqrt(r*(r+1));v[r]=-r/math.sqrt(r*(r+1));out.append(v)
    return out


def analytical_modes(case,cutoff,variant=False):
    if case['reference_frequency_families'] is None:return None
    pi=Integrals().pi();K=Q(cutoff);modes=[];edges=case['edges'];family=case['family']
    lengths={e['id']:Q(e['length_exact']) for e in edges}
    def add_series(first,step,shape,label):
        n=0
        while True:
            factor=first+n*step;k=pi*factor
            if k.lo>=K:break
            if k.hi>=K:raise ReferenceInconclusive('Analytical cutoff cannot be separated')
            modes.append(Mode(factor,shape(n,float(factor)*math.pi),label));n+=1
            if n>10000:raise ReferenceInconclusive('Analytical series enumeration budget')
    def equal(kind,ids):
        m=len(ids);L=lengths[ids[0]];indices={e:j for j,e in enumerate(ids)}
        def common(n,k):
            return lambda e,x: math.sqrt(2/(m*float(L)))*np.cos(k*x) if e in indices else np.zeros_like(x)
        add_series(1/L,1/L,common,kind+'_common')
        for v in helmert(m):
            add_series(1/(2*L) if kind=='star' else 1/L,1/L,
                lambda n,k,v=v:lambda e,x:math.sqrt(2/float(L))*v[indices[e]]*np.sin(k*x) if e in indices else np.zeros_like(x),kind+'_contrast')
    def tadpole(tail,loop):
        # Tail/loop coordinate maps return None on the other part/component.
        def shape(kind,n,k):
            def value(e,x):
                a=tail(e,x);b=loop(e,x)
                if kind=='localized':return np.sin(k*b) if b is not None else np.zeros_like(x)
                if kind=='integer':
                    return math.sqrt(2/3)*(np.cos(k*a) if a is not None else np.cos(k*(b-1)) if b is not None else np.zeros_like(x))
                return (2*np.cos(k*a) if a is not None else -np.cos(k*(b-1)) if b is not None else np.zeros_like(x))/math.sqrt(3)
            return value
        add_series(Q(1),Q(1),lambda n,k:shape('localized',n,k),'tadpole_localized')
        add_series(Q(1),Q(1),lambda n,k:shape('integer',n,k),'tadpole_integer')
        add_series(Q(1,2),Q(1),lambda n,k:shape('half',n,k),'tadpole_half')
    if family in ['star','pumpkin']:equal(family,[e['id'] for e in edges])
    elif family in ['path','cycle']:
        offsets={};position=Q(0)
        for j,e in enumerate(edges):offsets[e['id']]=(position,bool(j%2));position+=lengths[e['id']]
        def coord(e,x):
            offset,reverse=offsets[e];return float(offset)+(float(lengths[e])-x if reverse else x)
        factor=(2 if family=='cycle' else 1)/position
        add_series(factor,factor,lambda n,k:lambda e,x:math.sqrt(2/float(position))*np.cos(k*coord(e,x)),family+'_cos')
        if family=='cycle':add_series(factor,factor,lambda n,k:lambda e,x:math.sqrt(2/float(position))*np.sin(k*coord(e,x)),'cycle_sin')
    elif family=='flower':
        ids=[e['id'] for e in edges];L=[lengths[e] for e in ids];total=sum(L)
        for j in range(2):
            add_series(2/L[j],2/L[j],lambda n,k,j=j:lambda e,x:math.sqrt(2/float(L[j]))*np.sin(k*x) if e==ids[j] else np.zeros_like(x),'flower_localized_'+str(j))
        add_series(2/total,2/total,lambda n,k:lambda e,x:math.sqrt(2/float(total))*(-1 if (n+1)%2 and e==ids[0] else 1)*np.cos(k*(x-float(lengths[e])/2)),'flower_coupled')
    elif family=='tadpole':tadpole(lambda e,x:x if e=='e0' else None,lambda e,x:x if e=='e1' else None)
    elif family=='tadpole_subdivided':
        n=len(edges)//2
        def tail(e,x):
            j=int(e[1:]);return j/n+x if j<n else None
        def loop(e,x):
            j=int(e[1:])-n
            return None if j<0 else 2*j/n+(2/n-x if j%2 else x)
        tadpole(tail,loop)
    elif case['id']=='disconnected_star_circle':
        equal('star',['e0','e1','e2'])
        for kind in ['sin','cos']:
            add_series(Q(1),Q(1),lambda n,k,kind=kind:lambda e,x:getattr(np,kind)(k*x) if e=='e3' else np.zeros_like(x),'circle_'+kind)
    elif case['id']=='disconnected_pumpkin_tadpole':
        equal('pumpkin',['e0','e1','e2'])
        tadpole(lambda e,x:x if e=='e3' else None,lambda e,x:x if e=='e4' else None)
    else:raise ReferenceInconclusive('No analytical function implementation for '+case['id'])
    modes.sort(key=lambda m:m.factor)
    # The independently coded channel implementation must match the frozen list.
    expected=[]
    for row in case['reference_frequency_families']:
        factor=Q(row['first_pi_factor']);step=Q(row['step_pi_factor'])
        while (pi*factor).lo<K:
            if (pi*factor).hi>=K:raise ReferenceInconclusive('Manifest family straddles cutoff')
            expected.extend([factor]*row['multiplicity']);factor+=step
    if sorted(expected)!=[m.factor for m in modes]:raise ReferenceClaimContradiction('Reference channels disagree with registered frequency families')
    if variant:
        modes=[Mode(m.factor,lambda e,x,f=m.shape:f(e,float(lengths[e])-x),m.channel) for m in modes]
    return modes


def quadrature(case,cutoff,order,variant=False):
    nodes,weights=leggauss(order)
    for edge in case['orientation_variant'] if variant else case['edges']:
        L=edge['length'];cells=max(1,math.ceil(cutoff*L/(4*math.pi)))
        x=np.concatenate([L/cells*(j+(nodes+1)/2) for j in range(cells)])
        w=np.tile(weights*L/(2*cells),cells)
        yield edge['id'],x,w


def basis_from_payload(payload,edge,x,indices):
    records=payload['edges'];j=next(j for j,e in enumerate(records) if e['id']==edge)
    rows=[]
    for block in payload['blocks']:
        C=np.asarray(block['coefficients']);k=block['k']
        rows.extend((C[2*j,a]*np.sin(k*x)+C[2*j+1,a]*np.cos(k*x)) for a in range(block['size']))
    all_values=np.column_stack(rows) if rows else np.empty((len(x),0))
    return all_values[:,indices]


def span_distance(B,E):
    if B.shape[1]!=E.shape[1]:raise ReferenceDisagreement('Different function-space dimensions')
    if not B.shape[1]:return 0.
    for shape in [B,E]:
        s=np.linalg.svd(shape,compute_uv=False)
        if s[-1]<=1e-12*s[0]:raise ReferenceDisagreement('Sampled function matrix is rank deficient')
    QB=np.linalg.qr(B,mode='reduced')[0];QE=np.linalg.qr(E,mode='reduced')[0]
    return float(np.linalg.norm(QB-QE@(QE.T@QB),2))


def check_analytical(case,payload,spatial,variant=False):
    modes=analytical_modes(case,payload['cutoff'],variant);pi=Integrals().pi()
    if payload.get('coverage') is not None and payload['coverage']['zero_modes']!=components(case):
        raise ReferenceClaimContradiction('Independent component count differs from zero-mode count')
    if len(modes)!=payload['count']:raise ReferenceDisagreement('Analytical positive count differs from returned dimension')
    computed=[b['k'] for b in payload['blocks'] for _ in range(b['size'])]
    total=Q(case['total_length_exact']);error=Q(0)
    for k,m in zip(computed,modes):
        r=pi*m.factor;error=max(error,total*max(abs(Q(k)-r.lo),abs(Q(k)-r.hi)))
    if error>Q(1,10**8):raise ReferenceDisagreement('Scaled frequency error exceeds registered 1e-8 reference gate')
    distances=[]
    for group in spatial['groups']:
        a,b=map(Q,group['frequency_group_boundary_exact'])
        chosen=[]
        for m in modes:
            k=pi*m.factor
            if a<k.lo and k.hi<b:chosen.append(m)
            elif k.lo<=a<=k.hi or k.lo<=b<=k.hi:raise ReferenceInconclusive('Reference mode straddles group boundary')
        if len(chosen)!=group['dimension']:raise ReferenceDisagreement('Analytical group count differs')
        if group['status']=='spatial_group_enclosed':
            lo,hi=map(Q,group['eigenvalue_enclosure_exact'])
            for m in chosen:
                r=pi*m.factor;lam=r*r
                if lam.hi<lo or lam.lo>hi:raise ReferenceClaimContradiction('Analytical eigenvalue disjoint from asserted enclosure')
                if not lo<=lam.lo<=lam.hi<=hi:raise ReferenceInconclusive('Reference interval not contained in asserted enclosure')
        measured=[]
        positive_indices=[i-components(case) for i in group['mode_indices']]
        for order in [96,192]:
            B=[];E=[]
            for e,x,w in quadrature(case,payload['cutoff'],order,variant):
                B.append(np.sqrt(w[:,None])*basis_from_payload(payload,e,x,positive_indices))
                E.append(np.sqrt(w[:,None])*np.column_stack([m.shape(e,x) for m in chosen]))
            measured.append(span_distance(np.concatenate(B),np.concatenate(E)))
        change=abs(measured[1]-measured[0])
        if change>1e-8:raise ReferenceInconclusive('Subspace quadrature comparison is unstable')
        if group['status']=='spatial_group_enclosed':
            bound=group.get('raw_subspace_distance_upper_display')
            if bound is not None and measured[1]>bound+10*change+1e-10:
                raise ReferenceClaimContradiction('Stable sampled subspace discrepancy exceeds asserted bound and diagnostic allowance')
        distances.append(dict(dimension=group['dimension'],orders=[96,192],measured_distances=measured,quadrature_change=change))
    return dict(status='analytical_reference_checked',positive_modes=len(modes),zero_modes=components(case),scaled_frequency_error_upper_exact=str(error),
                group_subspace_measurements=distances,scope='analytical channel formulas; shared pi enclosure primitive; quadrature errors measured, not certified')


def fem_reference(case,cutoff,payload=None):
    """Independent cell assembly; no coverage.py or trial matrix calls."""
    vertices={v:j for j,v in enumerate(sorted({e[k] for e in case['edges'] for k in ['start','end']}))}
    reports=[];previous=None;C=components(case)
    for cells_per_edge in [4,8,16]:
        node=len(vertices);cells=[]
        for e in case['edges']:
            points=[vertices[e['start']]]+list(range(node,node+cells_per_edge-1))+[vertices[e['end']]];node+=cells_per_edge-1
            cells.extend((a,b,e['length']/cells_per_edge) for a,b in zip(points[:-1],points[1:]))
        if node>2048:raise ReferenceInconclusive('Independent FEM node budget exhausted')
        K=np.zeros((node,node));M=np.zeros_like(K)
        for a,b,h in cells:
            for i,u in enumerate([a,b]):
                for j,v in enumerate([a,b]):
                    K[u,v]+=(1 if i==j else -1)/h;M[u,v]+=h*(2 if i==j else 1)/6
        all_values=eigh(K,M,eigvals_only=True,check_finite=True);values=all_values[C:]
        if previous is not None:
            n=min(len(previous),len(values));allow=1e-8*(1+abs(previous[:n]))
            if np.any(values[:n]>previous[:n]+allow):raise ReferenceDisagreement('Independent FEM refinement monotonicity diagnostic failed')
        hmax=max(h for a,b,h in cells);lower=values/(1+(hmax/math.pi)**2*values)
        nlow=int(sum(values<cutoff**2))
        nupper=int(sum(lower<cutoff**2)) if (hmax/math.pi)**2*cutoff**2<1 else None
        row=dict(cells_per_edge=cells_per_edge,nodes=node,positive_count_diagnostic=[nlow,nupper],first_positive_ritz=values[:128].tolist())
        if payload is not None:
            reference=np.array([b['k']**2 for b in payload['blocks'] for _ in range(b['size'])]);n=len(reference)
            if n>len(values):raise ReferenceInconclusive('Independent FEM dimension insufficient')
            allowance=1e-8*(1+abs(values[:n]));row['max_ordered_eigenvalue_difference']=float(max(abs(reference-values[:n]),default=0.))
            if np.any(reference>values[:n]+allowance) or np.any(reference<lower[:n]-allowance):
                raise ReferenceDisagreement('Spectral values fail floating FEM bracket diagnostic')
        reports.append(row);previous=values
    return dict(status='floating_FEM_reference_checked' if nupper is not None and nlow==nupper else 'reference_inconclusive',meshes=reports,
                scope='separate consistent-mass assembly and floating generalized eigenvalues; not validated enclosures or an independent proof')


def orientation_distance(case,base,variant,groups):
    measurements=[];offset=components(case)
    for group in groups:
        indices=[i-offset for i in group['mode_indices']];values=[]
        if max(indices,default=-1)>=base['count']:raise ReferenceDisagreement('Orientation variants have different counts')
        for order in [96,192]:
            B=[];E=[]
            for e,x,w in quadrature(case,base['cutoff'],order):
                L=next(z['length'] for z in case['edges'] if z['id']==e)
                B.append(np.sqrt(w[:,None])*basis_from_payload(base,e,x,indices))
                E.append(np.sqrt(w[:,None])*basis_from_payload(variant,e,L-x,indices))
            values.append(span_distance(np.concatenate(B),np.concatenate(E)))
        if abs(values[1]-values[0])>1e-8:raise ReferenceInconclusive('Orientation quadrature unstable')
        if values[1]>1e-8:raise ReferenceDisagreement('Orientation/order function-space comparison exceeds 1e-8 diagnostic')
        measurements.append(values)
    return dict(status='orientation_reference_checked',measured_distances=measurements,scope='sampled subspace comparison, not an interval proof')


def path_wave_measurement(case,verified,data,velocity,T):
    """Even-reflection d'Alembert oracle for actual piecewise input-float data."""
    if case['family']!='path':return dict(status='no_independent_wave_reference_for_this_case')
    es=case['edges'];lengths=np.array([e['length'] for e in es]);ends=np.cumsum(lengths);starts=np.r_[0.,ends[:-1]];L=float(ends[-1])
    constants=np.array([float(velocity[e['id']].polynomial[0]) if velocity[e['id']].polynomial else 0. for e in es])
    integrals=np.r_[0.,np.cumsum(constants*lengths)]
    def primitive_on_interval(y):
        y=np.clip(np.asarray(y),0,L);j=np.minimum(np.searchsorted(ends,y,side='right'),len(es)-1)
        return integrals[j]+constants[j]*(y-starts[j])
    def primitive_extended(y):
        q=np.floor(y/(2*L));r=y-q*(2*L)
        return q*2*integrals[-1]+np.where(r<=L,primitive_on_interval(r),2*integrals[-1]-primitive_on_interval(2*L-r))
    def f_extended(y):
        r=np.mod(y,2*L);z=np.where(r<=L,r,2*L-r);j=np.minimum(np.searchsorted(ends,z,side='right'),len(es)-1)
        out=np.empty_like(z)
        for i,e in enumerate(es):
            mask=j==i;x=z[mask]-starts[i]
            if i%2:x=lengths[i]-x
            out[mask]=data[e['id']](np.clip(x,0,lengths[i]))
        return out
    values=[]
    for order in [96,192]:
        error=0.
        for e,x,w in quadrature(case,verified.original.spectrum.cutoff,order):
            j=next(j for j,z in enumerate(es) if z['id']==e);y=starts[j]+(lengths[j]-x if j%2 else x)
            truth=.5*(f_extended(y+T)+f_extended(y-T))+.5*(primitive_extended(y+T)-primitive_extended(y-T))
            error+=float(np.sum(w*abs(verified.evaluate(e,x,T)-truth)**2))
        values.append(math.sqrt(max(0.,error)))
    change=abs(values[1]-values[0]);c=verified.certificate
    scale=float(Q(c['data_norm_enclosures']['displacement']['upper_exact']))+T*float(Q(c['data_norm_enclosures']['velocity']['upper_exact']))
    allowance=10*change+1e-10*(1+scale)
    if values[-1]>float(Q(c['uniform_graph_L2_bound_exact']))+allowance:
        raise ReferenceClaimContradiction('Independent path-wave measured error exceeds asserted bound plus diagnostic allowance')
    return dict(status='path_wave_reference_measured',orders=[96,192],graph_L2_errors=values,quadrature_change=change,
                quadrature_stable=change<=1e-8*(1+scale),
                diagnostic_allowance=allowance,scope='independent even-reflection evolution; measured norms and rounded corrected samples, not certified integrals')
