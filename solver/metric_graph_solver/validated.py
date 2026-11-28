"""Residual-based wave stopping for explicit real polynomial/trigonometric data.

Fraction interval arithmetic and Taylor remainder bounds validate the spatial
norms. The certificate concerns the exactly defined, vertex-conforming lifted
reconstruction, not unvalidated floating-point samples or uncertain input data.
"""
from dataclasses import dataclass
from fractions import Fraction as F
import math
import numpy as np

from .core import ResolutionError, discover, wave


def rational(x):
    if isinstance(x,(F,int)):
        return F(x)
    if not math.isfinite(x):
        raise ValueError("Finite real expression parameters required")
    return F(float(x))


@dataclass(frozen=True)
class Interval:
    lo: F
    hi: F

    def __post_init__(self):
        if self.lo>self.hi:
            raise ValueError("Reversed interval")
        # Outward rational rounding keeps non-point enclosures compact. Exact
        # points stay exact. This is an absolute 1e-80 grid, not float rounding.
        if self.lo!=self.hi:
            scale=10**80
            lower=self.lo*scale
            upper=self.hi*scale
            object.__setattr__(self,'lo',F(lower.numerator//lower.denominator,scale))
            object.__setattr__(self,'hi',F(-((-upper.numerator)//upper.denominator),scale))

    @staticmethod
    def point(x):
        q=rational(x)
        return Interval(q,q)

    def __add__(self,other):
        other=other if isinstance(other,Interval) else Interval.point(other)
        return Interval(self.lo+other.lo,self.hi+other.hi)
    __radd__=__add__

    def __neg__(self):
        return Interval(-self.hi,-self.lo)

    def __sub__(self,other):
        return self+-as_interval(other)

    def __rsub__(self,other):
        return as_interval(other)+-self

    def __mul__(self,other):
        other=as_interval(other)
        # Exact endpoints: avoid four identical products for point operands.
        # Still construct Interval so the same outward rounding is applied.
        if self.lo==self.hi:
            if other.lo==other.hi:
                value=self.lo*other.lo
                return Interval(value,value)
            if self.lo>=0:
                return Interval(self.lo*other.lo,self.lo*other.hi)
            return Interval(self.lo*other.hi,self.lo*other.lo)
        if other.lo==other.hi:
            if other.lo>=0:
                return Interval(self.lo*other.lo,self.hi*other.lo)
            return Interval(self.hi*other.lo,self.lo*other.lo)
        # Known signs identify the two extrema without all four products.
        if self.lo>=0:
            if other.lo>=0:return Interval(self.lo*other.lo,self.hi*other.hi)
            if other.hi<=0:return Interval(self.hi*other.lo,self.lo*other.hi)
            return Interval(self.hi*other.lo,self.hi*other.hi)
        if self.hi<=0:
            if other.lo>=0:return Interval(self.lo*other.hi,self.hi*other.lo)
            if other.hi<=0:return Interval(self.hi*other.hi,self.lo*other.lo)
            return Interval(self.lo*other.hi,self.lo*other.lo)
        if other.lo>=0:return Interval(self.lo*other.hi,self.hi*other.hi)
        if other.hi<=0:return Interval(self.hi*other.lo,self.lo*other.lo)
        products=[a*b for a in (self.lo,self.hi) for b in (other.lo,other.hi)]
        return Interval(min(products),max(products))
    __rmul__=__mul__

    def __truediv__(self,other):
        other=as_interval(other)
        if other.lo<=0<=other.hi:
            raise ResolutionError("Interval division through zero")
        return self*Interval(1/other.hi,1/other.lo)

    def report(self):
        return dict(lower_exact=str(self.lo),upper_exact=str(self.hi),
                    lower_display=float(self.lo),upper_display=float(self.hi),
                    authoritative="exact rational endpoints; display values rounded")


def as_interval(x):
    return x if isinstance(x,Interval) else Interval.point(x)


def sqrt_upper(q,digits=30):
    q=max(F(0),q)
    scale=10**digits
    integer=(q.numerator*scale**2+q.denominator-1)//q.denominator
    root=math.isqrt(integer)
    if root*root<integer:
        root+=1
    return F(root,scale)


def sqrt_lower(q,digits=30):
    q=max(F(0),q)
    scale=10**digits
    return F(math.isqrt(q.numerator*scale**2//q.denominator),scale)


class Integrals:
    """Exact rational Taylor intervals; no floating decisions determine a bound."""
    def __init__(self,tolerance=F(1,10**42),max_terms=256):
        self.tolerance=rational(tolerance)
        self.max_terms=max_terms
        if self.tolerance<=0 or not isinstance(max_terms,int) or max_terms<1:
            raise ValueError("Positive Taylor tolerance and integer term budget required")
        self.cache={}

    def pi(self):
        """Machin identity with exact alternating-series remainder enclosures."""
        if 'pi' not in self.cache:
            def atan_inverse(n):
                x=F(1,n);term=x;total=term
                for j in range(256):
                    following=-term*x*x*F(2*j+1,2*j+3)
                    if abs(following)<=F(1,10**85):
                        return Interval(total+min(F(0),following),total+max(F(0),following))
                    total+=following;term=following
                raise ResolutionError("Pi enclosure series budget exhausted")
            self.cache['pi']=16*atan_inverse(5)-4*atan_inverse(239)
        return self.cache['pi']

    def _sum(self,term,ratio):
        total=term
        for j in range(self.max_terms):
            following=term*ratio(j)
            error=abs(following)
            if error<=self.tolerance:
                return Interval(total-error,total+error)
            total+=following
            term=following
        raise ResolutionError("Validated Taylor term budget exhausted")

    def trig(self,kind,z):
        if kind not in ('sin','cos'):
            raise ValueError(kind)
        z=rational(z)
        key=(kind,z)
        if key not in self.cache:
            radius=F(0)
            sign=1
            reduced_kind=kind
            if abs(z)>1:
                pi=self.pi()
                center=(pi.lo+pi.hi)/2
                quotient=2*z/center+F(1,2)
                quarters=quotient.numerator//quotient.denominator
                reduced=Interval.point(z)-quarters*pi/2
                z=(reduced.lo+reduced.hi)/2
                radius=(reduced.hi-reduced.lo)/2
                # Exact addition identities. Any integer quadrant is valid;
                # choosing the nearest one only accelerates the Taylor sum.
                transformations=(('sin',1),('cos',1),('sin',-1),('cos',-1)) if kind=='sin' else (
                    ('cos',1),('sin',-1),('cos',-1),('sin',1))
                reduced_kind,sign=transformations[quarters%4]
            if reduced_kind=='cos':
                value=self._sum(F(1),lambda j:-z*z/((2*j+1)*(2*j+2)))
            else:
                value=self._sum(z,lambda j:-z*z/((2*j+2)*(2*j+3)))
            if sign<0:
                value=-value
            # Sine/cosine are 1-Lipschitz. This propagates pi uncertainty without
            # treating a rounded multiple of pi as exact argument reduction.
            value=Interval(max(F(-1),value.lo-radius),min(F(1),value.hi+radius))
            self.cache[key]=value
        return self.cache[key]

    def moment(self,kind,p,k,L):
        key=(kind,p,k,L)
        if key not in self.cache:
            z=k*L
            if abs(z)>max(1,p+1):
                sine,cosine=self.trig('sin',z),self.trig('cos',z)
                c,s=sine/z,(1-cosine)/z
                for j in range(1,p+1):
                    c,s=sine/z-j*s/z,-cosine/z+j*c/z
                value=(c if kind=='cos' else s)*L**(p+1)
            elif kind=='cos':
                value=self._sum(L**(p+1)/F(p+1),lambda j:
                    -z*z*(p+2*j+1)/((2*j+1)*(2*j+2)*(p+2*j+3)))
            else:
                value=self._sum(k*L**(p+2)/F(p+2),lambda j:
                    -z*z*(p+2*j+2)/((2*j+2)*(2*j+3)*(p+2*j+4)))
            self.cache[key]=value
        return self.cache[key]


class Expression:
    """Internal real interval-coefficient polynomial plus sine/cosine terms."""
    def __init__(self,polynomial=(),terms=()):
        self.polynomial=[as_interval(a) for a in polynomial]
        self.terms={}
        for kind,k,a in terms:
            k,a=rational(k),as_interval(a)
            if k<0:
                k=-k
                if kind=='sin':
                    a=-a
            if not k:
                if kind=='cos':
                    if not self.polynomial:
                        self.polynomial=[Interval.point(0)]
                    self.polynomial[0]=self.polynomial[0]+a
                continue
            self.terms[kind,k]=self.terms.get((kind,k),Interval.point(0))+a

    def scaled(self,a):
        return Expression([p*a for p in self.polynomial],[(kind,k,p*a) for (kind,k),p in self.terms.items()])

    def __add__(self,other):
        size=max(len(self.polynomial),len(other.polynomial))
        p=[(self.polynomial[i] if i<len(self.polynomial) else Interval.point(0))+
           (other.polynomial[i] if i<len(other.polynomial) else Interval.point(0)) for i in range(size)]
        return Expression(p,[(kind,k,a) for (kind,k),a in list(self.terms.items())+list(other.terms.items())])

    def value(self,x,engine,derivative=0):
        x=rational(x)
        result=Interval.point(0)
        for i,a in enumerate(self.polynomial):
            if i>=derivative:
                result+=a*F(math.factorial(i),math.factorial(i-derivative))*x**(i-derivative)
        for (kind,k),a in self.terms.items():
            if derivative==0:
                result+=a*engine.trig(kind,k*x)
            elif derivative==1:
                result+=a*k*engine.trig('cos' if kind=='sin' else 'sin',k*x)*(1 if kind=='sin' else -1)
            else:
                raise ValueError("Only value and first derivative evaluation supported")
        return result

    def norm_squared(self,L,engine):
        total=Interval.point(0)
        # A zero midpoint is insufficient: skip only the exact interval [0,0].
        polynomial=[(i,a) for i,a in enumerate(self.polynomial) if a.lo!=0 or a.hi!=0]
        terms=[(key,a) for key,a in self.terms.items() if a.lo!=0 or a.hi!=0]
        for position,(i,a) in enumerate(polynomial):
            for j,b in polynomial[position:]:
                total+=a*b*(1 if i==j else 2)*L**(i+j+1)/F(i+j+1)
            for (kind,k),b in terms:
                total+=2*a*b*engine.moment(kind,i,k,L)
        for i,((kind,k),a) in enumerate(terms):
            for j in range(i,len(terms)):
                (other,q),b=terms[j]
                if kind==other:
                    moment=(engine.moment('cos',0,k-q,L)+
                            engine.moment('cos',0,k+q,L)*(1 if kind=='cos' else -1))/2
                elif kind=='sin':
                    moment=(engine.moment('sin',0,k+q,L)+engine.moment('sin',0,k-q,L))/2
                else:
                    moment=(engine.moment('sin',0,q+k,L)+engine.moment('sin',0,q-k,L))/2
                total+=a*b*moment*(1 if i==j else 2)
        return total


@dataclass(frozen=True)
class EdgeData:
    """Exact real input expression; tuple entries are converted to rationals.

    sine/cosine entries are (amplitude, frequency). Fraction inputs preserve exact
    rational constants. Float inputs mean their exact binary64 values, not pi.
    """
    polynomial: tuple=()
    sine: tuple=()
    cosine: tuple=()

    def __post_init__(self):
        object.__setattr__(self,'polynomial',tuple(rational(a) for a in self.polynomial))
        object.__setattr__(self,'sine',tuple((rational(a),rational(k)) for a,k in self.sine))
        object.__setattr__(self,'cosine',tuple((rational(a),rational(k)) for a,k in self.cosine))

    def expression(self):
        return Expression(self.polynomial,[('sin',k,a) for a,k in self.sine]+[('cos',k,a) for a,k in self.cosine])

    def __call__(self,x):
        result=sum(float(rational(a))*np.asarray(x)**j for j,a in enumerate(self.polynomial))
        result+=sum(float(rational(a))*np.sin(float(rational(k))*np.asarray(x)) for a,k in self.sine)
        result+=sum(float(rational(a))*np.cos(float(rational(k))*np.asarray(x)) for a,k in self.cosine)
        return result


def _norm(fields,graph,engine):
    squared=sum((f.norm_squared(rational(e.length),engine) for f,e in zip(fields,graph.edges)),Interval.point(0))
    if squared.hi<0:
        raise ResolutionError("Inconsistent negative squared-norm enclosure")
    return Interval(sqrt_lower(squared.lo),sqrt_upper(squared.hi))


def _lift(spectrum,engine,vertex_policy='length_aware'):
    graph=spectrum.graph
    if vertex_policy not in ('length_aware','mean'):
        raise ValueError("Vertex policy must be length_aware or mean")
    frequencies=[rational(k) for k in spectrum.frequencies]
    raw=[]
    for edge in graph.edges:
        j=len(raw)
        edge_modes=[Expression([value]) for value in spectrum.basis(edge.id,0.)[:len(graph.components)]]
        for block in spectrum.blocks:
            edge_modes.extend(Expression(terms=[('sin',block.k,A),('cos',block.k,B)])
                              for A,B in block.coefficients[2*j:2*j+2].T)
        raw.append(edge_modes)
    corrected=[[None for k in frequencies] for e in graph.edges]
    residual=[[None for k in frequencies] for e in graph.edges]
    targets=[[None for k in frequencies] for e in graph.edges]
    for mode,k in enumerate(frequencies):
        target_values,target_slopes={},{}
        for endpoints in graph.endpoints.values():
            values,slopes=[],[]
            for j,end in endpoints:
                e=graph.edges[j]
                x=e.length if end else 0.
                if vertex_policy=='mean':
                    values.append(rational(float(spectrum.basis(e.id,x)[mode])))
                    slopes.append(rational(float(spectrum.basis(e.id,x,derivative=1)[mode]))*(-1 if end else 1))
                else:
                    value=raw[j][mode].value(x,engine)
                    slope=raw[j][mode].value(x,engine,1)
                    values.append((value.lo+value.hi)/2)
                    slopes.append((slope.lo+slope.hi)/2*(-1 if end else 1))
            if vertex_policy=='mean':
                common=sum(values,F(0))/len(values)
                mean_slope=sum(slopes,F(0))/len(slopes)
                outgoing=[slope-mean_slope for slope in slopes]
            else:
                # Keep value/slope corrections off short edges where possible:
                # cubic second derivatives amplify endpoint errors as 1/L².
                anchor=min(range(len(endpoints)),key=lambda i:graph.edges[endpoints[i][0]].length)
                adjust=max(range(len(endpoints)),key=lambda i:graph.edges[endpoints[i][0]].length)
                common=values[anchor]
                outgoing=slopes.copy()
                outgoing[adjust]-=sum(slopes,F(0))
            for endpoint,slope in zip(endpoints,outgoing):
                target_values[endpoint]=common
                target_slopes[endpoint]=slope*(-1 if endpoint[1] else 1)
        for j,edge in enumerate(graph.edges):
            L=rational(edge.length)
            targets[j][mode]=dict(start_value=str(target_values[j,False]),end_value=str(target_values[j,True]),
                                  start_derivative=str(target_slopes[j,False]),end_derivative=str(target_slopes[j,True]))
            original=raw[j][mode]
            v0=Interval.point(target_values[j,False])-original.value(0,engine)
            v1=Interval.point(target_values[j,True])-original.value(L,engine)
            d0=Interval.point(target_slopes[j,False])-original.value(0,engine,1)
            d1=Interval.point(target_slopes[j,True])-original.value(L,engine,1)
            p=[v0,d0,3*(v1-v0)/(L*L)-(2*d0+d1)/L,2*(v0-v1)/(L**3)+(d0+d1)/(L*L)]
            corrected[j][mode]=original+Expression(p)
            r=[-k*k*a for a in p]
            r[0]=r[0]-2*p[2]
            r[1]=r[1]-6*p[3]
            residual[j][mode]=Expression(r)
    return frequencies,corrected,residual,targets


@dataclass
class VerifiedWave:
    original: object
    corrected_modes: list
    frequencies: list
    displacement_coefficients: list
    velocity_coefficients: list
    engine: Integrals
    horizon: F
    certificate: dict
    vertex_targets: list

    def evaluate_interval(self,edge_id,x,time):
        graph=self.original.spectrum.graph
        j=next((j for j,e in enumerate(graph.edges) if e.id==edge_id),None)
        if j is None:
            raise KeyError(edge_id)
        x,t=rational(x),rational(time)
        if not 0<=x<=rational(graph.edges[j].length) or abs(t)>self.horizon:
            raise ValueError("Evaluation outside certified edge or time interval")
        result=Interval.point(0)
        for mode,k in enumerate(self.frequencies):
            f,g=self.displacement_coefficients[mode],self.velocity_coefficients[mode]
            if not f and not g:
                continue
            a=f+g*t if not k else f*self.engine.trig('cos',k*t)+g*self.engine.trig('sin',k*t)/k
            result+=a*self.corrected_modes[j][mode].value(x,self.engine)
        return result

    def evaluate(self,edge_id,x,time):
        """Ordinary rounded samples; evaluate_interval supplies rigorous boxes."""
        graph=self.original.spectrum.graph
        j=next((j for j,e in enumerate(graph.edges) if e.id==edge_id),None)
        if j is None:
            raise KeyError(edge_id)
        x=np.asarray(x,dtype=float)
        if np.any(~np.isfinite(x)) or np.any(x<0) or np.any(x>graph.edges[j].length) or abs(rational(time))>self.horizon:
            raise ValueError("Evaluation outside certified edge or time interval")
        result=np.zeros_like(x)
        for amplitude,expression in zip(self.original.amplitudes(float(time)).real,self.corrected_modes[j]):
            values=sum(float((a.lo+a.hi)/2)*x**i for i,a in enumerate(expression.polynomial))
            for (kind,k),a in expression.terms.items():
                values+=float((a.lo+a.hi)/2)*(np.sin(float(k)*x) if kind=='sin' else np.cos(float(k)*x))
            result+=amplitude*values
        return result


def verify_wave(solution,displacement,velocity,time_horizon,atol=1e-10,rtol=0.,
                taylor_tolerance=F(1,10**42),max_terms=256,vertex_policy='length_aware'):
    """Bound the full lifted wave error uniformly for |t|<=time_horizon.

    Absolute graph-L2 target is atol+rtol*(||f||+T||g||). The relative scale is
    fixed initial data, never the possibly vanishing instantaneous solution.
    """
    graph=solution.spectrum.graph
    ids={e.id for e in graph.edges}
    if set(displacement)!=ids or set(velocity)!=ids or any(not isinstance(d,EdgeData) for d in list(displacement.values())+list(velocity.values())):
        raise ValueError("Verification requires one explicit real EdgeData expression per edge")
    T,a,r=map(rational,(time_horizon,atol,rtol))
    if T<0 or a<0 or r<0 or a+r<=0:
        raise ValueError("Nonnegative horizon/tolerances and a positive target required")
    if any(np.any(p.values.imag!=0) for p in (solution.displacement,solution.velocity)):
        raise ValueError("This first verified route supports real data and real modal coefficients")
    engine=Integrals(taylor_tolerance,max_terms)
    frequencies,modes,residual,targets=_lift(solution.spectrum,engine,vertex_policy)
    f=[rational(v.real) for v in solution.displacement.values]
    g=[rational(v.real) for v in solution.velocity.values]
    fdata=[displacement[e.id].expression() for e in graph.edges]
    gdata=[velocity[e.id].expression() for e in graph.edges]
    def mismatch(data,coefficients):
        return _norm([datum+sum((m.scaled(-c) for m,c in zip(edge_modes,coefficients)),Expression())
                      for datum,edge_modes in zip(data,modes)],graph,engine)
    initial_f,initial_g=mismatch(fdata,f),mismatch(gdata,g)
    residual_upper=F(0)
    for mode,k in enumerate(frequencies):
        norm=_norm([edge_residual[mode] for edge_residual in residual],graph,engine).hi
        amplitude=abs(f[mode])+abs(g[mode])*(T if not k else min(T,1/k))
        residual_upper+=amplitude*norm
    bound=initial_f.hi+T*initial_g.hi+T*T*residual_upper/2
    f_norm,g_norm=_norm(fdata,graph,engine),_norm(gdata,graph,engine)
    scale_lower=f_norm.lo+T*g_norm.lo
    target_lower=a+r*scale_lower
    certificate=dict(status="requested_accuracy_established" if bound<=target_lower else "accuracy_not_established",
        uniform_graph_L2_bound_exact=str(bound),uniform_graph_L2_bound_display=float(bound),
        conservative_target_exact=str(target_lower),conservative_target_display=float(target_lower),
        requested_atol_exact=str(a),requested_rtol_exact=str(r),
        initial_data_scale_lower_exact=str(scale_lower),
        data_norm_enclosures=dict(displacement=f_norm.report(),velocity=g_norm.report()),
        time_horizon_exact=str(T),initial_displacement_error=initial_f.report(),initial_velocity_error=initial_g.report(),
        equation_residual_uniform_upper_exact=str(residual_upper),equation_residual_uniform_upper_display=float(residual_upper),
        residual_contribution_display=float(T*T*residual_upper/2),
        relative_scale="initial displacement norm + horizon * initial velocity norm",
        scope="vertex-conforming lifted mathematical reconstruction for exact specified real expressions/input-float graph",
        output_evaluation="evaluate_interval gives rational sample enclosures; ordinary midpoint samples are rounded",
        assumptions="fixed nonnegative self-adjoint Kirchhoff-Neumann Laplacian; residual stability and lift proof in milestone 3",
        coverage=solution.spectrum.coverage_certificate,
        coverage_record_origin="stored discovery record; not recomputed by wave verification and not a premise of its residual bound",
        precision=dict(taylor_remainder_tolerance_exact=str(engine.tolerance),max_taylor_terms=engine.max_terms))
    certificate['vertex_policy']=vertex_policy
    return VerifiedWave(solution,modes,frequencies,f,g,engine,T,certificate,targets)


@dataclass
class AdaptiveWaveResult:
    solution: VerifiedWave | None
    history: list
    status: str


def solve_wave_verified(graph,displacement,velocity,cutoffs,time_horizon,atol=1e-10,rtol=0.,
                        discovery_options=None,verification_options=None):
    """Try a finite, explicit increasing cutoff schedule and stop only on a bound."""
    if not isinstance(cutoffs,(tuple,list,np.ndarray)):
        raise ValueError("Cutoffs must be an explicitly finite sequence")
    cutoffs=tuple(cutoffs)
    if not cutoffs or any(not math.isfinite(k) or k<=0 for k in cutoffs) or any(b<=a for a,b in zip(cutoffs,cutoffs[1:])):
        raise ValueError("Supply a finite strictly increasing positive cutoff schedule")
    history=[]
    result=None
    for cutoff in cutoffs:
        try:
            spectrum=discover(graph,cutoff,**(discovery_options or {}))
            candidate=wave(spectrum,displacement,velocity)
            result=verify_wave(candidate,displacement,velocity,time_horizon,atol,rtol,**(verification_options or {}))
        except ResolutionError as exc:
            history.append(dict(cutoff=cutoff,status="unresolved",reason=str(exc)))
            return AdaptiveWaveResult(result,history,"unresolved")
        history.append(dict(cutoff=cutoff,positive_modes=spectrum.count_estimate,**result.certificate))
        if result.certificate['status']=='requested_accuracy_established':
            return AdaptiveWaveResult(result,history,"requested_accuracy_established")
    return AdaptiveWaveResult(result,history,"schedule_exhausted_accuracy_not_established")
