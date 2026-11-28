"""Local higher-precision recovery for ill-conditioned close spectral levels.

Discovery remains independent. Precision is spent only in already found windows.
This improves numerical accuracy but does not establish an exact multiplicity.
"""
import numpy as np

from .core import ResolutionError


def recover(graph, window, size, digits=60):
    try:
        import mpmath
    except ImportError as exc:
        raise ResolutionError("Close-mode recovery requires the optional mpmath dependency") from exc
    mp = mpmath.mp.clone()
    mp.dps = digits
    n = 2*len(graph.edges)

    def matrix(k, derivative=False):
        values,fluxes = {},{}
        for j,edge in enumerate(graph.edges):
            L=mp.mpf(float(edge.length))
            s,c=mp.sin(k*L),mp.cos(k*L)
            for end in (False,True):
                v,f=mp.matrix(1,n),mp.matrix(1,n)
                if derivative:
                    if end:
                        v[2*j],v[2*j+1]=L*c,-L*s
                        f[2*j],f[2*j+1]=L*s,L*c
                elif end:
                    v[2*j],v[2*j+1],f[2*j],f[2*j+1]=s,c,-c,s
                else:
                    v[2*j+1],f[2*j]=1,1
                values[j,end],fluxes[j,end]=v,f
        rows=[]
        for pairs in graph.endpoints.values():
            rows.extend(values[p]-values[pairs[0]] for p in pairs[1:])
            rows.append(sum((fluxes[p] for p in pairs),mp.matrix(1,n)))
        return mp.matrix([[row[j] for j in range(n)] for row in rows])

    a,b=map(mp.mpf,window)
    k=(a+b)/2
    for _ in range(40):
        U,s,V=mp.svd(matrix(k))
        derivative=matrix(k,True)
        slopes=[sum(U[r,i]*derivative[r,c]*V[i,c] for r in range(n) for c in range(n))
                for i in range(n-size,n)]
        denom=sum(d*d for d in slopes)
        if not denom:
            break
        step=sum(s[n-size+i]*d for i,d in enumerate(slopes))/denom
        candidate=k-step
        if not a<candidate<b:
            break
        new=mp.svd(matrix(candidate),compute_uv=False)
        if sum(new[i]**2 for i in range(n-size,n))>=sum(s[i]**2 for i in range(n-size,n)):
            break
        k=candidate
        if abs(step)<mp.mpf(10)**(-digits+10)*max(1,abs(k)):
            break
    _,s,V=mp.svd(matrix(k))
    Z=np.array([[float(V[i,j]) for i in range(n-size,n)] for j in range(n)])
    return float(k),Z,dict(recovery_decimal_digits=digits,
                           higher_precision_frequency=mp.nstr(k,digits),
                           higher_precision_retained_singular_max=mp.nstr(max(s[n-size:]),12))
