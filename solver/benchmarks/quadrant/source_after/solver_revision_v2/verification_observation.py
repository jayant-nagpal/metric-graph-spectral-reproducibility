"""Diagnostic-only observation of unchanged E's verification work.

Scoped patches belong to one owned child. No numerical parameter is changed.
Inclusive times overlap. Call-triggered partial records are never acceptance.
"""
from functools import wraps
from fractions import Fraction as Q
from unittest.mock import patch
import hashlib,json,time
from .observation import Observation


def count_key(graph,cutoff,options):
    vertices={v:i for i,v in enumerate(graph.endpoints)}
    value=dict(edges=[(e.id,vertices[e.start],vertices[e.end],str(Q(e.length))) for e in graph.edges],
        endpoints=[list(p) for p in graph.endpoints.values()],components=list(graph.components),
        cutoff=str(Q(float(cutoff))),max_cells=options.get('max_cells',4096),max_refinements=options.get('max_refinements',5))
    return hashlib.sha256(json.dumps(value,sort_keys=True).encode()).hexdigest()


class VerificationObservation(Observation):
    def __init__(self,*args,**kwargs):
        self.count_keys={}
        super().__init__(*args,**kwargs)

    def snapshot(self):
        value=super().snapshot();value['count_keys']=self.count_keys
        value['distinct_count_keys']=len(self.count_keys)
        return value

    def count_wrapper(self,original):
        @wraps(original)
        def observed(graph,cutoff,**options):
            key=count_key(graph,cutoff,options)
            row=self.count_keys.setdefault(key,dict(cutoff_exact=str(Q(float(cutoff))),edges=len(graph.edges),
                calls=0,completed=0,failed=0,wall_seconds=0.,cpu_seconds=0.))
            row['calls']+=1;wall=time.perf_counter();cpu=time.process_time()
            try:
                result=self.wrapper(original,'band_count',lambda a,k:dict(key=key,cutoff_exact=row['cutoff_exact'],edges=row['edges']))(graph,cutoff,**options)
                row['completed']+=1
                return result
            except BaseException:row['failed']+=1;raise
            finally:
                row['wall_seconds']+=time.perf_counter()-wall;row['cpu_seconds']+=time.process_time()-cpu
                self.flush()
        return observed

    def __enter__(self):
        from . import subdivision,retained
        from metric_graph_solver import spatial_assurance
        def install(owner,attribute,name,event=False):
            self.stack.enter_context(patch.object(owner,attribute,self.wrapper(getattr(owner,attribute),name,event=event)))
        for owner in [subdivision,spatial_assurance]:
            self.stack.enter_context(patch.object(owner,'certify_band_count',self.count_wrapper(owner.certify_band_count)))
        install(subdivision,'certify_spatial','spatial_certificate',True)
        install(subdivision,'certify_mapped','mapped_certificate',True)
        install(spatial_assurance,'_lift','conforming_lift',True)
        install(subdivision,'_lift','transfer_lift',True)
        install(retained,'refine_block','reduced_helper_refinement')
        install(spatial_assurance.Expression,'norm_squared','field_squared_norm')
        install(subdivision.Integrals,'moment','integral_moment')
        self.flush(True)
        return self
