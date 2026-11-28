"""Scoped diagnostic wrappers; no tolerance or numerical-result changes.

Use only in one owned, single-task child process. Times are inclusive: nested
operation totals must not be added to their parents. A live snapshot is
diagnostic evidence and cannot serve as an accepted solver result.
"""
from contextlib import ExitStack
from functools import wraps
from pathlib import Path
from unittest.mock import patch
import os, platform, time
import mpmath
import numpy as np
from study_harness.worker import atomic


class Observation:
    def __init__(self, path=None, heartbeat_seconds=.5):
        self.path=Path(path) if path else None
        self.heartbeat_seconds=heartbeat_seconds
        self.started=time.perf_counter();self.cpu_started=time.process_time()
        self.last_write=-float('inf');self.operations={};self.active=[]
        self.events=[];self.stack=ExitStack();self.closed=False

    def snapshot(self):
        wall=time.perf_counter();cpu=time.process_time()
        return dict(scope='diagnostics only; inclusive operation times; no partial acceptance',
            wall_seconds=wall-self.started,cpu_seconds=cpu-self.cpu_started,
            operations=self.operations,
            active=[dict(operation=x['operation'],metadata=x['metadata'],
                wall_seconds=wall-x['wall'],cpu_seconds=cpu-x['cpu']) for x in self.active],
            events=self.events,closed=self.closed,
            environment=dict(python=platform.python_version(),machine=platform.machine(),
                logical_cpus=os.cpu_count(),mpmath=mpmath.__version__,numpy=np.__version__,
                thread_settings={k:os.environ.get(k) for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS']}))

    def flush(self, force=False):
        now=time.perf_counter()
        if self.path and (force or now-self.last_write>=self.heartbeat_seconds):
            atomic(self.path,self.snapshot());self.last_write=now

    def wrapper(self, original, name, metadata=None, event=False):
        @wraps(original)
        def observed(*args,**kwargs):
            data=metadata(args,kwargs) if metadata else {}
            record=self.operations.setdefault(name,dict(calls=0,completed=0,failed=0,wall_seconds=0.,cpu_seconds=0.))
            record['calls']+=1
            token=dict(operation=name,metadata=data,wall=time.perf_counter(),cpu=time.process_time())
            self.active.append(token)
            if event:self.events.append(dict(event='begin',operation=name,metadata=data,wall_seconds=token['wall']-self.started))
            self.flush(force=event)
            try:
                value=original(*args,**kwargs);record['completed']+=1
                return value
            except BaseException:
                record['failed']+=1;raise
            finally:
                record['wall_seconds']+=time.perf_counter()-token['wall']
                record['cpu_seconds']+=time.process_time()-token['cpu']
                self.active.pop()
                if event:self.events.append(dict(event='end',operation=name,metadata=data,wall_seconds=time.perf_counter()-self.started))
                self.flush(force=event)
        return observed

    def __enter__(self):
        from metric_graph_solver import baseline,precision
        from . import discovery,retained,adaptive_verification
        def install(owner,attribute,name,metadata=None,event=False):
            self.stack.enter_context(patch.object(owner,attribute,self.wrapper(getattr(owner,attribute),name,metadata,event)))
        def recovery_metadata(args,kwargs):
            return dict(matrix_dimension=2*len(args[0].edges),directions=args[2],
                digits=kwargs.get('digits',args[3] if len(args)>3 else 60),window=list(args[1]))
        def mp_metadata(args,kwargs):
            return dict(digits=args[0].dps,rows=args[1].rows,columns=args[1].cols)
        install(discovery,'_recover_windows','recovery_total',event=True)
        install(baseline,'_recover_windows','recovery_total',event=True)
        install(precision,'recover','recovery_block_high_precision',recovery_metadata,True)
        install(discovery.PhaseCounter,'floating','phase_query_float')
        install(discovery.PhaseCounter,'high_precision','phase_query_high_precision',lambda a,k:dict(digits=a[2]))
        install(retained,'refine_block','helper_block_refinement',lambda a,k:dict(matrix_dimension=2*len(a[0].edges),directions=a[1].size),True)
        install(adaptive_verification,'certify_spatial','direct_certificate',event=True)
        install(adaptive_verification,'certify_retained','retained_certificate',event=True)
        install(np.linalg,'svd','numpy_svd_top_level')
        install(type(mpmath.mp),'svd','mp_svd',mp_metadata)
        install(type(mpmath.mp),'eig','mp_eig',mp_metadata)
        self.flush(True)
        return self

    def __exit__(self,*error):
        self.stack.__exit__(*error);self.closed=True;self.flush(True)
