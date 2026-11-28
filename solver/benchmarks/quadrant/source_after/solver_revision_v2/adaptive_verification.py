"""Spatial revision D: direct sufficient certificate, then retained fallback.

This returns a finite-band spectrum and a conditional spatial certificate. It
is not an end-to-end temporal/Poisson solution or a validated phase theorem.
"""
from dataclasses import dataclass,field
from fractions import Fraction as Q
import math,time
from metric_graph_solver import ResolutionError,certify_band_count,certify_spatial
from metric_graph_solver.baseline import discover_baseline
from .discovery import discover_adaptive
from .retained import certify_retained

from .combined import METHODS,DEFAULTS,SpatialResult

# Keep C frozen. This additive pipeline preserves its discovery/count stages.
@dataclass
class PolicyResult(SpatialResult):
    verification_attempts:list=field(default_factory=list)
    selected_verifier:str|None=None


def certificate_meets_target(report,target):
    """The same complete acceptance predicate used by C, never sampled error."""
    return (report['status']=='all_spatial_groups_enclosed'
        and report['all_raw_subspaces_nontrivially_bounded']
        and all(Q(g['raw_subspace_distance_upper_exact'])<=Q(target) for g in report['groups']))


def verify_adaptively(s,opts,attempts,stage):
    """Try two sufficient proof routes on the same public spectrum.

    The caller's single process deadline covers both routes. ResolutionError
    means that a sufficient check failed, never permission to accept a field.
    Unexpected exceptions propagate for investigation.
    """
    arguments=dict(coverage_options=dict(max_cells=opts['max_coverage_cells'],max_refinements=opts['max_coverage_refinements']),
        integral_options=dict(tolerance=Q(opts['taylor_tolerance']),max_terms=opts['max_taylor_terms']),
        cluster_gap=float(opts['cluster_gap_scaled']))
    last=None
    for name,verify in [('direct',certify_spatial),('retained_B',certify_retained)]:
        stage('verification_'+name);t=time.perf_counter()
        attempt=dict(verifier=name,accepted=False)
        attempts.append(attempt)
        try:
            last=verify(s,**arguments,**(dict(digits=60) if name=='retained_B' else {}))
            attempt['certificate']=last
            attempt['accepted']=certificate_meets_target(last,opts['raw_span_bound_target'])
        except ResolutionError as exc:
            last=None;attempt['reason']=str(exc)
        finally:
            attempt['seconds']=time.perf_counter()-t
        if attempt['accepted']:return last,name
    return last,None


def solve_spatial(graph,cutoff,method='phase_adaptive',settings=None,progress=None):
    """Resolve all requested spatial obligations or return an explicit refusal.

    Whole-attempt deadlines belong to the owning process supervisor. This API
    itself has finite search/count/integration/helper construction budgets.
    """
    if method not in METHODS:raise ValueError('Unknown combined discovery method')
    opts=dict(DEFAULTS);opts.update(settings or {});result=PolicyResult();start=time.perf_counter();trace={}
    def stage(name):
        result.stage=name
        if progress:progress(dict(stage=name,elapsed_seconds=time.perf_counter()-start))
    try:
        stage('discovery_and_shared_recovery');t=time.perf_counter()
        parameters=dict(frequency_tolerance=float(opts['frequency_tolerance_times_graph_scale'])/graph.scale,
            recovery_tolerance=float(opts['recovery_tolerance']),max_evaluations=opts['max_discovery_evaluations'],verify_coverage=False)
        if method=='phase_adaptive':s=discover_adaptive(graph,cutoff,phase_precisions=(60,90),diagnostics=trace,**parameters)
        else:
            divisor=10 if method=='rcond_10' else 100
            total=float(sum((Q(e.length) for e in graph.edges),Q(0)))
            s=discover_baseline(graph,cutoff,scan_step=math.pi/(divisor*total),rcond_acceptance=float(opts['baseline_rcond_acceptance']),rank_tolerance=float(opts['baseline_rank_tolerance']),**parameters)
            trace.update(s.search_diagnostics)
        result.spectrum=s;result.seconds['discovery_and_shared_recovery']=time.perf_counter()-t
        stage('independent_coverage');t=time.perf_counter()
        budget=dict(max_cells=opts['max_coverage_cells'],max_refinements=opts['max_coverage_refinements'])
        count=certify_band_count(graph,cutoff,**budget)
        if count.positive_count!=s.count_estimate or count.positive_count!=sum(b.size for b in s.blocks):
            raise ResolutionError('Independent count differs from actual returned dimension')
        s.coverage_certificate=count.report();s.status='independent band count established; see separate spatial certificate'
        result.seconds['independent_coverage']=time.perf_counter()-t
        t=time.perf_counter()
        spatial,selected=verify_adaptively(s,opts,result.verification_attempts,stage)
        result.spatial=spatial;result.selected_verifier=selected
        result.seconds['adaptive_verification']=time.perf_counter()-t
        for attempt in result.verification_attempts:
            result.seconds['verification_'+attempt['verifier']]=attempt['seconds']
        result.status='resolved' if selected else 'spatial_bound_not_established'
        if not selected:result.reason='Neither sufficient verification route established the requested contract'
    except ResolutionError as exc:
        result.reason=str(exc)
        if result.stage=='independent_coverage':result.status='coverage_unresolved'
        elif result.stage.startswith('verification_'):result.status='spatial_bound_not_established'
        else:
            recovery=['Cluster too large','near-nullspace','Graph normalization','Graph Gram','Recovered mode','Recovered modes','Cross-frequency','recovery requires']
            result.status='recovery_unresolved' if any(text in str(exc) for text in recovery) else 'discovery_unresolved'
    finally:
        result.discovery_diagnostics=trace;result.seconds['pipeline_total_excluding_graph_setup']=time.perf_counter()-start
    return result
