"""Fresh spatial pipeline with adaptive phase or rcond and common verifier B.

This returns a finite-band spectrum and a conditional spatial certificate. It
is not an end-to-end temporal/Poisson solution or a validated phase theorem.
"""
from dataclasses import dataclass,field
from fractions import Fraction as Q
import math,time
from metric_graph_solver import ResolutionError,certify_band_count
from metric_graph_solver.baseline import discover_baseline
from .discovery import discover_adaptive
from .retained import certify_retained

METHODS=('phase_adaptive','rcond_10','rcond_100')
DEFAULTS=dict(frequency_tolerance_times_graph_scale='2e-10',recovery_tolerance='1e-8',max_discovery_evaluations=20000,
 max_coverage_cells=4096,max_coverage_refinements=5,cluster_gap_scaled='1e-5',baseline_rcond_acceptance='1e-10',
 baseline_rank_tolerance='1e-9',max_taylor_terms=256,taylor_tolerance='1e-42',raw_span_bound_target='1e-8')


@dataclass
class SpatialResult:
    status:str='unresolved'
    stage:str='setup'
    spectrum:object=None
    spatial:dict=None
    discovery_diagnostics:dict=field(default_factory=dict)
    seconds:dict=field(default_factory=dict)
    reason:str|None=None


def solve_spatial(graph,cutoff,method='phase_adaptive',settings=None,progress=None):
    """Resolve all requested spatial obligations or return an explicit refusal.

    Whole-attempt deadlines belong to the owning process supervisor. This API
    itself has finite search/count/integration/helper construction budgets.
    """
    if method not in METHODS:raise ValueError('Unknown combined discovery method')
    opts=dict(DEFAULTS);opts.update(settings or {});result=SpatialResult();start=time.perf_counter();trace={}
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
        stage('common_retained_verification');t=time.perf_counter()
        spatial=certify_retained(s,digits=60,coverage_options=budget,
            integral_options=dict(tolerance=Q(opts['taylor_tolerance']),max_terms=opts['max_taylor_terms']),cluster_gap=float(opts['cluster_gap_scaled']))
        result.spatial=spatial;result.seconds['common_retained_verification']=time.perf_counter()-t
        gate=spatial['status']=='all_spatial_groups_enclosed' and spatial['all_raw_subspaces_nontrivially_bounded'] and all(Q(g['raw_subspace_distance_upper_exact'])<=Q(opts['raw_span_bound_target']) for g in spatial['groups'])
        result.status='resolved' if gate else 'spatial_bound_not_established'
    except ResolutionError as exc:
        result.reason=str(exc)
        if result.stage=='independent_coverage':result.status='coverage_unresolved'
        elif result.stage=='common_retained_verification':result.status='spatial_bound_not_established'
        else:
            recovery=['Cluster too large','near-nullspace','Graph normalization','Graph Gram','Recovered mode','Recovered modes','Cross-frequency','recovery requires']
            result.status='recovery_unresolved' if any(text in str(exc) for text in recovery) else 'discovery_unresolved'
    finally:
        result.discovery_diagnostics=trace;result.seconds['pipeline_total_excluding_graph_setup']=time.perf_counter()-start
    return result
