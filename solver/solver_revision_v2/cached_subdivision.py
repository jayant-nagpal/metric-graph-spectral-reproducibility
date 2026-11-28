"""Additive F/G candidates: identical exact count proofs, reused per attempt.

F keeps the full direct-first route. G additionally stops direct verification
when one group establishes that its all-group target cannot be met. Accepted
helper verification and complete original-edge public transfer are unchanged.
"""
from fractions import Fraction as Q
import math,time
from metric_graph_solver import ResolutionError
from .subdivision import (contract,pullback,solve_spatial as original_E,build_retained,
    fingerprint,raw_fields,gram_lower,field_norm_squared,Integrals,_lift,
    sqrt_lower,sqrt_upper,rational,PolicyResult,DEFAULTS,certificate_meets_target,discover_adaptive)
from .count_witnesses import CountWitnesses
from .cached_spatial import certify_spatial,DirectBoundInsufficient

def certify_mapped(public,helper,records,spatial_verifier,**arguments):
    """Same retained-B residual/Gram/gap transfer, on ORIGINAL edges.

    Helper generation differs. The complete corrected-helper minus public field
    is enclosed, including all coordinate-pullback and rounding differences.
    """
    before=fingerprint(public);result=spatial_verifier(helper,**arguments)
    engine=Integrals(**(arguments.get('integral_options') or {}));_,corrected,_,_=_lift(helper,engine)
    raw=raw_fields(public);graph=public.graph
    for group in result['groups']:
        if group['status']!='spatial_group_enclosed':continue
        indices=group['mode_indices'];shapes=[[e[i] for e in raw] for i in indices];lower=gram_lower(shapes,graph,engine)
        difference=sum((max(Q(0),field_norm_squared([h[i]+p[i].scaled(-1) for h,p in zip(corrected,raw)],graph,engine).hi) for i in indices),Q(0))
        group['internal_raw_transfer']=dict(raw_gram_lower_exact=group['raw_mode_gram_lower_exact'],correction_squared_upper_exact=group['correction_frobenius_squared_upper_exact'],raw_subspace_distance_upper_exact=group['raw_subspace_distance_upper_exact'])
        distance=None
        if lower>0 and sqrt_lower(lower)>0:
            distance=(sqrt_upper(Q(group['residual_frobenius_squared_upper_exact']))/Q(group['outside_gap_lower_exact'])+sqrt_upper(difference))/sqrt_lower(lower)
        group.update(raw_mode_gram_lower_exact=str(lower),correction_frobenius_squared_upper_exact=str(difference),
            raw_subspace_distance_upper_exact=str(min(Q(1),distance)) if distance is not None else None,
            raw_subspace_distance_upper_display=float(min(Q(1),distance)) if distance is not None else None,
            raw_subspace_nontrivial_bound=distance is not None and distance<1,
            transfer_difference='complete corrected mapped helper minus original-edge fixed public field',
            reported_frequency_displacement_upper_exact=str(max(abs(helper.frequencies[i]-rational(public.frequencies[i])) for i in indices)))
    if fingerprint(public)!=before:raise ResolutionError('Public fields changed during mapped verification')
    result.update(all_raw_subspaces_nontrivially_bounded=all(g.get('raw_subspace_nontrivial_bound',False) for g in result['groups']),
       representation='reduced helper mapped to original graph, full retained-B transfer',public_spectrum_sha256=before,
       public_spectrum_unchanged=True,retained_construction=records,limits='conditional original count/Gram/gap/residual theorem; independent review pending')
    return result

def solve_spatial(graph,cutoff,method='phase_adaptive',settings=None,progress=None,mode='cache_only'):
    """Candidate F/G. Phase primary; other backends delegate unchanged E/D.

    The supervisor owns one deadline for reduction, solve, pullback and checking.
    Identity/inexact-length reduction also delegates unchanged D.
    """
    if mode not in ('cache_only','early_fallback'):raise ValueError('Unknown verification reuse mode')
    if method not in ('phase_adaptive','rcond_10','rcond_100'):raise ValueError('Unknown discovery method')
    start=time.perf_counter();reduction=contract(graph)
    if method!='phase_adaptive' or not reduction.changed:
        return original_E(graph,cutoff,method,settings,progress)
    witnesses=CountWitnesses(graph)
    opts=dict(DEFAULTS);opts.update(settings or {});r=PolicyResult()
    r.discovery_diagnostics=dict(reduction=dict(original_edges=len(graph.edges),reduced_edges=len(reduction.graph.edges),reason=reduction.reason,
        segments=[dict(original=p.original,reduced=p.reduced,offset_exact=str(p.offset),direction=p.direction) for p in reduction.segments]))
    def stage(name):
        r.stage=name
        if progress:progress(dict(stage=name,elapsed_seconds=time.perf_counter()-start))
    try:
        stage('reduced_discovery_and_recovery');t=time.perf_counter();trace={}
        reduced=discover_adaptive(reduction.graph,cutoff,phase_precisions=(60,90),diagnostics=trace,
            frequency_tolerance=float(opts['frequency_tolerance_times_graph_scale'])/graph.scale,
            recovery_tolerance=float(opts['recovery_tolerance']),max_evaluations=opts['max_discovery_evaluations'],verify_coverage=False)
        r.discovery_diagnostics['reduced_search']=trace
        public=pullback(graph,reduction,reduced);r.spectrum=public;
        if not math.isfinite(public.global_gram_error) or public.global_gram_error>float(opts['recovery_tolerance']):raise ResolutionError('Mapped cross-frequency graph Gram diagnostic failed')
        r.seconds['reduced_discovery_and_pullback']=time.perf_counter()-t
        budget=dict(max_cells=opts['max_coverage_cells'],max_refinements=opts['max_coverage_refinements'])
        stage('original_independent_coverage');t=time.perf_counter();count=witnesses(graph,cutoff,**budget)
        if count.positive_count!=public.count_estimate or count.positive_count!=sum(b.size for b in public.blocks):raise ResolutionError('Independent original count differs from mapped dimension')
        public.coverage_certificate=count.report();public.status='independent original-graph band count established; see spatial certificate';r.seconds['original_independent_coverage']=time.perf_counter()-t
        arguments=dict(coverage_options=budget,integral_options=dict(tolerance=Q(opts['taylor_tolerance']),max_terms=opts['max_taylor_terms']),cluster_gap=float(opts['cluster_gap_scaled']))
        for name in ['direct','mapped_retained_B']:
            stage('verification_'+name);t=time.perf_counter();a=dict(verifier=name,accepted=False);r.verification_attempts.append(a)
            try:
                if name=='direct':report=certify_spatial(public,count_provider=witnesses,stop_raw_target=opts['raw_span_bound_target'] if mode=='early_fallback' else None,**arguments)
                else:
                    helper,records=build_retained(reduced,60);mapped=pullback(graph,reduction,helper,exact=True)
                    report=certify_mapped(public,mapped,records,spatial_verifier=lambda s,**k:certify_spatial(s,count_provider=witnesses,**k),**arguments)
                r.spatial=report;a['certificate']=report;a['accepted']=certificate_meets_target(report,opts['raw_span_bound_target'])
            except ResolutionError as exc:
                a['reason']=str(exc)
                if isinstance(exc,DirectBoundInsufficient):a['short_circuit']=exc.diagnostic
            finally:a['seconds']=time.perf_counter()-t;r.seconds['verification_'+name]=a['seconds']
            if a['accepted']:r.selected_verifier=name;r.status='resolved';break
        if r.selected_verifier is None:r.status='spatial_bound_not_established';r.reason='Original-edge bound not established'
    except ResolutionError as exc:
        r.reason=str(exc);r.status='coverage_unresolved' if r.stage=='original_independent_coverage' else 'spatial_bound_not_established' if r.stage.startswith('verification') else 'discovery_unresolved'
    finally:
        r.discovery_diagnostics['count_witnesses']=witnesses.snapshot()
        r.discovery_diagnostics['verification_reuse_mode']=mode
        r.seconds['pipeline_total_excluding_graph_setup']=time.perf_counter()-start
    return r
