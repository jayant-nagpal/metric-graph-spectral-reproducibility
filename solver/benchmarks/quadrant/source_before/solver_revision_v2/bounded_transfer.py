"""Candidate H: retain G and bound the complete transfer by Lipschitz estimates.

The envelope includes every frequency/coefficient difference. Public Gram
independence follows from a reverse-triangle lower bound. Full earlier transfer
remains available when this sufficient envelope does not meet the target.
"""
from fractions import Fraction as Q
import math,time
from metric_graph_solver import ResolutionError
from .subdivision import (contract,pullback,solve_spatial as original_E,build_retained,
    fingerprint,raw_fields,gram_lower,field_norm_squared,Integrals,_lift,
    sqrt_lower,sqrt_upper,rational,PolicyResult,DEFAULTS,certificate_meets_target,discover_adaptive)
from .count_witnesses import CountWitnesses
from .cached_spatial import certify_spatial,DirectBoundInsufficient
from .cached_subdivision import certify_mapped as certify_full_transfer

def mode_parameters(spectrum):
    result={};offset=len(spectrum.graph.components)
    for block in spectrum.blocks:
        for column in range(block.size):
            result[offset+column]=(Q(block.k),tuple((Q(block.coefficients[2*j,column]),Q(block.coefficients[2*j+1,column])) for j in range(len(spectrum.graph.edges))))
        offset+=block.size
    return result


def raw_difference_squared(public_parameters,helper_parameters,indices,lengths):
    total=Q(0)
    for i in indices:
        kp,public=public_parameters[i];kh,helper=helper_parameters[i]
        for L,(Ap,Bp),(Ah,Bh) in zip(lengths,public,helper):
            c=abs(Ah-Ap)+abs(Bh-Bp);d=abs(kh-kp)*(abs(Ah)+abs(Bh))
            total+=c*c*L+c*d*L*L+d*d*L**3/3
    return total


def certify_mapped(public,helper,records,spatial_verifier,**arguments):
    """Full public transfer using a rational Lipschitz envelope and Gram bound."""
    from .count_witnesses import geometry_key
    if geometry_key(public.graph)!=geometry_key(helper.graph):raise ResolutionError('Transfer graph mismatch')
    before=fingerprint(public);result=spatial_verifier(helper,**arguments)
    P,H=mode_parameters(public),mode_parameters(helper);lengths=[Q(e.length) for e in public.graph.edges]
    for group in result['groups']:
        if group['status']!='spatial_group_enclosed':continue
        indices=group['mode_indices'];gh=Q(group['raw_mode_gram_lower_exact'])
        correction=Q(group['correction_frobenius_squared_upper_exact'])
        difference=raw_difference_squared(P,H,indices,lengths)
        h=sqrt_lower(gh) if gh>0 else Q(0);d=sqrt_upper(difference);ch=sqrt_upper(correction)
        lower=(h-d)**2 if h>d else Q(0);complete=(ch+d)**2
        group['internal_raw_transfer']=dict(raw_gram_lower_exact=group['raw_mode_gram_lower_exact'],correction_squared_upper_exact=group['correction_frobenius_squared_upper_exact'],raw_subspace_distance_upper_exact=group['raw_subspace_distance_upper_exact'])
        distance=None
        if lower>0 and sqrt_lower(lower)>0:
            distance=(sqrt_upper(Q(group['residual_frobenius_squared_upper_exact']))/Q(group['outside_gap_lower_exact'])+sqrt_upper(complete))/sqrt_lower(lower)
        group.update(raw_mode_gram_lower_exact=str(lower),correction_frobenius_squared_upper_exact=str(complete),
            raw_subspace_distance_upper_exact=str(min(Q(1),distance)) if distance is not None else None,
            raw_subspace_distance_upper_display=float(min(Q(1),distance)) if distance is not None else None,
            raw_subspace_nontrivial_bound=distance is not None and distance<1,
            transfer_difference='complete corrected helper minus fixed public field via coefficient/frequency Lipschitz envelope and triangle inequality',
            transfer_envelope=dict(raw_difference_squared_upper_exact=str(difference),helper_raw_gram_lower_exact=str(gh),
                helper_correction_squared_upper_exact=str(correction),helper_gram_sqrt_lower_exact=str(h),
                raw_difference_sqrt_upper_exact=str(d),helper_correction_sqrt_upper_exact=str(ch)),
            reported_frequency_displacement_upper_exact=str(max(abs(helper.frequencies[i]-rational(public.frequencies[i])) for i in indices)))
    if fingerprint(public)!=before:raise ResolutionError('Public fields changed during bounded verification')
    result.update(all_raw_subspaces_nontrivially_bounded=all(g.get('raw_subspace_nontrivial_bound',False) for g in result['groups']),
        representation='retained helper with complete Lipschitz-envelope transfer and public Gram perturbation bound',
        public_spectrum_sha256=before,public_spectrum_unchanged=True,retained_construction=records,
        mapped_helper_blocks=[dict(k_exact=str(b.k),size=b.size,coefficients_exact=[[str(Q(v)) for v in row] for row in b.coefficients]) for b in helper.blocks],
        limits='conditional original count/Gram/gap/residual theorem plus stated Lipschitz/Gram transfer derivation; independent review pending')
    return result


def solve_spatial(graph,cutoff,method='phase_adaptive',settings=None,progress=None,mode='early_fallback'):
    """Candidate H. Phase primary; other backends delegate unchanged E/D.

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
        helper=records=mapped=None
        for name in ['direct','mapped_retained_B','full_transfer_fallback']:
            stage('verification_'+name);t=time.perf_counter();a=dict(verifier=name,accepted=False);r.verification_attempts.append(a)
            try:
                if name=='direct':report=certify_spatial(public,count_provider=witnesses,stop_raw_target=opts['raw_span_bound_target'] if mode=='early_fallback' else None,**arguments)
                else:
                    if helper is None:
                        helper,records=build_retained(reduced,60);mapped=pullback(graph,reduction,helper,exact=True)
                    transfer=certify_mapped if name=='mapped_retained_B' else certify_full_transfer
                    report=transfer(public,mapped,records,spatial_verifier=lambda s,**k:certify_spatial(s,count_provider=witnesses,**k),**arguments)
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
        r.discovery_diagnostics['transfer_strategy']='lipschitz_envelope_then_full'
        r.seconds['pipeline_total_excluding_graph_setup']=time.perf_counter()-start
    return r
