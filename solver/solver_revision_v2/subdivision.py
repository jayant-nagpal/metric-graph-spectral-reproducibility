"""Exact degree-two contraction and coordinate pullback for unweighted KN graphs.

No physical length is rounded: decline the entire reduction if a chain's exact
binary64-input sum is not representable as a positive finite binary64 value.
A loop contributes two incidences. Pure cycles retain one loop and all modes.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from types import SimpleNamespace
import math,time
import mpmath
import numpy as np
from metric_graph_solver import Graph,Edge,ResolutionError,certify_band_count,certify_spatial
from metric_graph_solver.core import Spectrum,Block
from .adaptive_verification import PolicyResult,solve_spatial as original_solve,certificate_meets_target
from .combined import DEFAULTS
from .discovery import discover_adaptive
from .retained import (build_retained,fingerprint,raw_fields,gram_lower,field_norm_squared,
                      Integrals,_lift,sqrt_lower,sqrt_upper,rational)

@dataclass(frozen=True)
class Segment:
    original:int
    reduced:int
    offset:Q  # t=offset+direction*x, in physical arclength
    direction:int

@dataclass
class Reduction:
    graph:Graph
    segments:tuple
    changed:bool
    reason:str


def contract(graph):
    visited=set();chains=[];segments=[]
    def walk(vertex,first):
        start=vertex;pair=first;parts=[];total=Q(0)
        while True:
            j,end=pair
            if j in visited:raise ResolutionError('Subdivision traversal reused an edge')
            visited.add(j);e=graph.edges[j];L=Q(e.length)
            parts.append((j,total+L if end else total,-1 if end else 1));total+=L
            vertex=e.start if end else e.end
            if len(graph.endpoints[vertex])!=2:break
            candidates=[p for p in graph.endpoints[vertex] if p!=(j,not end)]
            if len(candidates)!=1:raise ResolutionError('Invalid degree-two incidence traversal')
            pair=candidates[0]
            if pair[0] in visited:
                if vertex!=start:raise ResolutionError('Subdivision chain ended at visited edge')
                break
        idx=len(chains);chains.append((start,vertex,total))
        segments.extend(Segment(j,idx,a,d) for j,a,d in parts)
    for v,pairs in graph.endpoints.items():
        if len(pairs)!=2:
            for pair in pairs:
                if pair[0] not in visited:walk(v,pair)
    for j,e in enumerate(graph.edges):
        if j not in visited:walk(e.start,(j,False))
    if len(chains)==len(graph.edges):return Reduction(graph,(),False,'No removable degree-two subdivisions')
    edges=[]
    for i,(a,b,L) in enumerate(chains):
        try:f=float(L)
        except OverflowError:return Reduction(graph,(),False,'Exact chain length not representable in binary64')
        if not math.isfinite(f) or Q(f)!=L:return Reduction(graph,(),False,'Exact chain length not representable in binary64')
        edges.append(Edge('chain_'+str(i),a,b,f))
    if len(visited)!=len(graph.edges):raise ResolutionError('Subdivision traversal missed an edge')
    return Reduction(Graph(edges),tuple(sorted(segments,key=lambda p:p.original)),True,'Exact degree-two Kirchhoff contraction')


def pullback(graph,reduction,spectrum,exact=False,digits=60):
    """Restrict sine/cosine functions using t=a+epsilon*x; no new eigensolve."""
    mp=mpmath.mp.clone();mp.dps=digits;blocks=[]
    def number(x):
        q=Q(x);return mp.mpf(q.numerator)/q.denominator
    for b in spectrum.blocks:
        W=np.empty((2*len(graph.edges),b.size),dtype=object if exact else float)
        for p in reduction.segments:
            z=number(b.k)*number(p.offset);c,s=mp.cos(z),mp.sin(z)
            for j in range(b.size):
                A,B=map(number,b.coefficients[2*p.reduced:2*p.reduced+2,j])
                values=(p.direction*(A*c-B*s),A*s+B*c)
                for r,value in enumerate(values):W[2*p.original+r,j]=Q(mp.nstr(value,digits)) if exact else float(value)
        blocks.append(SimpleNamespace(k=b.k,coefficients=W,size=b.size,window=b.window) if exact else Block(b.k,b.window,W,dict(source='degree-two pullback')))
    if not exact:
        public=Spectrum(graph,spectrum.cutoff,spectrum.frequency_tolerance,blocks,spectrum.count_evaluations,spectrum.count_estimate)
        public.global_gram_error=mapped_gram_error(public)
        return public
    # Constants use the original component order, even if reduced traversal changed it.
    return SimpleNamespace(graph=graph,cutoff=spectrum.cutoff,count_estimate=spectrum.count_estimate,blocks=blocks,
       frequencies=[Q(0)]*len(graph.components)+[b.k for b in blocks for _ in range(b.size)],basis=Spectrum(graph,spectrum.cutoff,0,[],0,0).basis)



def mapped_gram_error(spectrum):
    """Floating diagnostic on all ORIGINAL-edge modes, including constants.

    Stable analytic sine/cosine product formulas match the existing recovery
    diagnostic. Rational original-edge assurance remains the acceptance proof.
    """
    k=spectrum.frequencies;G=np.zeros((len(k),len(k)))
    for edge in spectrum.graph.edges:
        A,B=spectrum.edge_coefficients(edge.id)
        difference=(k[:,None]-k[None,:])*edge.length
        addition=(k[:,None]+k[None,:])*edge.length
        ss=edge.length*(np.sinc(difference/np.pi)-np.sinc(addition/np.pi))/2
        cc=edge.length*(np.sinc(difference/np.pi)+np.sinc(addition/np.pi))/2
        def omc(z):return z*np.sinc(z/(2*np.pi))**2/2
        sc=edge.length*(omc(addition)+omc(difference))/2
        G+=A[:,None]*A[None,:]*ss+B[:,None]*B[None,:]*cc+A[:,None]*B[None,:]*sc+B[:,None]*A[None,:]*sc.T
    return float(np.linalg.norm(G-np.eye(len(k)),2))


def certify_mapped(public,helper,records,**arguments):
    """Same retained-B residual/Gram/gap transfer, on ORIGINAL edges.

    Helper generation differs. The complete corrected-helper minus public field
    is enclosed, including all coordinate-pullback and rounding differences.
    """
    before=fingerprint(public);result=certify_spatial(helper,**arguments)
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


def solve_spatial(graph,cutoff,method='phase_adaptive',settings=None,progress=None):
    """Candidate E. Phase primary; other backends delegate unchanged D.

    The supervisor owns one deadline for reduction, solve, pullback and checking.
    Identity/inexact-length reduction also delegates unchanged D.
    """
    if method not in ('phase_adaptive','rcond_10','rcond_100'):raise ValueError('Unknown discovery method')
    start=time.perf_counter();reduction=contract(graph)
    if method!='phase_adaptive' or not reduction.changed:
        return original_solve(graph,cutoff,method,settings,progress)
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
        stage('original_independent_coverage');t=time.perf_counter();count=certify_band_count(graph,cutoff,**budget)
        if count.positive_count!=public.count_estimate or count.positive_count!=sum(b.size for b in public.blocks):raise ResolutionError('Independent original count differs from mapped dimension')
        public.coverage_certificate=count.report();public.status='independent original-graph band count established; see spatial certificate';r.seconds['original_independent_coverage']=time.perf_counter()-t
        arguments=dict(coverage_options=budget,integral_options=dict(tolerance=Q(opts['taylor_tolerance']),max_terms=opts['max_taylor_terms']),cluster_gap=float(opts['cluster_gap_scaled']))
        for name in ['direct','mapped_retained_B']:
            stage('verification_'+name);t=time.perf_counter();a=dict(verifier=name,accepted=False);r.verification_attempts.append(a)
            try:
                if name=='direct':report=certify_spatial(public,**arguments)
                else:
                    helper,records=build_retained(reduced,60);mapped=pullback(graph,reduction,helper,exact=True)
                    report=certify_mapped(public,mapped,records,**arguments)
                r.spatial=report;a['certificate']=report;a['accepted']=certificate_meets_target(report,opts['raw_span_bound_target'])
            except ResolutionError as exc:a['reason']=str(exc)
            finally:a['seconds']=time.perf_counter()-t;r.seconds['verification_'+name]=a['seconds']
            if a['accepted']:r.selected_verifier=name;r.status='resolved';break
        if r.selected_verifier is None:r.status='spatial_bound_not_established';r.reason='Original-edge bound not established'
    except ResolutionError as exc:
        r.reason=str(exc);r.status='coverage_unresolved' if r.stage=='original_independent_coverage' else 'spatial_bound_not_established' if r.stage.startswith('verification') else 'discovery_unresolved'
    finally:r.seconds['pipeline_total_excluding_graph_setup']=time.perf_counter()-start
    return r
