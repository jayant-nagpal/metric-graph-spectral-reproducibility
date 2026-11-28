"""One isolated attempt. Parent enforces deadlines and retains every outcome."""
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,math,sys,time,traceback
import numpy as np
from metric_graph_solver import Edge,Graph,ResolutionError,discover,certify_band_count,certify_spatial,EdgeData,wave,verify_wave
from metric_graph_solver.baseline import discover_baseline
from metric_graph_solver.core import Spectrum,Block,Projection,WaveSolution
from metric_graph_solver.validated import Integrals,VerifiedWave,_lift
from .references import (check_analytical,fem_reference,orientation_distance,path_wave_measurement,
                         ReferenceInconclusive,ReferenceDisagreement,ReferenceClaimContradiction)


def atomic(path,value):
    path=Path(path);temp=path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n');temp.replace(path)


def graph_for(case,variant=False):
    edges=case['orientation_variant'] if variant else case['edges']
    return Graph([Edge(e['id'],e['start'],e['end'],e['length']) for e in edges])


def checked_record(req,key):
    path=Path(req[key])
    if hashlib.sha256(path.read_bytes()).hexdigest()!=req[key+'_sha256']:
        raise ValueError('Saved input artifact hash mismatch: '+key)
    return json.loads(path.read_text())


def spectrum_payload(s):
    return dict(edges=[dict(id=e.id,start=e.start,end=e.end,length=e.length) for e in s.graph.edges],
        cutoff=s.cutoff,frequency_tolerance=s.frequency_tolerance,count=s.count_estimate,
        count_evaluations=s.count_evaluations,global_gram_error=s.global_gram_error,coverage=s.coverage_certificate,
        blocks=[dict(k=b.k,window=list(b.window),size=b.size,coefficients=b.coefficients.tolist(),diagnostics=b.diagnostics) for b in s.blocks])


def restore_spectrum(p):
    g=Graph([Edge(e['id'],e['start'],e['end'],e['length']) for e in p['edges']])
    return Spectrum(g,p['cutoff'],p['frequency_tolerance'],
        [Block(b['k'],tuple(b['window']),np.asarray(b['coefficients']),b['diagnostics']) for b in p['blocks']],
        p['count_evaluations'],p['count'],p['global_gram_error'],p['coverage'])


def data_for(case,kind):
    f={};g={}
    for j,e in enumerate(case['edges']):
        L=Q(e['length_exact']);sign=(-1)**j
        if kind=='bump':
            f[e['id']]=EdgeData(polynomial=(0,0,1/L**2,-2/L**3,1/L**4));g[e['id']]=EdgeData()
        elif kind=='rough_trig':
            f[e['id']]=EdgeData(cosine=((sign,float(math.pi/e['length'])),));g[e['id']]=EdgeData(polynomial=(Q(sign,j+1),))
        else:raise ValueError('Unknown registered data '+kind)
    return f,g


def audit_wave_decision(c):
    T=Q(c['time_horizon_exact'])
    bound=Q(c['initial_displacement_error']['upper_exact'])+T*Q(c['initial_velocity_error']['upper_exact'])+T*T*Q(c['equation_residual_uniform_upper_exact'])/2
    scale=Q(c['data_norm_enclosures']['displacement']['lower_exact'])+T*Q(c['data_norm_enclosures']['velocity']['lower_exact'])
    target=Q(c['requested_atol_exact'])+Q(c['requested_rtol_exact'])*scale
    if bound!=Q(c['uniform_graph_L2_bound_exact']) or scale!=Q(c['initial_data_scale_lower_exact']) or target!=Q(c['conservative_target_exact']):
        raise ValueError('Saved wave decision algebra is inconsistent')
    if (bound<=target)!=(c['status']=='requested_accuracy_established'):
        raise ValueError('Saved wave acceptance status is inconsistent')


def restore_verified(record,settings):
    s=restore_spectrum(record['spectrum']);f,g=record['modal_coefficients']['displacement'],record['modal_coefficients']['velocity']
    original=WaveSolution(s,Projection(np.array(f,dtype=complex),np.zeros(len(f))),Projection(np.array(g,dtype=complex),np.zeros(len(g))))
    engine=Integrals(Q(settings['taylor_tolerance']),settings['max_taylor_terms'])
    frequencies,modes,_,targets=_lift(s,engine)
    return VerifiedWave(original,modes,frequencies,list(map(Q,f)),list(map(Q,g)),engine,Q(record['wave']['time_horizon_exact']),record['wave'],targets)


def execute(req,event_path):
    result=dict(status='unexpected_exception',stage='setup',task=req['task'],method=req.get('method'),kind=req['kind'])
    t0=time.perf_counter();timings={}
    def stage(name):
        result['stage']=name;atomic(event_path,dict(stage=name,elapsed_seconds=time.perf_counter()-t0))
    settings=req['settings'];case=req['case'];task=req['task'];variant=task.get('realization','base')!='base';source=None
    try:
        if req['kind']=='reference':
            stage('independent_reference');source=checked_record(req,'solver_result')
            p=source.get('spectrum')
            if p is None:
                result.update(status='reference_inconclusive',reason='No recovered spectrum available');return result
            if case['reference_frequency_families'] is None:ref=fem_reference(case,p['cutoff'],p)
            else:
                if 'spatial' not in source:
                    result.update(status='reference_inconclusive',reason='No spatial groups available');return result
                ref=check_analytical(case,p,source['spatial'],variant)
            result.update(status=ref['status'],reference=ref)
            if variant:
                if not req.get('base_result'):result['orientation']=dict(status='reference_inconclusive',reason='Base result unavailable')
                else:
                    base=checked_record(req,'base_result')
                    if 'spectrum' not in base:result['orientation']=dict(status='reference_inconclusive',reason='Base spectrum unavailable')
                    else:result['orientation']=orientation_distance(case,base['spectrum'],p,source['spatial']['groups'])
            if 'wave' in source and case['family']=='path':
                stage('independent_path_wave_reference');data,velocity=data_for(case,task['data'])
                result['path_wave_reference']=path_wave_measurement(case,restore_verified(source,settings),data,velocity,task['horizon'])
            return result
        stage('graph_setup');t=time.perf_counter();graph=graph_for(case,variant);timings['graph_setup']=time.perf_counter()-t
        if req['kind']=='wave':
            stage('restore_spatial_output');source=checked_record(req,'spatial_result');s=restore_spectrum(source['spectrum'])
            result.update(spectrum=source['spectrum'],spatial=source['spatial'],spectrum_reused=True)
        else:
            stage('discovery_and_recovery');t=time.perf_counter()
            options=dict(frequency_tolerance=float(settings['frequency_tolerance_times_graph_scale'])/graph.scale,
                         recovery_tolerance=float(settings['recovery_tolerance']),max_evaluations=settings['max_discovery_evaluations'],verify_coverage=False)
            if req['method']=='phase_count':s=discover(graph,task['cutoff'],**options)
            else:
                divisor=10 if req['method']=='rcond_10' else 100
                s=discover_baseline(graph,task['cutoff'],scan_step=math.pi/(divisor*float(Q(case['total_length_exact']))),
                    rcond_acceptance=float(settings['baseline_rcond_acceptance']),rank_tolerance=float(settings['baseline_rank_tolerance']),**options)
            timings['discovery_and_recovery']=time.perf_counter()-t;result['spectrum']=spectrum_payload(s)
            stage('coverage');t=time.perf_counter()
            coverage=dict(max_cells=settings['max_coverage_cells'],max_refinements=settings['max_coverage_refinements'])
            cert=certify_band_count(graph,task['cutoff'],**coverage)
            if cert.positive_count!=s.count_estimate or cert.positive_count!=sum(b.size for b in s.blocks):
                raise ResolutionError('Independent band count differs from actual supplied mode dimension')
            s.coverage_certificate=cert.report();result['spectrum']=spectrum_payload(s);timings['coverage']=time.perf_counter()-t
            stage('spatial_assurance');t=time.perf_counter()
            spatial=certify_spatial(s,cluster_gap=float(settings['cluster_gap_scaled']),coverage_options=coverage,
                integral_options=dict(tolerance=Q(settings['taylor_tolerance']),max_terms=settings['max_taylor_terms']))
            timings['spatial_assurance']=time.perf_counter()-t;result['spatial']=spatial
            if spatial['status']!='all_spatial_groups_enclosed' or not spatial['all_raw_subspaces_nontrivially_bounded']:
                result.update(status='spatial_bound_not_established');return result
            if any(Q(g['raw_subspace_distance_upper_exact'])>Q(settings['raw_span_bound_target']) for g in spatial['groups']):
                result.update(status='spatial_bound_not_established',reason='Raw span bound exceeds declared target');return result
        result['empty_positive_band']=not bool(s.blocks)
        if req['kind'] in ['wave','timing']:
            stage('data_preparation');t=time.perf_counter();data,velocity=data_for(case,task['data']);timings['data_preparation']=time.perf_counter()-t
            stage('projection');t=time.perf_counter();candidate=wave(s,data,velocity);timings['projection']=time.perf_counter()-t
            stage('wave_assurance');t=time.perf_counter()
            verified=verify_wave(candidate,data,velocity,task['horizon'],atol=Q(settings['wave_atol']),rtol=Q(settings['wave_rtol']),
                taylor_tolerance=Q(settings['taylor_tolerance']),max_terms=settings['max_taylor_terms'])
            timings['wave_assurance']=time.perf_counter()-t;result['wave']=verified.certificate
            audit_wave_decision(verified.certificate)
            result['modal_coefficients']=dict(displacement=candidate.displacement.values.real.tolist(),velocity=candidate.velocity.values.real.tolist())
            result['status']='resolved' if verified.certificate['status']=='requested_accuracy_established' else 'wave_bound_not_established'
        else:result['status']='resolved'
    except ResolutionError as exc:
        stage_name=result['stage']
        result.update(status={'coverage':'coverage_unresolved','spatial_assurance':'spatial_bound_not_established',
            'projection':'recovery_unresolved','wave_assurance':'wave_bound_not_established'}.get(stage_name,'discovery_unresolved'),reason=str(exc))
        if stage_name=='discovery_and_recovery':
            recovery_messages=['Cluster too large','near-nullspace','Graph normalization','Graph Gram',
                'Recovered mode','Recovered modes','Cross-frequency','recovery requires']
            if any(text in str(exc) for text in recovery_messages):result['status']='recovery_unresolved'
            result['failure_origin']='frozen legacy exception message classification; combined stage and original reason retained'
    except ReferenceInconclusive as exc:result.update(status='reference_inconclusive',reason=str(exc))
    except ReferenceDisagreement as exc:
        status='unresolved_output_reference_mismatch' if source is not None and source['status']!='resolved' and not isinstance(exc,ReferenceClaimContradiction) else 'reference_disagreement'
        result.update(status=status,reason=str(exc))
    except Exception as exc:result.update(status='unexpected_exception',reason=str(exc),traceback=traceback.format_exc())
    finally:
        timings['worker_total_including_data_preparation']=time.perf_counter()-t0
        timings['solver_total_excluding_data_preparation']=timings['worker_total_including_data_preparation']-timings.get('data_preparation',0.)
        result['seconds']=timings
    return result


def main():
    request,result,event=map(Path,sys.argv[1:4]);req=json.loads(request.read_text())
    row=execute(req,event);row['request_fingerprint']=req['request_fingerprint'];atomic(result,row)
    return 1 if row['status']=='unexpected_exception' else 0

if __name__=='__main__':sys.exit(main())
