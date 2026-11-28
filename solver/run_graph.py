"""v1 graph JSON runner. A parent supervisor refuses partial/time-limited results."""
import argparse,hashlib,json,math,subprocess,sys,time,traceback
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parent


def strict_json(raw):
    def invalid(value):raise ValueError('Nonfinite JSON constant: '+value)
    return json.loads(raw,parse_constant=invalid)


def keys(data,allowed,context):
    if not isinstance(data,dict):raise ValueError(context+' must be an object')
    extra=set(data)-set(allowed)
    if extra:raise ValueError(context+' has unknown keys: '+', '.join(sorted(extra)))


def field_data(raw,ids):
    from metric_graph_solver.validated import EdgeData
    if set(raw)!=set(ids):raise ValueError('Data must name every edge exactly once')
    result={}
    for edge,data in raw.items():
        keys(data,['polynomial','sine','cosine'],'edge data')
        result[edge]=EdgeData(polynomial=tuple(Fraction(str(v)) for v in data.get('polynomial',[])),
            sine=tuple((Fraction(str(a)),Fraction(str(k))) for a,k in data.get('sine',[])),
            cosine=tuple((Fraction(str(a)),Fraction(str(k))) for a,k in data.get('cosine',[])))
    return result


def configuration(data):
    from metric_graph_solver import Graph,Edge
    from solver_revision_v2.combined import DEFAULTS
    keys(data,['model','edges','cutoff','method','settings','wave'],'input')
    if data.get('model')!='kirchhoff_neumann_laplacian':raise ValueError('Unsupported spatial model')
    method=data.get('method','phase_adaptive')
    if method not in ('phase_adaptive','rcond_10','rcond_100'):raise ValueError('Unknown method')
    edges=[]
    for e in data['edges']:
        keys(e,['id','start','end','length'],'edge')
        for v in (e['start'],e['end']):
            if type(v) not in (int,str):raise ValueError('Vertex labels must be integers or strings')
        edges.append(Edge(e['id'],e['start'],e['end'],float(e['length'])))
    graph=Graph(edges);cutoff=float(data['cutoff'])
    if not math.isfinite(cutoff) or cutoff<=0:raise ValueError('Positive finite cutoff required')
    settings=data.get('settings',{});keys(settings,DEFAULTS,'settings')
    wave_data=data.get('wave')
    if wave_data is not None:
        keys(wave_data,['displacement','velocity','time_horizon','atol','rtol','sample_times','points_per_edge'],'wave')
        ids=[e.id for e in graph.edges]
        f=field_data(wave_data['displacement'],ids);g=field_data(wave_data['velocity'],ids)
        T=float(wave_data['time_horizon']);atol=float(wave_data.get('atol',1e-12));rtol=float(wave_data.get('rtol',1e-8))
        if any(not math.isfinite(v) or v<0 for v in (T,atol,rtol)) or atol+rtol<=0:raise ValueError('Invalid horizon or tolerances')
        times=[float(v) for v in wave_data.get('sample_times',[])]
        if any(not math.isfinite(v) or not 0<=v<=T for v in times):raise ValueError('Sample time outside [0,T]')
        points=wave_data.get('points_per_edge',101)
        if type(points)!=int or not 2<=points<=10001:raise ValueError('points_per_edge must be an integer from 2 to 10001')
        wave_data=(f,g,T,atol,rtol,times,points)
    return graph,cutoff,method,settings,wave_data


def worker(input_path,out):
    row={'version':'1.0.0','accepted':False};stage='input_validation'
    try:
        import numpy as np
        from metric_graph_solver.core import wave
        from metric_graph_solver.validated import verify_wave
        from solver_revision_v2.bounded_transfer import solve_spatial
        data=strict_json(input_path.read_text());graph,cutoff,method,settings,wave_data=configuration(data)
        start=time.perf_counter();stage='spatial'
        spatial=solve_spatial(graph,cutoff,method=method,settings=settings)
        row.update(model=data['model'],method=method,cutoff=cutoff,
            graph=[dict(id=e.id,start=e.start,end=e.end,length=e.length,length_exact=str(Fraction(e.length))) for e in graph.edges],
            spatial_status=spatial.status,reason=spatial.reason,spatial=spatial.spatial,
            discovery_diagnostics=spatial.discovery_diagnostics,selected_verifier=spatial.selected_verifier,
            spatial_stage_seconds=spatial.seconds)
        if spatial.spectrum is not None:
            s=spatial.spectrum
            row['spectrum']={**s.report(),'frequencies':s.frequencies.tolist(),
                'blocks':[dict(record,coefficients=b.coefficients.tolist()) for record,b in zip(s.report()['blocks'],s.blocks)],
                'zero_edge_values':{e.id:s.basis(e.id,0.)[:len(graph.components)].tolist() for e in graph.edges}}
        if spatial.status!='resolved':row['status']=spatial.status
        elif wave_data is None:row.update(status='spatial_only_resolved',accepted=True)
        else:
            f,g,T,atol,rtol,times,points=wave_data;stage='projection';t=time.perf_counter()
            u=wave(spatial.spectrum,f,g);row['projection_seconds']=time.perf_counter()-t
            stage='wave_verification';t=time.perf_counter();v=verify_wave(u,f,g,T,atol=atol,rtol=rtol)
            row.update(wave_verification_seconds=time.perf_counter()-t,wave=v.certificate,
                displacement_coefficients=u.displacement.values.real.tolist(),velocity_coefficients=u.velocity.values.real.tolist(),
                corrected_mode_expressions=[[dict(polynomial=[a.report() for a in expression.polynomial],
                    terms=[dict(kind=kind,frequency_exact=str(k),coefficient=a.report()) for (kind,k),a in expression.terms.items()])
                    for expression in modes] for modes in v.corrected_modes])
            row.update(status='spatial_and_wave_resolved' if v.certificate['status']=='requested_accuracy_established' else 'wave_accuracy_not_established',
                accepted=v.certificate['status']=='requested_accuracy_established')
            if times:
                stage='samples';arrays={'times':np.array(times),'edge_ids':np.array([e.id for e in graph.edges])}
                for e in graph.edges:
                    x=np.linspace(0,e.length,points);arrays[e.id+'_x']=x;arrays[e.id+'_wave']=np.array([v.evaluate(e.id,x,t) for t in times])
                np.savez_compressed(out/'samples.npz',**arrays)
                row['sample_scope']='Rounded samples of corrected reconstruction, not pointwise true-solution error certificates'
        row['solver_and_requested_samples_seconds']=time.perf_counter()-start
    except (ValueError,KeyError,TypeError) as exc:
        row.update(status='invalid_input' if stage=='input_validation' else 'unexpected_error',accepted=False,reason=repr(exc),stage=stage)
    except Exception as exc:
        row.update(status='unexpected_error',accepted=False,reason=repr(exc),stage=stage,traceback=traceback.format_exc())
    (out/'_worker_result.json').write_text(json.dumps(row,indent=2)+'\n')
    return 0 if row['accepted'] else 1


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True,help='Fresh run directory')
    parser.add_argument('--timeout',type=float,default=120.)
    parser.add_argument('--worker',action='store_true',help=argparse.SUPPRESS)
    a=parser.parse_args(argv)
    if a.worker:return worker(a.input.resolve(),a.out.resolve())
    if not math.isfinite(a.timeout) or a.timeout<=0:parser.error('timeout must be finite and positive')
    from verify_release import verify_release
    verify_release()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False);start=time.perf_counter()
    raw=a.input.read_bytes();(out/'input.json').write_bytes(raw)
    command=[sys.executable,str(Path(__file__).resolve()),'--worker','--input',str(out/'input.json'),'--out',str(out)]
    try:
        process=subprocess.run(command,cwd=ROOT,capture_output=True,text=True,timeout=a.timeout)
        path=out/'_worker_result.json'
        row=strict_json(path.read_text()) if path.exists() else dict(status='unexpected_exit',accepted=False)
        if process.returncode and row.get('accepted'):
            row.update(status='unexpected_exit',accepted=False,reason='Nonzero worker exit with partial success')
        row['worker_exit_code']=process.returncode
        if process.stderr:(out/'worker_stderr.log').write_text(process.stderr)
    except subprocess.TimeoutExpired:
        row=dict(version='1.0.0',status='deadline_exhausted',accepted=False,reason='Worker exceeded declared external deadline; partial files are not accepted')
    row.update(input_sha256=hashlib.sha256(raw).hexdigest(),timeout_seconds=a.timeout,parent_wall_seconds=time.perf_counter()-start,
               source_manifest_sha256=hashlib.sha256((ROOT/'MANIFEST_SHA256.json').read_bytes()).hexdigest())
    (out/'result.json').write_text(json.dumps(row,indent=2)+'\n')
    print(row['status']+'; accepted='+str(row['accepted'])+'; '+str(out/'result.json'))
    return 0 if row['accepted'] else 1


if __name__=='__main__':raise SystemExit(main())
