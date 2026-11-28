"""Seal and execute the registered study, one deadline-controlled child at a time."""
from pathlib import Path
import argparse,hashlib,json,os,signal,statistics,subprocess,sys,time
from .worker import atomic

ROOT=Path(__file__).resolve().parents[1]
STUDY=ROOT/'outputs/solver_milestone_7'
MILESTONE=ROOT/'outputs/solver_milestone_8'


def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def load(path):return json.loads(Path(path).read_text())


def verify_files(root,hashes):
    for name,value in hashes.items():
        if digest(root/name)!=value:raise ValueError('Frozen file mismatch: '+name)


def seal(path):
    prior=load(STUDY/'registration_sha256.json');verify_files(ROOT,prior)
    sources=list((ROOT/'study_harness').glob('*.py'))+list((ROOT/'tests').glob('*.py'))+list((ROOT/'metric_graph_solver').glob('*.py'))
    sources += [STUDY/'study_manifest.json',STUDY/'Study Protocol.md',STUDY/'registration_sha256.json']
    sources += list(MILESTONE.glob('*.md'))
    sources += [ROOT/name for name in prior]
    hashes={str(p.relative_to(ROOT)):digest(p) for p in sources}
    record=dict(version=1,status='sealed before first registered attempt',files=hashes,
                original_registration_sha256=digest(STUDY/'registration_sha256.json'))
    path=Path(path)
    if path.exists() and load(path)!=record:raise ValueError('Seal already exists with different files; create a versioned amendment')
    atomic(path,record)
    snapshot=path.parent/'source_snapshot'
    for name in hashes:
        target=snapshot/name;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes((ROOT/name).read_bytes())
    target=snapshot/path.relative_to(ROOT);target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(path.read_bytes())
    return record


def supervise(command,cwd,result_path,event_path,log_path,timeout):
    """An owned process group is terminated on deadline; partial results cannot pass."""
    start=time.perf_counter()
    with Path(log_path).open('w') as log:
        child=subprocess.Popen(command,cwd=cwd,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
        try:code=child.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            try:os.killpg(child.pid,signal.SIGTERM)
            except ProcessLookupError:pass
            try:child.wait(timeout=2)
            except subprocess.TimeoutExpired:os.killpg(child.pid,signal.SIGKILL);child.wait()
            event=load(event_path) if Path(event_path).exists() else dict(stage='child_startup')
            return dict(status='deadline_exhausted',stage=event['stage'],parent_wall_seconds=time.perf_counter()-start,
                        deadline_seconds=timeout,partial_result_accepted=False)
    elapsed=time.perf_counter()-start
    if not Path(result_path).exists():
        return dict(status='unexpected_exception',stage='child_exit',returncode=code,parent_wall_seconds=elapsed,reason='Worker exited without atomic result')
    result=load(result_path);result.update(parent_wall_seconds=elapsed,worker_exit_code=code)
    if code and result['status']!='unexpected_exception':
        result.update(status='unexpected_exception',reason='Nonzero child exit despite nominal result')
    return result


def preserve_blocked(path,prior,task,method,seal_path,resume=False):
    path=Path(path)
    row=dict(status='blocked_by_spatial_output',reason=load(prior)['status'],spatial_result=str(prior),
             spatial_result_sha256=digest(prior),task=task,method=method,seal_sha256=digest(seal_path))
    if path.exists():
        if not resume:raise ValueError('Existing blocked result is preserved; use explicit --resume')
        if load(path)!=row:raise ValueError('Blocked prerequisite/source changed')
    else:path.parent.mkdir(parents=True,exist_ok=True);atomic(path,row)
    return row


def execute_job(request,out,seal_path,resume=False):
    verify_files(ROOT,load(seal_path)['files'])
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    stamp=digest(seal_path);logical=dict(request,seal_sha256=stamp)
    fingerprint=hashlib.sha256(json.dumps(logical,sort_keys=True).encode()).hexdigest()
    request=dict(logical,request_fingerprint=fingerprint)
    req_path=out/'request.json';raw_path=out/'worker_result.json';result_path=out/'result.json';event=out/'stage.json'
    if result_path.exists():
        previous=load(result_path)
        if not resume:raise ValueError('Existing result: use explicit --resume or a new output directory')
        if previous.get('request_fingerprint')!=fingerprint:raise ValueError('Resume request/source mismatch')
        return previous
    if req_path.exists():raise ValueError('Incomplete prior attempt preserved; use a new versioned attempt directory')
    atomic(req_path,request)
    result=supervise([sys.executable,'-m','study_harness.worker',str(req_path),str(raw_path),str(event)],ROOT,raw_path,event,out/'worker.log',request['settings']['wall_seconds_per_method_attempt'])
    verify_files(ROOT,load(seal_path)['files'])
    result['request_fingerprint']=fingerprint;result['seal_sha256']=stamp;atomic(result_path,result)
    return result


def aggregate(entries):
    groups={}
    for e in entries:
        if e['repetition']==-1:continue
        row=load(e['solver_result']);key=e['task']+'::'+e['method']
        g=groups.setdefault(key,dict(attempts=0,status_counts={},successful_seconds=[],reference_statuses=[]))
        g['attempts']+=1;g['status_counts'][e['status']]=g['status_counts'].get(e['status'],0)+1
        g['reference_statuses'].append(e.get('reference_status'))
        if e['status']=='resolved':g['successful_seconds'].append(row['seconds']['solver_total_excluding_data_preparation'])
    for g in groups.values():
        values=g.pop('successful_seconds');g['successful_runs']=len(values)
        g['successful_timing_summary']=dict(minimum=min(values),median=statistics.median(values),maximum=max(values)) if values else None
        g['three_repeat_comparison_eligible']=g['attempts']==3 and len(values)==3 and all(s in ['analytical_reference_checked','floating_FEM_reference_checked'] for s in g['reference_statuses'])
    return groups


def payload(study,case,task,method,kind):
    return dict(case=case,task=task,method=method,kind=kind,settings=study['settings'])


def selected(study,args):
    tasks=study['spatial_tasks'] if args.mode in ['spatial','qualify'] else study['wave_tasks'] if args.mode=='wave' else study['timing_tasks']
    cases=args.cases or (['star_3','pumpkin_3','tadpole'] if args.mode=='qualify' else None)
    bands=args.bands or (['low'] if args.mode=='qualify' else None)
    if cases and set(cases)-{c['id'] for c in study['cases']}:raise ValueError('Unknown case selection')
    tasks=[dict(t) for t in tasks if (not cases or t['case'] in cases) and (not bands or t['band'] in bands)]
    if args.mode=='qualify':tasks=[t for t in tasks if t.get('realization','base')=='base']
    if args.mode=='timing':
        tasks=[dict(t,id=f"{t['case']}__{t['band']}__timing",cutoff=next(p['cutoff'] for p in study['spatial_tasks'] if p['case']==t['case'] and p['band']==t['band'] and p['realization']=='base')) for t in tasks]
    if args.mode=='wave':
        for t in tasks:t['cutoff']=next(p['cutoff'] for p in study['spatial_tasks'] if p['case']==t['case'] and p['band']==t['band'] and p['realization']=='base')
    return tasks


def run(args):
    seal_path=Path(args.seal).resolve();registration=load(seal_path)
    verify_files(ROOT,registration['files']);verify_files(ROOT,load(STUDY/'registration_sha256.json'))
    study=load(STUDY/'study_manifest.json');tasks=selected(study,args);methods=args.methods or study['methods']
    if set(methods)-set(study['methods']):raise ValueError('Unknown method')
    if not tasks:raise ValueError('Selection contains no registered tasks')
    output=Path(args.out).resolve();output.mkdir(parents=True,exist_ok=True);cases={c['id']:c for c in study['cases']}
    spatial_root=Path(args.spatial_dir).resolve() if args.spatial_dir else output
    # Missing prerequisites are a setup error, not a failed solver experiment.
    if args.mode=='wave':
        for t in tasks:
            for m in methods:
                p=spatial_root/(t['case']+'__'+t['band'])/m/'solver/result.json'
                if not p.exists():raise ValueError('Missing spatial prerequisite: '+str(p))
    summary=dict(mode=args.mode,manifest_sha256=digest(STUDY/'study_manifest.json'),seal_sha256=digest(seal_path),
                 selection=dict(cases=args.cases,bands=args.bands,methods=methods,task_ids=[t['id'] for t in tasks]),
                 planned_attempts=len(tasks)*len(methods)*(4 if args.mode=='timing' else 1),completed=[],status='running')
    atomic(output/'run_summary.json',summary)
    for t in tasks:
        repetitions=range(-1,study['settings']['timing_repetitions']) if args.mode=='timing' else [None]
        for repetition in repetitions:
            order=methods if repetition is None or repetition<0 else methods[repetition%len(methods):]+methods[:repetition%len(methods)]
            for m in order:
                base=output/t['id']/m
                if repetition is not None:base=base/('warmup' if repetition<0 else f'repetition_{repetition}')
                req=payload(study,cases[t['case']],t,m,'timing' if args.mode=='timing' else 'wave' if args.mode=='wave' else 'spatial')
                if args.mode=='wave':
                    prior=spatial_root/(t['case']+'__'+t['band'])/m/'solver/result.json';record=load(prior)
                    if record.get('seal_sha256')!=digest(seal_path):raise ValueError('Spatial prerequisite belongs to a different seal')
                    if record['status']!='resolved':
                        row=preserve_blocked(base/'solver/result.json',prior,t,m,seal_path,args.resume)
                    else:req['spatial_result']=str(prior);req['spatial_result_sha256']=digest(prior);row=execute_job(req,base/'solver',seal_path,args.resume)
                else:row=execute_job(req,base/'solver',seal_path,args.resume)
                entry=dict(task=t['id'],method=m,repetition=repetition,status=row['status'],solver_result=str(base/'solver/result.json'))
                # Reference costs are outside every solver attempt/timing.
                if 'spectrum' in row:
                    ref_req=payload(study,cases[t['case']],t,m,'reference');ref_req.update(solver_result=str(base/'solver/result.json'),solver_result_sha256=digest(base/'solver/result.json'))
                    if t.get('realization','base')!='base':
                        canonical=output/(t['case']+'__'+t['band'])/m/'solver/result.json'
                        if canonical.exists():ref_req.update(base_result=str(canonical),base_result_sha256=digest(canonical))
                    reference=execute_job(ref_req,base/'reference',seal_path,args.resume)
                    entry.update(reference_status=reference['status'],reference_result=str(base/'reference/result.json'))
                summary['completed'].append(entry);atomic(output/'run_summary.json',summary)
                print(t['id'],m,row['status'],entry.get('reference_status','no reference'),flush=True)
                if row['status']=='unexpected_exception' or entry.get('reference_status') in ['reference_disagreement','unexpected_exception']:
                    summary.update(status='paused_for_investigation',reason='Unexpected exception or reference disagreement');atomic(output/'run_summary.json',summary);return 2
    summary['status']='selected_batch_finished';summary['registered_full_study_complete']=False
    summary['aggregate']=aggregate(summary['completed'])
    atomic(output/'run_summary.json',summary);return 0


def main():
    parser=argparse.ArgumentParser();sub=parser.add_subparsers(dest='command',required=True)
    p=sub.add_parser('seal');p.add_argument('--path',default=str(MILESTONE/'harness_registration.json'))
    p=sub.add_parser('run');p.add_argument('--mode',choices=['qualify','spatial','wave','timing'],required=True)
    p.add_argument('--seal',default=str(MILESTONE/'harness_registration.json'));p.add_argument('--out',required=True)
    p.add_argument('--cases',nargs='+');p.add_argument('--bands',nargs='+',choices=['low','high']);p.add_argument('--methods',nargs='+')
    p.add_argument('--spatial-dir');p.add_argument('--resume',action='store_true')
    args=parser.parse_args()
    if args.command=='seal':print(json.dumps(seal(args.path),indent=2));return 0
    return run(args)

if __name__=='__main__':sys.exit(main())
