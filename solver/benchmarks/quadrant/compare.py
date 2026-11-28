"""Fixed before/after pilot; sequential isolated attempts, rotated order."""
import argparse,json,os,subprocess,sys,time
from pathlib import Path
from statistics import median
ARTIFACT=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--out',type=Path,required=True,help='Fresh output directory; will not overwrite a run')
args=parser.parse_args();OUT=args.out.resolve();OUT.mkdir(parents=True,exist_ok=False)
for version in ('before','after'):
 source=ARTIFACT/('source_'+version)
 manifest=json.loads((ARTIFACT/(version+'_sha256.json')).read_text())
 import hashlib
 for name,value in manifest.items():
  if hashlib.sha256((source/name).read_bytes()).hexdigest()!=value:raise RuntimeError('Frozen source mismatch: '+name)
conditions=[('before','phase_adaptive'),('after','phase_adaptive'),('before','rcond_10'),('after','rcond_10')]
records=[];env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
for graph in ('star','pumpkin','tadpole'):
 for rep in range(-1,3):
  order=conditions[(rep+1)%4:]+conditions[:(rep+1)%4]
  for version,method in order:
   source=ARTIFACT/('source_'+version)
   path=OUT/'comparison'/f'{graph}_{version}_{method}_{rep}.json';path.parent.mkdir(exist_ok=True)
   start=time.perf_counter()
   try:
    completed=subprocess.run([sys.executable,str(ARTIFACT/'worker.py'),'--source',str(source),'--graph',graph,'--method',method,'--out',str(path)],env=env,cwd=source,capture_output=True,text=True,timeout=120)
    row=json.loads(path.read_text()) if path.exists() else dict(status='failed',reason='Missing worker record')
    if completed.returncode and row['status']=='resolved':row.update(status='failed',reason='Nonzero exit with success record')
    if completed.returncode:row['stderr']=completed.stderr[-2000:]
   except subprocess.TimeoutExpired:row=dict(status='timeout',reason='120-second external deadline')
   row.update(version=version,method=method,graph=graph,repetition=rep,parent_wall_seconds=time.perf_counter()-start)
   path.write_text(json.dumps(row,indent=2)+'\n');records.append(row)
   print(graph,version,method,rep,row['status'],round(row.get('seconds',{}).get('total',0),4),flush=True)
   if row['status']!='resolved':
    (OUT/'comparison_failed.json').write_text(json.dumps(row,indent=2)+'\n');raise SystemExit(1)
summary=[]
for graph in ('star','pumpkin','tadpole'):
 for method in ('phase_adaptive','rcond_10'):
  before=[r for r in records if r['graph']==graph and r['method']==method and r['version']=='before' and r['repetition']>=0]
  after=[r for r in records if r['graph']==graph and r['method']==method and r['version']=='after' and r['repetition']>=0]
  public_keys=['frequencies','blocks','displacement','velocity']
  reference={key:before[0]['mathematical'][key] for key in public_keys}
  for version_rows in [before,after]:
   for row in version_rows:
    if {key:row['mathematical'][key] for key in public_keys}!=reference:raise AssertionError('Public modes/projections changed: '+graph+' '+method)
    if row['mathematical']!=version_rows[0]['mathematical']:raise AssertionError('Within-version mathematical replay changed')
  times=lambda rows:{k:dict(min=min(r['seconds'][k] for r in rows),median=median(r['seconds'][k] for r in rows),max=max(r['seconds'][k] for r in rows)) for k in rows[0]['seconds']}
  b,c=times(before),times(after)
  summary.append(dict(graph=graph,method=method,before=b,after=c,speedup=b['total']['median']/c['total']['median'],exact_public_mode_and_projection_equality=True,before_wave_bound=before[0]['mathematical']['wave']['uniform_graph_L2_bound_display'],after_wave_bound=after[0]['mathematical']['wave']['uniform_graph_L2_bound_display'],analytical_frequency_error_upper=after[0]['analytical_frequency_error_upper_display']))
report=dict(status='passed',source_scope='frozen before/frozen after; Brio-style reconstruction, not author code',threads=1,warmups_per_condition=1,repetitions=3,measured_attempts=36,summary=summary)
(OUT/'comparison_summary.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2),flush=True)
