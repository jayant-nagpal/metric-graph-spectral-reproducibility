"""Run one isolated, fresh spatial-to-wave attempt; imports selected source."""
import argparse,json,sys,time,traceback
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--source',required=True);p.add_argument('--graph',required=True);p.add_argument('--method',required=True);p.add_argument('--out',required=True)
a=p.parse_args();sys.path.insert(0,str(Path(a.source).resolve()))
import numpy as np
from fractions import Fraction as Q
from metric_graph_solver.benchmarks import case,quadrature_grid
from metric_graph_solver.assurance_benchmarks import draft_reference
from metric_graph_solver.stopping_benchmarks import draft_data
from metric_graph_solver.core import wave
from metric_graph_solver.validated import EdgeData,verify_wave,Integrals
from solver_revision_v2.bounded_transfer import solve_spatial
row=dict(graph=a.graph,method=a.method,source=str(Path(a.source).resolve()))
try:
 t=time.perf_counter();graph,exact=case(a.graph);f=draft_data(a.graph,graph);g={e.id:EdgeData() for e in graph.edges}
 setup=time.perf_counter()-t
 t=time.perf_counter();s=solve_spatial(graph,3.25*np.pi,method=a.method);spatial_time=time.perf_counter()-t
 row.update(spatial_status=s.status,spatial_stage_times=s.seconds)
 if s.status!='resolved':raise RuntimeError(s.status+': '+str(s.reason))
 t=time.perf_counter();u=wave(s.spectrum,f,g);projection=time.perf_counter()-t
 t=time.perf_counter();v=verify_wave(u,f,g,10.,atol=1e-12,rtol=1e-8);wave_time=time.perf_counter()-t
 if v.certificate['status']!='requested_accuracy_established':raise RuntimeError(v.certificate['status'])
 row['seconds']=dict(setup=setup,spatial=spatial_time,projection=projection,wave_verification=wave_time,total=setup+spatial_time+projection+wave_time)
 row['mathematical']=dict(frequencies=s.spectrum.frequencies.tolist(),blocks=[dict(k=b.k,coefficients=b.coefficients.tolist()) for b in s.spectrum.blocks],
    spatial=s.spatial,wave=v.certificate,displacement=u.displacement.values.real.tolist(),velocity=u.velocity.values.real.tolist())
 if len(exact)!=10 or len(s.spectrum.frequencies)!=10:raise AssertionError('Analytical count differs')
 pi=Integrals().pi();frequency_error=Q(0)
 for k,(reference,_) in zip(s.spectrum.frequencies[1:],exact[1:]):
  factor=Q(round(2*reference/np.pi),2);reference_interval=pi*factor
  frequency_error=max(frequency_error,abs(Q(float(k))-reference_interval.lo),abs(Q(float(k))-reference_interval.hi))
 for group in s.spatial['groups']:
  lo,hi=map(Q,group['eigenvalue_enclosure_exact'])
  for index in group['mode_indices']:
   factor=Q(round(2*exact[index][0]/np.pi),2);ref=pi*factor;ref=ref*ref
   if not lo<=ref.lo<=ref.hi<=hi:raise AssertionError('Analytical eigenvalue containment failed')
 if any(Q(v['raw_subspace_distance_upper_exact'])>Q(1,10**8) for v in s.spatial['groups']):raise AssertionError('Spatial target failed')
 row['analytical_frequency_error_upper_exact']=str(frequency_error)
 row['analytical_frequency_error_upper_display']=float(frequency_error)
 if max(abs(s.spectrum.frequencies-np.array([k for k,_ in exact])))>1e-8:raise AssertionError('Analytical frequency mismatch')
 maximum=0.
 grid=quadrature_grid(graph,96)
 for t in (0.,.37,1.,10.):
  error=sum(float(np.dot(w,abs(v.evaluate(e.id,x,t)-draft_reference(a.graph,e.id,x,t))**2)) for e,x,w in grid)
  maximum=max(maximum,np.sqrt(error))
 if maximum>1e-8:raise AssertionError('Analytical wave mismatch')
 row.update(status='resolved',maximum_measured_analytical_wave_error=float(maximum))
except Exception as exc:
 row.update(status='failed',reason=repr(exc),traceback=traceback.format_exc())
Path(a.out).write_text(json.dumps(row,indent=2)+'\n')
raise SystemExit(0 if row['status']=='resolved' else 1)
