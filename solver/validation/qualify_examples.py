"""Audit v1 CLI outputs against analytical families and the saved local pilot.

Run from the release root after documented CLI examples. Sample errors are
observations; rational group/wave certificates determine acceptance.
"""
import json,sys
from pathlib import Path
from fractions import Fraction as Q
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import numpy as np
from metric_graph_solver.benchmarks import case
from metric_graph_solver.assurance_benchmarks import draft_reference
from metric_graph_solver.validated import Integrals
rows=[];pi=Integrals().pi()
for name in ('star','pumpkin','tadpole'):
    out=ROOT/'validation'/('cli_'+name)
    r=json.loads((out/'result.json').read_text());pilot=json.loads((ROOT/f'validation/pre_release/{name}_phase_pilot.json').read_text())['mathematical']
    assert r['accepted'] and r['status']=='spatial_and_wave_resolved'
    spectrum=r['spectrum'];assert len(spectrum['frequencies'])==10
    public=dict(frequencies=spectrum['frequencies'],blocks=[dict(k=b['k'],coefficients=b['coefficients']) for b in spectrum['blocks']],displacement=r['displacement_coefficients'],velocity=r['velocity_coefficients'])
    assert public=={k:pilot[k] for k in public},name+': public output differs from frozen local pilot'
    assert r['wave']==pilot['wave'],name+': wave certificate differs'
    graph,exact=case(name);frequency_error=Q(0)
    for k,(reference,_) in zip(spectrum['frequencies'][1:],exact[1:]):
        factor=Q(round(2*reference/np.pi),2);ref=pi*factor
        frequency_error=max(frequency_error,abs(Q(k)-ref.lo),abs(Q(k)-ref.hi))
    for group in r['spatial']['groups']:
        lo,hi=map(Q,group['eigenvalue_enclosure_exact'])
        for index in group['mode_indices']:
            factor=Q(round(2*exact[index][0]/np.pi),2);ref=pi*factor;ref=ref*ref
            assert lo<=ref.lo<=ref.hi<=hi
        assert Q(group['raw_subspace_distance_upper_exact'])<=Q(1,10**8)
    assert Q(r['wave']['uniform_graph_L2_bound_exact'])<=Q(r['wave']['conservative_target_exact'])
    with np.load(out/'samples.npz',allow_pickle=False) as samples:
        maximum=0.
        for e in graph.edges:
            x=samples[e.id+'_x'];values=samples[e.id+'_wave'];assert values.shape==(4,101)
            for i,t in enumerate(samples['times']):
                maximum=max(maximum,float(np.max(abs(values[i]-draft_reference(name,e.id,x,float(t))))))
        assert maximum<1e-8
    rows.append(dict(graph=name,accepted=True,positive_directions=9,zero_directions=1,exact_pilot_public_and_wave_equality=True,analytical_eigenvalue_containment=True,frequency_reference_upper_display=float(frequency_error),wave_bound_display=r['wave']['uniform_graph_L2_bound_display'],wave_target_display=r['wave']['conservative_target_display'],maximum_measured_sample_error=maximum))
circle=json.loads((ROOT/'validation/cli_circle/result.json').read_text());assert circle['accepted'] and circle['status']=='spatial_only_resolved';assert len(circle['spectrum']['frequencies'])==7
result=dict(status='passed',scope='Three worked wave examples and one spatial circle; not external review or random-graph evidence',examples=rows,circle_spatial_only=True)
(ROOT/'validation/example_audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
