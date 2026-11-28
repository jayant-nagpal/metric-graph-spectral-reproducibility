"""Provenance and saved algebra/replay audit, not independent proof review.

Spatial decision algebra is retained from the milestone-4 audit.
"""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[1]

def read(p):return json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def untimed(x):
    if isinstance(x,dict):return {k:untimed(v) for k,v in x.items() if k not in ['seconds','parent_wall_seconds','request_fingerprint']}
    if isinstance(x,list):return [untimed(v) for v in x]
    return x

def spatial_check(row):
    s=row['spectrum'];assurance=row['spatial'];groups=assurance['groups']
    assert assurance['status']=='all_spatial_groups_enclosed'
    assert sum(g['dimension'] for g in groups)==s['positive_count_estimate']
    indices=[i for g in groups for i in g['mode_indices']]
    assert sorted(indices)==list(range(s['zero_modes'],s['zero_modes']+s['positive_count_estimate']))
    counts={F(float(v['boundary'])):v['certificate']['positive_count'] for v in assurance['coverage_boundaries']}
    assert counts[F(0)]==0 and counts[F(float(row['cutoff']))]==s['positive_count_estimate']
    previous=F(0)
    for g in groups:
        assert g['status']=='spatial_group_enclosed'
        a,b=map(F,g['frequency_group_boundary_exact'])
        assert a==previous and b>a;previous=b
        assert counts[b]-counts[a]==g['dimension']
        mu=F(g['centre_eigenvalue_exact']);gap=F(g['outside_gap_lower_exact'])
        lower=F(g['gram_lower_exact']);r2=F(g['residual_frobenius_squared_upper_exact'])
        assert gap==min(mu-a*a,b*b-mu)>0 and lower>0 and r2>=0
        assert r2<gap*gap*lower
        eta=F(g['largest_principal_angle_sine_upper_exact'])
        assert 0<=eta<=1 and eta*eta*gap*gap*lower>=r2
        radius=F(g['eigenvalue_radius_upper_exact'])
        assert radius>=0 and radius*radius*(lower-r2/(gap*gap))>=r2
        lo,hi=map(F,g['eigenvalue_enclosure_exact'])
        assert lo==max(a*a,mu-radius) and hi==min(b*b,mu+radius) and 0<=lo<=hi
        flo,fhi=map(F,g['frequency_enclosure_exact'])
        assert 0<=flo<=fhi and flo*flo<=lo and fhi*fhi>=hi
        raw=F(g['raw_subspace_distance_upper_exact']);g0=F(g['raw_mode_gram_lower_exact'])
        correction=F(g['correction_frobenius_squared_upper_exact'])
        assert g0>0 and correction>=0 and 0<=raw<=1
        assert g['raw_subspace_nontrivial_bound']==(raw<1)
        if raw<1:
            # Equivalent exact comparison with (sqrt(r2)/gap+sqrt(correction))²/g0.
            excess=raw*raw*g0-r2/(gap*gap)-correction
            assert excess>=0 and excess*excess>=4*r2*correction/(gap*gap)
    assert previous==F(float(row['cutoff']))


def main():
    seal=read(OUT/'harness_registration.json');snap=OUT/'source_snapshot'
    for name,value in seal['files'].items():
        assert digest(ROOT/name)==value,name
        assert digest(snap/name)==value,name
    original=read(ROOT/'outputs/solver_milestone_7/registration_sha256.json')
    for name,value in original.items():assert digest(ROOT/name)==value,name
    for name in ['tests.log','tests_replay.log']:
        text=(OUT/name).read_text();assert 'Ran 52 tests' in text and text.rstrip().endswith('OK'),name
    exits=read(OUT/'replay_exit_codes.json');assert len(exits)==2 and all(c==0 for c in exits.values())
    a=read(OUT/'qualification/run_summary.json');b=read(OUT/'qualification_replay/run_summary.json')
    assert a['status']==b['status']=='selected_batch_finished'
    assert a['planned_attempts']==b['planned_attempts']==9
    assert len(a['completed'])==len(b['completed'])==9
    checked=0;groups=0
    for x,y in zip(a['completed'],b['completed']):
        assert (x['task'],x['method'],x['status'],x['reference_status'])==(y['task'],y['method'],y['status'],y['reference_status'])
        assert x['status']=='resolved' and x['reference_status']=='analytical_reference_checked'
        for kind in ['solver_result','reference_result']:
            first,second=read(x[kind]),read(y[kind]);assert untimed(first)==untimed(second),(x['task'],x['method'],kind)
        for item in [x,y]:
            row=read(item['solver_result']);p=row['spectrum'];s=row['spatial']
            adapted=dict(spectrum=dict(positive_count_estimate=p['count'],zero_modes=s['zero_modes']),spatial=s,cutoff=p['cutoff'])
            spatial_check(adapted);groups+=len(s['groups'])
            assert p['count']==sum(z['size'] for z in p['blocks'])==12
            assert all(F(g['raw_subspace_distance_upper_exact'])<=F(1,10**8) for g in s['groups'])
            reference=read(item['reference_result'])['reference']
            assert reference['positive_modes']==12
            assert F(reference['scaled_frequency_error_upper_exact'])<=F(1,10**8)
            checked+=1
    evidence=dict(status='passed',unit_test_methods=52,registered_qualification_attempts=9,base_graphs=3,
        successful_attempts=9,reference_checked_attempts=9,frozen_replay_mathematical_fields_identical=True,
        spatial_groups_audited_across_original_and_replay=groups,spatial_decision_rows_audited=checked,
        sealed_files=len(seal['files']),original_registration_files_preserved=len(original),replay_exit_codes=exits,
        full_registered_study_complete=False,registered_wave_study_started=False,registered_timing_study_started=False,
        independent_review='pending',scope='self-authored tests, replay and exact saved-decision algebra; not independent norm/proof/code verification')
    (OUT/'audit_results.json').write_text(json.dumps(evidence,indent=2)+'\n');print(json.dumps(evidence,indent=2))

if __name__=='__main__':main()
