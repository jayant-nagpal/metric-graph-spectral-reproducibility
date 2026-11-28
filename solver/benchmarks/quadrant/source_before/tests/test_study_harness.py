"""Independent-reference and execution-control qualification, not new study results."""
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path
import hashlib,json,sys,tempfile,unittest
from types import SimpleNamespace
import numpy as np

from metric_graph_solver import discover,certify_spatial,wave,verify_wave,EdgeData
from study_harness.references import (analytical_modes,quadrature,check_analytical,span_distance,
    ReferenceDisagreement,fem_reference,orientation_distance,path_wave_measurement)
from study_harness.worker import graph_for,spectrum_payload,restore_spectrum,restore_verified,data_for,execute,audit_wave_decision
from study_harness.runner import supervise,verify_files,aggregate,preserve_blocked,selected,ROOT

STUDY=json.loads((ROOT/'outputs/solver_milestone_7/study_manifest.json').read_text())
CASES={c['id']:c for c in STUDY['cases']}


class StudyHarnessTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.spectrum=discover(graph_for(CASES['star_3']),3.25*np.pi)
        cls.spatial=certify_spatial(cls.spectrum)

    def test_all_analytical_channels_match_frozen_families(self):
        checked=0
        for case in STUDY['cases']:
            if case['reference_frequency_families'] is None:continue
            band='high' if case['id'] in ['star_32','pumpkin_32'] else 'low'
            task=next(t for t in STUDY['spatial_tasks'] if t['case']==case['id'] and t['band']==band and t['realization']=='base')
            modes=analytical_modes(case,task['cutoff']);B=[]
            for edge,x,w in quadrature(case,task['cutoff'],48):
                B.append(np.sqrt(w[:,None])*np.column_stack([m.shape(edge,x) for m in modes]) if modes else np.empty((len(x),0)))
            B=np.concatenate(B)
            if modes:self.assertLess(np.linalg.norm(B.T@B-np.eye(len(modes)),2),1e-10,case['id'])
            checked+=1
        self.assertEqual(checked,33)

    def test_reference_checks_reject_missing_duplicate_and_shifted_modes(self):
        case=CASES['star_3'];p=spectrum_payload(self.spectrum)
        self.assertEqual(check_analytical(case,p,self.spatial)['status'],'analytical_reference_checked')
        bad=deepcopy(p);bad['blocks']=bad['blocks'][1:];bad['count']-=2
        with self.assertRaisesRegex(ReferenceDisagreement,'count'):check_analytical(case,bad,self.spatial)
        bad=deepcopy(p)
        for row in bad['blocks'][0]['coefficients']:row[1]=row[0]
        with self.assertRaisesRegex(ReferenceDisagreement,'rank deficient'):check_analytical(case,bad,self.spatial)
        bad=deepcopy(p);bad['blocks'][0]['k']+=1e-4
        with self.assertRaisesRegex(ReferenceDisagreement,'frequency'):check_analytical(case,bad,self.spatial)

    def test_orientation_roundtrip_and_field_space_comparison(self):
        case=CASES['star_3'];p=spectrum_payload(self.spectrum);variant=deepcopy(p)
        records=[]
        for b in p['blocks']:
            C=np.asarray(b['coefficients']);D=[];k=b['k']
            for j in reversed(range(len(p['edges']))):
                L=p['edges'][j]['length'];A,B=C[2*j:2*j+2]
                D.extend([-A*np.cos(k*L)+B*np.sin(k*L),A*np.sin(k*L)+B*np.cos(k*L)])
            records.append(dict(b,coefficients=np.array(D).tolist()))
        variant['blocks']=records;variant['edges']=[dict(e,start=e['end'],end=e['start']) for e in reversed(p['edges'])]
        result=orientation_distance(case,p,variant,self.spatial['groups'])
        self.assertLess(max(max(v) for v in result['measured_distances']),1e-12)
        restored=restore_spectrum(p)
        self.assertLess(np.max(abs(restored.basis('e0',np.array([.2,.7]))-self.spectrum.basis('e0',np.array([.2,.7])))),1e-15)

    def test_independent_fem_contains_known_path_eigenvalues(self):
        case=CASES['path_4_ratio_2p0'];s=discover(graph_for(case),3.25*np.pi/4)
        result=fem_reference(case,s.cutoff,spectrum_payload(s))
        self.assertEqual(result['status'],'floating_FEM_reference_checked')
        self.assertEqual(result['meshes'][-1]['positive_count_diagnostic'],[3,3])
        circle=dict(edges=[dict(id='circle',start=0,end=0,length=2.)])
        s=discover(graph_for(circle),1.625*np.pi)
        result=fem_reference(circle,s.cutoff,spectrum_payload(s))
        self.assertEqual(result['meshes'][-1]['positive_count_diagnostic'],[2,2])

    def test_declared_data_and_independent_path_wave_reference(self):
        case=CASES['path_4_ratio_2p0'];f,g=data_for(case,'bump')
        for edge in case['edges']:
            self.assertAlmostEqual(float(f[edge['id']](.5)),1/16)
            self.assertEqual(f[edge['id']].polynomial,(Q(0),Q(0),Q(1),Q(-2),Q(1)))
        rough,velocity=data_for(case,'rough_trig')
        self.assertEqual(velocity['e1'].polynomial,(Q(-1,2),))
        s=discover(graph_for(case),3.25*np.pi/4)
        # Exact constant solution is an independent sanity check of reflection
        # and the nonzero-velocity integral, including multiple periods.
        f={e.id:EdgeData(polynomial=(2,)) for e in s.graph.edges};g={e.id:EdgeData(polynomial=(3,)) for e in s.graph.edges}
        verified=verify_wave(wave(s,f,g),f,g,9.25,atol=1e-8)
        row=path_wave_measurement(case,verified,f,g,9.25)
        self.assertLess(max(row['graph_L2_errors']),1e-11)
        audit_wave_decision(verified.certificate)
        corrupt=deepcopy(verified.certificate);corrupt['uniform_graph_L2_bound_exact']='100'
        with self.assertRaisesRegex(ValueError,'algebra'):audit_wave_decision(corrupt)

    def test_parent_deadline_and_unexpected_exit_are_preserved(self):
        with tempfile.TemporaryDirectory() as d:
            out=Path(d)
            row=supervise([sys.executable,'-c','import time;time.sleep(10)'],ROOT,out/'result.json',out/'stage.json',out/'log',.15)
            self.assertEqual(row['status'],'deadline_exhausted');self.assertFalse(row['partial_result_accepted'])
            self.assertLess(row['parent_wall_seconds'],3)
            row=supervise([sys.executable,'-c','raise RuntimeError("deliberate failure")'],ROOT,out/'result.json',out/'stage.json',out/'log',2)
            self.assertEqual(row['status'],'unexpected_exception');self.assertNotEqual(row['returncode'],0)

    def test_worker_failure_category_and_timing_ineligibility(self):
        task=dict(id='unit_check',cutoff=3.25*np.pi,realization='base');settings=dict(STUDY['settings'],max_discovery_evaluations=1)
        with tempfile.TemporaryDirectory() as d:
            row=execute(dict(kind='spatial',method='phase_count',task=task,case=CASES['star_3'],settings=settings),Path(d)/'stage.json')
            self.assertEqual(row['status'],'discovery_unresolved');self.assertIn('budget',row['reason'])
            p=Path(d)/'result.json';p.write_text(json.dumps(row))
            summary=aggregate([dict(task='unit_check',method='phase_count',repetition=0,status=row['status'],solver_result=str(p))])
            self.assertFalse(summary['unit_check::phase_count']['three_repeat_comparison_eligible'])
            self.assertIsNone(summary['unit_check::phase_count']['successful_timing_summary'])
            strict=dict(STUDY['settings'],recovery_tolerance='1e-30')
            row=execute(dict(kind='spatial',method='phase_count',task=task,case=CASES['star_3'],settings=strict),Path(d)/'stage.json')
            self.assertEqual(row['status'],'recovery_unresolved')

    def test_frozen_original_registration_is_unchanged(self):
        # Check the actual frozen source rather than mutable development files.
        registered=json.loads((ROOT/'outputs/solver_milestone_7/registration_sha256.json').read_text())
        verify_files(ROOT/'outputs/solver_milestone_7/source_snapshot',registered)
        verify_files(ROOT,{name:value for name,value in registered.items() if name.startswith('outputs/')})
        tasks=selected(STUDY,SimpleNamespace(mode='qualify',cases=None,bands=None))
        self.assertEqual([t['id'] for t in tasks],['star_3__low','pumpkin_3__low','tadpole__low'])

    def test_blocked_tasks_remain_visible_and_cannot_be_silently_overwritten(self):
        with tempfile.TemporaryDirectory() as d:
            out=Path(d);prior=out/'prior.json';seal=out/'seal.json';p=out/'blocked.json'
            prior.write_text(json.dumps(dict(status='coverage_unresolved')));seal.write_text('{}')
            row=preserve_blocked(p,prior,dict(id='test'),'phase_count',seal)
            self.assertEqual(row['status'],'blocked_by_spatial_output')
            with self.assertRaisesRegex(ValueError,'preserved'):preserve_blocked(p,prior,dict(id='test'),'phase_count',seal)
            self.assertEqual(row,preserve_blocked(p,prior,dict(id='test'),'phase_count',seal,True))
            prior.write_text(json.dumps(dict(status='resolved')))
            with self.assertRaisesRegex(ValueError,'changed'):preserve_blocked(p,prior,dict(id='test'),'phase_count',seal,True)

    def test_reference_disagreement_distinguishes_unaccepted_output_from_false_claim(self):
        with tempfile.TemporaryDirectory() as d:
            out=Path(d);p=out/'solver.json';source=dict(status='coverage_unresolved',spectrum=spectrum_payload(self.spectrum),spatial=deepcopy(self.spatial))
            req=dict(kind='reference',method='phase_count',task=dict(cutoff=3.25*np.pi),case=CASES['star_3'],settings=STUDY['settings'],solver_result=str(p))
            source['spectrum']['count']-=2;p.write_text(json.dumps(source));req['solver_result_sha256']=hashlib.sha256(p.read_bytes()).hexdigest()
            self.assertEqual(execute(req,out/'stage.json')['status'],'unresolved_output_reference_mismatch')
            source['spectrum']=spectrum_payload(self.spectrum);source['spatial']['groups'][0]['eigenvalue_enclosure_exact']=['100','101']
            p.write_text(json.dumps(source));req['solver_result_sha256']=hashlib.sha256(p.read_bytes()).hexdigest()
            self.assertEqual(execute(req,out/'stage.json')['status'],'reference_disagreement')

    def test_wave_worker_saves_replayable_field_and_the_declared_target(self):
        with tempfile.TemporaryDirectory() as d:
            out=Path(d);p=out/'solver.json';p.write_text(json.dumps(dict(status='resolved',spectrum=spectrum_payload(self.spectrum),spatial=self.spatial)))
            req=dict(kind='wave',method='phase_count',task=dict(cutoff=3.25*np.pi,data='bump',horizon=1),case=CASES['star_3'],settings=STUDY['settings'],spatial_result=str(p),spatial_result_sha256=hashlib.sha256(p.read_bytes()).hexdigest())
            row=execute(req,out/'stage.json')
            self.assertIn(row['status'],['resolved','wave_bound_not_established'])
            self.assertEqual(Q(row['wave']['requested_atol_exact']),Q('1e-12'))
            self.assertEqual(Q(row['wave']['requested_rtol_exact']),Q('1e-8'))
            audit_wave_decision(row['wave']);restored=restore_verified(row,STUDY['settings'])
            box=restored.evaluate_interval('e0',Q(1,3),Q(2,5))
            self.assertLess(abs(float((box.lo+box.hi)/2)-restored.evaluate('e0',1/3,.4)),1e-12)


if __name__=='__main__':unittest.main()
