"""Qualification of fresh discovery plus mandatory common spatial verification."""
from fractions import Fraction as Q
from pathlib import Path
import json,unittest
import numpy as np
from metric_graph_solver.benchmarks import case
from study_harness.worker import graph_for,spectrum_payload
from study_harness.references import check_analytical
from study_harness.runner import verify_files
from solver_revision_v2.combined import solve_spatial,METHODS

ROOT=Path(__file__).resolve().parents[1]


class CombinedRevisionTests(unittest.TestCase):
    def test_all_backends_receive_the_same_retained_verification(self):
        for name in ['star','pumpkin','tadpole']:
            for method in METHODS:
                graph,_=case(name);stages=[];result=solve_spatial(graph,1.25*np.pi,method,progress=lambda d:stages.append(d['stage']))
                self.assertEqual(result.status,'resolved',(name,method,result.reason))
                self.assertEqual(result.spectrum.count_estimate,3)
                self.assertEqual(stages,['discovery_and_shared_recovery','independent_coverage','common_retained_verification'])
                self.assertTrue(result.spatial['public_spectrum_unchanged'])
                self.assertTrue(all(r['digits']==60 for r in result.spatial['retained_construction']))
                self.assertTrue(all(Q(g['raw_subspace_distance_upper_exact'])<=Q('1e-8') for g in result.spatial['groups']))

    def test_phase_pipeline_on_circle_components_and_reversed_coordinates(self):
        for name,expected in [('circle',2),('star_plus_circle',5)]:
            graph,_=case(name);result=solve_spatial(graph,1.25*np.pi)
            self.assertEqual(result.status,'resolved',result.reason);self.assertEqual(result.spectrum.count_estimate,expected)
        study=json.loads((ROOT/'outputs/solver_milestone_7/study_manifest.json').read_text())
        c=next(c for c in study['cases'] if c['id']=='tadpole');result=solve_spatial(graph_for(c,True),1.25*np.pi)
        self.assertEqual(result.status,'resolved',result.reason)
        self.assertEqual(check_analytical(c,spectrum_payload(result.spectrum),result.spatial,True)['status'],'analytical_reference_checked')

    def test_new_verifier_cannot_fill_missing_baseline_circle_modes(self):
        graph,_=case('circle')
        for method in ['rcond_10','rcond_100']:
            result=solve_spatial(graph,1.25*np.pi,method)
            self.assertEqual(result.status,'coverage_unresolved')
            self.assertIsNone(result.spatial)
            self.assertEqual(result.spectrum.count_estimate,0)

    def test_limits_invalid_method_and_original_sources(self):
        graph,_=case('star')
        for method in METHODS:
            result=solve_spatial(graph,1.25*np.pi,method,settings=dict(max_discovery_evaluations=1))
            self.assertEqual(result.status,'discovery_unresolved');self.assertIn('budget',result.reason)
        result=solve_spatial(graph,np.pi,settings=dict(max_coverage_cells=128,max_coverage_refinements=1))
        self.assertEqual(result.status,'coverage_unresolved')
        with self.assertRaises(ValueError):solve_spatial(graph,1.25*np.pi,'unknown')
        prior=json.loads((ROOT/'outputs/solver_milestone_12/representation_seal.json').read_text())
        # Historical source seals apply to the retained historical checkout.
        # Current development is allowed to differ; never rewrite the seal.
        verify_files(ROOT/'outputs/solver_milestone_12/representation_source_snapshot',prior['files'])
        verify_files(ROOT,{name:value for name,value in prior['files'].items() if name.startswith('outputs/')})


if __name__=='__main__':unittest.main()
