"""Qualification for the isolated adaptive-discovery candidate."""
from pathlib import Path
import json,unittest
import mpmath
import numpy as np
from metric_graph_solver import ResolutionError,certify_spatial
from metric_graph_solver.benchmarks import case
from study_harness.worker import graph_for
from solver_revision_v2.discovery import PhaseCounter,discover_adaptive

ROOT=Path(__file__).resolve().parents[1]


class PhaseRevisionTests(unittest.TestCase):
    def test_high_precision_counts_on_original_graphs_and_scales(self):
        for name,expected in [('star',9),('pumpkin',9),('tadpole',9),('circle',6),('star_plus_circle',15)]:
            graph,_=case(name);K=3.25*np.pi;counter=PhaseCounter(graph,K)
            self.assertEqual(counter.query(K*graph.scale,True),expected,name)
            self.assertEqual(counter.mp_eigensolves,2)
        for scale in [1e-3,1e3]:
            graph,_=case('star',scale);K=3.25*np.pi/scale
            self.assertEqual(PhaseCounter(graph,K).query(K*graph.scale,True),9)

    def test_matrix_is_rebuilt_from_incidence_not_promoted_double_entries(self):
        graph,_=case('star');mp=mpmath.mp.clone();mp.dps=60
        U,_,_=PhaseCounter(graph,1.).unitary(mp,0.)
        error=max(abs(v) for v in U*U.H-mp.eye(U.rows))
        lifted=mp.matrix(graph.scattering.tolist())
        old_error=max(abs(v) for v in lifted*lifted.H-mp.eye(U.rows))
        self.assertLess(error,mp.mpf('1e-55'));self.assertGreater(old_error,mp.mpf('1e-18'))

    def test_both_sides_of_preserved_blocked_cut_are_resolved(self):
        study=json.loads((ROOT/'outputs/solver_milestone_7/study_manifest.json').read_text())
        for name,before in [('path_4_ratio_2p40',47),('cycle_4_ratio_2p40',46)]:
            c=next(c for c in study['cases'] if c['id']==name);graph=graph_for(c)
            K=next(t['cutoff'] for t in study['spatial_tasks'] if t['case']==name and t['band']=='high')
            root=48*np.pi/float(__import__('fractions').Fraction(c['total_length_exact']))
            for k,expected in [(root-1e-11,before),(root+1e-11,48)]:
                counter=PhaseCounter(graph,K)
                with self.assertRaisesRegex(ResolutionError,'Floating phase cut'):counter.floating(k*graph.scale)
                self.assertEqual(counter.query(k*graph.scale),expected)
                self.assertEqual(counter.fallback_queries,1)

    def test_shared_verification_and_finite_failure_behaviour(self):
        graph,_=case('star');trace={};s=discover_adaptive(graph,3.25*np.pi,diagnostics=trace)
        self.assertEqual(s.count_estimate,9);self.assertEqual(s.coverage_certificate['positive_count'],9)
        self.assertEqual(certify_spatial(s)['status'],'all_spatial_groups_enclosed')
        limited={}
        with self.assertRaisesRegex(ResolutionError,'budget'):
            discover_adaptive(graph,3.25*np.pi,max_evaluations=1,diagnostics=limited)
        self.assertEqual(limited['eigensolve_evaluations'],1)
        with self.assertRaises(ResolutionError):
            discover_adaptive(graph,np.pi,coverage_options=dict(max_cells=128,max_refinements=1))
        with self.assertRaises(ValueError):discover_adaptive(graph,3.25*np.pi,phase_precisions=(60,60))


if __name__=='__main__':unittest.main()
