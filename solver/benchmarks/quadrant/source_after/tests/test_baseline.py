"""Baseline provenance identities and exact coverage-acceleration checks."""
from fractions import Fraction as F
import unittest
import numpy as np

from metric_graph_solver import Edge,Graph,ResolutionError,discover
from metric_graph_solver.baseline import discover_baseline,paper_pumpkin_matrix
from metric_graph_solver.coverage import _mesh,_discrete_count,_condensed_count,certify_band_count
from metric_graph_solver.benchmarks import case
from metric_graph_solver.poisson_audit import error_metrics


class BaselineTests(unittest.TestCase):
    def test_published_pumpkin_matrix_row_identity(self):
        lengths=np.sqrt([2.,3.,5.]);graph=Graph([Edge(str(j),0,1,L) for j,L in enumerate(lengths)])
        signs=np.diag([-1,-1,1,-1,-1,-1])
        for k in [1.,2.1,5.3,30.]:
            self.assertLess(np.max(abs(graph.matrix(k*graph.scale)-signs@paper_pumpkin_matrix(k,lengths))),1e-12)

    def test_condensed_inertia_matches_original_exact_elimination(self):
        graphs=[Graph([Edge('a',0,1,1.)]),Graph([Edge('a',0,0,1.)]),
                Graph([Edge('a',0,1,1.),Edge('b',0,1,.7),Edge('c',1,1,.3)]),
                Graph([Edge('a',0,0,1.),Edge('b',1,2,.75)])]
        compared=0
        for graph in graphs:
            for n in [2,3,5,8]:
                counts=[n]*len(graph.edges);cells,order=_mesh(graph,counts)
                for threshold in [F(1,7),F(11,3),F(49,5),F(101,2)]:
                    try:fast=_condensed_count(graph,counts,threshold)
                    except ResolutionError:continue
                    self.assertEqual(fast,_discrete_count(cells,order,threshold));compared+=1
        self.assertGreaterEqual(compared,50)

    def test_singular_interior_is_refined_not_guessed(self):
        graph=Graph([Edge('a',0,1,1.)])
        # Two cells give h=1/2 and zero interior diagonal at threshold 12.
        with self.assertRaises(ResolutionError):_condensed_count(graph,[2],F(12))
        cells,order=_mesh(graph,[3])
        self.assertEqual(_condensed_count(graph,[3],F(27)),_discrete_count(cells,order,F(27)))
        self.assertEqual(certify_band_count(graph,3.25*np.pi).positive_count,3)

    def test_poisson_relative_error_uses_same_constant_alignment(self):
        # Zero approximation against a nonzero mean-aligned reference has
        # relative L2 error exactly one. This catches a gauge-sign mismatch.
        result=error_metrics(np.array([]),np.empty((0,3,2)),np.array([]),np.array([],dtype=int),101)
        self.assertAlmostEqual(result['mean_aligned_graph_L2_relative'],1.,places=14)
        self.assertLessEqual(result['best_global_constant_sampled_max'],result['mean_aligned_sampled_max'])

    def test_baseline_recovers_all_repeated_directions(self):
        for name in ['star','pumpkin','tadpole']:
            graph,_=case(name);a=discover(graph,3.25*np.pi);b=discover_baseline(graph,3.25*np.pi)
            self.assertEqual([x.size for x in a.blocks],[x.size for x in b.blocks])
            self.assertLess(max(abs(a.frequencies-b.frequencies)),1e-10)
            self.assertLess(b.global_gram_error,1e-8)

    def test_baseline_failure_is_visible(self):
        graph,_=case('circle')
        with self.assertRaises(ResolutionError):discover_baseline(graph,3.25*np.pi)
        graph,_=case('star')
        with self.assertRaises(ResolutionError):discover_baseline(graph,3.25*np.pi,max_evaluations=2)
        with self.assertRaises(ValueError):discover_baseline(graph,3.25*np.pi,recovery_tolerance=float('nan'))


if __name__=='__main__':unittest.main()
