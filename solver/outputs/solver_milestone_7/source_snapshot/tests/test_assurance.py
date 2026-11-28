"""Coverage proofs, close-mode tests and infinite-series error checks."""
from fractions import Fraction
import json
from dataclasses import replace
import unittest
import numpy as np
from scipy.linalg import eigvalsh
from scipy.special import zeta

from metric_graph_solver import (Edge,Graph,ResolutionError,discover,wave,project,
    certify_band_count,check_coverage,audit_projection,wave_tail_bound,wave_error_budget)
from metric_graph_solver.benchmarks import case,quadrature_grid
from metric_graph_solver.coverage import _inertia
from metric_graph_solver.assurance_benchmarks import validate_draft,infinite_series_validation


class AssuranceTests(unittest.TestCase):
    def test_worked_solutions_from_latex_draft(self):
        for name in ('star','pumpkin','tadpole'):
            with self.subTest(graph=name):
                result=validate_draft(name)
                self.assertTrue(result['passed'],result)
                json.dumps(result)

    def test_infinite_series_poisson_tail(self):
        result=infinite_series_validation(6)
        self.assertTrue(result['passed'],result)
        json.dumps(result)

    def test_exact_rational_inertia_pivots(self):
        # Includes an invertible zero-diagonal pivot; diagonal-only LDL fails here.
        matrices=[np.array([[0,2],[2,3]]),np.array([[0,1,1],[1,0,2],[1,2,-1]]),
                  np.diag([-2,3,4]),np.array([[1,2,0],[2,1,3],[0,3,-4]])]
        for a in matrices:
            rows=[{j:Fraction(int(a[i,j])) for j in range(len(a)) if a[i,j]} for i in range(len(a))]
            self.assertEqual(_inertia(rows,list(range(len(a)))),int(sum(eigvalsh(a)<0)))
        with self.assertRaises(ResolutionError):
            _inertia([{}],[0])

    def test_exact_band_and_group_counts(self):
        for name,positive in [('star',9),('pumpkin',9),('tadpole',9),('circle',6),('star_plus_circle',15)]:
            with self.subTest(graph=name):
                graph,_=case(name)
                certificate=certify_band_count(graph,3.25*np.pi)
                self.assertEqual(certificate.positive_count,positive)
                coverage=check_coverage(discover(graph,3.25*np.pi),max_cells=512,max_refinements=2)
                self.assertTrue(coverage['all_group_boundaries_established'])

    def test_coverage_does_not_guess_at_resonance(self):
        graph,_=case('pumpkin')
        with self.assertRaises(ResolutionError):
            certify_band_count(graph,np.pi,max_cells=128,max_refinements=1)
        with self.assertRaises(ResolutionError):
            discover(graph,3.25*np.pi,coverage_options=dict(max_cells=6,max_refinements=0))
        unchecked=discover(graph,3.25*np.pi,verify_coverage=False)
        self.assertIsNone(unchecked.coverage_certificate)

    def test_independent_count_rejects_missing_group(self):
        graph,_=case('star')
        spectrum=discover(graph,3.25*np.pi)
        missing=replace(spectrum,blocks=spectrum.blocks[1:])
        with self.assertRaises(ResolutionError):
            check_coverage(missing,max_cells=512,max_refinements=1)

    def test_close_pumpkin_high_precision_recovery(self):
        for delta in [1e-6,1e-9]:
            graph=Graph([Edge(str(j),0,1,1+j*delta) for j in range(3)])
            spectrum=discover(graph,3.25*np.pi)
            self.assertEqual([b.size for b in spectrum.blocks],[1]*9)
            self.assertLess(spectrum.global_gram_error,1e-11)
            self.assertTrue(all(b.diagnostics['recovery_decimal_digits']==60 for b in spectrum.blocks))
            self.assertEqual(certify_band_count(graph,3.25*np.pi).positive_count,9)

    def test_nearby_exact_circles_separate_with_correct_subspaces(self):
        delta=1e-9
        lengths=[2.,2*(1+delta)]
        graph=Graph([Edge('a',0,0,lengths[0]),Edge('b',1,1,lengths[1])])
        spectrum=discover(graph,3.25*np.pi)
        self.assertEqual([b.size for b in spectrum.blocks],[2]*6)
        expected=sorted([2*np.pi*n/L for L in lengths for n in (1,2,3) for _ in range(2)])
        self.assertLess(max(abs(spectrum.frequencies[2:]-expected)),3e-14)
        # Each eigenspace must live on its own component, despite tiny level gaps.
        for block in spectrum.blocks:
            component=int(abs(block.k-np.pi*round(block.k/np.pi))>1e-12)
            other=1-component
            self.assertLess(np.linalg.norm(block.coefficients[2*other:2*other+2]),1e-11)

    def test_unseparated_cluster_not_declared_exact(self):
        graph=Graph([Edge(str(j),0,1,1+j*1e-12) for j in range(3)])
        spectrum=discover(graph,3.25*np.pi)
        self.assertEqual([b.size for b in spectrum.blocks],[3,3,3])
        self.assertTrue(all('unproved' in b.diagnostics['separation'] for b in spectrum.blocks))

    def test_infinite_series_projection_and_wave_tail(self):
        graph,_=case('star')
        def periodic(y):
            y=np.mod(y,2.)
            return np.pi**4*(1/90-y*y/12+y**3/12-y**4/48)
        data={e.id:lambda x:periodic(x) for e in graph.edges}
        zeros={e.id:lambda x:0. for e in graph.edges}
        previous=None
        for N in (3,6,12):
            spectrum=discover(graph,(N+.25)*np.pi)
            solution=wave(spectrum,data,zeros)
            audit=audit_projection(spectrum,data,solution.displacement)
            exact_tail=np.sqrt(1.5*zeta(8,N+1))
            self.assertLess(abs(audit['graph_L2_residual']/exact_tail-1),1e-8)
            if previous is not None:
                self.assertLess(exact_tail,previous/5)
            previous=exact_tail
            error=0.
            for e,x,w in quadrature_grid(graph):
                truth=(periodic(x+1.)+periodic(x-1.))/2
                error+=sum(w*abs(solution.evaluate(e.id,x,1.)-truth)**2)
            self.assertLess(abs(np.sqrt(error)/exact_tail-1),1e-8)
            tail=wave_tail_bound(spectrum.cutoff,1.,14.,0.,displacement_order=2)
            self.assertLess(exact_tail,tail['bound'])
            budget=wave_error_budget(solution,1.,tail)
            self.assertIsNone(budget['total_error_bound'])
            self.assertEqual(budget['target_met'],'not established from these indicators alone')


if __name__=='__main__':
    unittest.main()
