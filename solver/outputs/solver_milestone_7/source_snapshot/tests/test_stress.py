"""Spatial enclosures, conditioning regressions and large-phase arithmetic."""
from copy import deepcopy
from fractions import Fraction as F
import unittest
import mpmath
import numpy as np

from metric_graph_solver import Edge,Graph,EdgeData,ResolutionError,discover,wave,project,verify_wave,certify_spatial
from metric_graph_solver.validated import Integrals
from metric_graph_solver.benchmarks import case as old_case
from metric_graph_solver.stress_benchmarks import cases,path_mode_data,check_reference_enclosures,fem_crosscheck


class StressTests(unittest.TestCase):
    def test_large_phase_and_moments(self):
        engine=Integrals();mp=mpmath.mp.clone();mp.dps=120
        pi=engine.pi()
        self.assertLessEqual(mp.mpf(pi.lo.numerator)/pi.lo.denominator,mp.pi)
        self.assertGreaterEqual(mp.mpf(pi.hi.numerator)/pi.hi.denominator,mp.pi)
        for z in [F(25),F(10**12)+F(1,7),F(-10**9)]:
            zz=mp.mpf(z.numerator)/z.denominator
            for kind in ['sin','cos']:
                interval=engine.trig(kind,z);value=getattr(mp,kind)(zz)
                self.assertLessEqual(mp.mpf(interval.lo.numerator)/interval.lo.denominator,value)
                self.assertGreaterEqual(mp.mpf(interval.hi.numerator)/interval.hi.denominator,value)
                self.assertLess(interval.hi-interval.lo,F(1,10**30))
        for p in [0,3]:
            for kind in ['sin','cos']:
                value=mp.quad(lambda x:x**p*getattr(mp,kind)(25*x),[0,1])
                interval=engine.moment(kind,p,F(25),F(1))
                self.assertLessEqual(mp.mpf(interval.lo.numerator)/interval.lo.denominator,value)
                self.assertGreaterEqual(mp.mpf(interval.hi.numerator)/interval.hi.denominator,value)

    def test_original_spatial_enclosures(self):
        for name in ['star','pumpkin','tadpole','circle']:
            with self.subTest(graph=name):
                graph,reference=old_case(name);s=discover(graph,3.25*np.pi)
                result=certify_spatial(s,coverage_options=dict(max_cells=512,max_refinements=2))
                self.assertEqual(result['status'],'all_spatial_groups_enclosed')
                pi=Integrals().pi()
                for group in result['groups']:
                    a,b=map(F,group['frequency_group_boundary_exact']);lo,hi=map(F,group['eigenvalue_enclosure_exact'])
                    exact=[F(round(2*k/np.pi),2) for k,shape in reference if k>0 and float(a)<k<float(b)]
                    self.assertEqual(len(exact),group['dimension'])
                    for multiple in exact:
                        k=pi*multiple;lam=k*k
                        self.assertLessEqual(lo,lam.lo);self.assertGreaterEqual(hi,lam.hi)
                    self.assertLess(group['largest_principal_angle_sine_upper_display'],1e-10)
                    self.assertTrue(group['raw_subspace_nontrivial_bound'])
                    self.assertLess(group['raw_subspace_distance_upper_display'],1e-10)

    def test_new_topology_reference_enclosures(self):
        for case in cases():
            with self.subTest(graph=case.name):
                s=discover(case.graph,case.cutoff)
                result=certify_spatial(s,coverage_options=dict(max_cells=512,max_refinements=2))
                self.assertEqual(result['status'],'all_spatial_groups_enclosed')
                if case.kind=='mixed':
                    self.assertEqual(fem_crosscheck(case,s)['status'],'independent floating FEM cross-check passed')
                    continue
                comparison=check_reference_enclosures(case,s,result)
                self.assertEqual(comparison['eigenvalues_checked_in_rational_enclosures'],s.count_estimate)
                self.assertLess(comparison['max_frequency_absolute_error'],1e-10/case.graph.scale)

    def test_corrupt_subspace_is_not_certified(self):
        graph,_=old_case('star');s=deepcopy(discover(graph,3.25*np.pi))
        s.blocks[0].coefficients[:,1]=s.blocks[0].coefficients[:,0]
        result=certify_spatial(s,coverage_options=dict(max_cells=512,max_refinements=2))
        self.assertEqual(result['status'],'some_spatial_groups_unresolved')
        self.assertEqual(result['groups'][0]['status'],'unresolved')
        s.blocks=[]
        with self.assertRaises(ResolutionError):
            certify_spatial(s,coverage_options=dict(max_cells=512,max_refinements=2))

    def test_short_edge_lift_improvement(self):
        case=next(c for c in cases() if c.name=='path_ratio_1e12');s=discover(case.graph,case.cutoff)
        f=path_mode_data(case);g={e.id:EdgeData() for e in case.graph.edges};candidate=wave(s,f,g)
        old=verify_wave(candidate,f,g,1.,atol=1e-8,vertex_policy='mean')
        new=verify_wave(candidate,f,g,1.,atol=1e-8)
        self.assertEqual(old.certificate['status'],'accuracy_not_established')
        self.assertEqual(new.certificate['status'],'requested_accuracy_established')
        self.assertTrue(all(b.diagnostics['recovery_decimal_digits']==60 for b in s.blocks))

    def test_long_time_sampling_and_projection(self):
        graph=Graph([Edge('e0',0,1,1.)]);f={'e0':EdgeData(cosine=((1,np.pi),))};g={'e0':EdgeData()}
        candidate=wave(discover(graph,3.25*np.pi),f,g)
        v=verify_wave(candidate,f,g,1000.37,atol=1e-8)
        self.assertEqual(v.certificate['status'],'requested_accuracy_established')
        point=v.evaluate_interval('e0',F(3,10),1000.37)
        self.assertLess(point.hi-point.lo,F(1,10**30))
        long=verify_wave(candidate,f,g,1000000.37,atol=1e-8)
        self.assertEqual(long.certificate['status'],'accuracy_not_established')
        s=discover(graph,24.25*np.pi);p=project(s,{'e0':EdgeData(cosine=((1,24*np.pi),))})
        self.assertAlmostEqual(abs(p.values[-1]),1/np.sqrt(2),places=11)
        self.assertLess(max(abs(p.values[:-1])),1e-10)


if __name__=='__main__':
    unittest.main()
