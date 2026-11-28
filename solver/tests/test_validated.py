"""Whole-wave residual bounds, interval arithmetic and honest adaptive stopping."""
from fractions import Fraction as F
from copy import deepcopy
import json
import unittest
import mpmath
import numpy as np

from metric_graph_solver import Edge,Graph,EdgeData,discover,wave,verify_wave,solve_wave_verified
from metric_graph_solver.validated import Integrals,Expression,Interval,sqrt_lower,sqrt_upper
from metric_graph_solver.benchmarks import case,quadrature_grid


class ValidatedTests(unittest.TestCase):
    def test_taylor_intervals_and_integrals(self):
        engine=Integrals()
        mp=mpmath.mp.clone()
        mp.dps=100
        for z in [F(0),F(1,10**20),F(-7,3),F(10)]:
            exact=mp.mpf(z.numerator)/z.denominator
            for kind in ['sin','cos']:
                bound=engine.trig(kind,z)
                true=getattr(mp,kind)(exact)
                lo=mp.mpf(bound.lo.numerator)/bound.lo.denominator
                hi=mp.mpf(bound.hi.numerator)/bound.hi.denominator
                self.assertLessEqual(lo,true)
                self.assertLessEqual(true,hi)
                for p in [0,3]:
                    integral=engine.moment(kind,p,z,F(1))
                    reference=mp.quad(lambda x:x**p*getattr(mp,kind)(exact*x),[0,1])
                    self.assertLessEqual(mp.mpf(integral.lo.numerator)/integral.lo.denominator,reference)
                    self.assertLessEqual(reference,mp.mpf(integral.hi.numerator)/integral.hi.denominator)

    def test_expression_product_integrals(self):
        # Mixed sine/cosine cross terms with unequal and nearly equal frequencies.
        engine=Integrals()
        expression=Expression([F(1,3),F(-2,7)],
            [('sin',F(2),F(3,5)),('cos',F(2)+F(1,10**18),F(-4,9)),('cos',F(0),F(1,8))])
        bound=expression.norm_squared(F(1),engine)
        mp=mpmath.mp.clone();mp.dps=100
        value=mp.quad(lambda x:(mp.mpf(1)/3-2*x/7+mp.mpf(3)/5*mp.sin(2*x)
                          -mp.mpf(4)/9*mp.cos((2+mp.mpf(1)/10**18)*x)+mp.mpf(1)/8)**2,[0,1])
        self.assertLessEqual(mp.mpf(bound.lo.numerator)/bound.lo.denominator,value)
        self.assertLessEqual(value,mp.mpf(bound.hi.numerator)/bound.hi.denominator)
        for q in [F(0),F(2),F(1,10**50)]:
            self.assertLessEqual(sqrt_lower(q)**2,q)
            self.assertGreaterEqual(sqrt_upper(q)**2,q)

    def test_finite_trig_wave_and_vertex_lift(self):
        for name in ['star','pumpkin','tadpole']:
            graph,_=case(name)
            f={e.id:EdgeData(cosine=((1.,np.pi),)) for e in graph.edges}
            if name=='tadpole':
                f={'e0':EdgeData(cosine=((1,np.pi),(2,np.pi/2))),
                   'e1':EdgeData(cosine=((-1,np.pi),),sine=((1,np.pi),(-1,np.pi/2)))}
            g={e.id:EdgeData(polynomial=(F(1,5),)) for e in graph.edges}
            verified=verify_wave(wave(discover(graph,3.25*np.pi),f,g),f,g,1.,atol=1e-8)
            self.assertEqual(verified.certificate['status'],'requested_accuracy_established')
            json.dumps(verified.certificate)
            # Exact lift laws must lie inside the interval endpoint evaluations.
            for mode in range(len(verified.frequencies)):
                for endpoints in graph.endpoints.values():
                    values=[];flux=Interval.point(0)
                    for j,end in endpoints:
                        x=graph.edges[j].length if end else 0.
                        expression=verified.corrected_modes[j][mode]
                        values.append(expression.value(x,verified.engine))
                        flux+=expression.value(x,verified.engine,1)*(-1 if end else 1)
                    for value in values[1:]:
                        difference=value-values[0]
                        self.assertLessEqual(difference.lo,0)
                        self.assertGreaterEqual(difference.hi,0)
                    self.assertLessEqual(flux.lo,0)
                    self.assertGreaterEqual(flux.hi,0)

    def test_stopping_includes_infinite_tail(self):
        graph,_=case('star')
        data={e.id:EdgeData(polynomial=(F(1,90),0,F(-1,12),F(1,12),F(-1,48))) for e in graph.edges}
        zero={e.id:EdgeData() for e in graph.edges}
        result=solve_wave_verified(graph,data,zero,[3.25*np.pi,6.25*np.pi],1.,atol=1e-5)
        self.assertEqual(result.status,'requested_accuracy_established')
        self.assertEqual(len(result.history),2)
        self.assertEqual(result.history[0]['status'],'accuracy_not_established')
        for certificate in result.history:
            horizon=F(certificate['time_horizon_exact'])
            scale=F(certificate['data_norm_enclosures']['displacement']['lower_exact'])+horizon*F(certificate['data_norm_enclosures']['velocity']['lower_exact'])
            self.assertEqual(scale,F(certificate['initial_data_scale_lower_exact']))
            target=F(certificate['requested_atol_exact'])+F(certificate['requested_rtol_exact'])*scale
            self.assertEqual(target,F(certificate['conservative_target_exact']))
            bound=F(certificate['initial_displacement_error']['upper_exact'])+horizon*F(certificate['initial_velocity_error']['upper_exact'])+horizon*horizon*F(certificate['equation_residual_uniform_upper_exact'])/2
            self.assertEqual(bound,F(certificate['uniform_graph_L2_bound_exact']))
            self.assertEqual(bound<=target,certificate['status']=='requested_accuracy_established')
        # Independent analytic tail (quartic cosine series divided by pi**4).
        from scipy.special import zeta
        exact=np.sqrt(1.5*zeta(8,7))/np.pi**4
        bound=float(F(result.solution.certificate['uniform_graph_L2_bound_exact']))
        self.assertLess(exact,bound)
        self.assertLess(bound,1e-5)
        exhausted=solve_wave_verified(graph,data,zero,[3.25*np.pi],1.,atol=1e-8)
        self.assertEqual(exhausted.status,'schedule_exhausted_accuracy_not_established')

    def test_wrong_data_or_frequencies_cannot_hide_behind_a_tail(self):
        graph,_=case('star')
        spectrum=discover(graph,3.25*np.pi)
        zero={e.id:EdgeData() for e in graph.edges}
        ones={e.id:EdgeData(polynomial=(1,)) for e in graph.edges}
        candidate=wave(spectrum,zero,zero)
        # Present the zero numerical field as an answer for nonzero initial data.
        verified=verify_wave(candidate,ones,zero,1.,atol=1e-8)
        self.assertEqual(verified.certificate['status'],'accuracy_not_established')
        self.assertGreater(float(F(verified.certificate['uniform_graph_L2_bound_exact'])),1.)
        wrong=deepcopy(spectrum)
        wrong.blocks[0].k*=1.001
        f={'e0':EdgeData(sine=((1,np.pi/2),)),
           'e1':EdgeData(sine=((-1,np.pi/2),)),'e2':EdgeData()}
        inaccurate=verify_wave(wave(wrong,f,zero),f,zero,1.,atol=1e-8)
        self.assertEqual(inaccurate.certificate['status'],'accuracy_not_established')
        self.assertGreater(inaccurate.certificate['equation_residual_uniform_upper_display'],1e-5)
        with self.assertRaises(ValueError):
            verify_wave(candidate,{e.id:lambda x:1. for e in graph.edges},zero,1.)
        unresolved=solve_wave_verified(graph,ones,zero,[3.25*np.pi],1.,verification_options=dict(max_terms=1))
        self.assertEqual(unresolved.status,'unresolved')
        self.assertIsNone(unresolved.solution)
        with self.assertRaises(ValueError):
            solve_wave_verified(graph,ones,zero,[3.,2.],1.)

    def test_zero_modes_and_certified_time_scope(self):
        graph=Graph([Edge('a',0,0,1.),Edge('b',1,1,1.)])
        f={'a':EdgeData(),'b':EdgeData()}
        g={'a':EdgeData(polynomial=(1,)),'b':EdgeData(polynomial=(-2,))}
        result=solve_wave_verified(graph,f,g,[2.5*np.pi],3.,atol=1e-8)
        self.assertEqual(result.status,'requested_accuracy_established')
        relative=verify_wave(result.solution.original,f,g,3.,atol=0.,rtol=1e-8)
        self.assertEqual(relative.certificate['status'],'requested_accuracy_established')
        c=relative.certificate
        self.assertEqual(F(c['conservative_target_exact']),F(c['requested_rtol_exact'])*F(c['initial_data_scale_lower_exact']))
        for edge,value in [('a',3),('b',-6)]:
            interval=result.solution.evaluate_interval(edge,F(1,3),3.)
            # Difference from exact constant solution is bounded; interval
            # encloses the reconstruction, which need not equal the true field.
            error=max(abs(interval.lo-value),abs(interval.hi-value))
            self.assertLess(error,F(1,10**8))
        with self.assertRaises(ValueError):
            result.solution.evaluate_interval('a',.3,4.)


if __name__=='__main__':
    unittest.main()
