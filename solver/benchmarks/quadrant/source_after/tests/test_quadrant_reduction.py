"""Check rigorous quadrant restoration, boundaries and work refusals."""
from fractions import Fraction as F
import unittest
import mpmath

from metric_graph_solver import ResolutionError
from metric_graph_solver.validated import Integrals


class QuadrantReductionTests(unittest.TestCase):
    def assert_contains(self,interval,value,mp):
        self.assertLessEqual(mp.mpf(interval.lo.numerator)/interval.lo.denominator,value)
        self.assertLessEqual(value,mp.mpf(interval.hi.numerator)/interval.hi.denominator)

    def test_signed_quadrants_boundaries_and_large_phases(self):
        mp=mpmath.mp.clone();mp.dps=140
        engine=Integrals()
        values=[F(0),F(1,10**30),F(-7,3),F(10),F(10**12),F(-10**12)]
        # Binary64 pi denotes its actual rational value, not symbolic pi.
        pi_float=F(float(mp.pi))
        for n in range(-12,13):
            for offset in [F(-1,2**52),F(0),F(1,2**52)]:
                values.append(n*pi_float/4+offset)
        for z in values:
            exact=mp.mpf(z.numerator)/z.denominator
            for kind in ('sin','cos'):
                interval=engine.trig(kind,z)
                self.assert_contains(interval,getattr(mp,kind)(exact),mp)
                self.assertIs(interval,engine.trig(kind,z))

    def test_moments_after_quadrant_reduction(self):
        mp=mpmath.mp.clone();mp.dps=120
        engine=Integrals()
        for k in [F(-23,3),F(17,2),F(1,10**12)]:
            exact=mp.mpf(k.numerator)/k.denominator
            for kind in ('sin','cos'):
                for p in (0,3):
                    reference=mp.quad(lambda x:x**p*getattr(mp,kind)(exact*x),[0,1])
                    self.assert_contains(engine.moment(kind,p,k,F(1)),reference,mp)

    def test_budget_refusal_and_invalid_kind(self):
        with self.assertRaises(ResolutionError):
            Integrals(max_terms=1).trig('cos',F(7,10))
        with self.assertRaises(ValueError):Integrals().trig('invalid',F(7))

    def test_pi_uncertainty_is_not_discarded_at_huge_arguments(self):
        mp=mpmath.mp.clone();mp.dps=240
        z=F(10**100)
        for kind in ('sin','cos'):
            value=Integrals().trig(kind,z)
            self.assert_contains(value,getattr(mp,kind)(mp.mpf(z.numerator)),mp)
            self.assertGreaterEqual(value.hi-value.lo,F(1))


if __name__=='__main__':unittest.main()
