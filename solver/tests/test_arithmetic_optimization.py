"""Check optimized exact operations against the original product formula."""
from fractions import Fraction as F
import itertools
import unittest

from metric_graph_solver.validated import Interval, Expression, Integrals


class ExactArithmeticOptimizationTests(unittest.TestCase):
    def test_products_match_four_endpoint_formula(self):
        values=[F(-3),F(-1,3),F(-1,10**90),F(0),F(1,10**90),F(1,7),F(5)]
        intervals=[Interval(a,b) for a,b in itertools.combinations_with_replacement(values,2)]
        for left,right in itertools.product(intervals,repeat=2):
            products=[a*b for a in (left.lo,left.hi) for b in (right.lo,right.hi)]
            expected=Interval(min(products),max(products))
            self.assertEqual(left*right,expected,(left,right))

    def test_zero_midpoint_interval_is_not_zero(self):
        small=Interval(F(-1,100),F(1,100))
        expression=Expression([small], [('sin',F(2),small)])
        result=expression.norm_squared(F(1),Integrals())
        self.assertGreater(result.hi,0)

    def test_exact_zero_terms_do_not_request_moments(self):
        class NoMoments:
            def moment(self,*args):
                raise AssertionError('Exactly zero coefficient requested integration')
        expression=Expression([0,0,0,0],[('sin',1000000,0),('cos',2,0)])
        self.assertEqual(expression.norm_squared(F(1),NoMoments()),Interval.point(0))


if __name__=='__main__':unittest.main()
