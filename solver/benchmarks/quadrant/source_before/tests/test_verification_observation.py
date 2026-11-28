from fractions import Fraction as Q
from unittest.mock import patch
import unittest
from metric_graph_solver import Graph,Edge
from solver_revision_v2.subdivision import solve_spatial
from solver_revision_v2.retained import fingerprint
from solver_revision_v2.verification_observation import VerificationObservation,count_key
from metric_graph_solver import spatial_assurance

class VerificationObservationTests(unittest.TestCase):
    def test_transparency_and_repeated_counts(self):
        g=Graph([Edge('a',0,1,1),Edge('b',1,2,1)])
        plain=solve_spatial(g,4.)
        with VerificationObservation() as o:r=solve_spatial(g,4.)
        self.assertEqual(r.status,'resolved');self.assertEqual(r.spatial,plain.spatial)
        self.assertEqual(fingerprint(r.spectrum),fingerprint(plain.spectrum))
        self.assertGreater(o.operations['band_count']['calls'],len(o.count_keys))
        self.assertTrue(o.closed)

    def test_key_covers_geometry_cut_and_budgets(self):
        g=Graph([Edge('a',0,1,1),Edge('b',1,2,1)])
        base=count_key(g,4.,{})
        self.assertEqual(base,count_key(g,4.,dict(max_cells=4096,max_refinements=5)))
        self.assertNotEqual(base,count_key(g,4.000000000000001,{}))
        self.assertNotEqual(base,count_key(g,4.,dict(max_cells=4097)))
        self.assertNotEqual(base,count_key(Graph([Edge('a',0,1,1),Edge('b',1,0,1)]),4.,{}))

    def test_restore_on_exception(self):
        before=spatial_assurance.certify_band_count
        with self.assertRaises(RuntimeError):
            with VerificationObservation():raise RuntimeError('forced')
        self.assertIs(spatial_assurance.certify_band_count,before)

if __name__=='__main__':unittest.main()
