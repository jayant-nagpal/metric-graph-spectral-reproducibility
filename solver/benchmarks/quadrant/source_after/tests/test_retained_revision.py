"""Fixed-public-field transfer and short-chain qualification."""
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path
import json,unittest
import mpmath
import numpy as np
from metric_graph_solver import discover,certify_spatial
from metric_graph_solver.benchmarks import case
from study_harness.worker import graph_for,spectrum_payload
from study_harness.references import check_analytical
from solver_revision_v2.retained import certify_retained,refine_block,physical_overlap,fingerprint

ROOT=Path(__file__).resolve().parents[1]


class RetainedRevisionTests(unittest.TestCase):
    def test_short_chain_bound_transfers_to_unchanged_public_modes(self):
        study=json.loads((ROOT/'outputs/solver_milestone_7/study_manifest.json').read_text())
        for name,factor in [('path_4_ratio_2p40',1.25),('cycle_4_ratio_2p40',2.5)]:
            c=next(c for c in study['cases'] if c['id']==name);graph=graph_for(c);K=factor*np.pi/float(Q(c['total_length_exact']))
            s=discover(graph,K);before=fingerprint(s);original=certify_spatial(s)
            self.assertTrue(any(Q(g['raw_subspace_distance_upper_exact'])>Q('1e-8') for g in original['groups']))
            result=certify_retained(s)
            self.assertEqual(result['status'],'all_spatial_groups_enclosed')
            self.assertTrue(all(Q(g['raw_subspace_distance_upper_exact'])<Q('1e-8') for g in result['groups']))
            self.assertEqual(before,fingerprint(s));self.assertEqual(result['public_spectrum_sha256'],before)
            self.assertEqual(check_analytical(c,spectrum_payload(s),result)['status'],'analytical_reference_checked')

    def test_accurate_helper_does_not_hide_inaccurate_public_frequency(self):
        graph,_=case('star');s=discover(graph,.75*np.pi);s.blocks[0].k*=1.01
        result=certify_retained(s);group=result['groups'][0]
        self.assertEqual(group['status'],'spatial_group_enclosed')
        self.assertLess(Q(group['internal_raw_transfer']['raw_subspace_distance_upper_exact']),Q('1e-8'))
        self.assertGreater(Q(group['raw_subspace_distance_upper_exact']),Q('1e-4'))
        self.assertGreater(Q(group['reported_frequency_displacement_upper_exact']),Q('1e-3'))

    def test_duplicate_public_directions_are_not_certified_by_helper(self):
        graph,_=case('star');s=discover(graph,.75*np.pi)
        s.blocks[0].coefficients[:,1]=s.blocks[0].coefficients[:,0]
        result=certify_retained(s)
        self.assertEqual(result['status'],'some_spatial_groups_unresolved')
        self.assertFalse(result['all_raw_subspaces_nontrivially_bounded'])

    def test_retention_and_cross_frequency_overlap_are_not_binary64(self):
        graph,_=case('star');s=discover(graph,.75*np.pi)
        block,record=refine_block(graph,s.blocks[0])
        self.assertIsInstance(block.k,Q)
        self.assertTrue(all(isinstance(v,Q) for v in block.coefficients.flat))
        self.assertLessEqual(record['svd_evaluations'],81)
        mp=mpmath.mp.clone();mp.dps=100;a=mp.pi;b=a+mp.mpf('1e-30');G=physical_overlap(mp,graph,a,b)
        for i,left in enumerate([mp.sin,mp.cos]):
            for j,right in enumerate([mp.sin,mp.cos]):
                expected=mp.quad(lambda x:left(a*x)*right(b*x),[0,1])
                self.assertLess(abs(G[i,j]-expected),mp.mpf('1e-80'))
        with self.assertRaises(ValueError):certify_retained(s,digits=16)


if __name__=='__main__':unittest.main()
