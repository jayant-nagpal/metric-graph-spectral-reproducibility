"""Adversarial checks of the distinction between coverage, spans and wave error."""
from copy import deepcopy
from dataclasses import replace
import unittest
import numpy as np

from metric_graph_solver import (
    EdgeData, ResolutionError, discover, check_coverage,
    certify_spatial, wave, verify_wave,
)
from metric_graph_solver.benchmarks import case


class ProofAuditTests(unittest.TestCase):
    def test_removed_all_blocks_cannot_reuse_a_positive_coverage_record(self):
        graph,_=case('star')
        spectrum=discover(graph,3.25*np.pi)
        damaged=replace(spectrum,blocks=[])
        # The graph count and old metadata still say nine, but none are supplied.
        self.assertEqual(damaged.coverage_certificate['positive_count'],9)
        with self.assertRaisesRegex(ResolutionError,'supplied mode dimension'):
            check_coverage(damaged)

    def test_empty_positive_band_is_valid_when_its_count_is_zero(self):
        graph,_=case('star')
        spectrum=discover(graph,0.25*np.pi)
        self.assertEqual(spectrum.blocks,[])
        result=check_coverage(spectrum)
        self.assertEqual(result['global_count']['positive_count'],0)
        self.assertTrue(result['all_group_boundaries_established'])

    def test_correct_count_is_insufficient_for_a_correct_subspace(self):
        graph,_=case('star')
        damaged=deepcopy(discover(graph,3.25*np.pi))
        damaged.blocks[0].coefficients[:,1]=damaged.blocks[0].coefficients[:,0]
        # Dimensions/counts alone cannot see duplicate function directions.
        self.assertTrue(check_coverage(damaged)['all_group_boundaries_established'])
        result=certify_spatial(damaged)
        self.assertEqual(result['groups'][0]['status'],'unresolved')
        self.assertIn('Gram',result['groups'][0]['reason'])

    def test_wave_residual_bound_does_not_imply_spectral_coverage(self):
        graph,_=case('star')
        spectrum=discover(graph,3.25*np.pi,verify_coverage=False)
        data={e.id:EdgeData() for e in graph.edges}
        verified=verify_wave(wave(spectrum,data,data),data,data,1.,atol=1e-8)
        self.assertEqual(verified.certificate['status'],'requested_accuracy_established')
        self.assertIsNone(verified.certificate['coverage'])
        self.assertIn('not recomputed',verified.certificate['coverage_record_origin'])
        self.assertEqual(verified.certificate['uniform_graph_L2_bound_exact'],'0')


if __name__=='__main__':unittest.main()
