"""Qualification of sufficient-check selection, refusals and shared deadline."""
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import json,sys,unittest
import numpy as np
from metric_graph_solver import discover,ResolutionError
from metric_graph_solver.benchmarks import case
from solver_revision_v2.adaptive_verification import solve_spatial,verify_adaptively,DEFAULTS,METHODS
from solver_revision_v2.retained import fingerprint
from study_harness.worker import graph_for
from study_harness.runner import supervise

ROOT=Path(__file__).resolve().parents[1]

class AdaptiveVerificationTests(unittest.TestCase):
    def test_simple_anchors_use_direct_for_every_backend(self):
        for name in ['star','pumpkin','tadpole']:
            for method in METHODS:
                graph,_=case(name);r=solve_spatial(graph,1.25*np.pi,method)
                self.assertEqual(r.status,'resolved',r.reason)
                self.assertEqual(r.selected_verifier,'direct')
                self.assertEqual(len(r.verification_attempts),1)
                self.assertTrue(r.verification_attempts[0]['accepted'])
                self.assertNotIn('verification_retained_B',r.seconds)

    def test_short_chain_uses_retained_without_changing_public_fields(self):
        study=json.loads((ROOT/'outputs/solver_milestone_7/study_manifest.json').read_text())
        for name in ['path_4_ratio_2p40','cycle_4_ratio_2p40']:
            c=next(c for c in study['cases'] if c['id']==name);g=graph_for(c)
            s=discover(g,2.5*np.pi/float(Q(c['total_length_exact'])));before=fingerprint(s);attempts=[]
            report,selected=verify_adaptively(s,DEFAULTS,attempts,lambda _:None)
            self.assertEqual(selected,'retained_B');self.assertEqual([a['accepted'] for a in attempts],[False,True])
            self.assertEqual(fingerprint(s),before)
            self.assertTrue(all(Q(g['raw_subspace_distance_upper_exact'])<=Q('1e-8') for g in report['groups']))

    def test_inaccurate_public_frequency_is_rejected_by_both_routes(self):
        graph,_=case('star');s=discover(graph,.75*np.pi);s.blocks[0].k*=1.01;attempts=[]
        _,selected=verify_adaptively(s,DEFAULTS,attempts,lambda _:None)
        self.assertIsNone(selected);self.assertEqual([a['accepted'] for a in attempts],[False,False])

    def test_duplicate_directions_are_rejected_by_both_routes(self):
        graph,_=case('star');s=discover(graph,.75*np.pi);s.blocks[0].coefficients[:,1]=s.blocks[0].coefficients[:,0];attempts=[]
        _,selected=verify_adaptively(s,DEFAULTS,attempts,lambda _:None)
        self.assertIsNone(selected);self.assertEqual(len(attempts),2)
        self.assertFalse(any(a['accepted'] for a in attempts))

    def test_missing_modes_fail_before_either_verifier(self):
        graph,_=case('circle')
        for method in ['rcond_10','rcond_100']:
            r=solve_spatial(graph,1.25*np.pi,method)
            self.assertEqual(r.status,'coverage_unresolved');self.assertEqual(r.verification_attempts,[])
        graph,_=case('star');s=discover(graph,.75*np.pi);s.blocks=[]
        with patch('solver_revision_v2.adaptive_verification.discover_adaptive',return_value=s):
            r=solve_spatial(graph,.75*np.pi)
        self.assertEqual(r.status,'coverage_unresolved');self.assertEqual(r.verification_attempts,[])

    def test_expected_resolution_failure_falls_back_but_programming_error_propagates(self):
        graph,_=case('star');s=discover(graph,.75*np.pi);attempts=[]
        with patch('solver_revision_v2.adaptive_verification.certify_spatial',side_effect=ResolutionError('test resource refusal')):
            _,selected=verify_adaptively(s,DEFAULTS,attempts,lambda _:None)
        self.assertEqual(selected,'retained_B');self.assertEqual(attempts[0]['reason'],'test resource refusal')
        with patch('solver_revision_v2.adaptive_verification.certify_spatial',side_effect=RuntimeError('unexpected')):
            with self.assertRaises(RuntimeError):verify_adaptively(s,DEFAULTS,[],lambda _:None)

    def test_one_external_deadline_discards_partial_fallback_result(self):
        # Exercise the real selector inside one supervised child. Expensive
        # verifiers are stand-ins so the deadline test is deterministic and short.
        with TemporaryDirectory() as d:
            p=Path(d);script='''import time
from pathlib import Path
from unittest.mock import patch
from metric_graph_solver import ResolutionError
from solver_revision_v2.adaptive_verification import verify_adaptively,DEFAULTS
from study_harness.worker import atomic
import sys
p=Path(sys.argv[1])
def direct(*a,**k):
 time.sleep(.15)
 raise ResolutionError('forced direct refusal')
def retained(*a,**k):
 atomic(p/'result.json',dict(status='resolved'))
 time.sleep(20)
with patch('solver_revision_v2.adaptive_verification.certify_spatial',direct),patch('solver_revision_v2.adaptive_verification.certify_retained',retained):
 verify_adaptively(None,DEFAULTS,[],lambda s:atomic(p/'stage.json',dict(stage=s)))
'''
            row=supervise([sys.executable,'-c',script,d],ROOT,p/'result.json',p/'stage.json',p/'log',5)
            self.assertEqual(row['status'],'deadline_exhausted');self.assertEqual(row['stage'],'verification_retained_B')
            self.assertFalse(row['partial_result_accepted']);self.assertNotIn('spatial',row)

    def test_discovery_budget_and_invalid_method_remain_explicit(self):
        graph,_=case('star')
        for method in METHODS:
            r=solve_spatial(graph,1.25*np.pi,method,settings=dict(max_discovery_evaluations=1))
            self.assertEqual(r.status,'discovery_unresolved');self.assertEqual(r.verification_attempts,[])
        with self.assertRaises(ValueError):solve_spatial(graph,1.25*np.pi,'unknown')

if __name__=='__main__':unittest.main()
