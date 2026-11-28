"""Numerical transparency and safe partial diagnostics."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json,sys,unittest
import numpy as np
import mpmath
from metric_graph_solver.benchmarks import case
from solver_revision_v2.adaptive_verification import solve_spatial
from solver_revision_v2.observation import Observation
from solver_revision_v2.retained import fingerprint
from study_harness.runner import supervise
from study_harness.worker import graph_for
ROOT=Path(__file__).resolve().parents[1]

class ObservationTests(unittest.TestCase):
    def test_observer_preserves_public_fields_and_certificate(self):
        graph,_=case('star');plain=solve_spatial(graph,1.25*np.pi)
        with Observation() as observer:observed=solve_spatial(graph,1.25*np.pi)
        self.assertEqual(plain.status,observed.status)
        self.assertEqual(fingerprint(plain.spectrum),fingerprint(observed.spectrum))
        self.assertEqual(plain.spatial,observed.spatial)
        ops=observer.snapshot()['operations']
        self.assertEqual(ops['recovery_total']['calls'],1)
        self.assertGreater(ops['numpy_svd_top_level']['calls'],0)
        self.assertTrue(observer.closed)

    def test_high_precision_and_retained_work_are_separately_recorded(self):
        study=json.loads((ROOT/'outputs/solver_milestone_7/study_manifest.json').read_text())
        c=next(c for c in study['cases'] if c['id']=='path_4_ratio_2p40');graph=graph_for(c)
        with Observation() as observer:r=solve_spatial(graph,1.25*np.pi/sum(graph.lengths))
        self.assertEqual(r.status,'resolved',r.reason)
        self.assertEqual(r.selected_verifier,'retained_B')
        ops=observer.snapshot()['operations']
        self.assertEqual(ops['recovery_block_high_precision']['calls'],1)
        self.assertEqual(ops['helper_block_refinement']['calls'],1)
        self.assertGreater(ops['mp_svd']['calls'],1)
        self.assertTrue(all(v['calls']==v['completed']+v['failed'] for v in ops.values()))

    def test_wrappers_restore_after_an_exception(self):
        svd=np.linalg.svd;eig=type(mpmath.mp).eig
        with self.assertRaises(RuntimeError):
            with Observation():raise RuntimeError('deliberate test')
        self.assertIs(np.linalg.svd,svd);self.assertIs(type(mpmath.mp).eig,eig)

    def test_live_observation_cannot_accept_a_timed_out_result(self):
        with TemporaryDirectory() as d:
            p=Path(d);script='''from pathlib import Path
import sys,time
from solver_revision_v2.observation import Observation
p=Path(sys.argv[1])
with Observation(p/'diagnostics.json') as observer:
 observer.wrapper(lambda:time.sleep(20),'slow_work',event=True)()
'''
            row=supervise([sys.executable,'-c',script,d],ROOT,p/'result.json',p/'stage.json',p/'log',5)
            self.assertEqual(row['status'],'deadline_exhausted');self.assertFalse(row['partial_result_accepted'])
            partial=json.loads((p/'diagnostics.json').read_text())
            self.assertEqual(partial['active'][-1]['operation'],'slow_work')
            self.assertFalse(partial['closed']);self.assertNotIn('spectrum',row)

if __name__=='__main__':unittest.main()
