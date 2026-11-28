from fractions import Fraction as Q
from dataclasses import FrozenInstanceError
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import json,sys,unittest
import numpy as np
from metric_graph_solver import Graph,Edge,ResolutionError
from metric_graph_solver.coverage import certify_band_count
from metric_graph_solver.benchmarks import case
from study_harness.worker import graph_for
from study_harness.runner import supervise
from solver_revision_v2.count_witnesses import CountWitnesses
from solver_revision_v2.cached_subdivision import solve_spatial
from solver_revision_v2.subdivision import solve_spatial as old_solve
from solver_revision_v2.cached_spatial import certify_spatial,DirectBoundInsufficient
from solver_revision_v2.retained import fingerprint
ROOT=Path(__file__).resolve().parents[1]

def path():return Graph([Edge('a',0,1,1),Edge('b',1,2,1)])

class CountReuseTests(unittest.TestCase):
    def test_success_reuse_returns_independent_witnesses(self):
        g=path();c=CountWitnesses(g);first=c(g,4.);expected=first.report()
        with self.assertRaises(FrozenInstanceError):first.positive_count=999
        altered=first.report();altered['positive_count']=999
        second=c(g,4.);self.assertIsNot(first,second);self.assertEqual(second.report(),expected)
        altered=second.report();altered['zero_modes']=999
        self.assertEqual(c(g,4.).report(),expected)
        self.assertEqual((c.computations,c.hits),(1,2))

    def test_cutoff_and_budgets_are_distinct_keys(self):
        g=path();c=CountWitnesses(g)
        for k,budget in [(4.,{}),(4.01,{}),(4.,dict(max_cells=8192)),(4.,dict(max_refinements=6))]:
            self.assertEqual(c(g,k,**budget).report(),certify_band_count(g,k,**budget).report())
            self.assertEqual(c(g,k,**budget).report(),certify_band_count(g,k,**budget).report())
        self.assertEqual((c.computations,c.hits),(4,4))

    def test_graph_mutation_refuses_cached_and_new_queries(self):
        g=path();c=CountWitnesses(g);c(g,4.)
        g.edges=(Edge('a',0,1,1),Edge('b',1,2,2))
        for k in [4.,5.]:
            with self.assertRaises(ResolutionError):c(g,k)
        g=path();c=CountWitnesses(g);c(g,4.);g.components=((0,),(1,))
        with self.assertRaises(ResolutionError):c(g,4.)

    def test_failed_computation_is_never_a_hit(self):
        g=path();calls=[]
        def counter(*a,**k):
            calls.append(1)
            if len(calls)==1:raise ResolutionError('forced count refusal')
            return certify_band_count(*a,**k)
        c=CountWitnesses(g,counter)
        with self.assertRaises(ResolutionError):c(g,4.)
        self.assertEqual(c(g,4.).positive_count,c(g,4.).positive_count)
        self.assertEqual((len(calls),c.failures,c.hits),(2,1,1))

    def test_incorrect_witness_binding_is_refused(self):
        g=path();wrong=certify_band_count(g,3.)
        c=CountWitnesses(g,lambda *a,**k:wrong)
        with self.assertRaises(ResolutionError):c(g,4.)
        self.assertEqual(c.snapshot()['stored_witnesses'],0)

    def test_completed_certificates_and_public_fields_equal_E(self):
        study=json.loads((ROOT/'outputs/solver_milestone_7/study_manifest.json').read_text())
        for name in ['path_4_ratio_2p0','cycle_4_ratio_2p40']:
            c=next(c for c in study['cases'] if c['id']==name);g=graph_for(c);cut=12.5*np.pi/sum(g.lengths)
            old=old_solve(g,cut);self.assertEqual(old.status,'resolved')
            for mode in ['cache_only','early_fallback']:
                r=solve_spatial(g,cut,mode=mode);self.assertEqual(r.status,'resolved',r.reason)
                self.assertEqual(fingerprint(r.spectrum),fingerprint(old.spectrum));self.assertEqual(r.spatial,old.spatial)
                self.assertGreater(r.discovery_diagnostics['count_witnesses']['hits'],0)

    def test_early_exit_is_only_an_insufficient_direct_route(self):
        study=json.loads((ROOT/'outputs/solver_milestone_7/study_manifest.json').read_text());c=next(c for c in study['cases'] if c['id']=='cycle_4_ratio_2p40');g=graph_for(c)
        r=solve_spatial(g,12.5*np.pi/sum(g.lengths),mode='early_fallback')
        self.assertEqual(r.status,'resolved');self.assertEqual(r.selected_verifier,'mapped_retained_B')
        d=r.verification_attempts[0]['short_circuit'];self.assertFalse(d['accepted']);self.assertLess(d['checked_groups'],d['total_groups'])
        self.assertEqual(d['remaining_groups_not_evaluated'],d['total_groups']-d['checked_groups'])
        self.assertTrue(r.verification_attempts[-1]['accepted'])

    def test_missing_and_duplicate_modes_cannot_be_validated_by_hits(self):
        g=path();s=old_solve(g,5.).spectrum;c=CountWitnesses(g);c(g,5.);s.blocks=[]
        with self.assertRaises(ResolutionError):certify_spatial(s,count_provider=c)
        g,_=case('star');s=old_solve(g,.75*np.pi).spectrum;s.blocks[0].coefficients[:,1]=s.blocks[0].coefficients[:,0];c=CountWitnesses(g);c(g,.75*np.pi)
        with self.assertRaises(DirectBoundInsufficient):certify_spatial(s,count_provider=c,stop_raw_target='1e-8')

    def test_identity_and_baselines_delegate_unchanged(self):
        g,_=case('tadpole')
        for method in ['phase_adaptive','rcond_10','rcond_100']:
            a=old_solve(g,1.25*np.pi,method);b=solve_spatial(g,1.25*np.pi,method)
            self.assertEqual(fingerprint(a.spectrum),fingerprint(b.spectrum));self.assertEqual(a.spatial,b.spatial)

    def test_full_deadline_discards_partial_result_during_fallback(self):
        with TemporaryDirectory() as d:
            p=Path(d);script="""import sys,time
from pathlib import Path
from unittest.mock import patch
from metric_graph_solver import Graph,Edge,ResolutionError
from solver_revision_v2.cached_subdivision import solve_spatial
from study_harness.worker import atomic
p=Path(sys.argv[1]);g=Graph([Edge('a',0,1,1),Edge('b',1,2,1)])
def direct(*a,**k):raise ResolutionError('forced')
def mapped(*a,**k):
 atomic(p/'result.json',dict(status='resolved'))
 time.sleep(20)
with patch('solver_revision_v2.cached_subdivision.certify_spatial',direct),patch('solver_revision_v2.cached_subdivision.certify_mapped',mapped):
 solve_spatial(g,4.,mode='early_fallback',progress=lambda z:atomic(p/'stage.json',z))
"""
            r=supervise([sys.executable,'-c',script,d],ROOT,p/'result.json',p/'stage.json',p/'log',5)
            self.assertEqual(r['status'],'deadline_exhausted');self.assertEqual(r['stage'],'verification_mapped_retained_B');self.assertFalse(r['partial_result_accepted'])

if __name__=='__main__':unittest.main()
