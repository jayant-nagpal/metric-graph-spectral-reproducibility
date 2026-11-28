from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from types import SimpleNamespace
import importlib.util,json,sys,unittest
import numpy as np
from numpy.polynomial.legendre import leggauss
from metric_graph_solver import Graph,Edge,ResolutionError
from metric_graph_solver.benchmarks import case
from study_harness.worker import graph_for
from study_harness.runner import supervise
from solver_revision_v2.bounded_transfer import solve_spatial,raw_difference_squared,mode_parameters,certify_mapped
from solver_revision_v2.cached_subdivision import solve_spatial as previous
from solver_revision_v2.subdivision import contract
from solver_revision_v2.retained import fingerprint,raw_fields,field_norm_squared,Integrals
from solver_revision_v2.adaptive_verification import certificate_meets_target
ROOT=Path(__file__).resolve().parents[1]

def short_cycle():
 s=json.loads((ROOT/'outputs/solver_milestone_7/study_manifest.json').read_text());c=next(c for c in s['cases'] if c['id']=='cycle_4_ratio_2p40');g=graph_for(c)
 return g,12.5*np.pi/sum(g.lengths)

class BoundedTransferTests(unittest.TestCase):
    def test_zero_and_coefficient_only_envelopes(self):
        p={1:(Q(2),((Q(1),Q(0)),))};h={1:(Q(2),((Q(1),Q(0)),))}
        self.assertEqual(raw_difference_squared(p,h,[1],[Q(3)]),0)
        h={1:(Q(2),((Q(3,2),Q(-1,4)),))}
        self.assertEqual(raw_difference_squared(p,h,[1],[Q(3)]),Q(27,16))

    def test_envelope_dominates_independent_quadrature(self):
        nodes,weights=leggauss(160)
        for L in [Q(1,8),Q(1),Q(3)]:
            for kh in [Q(1),Q(1001,1000),Q(7)]:
                p={1:(Q(1),((Q(1),Q(1,5)),))};h={1:(kh,((Q(3,2),Q(-1,3)),))}
                upper=float(raw_difference_squared(p,h,[1],[L]));x=(nodes+1)*float(L)/2
                diff=1.5*np.sin(float(kh)*x)-np.cos(float(kh)*x)/3-np.sin(x)-np.cos(x)/5
                actual=float(np.dot(weights,diff**2)*float(L)/2)
                self.assertLessEqual(actual,upper+1e-12)

    def test_public_modes_and_helper_eigenvalue_enclosures_unchanged(self):
        g,k=short_cycle();old=previous(g,k,mode='early_fallback');r=solve_spatial(g,k)
        self.assertEqual(r.status,'resolved',r.reason);self.assertEqual(fingerprint(r.spectrum),fingerprint(old.spectrum))
        for a,b in zip(r.spatial['groups'],old.spatial['groups']):
            for key in ['frequency_enclosure_exact','eigenvalue_enclosure_exact','residual_frobenius_squared_upper_exact','outside_gap_lower_exact','gram_lower_exact','internal_raw_transfer']:
                self.assertEqual(a[key],b[key])
        self.assertTrue(certificate_meets_target(r.spatial,'1e-8'))

    def test_full_saved_decision_algebra_still_holds(self):
        g,k=short_cycle();r=solve_spatial(g,k)
        spec=importlib.util.spec_from_file_location('algebra',ROOT/'outputs/solver_milestone_8/audit.py');a=importlib.util.module_from_spec(spec);spec.loader.exec_module(a)
        a.spatial_check(dict(spectrum=dict(positive_count_estimate=r.spectrum.count_estimate,zero_modes=1),spatial=r.spatial,cutoff=k))
        for group in r.spatial['groups']:
            e=group['transfer_envelope'];h,d,ch=map(Q,[e['helper_gram_sqrt_lower_exact'],e['raw_difference_sqrt_upper_exact'],e['helper_correction_sqrt_upper_exact']])
            self.assertLessEqual(h*h,Q(e['helper_raw_gram_lower_exact']));self.assertGreaterEqual(d*d,Q(e['raw_difference_squared_upper_exact']))
            self.assertEqual((h-d)**2,Q(group['raw_mode_gram_lower_exact']));self.assertEqual((ch+d)**2,Q(group['correction_frobenius_squared_upper_exact']))

    def test_recorded_helper_parameters_allow_independent_difference_check(self):
        g,k=short_cycle();r=solve_spatial(g,k);blocks=[]
        for b in r.spatial['mapped_helper_blocks']:
            blocks.append(SimpleNamespace(k=Q(b['k_exact']),size=b['size'],coefficients=np.array([[Q(v) for v in row] for row in b['coefficients_exact']],dtype=object)))
        helper=SimpleNamespace(graph=g,blocks=blocks,basis=r.spectrum.basis)
        H,P=raw_fields(helper),raw_fields(r.spectrum);engine=Integrals(tolerance=Q('1e-60'))
        for group in r.spatial['groups']:
            lower=Q(0)
            for i in group['mode_indices']:
                interval=field_norm_squared([h[i]+p[i].scaled(-1) for h,p in zip(H,P)],g,engine)
                lower+=max(Q(0),interval.lo)
            self.assertLessEqual(lower,Q(group['transfer_envelope']['raw_difference_squared_upper_exact']))

    def test_corrupted_public_frequency_and_duplicate_columns_refused(self):
        import solver_revision_v2.bounded_transfer as module
        g,k=short_cycle();real=module.pullback
        for kind in ['frequency','duplicate']:
            def corrupt(*args,**kwargs):
                s=real(*args,**kwargs)
                if not kwargs.get('exact',False):
                    if kind=='frequency':s.blocks[0].k*=1.01
                    else:s.blocks[0].coefficients[:,1]=s.blocks[0].coefficients[:,0]
                return s
            with patch.object(module,'pullback',side_effect=corrupt):r=solve_spatial(g,k)
            self.assertNotEqual(r.status,'resolved');self.assertFalse(any(a['accepted'] for a in r.verification_attempts))

    def test_missing_modes_and_wrong_transfer_graph_refused(self):
        g,k=short_cycle();s=previous(contract(g).graph,k).spectrum;s.blocks=[]
        with patch('solver_revision_v2.bounded_transfer.discover_adaptive',return_value=s):r=solve_spatial(g,k)
        self.assertEqual(r.status,'coverage_unresolved')
        public=previous(g,k).spectrum;other=SimpleNamespace(graph=Graph([Edge('x',0,1,2)]))
        with self.assertRaises(ResolutionError):certify_mapped(public,other,[],lambda *a,**k:None)

    def test_insufficient_envelope_can_use_the_preserved_full_transfer(self):
        g,k=short_cycle()
        def insufficient(*a,**kwargs):raise ResolutionError('forced insufficient envelope')
        with patch('solver_revision_v2.bounded_transfer.certify_mapped',side_effect=insufficient):r=solve_spatial(g,k)
        self.assertEqual(r.status,'resolved');self.assertEqual(r.selected_verifier,'full_transfer_fallback');self.assertEqual(len(r.verification_attempts),3)

    def test_identity_and_baselines_remain_unchanged(self):
        g,_=case('tadpole')
        for method in ['phase_adaptive','rcond_10','rcond_100']:
            a=previous(g,1.25*np.pi,method);b=solve_spatial(g,1.25*np.pi,method)
            self.assertEqual(fingerprint(a.spectrum),fingerprint(b.spectrum));self.assertEqual(a.spatial,b.spatial)

    def test_same_deadline_discards_partial_transfer(self):
        with TemporaryDirectory() as d:
            p=Path(d);script="""import time,sys
from pathlib import Path
from unittest.mock import patch
from metric_graph_solver import Graph,Edge,ResolutionError
from solver_revision_v2.bounded_transfer import solve_spatial
from study_harness.worker import atomic
p=Path(sys.argv[1]);g=Graph([Edge('a',0,1,1),Edge('b',1,2,1)])
def direct(*a,**k):raise ResolutionError('force helper')
def transfer(*a,**k):
 atomic(p/'result.json',dict(status='resolved'))
 time.sleep(20)
with patch('solver_revision_v2.bounded_transfer.certify_spatial',direct),patch('solver_revision_v2.bounded_transfer.certify_mapped',transfer):
 solve_spatial(g,4.,progress=lambda z:atomic(p/'stage.json',z))
"""
            row=supervise([sys.executable,'-c',script,d],ROOT,p/'result.json',p/'stage.json',p/'log',5)
            self.assertEqual(row['status'],'deadline_exhausted');self.assertFalse(row['partial_result_accepted'])

if __name__=='__main__':unittest.main()
