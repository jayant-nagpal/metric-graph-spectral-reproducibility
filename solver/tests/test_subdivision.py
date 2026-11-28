"""Subdivision equivalence, original-edge assurance and safe refusals."""
from fractions import Fraction as Q
from unittest.mock import patch
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
from study_harness.runner import supervise
from study_harness.worker import spectrum_payload,atomic
import numpy as np
from metric_graph_solver import Graph,Edge
from metric_graph_solver.benchmarks import case,quadrature_grid
from solver_revision_v2.subdivision import contract,pullback,solve_spatial
from solver_revision_v2.adaptive_verification import solve_spatial as old_solve
from solver_revision_v2.retained import fingerprint


def subdivide(g):
    edges=[];mapping={}
    for j,e in enumerate(g.edges):
        v=('inserted',j);L=e.length/2
        # Reverse and reorder one half to test coordinate, not just topology.
        edges.extend([Edge(e.id+'b',e.end,v,L),Edge(e.id+'a',e.start,v,L)])
        mapping[e.id+'a']=(e.id,0.,1)
        mapping[e.id+'b']=(e.id,e.length,-1)
    return Graph(edges),mapping

class SubdivisionTests(unittest.TestCase):
    def test_loop_incidence_and_two_parallel_edges_form_one_cycle(self):
        for g in [Graph([Edge('a',0,1,1),Edge('b',0,1,2)]),Graph([Edge('a',0,1,1),Edge('b',1,2,2),Edge('c',2,0,3)])]:
            r=contract(g);self.assertTrue(r.changed);self.assertEqual(len(r.graph.edges),1)
            e=r.graph.edges[0];self.assertEqual(e.start,e.end);self.assertEqual(len(r.graph.endpoints[e.start]),2)
            self.assertEqual(Q(e.length),sum((Q(e.length) for e in g.edges),Q(0)))
            self.assertEqual({p.original for p in r.segments},set(range(len(g.edges))))

    def test_original_anchors_are_identity_and_keep_all_backends(self):
        for name in ['star','pumpkin','tadpole']:
            g,_=case(name);self.assertFalse(contract(g).changed)
            a=solve_spatial(g,1.25*np.pi);b=old_solve(g,1.25*np.pi)
            self.assertEqual(a.status,'resolved');self.assertEqual(fingerprint(a.spectrum),fingerprint(b.spectrum))
            self.assertEqual(a.spatial,b.spatial)

    def test_unrepresentable_sum_declines_without_perturbing_graph(self):
        g=Graph([Edge('a',0,1,1),Edge('b',1,2,2**-54)])
        r=contract(g);self.assertFalse(r.changed);self.assertIs(r.graph,g)
        self.assertIn('not representable',r.reason)

    def test_disconnected_path_and_cycle_keep_zero_modes(self):
        g=Graph([Edge('a',0,1,1),Edge('b',1,2,1),Edge('c',3,4,1),Edge('d',4,3,1)])
        r=solve_spatial(g,1.25*np.pi);self.assertEqual(r.status,'resolved',r.reason)
        self.assertEqual(len(r.spectrum.graph.components),2);self.assertEqual(sum(r.spectrum.frequencies==0),2)
        self.assertEqual(len(contract(g).graph.edges),2)

    def test_subdivided_anchor_spectra_and_eigenspaces_match_closed_forms(self):
        for name in ['star','pumpkin','tadpole']:
            base,exact=case(name);g,mapping=subdivide(base);r=solve_spatial(g,1.25*np.pi)
            self.assertEqual(r.status,'resolved',r.reason)
            self.assertTrue(np.isfinite(r.spectrum.global_gram_error))
            with TemporaryDirectory() as d:atomic(Path(d)/'public.json',spectrum_payload(r.spectrum))
            modes=[m for m in exact if m[0]<1.25*np.pi];ks=np.array([m[0] for m in modes])
            self.assertEqual(len(ks),len(r.spectrum.frequencies));np.testing.assert_allclose(r.spectrum.frequencies,ks,atol=1e-10,rtol=0)
            G=np.zeros((len(ks),len(ks)));R=G.copy();overlap=G.copy()
            for e,x,w in quadrature_grid(g,64):
                edge,a,d=mapping[e.id];F=np.array([[f(edge,a+d*xx) for _,f in modes] for xx in x]);U=r.spectrum.basis(e.id,x)
                G+=U.T@(w[:,None]*U);R+=F.T@(w[:,None]*F);overlap+=U.T@(w[:,None]*F)
            np.testing.assert_allclose(G,np.eye(len(ks)),atol=1e-10)
            np.testing.assert_allclose(R,np.eye(len(ks)),atol=1e-10)
            for k in np.unique(ks):
                idx=np.flatnonzero(abs(ks-k)<1e-10)
                np.testing.assert_allclose(np.linalg.svd(overlap[np.ix_(idx,idx)],compute_uv=False),1,atol=1e-10)

    def test_pullback_values_derivatives_and_norm_on_reversed_edges(self):
        base,_=case('tadpole');g,_=subdivide(base);reduction=contract(g)
        reduced=old_solve(reduction.graph,1.25*np.pi).spectrum;s=pullback(g,reduction,reduced)
        for p in reduction.segments:
            e=g.edges[p.original];other=reduction.graph.edges[p.reduced];x=np.linspace(0,e.length,9);t=float(p.offset)+p.direction*x
            for d in [0,1]:
                np.testing.assert_allclose(s.basis(e.id,x,d),p.direction**d*reduced.basis(other.id,t,d),atol=1e-12)

    def test_missing_modes_are_rejected_on_original_graph(self):
        g,_=subdivide(case('star')[0]);reduced=contract(g).graph;s=old_solve(reduced,.75*np.pi).spectrum;s.blocks=[]
        with patch('solver_revision_v2.subdivision.discover_adaptive',return_value=s):r=solve_spatial(g,.75*np.pi)
        self.assertEqual(r.status,'coverage_unresolved');self.assertFalse(r.verification_attempts)

    def test_duplicated_public_columns_cannot_pass_mapped_helper(self):
        g,_=subdivide(case('star')[0]);real=pullback
        def corrupted(*args,**kwargs):
            s=real(*args,**kwargs)
            if not kwargs.get('exact',False):s.blocks[0].coefficients[:,1]=s.blocks[0].coefficients[:,0]
            return s
        with patch('solver_revision_v2.subdivision.pullback',side_effect=corrupted):r=solve_spatial(g,.75*np.pi)
        self.assertEqual(r.status,'spatial_bound_not_established');self.assertFalse(any(a['accepted'] for a in r.verification_attempts))

    def test_bad_public_frequency_cannot_pass_mapped_helper(self):
        g,_=subdivide(case('star')[0]);real=pullback
        def corrupted(*args,**kwargs):
            s=real(*args,**kwargs)
            if not kwargs.get('exact',False):s.blocks[0].k*=1.01
            return s
        with patch('solver_revision_v2.subdivision.pullback',side_effect=corrupted):r=solve_spatial(g,.75*np.pi)
        self.assertEqual(r.status,'spatial_bound_not_established')

    def test_declined_reduction_and_baselines_delegate_unchanged(self):
        marker=object()
        g=Graph([Edge('a',0,1,1),Edge('b',1,2,2**-54)])
        with patch('solver_revision_v2.subdivision.original_solve',return_value=marker) as call:
            self.assertIs(solve_spatial(g,2.),marker)
            call.assert_called_once_with(g,2.,'phase_adaptive',None,None)
        g,_=subdivide(case('pumpkin')[0])
        for method in ['rcond_10','rcond_100']:
            with patch('solver_revision_v2.subdivision.original_solve',return_value=marker) as call:
                self.assertIs(solve_spatial(g,2.,method),marker)
                call.assert_called_once_with(g,2.,method,None,None)

    def test_short_junction_branches_remain_explicit(self):
        g=Graph([Edge('a',0,1,2**-40),Edge('b',0,2,1),Edge('c',0,3,2)])
        r=contract(g);self.assertFalse(r.changed);self.assertIs(r.graph,g)

    def test_one_deadline_covers_mapped_fallback_and_discards_partial(self):
        with TemporaryDirectory() as d:
            p=Path(d)
            script="""import time,sys
from pathlib import Path
from unittest.mock import patch
from metric_graph_solver import Graph,Edge,ResolutionError
from solver_revision_v2.subdivision import solve_spatial
from study_harness.worker import atomic
p=Path(sys.argv[1])
g=Graph([Edge('a',0,1,1),Edge('b',1,2,2**-40)])
def direct(*a,**k):raise ResolutionError('force mapped fallback')
def mapped(*a,**k):
 atomic(p/'result.json',dict(status='resolved'))
 time.sleep(20)
with patch('solver_revision_v2.subdivision.certify_spatial',direct),patch('solver_revision_v2.subdivision.certify_mapped',mapped):
 solve_spatial(g,4.,progress=lambda z:atomic(p/'stage.json',z))
"""
            row=supervise([sys.executable,'-c',script,d],Path(__file__).resolve().parents[1],p/'result.json',p/'stage.json',p/'log',5)
            self.assertEqual(row['status'],'deadline_exhausted');self.assertEqual(row['stage'],'verification_mapped_retained_B')
            self.assertFalse(row['partial_result_accepted']);self.assertNotIn('spatial',row)

    def test_budget_refusal_and_unknown_backend(self):
        g,_=subdivide(case('tadpole')[0]);r=solve_spatial(g,1.25*np.pi,settings=dict(max_discovery_evaluations=1))
        self.assertEqual(r.status,'discovery_unresolved')
        with self.assertRaises(ValueError):solve_spatial(g,1.,'unknown')

if __name__=='__main__':unittest.main()
