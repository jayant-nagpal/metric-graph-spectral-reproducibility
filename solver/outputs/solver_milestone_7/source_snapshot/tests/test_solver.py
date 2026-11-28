"""Scientific validation and refusal tests, independent of internal row ordering."""
import unittest
import numpy as np
from scipy.linalg import eigh

from metric_graph_solver import Edge, Graph, ResolutionError, discover, project, wave, poisson
from metric_graph_solver.benchmarks import case, validate, quadrature_grid


class SolverTests(unittest.TestCase):
    def test_exact_end_to_end_all_graphs(self):
        for name in ('star','pumpkin','tadpole','circle','star_plus_circle'):
            with self.subTest(graph=name):
                result = validate(name)
                self.assertTrue(result['passed'],result)

    def test_scaling(self):
        for scale in (1e-3,1e3):
            with self.subTest(scale=scale):
                self.assertTrue(validate('tadpole',scale)['passed'])

    def test_orientation_and_edge_order(self):
        graph,_ = case('tadpole')
        reversed_graph = Graph([Edge('e1',1,1,2.),Edge('e0',1,0,1.)])
        original = discover(graph,3.25*np.pi)
        reversed_spectrum = discover(reversed_graph,3.25*np.pi)
        # An arbitrary analytic field, not aligned with the numerical basis.
        def f(e,x):
            return np.cos(np.pi*x) if e=='e0' else -np.cos(np.pi*x)+np.sin(np.pi*x)
        data = {e.id:lambda x,e=e: f(e.id,x) for e in graph.edges}
        reverse_data = {'e0': lambda x:f('e0',1-x),'e1':lambda x:f('e1',2-x)}
        p,q = project(original,data),project(reversed_spectrum,reverse_data)
        for e in graph.edges:
            x=np.linspace(0,e.length,101)
            actual=original.basis(e.id,x)@p.values
            reverse=reversed_spectrum.basis(e.id,e.length-x)@q.values
            self.assertLess(max(abs(actual-reverse)),1e-8)

    def test_componentwise_compatibility_not_global_mean(self):
        graph = Graph([Edge('a',0,0,1.),Edge('b',1,1,1.)])
        spectrum = discover(graph,2.5*np.pi)
        self.assertEqual(len(graph.components),2)
        with self.assertRaises(ResolutionError):
            poisson(spectrum,{'a':lambda x:1.,'b':lambda x:-1.})
        zero={'a':lambda x:0.,'b':lambda x:0.}
        velocity={'a':lambda x:1.,'b':lambda x:-2.}
        solution=wave(spectrum,zero,velocity)
        self.assertAlmostEqual(solution.evaluate('a',.3,3.).real,3.)
        self.assertAlmostEqual(solution.evaluate('b',.3,3.).real,-6.)

    def test_circle_condition_number_trap(self):
        spectrum=discover(Graph([Edge('loop',0,0,2.)]),3.25*np.pi)
        self.assertEqual([b.size for b in spectrum.blocks],[2,2,2])

    def test_perturbed_pumpkin_separates(self):
        graph=Graph([Edge(str(j),0,1,1+j*1e-6) for j in range(3)])
        spectrum=discover(graph,3.25*np.pi)
        self.assertEqual(spectrum.count_estimate,9)
        self.assertEqual([b.size for b in spectrum.blocks],[1]*9)

    def test_incommensurate_graph_against_independent_fem(self):
        graph=Graph([Edge('tail',0,1,1.),Edge('loop',1,1,np.sqrt(2)),
                     Edge('parallel_a',1,2,np.sqrt(3)),Edge('parallel_b',1,2,.7)])
        cutoff=4.7
        spectrum=discover(graph,cutoff)
        # Independent conforming P1 assembly, including private loop interiors.
        vertices={v:j for j,v in enumerate(graph.endpoints)}
        cells=[]
        next_node=len(vertices)
        for edge in graph.edges:
            count=max(2,int(np.ceil(edge.length*32)))
            nodes=[vertices[edge.start]]+list(range(next_node,next_node+count-1))+[vertices[edge.end]]
            next_node+=count-1
            cells.extend((a,b,edge.length/count) for a,b in zip(nodes[:-1],nodes[1:]))
        stiffness=np.zeros((next_node,next_node))
        mass=np.zeros_like(stiffness)
        for a,b,h in cells:
            indices=np.ix_([a,b],[a,b])
            stiffness[indices]+=np.array([[1.,-1.],[-1.,1.]])/h
            mass[indices]+=h*np.array([[2.,1.],[1.,2.]])/6
        fem=eigh(stiffness,mass,eigvals_only=True)
        positive=fem[len(graph.components):]
        # Conditional exact-arithmetic FEM brackets are evaluated in floats here.
        # This is an independent cross-check, not a numerical certificate.
        hmax=max(c[2] for c in cells)
        lower=positive/(1+(hmax/np.pi)**2*positive)
        below_upper=int(np.count_nonzero(positive<cutoff**2))
        below_lower=int(np.count_nonzero(lower<cutoff**2))
        self.assertEqual(below_upper,below_lower)
        self.assertEqual(spectrum.count_estimate,below_upper)
        eigenvalues=spectrum.frequencies[len(graph.components):]**2
        self.assertTrue(np.all(eigenvalues<=positive[:len(eigenvalues)]+1e-8))
        self.assertTrue(np.all(eigenvalues>=lower[:len(eigenvalues)]-1e-8))

    def test_failure_is_explicit(self):
        graph,_=case('pumpkin')
        with self.assertRaises(ResolutionError):
            discover(graph,np.pi)
        with self.assertRaises(ResolutionError):
            discover(graph,3.25*np.pi,frequency_tolerance=1e-16)
        with self.assertRaises(ResolutionError):
            discover(graph,3.25*np.pi,max_evaluations=2)
        with self.assertRaises(ValueError):
            project(discover(graph,1.),{'e0':lambda x:0.})

    def test_bad_input(self):
        for edges in ([],[Edge('a',0,1,0.)],[Edge('a',0,1,float('nan'))],
                      [Edge('a',0,1,1.),Edge('a',0,1,2.)]):
            with self.assertRaises(ValueError):
                Graph(edges)


if __name__=='__main__':
    unittest.main()
