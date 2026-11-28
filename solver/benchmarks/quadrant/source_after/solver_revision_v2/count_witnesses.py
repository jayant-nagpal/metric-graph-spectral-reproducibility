"""Attempt-local reuse of established exact original-graph count witnesses."""
from fractions import Fraction as Q
import hashlib,json,time
from metric_graph_solver.core import ResolutionError
from metric_graph_solver.coverage import CountCertificate,certify_band_count


def geometry_key(graph):
    vertices={v:i for i,v in enumerate(graph.endpoints)}
    try:
        return (tuple((e.id,vertices[e.start],vertices[e.end],Q(e.length)) for e in graph.edges),
                tuple(tuple(p) for p in graph.endpoints.values()),tuple(tuple(c) for c in graph.components))
    except (KeyError,TypeError,ValueError) as exc:
        raise ResolutionError('Count witness graph structure is inconsistent') from exc


class CountWitnesses:
    """Bind one immutable graph; cache successful witnesses, never failures.

    Cutoffs are canonicalized exactly as the original counter does. Stored
    witness JSON is immutable. Every return reconstructs an independent object.
    No persistence or reuse between attempts is permitted by this interface.
    """
    def __init__(self,graph,counter=certify_band_count):
        self.geometry=geometry_key(graph);self.counter=counter;self._stored={}
        self.calls=self.hits=self.computations=self.failures=0
        self.wall=self.cpu=0.;self.records={}

    def __call__(self,graph,cutoff,max_cells=4096,max_refinements=5):
        if geometry_key(graph)!=self.geometry:raise ResolutionError('Count witness graph changed within attempt')
        key=(Q(float(cutoff)),max_cells,max_refinements)
        tag=hashlib.sha256(repr(key).encode()).hexdigest()
        row=self.records.setdefault(tag,dict(cutoff_exact=str(key[0]),max_cells=max_cells,max_refinements=max_refinements,queries=0,hits=0,computations=0,failures=0))
        row['queries']+=1;self.calls+=1
        if key in self._stored:
            self.hits+=1;row['hits']+=1
            return CountCertificate(**json.loads(self._stored[key]))
        self.computations+=1;row['computations']+=1;t=time.perf_counter();c=time.process_time()
        try:
            witness=self.counter(graph,cutoff,max_cells=max_cells,max_refinements=max_refinements)
            if not isinstance(witness,CountCertificate):raise ResolutionError('Counter returned an invalid witness type')
            if Q(witness.cutoff)!=key[0] or Q(witness.cutoff_squared_exact)!=key[0]**2 or witness.zero_modes!=len(graph.components):
                raise ResolutionError('Count witness input binding failed')
            if not isinstance(witness.positive_count,int) or witness.positive_count<0:raise ResolutionError('Invalid count witness dimension')
            encoded=json.dumps(witness.report(),sort_keys=True,allow_nan=False)
            self._stored[key]=encoded
            return CountCertificate(**json.loads(encoded))
        except BaseException:
            self.failures+=1;row['failures']+=1;raise
        finally:
            self.wall+=time.perf_counter()-t;self.cpu+=time.process_time()-c

    def snapshot(self):
        return dict(scope='one fixed graph and one solve attempt; successful exact witnesses only',
            calls=self.calls,hits=self.hits,computations=self.computations,failed_computations=self.failures,
            stored_witnesses=len(self._stored),queries=self.records,
            seconds=dict(count_computation_wall=self.wall,count_computation_cpu=self.cpu))
