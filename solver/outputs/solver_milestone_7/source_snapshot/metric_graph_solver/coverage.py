"""Independent band counts using conforming P1 bounds and rational inertia.

All arithmetic determining the count is Fraction arithmetic. A certificate is
for the exact values of the supplied binary64 lengths and cutoff, not uncertain
physical measurements. See the accompanying proof note before extending this
module to a different operator, mesh, mass matrix or vertex condition.
"""
from dataclasses import dataclass, asdict
from fractions import Fraction
import math

from .core import ResolutionError


def _add(matrix, i, j, value):
    result = matrix[i].get(j, Fraction(0)) + value
    if result:
        matrix[i][j] = result
    else:
        matrix[i].pop(j, None)


def _inertia(matrix, order):
    """Exact negative inertia by symmetric congruence, with 1x1/2x2 pivots.

    The argument is consumed. A zero diagonal with a nonzero off-diagonal has
    a nonsingular 2x2 pivot of negative determinant. An isolated zero is refused.
    Private edge nodes are eliminated first, keeping fill small on graph meshes.
    """
    active = set(order)
    negative = 0
    for p in order:
        if p not in active:
            continue
        diagonal = matrix[p].get(p, Fraction(0))
        neighbors = [i for i in matrix[p] if i != p and i in active]
        if diagonal:
            negative += int(diagonal < 0)
            for r, i in enumerate(neighbors):
                for j in neighbors[r:]:
                    update = -matrix[i][p]*matrix[p][j]/diagonal
                    _add(matrix,i,j,update)
                    if i!=j:
                        _add(matrix,j,i,update)
            eliminated = [p]
        else:
            if not neighbors:
                raise ResolutionError("Exact discrete pencil is singular at this comparison threshold")
            q = min(neighbors)
            a, b = matrix[p][q], matrix[q].get(q,Fraction(0))
            neighbors = sorted((set(matrix[p]) | set(matrix[q])) & active - {p,q})
            for r,i in enumerate(neighbors):
                ip, iq = matrix[i].get(p,Fraction(0)), matrix[i].get(q,Fraction(0))
                for j in neighbors[r:]:
                    jp, jq = matrix[j].get(p,Fraction(0)), matrix[j].get(q,Fraction(0))
                    update = b*ip*jp/(a*a)-(ip*jq+iq*jp)/a
                    _add(matrix,i,j,update)
                    if i!=j:
                        _add(matrix,j,i,update)
            negative += 1
            eliminated = [p,q]
        for node in eliminated:
            for neighbor in list(matrix[node]):
                matrix[neighbor].pop(node,None)
            matrix[node].clear()
            active.remove(node)
    return negative


def _mesh(graph, counts):
    vertices = {v:j for j,v in enumerate(graph.endpoints)}
    cells, next_node = [],len(vertices)
    for edge,count in zip(graph.edges,counts):
        nodes = [vertices[edge.start]]+list(range(next_node,next_node+count-1))+[vertices[edge.end]]
        next_node += count-1
        h = Fraction(float(edge.length))/count
        cells.extend((a,b,h) for a,b in zip(nodes[:-1],nodes[1:]))
    order = list(range(len(vertices),next_node))+list(range(len(vertices)))
    return cells,order


def _discrete_count(cells,order,threshold):
    matrix = [{} for _ in order]
    for a,b,h in cells:
        diagonal = 1/h-threshold*h/3
        off_diagonal = -1/h-threshold*h/6
        _add(matrix,a,a,diagonal)
        _add(matrix,b,b,diagonal)
        _add(matrix,a,b,off_diagonal)
        _add(matrix,b,a,off_diagonal)
    return _inertia(matrix,order)


def _condensed_count(graph,counts,threshold):
    """Same exact FEM inertia, with integer Sturm chains and vertex condensation.

    Each edge's private interior is a constant tridiagonal pencil. Scale its
    entries by a positive denominator and compute leading minors as integers.
    Their sign variations count its negative eigenvalues. A nonsingular edge
    interior has a 2x2 exact Schur complement on its endpoint records. Assemble
    these on the original vertices, including both records of a self-loop.
    """
    vertices={v:j for j,v in enumerate(graph.endpoints)}
    vertex_matrix=[{} for v in vertices];negative=0
    for edge,count in zip(graph.edges,counts):
        h=Fraction(float(edge.length))/count
        a=1/h-threshold*h/3
        b=-1/h-threshold*h/6
        scale=math.lcm(a.denominator,b.denominator)
        A=int(a*scale);B=int(b*scale);D=2*A;r=count-1
        previous_previous=1;previous=D;last_sign=1
        if previous:
            sign=1 if previous>0 else -1
            negative+=int(sign!=last_sign);last_sign=sign
        for j in range(2,r+1):
            current=D*previous-B*B*previous_previous
            previous_previous,previous=previous,current
            if current:
                sign=1 if current>0 else -1
                negative+=int(sign!=last_sign);last_sign=sign
        determinant=previous
        if not determinant:
            raise ResolutionError('Exact edge-interior pencil is singular; refine the coverage mesh')
        diagonal=Fraction(A*determinant-B*B*previous_previous,scale*determinant)
        off=Fraction((-1)**r*B**(r+1),scale*determinant)
        start,end=vertices[edge.start],vertices[edge.end]
        _add(vertex_matrix,start,start,diagonal)
        _add(vertex_matrix,end,end,diagonal)
        _add(vertex_matrix,start,end,off)
        _add(vertex_matrix,end,start,off)
    return negative+_inertia(vertex_matrix,list(range(len(vertices))))


@dataclass(frozen=True)
class CountCertificate:
    cutoff: float
    positive_count: int
    zero_modes: int
    cells: int
    degrees_of_freedom: int
    refinement: int
    hmax_exact: str
    cutoff_squared_exact: str
    status: str = "band count established by rational inertia and conforming bounds"
    scope: str = "exact input float lengths/cutoff; no eigenfunction or per-window certificate"
    arithmetic_method: str = "integer edge Sturm counts and rational vertex Schur inertia"

    def report(self):
        return asdict(self)


def certify_band_count(graph, cutoff, max_cells=4096, max_refinements=5):
    """Prove a positive spectral count, or raise ResolutionError.

    For C=hmax/3 (>hmax/pi), lambda_h/(1+C² lambda_h) <= lambda <= lambda_h.
    If E=K² < 1/C², compare exact discrete counts at E and E/(1-C²E).
    Equality brackets the true count. Known component zero modes are removed.
    """
    if not math.isfinite(cutoff) or cutoff<=0:
        raise ValueError("Positive finite cutoff required")
    if max_cells<2*len(graph.edges) or max_refinements<0:
        raise ValueError("Coverage budget cannot accommodate the graph mesh")
    K = Fraction(float(cutoff))
    E = K*K
    counts = [max(2,math.ceil(2*K*Fraction(float(e.length)))) for e in graph.edges]
    last = None
    for refinement in range(max_refinements+1):
        if sum(counts)>max_cells:
            break
        cells,order = _mesh(graph,counts)
        hmax = max(h for a,b,h in cells)
        c_squared = hmax*hmax/9
        if c_squared*E<1:
            try:
                lower_count = _condensed_count(graph,counts,E)-len(graph.components)
                upper_count = _condensed_count(graph,counts,E/(1-c_squared*E))-len(graph.components)
            except ResolutionError as exc:
                last = str(exc)
            else:
                if lower_count==upper_count:
                    return CountCertificate(float(cutoff),lower_count,len(graph.components),
                        len(cells),len(order),refinement,str(hmax),str(E))
                if lower_count>upper_count or lower_count<0:
                    raise ResolutionError("Invalid conforming count bracket")
                last = f"positive count remains in [{lower_count}, {upper_count}]"
        counts = [2*n for n in counts]
    raise ResolutionError(f"Coverage certificate budget exhausted: {last or 'mesh too coarse'}")


def check_coverage(spectrum, **budgets):
    """Check global count and coarse groups; do not certify narrow root windows.

    Group boundaries lie halfway between returned frequency windows. With tiny
    gaps those boundaries may exceed the mesh budget. Such groups are explicitly
    unresolved; a global count alone does not prove each recovered root correct.
    """
    global_certificate = certify_band_count(spectrum.graph,spectrum.cutoff,**budgets)
    if global_certificate.positive_count != spectrum.count_estimate:
        raise ResolutionError("Independent exact band count disagrees with discovery")
    if sum(block.size for block in spectrum.blocks) != global_certificate.positive_count:
        raise ResolutionError("Independent exact band count disagrees with supplied mode dimension")
    cumulative,groups = 0,[]
    for i,block in enumerate(spectrum.blocks):
        cumulative += block.size
        boundary = spectrum.cutoff if i==len(spectrum.blocks)-1 else (block.window[1]+spectrum.blocks[i+1].window[0])/2
        try:
            certificate = global_certificate if boundary==spectrum.cutoff else certify_band_count(spectrum.graph,boundary,**budgets)
        except ResolutionError as exc:
            groups.append(dict(boundary=boundary,status="unresolved count boundary",reason=str(exc)))
        else:
            if certificate.positive_count!=cumulative:
                raise ResolutionError("Independent cumulative count disagrees with discovered groups")
            groups.append(dict(boundary=boundary,cumulative_count=cumulative,status="count established",
                               certificate=certificate.report()))
    return dict(global_count=global_certificate.report(),groups=groups,
                all_group_boundaries_established=all(g['status']=='count established' for g in groups),
                eigenpair_accuracy="separate diagnostics; not certified by counts")
