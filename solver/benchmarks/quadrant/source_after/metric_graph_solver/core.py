"""Exact edge shapes, floating-point spectral discovery, finite-band PDE solutions.

Inner products conjugate the first argument. Counts and quadrature error estimates
are diagnostics, not interval certificates. No assertion about an omitted tail is
made by this module. See README.md for scope and the mathematical references.
"""
from dataclasses import dataclass
import math
from typing import Callable, Hashable, Mapping

import numpy as np
from scipy.integrate import quad
from scipy.linalg import block_diag, solve_triangular


class ResolutionError(RuntimeError):
    """The requested spectral calculation cannot safely return a complete result."""


@dataclass(frozen=True)
class Edge:
    id: str
    start: Hashable
    end: Hashable
    length: float


class Graph:
    """An undirected metric multigraph with arbitrary edge coordinates.

Vertices are the endpoint labels. Isolated vertices have no L2 edge space and are
outside this input format. Each self-loop has two distinct endpoint records.
"""

    def __init__(self, edges):
        # Canonical binary64 lengths define the graph used by both numerical
        # assembly and the exact-input rational coverage check.
        self.edges = tuple(Edge(e.id,e.start,e.end,float(e.length)) for e in edges)
        if not self.edges:
            raise ValueError("At least one positive-length edge is required")
        ids = [e.id for e in self.edges]
        if any(not isinstance(i, str) or not i for i in ids) or len(set(ids)) != len(ids):
            raise ValueError("Edge IDs must be distinct nonempty strings")
        if any(not np.isfinite(e.length) or e.length <= 0 for e in self.edges):
            raise ValueError("All edge lengths must be positive and finite")
        self.endpoints = {}
        for j, e in enumerate(self.edges):
            self.endpoints.setdefault(e.start, []).append((j, False))
            self.endpoints.setdefault(e.end, []).append((j, True))
        parent = {v: v for v in self.endpoints}

        def root(v):
            while parent[v] != v:
                parent[v] = parent[parent[v]]
                v = parent[v]
            return v

        for e in self.edges:
            parent[root(e.end)] = root(e.start)
        groups = {}
        for j, e in enumerate(self.edges):
            groups.setdefault(root(e.start), []).append(j)
        self.components = tuple(tuple(g) for g in groups.values())
        self.lengths = np.array([e.length for e in self.edges], dtype=float)
        self.scale = float(max(self.lengths))
        self.scaled_lengths = self.lengths / self.scale
        n = 2 * len(self.edges)
        C, P = np.zeros((n, n)), np.zeros((n, n))
        for pairs in self.endpoints.values():
            indices = [2*j + int(end) for j, end in pairs]
            C[np.ix_(indices, indices)] = 2 / len(indices) - np.eye(len(indices))
        for j in range(len(self.edges)):
            P[2*j, 2*j+1] = P[2*j+1, 2*j] = 1
        self.scattering = C @ P
        self.directed_lengths = np.repeat(self.scaled_lengths, 2)
        self.zero_scattering_dimension = len(self.edges)-len(self.endpoints)+2*len(self.components)

    def matrix(self, w, derivative=False):
        """M(w), or dM/dw, with w=k*scale and flux divided by k."""
        n = 2*len(self.edges)
        values, fluxes = {}, {}
        for j, length in enumerate(self.scaled_lengths):
            s, c = math.sin(w*length), math.cos(w*length)
            for end in (False, True):
                v, f = np.zeros(n), np.zeros(n)
                if derivative:
                    if end:
                        v[2*j:2*j+2] = (length*c, -length*s)
                        f[2*j:2*j+2] = (length*s, length*c)
                elif end:
                    v[2*j:2*j+2], f[2*j:2*j+2] = (s, c), (-c, s)
                else:
                    v[2*j+1], f[2*j] = 1, 1
                values[j, end], fluxes[j, end] = v, f
        rows = []
        for pairs in self.endpoints.values():
            rows.extend(values[p]-values[pairs[0]] for p in pairs[1:])
            rows.append(sum((fluxes[p] for p in pairs), np.zeros(n)))
        return np.asarray(rows)

    def gram(self, w):
        """Physical graph-L2 Gram matrix of sine/cosine edge coefficients."""
        blocks = []
        for length, ell in zip(self.lengths, self.scaled_lengths):
            z = w*ell
            # Avoid cancellation in 1-sin(2z)/(2z) near zero.
            if abs(z) < 1e-3:
                ss = length*(z*z/3-z**4/15+2*z**6/315)
            else:
                ss = length*(1-np.sinc(2*z/np.pi))/2
            sc = length*z*np.sinc(z/np.pi)**2/2
            blocks.append(np.array([[ss, sc], [sc, length-ss]]))
        return block_diag(*blocks)


@dataclass
class Block:
    k: float
    window: tuple
    coefficients: np.ndarray
    diagnostics: dict

    @property
    def size(self):
        return self.coefficients.shape[1]


@dataclass
class Spectrum:
    graph: Graph
    cutoff: float
    frequency_tolerance: float
    blocks: list
    count_evaluations: int
    count_estimate: int
    global_gram_error: float = math.nan
    coverage_certificate: dict | None = None
    status: str = "floating-point finite-band result; coverage not certified"

    @property
    def frequencies(self):
        return np.concatenate([np.zeros(len(self.graph.components))] +
                              [np.full(b.size, b.k) for b in self.blocks])

    def edge_coefficients(self,edge_id):
        """All mode coefficients on an edge, including constant zero modes."""
        j=next((j for j,e in enumerate(self.graph.edges) if e.id==edge_id),None)
        if j is None:
            raise KeyError(edge_id)
        A,B=np.zeros(len(self.frequencies)),np.zeros(len(self.frequencies))
        for c,group in enumerate(self.graph.components):
            if j in group:
                B[c]=1/np.sqrt(sum(self.graph.lengths[list(group)]))
        offset=len(self.graph.components)
        for block in self.blocks:
            A[offset:offset+block.size],B[offset:offset+block.size]=block.coefficients[2*j:2*j+2]
            offset+=block.size
        return A,B

    def basis(self, edge_id, x, derivative=0):
        """Rows are positions, columns are zero modes followed by positive blocks."""
        if derivative not in (0, 1):
            raise ValueError("Only values and first spatial derivatives are supported")
        j = next((j for j,e in enumerate(self.graph.edges) if e.id == edge_id), None)
        if j is None:
            raise KeyError(edge_id)
        x = np.asarray(x, dtype=float)
        if np.any(~np.isfinite(x)) or np.any(x < 0) or np.any(x > self.graph.lengths[j]):
            raise ValueError("Positions must lie on the selected edge")
        A,B=self.edge_coefficients(edge_id)
        k=self.frequencies
        phase=x[...,None]*k
        if derivative:
            return k*(np.cos(phase)*A-np.sin(phase)*B)
        return np.sin(phase)*A+np.cos(phase)*B

    def report(self):
        return dict(status=self.status, cutoff=self.cutoff,
                    frequency_window_target=self.frequency_tolerance,
                    zero_modes=len(self.graph.components),
                    positive_count_estimate=self.count_estimate,
                    count_evaluations=self.count_evaluations,
                    discovery_evaluation_kind=getattr(self,'discovery_evaluation_kind','unitary_phase_counts'),
                    global_analytic_gram_error=self.global_gram_error,
                    independent_band_count=self.coverage_certificate,
                    omitted_tail="not estimated",
                    blocks=[dict(k=b.k, window=list(b.window), size=b.size,
                                 **b.diagnostics) for b in self.blocks])


def discover(graph, cutoff, frequency_tolerance=2e-10, max_evaluations=20000,
             recovery_tolerance=1e-8, precision_digits=None, verify_coverage=True,
             coverage_options=None):
    """Blind count-guided discovery and recovery on 0<k<cutoff.

    A resonant cutoff is refused. Multi-count windows are approximate spectral
    clusters, not declarations of exact degeneracy. Every recovered direction
    must pass a count/rank consistency check. Failure raises ResolutionError.
    """
    if not np.isfinite(cutoff) or cutoff <= 0 or not np.isfinite(frequency_tolerance) or frequency_tolerance <= 0:
        raise ValueError("Cutoff and frequency tolerance must be positive and finite")
    if not np.isfinite(recovery_tolerance) or recovery_tolerance<=0:
        raise ValueError("Recovery tolerance must be positive and finite")
    if precision_digits is not None and (not isinstance(precision_digits,int) or precision_digits<30):
        raise ValueError("Requested recovery precision must be at least 30 decimal digits")
    K, tolerance = cutoff*graph.scale, frequency_tolerance*graph.scale
    if not np.isfinite(K) or tolerance <= 0:
        raise ValueError("Scaled frequency range is not representable")
    S, lengths = graph.scattering, graph.directed_lengths
    n, calls = len(lengths), 0
    eps = np.finfo(float).eps
    theta0 = np.pi*(n-graph.zero_scattering_dimension)

    def count(w):
        nonlocal calls
        if w == 0:
            return 0
        calls += 1
        if calls > max_evaluations:
            raise ResolutionError("Discovery evaluation budget exhausted")
        eigenvalues = np.linalg.eigvals(S*np.exp(1j*w*lengths)[None,:])
        # Engineering roundoff guard, not a validated eigenvalue error bound.
        guard = 128*eps*n*max(1., abs(w)*max(lengths))
        if min(abs(1-eigenvalues)) <= guard:
            raise ResolutionError("Phase cut is too close to a resonance or roundoff limit")
        theta = np.mod(np.angle(eigenvalues), 2*np.pi).sum()
        raw = (w*sum(lengths)-theta+theta0)/(2*np.pi)
        integer = round(raw)
        if abs(raw-integer) > 128*eps*n*max(1., abs(raw)) or integer < 0:
            raise ResolutionError("Floating-point phase count is inconsistent")
        return integer

    total = count(K)
    pending, windows = [(0., K, 0, total)], []
    while pending:
        a, b, na, nb = pending.pop()
        q = nb-na
        if q == 0:
            continue
        if q < 0:
            raise ResolutionError("Nonmonotone count")
        if b-a <= tolerance:
            windows.append((a, b, q))
            continue
        for fraction in (.5, .4375, .5625, .375, .625):
            middle = a+fraction*(b-a)
            if middle in (a,b):
                raise ResolutionError("Frequency subdivision reached floating-point spacing")
            try:
                nm = count(middle)
            except ResolutionError:
                if calls > max_evaluations:
                    raise
                continue
            break
        else:
            raise ResolutionError(f"Cannot resolve frequency window [{a/graph.scale}, {b/graph.scale}]")
        if not na <= nm <= nb:
            raise ResolutionError("Nonmonotone subdivision count")
        pending.extend([(a, middle, na, nm), (middle, b, nm, nb)])

    return _recover_windows(graph,cutoff,frequency_tolerance,windows,total,calls,
                            recovery_tolerance,precision_digits,verify_coverage,coverage_options)


def _recover_windows(graph,cutoff,frequency_tolerance,windows,total,calls,
                     recovery_tolerance=1e-8,precision_digits=None,verify_coverage=True,coverage_options=None):
    """Shared recovery/checks after either discovery route; windows are scaled.

    Discovery provenance determines what a window means. This routine does not
    turn a numerical recovery neighbourhood into a certified root interval.
    """
    n=2*len(graph.edges);eps=np.finfo(float).eps
    blocks = []
    windows.sort()
    for index,(a,b,q) in enumerate(windows):
        if q > n:
            raise ResolutionError("Cluster too large for a single edge-coefficient block")
        w = (a+b)/2
        # Safeguarded local residual refinement. Discovery windows stay intact.
        for _ in range(8):
            M = graph.matrix(w)
            U, singular, Vh = np.linalg.svd(M)
            d = np.diag(U[:,-q:].T @ graph.matrix(w, derivative=True) @ Vh[-q:].T)
            denom = float(d@d)
            if denom <= eps**2:
                break
            candidate = w-float(singular[-q:]@d)/denom
            if not a < candidate < b:
                break
            new = np.linalg.svd(graph.matrix(candidate), compute_uv=False)[-q:]
            if np.linalg.norm(new) >= np.linalg.norm(singular[-q:]):
                break
            w = candidate
        M = graph.matrix(w)
        _, singular, Vh = np.linalg.svd(M)
        neighbors=[]
        if index:
            neighbors.append(a-windows[index-1][1])
        if index+1<len(windows):
            neighbors.append(windows[index+1][0]-b)
        precision_info=dict(recovery_decimal_digits=16)
        if precision_digits is not None or min(graph.scaled_lengths)<1e-6 or (neighbors and min(neighbors)<1e-5):
            from .precision import recover
            k,Z,precision_info=recover(graph,(a/graph.scale,b/graph.scale),q,precision_digits or 60)
            w=k*graph.scale
            M=graph.matrix(w)
            singular=np.linalg.svd(M,compute_uv=False)
        else:
            Z = Vh[-q:].T
        derivative_bound = np.linalg.norm(graph.matrix(w, derivative=True), 'fro')
        arithmetic_guard=128*eps*n*max(1.,np.linalg.norm(M,2))
        rank_guard = 4*derivative_bound*(b-a)+arithmetic_guard
        # A broad discovery window does not measure the residual at the refined
        # candidate. Using its width to reject the next singular direction falsely
        # rejects legitimately separated close roots. Check actual residual there.
        separation_guard=10*(max(singular[-q:])+arithmetic_guard)
        if max(singular[-q:]) > rank_guard or (q<n and singular[-q-1] <= separation_guard):
            raise ResolutionError("Count and numerically separated near-nullspace disagree")
        Q = Z.T @ graph.gram(w) @ Z
        if np.linalg.cond(Q) > 1/(128*eps):
            raise ResolutionError("Graph normalization is too ill-conditioned in this basis")
        try:
            lower = np.linalg.cholesky(Q)
        except np.linalg.LinAlgError as exc:
            raise ResolutionError("Graph Gram matrix is not numerically positive definite") from exc
        Z = solve_triangular(lower, Z.T, lower=True).T
        residual = M@Z
        # These are physical trace differences and sums of outgoing derivatives.
        continuity, flux, row = 0., 0., 0
        for pairs in graph.endpoints.values():
            nv = len(pairs)-1
            if nv:
                continuity = max(continuity,float(np.max(abs(residual[row:row+nv]))))
            row += nv
            flux = max(flux,float(np.max(abs(residual[row])))*w/graph.scale)
            row += 1
        scaled_trace = continuity*np.sqrt(graph.scale)
        scaled_flux = flux*graph.scale**1.5
        gram_error = float(np.linalg.norm(Z.T@graph.gram(w)@Z-np.eye(q),2))
        if max(scaled_trace,scaled_flux,gram_error)>recovery_tolerance:
            raise ResolutionError("Recovered modes fail the declared dimensionless physical/normalization tolerance")
        blocks.append(Block(w/graph.scale, (a/graph.scale,b/graph.scale), Z,
            dict(separation="single-count window" if q==1 else "numerical cluster; exact degeneracy unproved",
                 matrix_residual=float(np.linalg.norm(residual,2)),
                 continuity_residual=continuity, outgoing_flux_residual=flux,
                 dimensionless_trace_residual=scaled_trace,
                 dimensionless_flux_residual=scaled_flux,
                 recovery_tolerance=recovery_tolerance,
                 **precision_info,
                 block_gram_error=gram_error,
                 smallest_retained_singular_value=float(singular[-1]),
                 largest_retained_singular_value=float(singular[-q]))))
    if sum(b.size for b in blocks) != total:
        raise ResolutionError("Recovered mode count does not match discovery")
    spectrum = Spectrum(graph, cutoff, frequency_tolerance, blocks, calls, total)
    # Cross-frequency orthogonality is checked, never enforced by mixing modes
    # that have distinct time factors. Stable analytic product integrals include
    # constants and the small difference-frequency limit.
    k = spectrum.frequencies
    gram = np.zeros((len(k),len(k)))
    for j,edge in enumerate(graph.edges):
        A, B = np.zeros(len(k)), np.zeros(len(k))
        for c,group in enumerate(graph.components):
            if j in group:
                B[c] = 1/np.sqrt(sum(graph.lengths[list(group)]))
        offset = len(graph.components)
        for block in blocks:
            A[offset:offset+block.size],B[offset:offset+block.size] = block.coefficients[2*j:2*j+2]
            offset += block.size
        difference = (k[:,None]-k[None,:])*edge.length
        addition = (k[:,None]+k[None,:])*edge.length
        ss = edge.length*(np.sinc(difference/np.pi)-np.sinc(addition/np.pi))/2
        cc = edge.length*(np.sinc(difference/np.pi)+np.sinc(addition/np.pi))/2
        def one_minus_cos_over_z(z):
            return z*np.sinc(z/(2*np.pi))**2/2
        sc = edge.length*(one_minus_cos_over_z(addition)+one_minus_cos_over_z(difference))/2
        gram += A[:,None]*A[None,:]*ss+B[:,None]*B[None,:]*cc+ A[:,None]*B[None,:]*sc+B[:,None]*A[None,:]*sc.T
    spectrum.global_gram_error = float(np.linalg.norm(gram-np.eye(len(k)),2))
    if spectrum.global_gram_error > recovery_tolerance:
        raise ResolutionError("Cross-frequency graph orthogonality fails recovery tolerance")
    if verify_coverage:
        from .coverage import certify_band_count
        certificate=certify_band_count(graph,cutoff,**(coverage_options or {}))
        if certificate.positive_count!=total:
            raise ResolutionError("Independent exact band count disagrees with supplied discovery")
        spectrum.coverage_certificate=certificate.report()
        spectrum.status="independent band count established; individual windows/eigenpairs remain diagnostic"
    return spectrum


Data = Mapping[str, Callable[[float], complex]]


def _check_data(graph, data):
    if set(data) != {e.id for e in graph.edges} or any(not callable(f) for f in data.values()):
        raise ValueError("Supply one callable per edge ID, including every edge")


def _integrate(function, length, atol, rtol):
    """Real and imaginary QUADPACK integrations, with explicit failure handling."""
    value, estimate = 0j, 0.
    for part in (np.real, np.imag):
        result = quad(lambda x: float(part(function(x))), 0., length,
                      epsabs=atol, epsrel=rtol, limit=300, full_output=1)
        if len(result) != 3 or not np.isfinite(result[0]) or not np.isfinite(result[1]):
            raise ResolutionError("Data quadrature failed or did not converge")
        value += result[0] if part is np.real else 1j*result[0]
        estimate += result[1]
    return value, estimate


@dataclass
class Projection:
    values: np.ndarray
    quadrature_error_estimates: np.ndarray


def project(spectrum, data: Data, atol=1e-11, rtol=1e-11):
    """Compute <phi_j,data> using adaptive quadrature. Errors are estimates."""
    _check_data(spectrum.graph, data)
    if not np.isfinite(atol) or not np.isfinite(rtol) or atol<=0 or rtol<=0:
        raise ValueError("Positive finite quadrature tolerances required")
    size = len(spectrum.frequencies)
    coefficients, errors = np.zeros(size, complex), np.zeros(size)
    frequencies=spectrum.frequencies
    for edge in spectrum.graph.edges:
        A,B=spectrum.edge_coefficients(edge.id)
        for j,(a,b,k) in enumerate(zip(A,B,frequencies)):
            # Each scalar projection needs one mode, not the entire basis.
            value, error = _integrate(lambda x,a=a,b=b,k=k: np.conjugate(a*np.sin(k*x)+b*np.cos(k*x))*data[edge.id](x),
                                      edge.length, atol/len(spectrum.graph.edges), rtol)
            coefficients[j] += value
            errors[j] += error
    return Projection(coefficients, errors)


@dataclass
class WaveSolution:
    spectrum: Spectrum
    displacement: Projection
    velocity: Projection
    status: str = "finite-band wave approximation; omitted tail not estimated"

    def amplitudes(self, time):
        if not np.isfinite(time):
            raise ValueError("Time must be finite")
        k = self.spectrum.frequencies
        # sin(kt)/k = t*sinc(kt/pi), including the zero mode.
        return self.displacement.values*np.cos(k*time)+self.velocity.values*time*np.sinc(k*time/np.pi)

    def evaluate(self, edge_id, x, time):
        return self.spectrum.basis(edge_id,x) @ self.amplitudes(time)

    def evaluate_velocity(self, edge_id, x, time):
        if not np.isfinite(time):
            raise ValueError("Time must be finite")
        k=self.spectrum.frequencies
        amplitudes=-k*self.displacement.values*np.sin(k*time)+self.velocity.values*np.cos(k*time)
        return self.spectrum.basis(edge_id,x)@amplitudes


def wave(spectrum, displacement: Data, velocity: Data, **quadrature):
    """Solve every retained modal wave ODE, including componentwise zero modes."""
    return WaveSolution(spectrum, project(spectrum,displacement,**quadrature),
                        project(spectrum,velocity,**quadrature))


@dataclass
class PoissonSolution:
    spectrum: Spectrum
    source: Projection
    coefficients: np.ndarray
    compatibility_diagnostics: list
    status: str = "mean-zero finite-band Poisson approximation; omitted tail not estimated"

    def evaluate(self, edge_id, x):
        return self.spectrum.basis(edge_id,x) @ self.coefficients


def poisson(spectrum, source: Data, compatibility_atol=1e-10, **quadrature):
    """Solve A u=source with componentwise zero mean, refusing incompatibility.

    Compatibility is accepted only to the declared absolute modal tolerance,
    with estimated integration errors included. No source mean is subtracted.
    """
    if not np.isfinite(compatibility_atol) or compatibility_atol<=0:
        raise ValueError("Positive finite compatibility tolerance required")
    p = project(spectrum,source,**quadrature)
    c = len(spectrum.graph.components)
    diagnostics = []
    for j in range(c):
        magnitude, error = abs(p.values[j]), p.quadrature_error_estimates[j]
        if magnitude+error > compatibility_atol:
            raise ResolutionError("Poisson source fails componentwise compatibility at the requested tolerance")
        diagnostics.append(dict(zero_mode_projection=float(magnitude), estimated_quadrature_error=float(error)))
    coefficients = np.zeros_like(p.values)
    coefficients[c:] = p.values[c:]/spectrum.frequencies[c:]**2
    return PoissonSolution(spectrum,p,coefficients,diagnostics)
