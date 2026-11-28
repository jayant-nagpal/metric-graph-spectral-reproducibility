"""Separate observed projection errors, conditional tails and unknown errors.

No sum of measured indicators is labelled a total solution-error certificate.
"""
import math
from fractions import Fraction
import numpy as np
from numpy.polynomial.legendre import leggauss

from .core import ResolutionError, _check_data, project


def audit_projection(spectrum, data, projection=None, atol=1e-10, rtol=1e-9,
                     max_order=192):
    """Direct graph-L2 residual, using independent composite Gauss quadrature.

    This integrates |data - reconstructed data|² directly, avoiding subtraction
    of two almost equal Parseval sums. Convergence checks are estimates: arbitrary
    callables can hide oscillations or spikes from both quadrature rules.
    """
    _check_data(spectrum.graph,data)
    if atol<=0 or rtol<=0 or not math.isfinite(atol+rtol) or max_order<48:
        raise ValueError("Positive tolerances and max_order >= 48 are required")
    projection = project(spectrum,data) if projection is None else projection
    if projection.values.shape!=spectrum.frequencies.shape:
        raise ValueError("Projection dimension does not match the spectrum")
    previous=None
    order=24
    while order<=max_order:
        nodes,weights=leggauss(order)
        residual,norm=0.,0.
        for edge in spectrum.graph.edges:
            # Split according to retained wavelengths, independently of QUADPACK.
            cells=max(1,math.ceil(spectrum.cutoff*edge.length/(4*np.pi)))
            for i in range(cells):
                h=edge.length/cells
                x=h*(i+(nodes+1)/2)
                values=np.array([data[edge.id](float(y)) for y in x])
                approximation=spectrum.basis(edge.id,x)@projection.values
                residual+=float(np.sum(weights*abs(values-approximation)**2)*h/2)
                norm+=float(np.sum(weights*abs(values)**2)*h/2)
        if not math.isfinite(residual+norm):
            raise ResolutionError("Nonfinite data in independent projection audit")
        current=np.sqrt([residual,norm])
        if previous is not None and np.all(abs(current-previous)<=atol+rtol*current):
            return dict(status="independently refined quadrature estimates; not certified",
                        graph_L2_residual=float(current[0]), graph_L2_data_norm=float(current[1]),
                        relative_graph_L2_residual=float(current[0]/current[1]) if current[1] else None,
                        refinement_change=float(max(abs(current-previous))),
                        gauss_order=order,
                        coefficient_quadrature_error_estimate=float(np.linalg.norm(projection.quadrature_error_estimates)),
                        meaning="residual includes truncation, coefficient and spatial-mode errors")
        previous=current
        order*=2
    raise ResolutionError("Independent projection audit failed its refinement test")


def wave_tail_bound(cutoff, time_horizon, displacement_norm_upper, velocity_norm_upper,
                    displacement_order=1, velocity_order=0):
    """Conditional a priori bound for the exact omitted spectral tail.

    order 0: ||h||, order 1: ||A^(1/2)h|| (continuous edgewise H1),
    order 2: ||A h|| (operator domain including all vertex conditions).
    Norm upper bounds are caller-supplied mathematical assumptions, not inferred
    from samples. Count certificates do not certify individual computed modes.
    """
    numbers=(cutoff,time_horizon,displacement_norm_upper,velocity_norm_upper)
    if any(not math.isfinite(x) for x in numbers) or cutoff<=0 or any(x<0 for x in numbers[1:]):
        raise ValueError("Finite nonnegative horizon/norm bounds and positive cutoff required")
    if displacement_order not in (0,1,2) or velocity_order not in (0,1,2):
        raise ValueError("Regularity orders must be 0, 1 or 2")
    K,T,Bf,Bg=(Fraction(float(x)) for x in numbers)
    displacement=Bf/K**displacement_order
    velocity=min(T,1/K)*Bg/K**velocity_order
    return dict(status="conditional mathematical tail bound; not a total numerical certificate",
                bound=float(displacement+velocity),exact_bound=str(displacement+velocity),
                bound_representation="exact_bound is authoritative rational; bound is rounded display",
                displacement_part=float(displacement),velocity_part=float(velocity),
                displacement_order=displacement_order,velocity_order=velocity_order,
                assumptions=["all modes below cutoff retained in the exact spectral projection",
                             "caller norm upper bounds and operator/form domain assumptions hold",
                             "component zero modes retained exactly"],
                excludes=["computed eigenfunction errors","projection/quadrature errors","retained frequency errors"])


def wave_error_budget(solution, time_horizon, tail=None):
    """Expose available indicators and unknown terms; never silently sum unknowns."""
    if not math.isfinite(time_horizon) or time_horizon<0:
        raise ValueError("Nonnegative finite time horizon required")
    spectrum=solution.spectrum
    radii=np.concatenate([np.zeros(len(spectrum.graph.components))]+[
        np.full(b.size,max(abs(b.k-b.window[0]),abs(b.window[1]-b.k))) for b in spectrum.blocks])
    factor=np.sqrt(1+spectrum.global_gram_error)
    frequency_indicator=factor*(time_horizon*np.linalg.norm(radii*solution.displacement.values)+
                         .5*time_horizon**2*np.linalg.norm(radii*solution.velocity.values))
    quadrature_indicator=factor*(np.linalg.norm(solution.displacement.quadrature_error_estimates)+
                          time_horizon*np.linalg.norm(solution.velocity.quadrature_error_estimates))
    return dict(time_horizon=time_horizon,
                retained_frequency_indicator=float(frequency_indicator),
                frequency_indicator_status="conditional on correct window association and fixed basis; windows not certified",
                projection_quadrature_indicator=float(quadrature_indicator),
                quadrature_indicator_status="estimates, not validated bounds",
                omitted_tail=tail if tail is not None else "unknown",
                spatial_eigenspace_error="unknown",
                total_error_bound=None,
                target_met="not established from these indicators alone")


def poisson_tail_bound(cutoff, source_L2_upper):
    """Exact omitted-tail inequality, conditional on caller bounds and coverage."""
    if not math.isfinite(cutoff) or cutoff<=0 or not math.isfinite(source_L2_upper) or source_L2_upper<0:
        raise ValueError("Positive cutoff and finite nonnegative source norm upper bound required")
    exact=Fraction(float(source_L2_upper))/Fraction(float(cutoff))**2
    return dict(status="conditional mathematical tail bound; not a total numerical certificate",
                bound=float(exact),exact_bound=str(exact),
                bound_representation="exact_bound is authoritative rational; bound is rounded display",
                assumptions=["componentwise compatible source", "caller source L2 upper bound holds",
                             "all exact modes below cutoff retained"],
                excludes=["computed eigenfunction errors","projection/quadrature errors","retained frequency errors"])
