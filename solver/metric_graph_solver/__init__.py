"""Experimental Kirchhoff–Neumann metric-graph spectral solver."""
from .core import Edge, Graph, ResolutionError, Spectrum, discover, project, wave, poisson
from .coverage import certify_band_count, check_coverage
from .errors import audit_projection, wave_tail_bound, wave_error_budget, poisson_tail_bound
from .validated import EdgeData, verify_wave, solve_wave_verified
from .spatial_assurance import certify_spatial

__all__ = ["Edge", "Graph", "ResolutionError", "Spectrum", "discover", "project", "wave", "poisson",
           "certify_band_count", "check_coverage", "audit_projection", "wave_tail_bound", "wave_error_budget", "poisson_tail_bound",
           "EdgeData", "verify_wave", "solve_wave_verified", "certify_spatial"]
