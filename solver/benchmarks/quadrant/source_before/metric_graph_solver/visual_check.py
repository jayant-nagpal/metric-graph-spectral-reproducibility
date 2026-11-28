"""Fresh three-graph checks. Run from the project root with --help for usage.

Analytical benchmark functions are used only after the spatial search. This is
a focused verification experiment, not a speed comparison or convergence study.
"""
import argparse
from fractions import Fraction as Q
import hashlib
import json
import os
from pathlib import Path
import sys
import time

import numpy as np

from .benchmarks import case, quadrature_grid
from .core import wave
from .assurance_benchmarks import draft_reference
from .stopping_benchmarks import draft_data
from .validated import EdgeData, Integrals, verify_wave
from solver_revision_v2.bounded_transfer import solve_spatial


ROOT = Path(__file__).resolve().parents[1]
NAMES = ('star', 'pumpkin', 'tadpole')


def geometry(name, edge, x):
    """Display embedding only. x always remains metric arclength on its edge."""
    j = int(edge[1:])
    if name == 'star':
        angle = 2*np.pi*j/3
        return x*np.cos(angle), x*np.sin(angle)
    if name == 'pumpkin':
        # Curves are a schematic embedding, not a replacement for edge length 1.
        return x, (j-1)*0.45*np.sin(np.pi*x)
    if j == 0:
        return x-1, np.zeros_like(x)
    radius = 1/np.pi  # circumference 2
    return radius*(1-np.cos(np.pi*x)), radius*np.sin(np.pi*x)


def run_case(name, destination):
    start = time.perf_counter()
    graph, exact = case(name)
    cutoff = 3.25*np.pi
    print(f'{name}: current H spatial search and bounds', flush=True)
    result = solve_spatial(graph, cutoff)
    if result.status != 'resolved':
        raise RuntimeError(f'{name}: spatial result {result.status}: {result.reason}')
    spectrum = result.spectrum
    k_ref = np.array([k for k, _ in exact])
    if len(spectrum.frequencies) != len(k_ref):
        raise AssertionError('Analytical mode count differs from computed count')
    if spectrum.coverage_certificate['positive_count'] != 9:
        raise AssertionError('Independent count does not establish nine positive directions')
    f = draft_data(name, graph)
    g = {e.id: EdgeData() for e in graph.edges}
    numerical = wave(spectrum, f, g)
    print(f'{name}: verifying complete wave on [0,10]', flush=True)
    verified = verify_wave(numerical, f, g, 10., atol=1e-12, rtol=1e-8)
    cert = verified.certificate
    if cert['status'] != 'requested_accuracy_established':
        raise AssertionError(f"Wave target not established: {cert['status']}")

    # True-pi analytical eigenvalue comparison with rational enclosure endpoints.
    # case() enumerates only the declared nine-positive-mode reference band.
    pi = Integrals().pi()
    lambda_errors = []
    for k, reference in zip(spectrum.frequencies[1:], k_ref[1:]):
        factor = Q(round(2*reference/np.pi), 2)
        interval = pi*factor
        squared = interval*interval
        khat = Q(float(k))
        lambda_errors.append(max(abs(khat*khat-squared.lo), abs(khat*khat-squared.hi)))
    groups = result.spatial['groups']
    span_bounds = [float(Q(group['raw_subspace_distance_upper_exact'])) for group in groups]
    if any(Q(group['raw_subspace_distance_upper_exact']) > Q(1, 10**8) for group in groups):
        raise AssertionError('Spatial subspace bound exceeds 1e-8')

    # Weighted QR compares whole function spaces, invariant under basis rotation.
    distances = []
    offset = 1
    for block in spectrum.blocks:
        shapes = [shape for k, shape in exact if abs(k-block.k) < 1e-7]
        if len(shapes) != block.size:
            raise AssertionError('Analytical multiplicity differs')
        measurements = []
        for order in (96, 192):
            B, E = [], []
            for edge, x, weights in quadrature_grid(graph, order):
                B.append(np.sqrt(weights[:, None])*spectrum.basis(edge.id, x)[:, offset:offset+block.size])
                E.append(np.sqrt(weights[:, None])*np.column_stack([
                    np.broadcast_to(shape(edge.id, x), x.shape) for shape in shapes]))
            qb = np.linalg.qr(np.concatenate(B), mode='reduced')[0]
            qe = np.linalg.qr(np.concatenate(E), mode='reduced')[0]
            measurements.append(float(np.linalg.norm(qb-qe@(qe.T@qb), 2)))
        if max(measurements) > 1e-8 or abs(measurements[1]-measurements[0]) > 1e-8:
            raise AssertionError('Analytical eigenspace comparison failed')
        distances.append(measurements)
        offset += block.size

    # Check analytical eigenvalue containment in each saved group enclosure.
    for group in groups:
        lo, hi = map(Q, group['eigenvalue_enclosure_exact'])
        for index in group['mode_indices']:
            factor = Q(round(2*k_ref[index]/np.pi), 2)
            ref = pi*factor
            ref = ref*ref
            if not lo <= ref.lo <= ref.hi <= hi:
                raise AssertionError('Analytical eigenvalue outside asserted enclosure')

    times = np.unique(np.r_[np.linspace(0, 10, 81), 0.37, 1.])
    errors_by_order = []
    initial_norm = {'star': np.sqrt(2.5), 'pumpkin': np.sqrt(8.5), 'tadpole': np.sqrt(5.5)}[name]
    for order in (96, 192):
        errors = []
        for t in times:
            square = 0.
            for edge, x, weights in quadrature_grid(graph, order):
                delta = verified.evaluate(edge.id, x, t)-draft_reference(name, edge.id, x, t)
                square += float(np.dot(weights, abs(delta)**2))
            errors.append(np.sqrt(square))
        errors_by_order.append(np.array(errors))
    errors = errors_by_order[-1]
    if max(errors)/initial_norm > 1e-8:
        raise AssertionError('Measured analytical wave comparison exceeds gate')

    # Store rounded plot samples, coefficient vectors and all raw error values.
    arrays = dict(times=times, measured_absolute_L2=errors,
                  measured_absolute_L2_order96=errors_by_order[0],
                  measured_relative_to_initial_norm=errors/initial_norm,
                  frequencies=spectrum.frequencies,
                  analytical_frequencies=k_ref,
                  positive_coefficients=np.concatenate([b.coefficients for b in spectrum.blocks], axis=1),
                  edge_ids=np.array([e.id for e in graph.edges]),
                  edge_lengths=graph.lengths)
    for edge in graph.edges:
        x = np.linspace(0, edge.length, 161)
        calculated = np.array([verified.evaluate(edge.id, x, t) for t in times])
        reference = np.array([draft_reference(name, edge.id, x, t) for t in times])
        arrays[edge.id+'_x'] = x
        arrays[edge.id+'_wave'] = calculated
        arrays[edge.id+'_analytical'] = reference
        arrays[edge.id+'_pointwise_error'] = abs(calculated-reference)
        arrays[edge.id+'_eigenfunctions'] = spectrum.basis(edge.id, x)
    np.savez_compressed(destination/f'{name}_arrays.npz', **arrays)
    row = dict(graph=name, status='passed', backend='current H phase_adaptive',
               selected_verifier=result.selected_verifier,
               discovery_diagnostics=result.discovery_diagnostics,
               positive_directions=9, zero_modes=1, cutoff=cutoff,
               eigenvalue_error_upper_exact=[str(v) for v in lambda_errors],
               eigenvalue_error_upper_display=[float(v) for v in lambda_errors],
               spatial=result.spatial,
               spectrum={**spectrum.report(), 'blocks': [
                   dict(record, coefficients=block.coefficients.tolist())
                   for record, block in zip(spectrum.report()['blocks'], spectrum.blocks)]},
               displacement_coefficients=[float(v.real) for v in numerical.displacement.values],
               velocity_coefficients=[float(v.real) for v in numerical.velocity.values],
               corrected_mode_expressions=[[
                   dict(polynomial=[v.report() for v in expression.polynomial],
                        terms=[dict(kind=kind, frequency_exact=str(k), coefficient=v.report())
                               for (kind, k), v in expression.terms.items()])
                   for expression in edge_modes] for edge_modes in verified.corrected_modes],
               measured_group_distances_96_192=distances,
               wave_certificate=cert,
               maximum_measured_absolute_wave_L2=float(max(errors)),
               maximum_measured_wave_L2_relative_to_initial_norm=float(max(errors)/initial_norm),
               maximum_quadrature_change=float(max(abs(errors-errors_by_order[0]))),
               elapsed_seconds=time.perf_counter()-start)
    (destination/f'{name}_results.json').write_text(json.dumps(row, indent=2)+'\n')
    print(f"{name}: PASS; spatial <= {max(span_bounds):.3e}; wave bound {cert['uniform_graph_L2_bound_display']:.3e}", flush=True)
    return row


def draw(destination, rows):
    # Keep plotting optional imports out of the mathematical worker.
    os.environ.setdefault('MPLCONFIGDIR', str(destination/'matplotlib_cache'))
    os.environ.setdefault('XDG_CACHE_HOME', str(destination/'cache'))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False,
                         'axes.spines.right': False, 'savefig.dpi': 170})
    blue, orange = '#3579a8', '#c87634'
    spatial, axes = plt.subplots(2, 3, figsize=(13, 7), constrained_layout=True)
    waves, wax = plt.subplots(2, 3, figsize=(13, 7), constrained_layout=True)
    fields = plt.figure(figsize=(14, 4.5), layout='constrained')
    tiny = 1e-18
    for column, row in enumerate(rows):
        name = row['graph']
        graph, _ = case(name)
        with np.load(destination/f'{name}_arrays.npz', allow_pickle=False) as data:
            eig = row['eigenvalue_error_upper_display']
            axes[0, column].semilogy(np.arange(1, 10), eig, 'o-', color=blue)
            axes[0, column].set(title=name.title(), xlabel='Positive mode (multiplicity counted)', ylabel='Absolute eigenvalue error upper')
            span = [g['raw_subspace_distance_upper_display'] for g in row['spatial']['groups']]
            measured = [d[-1] for d in row['measured_group_distances_96_192']]
            index = np.arange(1, len(span)+1)
            axes[1, column].semilogy(index, span, 'o-', color=blue, label='Calculated subspace bound')
            axes[1, column].semilogy(index, np.maximum(measured, tiny), 'x--', color=orange, label='Measured span discrepancy')
            axes[1, column].axhline(1e-8, color='0.4', ls=':', label='Requested spatial target')
            axes[1, column].set(xlabel='Spectral group', ylabel='Graph-L2 subspace distance', ylim=(1e-18, 3e-8))
            axes[1, column].xaxis.set_major_locator(MaxNLocator(integer=True))
            times = data['times']
            ax = wax[0, column]
            ax.semilogy(times, np.maximum(data['measured_absolute_L2'], tiny), color=blue, label='Measured analytical error')
            cert = row['wave_certificate']
            ax.axhline(cert['uniform_graph_L2_bound_display'], color=orange, ls='--', label='Uniform calculated bound')
            ax.axhline(cert['conservative_target_display'], color='0.4', ls=':', label='Requested wave target')
            ax.set(title=name.title(), xlabel='Time', ylabel='Absolute graph-L2 wave error')
            heat = np.concatenate([data[e.id+'_pointwise_error'] for e in graph.edges], axis=1)
            offset = 0.
            for edge in graph.edges:
                image = wax[1, column].pcolormesh(data[edge.id+'_x']+offset, times,
                    data[edge.id+'_pointwise_error'], shading='nearest', cmap='magma',
                    vmin=0, vmax=max(float(heat.max()), np.finfo(float).tiny))
                offset += edge.length
            waves.colorbar(image, ax=wax[1, column], label='Measured |numerical - analytical|')
            for boundary in np.cumsum(graph.lengths)[:-1]:
                wax[1, column].axvline(boundary, color='white', lw=0.7, alpha=.6)
            wax[1, column].set(xlabel='Edges laid side by side (arclength)', ylabel='Time')
            wax[1, column].set_xlim(0, sum(graph.lengths))
            wax[1, column].set_ylim(0, 10)
            ax3 = fields.add_subplot(1, 3, column+1, projection='3d')
            snapshot = int(np.argmin(abs(times-.37)))
            for j, edge in enumerate(graph.edges):
                x = data[edge.id+'_x']; X, Y = geometry(name, edge.id, x)
                ax3.plot(X, Y, np.zeros_like(x), color='0.8', lw=1)
                ax3.plot(X, Y, data[edge.id+'_wave'][snapshot], color=blue,
                         label='Numerical' if j==0 else None)
                ax3.plot(X, Y, data[edge.id+'_analytical'][snapshot], color=orange, ls='--',
                         label='Analytical' if j==0 else None)
            ax3.set(title=f'{name.title()}, t = 0.37', xlabel='Display x', ylabel='Display y', zlabel='u')
            for axis in (ax3.xaxis, ax3.yaxis, ax3.zaxis):
                axis.set_major_locator(MaxNLocator(4))
            ax3.view_init(elev=24, azim=-65)
            if column==0: ax3.legend(fontsize=8)
    axes[1, 0].legend(fontsize=8)
    wax[0, 0].legend(fontsize=8)
    spatial.suptitle('Fresh spatial checks: nine positive modes plus the constant mode')
    waves.suptitle('Fresh corrected-wave checks on [0,10]: measurements and uniform bounds')
    for fig, stem in [(spatial, 'spatial_errors'), (waves, 'wave_errors'), (fields, 'wave_on_graphs')]:
        fig.savefig(destination/f'{stem}.png', bbox_inches='tight', pad_inches=.2)
        fig.savefig(destination/f'{stem}.pdf', bbox_inches='tight', pad_inches=.2)
        plt.close(fig)


def report(destination, rows):
    from .visual_textbook import textbook_report
    textbook_report(destination, rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, help='New output directory; existing directories are never overwritten')
    args = parser.parse_args()
    destination = (args.out or ROOT/'outputs'/('three_graph_check_'+time.strftime('%Y%m%d_%H%M%S'))).resolve()
    destination.mkdir(parents=True, exist_ok=False)
    rows = []
    try:
        for name in NAMES:
            rows.append(run_case(name, destination))
        draw(destination, rows)
        report(destination, rows)
    except Exception as exc:
        (destination/'failure.json').write_text(json.dumps(dict(status='failed', reason=repr(exc), completed=[r['graph'] for r in rows]), indent=2)+'\n')
        print(f'FAILED: {exc}\nPartial evidence: {destination}', file=sys.stderr)
        return 1
    sources = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
               for folder in ('metric_graph_solver', 'solver_revision_v2') for p in sorted((ROOT/folder).glob('*.py'))}
    summary = dict(status='all_three_passed', graphs=rows, source_sha256=sources,
                   environment=dict(python=sys.version, numpy=np.__version__, scipy=__import__('scipy').__version__,
                                    mpmath=__import__('mpmath').__version__, matplotlib=__import__('matplotlib').__version__))
    (destination/'results.json').write_text(json.dumps(summary, indent=2)+'\n')
    print(f'All three graphs passed. Open: {destination / "report.html"}', flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
