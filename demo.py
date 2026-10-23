"""Run the two-interface demonstration and export a self-contained interactive plot.

Usage: python demo.py --case curved --grid 21
       python demo.py --case planes --grid 21
       python demo.py --spot-noise-mm 0.002 --direction-noise-rad 0.00002
"""

# %% Block 1 - Imports and the known demonstration geometries
import argparse

import json
from pathlib import Path

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from reconstruction import (make_surface, reconstruct, simulate, surface_errors,
                            surface_height, save_ray_data, inspect_reconstruction)


def demo_surfaces(case='curved'):
    """Two simple, distinct interfaces around z=10 and z=16 mm."""
    if case == 'curved':
        return (make_surface(10, .015, -.010, .002, 0, .0015),
                make_surface(16, -.010, .018, .001, 0, .002))
    if case == 'planes':
        return make_surface(10, .025, -.015), make_surface(16, -.012, .020)
    if case == 'parallel':
        # Horizontal parallel interfaces: no deflection for the +Z source.
        return make_surface(10), make_surface(16)
    if case == 'spheres':
        # Concentric caps: radii differ by 6 mm, so NORMAL thickness is constant.
        return (dict(kind='sphere', z0=10., radius=60.),
                dict(kind='sphere', z0=16., radius=54.))
    if case == 'paraboloids':
        base = make_surface(10, qxx=.008, qyy=.008)
        return base, dict(kind='normal_offset', base=base, distance=6.)
    if case == 'tilted_slab':
        return make_surface(10, sx=.12, sy=.06), make_surface(16, sx=.12, sy=.06)
    if case == 'freeform':
        return (dict(kind='freeform', z0=10., phase=0., lateral_scale=1.5),
                dict(kind='freeform', z0=16., phase=1.4, lateral_scale=1.5))
    if case == 'eccentric':
        # Stronger, unequal principal curvatures; mixed term rotates the axes.
        # Both interfaces remain in the same reconstruction height brackets.
        return (make_surface(10, .015, -.010, .012, .004, .001),
                make_surface(16, -.010, .018, .003, -.003, .010))
    raise ValueError('Unknown demo case; see demo_surfaces for available geometries.')


# %% Block 2 - Independent figures and export helpers
from plots import (make_figure, make_height_map, make_error_figures,
                   export_figures, write_html, NAMES)


# %% Block 4 - Reproducible run and saved measurements/results
def demo_bounds(case):
    """Conservative separated Z brackets covering each 3 cm aperture (mm)."""
    if case == 'tilted_slab':
        return (5, 13), (13.1, 25)
    return (5, 14.5), (15, 25)


def compute_demo(case='curved', grid=21, spot_noise_mm=0.0, direction_noise_rad=0.0):
    """Compute a complete experiment and return named results; write no files.

    Access run['reconstruction'], run['metrics'], run['inspection'], run['figure'].
    Randomness uses the same local seed on each call, so runs are reproducible.
    """
    front, back = demo_surfaces(case)
    data, anchors, truth = simulate(front, back, grid_size=grid, half_width=15.,
                                    spot_noise_mm=spot_noise_mm, direction_noise_rad=direction_noise_rad)
    f_bounds, g_bounds = demo_bounds(case)
    result = reconstruct(data, anchors, f_bounds=f_bounds, g_bounds=g_bounds)
    metrics = {**result['diagnostics'], **surface_errors(result, front, back),
               'ray_count': grid*grid, 'grid_size': grid, 'case': case,
               'spot_noise_mm': spot_noise_mm, 'direction_noise_rad': direction_noise_rad,
               'seed': 7, 'anchors': anchors,
               'f_bounds_mm': f_bounds, 'g_bounds_mm': g_bounds, 'half_width_mm': 15.,
               'front_truth': front, 'back_truth': back}
    fig = make_figure(data, result, front, back, f'{NAMES[case]} | aire → vidrio → aire')
    figures = dict(geometry=fig, **make_error_figures(result, front, back))
    return dict(figures=figures, measurements=data, anchors=anchors, truth=truth, reconstruction=result,
                metrics=metrics, inspection=inspect_reconstruction(data, result, front, back),
                figure=fig)


def run_demo(case='curved', grid=21, output='output', spot_noise_mm=0.0, direction_noise_rad=0.0):
    """I/O wrapper: compute a demo, save its artifacts, and return the named results."""
    run = compute_demo(case, grid, spot_noise_mm, direction_noise_rad)
    data = run['measurements']
    result = run['reconstruction']
    metrics = run['metrics']
    fig = run['figure']
    folder = Path(output)
    folder.mkdir(parents=True, exist_ok=True)
    suffix = '_noisy' if spot_noise_mm or direction_noise_rad else ''
    stem = f'{case}{suffix}'
    save_ray_data(data, folder/f'{stem}_measurements.npz')
    np.savez_compressed(folder/f'{stem}_reconstruction.npz', f=result['f'], g=result['g'],
                        p1=result['p1'], p2=result['p2'])
    (folder/f'{stem}_metrics.json').write_text(json.dumps(metrics, indent=2), encoding='utf-8')
    write_html(fig, folder/f'{stem}_reconstruction.html', metrics, case)
    export_figures(run['figures'], folder, stem)
    return run


def compare_parallel_noise(grid=21, spot_sigma_mm=.002, direction_sigma_rad=2e-5):
    """Compare clean/noisy measurements of Z=10 and Z=16 mm parallel planes.

    Independent Gaussian errors are added to each outgoing XY spot component
    and each direction-vector component before normalization. Seed 7 is reused
    across levels for a controlled comparison. Incoming rays and both height
    anchors remain exact. This is a synthetic sensitivity experiment, not an
    uncertainty interval or a calibrated model of a particular instrument.
    """
    settings = {
        'Clean': (0, 0),
        'Position only': (spot_sigma_mm, 0),
        'Direction only': (0, direction_sigma_rad),
        'Combined': (spot_sigma_mm, direction_sigma_rad),
        'Combined x5': (5*spot_sigma_mm, 5*direction_sigma_rad),
    }
    experiments = {}
    rows = []
    for label, (position_noise, direction_noise) in settings.items():
        experiment = compute_demo('parallel', grid, position_noise, direction_noise)
        recovered = experiment['reconstruction']
        separation_error = recovered['g'] - recovered['f'] - 6.0
        metrics = experiment['metrics']
        rows.append(dict(case=label, spot_sigma_um=position_noise*1000,
                         direction_component_sigma_urad=direction_noise*1e6,
                         front_rmse_um=metrics['front_height_rmse_mm']*1000,
                         back_rmse_um=metrics['back_height_rmse_mm']*1000,
                         separation_rmse_um=float(1000*np.sqrt(np.mean(separation_error**2))),
                         pde_slope_rms=metrics['pde_slope_rms'],
                         active_bounds=metrics['active_bounds']))
        experiments[label] = experiment

    # Use common color limits: clean and noisy panels are directly comparable.
    fig = make_subplots(rows=2, cols=3, subplot_titles=[
        'Sin ruido: error de entrada', 'Sin ruido: error de salida', 'Sin ruido: error de g−f',
        'Ruido gaussiano: entrada', 'Ruido gaussiano: salida', 'Ruido gaussiano: g−f'])
    fields = {}
    for label in ('Clean', 'Combined'):
        run = experiments[label]
        errors = run['inspection']['height_errors_mm']
        recovered = run['reconstruction']
        fields[label] = [errors['front'], errors['back'], recovered['g']-recovered['f']-6]
    limit = max(float(np.max(abs(field)))*1000 for maps in fields.values() for field in maps)
    for row, label in enumerate(('Clean', 'Combined'), start=1):
        data = experiments[label]['measurements']
        for col, field in enumerate(fields[label], start=1):
            fig.add_trace(go.Heatmap(x=data['x']/10, y=data['y']/10, z=field*1000,
                                     coloraxis='coloraxis'), row, col)
    fig.update_layout(title='Vidrio paralelo: efecto del error de medición gaussiano',
                      height=760, template='plotly_white',
                      coloraxis=dict(colorscale='RdBu_r', cmin=-limit, cmax=limit,
                                     colorbar=dict(title='Error (µm)')))
    fig.update_xaxes(title_text='x de entrada (cm)')
    fig.update_yaxes(title_text='y de entrada (cm)')
    return dict(experiments=experiments, summary=rows, figure=fig)


def main():
    """Command-line entry point; no browser is launched automatically."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', choices=['curved', 'planes', 'parallel', 'eccentric',
                                          'spheres', 'paraboloids', 'tilted_slab', 'freeform'], default='curved')
    parser.add_argument('--grid', type=int, default=21)
    parser.add_argument('--output', default='output')
    parser.add_argument('--spot-noise-mm', type=float, default=0.0)
    parser.add_argument('--direction-noise-rad', type=float, default=0.0)
    args = parser.parse_args()
    run = run_demo(args.case, args.grid, args.output,
                   args.spot_noise_mm, args.direction_noise_rad)
    print(json.dumps(run['metrics'], indent=2))


if __name__ == '__main__':
    main()
