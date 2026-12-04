"""Windshield-scale synthetic experiments, with all physical quantities in mm.

The examples use a 1500 x 1000 mm aperture and 6.38 mm constant NORMAL thickness.
The first curved reference remains shallow and unchanged; the other presets
exercise substantially larger slopes, sag and mixed curvature.
"""
import csv
from io import StringIO
import json

import numpy as np

from app.forward_engine import incident_origins
from measurements_to_rays import REQUIRED_COLUMNS, displacements_to_ray_data
from reconstruction import make_anchors, make_ray_data, make_surface, refract
from app.example_surfaces import intersect_surface, surface_normal

APERTURE_MM = (1500., 1000.)
THICKNESS_MM = 6.38
FRONT_REFERENCE_MM = 300.
SCREEN1_MM = 1000.
SCREEN2_MM = 1500.
CASES = ('curved', 'planes', 'tilted_slab', 'parallel', 'spheres',
         'paraboloids', 'eccentric', 'freeform')


def windshield_surfaces(case='curved'):
    """Return distinct front shapes and exact 6.38 mm normal-offset backs.

    Planar references keep zero curvature but have different inclinations.
    Spheres/paraboloids reach ~100-200 mm sag; freeform combines waves and twist.
    These are synthetic stress cases, not manufacturing specifications.
    """
    z0 = FRONT_REFERENCE_MM
    if case == 'curved':
        front = make_surface(z0, sx=.00015, sy=-.0001, qxx=2e-6, qyy=3e-6)
    elif case == 'paraboloids':
        front = make_surface(z0, qxx=1.2e-4, qyy=2e-4)
    elif case == 'eccentric':
        front = make_surface(z0, qxx=2.4e-4, qxy=1e-4, qyy=-1.2e-4)
    elif case == 'spheres':
        front = dict(kind='sphere', z0=z0, radius=2200.)
    elif case == 'freeform':
        front = dict(kind='windshield_freeform', z0=z0)
    elif case == 'planes':
        front = make_surface(z0, sx=.07, sy=-.035)
    elif case == 'tilted_slab':
        front = make_surface(z0, sx=.20, sy=.08)
    elif case == 'parallel':
        # Retain the public preset ID; this is now a cylindrical parallel offset.
        front = make_surface(z0, qyy=3.5e-4)
    else:
        raise ValueError(f'Unknown windshield example: {case}')
    back = dict(kind='normal_offset', base=front, distance=THICKNESS_MM)
    return front, back


def measurement_rows(data, second_screen_z_mm=SCREEN2_MM, spot_sigma_mm=0., seed=42):
    """Convert outgoing lines to two-screen displacements; optionally perturb spots.

    The baseline is source_xy + (zk-h1)*w_in_xy/w_in_z. At screen 1, Q1 is
    exit_xy; screen 2 is Q2=Q1+(z2-h2)*w_out_xy/w_out_z. Independent Gaussian
    spot error is added at both screens before subtracting the exact baseline.
    """
    if not np.isfinite([second_screen_z_mm, spot_sigma_mm]).all() or second_screen_z_mm <= data['h2'] or spot_sigma_mm < 0:
        raise ValueError('Require second screen beyond h2 and nonnegative finite noise.')
    source = incident_origins(data)[..., :2]
    ny, nx = source.shape[:2]
    outgoing = data['w_out']
    first = data['exit_xy']
    second = first+(second_screen_z_mm-data['h2'])*outgoing[..., :2]/outgoing[..., 2, None]
    spots = np.stack([first, second])
    rng = np.random.default_rng(seed)
    spots = spots+rng.normal(0, spot_sigma_mm, spots.shape)
    incoming_slopes = data['w_in'][..., :2]/data['w_in'][..., 2, None]
    baselines = np.stack([source+(z-data['h1'])*incoming_slopes for z in (data['h2'], second_screen_z_mm)])
    delta = spots-baselines
    rows = []
    for row in range(ny):
        for col in range(nx):
            values = [f'R{row:03d}_C{col:03d}', row, col, *source[row, col],
                      *delta[0, row, col], *delta[1, row, col]]
            rows.append(dict(zip(REQUIRED_COLUMNS, values)))
    return rows


def example_calibration(data, settings, spot_sigma_mm=0., seed=42):
    """Build an explicit synthetic instrument/reference configuration, not truth shapes."""
    anchor = settings['anchors']
    return dict(schema='ray-displacements-v1', units='mm', synthetic=True,
                h1_mm=float(data['h1']), screen1_z_mm=float(data['h2']), screen2_z_mm=SCREEN2_MM,
                n1=float(data['n1']), n2=float(data['n2']), n3=float(data['n3']),
                incident_direction=[0., 0., 1.],
                anchors=dict(ray_id=f"R{anchor['row']:03d}_C{anchor['col']:03d}", f_mm=anchor['f'], g_mm=anchor['g']),
                f_bounds_mm=settings['f_bounds_mm'], g_bounds_mm=settings['g_bounds_mm'],
                aperture_mm=list(APERTURE_MM), nominal_normal_thickness_mm=THICKNESS_MM,
                example_case=settings['example_case'],
                noise=dict(spot_sigma_mm=float(spot_sigma_mm), seed=seed),
                displacement_convention='object spot minus no-object baseline',
                note='Synthetic windshield-scale patch, not a production windshield specification or real measurements. References are independent known simulation heights.')


def make_windshield_experiment(case='curved', grid_size=21, spot_sigma_mm=0., seed=42):
    """Return data/settings/truth/rows/calibration for one reproducible experiment.

    Forward tracing uses analytic surface graphs and Snell independently of the
    inverse PDE fit. Noise, if requested, is on physical screen spots and the
    converter derives the resulting correlated position/direction observations.
    """
    if not isinstance(grid_size, (int, np.integer)) or grid_size < 3 or grid_size % 2 != 1:
        raise ValueError('Use an odd grid_size >= 3.')
    x = np.linspace(-APERTURE_MM[0]/2, APERTURE_MM[0]/2, grid_size)
    y = np.linspace(-APERTURE_MM[1]/2, APERTURE_MM[1]/2, grid_size)
    X, Y = np.meshgrid(x, y)
    origins = np.stack([X, Y, np.zeros_like(X)], -1)
    incoming = np.zeros_like(origins)
    incoming[..., 2] = 1.
    front, back = windshield_surfaces(case)
    p1 = intersect_surface(origins, incoming, front)
    internal = refract(incoming, surface_normal(front, p1[..., 0], p1[..., 1]), 1., 1.52)
    p2 = intersect_surface(p1, internal, back)
    outgoing = refract(internal, surface_normal(back, p2[..., 0], p2[..., 1]), 1.52, 1.)
    screen = p2+((SCREEN1_MM-p2[..., 2])/outgoing[..., 2])[..., None]*outgoing
    ideal = make_ray_data(x, y, incoming, screen[..., :2], outgoing, h1=0., h2=SCREEN1_MM)
    center = grid_size//2
    settings = dict(anchors=make_anchors(center, center, float(p1[center, center, 2]), float(p2[center, center, 2])),
                    f_bounds_mm=[297., 303.], g_bounds_mm=[303.3, 311.], example_case=case,
                    profile='windshield', aperture_mm=list(APERTURE_MM), nominal_normal_thickness_mm=THICKNESS_MM)
    if case != 'curved':
        # Analytic demo envelopes, not fitted/truth arrays passed to the solver.
        # All stress cases fit in Z=(100,550); the two face ranges can overlap.
        settings.update(f_bounds_mm=[100., 550.], g_bounds_mm=[100., 565.])
    calibration = example_calibration(ideal, settings, spot_sigma_mm, seed)
    rows = measurement_rows(ideal, SCREEN2_MM, spot_sigma_mm, seed)
    measured, normalized = displacements_to_ray_data(rows, calibration)
    settings = {**settings, **normalized}
    truth = dict(front=front, back=back, p1=p1, p2=p2, internal=internal,
                 w_out=outgoing, screen=screen, synthetic=True)
    return dict(data=measured, settings=settings, truth=truth, rows=rows, calibration=calibration)


def example_downloads(data, settings):
    """Return CSV/calibration/reference bytes for the currently loaded ideal example."""
    stream = StringIO(newline='')
    writer = csv.DictWriter(stream, fieldnames=REQUIRED_COLUMNS)
    writer.writeheader()
    writer.writerows(measurement_rows(data))
    calibration = example_calibration(data, settings)
    return dict(csv=stream.getvalue().encode('utf-8'),
                calibration=json.dumps(calibration, indent=2).encode('utf-8'),
                references=json.dumps(settings, indent=2).encode('utf-8'))
