"""Memory-only upload adapters and a single explicit inverse-model entry point."""
from io import BytesIO
import json

import numpy as np

from demo import demo_bounds, demo_surfaces
from measurements_to_rays import displacements_to_ray_data, read_displacement_csv
from reconstruction import load_ray_data, make_anchors, make_ray_data, reconstruct, simulate


def read_npz_upload(contents):
    """Load a RayData NPZ from bytes with the existing validated loader."""
    return load_ray_data(BytesIO(contents)), {}


def read_csv_upload(csv_contents, calibration_contents):
    """Reuse CSV schema validation through a memory text stream, never disk uploads.

    The existing CSV reader takes a filename, so use a temporary directory solely
    for its schema check; its context removes the file immediately, even on error.
    Actual conversion is delegated unchanged to displacements_to_ray_data.
    """
    from pathlib import Path
    from tempfile import TemporaryDirectory
    with TemporaryDirectory(prefix='optical-upload-') as folder:
        path = Path(folder)/'measurements.csv'
        path.write_bytes(csv_contents)
        rows = read_displacement_csv(path)
    calibration = json.loads(calibration_contents.decode('utf-8-sig'))
    if not isinstance(calibration, dict):
        raise ValueError('Calibration JSON must contain an object, not a list or scalar.')
    return displacements_to_ray_data(rows, calibration)


def synthetic_example(case='curved', grid_size=21, profile='windshield'):
    """Generate a windshield-scale example; preserve legacy demos for regression.

    All public data stays in mm. profile='research' explicitly selects the
    original 30 mm aperture for comparison tests, not the app's example buttons.
    """
    if profile == 'windshield':
        from app.windshield_examples import make_windshield_experiment
        experiment = make_windshield_experiment(case, grid_size)
        return experiment['data'], experiment['settings']
    if profile != 'research':
        raise ValueError('profile must be windshield or research.')
    data, anchors, _ = simulate(*demo_surfaces(case), grid_size=grid_size, half_width=15.)
    f_bounds, g_bounds = demo_bounds(case)
    return data, dict(anchors=anchors, f_bounds_mm=f_bounds, g_bounds_mm=g_bounds)


def validate_reference(data, anchors, f_bounds, g_bounds):
    """Validate the full bracket inequality before starting an expensive fit."""
    row, col = anchors['row'], anchors['col']
    if not isinstance(row, (int, np.integer)) or not isinstance(col, (int, np.integer)) or not 0 <= row < len(data['y']) or not 0 <= col < len(data['x']):
        raise ValueError('Anchor row/column is outside the input grid.')
    fl, fh = f_bounds
    gl, gh = g_bounds
    if not np.isfinite(np.array([data['h1'], fl, anchors['f'], fh, gl, anchors['g'], gh, data['h2']], dtype=float)).all():
        raise ValueError('Supply all independent reference heights and bounds as finite numbers.')
    if not (data['h1'] < fl < anchors['f'] < fh < data['h2'] and
            data['h1'] < gl < anchors['g'] < gh < data['h2'] and
            anchors['g'] > anchors['f'] and gh > fh):
        raise ValueError('Each reference must be within its face bounds and measurement planes; require g_ref > f_ref and g_high > f_high.')


def run_reconstruction(data, anchors, f_bounds, g_bounds, max_nfev=400):
    """Call reconstruct ONCE and return only small diagnostics and surface arrays."""
    validate_reference(data, anchors, f_bounds, g_bounds)
    if f_bounds[1] < g_bounds[0]:
        result = reconstruct(data, anchors, f_bounds=f_bounds, g_bounds=g_bounds, max_nfev=max_nfev)
    else:
        from app.curved_reconstruction import reconstruct_ordered
        result = reconstruct_ordered(data, anchors, f_bounds=f_bounds, g_bounds=g_bounds, max_nfev=max_nfev)
    return {key: result[key] for key in ('f', 'g', 'p1', 'p2', 'diagnostics')}


def ray_data_bytes(data):
    """Provide portable NPZ bytes without persisting a user's data."""
    stream = BytesIO()
    np.savez_compressed(stream, **data)
    return stream.getvalue()
