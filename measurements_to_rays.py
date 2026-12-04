"""Convert calibrated displacement CSV measurements to reconstruction.py inputs.

Example:
  python measurements_to_rays.py examples/displacements/measurements.csv \
      --calibration examples/displacements/calibration.json \
      --output output/measurement_pipeline/rays.npz --reconstruct

Each displacement is relative to the same ray measured WITHOUT the object.
Coordinates must already be registered in a common Cartesian frame, in mm.
Two downstream planes are required to measure the outgoing line. This script
does not infer an unknown exit angle from a single screen or process camera pixels.
"""

# %% Block 1 - File schema and explicit validation
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from reconstruction import make_ray_data, reconstruct, save_ray_data, unit

REQUIRED_COLUMNS = (
    'ray_id', 'row', 'col', 'source_x_mm', 'source_y_mm',
    'screen1_dx_mm', 'screen1_dy_mm', 'screen2_dx_mm', 'screen2_dy_mm',
)
INCIDENT_COLUMNS = ('in_x', 'in_y', 'in_z')


def read_displacement_csv(path):
    """Read UTF-8 CSV as row dictionaries; leave optical interpretation separate."""
    with Path(path).open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream)
        names = reader.fieldnames or []
        if len(set(names)) != len(names):
            raise ValueError('Duplicate CSV column names.')
        missing = set(REQUIRED_COLUMNS)-set(names)
        if missing:
            raise ValueError(f'Missing CSV columns: {sorted(missing)}')
        if set(INCIDENT_COLUMNS) & set(names) and not set(INCIDENT_COLUMNS) <= set(names):
            raise ValueError('Supply all of in_x, in_y, in_z, or none of them.')
        rows = list(reader)
    if not rows:
        raise ValueError('The CSV contains no rays.')
    return rows


def finite_number(value, name):
    """Parse a measured scalar; blank, nonnumeric and nonfinite values fail explicitly."""
    try:
        number = float(value)
    except (ValueError, TypeError) as error:
        raise ValueError(f'{name} must be a finite number.') from error
    if not np.isfinite(number):
        raise ValueError(f'{name} must be a finite number.')
    return number


def grid_index(value, name):
    """Require nonnegative integral row/column labels; do not round measurements."""
    number = finite_number(value, name)
    if number < 0 or not number.is_integer():
        raise ValueError(f'{name} must be a nonnegative integer.')
    return int(number)


# %% Block 2 - Pure conversion: displacements -> screen points -> ray directions
def displacements_to_ray_data(rows, calibration):
    """Return (validated ray dictionary, JSON-serializable reconstruction settings).

    Baseline at screen k: Bk = source_xy + (zk-h1)*w_in_xy/w_in_z.
    Measured spot: Qk = Bk + displacement_k.
    Outgoing direction: normalize((Q2_x-Q1_x, Q2_y-Q1_y, z2-z1)).

    Row/column indices preserve correspondence, even if CSV rows are shuffled.
    Calibration anchors reference ray_id, so their indices cannot change silently.
    Inputs are read only; missing samples are rejected, not interpolated.
    """
    if calibration.get('schema') != 'ray-displacements-v1' or calibration.get('units') != 'mm':
        raise ValueError('Calibration must declare schema=ray-displacements-v1 and units=mm.')
    if not rows:
        raise ValueError('No measurement rows supplied.')
    direction_fields = [set(INCIDENT_COLUMNS) & set(record) for record in rows]
    if any(fields for fields in direction_fields) and not all(fields == set(INCIDENT_COLUMNS) for fields in direction_fields):
        raise ValueError('Supply all three incident direction components for every ray, or none.')
    h1 = finite_number(calibration.get('h1_mm'), 'h1_mm')
    z1 = finite_number(calibration.get('screen1_z_mm'), 'screen1_z_mm')
    z2 = finite_number(calibration.get('screen2_z_mm'), 'screen2_z_mm')
    if not h1 < z1 < z2:
        raise ValueError('Require h1_mm < screen1_z_mm < screen2_z_mm.')
    optical_indices = {key: finite_number(calibration.get(key), key) for key in ('n1', 'n2', 'n3')}
    indexed = {}
    ray_ids = {}
    for record in rows:
        row, col = grid_index(record.get('row'), 'row'), grid_index(record.get('col'), 'col')
        ray_id = str(record.get('ray_id', '')).strip()
        if not ray_id or ray_id in ray_ids:
            raise ValueError('Every ray_id must be nonempty and unique.')
        if (row, col) in indexed:
            raise ValueError(f'Duplicate grid sample at ({row},{col}).')
        indexed[row, col] = record
        ray_ids[ray_id] = (row, col)
    ny = max(row for row, col in indexed)+1
    nx = max(col for row, col in indexed)+1
    if ny < 3 or nx < 3 or len(rows) != nx*ny:
        raise ValueError('Require a complete zero-based rectangular grid, at least 3 by 3; missing rays are unsupported.')

    source_xy = np.empty((ny, nx, 2))
    incoming = np.empty((ny, nx, 3))
    displacements = np.empty((2, ny, nx, 2))
    per_ray_directions = all(name in rows[0] for name in INCIDENT_COLUMNS)
    for (row, col), record in indexed.items():
        source_xy[row, col] = [finite_number(record.get(f'source_{axis}_mm'), f'source_{axis}_mm') for axis in ('x', 'y')]
        if per_ray_directions:
            incoming[row, col] = [finite_number(record.get(name), name) for name in INCIDENT_COLUMNS]
        else:
            direction = np.asarray(calibration.get('incident_direction', []), dtype=float)
            if direction.shape != (3,):
                raise ValueError('Supply calibrated incident_direction or per-ray in_x,in_y,in_z columns.')
            incoming[row, col] = direction
        for k in range(2):
            displacements[k, row, col] = [finite_number(record.get(f'screen{k+1}_d{axis}_mm'), f'screen{k+1}_d{axis}_mm') for axis in ('x', 'y')]
    incoming = unit(incoming)
    if np.any(incoming[..., 2] <= 1e-6):
        raise ValueError('Incident rays must advance in +Z.')
    x, y = source_xy[0, :, 0].copy(), source_xy[:, 0, 1].copy()
    X, Y = np.meshgrid(x, y)
    if not np.allclose(source_xy, np.stack([X, Y], axis=-1), rtol=0, atol=1e-8):
        raise ValueError('Source coordinates must form a rectangular entrance grid; calibrate/resample upstream.')
    slopes = incoming[..., :2]/incoming[..., 2, None]
    q1 = source_xy+(z1-h1)*slopes+displacements[0]
    q2 = source_xy+(z2-h1)*slopes+displacements[1]
    outgoing = unit(np.concatenate([q2-q1, np.full((ny, nx, 1), z2-z1)], axis=-1))
    data = make_ray_data(x, y, incoming, q1, outgoing, h1=h1, h2=z1, **optical_indices)

    settings = dict(schema='reconstruction-settings-v1', units='mm',
                    optical_model='two-interface effective homogeneous medium',
                    ray_count=nx*ny, grid_shape=[ny, nx], h1_mm=h1, h2_mm=z1,
                    second_screen_z_mm=z2, **optical_indices)
    anchor = calibration.get('anchors')
    if anchor is not None:
        if anchor.get('ray_id') not in ray_ids:
            raise ValueError('The calibrated anchor ray_id is absent from the measurements.')
        row, col = ray_ids[anchor['ray_id']]
        settings['anchors'] = dict(row=row, col=col,
                                   f=finite_number(anchor.get('f_mm'), 'f_mm'),
                                   g=finite_number(anchor.get('g_mm'), 'g_mm'))
    for name in ('f_bounds_mm', 'g_bounds_mm'):
        if name in calibration:
            bounds = calibration[name]
            if not isinstance(bounds, (list, tuple)) or len(bounds) != 2:
                raise ValueError(f'{name} must contain two bounds.')
            low, high = [finite_number(value, name) for value in bounds]
            if low >= high:
                raise ValueError(f'{name} must be increasing.')
            settings[name] = [low, high]
    return data, settings


# %% Block 3 - File I/O and optional call to the existing inverse model
def reconstruct_measurements(data, settings):
    """Run the existing model using independent geometric calibration, not truth shapes."""
    required = ('anchors', 'f_bounds_mm', 'g_bounds_mm')
    if any(name not in settings for name in required):
        raise ValueError('Reconstruction requires calibrated anchors plus f_bounds_mm and g_bounds_mm.')
    return reconstruct(data, settings['anchors'], f_bounds=settings['f_bounds_mm'],
                       g_bounds=settings['g_bounds_mm'])


def convert_measurement_files(csv_path, calibration_path, output_path, run_inverse=False):
    """Save model-ready NPZ and calibration JSON; optionally save reconstructed meshes."""
    path = Path(output_path)
    if path.suffix.lower() != '.npz':
        raise ValueError('Measurement output must use the .npz extension.')
    calibration = json.loads(Path(calibration_path).read_text(encoding='utf-8-sig'))
    data, settings = displacements_to_ray_data(read_displacement_csv(csv_path), calibration)
    # Validate reconstruction inputs before writing files if fitting is requested.
    result = reconstruct_measurements(data, settings) if run_inverse else None
    path.parent.mkdir(parents=True, exist_ok=True)
    save_ray_data(data, path)
    settings_path = path.with_suffix('.calibration.json')
    settings_path.write_text(json.dumps(settings, indent=2), encoding='utf-8')
    outputs = dict(measurements=str(path), calibration=str(settings_path), ray_count=settings['ray_count'])
    if result is not None:
        reconstruction_path = path.with_name(path.stem+'_reconstruction.npz')
        np.savez_compressed(reconstruction_path, **{key: result[key] for key in ('f', 'g', 'p1', 'p2')})
        diagnostics_path = path.with_name(path.stem+'_diagnostics.json')
        diagnostics_path.write_text(json.dumps(result['diagnostics'], indent=2), encoding='utf-8')
        outputs.update(reconstruction=str(reconstruction_path), diagnostics=str(diagnostics_path))
    return outputs


def main():
    """Command-line conversion with explicit input and output paths."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv', type=Path)
    parser.add_argument('--calibration', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--reconstruct', action='store_true', help='Also run reconstruction using the supplied reference heights and bounds.')
    args = parser.parse_args()
    try:
        outputs = convert_measurement_files(args.csv, args.calibration, args.output, args.reconstruct)
    except (ValueError, KeyError, OSError, RuntimeError) as error:
        parser.exit(2, f'Error: {error}\n')
    print(json.dumps(outputs, indent=2))


if __name__ == '__main__':
    main()
