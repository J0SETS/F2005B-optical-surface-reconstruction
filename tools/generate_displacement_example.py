"""Create SYNTHETIC, experiment-style two-screen CSV measurements.

Run from the project root: python tools/generate_displacement_example.py
The inverse solver never receives the truth coefficients saved separately here.
"""

# %% Block 1 - Independent forward model and reproducible sensor errors
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from measurements_to_rays import REQUIRED_COLUMNS
from reconstruction import make_surface, simulate


def make_example_measurements(grid_size=21, spot_sigma_mm=.002, seed=42):
    """Return CSV rows, calibration and separate truth, without writing files.

    A +Z collimated source probes a 30 x 30 mm aperture. Ray tracing generates
    Q1 at Z=35 mm, and the same outgoing line intersects Z=60 mm at Q2.
    Each recorded XY spot receives independent N(0, sigma**2) measurement error.
    No-object spots equal source XY because the incident rays are parallel to Z.
    """
    if grid_size < 3 or grid_size % 2 != 1:
        raise ValueError('Use an odd grid_size >= 3 so the reference ray is central.')
    if not np.isfinite(spot_sigma_mm) or spot_sigma_mm < 0:
        raise ValueError('spot_sigma_mm must be finite and nonnegative.')
    front = make_surface(10, .015, -.010, .002, 0, .0015)
    back = make_surface(16, -.010, .018, .001, 0, .002)
    data, anchors, truth = simulate(front, back, grid_size=grid_size, half_width=15)
    z1, z2 = float(data['h2']), 60.
    screen1 = truth['screen'][..., :2]
    outgoing = truth['w_out']
    screen2 = screen1+(z2-z1)*outgoing[..., :2]/outgoing[..., 2, None]
    rng = np.random.default_rng(seed)
    spots = np.stack([screen1, screen2])+rng.normal(0, spot_sigma_mm, (2, grid_size, grid_size, 2))
    X, Y = np.meshgrid(data['x'], data['y'])
    source_xy = np.stack([X, Y], axis=-1)
    displacement = spots-source_xy
    rows = []
    for row in range(grid_size):
        for col in range(grid_size):
            values = [f'R{row:03d}_C{col:03d}', row, col, X[row, col], Y[row, col],
                      *displacement[0, row, col], *displacement[1, row, col]]
            rows.append(dict(zip(REQUIRED_COLUMNS, values)))
    reference = f"R{anchors['row']:03d}_C{anchors['col']:03d}"
    calibration = dict(
        schema='ray-displacements-v1', units='mm', synthetic=True,
        h1_mm=float(data['h1']), screen1_z_mm=z1, screen2_z_mm=z2,
        incident_direction=[0., 0., 1.], n1=1., n2=1.52, n3=1.,
        anchors=dict(ray_id=reference, f_mm=float(anchors['f']), g_mm=float(anchors['g'])),
        f_bounds_mm=[5., 14.5], g_bounds_mm=[15., 25.],
        displacement_convention='object spot minus no-object spot, in the common Cartesian frame',
        noise=dict(spot_sigma_mm=spot_sigma_mm, seed=seed,
                   description='Independent Gaussian XY spot errors on each screen; exact baseline and source calibration'),
        reference_note='Simulated independent reference heights. In an experiment, measure these mechanically or optically.',
    )
    known_truth = dict(synthetic=True, units='mm', front=front, back=back,
                       note='Validation only. Do not pass these shape coefficients to reconstruction.')
    return rows, calibration, known_truth


# %% Block 2 - Save the instrument-style CSV separately from calibration and truth
def write_example(folder, grid_size=21, spot_sigma_mm=.002, seed=42):
    """Write three reproducible example files; return their paths."""
    rows, calibration, truth = make_example_measurements(grid_size, spot_sigma_mm, seed)
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    csv_path = folder/'measurements.csv'
    with csv_path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=REQUIRED_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    for name, contents in [('calibration.json', calibration), ('truth.json', truth)]:
        (folder/name).write_text(json.dumps(contents, indent=2), encoding='utf-8')
    return dict(measurements=str(csv_path), calibration=str(folder/'calibration.json'),
                truth=str(folder/'truth.json'))


def main():
    """Generate the documented fixture; no reconstruction is run here."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('examples/displacements'))
    parser.add_argument('--grid-size', type=int, default=21)
    parser.add_argument('--spot-sigma-mm', type=float, default=.002)
    args = parser.parse_args()
    print(json.dumps(write_example(args.output, args.grid_size, args.spot_sigma_mm), indent=2))


if __name__ == '__main__':
    main()
