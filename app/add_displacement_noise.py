"""Add reproducible Gaussian noise to measured displacement components only.

Example from the repository root:
  python -m app.add_displacement_noise desplazamientos_curve.csv \
    desplazamientos_curve_noisy.csv --sigma-mm 0.001 --seed 42

Sigma describes the *final displacement difference*, in screen-plane mm. The
four columns and different rays receive independent errors. This is a simple
illustration; no drift, shared baseline error or camera bias is modeled.
"""
import argparse
import csv
from pathlib import Path

import numpy as np

from measurements_to_rays import read_displacement_csv

DISPLACEMENT_COLUMNS = ('screen1_dx_mm', 'screen1_dy_mm',
                        'screen2_dx_mm', 'screen2_dy_mm')


def add_noise(rows, sigma_mm=.001, seed=42):
    """Return copied CSV rows with independent N(0,sigma_mm²) displacement errors."""
    if not np.isfinite(sigma_mm) or sigma_mm < 0:
        raise ValueError('sigma_mm must be finite and nonnegative.')
    values = np.array([[float(row[name]) for name in DISPLACEMENT_COLUMNS] for row in rows])
    if not np.isfinite(values).all():
        raise ValueError('All displacement measurements must be finite.')
    noise = np.random.default_rng(seed).normal(0., sigma_mm, values.shape)
    output = []
    for row, noisy in zip(rows, values+noise):
        copy = dict(row)
        copy.update({name: format(value, '.12g') for name, value in zip(DISPLACEMENT_COLUMNS, noisy)})
        output.append(copy)
    return output


def write_noisy_csv(source, destination, sigma_mm=.001, seed=42):
    """Read the validated input CSV and write a separate file, preserving its schema."""
    source, destination = Path(source), Path(destination)
    if source.resolve() == destination.resolve():
        raise ValueError('Choose a different destination to preserve the original measurements.')
    if destination.exists():
        raise ValueError('Destination already exists; choose a different filename.')
    rows = read_displacement_csv(source)
    noisy = add_noise(rows, sigma_mm, seed)
    with destination.open('x', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(noisy)
    return len(noisy)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('destination', type=Path)
    parser.add_argument('--sigma-mm', type=float, default=.001)
    parser.add_argument('--seed', type=int, default=42)
    args = parser.parse_args()
    try:
        count = write_noisy_csv(args.source, args.destination, args.sigma_mm, args.seed)
    except (ValueError, OSError) as error:
        parser.exit(2, f'Error: {error}\n')
    print(f'{count} rays saved to {args.destination}; sigma={args.sigma_mm:g} mm, seed={args.seed}')


if __name__ == '__main__':
    main()
