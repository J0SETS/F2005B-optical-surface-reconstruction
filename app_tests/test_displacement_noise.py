"""Check the simulated noise and its compatibility with the CSV importer."""
import csv
from pathlib import Path

import numpy as np
import pytest

from app.add_displacement_noise import DISPLACEMENT_COLUMNS, add_noise, write_noisy_csv
from app.io_adapters import read_csv_upload


ROOT = Path(__file__).resolve().parents[1]


def read_rows(path):
    with path.open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def test_noise_is_reproducible_and_only_changes_displacements(tmp_path):
    source = ROOT / 'app/examples/paraboloids/desplazamientos.csv'
    rows = read_rows(source)
    destination = tmp_path / 'noisy.csv'
    write_noisy_csv(source, destination, sigma_mm=0.001, seed=42)
    noisy = read_rows(destination)
    assert noisy == add_noise(rows, sigma_mm=0.001, seed=42)
    assert noisy != add_noise(rows, sigma_mm=0.001, seed=43)
    assert len(noisy) == 441
    for original, changed in zip(rows, noisy):
        assert all(original[key] == changed[key] for key in original if key not in DISPLACEMENT_COLUMNS)
    errors = np.array([[float(b[k]) - float(a[k]) for k in DISPLACEMENT_COLUMNS]
                       for a, b in zip(rows, noisy)])
    assert 0.0009 < errors.std() < 0.0011
    assert abs(errors.mean()) < 0.0001
    with pytest.raises(ValueError):
        write_noisy_csv(source, destination)


def test_noisy_csv_loads_with_matching_calibration(tmp_path):
    source = ROOT / 'app/examples/paraboloids/desplazamientos.csv'
    destination = tmp_path / 'noisy.csv'
    write_noisy_csv(source, destination, sigma_mm=0.001, seed=42)
    data, settings = read_csv_upload(
        destination.read_bytes(),
        (ROOT / 'app/examples/paraboloids/calibracion.json').read_bytes(),
    )
    assert data['x'].size == 21
    assert data['y'].size == 21
    assert settings['anchors']['f'] == 300
    assert settings['anchors']['g'] == pytest.approx(306.38)
