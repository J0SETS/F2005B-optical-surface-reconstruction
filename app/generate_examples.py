"""Write windshield-scale synthetic input fixtures; never touch research files."""
import csv
import json
from pathlib import Path

from app.io_adapters import ray_data_bytes
from app.windshield_examples import CASES, make_windshield_experiment
from measurements_to_rays import REQUIRED_COLUMNS


def write_example(folder, case='curved', grid_size=21):
    """Save one ideal 21x21 experiment as equivalent CSV and RayData inputs."""
    experiment = make_windshield_experiment(case, grid_size)
    rows, calibration = experiment['rows'], experiment['calibration']
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    with (folder/'desplazamientos.csv').open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=REQUIRED_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    (folder/'calibracion.json').write_text(json.dumps(calibration, indent=2), encoding='utf-8')
    data, settings = experiment['data'], experiment['settings']
    (folder/'ray_data.npz').write_bytes(ray_data_bytes(data))
    (folder/'referencias_npz.json').write_text(json.dumps(settings, indent=2), encoding='utf-8')
    truth = experiment['truth']
    (folder/'truth.json').write_text(json.dumps(dict(synthetic=True, units='mm', front=truth['front'],
                                                    back=truth['back'], note='Validation only; never provided to the inverse solver.'), indent=2), encoding='utf-8')


def write_examples(folder, grid_size=21):
    """Root files contain the curved case; subfolders hold the other seven cases."""
    write_example(folder, 'curved', grid_size)
    for case in CASES:
        if case != 'curved':
            write_example(Path(folder)/case, case, grid_size)


if __name__ == '__main__':
    write_examples(Path(__file__).parent/'examples')
