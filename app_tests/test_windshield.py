"""Windshield-scale geometry, physical mm units, camera and input-file equivalence."""
from pathlib import Path
import json

import numpy as np
import pytest

from app.forward_engine import incident_origins, trace_stack
from app.generate_examples import write_examples
from app.io_adapters import read_csv_upload, read_npz_upload, run_reconstruction
from app.validation import compare_exits, consistency_check
from app.layers import build_layers
from app.viz import geometry_figure, reconstruction_paths
from app.windshield_examples import (APERTURE_MM, CASES, THICKNESS_MM,
                                     make_windshield_experiment)
from app.example_surfaces import surface_errors, surface_height, surface_normal


@pytest.mark.parametrize('case', CASES)
def test_windshield_dimensions_true_normal_thickness_and_bounds(case):
    experiment = make_windshield_experiment(case, 11)
    data, settings, truth = experiment['data'], experiment['settings'], experiment['truth']
    assert np.ptp(data['x']) == 1500.
    assert np.ptp(data['y']) == 1000.
    assert data['h1'] == 0 and data['h2'] == 1000.
    np.testing.assert_array_equal(data['w_in'], np.broadcast_to([0, 0, 1], (11, 11, 3)))
    p = truth['p1']
    # Verify the actual normal offset, not just g-f on oblique ray labels.
    q = p+THICKNESS_MM*surface_normal(truth['front'], p[..., 0], p[..., 1])
    np.testing.assert_allclose(np.linalg.norm(q-p, axis=-1), 6.38, atol=1e-12)
    np.testing.assert_allclose(q[..., 2], surface_height(truth['back'], q[..., 0], q[..., 1]), atol=1e-9)
    assert settings['f_bounds_mm'][0] < p[..., 2].min()
    assert p[..., 2].max() < settings['f_bounds_mm'][1]
    assert settings['g_bounds_mm'][0] < truth['p2'][..., 2].min()
    assert truth['p2'][..., 2].max() < settings['g_bounds_mm'][1]


def test_default_camera_projects_positive_z_to_the_right_without_rotating_data():
    experiment = make_windshield_experiment('curved', 5)
    data, truth = experiment['data'], experiment['truth']
    paths = reconstruction_paths(data, truth)
    before = paths.copy()
    figure = geometry_figure([truth['p1'], truth['p2']], paths, ray_count=5)
    camera = figure.layout.scene.camera
    eye = np.array([camera.eye.x, camera.eye.y, camera.eye.z])
    up = np.array([camera.up.x, camera.up.y, camera.up.z])
    screen_right = np.cross(-eye, up)
    assert screen_right[2] > 0  # Increasing physical Z projects left -> right.
    screen_displacement = (paths[..., -1, :]-paths[..., 0, :])@screen_right
    assert np.all(screen_displacement > 0)
    assert camera.projection.type == 'orthographic'
    np.testing.assert_array_equal(paths, before)
    assert figure.layout.scene.zaxis.title.text == 'Z (mm)'


def test_generated_csv_and_raydata_represent_the_same_meter_scale_experiment(tmp_path):
    write_examples(tmp_path, grid_size=11)
    folders = [tmp_path]+[tmp_path/case for case in CASES if case != 'curved']
    for folder in folders:
        data, settings = read_csv_upload((folder/'desplazamientos.csv').read_bytes(), (folder/'calibracion.json').read_bytes())
        reloaded, _ = read_npz_upload((folder/'ray_data.npz').read_bytes())
        for key in data:
            np.testing.assert_allclose(reloaded[key], data[key], rtol=0, atol=1e-12)
        assert len(data['x']) == 11
        calibration = json.loads((folder/'calibracion.json').read_text())
        assert calibration['synthetic']
        assert calibration['aperture_mm'] == list(APERTURE_MM)
        assert calibration['nominal_normal_thickness_mm'] == 6.38
        assert calibration['noise']['spot_sigma_mm'] == 0.
        assert settings['anchors']['f'] > 299


def test_provided_meter_scale_files_reconstruct_and_trace_with_consistent_indices():
    folder = Path(__file__).resolve().parents[1]/'app/examples'
    data, settings = read_csv_upload((folder/'desplazamientos.csv').read_bytes(), (folder/'calibracion.json').read_bytes())
    assert data['exit_xy'].shape == (21, 21, 2)
    truth = json.loads((folder/'truth.json').read_text())
    reconstructed = run_reconstruction(data, settings['anchors'], settings['f_bounds_mm'], settings['g_bounds_mm'])
    errors = surface_errors(reconstructed, truth['front'], truth['back'])
    assert errors['front_height_rmse_mm'] < .002
    assert errors['back_height_rmse_mm'] < .002
    assert reconstructed['diagnostics']['active_bounds'] == 0
    layers = build_layers(reconstructed['p1'], reconstructed['p2'])
    baseline = trace_stack([reconstructed['p1'], reconstructed['p2']], [1., 1.52, 1.],
                           incident_origins(data), data['w_in'], data['h2'], x=data['x'], y=data['y'])
    multilayer = trace_stack(layers['interfaces'], [1., 1.52, 1.52, 1.52, 1.],
                             incident_origins(data), data['w_in'], data['h2'], x=data['x'], y=data['y'])
    assert baseline['valid'].all() and multilayer['valid'].all()
    assert consistency_check(baseline, multilayer)['passed']
    metrics = compare_exits(baseline, data)
    assert metrics['position_rmse_mm'] < .001


@pytest.mark.parametrize('case', CASES)
def test_all_windshield_examples_reconstruct_at_their_actual_dimensions(case):
    experiment = make_windshield_experiment(case, 21)
    data, settings, truth = experiment['data'], experiment['settings'], experiment['truth']
    result = run_reconstruction(data, settings['anchors'], settings['f_bounds_mm'], settings['g_bounds_mm'])
    assert result['diagnostics']['success']
    assert result['diagnostics']['active_bounds'] == 0
    # Quadratic cases retain a 0.01 mm RMS check. For the non-polynomial stress
    # shapes the 21x21 derivative stencil has a visible discretization floor:
    # require sub-millimetre RMS and test its decrease with refinement separately.
    metrics = surface_errors(result, truth['front'], truth['back'])
    limit = .01 if case in ('curved', 'planes', 'tilted_slab', 'parallel', 'paraboloids', 'eccentric') else .5
    assert metrics['front_height_rmse_mm'] < limit
    assert metrics['back_height_rmse_mm'] < limit
    if case in ('planes', 'tilted_slab'):
        traced = trace_stack([result['p1'], result['p2']], [1., 1.52, 1.], incident_origins(data),
                             data['w_in'], data['h2'], x=data['x'], y=data['y'])
        assert traced['valid'].all()
        assert compare_exits(traced, data)['position_max_mm'] < .001
