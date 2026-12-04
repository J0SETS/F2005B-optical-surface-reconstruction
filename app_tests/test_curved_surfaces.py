"""Regression of stronger shapes, ordered fitting, isolated views and CAD closure."""
import json
from pathlib import Path
import tomllib

import numpy as np
import pytest
from streamlit.testing.v1 import AppTest

from app.curved_reconstruction import reconstruct_ordered
from app.example_surfaces import surface_errors, surface_height, surface_normal
from app.export import stl_downloads
from app.forward_engine import incident_origins, trace_stack
from app.geometry import validate_ordered_surfaces
from app.io_adapters import run_reconstruction
from app.layers import build_layers
from app.validation import consistency_check
from app.viz import individual_surface_figure
from app.windshield_examples import CASES, make_windshield_experiment
from app_tests.test_app import button, control


def test_first_example_retains_every_original_ray_measurement():
    fixture = Path(__file__).parent/'fixtures/gentle_reference.npz'
    current = make_windshield_experiment('curved', 21)['data']
    with np.load(fixture, allow_pickle=False) as original:
        for key in original.files:
            np.testing.assert_array_equal(current[key], original[key])


def test_other_presets_have_distinct_large_height_profiles_and_fixed_thickness():
    profiles = []
    for case in CASES:
        experiment = make_windshield_experiment(case, 21)
        z = experiment['truth']['p1'][..., 2]
        profile = z-z[10, 10]
        if case == 'curved':
            assert np.ptp(profile) < 3.
        else:
            assert np.ptp(profile) > 50.
        profiles.append(profile)
        assert experiment['calibration']['nominal_normal_thickness_mm'] == 6.38
    for i in range(len(profiles)):
        for j in range(i):
            assert np.max(abs(profiles[i]-profiles[j])) > 20.


def test_custom_freeform_analytic_normal_matches_numeric_gradient():
    truth = make_windshield_experiment('freeform', 7)['truth']
    points = truth['p1']
    x, y = points[..., 0], points[..., 1]
    normal = surface_normal(truth['front'], x, y)
    step = .001
    sx = (surface_height(truth['front'], x+step, y)-surface_height(truth['front'], x-step, y))/(2*step)
    sy = (surface_height(truth['front'], x, y+step)-surface_height(truth['front'], x, y-step))/(2*step)
    np.testing.assert_allclose(-normal[..., 0]/normal[..., 2], sx, atol=1e-9)
    np.testing.assert_allclose(-normal[..., 1]/normal[..., 2], sy, atol=1e-9)


@pytest.mark.parametrize('case', ['spheres', 'freeform'])
def test_stress_shape_height_error_decreases_with_refinement(case):
    errors = []
    for grid in [11, 21]:
        experiment = make_windshield_experiment(case, grid)
        data, settings, truth = experiment['data'], experiment['settings'], experiment['truth']
        result = run_reconstruction(data, settings['anchors'], settings['f_bounds_mm'], settings['g_bounds_mm'])
        metrics = surface_errors(result, truth['front'], truth['back'])
        errors.append(metrics['front_height_rmse_mm'])
        assert result['diagnostics']['energy'] < result['diagnostics']['initial_energy']
        assert np.all(result['g'] > result['f'])
        index = (settings['anchors']['row'], settings['anchors']['col'])
        assert result['f'][index] == settings['anchors']['f']
        assert result['g'][index] == settings['anchors']['g']
        assert result['f'].min() >= settings['f_bounds_mm'][0]
        assert result['g'].max() <= settings['g_bounds_mm'][1]
    print(f'{case} front height RMS, 11/21: {errors} mm')
    assert errors[1] < errors[0]


@pytest.mark.parametrize('case', ['spheres', 'eccentric', 'freeform'])
def test_bent_thin_sheet_supports_layers_forward_and_stl_with_overlapping_z(case):
    experiment = make_windshield_experiment(case, 11)
    data, truth = experiment['data'], experiment['truth']
    front, back = truth['p1'], truth['p2']
    assert front[..., 2].max() > back[..., 2].min()
    layers = build_layers(front, back, .8)
    baseline = trace_stack([front, back], [1, 1.52, 1], incident_origins(data), data['w_in'], data['h2'], x=data['x'], y=data['y'])
    stack = trace_stack(layers['interfaces'], [1, 1.52, 1.52, 1.52, 1], incident_origins(data), data['w_in'], data['h2'], x=data['x'], y=data['y'])
    assert baseline['valid'].all() and stack['valid'].all()
    assert consistency_check(baseline, stack)['passed']
    binary, report = stl_downloads(front, back)
    assert len(binary) > 84
    report = json.loads(report)
    assert report['watertight'] and report['consistent_winding']
    assert report['volume_mm3'] > 0


def test_individual_faces_use_separate_reference_planes_without_mutating_xyz():
    truth = make_windshield_experiment('spheres', 7)['truth']
    first, second = truth['p1'].copy(), truth['p2'].copy()
    for points, label in [(first, 'Frontal'), (second, 'Posterior')]:
        figure = individual_surface_figure(points, label)
        expected = points[..., 2]-points[3, 3, 2]
        np.testing.assert_array_equal(figure.data[0].z, expected)
        np.testing.assert_array_equal(figure.data[1].z, np.zeros((2, 2)))
        np.testing.assert_array_equal(figure.data[0].customdata, points[..., 2])
        assert figure.layout.paper_bgcolor == '#FFFFFF'
    np.testing.assert_array_equal(first, truth['p1'])
    np.testing.assert_array_equal(second, truth['p2'])


def test_light_theme_uses_white_and_published_dark_blue():
    config = tomllib.loads((Path(__file__).resolve().parents[1]/'.streamlit/config.toml').read_text())
    assert config['theme']['base'] == 'light'
    assert config['theme']['backgroundColor'] == '#FFFFFF'
    assert config['theme']['primaryColor'] == '#005776'


def test_curved_validation_rejects_crossed_order_and_bad_bounds():
    experiment = make_windshield_experiment('spheres', 5)
    data, settings, truth = experiment['data'], experiment['settings'], experiment['truth']
    with pytest.raises(ValueError):
        validate_ordered_surfaces(truth['p2'], truth['p1'])
    with pytest.raises(ValueError):
        reconstruct_ordered(data, settings['anchors'], f_bounds=(100, 600), g_bounds=(100, 550))


def test_spherical_preset_runs_in_ui_and_keeps_its_solve_when_changing_views():
    from unittest.mock import patch
    root = Path(__file__).resolve().parents[1]
    with patch('app.curved_reconstruction.reconstruct_ordered', wraps=reconstruct_ordered) as fit:
        app = AppTest.from_file(root/'app/main.py', default_timeout=60).run()
        control(app.selectbox, 'Geometría del ejemplo').set_value('Esferas')
        control(app.slider, 'Puntos por eje (impar)').set_value(11)
        button(app, 'Cargar ejemplo sintético').click().run()
        button(app, 'Reconstruir').click().run()
        assert not app.exception
        assert fit.call_count == 1
        result = app.session_state['solved']
        assert np.ptp(result['f']) > 190
        assert result['p1'][..., 2].max() > result['p2'][..., 2].min()
        control(app.radio, 'Vista de cada interfaz').set_value('Mapas 2D').run()
        button(app, 'Preparar STL y reporte').click().run()
        assert not app.exception
        assert fit.call_count == 1
        assert len(app.session_state['stl_downloads'][0]) > 84
