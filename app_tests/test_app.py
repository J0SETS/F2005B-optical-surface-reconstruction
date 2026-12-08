"""Upload adapters, CAD downloads, UI failures and explicit-only inverse execution."""
from io import BytesIO
import json
from pathlib import Path
import struct
from unittest.mock import patch

import numpy as np
import pytest
from streamlit.testing.v1 import AppTest

from app.export import stl_downloads
from app.io_adapters import (ray_data_bytes, read_csv_upload, read_npz_upload,
                             run_reconstruction, synthetic_example, validate_reference)
from app.validation import compare_exits, consistency_check
from app.viz import geometry_figure, height_difference_heatmap, reconstruction_paths
from reconstruction import reconstruct
from reconstruction_to_stl import mesh_report

ROOT = Path(__file__).resolve().parents[1]


def test_upload_adapters_and_missing_reference_form_inputs():
    example = ROOT/'examples/displacements'
    contents = (example/'measurements.csv').read_bytes()
    calibration = json.loads((example/'calibration.json').read_text())
    del calibration['anchors']
    del calibration['f_bounds_mm']
    del calibration['g_bounds_mm']
    data, settings = read_csv_upload(contents, json.dumps(calibration).encode())
    assert 'anchors' not in settings
    assert data['w_in'].shape == (21, 21, 3)
    reloaded, empty_settings = read_npz_upload(ray_data_bytes(data))
    assert empty_settings == {}
    np.testing.assert_array_equal(reloaded['exit_xy'], data['exit_xy'])


def test_anchor_validation_before_fit_and_no_optimizer_in_result():
    data, settings = synthetic_example('planes', 5)
    with patch('app.io_adapters.reconstruct') as fit:
        with pytest.raises(ValueError):
            run_reconstruction(data, settings['anchors'], (10., 11.), (12., 13.))
        fit.assert_not_called()
    result = run_reconstruction(data, settings['anchors'], settings['f_bounds_mm'], settings['g_bounds_mm'])
    assert 'optimizer' not in result
    assert set(result) == {'p1', 'p2', 'f', 'g', 'diagnostics'}


def test_stl_download_bytes_decode_to_positive_watertight_solid():
    data, settings = synthetic_example('planes', 7)
    result = run_reconstruction(data, settings['anchors'], settings['f_bounds_mm'], settings['g_bounds_mm'])
    binary, report_bytes = stl_downloads(result['p1'], result['p2'])
    report = json.loads(report_bytes)
    assert report['watertight'] and report['volume_mm3'] > 0
    assert report['units'] == 'mm'
    count, = struct.unpack_from('<I', binary, 80)
    assert len(binary) == 84+50*count
    triangles = np.array([struct.unpack_from('<12fH', binary, 84+50*i)[3:12] for i in range(count)]).reshape(-1, 3, 3)
    vertices, face_ids = np.unique(triangles.reshape(-1, 3), axis=0, return_inverse=True)
    decoded = mesh_report(vertices, face_ids.reshape(-1, 3))
    assert decoded['watertight'] and decoded['consistent_winding']
    assert decoded['volume_mm3'] == pytest.approx(report['volume_mm3'])


def test_plots_do_not_need_surface_truth_and_preserve_measured_segments():
    data, settings = synthetic_example('planes', 5)
    result = run_reconstruction(data, settings['anchors'], settings['f_bounds_mm'], settings['g_bounds_mm'])
    paths = reconstruction_paths(data, result)
    np.testing.assert_array_equal(paths[..., -1, :2], data['exit_xy'])
    np.testing.assert_allclose(np.cross(paths[..., -1, :]-paths[..., -2, :], data['w_out']), 0, atol=1e-12)
    figure = geometry_figure([result['p1'], result['p2']], paths, 10)
    assert len(figure.data) == 5
    assert figure.layout.scene.zaxis.title.text == 'Z (mm)'


def test_all_invalid_metrics_and_consistency_do_not_claim_success():
    trace = dict(valid=np.zeros((2, 2), bool), exit_xy=np.full((2, 2, 2), np.nan), w_out=np.full((2, 2, 3), np.nan))
    assert compare_exits(trace, trace)['position_rmse_mm'] is None
    assert not consistency_check(trace, trace)['passed']


def test_height_heatmap_is_axial_difference_on_the_entrance_grid():
    data = dict(x=np.array([-750., 0., 750.]), y=np.array([-500., 0., 500.]))
    front = np.arange(9, dtype=float).reshape(3, 3)+300.
    difference = np.array([[6.1, 6.2, 6.3], [6.4, 6.5, 6.6], [6.7, 6.8, 6.9]])
    result = dict(f=front, g=front+difference)
    figure = height_difference_heatmap(data, result)
    assert len(figure.data) == 1 and figure.data[0].type == 'heatmap'
    np.testing.assert_allclose(figure.data[0].z, difference, atol=1e-13)
    np.testing.assert_array_equal(figure.data[0].x, data['x'])
    np.testing.assert_array_equal(figure.data[0].y, data['y'])
    assert figure.data[0].colorbar.title.text == 'g − f (mm)'
    assert figure.layout.yaxis.scaleanchor == 'x'


def button(app, label):
    return next(element for element in app.button if element.label == label)


def control(elements, label):
    return next(element for element in elements if element.label == label)


def test_ui_reconstructs_once_and_forward_controls_reuse_stored_result():
    with patch('app.io_adapters.reconstruct', wraps=reconstruct) as fit:
        app = AppTest.from_file(ROOT/'app/main.py', default_timeout=30).run()
        assert not app.exception
        control(app.slider, 'Points per axis (odd)').set_value(11)
        button(app, 'Load synthetic example').click().run()
        assert not app.exception
        fit.assert_not_called()
        button(app, 'Reconstruct').click().run()
        assert not app.exception
        assert fit.call_count == 1
        solved = app.session_state['solved']
        assert 'optimizer' not in solved
        # The second chart, directly after the 3D reconstruction, is the 2D map.
        heatmap_spec = json.loads(app.get('plotly_chart')[1].proto.spec)
        assert heatmap_spec['data'][0]['type'] == 'heatmap'
        assert heatmap_spec['layout']['title']['text'] == 'Height difference between surfaces: g − f'
        views = [json.loads(chart.proto.spec) for chart in app.get('plotly_chart')[2:4]]
        assert len(views) == 2
        assert all(view['data'][0]['type'] == 'surface' for view in views)
        assert 'Front' in views[0]['layout']['title']['text']
        assert 'Back' in views[1]['layout']['title']['text']
        control(app.radio, 'Interface view').set_value('2D maps').run()
        assert all(json.loads(chart.proto.spec)['data'][0]['type'] == 'heatmap'
                   for chart in app.get('plotly_chart')[2:4])
        control(app.slider, 'Middle layer fraction').set_value(.6).run()
        control(app.number_input, 'Middle layer refractive index').set_value(1.48).run()
        control(app.slider, 'Number of reconstructed rays').set_value(10).run()
        control(app.slider, 'Z exaggeration').set_value(2.).run()
        button(app, 'Prepare STL and report').click().run()
        assert not app.exception
        assert fit.call_count == 1
        np.testing.assert_array_equal(app.session_state['solved']['p1'], solved['p1'])
        assert len(app.session_state['stl_downloads'][0]) > 84
        assert any('Equal-index consistency' in element.value for element in app.success)


def test_index_sweep_compares_multilayer_with_baseline():
    """Use the noisy CSV so the baseline and measured rays differ measurably."""
    from app.forward_engine import incident_origins, trace_stack
    from app.layers import build_layers

    example = ROOT/'examples/curved_noisy'
    data, settings = read_csv_upload(
        (example/'desplazamientos_curve_noisy.csv').read_bytes(),
        (example/'calibracion.json').read_bytes())
    app = AppTest.from_file(ROOT/'app/main.py', default_timeout=60)
    app.session_state['input_data'] = data
    app.session_state['input_settings'] = settings
    app.session_state['input_label'] = 'Noisy CSV'
    app.session_state['input_version'] = 1
    app.run()
    button(app, 'Reconstruct').click().run()
    assert not app.exception
    control(app.checkbox, 'Show middle-index sweep').check().run()
    control(app.number_input, 'Maximum middle index').set_value(1.64).run()
    assert not app.exception

    sweep = app.dataframe[-1].value
    np.testing.assert_allclose(sweep['Middle index'], np.linspace(1.4, 1.64, 9))
    center = sweep.iloc[4]
    assert center['Middle index'] == pytest.approx(1.52)
    assert center['Position RMSE (mm)'] < 1e-8
    assert center['Direction RMSE (mrad)'] < 1e-6
    assert center['Valid rays'] == 441

    solved = app.session_state['solved']
    origins = incident_origins(data)
    baseline = trace_stack([solved['p1'], solved['p2']], [data['n1'], data['n2'], data['n3']],
                           origins, data['w_in'], data['h2'], x=data['x'], y=data['y'])
    layers = build_layers(solved['p1'], solved['p2'], 1/3)
    trial = trace_stack(layers['interfaces'], [data['n1'], data['n2'], 1.4, data['n2'], data['n3']],
                        origins, data['w_in'], data['h2'], x=data['x'], y=data['y'])
    expected = compare_exits(trial, baseline)
    measured = compare_exits(trial, data)
    assert sweep.iloc[0]['Position RMSE (mm)'] == pytest.approx(expected['position_rmse_mm'])
    assert abs(sweep.iloc[0]['Position RMSE (mm)'] - measured['position_rmse_mm']) > 0.01
    chart = json.loads(app.get('plotly_chart')[-1].proto.spec)
    assert 'baseline' in chart['layout']['title']['text']


def test_ui_missing_references_shows_empty_form_and_does_not_fit():
    data, _ = synthetic_example('planes', 5)
    with patch('app.io_adapters.reconstruct') as fit:
        app = AppTest.from_file(ROOT/'app/main.py', default_timeout=30)
        app.session_state['input_data'] = data
        app.session_state['input_settings'] = {}
        app.session_state['input_label'] = 'NPZ without references'
        app.session_state['input_version'] = 1
        app.run()
        assert not app.exception
        assert control(app.number_input, 'Known front height f (mm)').value is None
        assert control(app.number_input, 'Lower f bound (mm)').value is None
        button(app, 'Reconstruct').click().run()
        assert not app.exception
        fit.assert_not_called()
        assert any('Could not reconstruct' in error.value for error in app.error)


@pytest.mark.parametrize('exception', [ValueError('bad reference'), RuntimeError('no convergence')])
def test_ui_frames_inverse_exceptions_in_english(exception):
    with patch('app.io_adapters.reconstruct', side_effect=exception):
        app = AppTest.from_file(ROOT/'app/main.py', default_timeout=30).run()
        control(app.slider, 'Points per axis (odd)').set_value(5)
        button(app, 'Load synthetic example').click().run()
        button(app, 'Reconstruct').click().run()
        assert not app.exception
        assert any('Could not reconstruct' in error.value for error in app.error)
        assert 'solved' not in app.session_state
