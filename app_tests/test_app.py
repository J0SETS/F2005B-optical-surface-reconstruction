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
        control(app.slider, 'Puntos por eje (impar)').set_value(11)
        button(app, 'Cargar ejemplo sintético').click().run()
        assert not app.exception
        fit.assert_not_called()
        button(app, 'Reconstruir').click().run()
        assert not app.exception
        assert fit.call_count == 1
        solved = app.session_state['solved']
        assert 'optimizer' not in solved
        # The second chart, directly after the 3D reconstruction, is the 2D map.
        heatmap_spec = json.loads(app.get('plotly_chart')[1].proto.spec)
        assert heatmap_spec['data'][0]['type'] == 'heatmap'
        assert heatmap_spec['layout']['title']['text'] == 'Mapa de alturas entre superficies: g − f'
        views = [json.loads(chart.proto.spec) for chart in app.get('plotly_chart')[2:4]]
        assert len(views) == 2
        assert all(view['data'][0]['type'] == 'surface' for view in views)
        assert 'Frontal' in views[0]['layout']['title']['text']
        assert 'Posterior' in views[1]['layout']['title']['text']
        control(app.radio, 'Vista de cada interfaz').set_value('Mapas 2D').run()
        assert all(json.loads(chart.proto.spec)['data'][0]['type'] == 'heatmap'
                   for chart in app.get('plotly_chart')[2:4])
        control(app.slider, 'Fracción de la capa central').set_value(.6).run()
        control(app.number_input, 'Índice de la capa central').set_value(1.48).run()
        control(app.slider, 'Número de rayos reconstruidos').set_value(10).run()
        control(app.slider, 'Exageración Z').set_value(2.).run()
        button(app, 'Preparar STL y reporte').click().run()
        assert not app.exception
        assert fit.call_count == 1
        np.testing.assert_array_equal(app.session_state['solved']['p1'], solved['p1'])
        assert len(app.session_state['stl_downloads'][0]) > 84
        assert any('Consistencia con índices iguales' in element.value for element in app.success)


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
        assert control(app.number_input, 'Altura frontal conocida f (mm)').value is None
        assert control(app.number_input, 'Cota inferior f (mm)').value is None
        button(app, 'Reconstruir').click().run()
        assert not app.exception
        fit.assert_not_called()
        assert any('No se pudo reconstruir' in error.value for error in app.error)


@pytest.mark.parametrize('exception', [ValueError('bad reference'), RuntimeError('no convergence')])
def test_ui_frames_inverse_exceptions_in_spanish(exception):
    with patch('app.io_adapters.reconstruct', side_effect=exception):
        app = AppTest.from_file(ROOT/'app/main.py', default_timeout=30).run()
        control(app.slider, 'Puntos por eje (impar)').set_value(5)
        button(app, 'Cargar ejemplo sintético').click().run()
        button(app, 'Reconstruir').click().run()
        assert not app.exception
        assert any('No se pudo reconstruir' in error.value for error in app.error)
        assert 'solved' not in app.session_state
