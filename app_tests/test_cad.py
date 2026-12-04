"""STEP round trips, explicit registration, exact CAD ray tests and CAD UI."""
import json
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import numpy as np
import pytest
from streamlit.testing.v1 import AppTest

from app.cad_to_mesh import (read_step_bytes, register_records, registration_matrix,
                             select_interfaces)
from app.export import step_downloads, stl_downloads
from app.forward_engine import trace_stack
from app.io_adapters import run_reconstruction, synthetic_example
from app.triangle_engine import intersect_triangles, prepare_triangles
from app_tests.scalar_reference import mesh_triangles, trace_one_ray
from app_tests.test_app import button, control
from app_tests.test_forward import flat_surfaces
from reconstruction import reconstruct

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def step_box(tmp_path):
    cq = pytest.importorskip('cadquery')
    path = tmp_path/'box.step'
    shape = cq.Workplane('XY').box(30, 30, 6).translate((0, 0, 13))
    cq.exporters.export(shape, str(path))
    return path.read_bytes()


def test_step_import_filters_faces_without_assumed_shell_ids(step_box):
    records = read_step_bytes(step_box, area_min=500, tolerance=.05)
    assert len(records) == 2
    assert [record['centroid_mm'][2] for record in records] == pytest.approx([10., 16.])
    assert all(record['triangles'].shape[1:] == (3, 3) for record in records)
    assert all(record['area_mm2'] == pytest.approx(900.) for record in records)
    shells = read_step_bytes(step_box, group_by='shell')
    assert len(shells) == 1
    assert shells[0]['id'] == 'shell_0'
    with pytest.raises(ValueError):
        read_step_bytes(step_box, area_min=1e9)
    with pytest.raises(ValueError):
        read_step_bytes(b'not a STEP document')


def test_registration_is_explicit_reproducible_and_does_not_mutate(step_box):
    records = read_step_bytes(step_box, area_min=500)
    before = records[0]['triangles'].copy()
    registered, matrix = register_records(records, 'cm', (1., 2., 3.), (0., 0., 90.))
    point = before[0, 0]
    expected = np.array([-10*point[1]+1, 10*point[0]+2, 10*point[2]+3])
    np.testing.assert_allclose(registered[0]['triangles'][0, 0], expected, atol=1e-12)
    np.testing.assert_array_equal(records[0]['triangles'], before)
    assert registered[0]['area_mm2'] == pytest.approx(90000)
    np.testing.assert_allclose(matrix, registration_matrix('cm', (1., 2., 3.), (0., 0., 90.)))
    chosen = select_interfaces(registered, [registered[1]['id'], registered[0]['id']])
    assert chosen[0]['id'] == registered[1]['id']  # Never silently reorder user input.
    for invalid in [[records[0]['id']]*2, ['missing', records[0]['id']], []]:
        with pytest.raises(ValueError):
            select_interfaces(records, invalid)


@pytest.mark.parametrize('case', ['planes', 'curved'])
def test_best_effort_step_roundtrip_is_valid_and_matches_stl_volume(case, tmp_path):
    cq = pytest.importorskip('cadquery')
    data, settings = synthetic_example(case, 11)
    result = run_reconstruction(data, settings['anchors'], settings['f_bounds_mm'], settings['g_bounds_mm'])
    contents, report_bytes = step_downloads(result['p1'], result['p2'])
    report = json.loads(report_bytes)
    assert report['valid'] and report['closed']
    assert report['relative_volume_error'] < .005
    path = tmp_path/'roundtrip.step'
    path.write_bytes(contents)
    restored = cq.importers.importStep(str(path)).val()
    assert restored.isValid()
    assert len(restored.Solids()) == 1
    assert restored.Volume() == pytest.approx(report['volume_mm3'], rel=1e-6)


def test_step_export_refuses_volume_mismatch():
    pytest.importorskip('cadquery')
    _, _, first, second, _, _ = flat_surfaces(grid=7)
    # A polynomial surface has an analytic spline integral different from the
    # piecewise-planar STL integral. A deliberately strict tolerance must reject it.
    first[..., 2] += .002*(first[..., 0]**2+first[..., 1]**2)
    with pytest.raises(ValueError, match='relative volume error'):
        step_downloads(first, second, relative_volume_tolerance=1e-10)


def test_triangle_tree_matches_notebook_and_hits_shared_edges():
    _, _, front, back, _, _ = flat_surfaces(grid=11)
    front[..., 2] += .002*front[..., 0]**2
    back[..., 2] += .001*back[..., 1]**2
    triangles = [mesh_triangles(front), mesh_triangles(back)]
    origins = np.array([[0., 0., 0.], [3., 6., 0.], [7.2, -1.8, 0.], [-15., -15., 0.]])
    directions = np.tile([0., 0., 1.], (len(origins), 1))
    first_hits = intersect_triangles(prepare_triangles(triangles[0]), origins, directions)
    assert first_hits[3].all()
    # At interior off-edge rays, facet normals are unambiguous in both oracles.
    actual = trace_stack([dict(triangles=t) for t in triangles], [1, 1.52, 1], origins[2:3], directions[2:3], 35.)
    expected = trace_one_ray(origins[2], directions[2], triangles, [1, 1.52, 1], 35.)
    assert actual['valid'].all()
    np.testing.assert_allclose(actual['paths'][0], expected['points'], atol=1e-11)


def test_triangle_tree_does_not_prune_large_off_center_triangles():
    # The hit is far from the giant triangle's centroid, while many small cells
    # have nearer centers but do not overlap the ray. Nearest-center pruning fails.
    giant = np.array([[-1000., -1000., 10.], [1000., -1000., 10.], [-1000., 1000., 10.]])
    _, _, first, _, _, _ = flat_surfaces(grid=11, width=1)
    first[..., 0] += 500
    triangles = np.concatenate([[giant], mesh_triangles(first)])
    origin = np.array([[-800., -800., 0.]])
    point, _, distance, valid, _ = intersect_triangles(prepare_triangles(triangles), origin, np.array([[0., 0., 1.]]))
    assert valid[0] and distance[0] == pytest.approx(10.)
    np.testing.assert_allclose(point[0], [-800., -800., 10.])


def test_cad_multilayer_masks_missing_and_tir_rays(step_box):
    records = read_step_bytes(step_box, area_min=500)
    origins = np.array([[0., 0., 0.], [1000., 0., 0.]])
    directions = np.tile([0., 0., 1.], (2, 1))
    result = trace_stack(records, [1, 1.52, 1], origins, directions, 35.)
    np.testing.assert_array_equal(result['valid'], [True, False])
    np.testing.assert_allclose(result['n_eff_opl'][0], 1.52)
    tir = trace_stack(records, [1.52, 1., 1.], np.array([[-10., 0., 0.]]), np.array([[.8660254038, 0., .5]]), 35.)
    assert not tir['valid'].any()


def test_cad_tree_200k_triangle_runtime():
    _, _, first, second, _, _ = flat_surfaces(grid=318)
    _, _, _, _, origins, directions = flat_surfaces(grid=41, width=14.)
    interfaces = [dict(triangles=mesh_triangles(first+fraction*(second-first))) for fraction in [0., 1/3, 2/3, 1.]]
    start = perf_counter()
    result = trace_stack(interfaces, [1, 1.52, 1.48, 1.52, 1], origins, directions, 35.)
    elapsed = perf_counter()-start
    print(f'Generic CAD: 200,978 triangles per interface, 1,681 rays, 4 interfaces including BVH build: {elapsed:.3f} s')
    assert result['valid'].all()
    assert elapsed < 10.


def test_optional_cad_ui_assigns_registers_and_traces_without_refitting(step_box):
    # Match the app's new windshield aperture/placement; other STEP parser tests
    # keep the small box fixture to preserve their independent exact expectations.
    cq = pytest.importorskip('cadquery')
    from tempfile import TemporaryDirectory
    with TemporaryDirectory() as folder:
        path = Path(folder)/'windshield.step'
        cq.exporters.export(cq.Workplane('XY').box(1500, 1000, 6.38).translate((0, 0, 303.19)), str(path))
        records = read_step_bytes(path.read_bytes(), area_min=500000)
    with patch('app.io_adapters.reconstruct', wraps=reconstruct) as fit:
        app = AppTest.from_file(ROOT/'app/main.py', default_timeout=60).run()
        control(app.selectbox, 'Geometría del ejemplo').set_value('Curvatura suave')
        control(app.slider, 'Puntos por eje (impar)').set_value(5)
        button(app, 'Cargar ejemplo sintético').click().run()
        button(app, 'Reconstruir').click().run()
        assert not app.exception
        button(app, 'Preparar STEP aproximado').click().run()
        assert not app.exception
        assert len(app.session_state['step_downloads'][0]) > 1000
        app.session_state['cad_records'] = records
        app.session_state['cad_version'] = 1
        control(app.radio, 'Geometría para la validación').set_value('Interfaces CAD STEP').run()
        assert not app.exception
        assert control(app.slider, 'Fracción central CAD (sin correspondencia estructurada)').disabled
        control(app.checkbox, 'Confirmo el orden, las unidades y el registro CAD').check().run()
        control(app.number_input, 'Traslación Z (mm)').set_value(.1).run()
        assert not app.exception
        assert any('Rayos CAD válidos: 25/25' in item.value for item in app.info)
        assert fit.call_count == 1


def test_app_still_works_without_optional_cad():
    with patch('app.cad_to_mesh.cad_available', return_value=False):
        app = AppTest.from_file(ROOT/'app/main.py', default_timeout=60).run()
        control(app.slider, 'Puntos por eje (impar)').set_value(5)
        button(app, 'Cargar ejemplo sintético').click().run()
        button(app, 'Reconstruir').click().run()
        assert not app.exception
        assert not any(item.label == 'Preparar STEP aproximado' for item in app.button)
        button(app, 'Preparar STL y reporte').click().run()
        assert len(app.session_state['stl_downloads'][0]) > 84
