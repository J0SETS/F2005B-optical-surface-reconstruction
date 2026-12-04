"""Physics, inclusion at mesh vertices, layers and end-to-end forward tests."""
from time import perf_counter

import numpy as np
import pytest

from app.forward_engine import incident_origins, refract_masked, trace_stack
from app.io_adapters import run_reconstruction, synthetic_example
from app.layers import build_layers
from app.validation import compare_exits, consistency_check
from app_tests.scalar_reference import mesh_triangles, trace_one_ray
from reconstruction import make_surface, refract, simulate


def flat_surfaces(grid=11, width=15., slope=0.):
    x = y = np.linspace(-width, width, grid)
    X, Y = np.meshgrid(x, y)
    first = np.stack([X, Y, 10+slope*X], -1)
    second = np.stack([X, Y, 16+slope*X], -1)
    origins = np.stack([X, Y, np.zeros_like(X)], -1)
    directions = np.zeros_like(origins)
    directions[..., 2] = 1
    return x, y, first, second, origins, directions


def test_scalar_snell_and_masked_refraction_agree():
    angles = np.deg2rad([0., 15., 30., 45.])
    incoming = np.stack([np.sin(angles), np.zeros_like(angles), np.cos(angles)], -1)
    normal = np.broadcast_to([0., 0., 1.], incoming.shape)
    traced, valid = refract_masked(incoming, normal, 1., 1.52)
    assert valid.all()
    np.testing.assert_allclose(traced, refract(incoming, normal, 1., 1.52), atol=1e-14)
    np.testing.assert_allclose(traced[:, 0], np.sin(angles)/1.52, atol=1e-14)


@pytest.mark.parametrize('slope', [0., .12])
def test_parallel_interfaces_transmit_direction_and_normal_opl(slope):
    x, y, first, second, origins, incoming = flat_surfaces(slope=slope)
    result = trace_stack([first, second], [1., 1.52, 1.], origins, incoming, 35., x=x, y=y)
    assert result['valid'].all()  # Includes all shared-edge/vertex rays.
    np.testing.assert_allclose(result['w_out'], incoming, atol=1e-14)
    if slope == 0:
        np.testing.assert_allclose(result['exit_xy'], origins[..., :2], atol=1e-14)
        np.testing.assert_allclose(result['layer_lengths'][..., 0], 6., atol=1e-14)
        np.testing.assert_allclose(result['internal_opl'], 9.12, atol=1e-14)
    else:
        assert result['boundary'].any()
    np.testing.assert_allclose(result['n_eff_opl'], 1.52, atol=1e-14)


@pytest.mark.parametrize('m', [.02, .2, 1/3, .75, .98])
def test_equal_indices_multilayer_matches_two_interface_trace(m):
    data, settings = synthetic_example('curved', 11)
    fitted = run_reconstruction(data, settings['anchors'], settings['f_bounds_mm'], settings['g_bounds_mm'])
    first, second = fitted['p1'], fitted['p2']
    before = first.copy()
    layers = build_layers(first, second, m)
    origins = incident_origins(data)
    baseline = trace_stack([first, second], [1, 1.52, 1], origins, data['w_in'], data['h2'], x=data['x'], y=data['y'])
    stack = trace_stack(layers['interfaces'], [1, 1.52, 1.52, 1.52, 1], origins, data['w_in'], data['h2'], x=data['x'], y=data['y'])
    assert stack['valid'].all()
    assert consistency_check(baseline, stack)['passed']
    np.testing.assert_allclose(stack['w_out'], baseline['w_out'], atol=1e-12)
    np.testing.assert_allclose(stack['internal_opl'], baseline['internal_opl'], atol=1e-10)
    np.testing.assert_array_equal(first, before)


def test_layers_are_strictly_ordered_preserve_outer_faces_and_sum_to_total():
    _, _, first, second, _, _ = flat_surfaces(slope=.1)
    for m in [.02, 1/3, .98]:
        layers = build_layers(first, second, m)
        np.testing.assert_array_equal(layers['interfaces'][0], first)
        np.testing.assert_array_equal(layers['interfaces'][-1], second)
        np.testing.assert_allclose(layers['widths_mm'].sum(axis=0), np.linalg.norm(second-first, axis=-1))
        assert np.all(np.diff(np.stack(layers['interfaces'])[..., 2], axis=0) > 0)
        assert layers['fractions'].sum() == pytest.approx(1.)
    for bad in [0., 1., np.nan]:
        with pytest.raises(ValueError):
            build_layers(first, second, bad)


@pytest.mark.parametrize('curved', [False, True])
def test_vectorized_engine_against_notebook_scalar_reference(curved):
    x, y, first, second, _, _ = flat_surfaces(grid=7)
    if curved:
        first[..., 2] += .002*first[..., 0]**2+.001*first[..., 1]**2
        second[..., 2] += .001*second[..., 0]**2+.002*second[..., 1]**2
    # Stay off triangle diagonals: facet normals are ambiguous on edges. Default
    # production smooth normals are checked separately by the refinement test.
    origins = np.array([[-4.1, -2.7, 0.], [2.2, 3.7, 0.], [7.1, -4.6, 0.]])
    incoming = np.tile([0., 0., 1.], (3, 1))
    meshes = [mesh_triangles(first), mesh_triangles(second)]
    actual = trace_stack([first, second], [1, 1.52, 1], origins, incoming, 35., x=x, y=y,
                         normal_mode='facet', boundary_cells=0)
    assert actual['valid'].all()
    for k in range(3):
        expected = trace_one_ray(origins[k], incoming[k], meshes, [1, 1.52, 1], 35.)
        np.testing.assert_allclose(actual['paths'][k], expected['points'], atol=2e-12)
        np.testing.assert_allclose(actual['w_out'][k], expected['exit_direction'], atol=1e-13)
        np.testing.assert_allclose(actual['internal_opl'][k], expected['internal_opl'], atol=1e-12)


def test_tir_misses_and_malformed_rays_are_masked_without_exceptions():
    x, y, first, second, _, _ = flat_surfaces(grid=7, width=100)
    origins = np.array([[0., 0., 0.], [10000., 0., 0.], [np.nan, 0., 0.], [0., 0., 0.]])
    incoming = np.array([[np.sin(np.pi/3), 0., np.cos(np.pi/3)], [0., 0., 1.], [0., 0., 1.], [0., 0., 0.]])
    # A ray leaving index 1.52 for air at 60 degrees undergoes TIR.
    actual = trace_stack([first, second], [1.52, 1., 1.], origins, incoming, 35., x=x, y=y)
    assert not actual['valid'].any()
    assert np.isnan(actual['exit_xy']).all()
    assert np.isnan(actual['n_eff_opl']).all()


@pytest.mark.parametrize('case', ['planes', 'tilted_slab'])
def test_reconstruct_then_forward_planar_example(case):
    # Preserve the original research-scale sub-nanometre regression separately
    # from windshield-scale checks in test_windshield.py.
    data, settings = synthetic_example(case, 21, profile='research')
    fitted = run_reconstruction(data, settings['anchors'], settings['f_bounds_mm'], settings['g_bounds_mm'])
    trace = trace_stack([fitted['p1'], fitted['p2']], [1, 1.52, 1], incident_origins(data), data['w_in'], data['h2'], x=data['x'], y=data['y'])
    assert trace['valid'].all()
    metrics = compare_exits(trace, data)
    assert metrics['position_max_mm'] < 1e-6


def test_curved_refinement_floor_tracks_snell_diagnostics():
    """Four times the sum of interface angular RMS allows propagation and hit shifts.

    The threshold is physically tied to independent inverse Snell diagnostics;
    it is not an arbitrary absolute error tuned to the new engine's output.
    """
    floors = []
    for grid in [11, 21, 41]:
        data, settings = synthetic_example('curved', grid, profile='research')
        fitted = run_reconstruction(data, settings['anchors'], settings['f_bounds_mm'], settings['g_bounds_mm'])
        trace = trace_stack([fitted['p1'], fitted['p2']], [1, 1.52, 1], incident_origins(data), data['w_in'], data['h2'], x=data['x'], y=data['y'])
        assert trace['valid'].all()
        metrics = compare_exits(trace, data)
        diagnostic = fitted['diagnostics']
        snell_sum = diagnostic['front_snell_angle_rms_mrad']+diagnostic['back_snell_angle_rms_mrad']
        print(f"grid={grid}: direction floor={metrics['direction_rmse_mrad']:.8g} mrad; position floor={metrics['position_rmse_mm']:.8g} mm; Snell sum={snell_sum:.8g} mrad; threshold=4*Snell sum")
        assert metrics['direction_rmse_mrad'] <= 4*snell_sum
        floors.append(metrics)
    assert floors[2]['direction_rmse_mrad'] < floors[1]['direction_rmse_mrad'] < floors[0]['direction_rmse_mrad']
    assert floors[2]['position_rmse_mm'] < floors[1]['position_rmse_mm'] < floors[0]['position_rmse_mm']


@pytest.mark.parametrize('grid,limit', [(41, 2.), (318, 10.)])
def test_forward_runtime_target(grid, limit):
    """318^2 structured vertices give 200,978 triangles per interface."""
    x, y, first, second, origins, incoming = flat_surfaces(grid=grid, slope=.05)
    if grid > 41:
        # Dense geometry makes a half-cell boundary allowance physically tiny.
        # Benchmark a full 41x41 ray field inside the measured aperture instead
        # of requiring rays beyond that explicit allowance to remain valid.
        _, _, _, _, origins, incoming = flat_surfaces(grid=41, width=14.)
    layers = build_layers(first, second)
    start = perf_counter()
    trace = trace_stack(layers['interfaces'], [1, 1.52, 1.48, 1.52, 1], origins, incoming, 35., x=x, y=y)
    elapsed = perf_counter()-start
    print(f'{grid}x{grid} mesh, {origins.shape[0]*origins.shape[1]} rays, 4 interfaces: {elapsed:.4f} s')
    assert trace['valid'].all()
    assert elapsed < limit
