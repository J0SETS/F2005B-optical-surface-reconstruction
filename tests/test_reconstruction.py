"""Physics and numerical regression tests; run with python -m unittest discover -s tests -v."""
import tempfile
import unittest
from pathlib import Path

import numpy as np

from demo import demo_surfaces, compare_parallel_noise
from reconstruction import (make_anchors, prepare_system, make_ray_data, derivative_1d, reconstruct,
                            refract, simulate, surface_errors, save_ray_data, load_ray_data,
                            paper_rhs, inspect_reconstruction, pde_energy)
from reconstruction import surface_height, surface_normal


class ReconstructionTests(unittest.TestCase):
    """Check known physical outcomes, discretization convergence, and data contracts."""

    def solve(self, data, anchors):
        """Use the same conservative height brackets for all synthetic samples."""
        return reconstruct(data, anchors, f_bounds=(5, 13), g_bounds=(13.5, 23))

    def test_uniform_normal_thickness(self):
        """The back surface passes through every point P+6*N on the front."""
        x,y = np.meshgrid(np.linspace(-15,15,15),np.linspace(-15,15,15))
        for case in ('spheres','paraboloids'):
            front,back = demo_surfaces(case)
            points = np.stack([x,y,surface_height(front,x,y)],axis=-1)
            normals = surface_normal(front,x,y)
            offset = points+6*normals
            np.testing.assert_allclose(np.linalg.norm(offset-points,axis=-1),6,atol=1e-12)
            np.testing.assert_allclose(offset[...,2],surface_height(back,offset[...,0],offset[...,1]),atol=1e-10)
            np.testing.assert_allclose(surface_normal(back,offset[...,0],offset[...,1]),normals,atol=1e-10)

    def test_new_surface_geometry_and_normals(self):
        """Check true intersections, analytic slopes and parallel-slab transmission."""
        for case in ('spheres', 'paraboloids', 'tilted_slab', 'freeform'):
            front, back = demo_surfaces(case)
            data, anchors, truth = simulate(front, back, grid_size=13)
            for surface, points in ((front, truth['p1']), (back, truth['p2'])):
                x, y = points[..., 0], points[..., 1]
                np.testing.assert_allclose(points[..., 2], surface_height(surface, x, y), atol=2e-11)
                step = 1e-5
                normal = surface_normal(surface, x, y)
                numeric_x = (surface_height(surface,x+step,y)-surface_height(surface,x-step,y))/(2*step)
                numeric_y = (surface_height(surface,x,y+step)-surface_height(surface,x,y-step))/(2*step)
                np.testing.assert_allclose(-normal[...,0]/normal[...,2], numeric_x, atol=2e-9)
                np.testing.assert_allclose(-normal[...,1]/normal[...,2], numeric_y, atol=2e-9)
            if case == 'tilted_slab':
                np.testing.assert_allclose(data['w_out'], data['w_in'], atol=1e-14)

    def test_parallel_slab_noise_comparison(self):
        """A clean horizontal slab is flat; Gaussian observations create false structure."""
        comparison = compare_parallel_noise()
        runs = comparison['experiments']
        clean = runs['Clean']
        noisy = runs['Combined']
        np.testing.assert_allclose(clean['truth']['w_out'], clean['measurements']['w_in'], atol=1e-14)
        np.testing.assert_allclose(clean['reconstruction']['f'], 10, atol=1e-8)
        np.testing.assert_allclose(clean['reconstruction']['g'], 16, atol=1e-8)
        position_error = noisy['measurements']['exit_xy'] - noisy['truth']['screen'][..., :2]
        self.assertLess(abs(position_error.mean()), .0003)
        self.assertTrue(.0017 < position_error.std() < .0023)
        self.assertGreater(noisy['metrics']['front_height_rmse_mm'], 1e-6)
        np.testing.assert_array_equal(noisy['anchors']['f'], 10)
        np.testing.assert_array_equal(noisy['anchors']['g'], 16)

    def test_matches_original_implementation(self):
        """Compare every recovered height/point with saved pre-refactor outputs."""
        folder = Path(__file__).parent / 'fixtures'
        cases = [('curved', {}), ('planes', {}),
                 ('curved_noisy', {'spot_noise_mm': .002, 'direction_noise_rad': .00002})]
        for name, noise in cases:
            with self.subTest(case=name):
                surfaces = demo_surfaces('planes' if name == 'planes' else 'curved')
                # Preserve the original source only for the historical fixtures.
                X, Y = np.meshgrid(np.linspace(-10, 10, 21), np.linspace(-10, 10, 21))
                legacy_directions = np.stack([.08+.002*X, -.04+.001*Y, np.ones_like(X)], axis=-1)
                data, anchors, _ = simulate(*surfaces, incident_directions=legacy_directions, **noise)
                recovered = self.solve(data, anchors)
                with np.load(folder / (name + '.npz'), allow_pickle=False) as baseline:
                    for key in ('f', 'g', 'p1', 'p2'):
                        np.testing.assert_allclose(recovered[key], baseline[key], rtol=0, atol=1e-8)

    def test_functions_leave_inputs_unchanged_and_expose_loss(self):
        """Numerical functions must not mutate input data and report the actual loss."""
        front, back = demo_surfaces()
        data, anchors, _ = simulate(front, back, grid_size=9)
        before = {key: value.copy() if isinstance(value, np.ndarray) else value
                  for key, value in data.items()}
        anchors_before = anchors.copy()
        recovered = self.solve(data, anchors)
        report = inspect_reconstruction(data, recovered, front, back)
        for key in before:
            np.testing.assert_array_equal(data[key], before[key])
        self.assertEqual(anchors, anchors_before)
        self.assertAlmostEqual(report['energy'], recovered['diagnostics']['energy'], places=20)
        self.assertEqual(report['residual_maps']['fx'].shape, (9, 9))
        self.assertEqual(report['internal_directions'].shape, (9, 9, 3))
        np.testing.assert_allclose(np.linalg.norm(report['internal_directions'], axis=-1), 1)
        real_report = inspect_reconstruction(data, recovered)
        self.assertNotIn('height_errors_mm', real_report)

    def test_nonuniform_quadratic_derivative(self):
        """A three-point derivative must differentiate quadratics exactly, including edges."""
        x = np.array([-3., -1.1, 0., .7, 2.5])
        np.testing.assert_allclose(derivative_1d(x) @ (2*x*x-3*x+4), 4*x-3, atol=1e-13)

    def test_snell_angle_and_total_internal_reflection(self):
        """Compare vector refraction to scalar Snell's law at 30 degrees."""
        theta = np.deg2rad(30)
        direction = np.array([np.sin(theta), 0., np.cos(theta)])
        outgoing = refract(direction, [0., 0., 1.], 1., 1.52)
        self.assertAlmostEqual(outgoing[0], np.sin(theta)/1.52, places=14)
        np.testing.assert_allclose(refract(outgoing, [0, 0, 1], 1.52, 1), direction, atol=1e-14)
        with self.assertRaisesRegex(ValueError, 'Total internal reflection'):
            refract([np.sin(np.deg2rad(60)), 0, .5], [0, 0, 1], 1.52, 1)

    def test_demo_sources_parallel_to_z(self):
        """Every demo ray must start along +Z, including noisy experiments."""
        for case in ('planes', 'curved', 'eccentric'):
            data, _, _ = simulate(*demo_surfaces(case), grid_size=9,
                                   direction_noise_rad=2e-5)
            np.testing.assert_array_equal(data['w_in'][..., :2], 0)
            np.testing.assert_array_equal(data['w_in'][..., 2], 1)

    def test_two_tilted_planes(self):
        """Both interface tilts and positions must be recovered without fitting plane coefficients."""
        front, back = demo_surfaces('planes')
        data, anchors, _ = simulate(front, back, grid_size=13)
        result = self.solve(data, anchors)
        metrics = surface_errors(result, front, back)
        self.assertLess(max(metrics.values()), 2e-7)
        self.assertEqual(result['f'][anchors['row'], anchors['col']], anchors['f'])
        self.assertEqual(result['g'][anchors['row'], anchors['col']], anchors['g'])
        self.assertEqual(result['diagnostics']['active_bounds'], 0)

    def test_curved_grid_refinement(self):
        """Halving spacing should reduce second-order discretization error by roughly four."""
        front, back = demo_surfaces('curved')
        errors = []
        for grid in [11, 21]:
            data, anchors, _ = simulate(front, back, grid_size=grid)
            result = self.solve(data, anchors)
            metrics = surface_errors(result, front, back)
            errors.append(metrics['front_height_rmse_mm']+metrics['back_height_rmse_mm'])
        self.assertLess(errors[1], .4*errors[0])
        self.assertLess(errors[1], 2e-5)

    def test_normal_incidence_cannot_identify_slab_heights(self):
        """Identical measured rays admit multiple parallel slabs: anchors carry real information."""
        x = y = np.linspace(-3, 3, 5)
        xy = np.stack(np.meshgrid(x, y), axis=-1)
        w = np.broadcast_to([0., 0., 1.], (5, 5, 3)).copy()
        data = make_ray_data(x, y, w, xy, w)
        for f, g in [(9., 16.), (11., 19.)]:
            result = self.solve(data, make_anchors(2, 2, f, g))
            np.testing.assert_allclose(result['f'], f, atol=1e-12)
            np.testing.assert_allclose(result['g'], g, atol=1e-12)
            self.assertLess(result['diagnostics']['energy'], 1e-25)

    def test_nonzero_entrance_plane(self):
        """Translating the coordinate origin must preserve the paper's RHS (f-h1 matters)."""
        front, back = demo_surfaces()
        data, anchors, truth = simulate(front, back, grid_size=9)
        f, g = truth['p1'][..., 2], truth['p2'][..., 2]
        original = paper_rhs(prepare_system(data), f, g)
        shifted = make_ray_data(data['x'], data['y'], data['w_in'], data['exit_xy'], data['w_out'], h1=4, h2=39)
        translated = paper_rhs(prepare_system(shifted), f+4, g+4)
        np.testing.assert_allclose(original, translated, atol=3e-15)

    def test_measurement_noise(self):
        """A seeded 2-micron spot-noise example remains usable but cannot fit data exactly."""
        front, back = demo_surfaces()
        data, anchors, _ = simulate(front, back, grid_size=13, spot_noise_mm=.002,
                                     direction_noise_rad=2e-5)
        result = self.solve(data, anchors)
        metrics = surface_errors(result, front, back)
        self.assertGreater(result['diagnostics']['energy'], 1e-9)
        self.assertLess(metrics['front_height_rmse_mm'], .02)
        self.assertLess(metrics['back_height_rmse_mm'], .02)

    def test_measurement_roundtrip_and_bad_input(self):
        """Export/import must preserve external data; malformed measurements fail explicitly."""
        data, anchors, _ = simulate(*demo_surfaces(), grid_size=7)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/'data.npz'
            save_ray_data(data, path)
            loaded = load_ray_data(path)
            np.testing.assert_array_equal(loaded['exit_xy'], data['exit_xy'])
            self.assertEqual(loaded['n2'], 1.52)
        with self.assertRaisesRegex(ValueError, 'disjoint'):
            reconstruct(data, anchors, f_bounds=(5, 18), g_bounds=(13, 23))
        with self.assertRaisesRegex(ValueError, 'increasing'):
            make_ray_data(data['x'][::-1], data['y'], data['w_in'], data['exit_xy'], data['w_out'])
        with self.assertRaisesRegex(ValueError, 'positive z'):
            make_ray_data(data['x'], data['y'], -data['w_in'], data['exit_xy'], data['w_out'])


if __name__ == '__main__':
    unittest.main()
