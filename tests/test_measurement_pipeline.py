"""Validate measurement geometry and the exported STL independently of fitting."""
import copy
import json
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest

import numpy as np

from measurements_to_rays import (displacements_to_ray_data, read_displacement_csv,
                                  reconstruct_measurements)
from reconstruction import load_ray_data, surface_errors
from reconstruction_to_stl import (export_reconstruction, mesh_report,
                                   surfaces_to_mesh, write_binary_stl)
from tools.generate_displacement_example import make_example_measurements

ROOT = Path(__file__).resolve().parents[1]


def plane_grids():
    """Two 2 x 2 mm square planes separated by 1 mm; exact volume = 4 mm^3."""
    x, y = np.meshgrid(np.linspace(-1, 1, 3), np.linspace(-1, 1, 3))
    return np.stack([x, y, np.zeros_like(x)], -1), np.stack([x, y, np.ones_like(x)], -1)


def read_binary_triangles(path):
    """Read the public STL binary layout, independently of the exporter dtype."""
    contents = Path(path).read_bytes()
    count, = struct.unpack_from('<I', contents, 80)
    if len(contents) != 84+50*count:
        raise AssertionError('Invalid binary STL record count/size.')
    records = [struct.unpack_from('<12fH', contents, 84+50*i) for i in range(count)]
    normals = np.array([record[:3] for record in records])
    triangles = np.array([record[3:12] for record in records]).reshape(-1, 3, 3)
    return normals, triangles


class MeasurementConversionTests(unittest.TestCase):
    def test_two_screen_geometry_with_oblique_incidence(self):
        """Subtracting an inclined no-object baseline must preserve absolute spots."""
        rows, calibration, _ = make_example_measurements(grid_size=3, spot_sigma_mm=0)
        incoming = np.array([.04, -.02, 1.])
        outgoing = np.array([-.03, .01, 1.])
        expected_spots = np.empty((3, 3, 2))
        for record in rows:
            source = np.array([record['source_x_mm'], record['source_y_mm']])
            q1 = source+np.array([.7, -.3])
            q2 = q1+25*outgoing[:2]
            expected_spots[record['row'], record['col']] = q1
            for name, value in zip(('in_x', 'in_y', 'in_z'), incoming):
                record[name] = value
            for k, (z, q) in enumerate(((35, q1), (60, q2)), 1):
                delta = q-source-z*incoming[:2]
                record[f'screen{k}_dx_mm'], record[f'screen{k}_dy_mm'] = delta
        before = copy.deepcopy((rows, calibration))
        data, settings = displacements_to_ray_data(rows[::-1], calibration)
        self.assertEqual((rows, calibration), before)
        np.testing.assert_allclose(data['exit_xy'], expected_spots, atol=1e-14)
        np.testing.assert_allclose(data['w_in'], np.broadcast_to(incoming/np.linalg.norm(incoming), (3, 3, 3)))
        np.testing.assert_allclose(data['w_out'], np.broadcast_to(outgoing/np.linalg.norm(outgoing), (3, 3, 3)))
        self.assertEqual(settings['anchors']['row'], 1)
        self.assertEqual(settings['anchors']['col'], 1)
        self.assertEqual(data['n2'], 1.52)

    def test_clean_conversion_matches_forward_ray_trace(self):
        rows, calibration, truth = make_example_measurements(grid_size=7, spot_sigma_mm=0)
        from reconstruction import simulate
        expected, _, _ = simulate(truth['front'], truth['back'], grid_size=7, half_width=15)
        data, _ = displacements_to_ray_data(rows, calibration)
        for key in ('x', 'y', 'exit_xy', 'w_in', 'w_out'):
            np.testing.assert_allclose(data[key], expected[key], atol=1e-14)

    def test_invalid_measurements_fail_explicitly(self):
        rows, calibration, _ = make_example_measurements(grid_size=3)
        cases = []
        missing = copy.deepcopy(rows[:-1])
        cases.append((missing, calibration))
        duplicate = copy.deepcopy(rows)
        duplicate[-1]['ray_id'] = duplicate[0]['ray_id']
        cases.append((duplicate, calibration))
        duplicate_grid = copy.deepcopy(rows)
        duplicate_grid[-1].update(row=0, col=0)
        cases.append((duplicate_grid, calibration))
        for key, value in [('screen1_dx_mm', float('nan')), ('row', .5), ('source_x_mm', 123)]:
            invalid = copy.deepcopy(rows)
            invalid[4][key] = value
            cases.append((invalid, calibration))
        for key, value in [('units', 'cm'), ('screen2_z_mm', 35),
                           ('incident_direction', [0, 0, -1]), ('n2', 1)]:
            invalid = copy.deepcopy(calibration)
            invalid[key] = value
            cases.append((rows, invalid))
        unknown = copy.deepcopy(calibration)
        unknown['anchors']['ray_id'] = 'absent'
        cases.append((rows, unknown))
        no_direction = copy.deepcopy(calibration)
        del no_direction['incident_direction']
        cases.append((rows, no_direction))
        for records, config in cases:
            with self.subTest(records=records[0]['ray_id'], calibration=config):
                with self.assertRaises(ValueError):
                    displacements_to_ray_data(records, config)

    def test_csv_requires_both_screens_and_complete_direction_columns(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/'invalid.csv'
            for header in ('ray_id,row,col',
                           'ray_id,row,col,source_x_mm,source_y_mm,screen1_dx_mm,screen1_dy_mm,screen2_dx_mm,screen2_dy_mm,in_x',
                           'ray_id,row,col,source_x_mm,source_y_mm,screen1_dx_mm,screen1_dy_mm,screen2_dx_mm,screen2_dy_mm,row'):
                path.write_text(header+'\n', encoding='utf-8')
                with self.assertRaises(ValueError):
                    read_displacement_csv(path)

    def test_inverse_requires_independent_reference_heights(self):
        rows, config, _ = make_example_measurements(grid_size=3)
        del config['anchors']
        data, settings = displacements_to_ray_data(rows, config)
        with self.assertRaises(ValueError):
            reconstruct_measurements(data, settings)


class STLExportTests(unittest.TestCase):
    def test_closed_plane_solid_and_binary_layout(self):
        front, back = plane_grids()
        original = front.copy()
        vertices, faces = surfaces_to_mesh(front, back)
        np.testing.assert_array_equal(front, original)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/'planes.stl'
            report = write_binary_stl(vertices, faces, path)
            normals, triangles = read_binary_triangles(path)
        self.assertEqual(report['euler_characteristic'], 2)
        self.assertEqual(report['triangles'], 32)
        self.assertAlmostEqual(report['volume_mm3'], 4.)
        self.assertAlmostEqual(report['area_mm2'], 16.)
        np.testing.assert_allclose(np.linalg.norm(normals, axis=1), 1, atol=1e-7)
        cross = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])
        self.assertTrue(np.all(np.einsum('ij,ij->i', normals, cross) > 0))
        # Weld the independently decoded file, then check edge incidence/winding.
        unique, indices = np.unique(triangles.reshape(-1, 3), axis=0, return_inverse=True)
        decoded_report = mesh_report(unique, indices.reshape(-1, 3))
        self.assertAlmostEqual(decoded_report['volume_mm3'], 4.)
        self.assertTrue(decoded_report['watertight'])

    def test_unit_conversion_and_output_metadata(self):
        front, back = plane_grids()
        with tempfile.TemporaryDirectory() as folder:
            source, target = Path(folder)/'surface.npz', Path(folder)/'glass.stl'
            np.savez(source, p1=front, p2=back)
            report = export_reconstruction(source, target, input_unit='cm')
            self.assertAlmostEqual(report['volume_mm3'], 4000)
            self.assertEqual(report['bounding_box_mm'], [[-10., -10., 0.], [10., 10., 10.]])
            metadata = json.loads(target.with_suffix('.stl.json').read_text())
            self.assertEqual(metadata['units'], 'mm')
            self.assertFalse(metadata['self_intersection_certified'])
            np.savez(source, f=front[..., 2], g=back[..., 2])
            with self.assertRaises(ValueError):
                export_reconstruction(source, target)

    def test_invalid_surface_geometry_and_float32_collapse_rejected(self):
        front, back = plane_grids()
        bad_nan = front.copy()
        bad_nan[1, 1, 0] = np.nan
        for first, second in [(front[:, ::-1], back), (front, front),
                              (bad_nan, back), (front[..., :2], back),
                              (front[:2], back)]:
            with self.assertRaises(ValueError):
                surfaces_to_mesh(first, second)
        # Valid double-precision coordinates collapse on a large float32 offset.
        front[..., 0] += 1e10
        back[..., 0] += 1e10
        vertices, faces = surfaces_to_mesh(front, back)
        with tempfile.TemporaryDirectory() as folder:
            with self.assertRaises(ValueError):
                write_binary_stl(vertices, faces, Path(folder)/'invalid.stl')


class PipelineIntegrationTests(unittest.TestCase):
    def test_example_csv_through_both_command_line_scripts(self):
        """Fit noisy recorded spots, then decode the actual generated CAD mesh."""
        example = ROOT/'examples/displacements'
        with tempfile.TemporaryDirectory() as folder:
            rays = Path(folder)/'rays.npz'
            fitted = Path(folder)/'rays_reconstruction.npz'
            stl = Path(folder)/'glass.stl'
            commands = [
                [sys.executable, str(ROOT/'measurements_to_rays.py'), str(example/'measurements.csv'),
                 '--calibration', str(example/'calibration.json'), '--output', str(rays), '--reconstruct'],
                [sys.executable, str(ROOT/'reconstruction_to_stl.py'), str(fitted), '--output', str(stl)],
            ]
            for command in commands:
                process = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, timeout=180)
                self.assertEqual(process.returncode, 0, process.stdout+process.stderr)
                json.loads(process.stdout)
            data = load_ray_data(rays)
            self.assertEqual(data['exit_xy'].shape, (21, 21, 2))
            truth = json.loads((example/'truth.json').read_text())
            with np.load(fitted, allow_pickle=False) as archive:
                metrics = surface_errors(archive, truth['front'], truth['back'])
            # End-to-end accuracy check, not just optimizer convergence.
            self.assertLess(metrics['front_height_rmse_mm'], .03)
            self.assertLess(metrics['back_height_rmse_mm'], .03)
            diagnostic = json.loads((Path(folder)/'rays_diagnostics.json').read_text())
            self.assertTrue(diagnostic['success'])
            self.assertEqual(diagnostic['active_bounds'], 0)
            normals, triangles = read_binary_triangles(stl)
            unique, indices = np.unique(triangles.reshape(-1, 3), axis=0, return_inverse=True)
            decoded = mesh_report(unique, indices.reshape(-1, 3))
            self.assertTrue(decoded['watertight'])
            self.assertEqual(decoded['euler_characteristic'], 2)
            self.assertGreater(decoded['volume_mm3'], 0)


if __name__ == '__main__':
    unittest.main()
