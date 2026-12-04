"""Export physical p1/p2 reconstruction grids as a closed binary STL solid.

Example:
  python reconstruction_to_stl.py output/measurement_pipeline/rays_reconstruction.npz \
      --output output/measurement_pipeline/glass.stl

STL is a faceted triangle mesh, not a parametric STEP/BREP model. Its coordinates
are written in millimetres; STL itself has no unit field. The side wall connects
the measured grid perimeter. It is an inferred closure of the measured aperture,
not a measurement of the manufactured part's true edge or unobserved regions.
"""

# %% Block 1 - Physical grid validation
import argparse
import json
from pathlib import Path
import struct

import numpy as np


def validate_surface_grids(front, back):
    """Copy and validate the structured PHYSICAL XYZ meshes, not f/g height labels.

    Both meshes must share ray-grid topology and have forward, unfolded XY cells.
    Their Z ranges must be disjoint, consistent with the current inverse solver.
    """
    front, back = np.array(front, dtype=float, copy=True), np.array(back, dtype=float, copy=True)
    if front.ndim != 3 or front.shape[-1] != 3 or front.shape != back.shape or min(front.shape[:2]) < 2:
        raise ValueError('p1 and p2 must share shape (ny,nx,3), with ny,nx >= 2.')
    if not np.all(np.isfinite(front)) or not np.all(np.isfinite(back)):
        raise ValueError('Surface coordinates must be finite; missing samples are unsupported.')
    if np.max(front[..., 2]) >= np.min(back[..., 2]):
        raise ValueError('Require separated front/back Z ranges, as in the current reconstruction model.')
    for points in (front, back):
        a, b, c, d = points[:-1, :-1, :2], points[:-1, 1:, :2], points[1:, :-1, :2], points[1:, 1:, :2]
        def signed_area(first, second):
            return first[..., 0]*second[..., 1]-first[..., 1]*second[..., 0]
        if np.any(signed_area(b-a, d-a) <= 0) or np.any(signed_area(d-a, c-a) <= 0):
            raise ValueError('A surface has a folded, reversed or degenerate projected cell.')
    return front, back


# %% Block 2 - Triangulate the two faces and close their matching perimeter
def perimeter_indices(ny, nx):
    """Counterclockwise grid boundary, each vertex included exactly once."""
    grid = np.arange(ny*nx).reshape(ny, nx)
    return np.r_[grid[0], grid[1:, -1], grid[-1, -2::-1], grid[-2:0:-1, 0]]


def surfaces_to_mesh(front, back):
    """Return vertices and outward-oriented triangular faces for one closed patch.

    Front normals point toward -Z, back normals toward +Z. Each perimeter segment
    is closed by two side-wall triangles. No smoothing or extrapolation is applied.
    """
    front, back = validate_surface_grids(front, back)
    ny, nx = front.shape[:2]
    count = ny*nx
    vertices = np.vstack([front.reshape(-1, 3), back.reshape(-1, 3)])
    grid = np.arange(count).reshape(ny, nx)
    a, b, c, d = grid[:-1, :-1].ravel(), grid[:-1, 1:].ravel(), grid[1:, :-1].ravel(), grid[1:, 1:].ravel()
    upward = np.vstack([np.column_stack([a, b, d]), np.column_stack([a, d, c])])
    front_faces = upward[:, ::-1]
    back_faces = upward+count
    rim = perimeter_indices(ny, nx)
    following = np.roll(rim, -1)
    sides = np.vstack([np.column_stack([rim, following, following+count]),
                       np.column_stack([rim, following+count, rim+count])])
    faces = np.vstack([front_faces, back_faces, sides])
    return vertices, faces


def mesh_report(vertices, faces):
    """Verify nondegeneracy, closed oriented edges, and positive enclosed volume.

    These are topology/local-geometry checks, not a general triangle-intersection
    certification or verification that inferred side walls match the real edge.
    """
    if not np.all(np.isfinite(vertices)):
        raise ValueError('Mesh coordinates must be finite.')
    # Distinct indexed vertices must not collapse to identical export coordinates.
    if len(np.unique(vertices, axis=0)) != len(vertices):
        raise ValueError('Coincident mesh vertices; export precision may be insufficient.')
    triangles = vertices[faces]
    cross = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])
    doubled_areas = np.linalg.norm(cross, axis=1)
    if np.any(doubled_areas <= 0):
        raise ValueError('The mesh contains zero-area triangles.')
    edges = np.vstack([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    canonical, inverse, counts = np.unique(np.sort(edges, axis=1), axis=0, return_inverse=True, return_counts=True)
    if np.any(counts != 2):
        raise ValueError('The mesh is not watertight: every edge must occur exactly twice.')
    orientation = np.where(edges[:, 0] < edges[:, 1], 1, -1)
    balance = np.bincount(inverse, weights=orientation)
    if np.any(balance != 0):
        raise ValueError('Inconsistent triangle winding across shared edges.')
    # Centering reduces cancellation if laboratory coordinates are far from zero.
    centered = triangles-vertices.mean(axis=0)
    volume = float(np.sum(np.einsum('ij,ij->i', centered[:, 0],
                                    np.cross(centered[:, 1], centered[:, 2])))/6)
    if not np.isfinite(volume) or volume <= 0:
        raise ValueError('The enclosed mesh volume must be positive.')
    return dict(vertices=int(len(vertices)), triangles=int(len(faces)), edges=int(len(canonical)),
                watertight=True, consistent_winding=True,
                euler_characteristic=int(len(vertices)-len(canonical)+len(faces)),
                volume_mm3=volume, area_mm2=float(doubled_areas.sum()/2),
                bounding_box_mm=[vertices.min(axis=0).tolist(), vertices.max(axis=0).tolist()])


# %% Block 3 - Binary STL export and unit/closure metadata
def write_binary_stl(vertices, faces, path):
    """Write standard little-endian binary STL and validate float32 export geometry."""
    if len(faces) > np.iinfo(np.uint32).max:
        raise ValueError('Too many triangles for binary STL.')
    # Validate after quantization: this is the geometry a CAD reader will see.
    with np.errstate(over='ignore'):
        exported = vertices.astype(np.float32).astype(float)
    report = mesh_report(exported, faces)
    triangles = exported[faces]
    normals = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])
    normals /= np.linalg.norm(normals, axis=1, keepdims=True)
    record_type = np.dtype([('normal', '<f4', (3,)), ('vertices', '<f4', (3, 3)), ('attribute', '<u2')])
    records = np.zeros(len(faces), dtype=record_type)
    records['normal'], records['vertices'] = normals, triangles
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    header = b'Optical reconstruction; coordinates in mm; measured faces plus inferred rim'
    with path.open('wb') as stream:
        stream.write(header.ljust(80, b' '))
        stream.write(struct.pack('<I', len(faces)))
        stream.write(records.tobytes())
    return report


def export_reconstruction(input_path, output_path, input_unit='mm'):
    """Load existing p1/p2 NPZ output; write closed STL and a units/quality sidecar."""
    scales = dict(mm=1., cm=10., m=1000.)
    if input_unit not in scales:
        raise ValueError('input_unit must be mm, cm, or m.')
    output = Path(output_path)
    if output.suffix.lower() != '.stl':
        raise ValueError('Output must use the .stl extension.')
    with np.load(input_path, allow_pickle=False) as archive:
        if not {'p1', 'p2'} <= set(archive.files):
            raise ValueError('NPZ must contain physical p1 and p2 grids; f/g alone are not physical XYZ meshes.')
        front, back = archive['p1']*scales[input_unit], archive['p2']*scales[input_unit]
    vertices, faces = surfaces_to_mesh(front, back)
    report = write_binary_stl(vertices, faces, output)
    report.update(units='mm', format='binary STL (unitless; import as millimetres)',
                  source=str(input_path), stl=str(output), grid_shape=list(front.shape[:2]),
                  boundary='inferred straight closure between matched measured perimeters',
                  scope='measured aperture only; no edge measurement or extrapolation',
                  self_intersection_certified=False)
    output.with_suffix('.stl.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    return report


def main():
    """Command-line adapter for the existing reconstruction NPZ format."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reconstruction', type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--input-unit', choices=['mm', 'cm', 'm'], default='mm')
    args = parser.parse_args()
    try:
        report = export_reconstruction(args.reconstruction, args.output, args.input_unit)
    except (ValueError, OSError, KeyError) as error:
        parser.exit(2, f'Error: {error}\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
