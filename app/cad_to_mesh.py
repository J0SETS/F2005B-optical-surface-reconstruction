"""Optional STEP import and explicit registration; no CadQuery dependency at import.

Port the existing importStep -> shells/faces -> area filter -> tessellate flow,
returning triangles instead of random samples. No shell numbers are assumed.
"""
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np


def cad_available():
    """Return whether optional CAD support can be imported."""
    return find_spec('cadquery') is not None


def tessellated_record(shape, identifier, kind, tolerance):
    """Turn an OCC face/shell into a triangle interface and inspection metadata."""
    vertices, faces = shape.tessellate(tolerance, .1)
    vertices = np.array([point.toTuple() for point in vertices], dtype=float)
    faces = np.asarray(faces, dtype=int)
    if not len(vertices) or not len(faces):
        raise ValueError('CAD entity has no tessellated triangles.')
    triangles = vertices[faces]
    areas = np.linalg.norm(np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0]), axis=-1)
    triangles = triangles[areas > 1e-16]
    if not len(triangles):
        raise ValueError('CAD entity has only degenerate triangles.')
    return dict(id=identifier, kind=kind, area_mm2=float(shape.Area()),
                centroid_mm=list(shape.Center().toTuple()),
                bbox_mm=[vertices.min(axis=0).tolist(), vertices.max(axis=0).tolist()],
                triangles=triangles, triangle_count=len(triangles), structured=False)


def read_step_bytes(contents, area_min=1., tolerance=.05, group_by='face'):
    """Import bytes to independent face/shell records, deleting the STEP immediately.

    All STEP coordinates are assumed mm until the user explicitly supplies a unit
    correction in registration. CadQuery/OCC imports STEP-declared units into mm.
    Face mode is generally suitable for selecting optical boundaries; a closed
    shell may contain side walls and must not be assumed to be one interface.
    """
    if not np.isfinite([area_min, tolerance]).all() or area_min < 0 or tolerance <= 0:
        raise ValueError('area_min must be nonnegative and tolerance must be positive.')
    if group_by not in ('face', 'shell'):
        raise ValueError('group_by must be face or shell.')
    if not contents:
        raise ValueError('The STEP upload is empty.')
    import cadquery as cq
    with TemporaryDirectory(prefix='optical-step-') as folder:
        path = Path(folder)/'input.step'
        path.write_bytes(contents)
        try:
            shape = cq.importers.importStep(str(path)).val()
            entities = shape.Faces() if group_by == 'face' else shape.Shells()
            records = [tessellated_record(entity, f'{group_by}_{i}', group_by, tolerance)
                       for i, entity in enumerate(entities) if entity.Area() >= area_min]
        except Exception as error:
            raise ValueError(f'Unable to read or tessellate STEP: {error}') from error
    if not records:
        raise ValueError('No CAD entities pass the area filter.')
    return sorted(records, key=lambda record: record['centroid_mm'][2])


def registration_matrix(unit='mm', translation=(0., 0., 0.), rotation_deg=(0., 0., 0.)):
    """Return explicit transform: scale, rotate X then Y then Z, translate in mm.

    Rotation is about the laboratory origin, not an implicit fitted centroid.
    The unit selector is a user-requested correction; STEP normally declares units.
    """
    scales = dict(mm=1., cm=10., m=1000.)
    if unit not in scales:
        raise ValueError('Unit must be mm, cm or m.')
    translation, angles = np.asarray(translation, float), np.asarray(rotation_deg, float)
    if translation.shape != (3,) or angles.shape != (3,) or not np.isfinite(np.r_[translation, angles]).all():
        raise ValueError('Translation and rotation must have three finite components.')
    ax, ay, az = np.deg2rad(angles)
    cx, sx, cy, sy, cz, sz = np.cos(ax), np.sin(ax), np.cos(ay), np.sin(ay), np.cos(az), np.sin(az)
    rx = np.array([[1, 0, 0], [0, cx, -sx], [0, sx, cx]])
    ry = np.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]])
    rz = np.array([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]])
    matrix = np.eye(4)
    matrix[:3, :3] = scales[unit]*(rz@ry@rx)
    matrix[:3, 3] = translation
    return matrix


def register_records(records, unit='mm', translation=(0., 0., 0.), rotation_deg=(0., 0., 0.)):
    """Return transformed copies and the displayed transform, without fitting alignment."""
    matrix = registration_matrix(unit, translation, rotation_deg)
    scale = np.linalg.norm(matrix[:3, 0])
    transformed = []
    for record in records:
        triangles = np.asarray(record['triangles'])@matrix[:3, :3].T+matrix[:3, 3]
        centroid = np.asarray(record['centroid_mm'])@matrix[:3, :3].T+matrix[:3, 3]
        flat = triangles.reshape(-1, 3)
        transformed.append({**record, 'triangles': triangles, 'centroid_mm': centroid.tolist(),
                            'bbox_mm': [flat.min(axis=0).tolist(), flat.max(axis=0).tolist()],
                            'area_mm2': record['area_mm2']*scale**2})
    return transformed, matrix


def select_interfaces(records, identifiers):
    """Select the user's explicit order; reject duplicates/missing/too few surfaces."""
    if len(identifiers) < 2 or len(set(identifiers)) != len(identifiers):
        raise ValueError('Select at least two distinct CAD interfaces.')
    lookup = {record['id']: record for record in records}
    if any(identifier not in lookup for identifier in identifiers):
        raise ValueError('An assigned interface is absent from the imported CAD.')
    return [lookup[identifier] for identifier in identifiers]
