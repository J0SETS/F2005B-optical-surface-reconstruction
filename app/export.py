"""Temporary, explicit STL export using the existing mesh writer."""
import json
from itertools import permutations
from pathlib import Path
from tempfile import TemporaryDirectory

from reconstruction_to_stl import write_binary_stl
from app.geometry import curved_surfaces_to_mesh
import numpy as np


def stl_downloads(p1, p2):
    """Return (binary STL bytes, JSON report bytes), removing all temporary files."""
    vertices, faces = curved_surfaces_to_mesh(p1, p2)
    with TemporaryDirectory(prefix='optical-stl-') as folder:
        path = Path(folder)/'vidrio.stl'
        report = write_binary_stl(vertices, faces, path)
        contents = path.read_bytes()
    report.update(units='mm', scope='measured aperture only',
                  boundary='inferred closure; not a measured manufactured edge',
                  self_intersection_certified=False)
    return contents, json.dumps(report, indent=2).encode('utf-8')


def step_downloads(p1, p2, relative_volume_tolerance=.005, spline_tolerance_mm=.001):
    """Best-effort sewn spline solid; refuse invalid geometry or volume mismatch.

    The default acceptance is 0.5% relative volume difference from the STL mesh.
    This is a consistency check, not a surface-distance/manufacturing guarantee.
    Sides are ruled faces between the fitted outer edges, an inferred closure.
    """
    import cadquery as cq
    if not 0 < relative_volume_tolerance <= .1 or not np.isfinite(spline_tolerance_mm) or spline_tolerance_mm <= 0:
        raise ValueError('Specify positive spline tolerance and relative volume tolerance <= 0.1.')
    # Reuse the exact float32 STL volume so both download paths have one reference.
    _, report_bytes = stl_downloads(p1, p2)
    stl_report = json.loads(report_bytes)
    faces = [cq.Face.makeSplineApprox([[cq.Vector(*point) for point in row] for row in mesh],
                                     tol=spline_tolerance_mm, minDeg=1, maxDeg=3)
             for mesh in (p1, p2)]
    front_edges, back_edges = faces[0].Edges(), faces[1].Edges()
    if len(front_edges) != 4 or len(back_edges) != 4:
        raise ValueError('Spline approximation must yield four boundary edges per face.')
    # Pair by XY proximity, then orient matching endpoints to avoid twisted sides.
    def pairing_cost(order):
        return sum(np.linalg.norm(np.array(front_edges[i].Center().toTuple())[:2]-
                                  np.array(back_edges[j].Center().toTuple())[:2]) for i, j in enumerate(order))
    order = min(permutations(range(4)), key=pairing_cost)
    side_faces = []
    for edge, j in zip(front_edges, order):
        other = back_edges[j]
        start, end = np.array(edge.startPoint().toTuple()), np.array(edge.endPoint().toTuple())
        other_start, other_end = np.array(other.startPoint().toTuple()), np.array(other.endPoint().toTuple())
        if np.linalg.norm(start-other_start)+np.linalg.norm(end-other_end) > np.linalg.norm(start-other_end)+np.linalg.norm(end-other_start):
            other = cq.Edge(other.wrapped.Reversed())
        side_faces.append(cq.Face.makeRuledSurface(edge, other))
    shell = cq.Shell.makeShell(faces+side_faces)
    solid = cq.Solid.makeSolid(shell)
    if solid.Volume() < 0:
        solid = cq.Solid(solid.wrapped.Reversed())
    volume = float(solid.Volume())
    relative_error = abs(volume-stl_report['volume_mm3'])/stl_report['volume_mm3']
    if not solid.isValid() or not shell.Closed() or volume <= 0 or relative_error > relative_volume_tolerance:
        raise ValueError(f'STEP solid rejected: validity={solid.isValid()}, closed={shell.Closed()}, relative volume error={relative_error:.6g}.')
    with TemporaryDirectory(prefix='optical-step-export-') as folder:
        path = Path(folder)/'vidrio.step'
        cq.exporters.export(solid, str(path), exportType='STEP')
        contents = path.read_bytes()
    report = dict(units='mm', valid=True, closed=True, volume_mm3=volume,
                  stl_volume_mm3=stl_report['volume_mm3'], relative_volume_error=relative_error,
                  relative_volume_tolerance=relative_volume_tolerance, spline_tolerance_mm=spline_tolerance_mm,
                  boundary='inferred ruled side walls; not measured manufactured edges',
                  scope='spline approximation of measured aperture, not a certified CAD reconstruction')
    return contents, json.dumps(report, indent=2).encode('utf-8')
