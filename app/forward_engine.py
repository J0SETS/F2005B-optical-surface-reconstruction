"""Batched near-+Z tracing through structured optical interfaces, in mm.

Triangle intersections are inclusive at shared vertices. Vertex normals use the
inverse model's second-order stencils and are barycentrically interpolated.
KD-tree cell pruning avoids the all-rays by all-triangles product. No Streamlit
or notebook state is used. Prepared meshes can be cached by their content hash.
"""
import hashlib

import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree

from reconstruction import derivative_1d, unit
from app.triangle_engine import intersect_triangles, prepare_triangles


def mesh_hash(meshes):
    """Stable content key including shape, for forward caching."""
    digest = hashlib.sha256()
    for mesh in meshes:
        array = np.ascontiguousarray(mesh, dtype=np.float64)
        digest.update(str(array.shape).encode())
        digest.update(array.tobytes())
    return digest.hexdigest()


def prepare_interface(mesh, x=None, y=None, normal_mode='smooth'):
    """Copy one structured grid and precompute normals, triangles and XY cell tree."""
    points = np.array(mesh, dtype=float, copy=True)
    if points.ndim != 3 or points.shape[-1] != 3 or min(points.shape[:2]) < 3 or not np.isfinite(points).all():
        raise ValueError('Interface must be a finite structured (ny,nx,3) grid, at least 3x3.')
    ny, nx = points.shape[:2]
    x = np.arange(nx, dtype=float) if x is None else np.asarray(x, dtype=float)
    y = np.arange(ny, dtype=float) if y is None else np.asarray(y, dtype=float)
    if x.shape != (nx,) or y.shape != (ny,) or not np.isfinite(x).all() or not np.isfinite(y).all() or np.any(np.diff(x) <= 0) or np.any(np.diff(y) <= 0):
        raise ValueError('Mesh labels must be finite, increasing and match the grid.')
    dx = sparse.kron(sparse.eye(ny), derivative_1d(x), format='csr')
    dy = sparse.kron(derivative_1d(y), sparse.eye(nx), format='csr')
    flat = points.reshape(-1, 3)
    cross = np.cross(dx@flat, dy@flat)
    if np.any(cross[:, 2] <= 0):
        raise ValueError('Folded or reversed XY mesh.')
    normals = unit(cross)
    grid = np.arange(nx*ny).reshape(ny, nx)
    a, b, c, d = [v.ravel() for v in (grid[:-1, :-1], grid[:-1, 1:], grid[1:, :-1], grid[1:, 1:])]
    indices = np.stack([np.stack([a, b, d], -1), np.stack([a, d, c], -1)], 1)
    triangles = flat[indices]
    vertex_normals = normals[indices]
    if normal_mode == 'facet':
        facet = unit(np.cross(triangles[..., 1, :]-triangles[..., 0, :], triangles[..., 2, :]-triangles[..., 0, :]))
        vertex_normals = np.repeat(facet[..., None, :], 3, axis=-2)
    elif normal_mode != 'smooth':
        raise ValueError('normal_mode must be smooth or facet.')
    centers = (flat[a]+flat[b]+flat[c]+flat[d])/4
    rows, cols = np.indices((ny-1, nx-1))
    return dict(points=points, triangles=triangles, normals=vertex_normals,
                centers=centers, tree=cKDTree(centers[:, :2]),
                rows=rows.ravel(), cols=cols.ravel(), ny=ny, nx=nx,
                median_z=float(np.median(points[..., 2])))


def refract_masked(directions, normals, n_before, n_after):
    """Vector Snell with a validity mask; TIR/backward/nonfinite rays never raise."""
    directions, normals = np.asarray(directions, float), np.asarray(normals, float)
    cos_i = np.sum(directions*normals, axis=-1)
    tangent = (n_before/n_after)*(directions-cos_i[..., None]*normals)
    k = 1-np.sum(tangent*tangent, axis=-1)
    valid = np.isfinite(k) & (cos_i > 0) & (k >= -1e-12)
    out = tangent+np.sqrt(np.maximum(k, 0))[..., None]*normals
    lengths = np.linalg.norm(out, axis=-1)
    valid &= np.isfinite(lengths) & (lengths > 1e-14)
    out = out/np.where(lengths > 0, lengths, 1)[..., None]
    # An equal-index interface is exactly transparent, irrespective of its normal.
    if n_before == n_after:
        out = directions.copy()
    return np.where(valid[..., None], out, np.nan), valid


def intersect_interface(prepared, origins, directions, boundary_cells=.5, candidates=16):
    """Return hit XYZ, smooth normal, distance, hit mask and boundary mask.

    Project near-parallel rays to a local height estimate, query neighboring XY
    cells, and apply vectorized Moller-Trumbore tests to both triangles per cell.
    Boundary-cell extensions are limited to the outward half-cell strip. They
    remain flagged even when a later interface makes the whole ray invalid.
    This spatial pruning is for gently sloped graphs and forward rays, not an
    exhaustive general-purpose CAD triangle-soup intersection algorithm.
    """
    if not 0 <= boundary_cells <= .5:
        raise ValueError('boundary_cells must be between 0 and 0.5.')
    origins, directions = np.asarray(origins, float), np.asarray(directions, float)
    n = len(origins)
    if not n:
        return np.empty((0, 3)), np.empty((0, 3)), np.empty(0), np.empty(0, bool), np.empty(0, bool)
    dz = directions[:, 2]
    safe_dz = np.where(abs(dz) > 1e-12, dz, 1.)
    height = np.full(n, prepared['median_z'])
    # Updating the seed handles tilted/curved surfaces without searching all cells.
    for _ in range(3):
        projection = origins[:, :2]+((height-origins[:, 2])/safe_dz)[:, None]*directions[:, :2]
        _, nearest = prepared['tree'].query(projection)
        height = prepared['centers'][nearest, 2]
    projection = origins[:, :2]+((height-origins[:, 2])/safe_dz)[:, None]*directions[:, :2]
    k = min(int(candidates), len(prepared['centers']))
    _, cells = prepared['tree'].query(projection, k=k)
    cells = np.asarray(cells).reshape(n, k)
    tri = prepared['triangles'][cells]  # (rays, nearby cells, 2, 3 vertices, 3)
    v0, edge1, edge2 = tri[..., 0, :], tri[..., 1, :]-tri[..., 0, :], tri[..., 2, :]-tri[..., 0, :]
    direction = directions[:, None, None, :]
    h = np.cross(direction, edge2)
    determinant = np.sum(edge1*h, axis=-1)
    nonparallel = abs(determinant) > 1e-13*np.maximum(np.linalg.norm(edge1, axis=-1)*np.linalg.norm(edge2, axis=-1), 1e-30)
    inv = np.divide(1., determinant, out=np.zeros_like(determinant), where=nonparallel)
    s = origins[:, None, None, :]-v0
    b1 = inv*np.sum(s*h, axis=-1)
    q = np.cross(s, edge1)
    b2 = inv*np.sum(direction*q, axis=-1)
    distance = inv*np.sum(edge2*q, axis=-1)
    # Cell-local XY parameters for triangles (a,b,d) and (a,d,c).
    u = np.stack([b1[..., 0]+b2[..., 0], b1[..., 1]], -1)
    v = np.stack([b2[..., 0], b1[..., 1]+b2[..., 1]], -1)
    row, col = prepared['rows'][cells][..., None], prepared['cols'][cells][..., None]
    eps = 1e-9
    umin = np.where(col == 0, -boundary_cells, 0.)
    umax = np.where(col == prepared['nx']-2, 1+boundary_cells, 1.)
    vmin = np.where(row == 0, -boundary_cells, 0.)
    vmax = np.where(row == prepared['ny']-2, 1+boundary_cells, 1.)
    diagonal = np.stack([u[..., 0] >= v[..., 0]-eps, v[..., 1] >= u[..., 1]-eps], -1)
    hit = nonparallel & diagonal & (u >= umin-eps) & (u <= umax+eps) & (v >= vmin-eps) & (v <= vmax+eps) & (distance > 1e-10)
    distances = np.where(hit, distance, np.inf).reshape(n, -1)
    best = distances.argmin(axis=1)
    rows_n = np.arange(n)
    t = distances[rows_n, best]
    valid = np.isfinite(t) & (dz > 1e-10)
    weights = np.stack([1-b1-b2, b1, b2], -1).reshape(n, -1, 3)[rows_n, best]
    vertex_normals = prepared['normals'][cells].reshape(n, -1, 3, 3)[rows_n, best]
    normal = np.sum(weights[..., None]*vertex_normals, axis=1)
    length = np.linalg.norm(normal, axis=-1)
    valid &= np.isfinite(length) & (length > 1e-14)
    normal /= np.where(length > 0, length, 1)[:, None]
    boundary = ((u < -eps) | (u > 1+eps) | (v < -eps) | (v > 1+eps)).reshape(n, -1)[rows_n, best] & valid
    point = origins+np.where(valid, t, 0)[:, None]*directions
    return np.where(valid[:, None], point, np.nan), np.where(valid[:, None], normal, np.nan), t, valid, boundary


def trace_stack(interfaces, region_indices, origins, directions, h2, *, x=None, y=None,
                boundary_cells=.5, prepared=None, normal_mode='smooth'):
    """Trace a structured stack; return paths, exits, validity, lengths and OPL.

    Inputs origins/directions have arbitrary leading shape (...,3); outputs keep
    that shape. Paths have shape (..., number_of_interfaces+2,3), including source
    and screen. layer_lengths excludes entrance/exit ambient segments. Failed
    rays have NaN exits/lengths/OPL and valid=False; earlier path hits are retained.
    """
    indices = np.asarray(region_indices, float)
    if len(interfaces) < 2 or indices.shape != (len(interfaces)+1,) or not np.isfinite(indices).all() or np.any(indices <= 0):
        raise ValueError('Provide one positive region index on each side of every interface.')
    if not np.isfinite(h2):
        raise ValueError('h2 must be finite.')
    origins, directions = np.array(origins, float, copy=True), np.array(directions, float, copy=True)
    if origins.shape != directions.shape or origins.ndim < 2 or origins.shape[-1] != 3:
        raise ValueError('origins/directions must share shape (...,3).')
    shape = origins.shape[:-1]
    point, direction = origins.reshape(-1, 3), directions.reshape(-1, 3)
    magnitude = np.linalg.norm(direction, axis=1)
    valid = np.isfinite(point).all(axis=1) & np.isfinite(direction).all(axis=1) & (magnitude > 1e-14)
    direction = direction/np.where(magnitude > 0, magnitude, 1)[:, None]
    valid &= direction[:, 2] > 1e-10
    if prepared is None:
        prepared = [prepare_triangles(mesh['triangles']) if isinstance(mesh, dict) and 'triangles' in mesh
                    else prepare_interface(mesh, x, y, normal_mode) for mesh in interfaces]
    if len(prepared) != len(interfaces):
        raise ValueError('Prepared interface count mismatch.')
    paths = np.full((len(point), len(interfaces)+2, 3), np.nan)
    paths[:, 0] = point
    boundary = np.zeros(len(point), bool)
    for k, surface in enumerate(prepared):
        active = np.flatnonzero(valid)
        if not len(active):
            break
        if surface.get('kind') == 'triangles':
            hit, normal, _, found, edge = intersect_triangles(surface, point[active], direction[active])
        else:
            hit, normal, _, found, edge = intersect_interface(surface, point[active], direction[active], boundary_cells)
        transmitted, snell_ok = refract_masked(direction[active], normal, indices[k], indices[k+1])
        ok = found & snell_ok & (transmitted[:, 2] > 1e-10)
        paths[active, k+1] = hit
        boundary[active] |= edge
        valid[active] = ok
        point[active] = hit
        direction[active] = transmitted
    travel = np.divide(h2-point[:, 2], direction[:, 2], out=np.full(len(point), np.nan), where=abs(direction[:, 2]) > 1e-10)
    valid &= np.isfinite(travel) & (travel > 0)
    screen = point+travel[:, None]*direction
    paths[:, -1] = np.where(valid[:, None], screen, np.nan)
    lengths = np.linalg.norm(np.diff(paths[:, 1:-1], axis=1), axis=-1)
    lengths[~valid] = np.nan
    opl = np.sum(lengths*indices[1:-1], axis=-1)
    total = lengths.sum(axis=-1)
    effective = np.divide(opl, total, out=np.full_like(opl, np.nan), where=total > 0)
    return dict(paths=paths.reshape(shape+(len(interfaces)+2, 3)),
                exit_xy=np.where(valid[:, None], screen[:, :2], np.nan).reshape(shape+(2,)),
                w_out=np.where(valid[:, None], direction, np.nan).reshape(shape+(3,)),
                valid=valid.reshape(shape), boundary=boundary.reshape(shape),
                layer_lengths=lengths.reshape(shape+(len(interfaces)-1,)),
                internal_opl=opl.reshape(shape), n_eff_opl=effective.reshape(shape))


def incident_origins(data):
    """Ray sources at their calibrated entrance-plane height, not at Z=0."""
    X, Y = np.meshgrid(data['x'], data['y'])
    return np.stack([X, Y, np.full_like(X, data['h1'])], -1)
