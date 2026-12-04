"""Exact bounding-volume hierarchy for generic CAD triangle interfaces.

No ray x all-triangles product or nearest-center approximation: an AABB tree
prunes complete triangle sets, then batches inclusive Moller-Trumbore leaf tests.
Unlike structured meshes there is no boundary extrapolation or smooth normal.
"""
import numpy as np


def prepare_triangles(triangles, leaf_size=64):
    """Copy triangles and build a median-split AABB tree with outward +Z normals.

    Modest 64-triangle leaves amortize Python traversal overhead while retaining
    complete AABB pruning and batched exact triangle tests.
    """
    triangles = np.array(triangles, dtype=float, copy=True)
    if triangles.ndim != 3 or triangles.shape[1:] != (3, 3) or not len(triangles) or not np.isfinite(triangles).all():
        raise ValueError('CAD triangles must be finite with shape (n,3,3).')
    if leaf_size < 1:
        raise ValueError('leaf_size must be positive.')
    cross = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])
    lengths = np.linalg.norm(cross, axis=1)
    if np.any(lengths <= 1e-16):
        raise ValueError('CAD contains degenerate triangles.')
    normals = cross/lengths[:, None]
    normals[normals[:, 2] < 0] *= -1
    lower, upper = triangles.min(axis=1), triangles.max(axis=1)
    centers = (lower+upper)/2
    order = np.arange(len(triangles))
    nodes = []

    def split(start, end):
        """Build on index ranges; avoid copying triangle payloads at each node."""
        ids = order[start:end]
        node = dict(lower=lower[ids].min(axis=0), upper=upper[ids].max(axis=0),
                    start=start, end=end, left=-1, right=-1)
        index = len(nodes)
        nodes.append(node)
        if end-start > leaf_size:
            axis = int(np.argmax(np.ptp(centers[ids], axis=0)))
            middle = (end-start)//2
            order[start:end] = ids[np.argpartition(centers[ids, axis], middle)]
            node['left'], node['right'] = split(start, start+middle), split(start+middle, end)
        return index

    split(0, len(triangles))
    return dict(kind='triangles', triangles=triangles, normals=normals, nodes=nodes, order=order)


def box_hits(node, origins, directions, closest):
    """Inclusive slab test with explicit handling of zero direction components."""
    eps = 1e-9
    lower, upper = node['lower']-eps, node['upper']+eps
    parallel = abs(directions) < 1e-14
    outside = parallel & ((origins < lower) | (origins > upper))
    denominator = np.where(parallel, 1., directions)
    t0, t1 = (lower-origins)/denominator, (upper-origins)/denominator
    near = np.where(parallel, -np.inf, np.minimum(t0, t1)).max(axis=1)
    far = np.where(parallel, np.inf, np.maximum(t0, t1)).min(axis=1)
    return ~outside.any(axis=1) & (far >= np.maximum(near, 1e-10)) & (near <= closest+eps)


def intersect_triangles(prepared, origins, directions):
    """Same five outputs as structured intersections; CAD boundary mask is false."""
    count = len(origins)
    closest = np.full(count, np.inf)
    chosen = np.full(count, -1, int)
    queue = [(0, np.arange(count))]
    while queue:
        node_id, rays = queue.pop()
        node = prepared['nodes'][node_id]
        rays = rays[box_hits(node, origins[rays], directions[rays], closest[rays])]
        if not len(rays):
            continue
        if node['left'] >= 0:
            queue.extend([(node['right'], rays), (node['left'], rays)])
            continue
        ids = prepared['order'][node['start']:node['end']]
        triangles = prepared['triangles'][ids]
        v0, e1, e2 = triangles[:, 0], triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0]
        d = directions[rays, None, :]
        h = np.cross(d, e2)
        determinant = np.sum(e1*h, axis=-1)
        nonparallel = abs(determinant) > 1e-13*np.maximum(np.linalg.norm(e1, axis=-1)*np.linalg.norm(e2, axis=-1), 1e-30)
        inverse = np.divide(1., determinant, out=np.zeros_like(determinant), where=nonparallel)
        s = origins[rays, None, :]-v0
        u = inverse*np.sum(s*h, axis=-1)
        q = np.cross(s, e1)
        v = inverse*np.sum(d*q, axis=-1)
        t = inverse*np.sum(e2*q, axis=-1)
        hit = nonparallel & (u >= -1e-9) & (v >= -1e-9) & (u+v <= 1+1e-9) & (t > 1e-10)
        distances = np.where(hit, t, np.inf)
        best = distances.argmin(axis=1)
        nearest = distances[np.arange(len(rays)), best]
        better = nearest < closest[rays]
        closest[rays[better]] = nearest[better]
        chosen[rays[better]] = ids[best[better]]
    valid = chosen >= 0
    normal = prepared['normals'][np.maximum(chosen, 0)]
    points = origins+np.where(valid, closest, 0)[:, None]*directions
    return np.where(valid[:, None], points, np.nan), np.where(valid[:, None], normal, np.nan), closest, valid, np.zeros(count, bool)
