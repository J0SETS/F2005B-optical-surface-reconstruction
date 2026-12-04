"""Independent scalar reference ported from the forward notebook's tracer.

This deliberately checks every triangle per ray and uses facet normals. It is
only a correctness oracle on small grids, never the interactive execution path.
"""
import numpy as np


def unit_vector(vector):
    return vector/np.linalg.norm(vector)


def refract_vector(direction, normal, n_before, n_after):
    direction, normal = unit_vector(direction), unit_vector(normal)
    cosine = np.dot(direction, normal)
    tangent = n_before/n_after*(direction-cosine*normal)
    radicand = 1-np.dot(tangent, tangent)
    if cosine <= 0 or radicand < -1e-12:
        raise ValueError('Invalid incidence or total internal reflection.')
    return unit_vector(tangent+np.sqrt(max(0., radicand))*normal)


def mesh_triangles(mesh):
    triangles = []
    for row in range(mesh.shape[0]-1):
        for col in range(mesh.shape[1]-1):
            a, b = mesh[row, col], mesh[row, col+1]
            c, d = mesh[row+1, col], mesh[row+1, col+1]
            triangles.extend([(a, b, d), (a, d, c)])
    return np.asarray(triangles)


def intersect_mesh(origin, direction, triangles, eps=1e-10):
    v0, v1, v2 = triangles[:, 0], triangles[:, 1], triangles[:, 2]
    edge1, edge2 = v1-v0, v2-v0
    h = np.cross(np.broadcast_to(direction, edge2.shape), edge2)
    determinant = np.einsum('ij,ij->i', edge1, h)
    nonparallel = abs(determinant) >= eps
    inverse = np.divide(1., determinant, out=np.zeros_like(determinant), where=nonparallel)
    s = origin-v0
    u = inverse*np.einsum('ij,ij->i', s, h)
    q = np.cross(s, edge1)
    v = inverse*np.einsum('ij,ij->i', np.broadcast_to(direction, q.shape), q)
    t = inverse*np.einsum('ij,ij->i', edge2, q)
    hit = nonparallel & (u >= -eps) & (u <= 1+eps) & (v >= -eps) & (u+v <= 1+eps) & (t > eps)
    if not hit.any():
        raise ValueError('No intersection.')
    index = np.argmin(np.where(hit, t, np.inf))
    normal = unit_vector(np.cross(edge1[index], edge2[index]))
    if normal[2] < 0:
        normal = -normal
    return origin+t[index]*direction, normal, t[index]


def trace_one_ray(origin, direction, interface_triangles, refractive_indices, h2):
    point, direction = origin.copy(), unit_vector(direction)
    points = [point.copy()]
    for k, triangles in enumerate(interface_triangles):
        point, normal, _ = intersect_mesh(point, direction, triangles)
        points.append(point.copy())
        direction = refract_vector(direction, normal, refractive_indices[k], refractive_indices[k+1])
    if direction[2] <= 0 or h2 <= point[2]:
        raise ValueError('Invalid screen.')
    screen = point+(h2-point[2])/direction[2]*direction
    points.append(screen)
    lengths = np.linalg.norm(np.diff(np.asarray(points)[1:-1], axis=0), axis=-1)
    opl = np.sum(lengths*np.asarray(refractive_indices)[1:-1])
    return dict(points=np.asarray(points), exit_point=screen, exit_direction=direction,
                layer_lengths=lengths, internal_opl=opl, n_eff_opl=opl/lengths.sum())
