"""Analytic example graphs, including an app-only high-amplitude freeform face."""
import numpy as np

from reconstruction import (intersect_surface as research_intersect,
                            surface_height as research_height,
                            surface_normal as research_normal, unit)


def is_custom(surface):
    """Identify only the extra app graph; all original primitives are reused."""
    return surface.get('kind') == 'windshield_freeform' or (
        surface.get('kind') == 'normal_offset' and is_custom(surface['base']))


def offset_coordinates(surface, x, y):
    """Invert Qxy=Pxy+d*Nxy by a contractive fixed point for the demo offsets."""
    u, v = np.array(x, float), np.array(y, float)
    for _ in range(100):
        normal = surface_normal(surface['base'], u, v)
        next_u, next_v = x-surface['distance']*normal[..., 0], y-surface['distance']*normal[..., 1]
        change = max(np.max(abs(next_u-u)), np.max(abs(next_v-v)))
        u, v = next_u, next_v
        if change < 1e-11:
            return u, v
    raise RuntimeError('Normal-offset coordinates did not converge.')


def surface_height(surface, x, y):
    """Evaluate height in mm; cosine/sine wavelengths are physical lengths."""
    if not is_custom(surface):
        return research_height(surface, x, y)
    if surface['kind'] == 'normal_offset':
        u, v = offset_coordinates(surface, x, y)
        return surface_height(surface['base'], u, v)+surface['distance']*surface_normal(surface['base'], u, v)[..., 2]
    return surface['z0']+55*np.sin(x/350)*np.cos(y/300)+25*np.sin(y/250)+35*(x/750)*(y/500)


def surface_normal(surface, x, y):
    """Exact forward normal from analytic derivatives, not mesh facets."""
    if not is_custom(surface):
        return research_normal(surface, x, y)
    if surface['kind'] == 'normal_offset':
        u, v = offset_coordinates(surface, x, y)
        return surface_normal(surface['base'], u, v)
    sx = 55/350*np.cos(x/350)*np.cos(y/300)+35/750*(y/500)
    sy = -55/300*np.sin(x/350)*np.sin(y/300)+25/250*np.cos(y/250)+35/500*(x/750)
    return unit(np.stack([-sx, -sy, np.ones_like(sx)], axis=-1))


def intersect_surface(origins, directions, surface):
    """Reuse existing intersections, extending Newton only for the new graph."""
    if not is_custom(surface):
        return research_intersect(origins, directions, surface)
    directions = unit(directions)
    distance = (surface_height(surface, origins[..., 0], origins[..., 1])-origins[..., 2])/directions[..., 2]
    for _ in range(60):
        point = origins+distance[..., None]*directions
        error = point[..., 2]-surface_height(surface, point[..., 0], point[..., 1])
        if np.max(abs(error)) < 1e-10:
            if np.any(distance <= 0):
                raise ValueError('No forward ray intersection.')
            return point
        normal = surface_normal(surface, point[..., 0], point[..., 1])
        derivative = np.sum(normal*directions, axis=-1)/normal[..., 2]
        if np.any(abs(derivative) < 1e-10):
            raise ValueError('Grazing ray in example intersection.')
        distance -= error/derivative
    raise RuntimeError('Example ray intersection did not converge.')


def surface_errors(result, front, back):
    """Validate physical XYZ against known graphs; never called by the inverse fit."""
    metrics = {}
    for name, points, surface in [('front', result['p1'], front), ('back', result['p2'], back)]:
        errors = points[..., 2]-surface_height(surface, points[..., 0], points[..., 1])
        metrics[f'{name}_height_rmse_mm'] = float(np.sqrt(np.mean(errors**2)))
        metrics[f'{name}_height_max_abs_mm'] = float(np.max(abs(errors)))
    return metrics
