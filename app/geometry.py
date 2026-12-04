"""Structured curved-face checks and closure without a global slab restriction."""
import numpy as np

from reconstruction_to_stl import perimeter_indices, surfaces_to_mesh, validate_surface_grids


def validate_ordered_surfaces(front, back):
    """Use existing unfolded-cell checks per face, plus positive raywise Z order.

    Overlapping global Z ranges do not imply intersecting curved sheets. These
    checks do not certify arbitrary inter-triangle self intersections.
    """
    front, back = np.array(front, float, copy=True), np.array(back, float, copy=True)
    if front.shape != back.shape or front.ndim != 3 or front.shape[-1] != 3:
        raise ValueError('Front/back must share structured XYZ shape.')
    for surface in (front, back):
        shifted = surface+np.array([0., 0., np.ptp(surface[..., 2])+1.])
        validate_surface_grids(surface, shifted)
    if np.any(back[..., 2] <= front[..., 2]):
        raise ValueError('Posterior intersections must follow front intersections on every ray.')
    return front, back


def curved_surfaces_to_mesh(front, back):
    """Close matching perimeters, reusing the existing triangle topology and writer."""
    front, back = validate_ordered_surfaces(front, back)
    if np.max(front[..., 2]) < np.min(back[..., 2]):
        return surfaces_to_mesh(front, back)
    ny, nx = front.shape[:2]
    count = ny*nx
    vertices = np.vstack([front.reshape(-1, 3), back.reshape(-1, 3)])
    grid = np.arange(count).reshape(ny, nx)
    a, b, c, d = [v.ravel() for v in (grid[:-1, :-1], grid[:-1, 1:], grid[1:, :-1], grid[1:, 1:])]
    upward = np.vstack([np.column_stack([a, b, d]), np.column_stack([a, d, c])])
    rim = perimeter_indices(ny, nx)
    following = np.roll(rim, -1)
    sides = np.vstack([np.column_stack([rim, following, following+count]),
                       np.column_stack([rim, following+count, rim+count])])
    return vertices, np.vstack([upward[:, ::-1], upward+count, sides])
