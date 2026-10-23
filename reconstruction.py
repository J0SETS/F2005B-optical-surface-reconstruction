"""Two-interface reconstruction from Rubinstein & Wolansky (2001), Eqs. (4)-(7).

All lengths use one consistent unit (millimetres in the demo). Arrays have shape
(ny, nx); x labels columns, y labels rows. The unknowns f and g are HEIGHTS ALONG
MATCHED RAYS, not height maps evaluated at the same physical (X, Y) coordinates.
See README.md and geometria_optica.ipynb for the derivation and measurement model.

Read the calculation in this order:
    simulate -> prepare_system -> surface_points -> paper_rhs
             -> pde_residuals -> reconstruct -> surface_errors

Measurements, calibration, surfaces and results are plain dictionaries. Numerical
functions return new results without modifying their inputs or writing files.
Only save_ray_data/load_ray_data perform file I/O. NumPy arrays are mutable, so
treat shared inputs as read-only; the functions do not enforce frozen containers.
"""

# %% Block 1 - Data containers and validation
import numpy as np
from scipy import sparse
from scipy.optimize import least_squares


def unit(v):
    """Normalize vectors along their last axis; reject zero/nonfinite vectors."""
    v = np.asarray(v, dtype=float)
    length = np.linalg.norm(v, axis=-1, keepdims=True)
    if not np.all(np.isfinite(v)) or np.any(length <= 1e-14):
        raise ValueError("Directions must be finite and nonzero.")
    return v / length


def make_ray_data(x, y, w_in, exit_xy, w_out, h1=0.0, h2=35.0,
                  n1=1.0, n2=1.52, n3=1.0):
    """Return validated measurements as a plain dictionary.

    x/y label the incoming rays. w_in/w_out have shape (ny,nx,3), and
    exit_xy has shape (ny,nx,2). Directions are normalized on new arrays.
    Input arrays are copied: editing the returned data cannot alter the inputs.
    """
    data = dict(x=np.array(x, dtype=float, copy=True),
                y=np.array(y, dtype=float, copy=True),
                w_in=w_in, w_out=w_out,
                exit_xy=np.array(exit_xy, dtype=float, copy=True),
                h1=h1, h2=h2, n1=n1, n2=n2, n3=n3)
    for coordinates in (data['x'], data['y']):
        if (coordinates.ndim != 1 or len(coordinates) < 3
                or not np.all(np.isfinite(coordinates))
                or np.any(np.diff(coordinates) <= 0)):
            raise ValueError("x and y must be increasing finite 1-D grids of length >=3.")
    data['w_in'], data['w_out'] = unit(data['w_in']), unit(data['w_out'])
    shape = (len(data['y']), len(data['x']))
    if data['w_in'].shape != shape + (3,) or data['w_out'].shape != shape + (3,):
        raise ValueError("Direction arrays must have shape (ny,nx,3).")
    if data['exit_xy'].shape != shape + (2,) or not np.all(np.isfinite(data['exit_xy'])):
        raise ValueError("exit_xy must be a finite array with shape (ny,nx,2).")
    if (not np.all(np.isfinite([data['h1'], data['h2'], data['n1'], data['n2'], data['n3']]))
            or data['h2'] <= data['h1'] or min(data['n1'], data['n2'], data['n3']) <= 0):
        raise ValueError("Require h1<h2 and positive finite refractive indices.")
    if min(np.min(data['w_in'][..., 2]), np.min(data['w_out'][..., 2])) <= 1e-6:
        raise ValueError("This implementation requires forward rays with positive z direction.")
    if abs(data['n1']-data['n2']) < 1e-8 or abs(data['n2']-data['n3']) < 1e-8:
        raise ValueError("Each interface needs a refractive-index contrast.")
    return data


def ray_shape(data):
    """Return (number of rows, number of columns) in the incoming ray grid."""
    return len(data['y']), len(data['x'])


def make_anchors(row, col, f, g):
    """Known front/back heights on one matched ray, in mm (not common-XY thickness)."""
    return dict(row=row, col=col, f=f, g=g)


def save_ray_data(data, path):
    """I/O boundary: save external measurements only, without hidden surface truth."""
    np.savez_compressed(path, **data)


def load_ray_data(path):
    """I/O boundary: read measurements and return a fresh validated dictionary."""
    with np.load(path, allow_pickle=False) as archive:
        values = {key: archive[key] for key in archive.files}
    for key in ('h1', 'h2', 'n1', 'n2', 'n3'):
        values[key] = float(values[key])
    return make_ray_data(**values)


# %% Block 2 - Second-order finite differences and area weights
def derivative_1d(coordinates):
    """Three-point derivative matrix, including one-sided boundary stencils.

    Solving the local polynomial moment equations supports nonuniform grids.
    """
    coordinates = np.asarray(coordinates, float)
    rows, cols, values = [], [], []
    n = len(coordinates)
    for i in range(n):
        # Center the stencil unless we are at an edge of the grid.
        first = max(0, min(i - 1, n - 3))
        indices = np.arange(first, first + 3)
        offsets = coordinates[indices] - coordinates[i]
        weights = np.linalg.solve(np.vstack([offsets**k for k in range(3)]), [0, 1, 0])
        rows.extend([i]*3)
        cols.extend(indices)
        values.extend(weights)
    return sparse.csr_matrix((values, (rows, cols)), shape=(n, n))


def trapezoid_weights(coordinates):
    """Positive nodal quadrature weights for the integral of the squared PDE error."""
    d = np.diff(coordinates)
    return np.r_[d[0]/2, (d[:-1]+d[1:])/2, d[-1]/2]


# %% Block 3 - Pure geometry and PDE functions
def prepare_system(data):
    """Return reusable numerical ingredients, without modifying measurements.

    dx/dy: matrices that differentiate a flattened height field.
    s/t: incoming/outgoing XY displacement per unit change in Z.
    sx/sy, tx/ty: derivatives of s and t in input-ray coordinates.
    qx/qy: derivatives of the measured outgoing spots.
    weights: square roots of normalized quadrature areas for the loss.

    Arrays are flattened row by row so SciPy can solve for one vector of heights.
    Some arrays share storage with data; neither this nor other solvers edit them.
    """
    system = {}
    system['data'] = data
    ny, nx = ray_shape(data)
    system['size'] = nx*ny
    system['dx'] = sparse.kron(sparse.eye(ny), derivative_1d(data['x']), format='csr')
    system['dy'] = sparse.kron(derivative_1d(data['y']), sparse.eye(nx), format='csr')
    system['xy'] = np.stack(np.meshgrid(data['x'], data['y']), axis=-1).reshape(-1, 2)
    system['win'] = data['w_in'].reshape(-1, 3)
    system['wout'] = data['w_out'].reshape(-1, 3)
    system['spots'] = data['exit_xy'].reshape(-1, 2)
    system['s'] = system['win'][:, :2] / system['win'][:, 2, None]
    system['t'] = system['wout'][:, :2] / system['wout'][:, 2, None]
    system['sx'], system['sy'] = system['dx'] @ system['s'], system['dy'] @ system['s']
    system['tx'], system['ty'] = system['dx'] @ system['t'], system['dy'] @ system['t']
    system['qx'], system['qy'] = system['dx'] @ system['spots'], system['dy'] @ system['spots']
    area = np.outer(trapezoid_weights(data['y']), trapezoid_weights(data['x'])).ravel()
    system['weights'] = np.sqrt(area / area.sum())
    return system


def surface_points(system, f, g):
    """Return front points, back points and internal directions, each (ray_count,3).

    For a trial height, move along the corresponding known external ray until
    that height is reached. Joining those two points gives the internal ray.
    The [:, None] adds a column axis to multiply each XY direction by its height.
    """
    front_height = np.asarray(f).ravel()
    back_height = np.asarray(g).ravel()
    data = system['data']
    front_xy = system['xy'] + system['s'] * (front_height - data['h1'])[:, None]
    back_xy = system['spots'] + system['t'] * (back_height - data['h2'])[:, None]
    front_points = np.column_stack([front_xy, front_height])
    back_points = np.column_stack([back_xy, back_height])
    if np.any(back_height <= front_height):
        raise ValueError("Exit height must exceed entrance height on every ray.")
    internal_direction = unit(back_points - front_points)
    return front_points, back_points, internal_direction


def row_dot(first, second):
    """Dot product for each pair of vectors: (N,k), (N,k) -> (N,)."""
    return np.sum(first * second, axis=1)


def snell_slopes(incoming, outgoing, n_before, n_after):
    """Invert Snell's law to return physical surface slopes (dZ/dX, dZ/dY).

    n_before*incoming - n_after*outgoing is parallel to (-dZ/dX,-dZ/dY,1).
    Dividing its XY components by minus its Z component gives the slopes.
    """
    normal = n_before * incoming - n_after * outgoing
    if np.min(abs(normal[:, 2])) < 1e-9:
        raise ValueError("Snell slope denominator is singular; choose a different graph axis.")
    return -normal[:, :2] / normal[:, 2, None]

def paper_rhs(system, f, g):
    """Return e_fx,e_fy,e_gx,e_gy; each has one entry per input ray.

    u and v are slopes with respect to PHYSICAL coordinates. Chain rules
    convert these slopes into derivatives with respect to input ray labels.
    No paraxial approximation is used.
    """
    f, g = np.asarray(f).ravel(), np.asarray(g).ravel()
    _, _, internal = surface_points(system, f, g)
    data = system['data']
    # u and v retain the paper's notation: front and back physical slopes.
    u = snell_slopes(system['win'], internal, data['n1'], data['n2'])
    v = snell_slopes(internal, system['wout'], data['n2'], data['n3'])
    den_f = 1 - row_dot(u, system['s'])
    den_g = 1 - row_dot(v, system['t'])
    if min(np.min(abs(den_f)), np.min(abs(den_g))) < 1e-8:
        raise ValueError("Ray-to-surface parameterization is singular (grazing/folded rays).")
    # Equations (4)-(7): convert physical slopes to input-ray derivatives.
    front_offset = f - data['h1']
    back_offset = g - data['h2']
    ex_f = (u[:, 0] + front_offset*row_dot(u, system['sx']))/den_f
    ey_f = (u[:, 1] + front_offset*row_dot(u, system['sy']))/den_f
    ex_g = (row_dot(v, system['qx']) + back_offset*row_dot(v, system['tx']))/den_g
    ey_g = (row_dot(v, system['qy']) + back_offset*row_dot(v, system['ty']))/den_g
    return ex_f, ey_f, ex_g, ey_g

def pde_residuals(system, f, g):
    """Return derivative minus target, shape (4,ray_count), in fx,fy,gx,gy order.

    A perfect solution has four zero fields. Units are dimensionless slopes.
    """
    f, g = np.asarray(f).ravel(), np.asarray(g).ravel()
    target = paper_rhs(system, f, g)
    measured = (system['dx'] @ f, system['dy'] @ f, system['dx'] @ g, system['dy'] @ g)
    return np.stack([a-b for a, b in zip(measured, target)])


def pde_energy(system, f, g):
    """Area-averaged sum of four squared residuals; this is the paper's loss."""
    weighted_residuals = pde_residuals(system, f, g) * system['weights']
    return float(np.sum(weighted_residuals**2))


def restore_heights(parameters, initial, free_indices):
    """Put free parameters into a NEW height vector, preserving exact anchors."""
    fields = initial.copy()
    fields[free_indices] = parameters
    ray_count = len(initial) // 2
    return fields[:ray_count], fields[ray_count:]


def mesh_diagnostics(system, points, incoming, outgoing, n_before, n_after):
    """Check one recovered mesh using vector Snell's law and its XY Jacobian."""
    tangent_x = system['dx'] @ points
    tangent_y = system['dy'] @ points
    normal = unit(np.cross(tangent_x, tangent_y))
    predicted = refract(incoming, normal, n_before, n_after)
    direction_difference = np.linalg.norm(predicted - outgoing, axis=1)
    angle = 2 * np.arcsin(np.clip(direction_difference / 2, 0, 1))
    jacobian_xy = tangent_x[:, 0]*tangent_y[:, 1] - tangent_y[:, 0]*tangent_x[:, 1]
    if np.any(jacobian_xy <= 0):
        raise RuntimeError("Recovered mesh folds in XY; graph reconstruction is invalid.")
    return dict(snell_angle_rms_mrad=float(1000*np.sqrt(np.mean(angle**2))),
                minimum_xy_jacobian=float(jacobian_xy.min()))


# %% Block 4 - Joint nonlinear least squares
def reconstruct(data, anchors, *, f_bounds, g_bounds,
                max_nfev=400, verbose=0):
    """Minimize the paper's PDE energy for BOTH unknown surfaces together.

    f_bounds and g_bounds are conservative, disjoint height brackets supplied by
    the experimenter: h1 < f_low < f_high < g_low < g_high < h2. This implementation
    is intended for gently sloped separated sheets, not arbitrary folded optics.
    Fixed anchor entries are removed from the optimizer, not softly penalized.
    The initial guess is two constant height fields, using only those anchors.

    Returns a dictionary: f/g are (ny,nx) height fields, p1/p2 are (ny,nx,3)
    physical meshes, diagnostics contains scalar checks, and optimizer is the
    raw SciPy result for advanced inspection. Inputs are never modified.
    """
    ny, nx = ray_shape(data)
    if not (0 <= anchors['row'] < ny and 0 <= anchors['col'] < nx):
        raise ValueError("Anchor index is outside the input grid.")
    fl, fu = map(float, f_bounds)
    gl, gu = map(float, g_bounds)
    if not data['h1'] < fl < anchors['f'] < fu < gl < anchors['g'] < gu < data['h2']:
        raise ValueError("Require disjoint surface brackets inside measurement planes, with interior anchors.")
    system = prepare_system(data)
    m = system['size']
    index = anchors['row']*nx + anchors['col']
    fixed = np.array([index, m+index])
    free = np.setdiff1d(np.arange(2*m), fixed)
    initial = np.r_[np.full(m, anchors['f']), np.full(m, anchors['g'])]

    def residual(parameters):
        """Pure callback: SciPy proposes heights; return their weighted PDE errors."""
        f, g = restore_heights(parameters, initial, free)
        return (pde_residuals(system, f, g)*system['weights']).ravel()

    # Each PDE residual depends on a three-point derivative stencil on its own
    # surface and on BOTH local heights through the internal ray direction.
    identity = sparse.eye(m, format='csr')
    sx = abs(system['dx']) + identity
    sy = abs(system['dy']) + identity
    pattern = sparse.bmat([[sx, identity], [sy, identity],
                           [identity, sx], [identity, sy]], format='csr')[:, free]
    lower = np.r_[np.full(m, fl), np.full(m, gl)][free]
    upper = np.r_[np.full(m, fu), np.full(m, gu)][free]
    fit = least_squares(residual, initial[free], bounds=(lower, upper),
                        jac_sparsity=pattern, method='trf', tr_solver='lsmr',
                        tr_options={'atol': 1e-10, 'btol': 1e-10},
                        x_scale='jac', ftol=1e-11, xtol=1e-11, gtol=1e-11,
                        max_nfev=max_nfev, verbose=verbose)
    if not fit.success:
        raise RuntimeError(f"Reconstruction failed to converge: {fit.message}")
    f, g = restore_heights(fit.x, initial, free)
    p1, p2, internal = surface_points(system, f, g)
    diagnostics = {
        'success': bool(fit.success), 'message': fit.message,
        'function_evaluations': int(fit.nfev),
        'energy': float(2*fit.cost),  # mean-area integral of all four residuals
        'pde_slope_rms': float(np.sqrt(np.mean(pde_residuals(system, f, g)**2))),
        'optimality': float(fit.optimality),
        'active_bounds': int(np.count_nonzero(fit.active_mask)),
        'minimum_ray_z_separation_mm': float(np.min(g-f)),
    }
    # Independent vector form of Snell's law, using normals from mesh tangents.
    # This also catches a wrong physical-coordinate mapping in the plotting code.
    for name, points, incoming, outgoing, n_before, n_after in (
        ('front', p1, system['win'], internal, data['n1'], data['n2']),
        ('back', p2, internal, system['wout'], data['n2'], data['n3']),
    ):
        checks = mesh_diagnostics(system, points, incoming, outgoing, n_before, n_after)
        diagnostics.update({f'{name}_{key}': value for key, value in checks.items()})
    return dict(f=f.reshape(ray_shape(data)), g=g.reshape(ray_shape(data)),
                p1=p1.reshape(ray_shape(data)+(3,)), p2=p2.reshape(ray_shape(data)+(3,)),
                optimizer=fit, diagnostics=diagnostics)


# %% Block 5 - Independent forward ray tracer for synthetic measurements
def make_surface(z0, sx=0.0, sy=0.0, qxx=0.0, qxy=0.0, qyy=0.0):
    """Return coefficients of Z=z0+sx*X+sy*Y+qxx*X²+qxy*X*Y+qyy*Y².

    Used only for generating and checking synthetic data, never for inversion.
    z0 is in mm; sx/sy are slopes; qxx/qxy/qyy have units 1/mm.
    """
    return dict(z0=z0, sx=sx, sy=sy, qxx=qxx, qxy=qxy, qyy=qyy)


def offset_base_coordinates(surface, x, y):
    """Invert the XY projection of Q=P+d*N for a smooth normal-offset graph.

    Fixed-point iteration is contractive for the demo paraboloid (d*k < 1).
    The normal is inherited from the base surface at the recovered foot point.
    """
    u, v = np.array(x, dtype=float), np.array(y, dtype=float)
    for _ in range(100):
        normal = surface_normal(surface['base'], u, v)
        next_u = x - surface['distance']*normal[..., 0]
        next_v = y - surface['distance']*normal[..., 1]
        change = max(np.max(abs(next_u-u)), np.max(abs(next_v-v)))
        u, v = next_u, next_v
        if change < 1e-11:
            return u, v
    raise RuntimeError('Normal-offset coordinate inversion did not converge.')


def surface_height(surface, x, y):
    """Evaluate a known quadratic, spherical-cap or freeform graph in mm."""
    kind = surface.get('kind', 'quadratic')
    if kind == 'normal_offset':
        u, v = offset_base_coordinates(surface, x, y)
        normal = surface_normal(surface['base'], u, v)
        return surface_height(surface['base'], u, v) + surface['distance']*normal[..., 2]
    if kind == 'sphere':
        radius = surface['radius']
        radicand = radius**2 - x*x - y*y
        if np.any(radicand <= 0):
            raise ValueError('Point outside the spherical cap graph domain.')
        return surface['z0'] + radius - np.sqrt(radicand)
    if kind == 'freeform':
        scale = surface.get('lateral_scale', 1.)
        x, y = x/scale, y/scale
        phase = surface['phase']
        return (surface['z0'] + .35*np.sin(.4*x+phase)*np.cos(.3*y)
                + .20*np.cos(.035*(x*x+y*y)+phase) + .12*np.sin(.25*x+.45*y))
    return (surface['z0'] + surface['sx']*x + surface['sy']*y
            + surface['qxx']*x*x + surface['qxy']*x*y + surface['qyy']*y*y)


def surface_normal(surface, x, y):
    """Return forward unit normals (-dZ/dX, -dZ/dY, 1) on a known graph."""
    kind = surface.get('kind', 'quadratic')
    if kind == 'normal_offset':
        u, v = offset_base_coordinates(surface, x, y)
        return surface_normal(surface['base'], u, v)
    if kind == 'sphere':
        radicand = surface['radius']**2 - x*x - y*y
        if np.any(radicand <= 0):
            raise ValueError('Point outside the spherical cap graph domain.')
        denominator = np.sqrt(radicand)
        return unit(np.stack([-x/denominator, -y/denominator, np.ones_like(x)], axis=-1))
    if kind == 'freeform':
        scale = surface.get('lateral_scale', 1.)
        x, y = x/scale, y/scale
        phase = surface['phase']
        radial_phase = .035*(x*x+y*y)+phase
        slope_x = (.14*np.cos(.4*x+phase)*np.cos(.3*y)
                   - .014*x*np.sin(radial_phase) + .03*np.cos(.25*x+.45*y))
        slope_y = (-.105*np.sin(.4*x+phase)*np.sin(.3*y)
                   - .014*y*np.sin(radial_phase) + .054*np.cos(.25*x+.45*y))
        return unit(np.stack([-slope_x/scale, -slope_y/scale, np.ones_like(slope_x)], axis=-1))
    slope_x = surface['sx'] + 2*surface['qxx']*x + surface['qxy']*y
    slope_y = surface['sy'] + surface['qxy']*x + 2*surface['qyy']*y
    return unit(np.stack([-slope_x, -slope_y, np.ones_like(slope_x)], axis=-1))


def refract(direction, forward_normal, n_before, n_after):
    """Exact vector Snell refraction; reject backward incidence or total reflection.

    The normal points into the transmitted medium (along forward propagation).
    Its tangential component scales by n_before/n_after.
    """
    direction, normal = unit(direction), unit(forward_normal)
    cosine = np.sum(direction*normal, axis=-1, keepdims=True)
    if np.any(cosine <= 0):
        raise ValueError("Ray must meet the forward-facing side of the surface.")
    tangent = (n_before/n_after)*(direction-cosine*normal)
    square = 1-np.sum(tangent*tangent, axis=-1, keepdims=True)
    if np.any(square < -1e-12):
        raise ValueError("Total internal reflection: no transmitted ray exists.")
    return unit(tangent + np.sqrt(np.maximum(square, 0))*normal)


def intersect_quadratic(origin, direction, surface):
    """Nearest strictly forward analytic ray/quadratic intersection.

    The analytic intersection avoids using inverse-solver equations to manufacture
    synthetic measurements. The selected root must precede any other forward root.
    """
    o, w = np.asarray(origin), unit(direction)
    x, y, z = np.moveaxis(o, -1, 0)
    a, b, c = np.moveaxis(w, -1, 0)
    s = surface
    aa = s['qxx']*a*a+s['qxy']*a*b+s['qyy']*b*b
    bb = s['sx']*a+s['sy']*b+2*s['qxx']*x*a+s['qxy']*(x*b+y*a)+2*s['qyy']*y*b-c
    cc = surface_height(s, x, y)-z
    linear = abs(aa) < 1e-14
    if np.any(linear & (abs(bb) < 1e-14)):
        raise ValueError("Ray is parallel to or lies in the surface.")
    discriminant = bb*bb-4*aa*cc
    if np.any((~linear) & (discriminant < 0)):
        raise ValueError("Ray misses surface.")
    # Stable quadratic roots: q/a and c/q, avoiding subtractive cancellation.
    q = -0.5*(bb+np.copysign(np.sqrt(np.maximum(discriminant, 0)), bb))
    with np.errstate(divide='ignore', invalid='ignore'):
        r1 = np.where(linear, -cc/bb, q/aa)
        r2 = np.where(linear, np.inf, cc/q)
    r1 = np.where(r1 > 1e-9, r1, np.inf)
    r2 = np.where(r2 > 1e-9, r2, np.inf)
    distance = np.minimum(r1, r2)
    if not np.all(np.isfinite(distance)):
        raise ValueError("No strictly forward ray/surface intersection.")
    return o+distance[..., None]*w


def intersect_surface(origin, direction, surface):
    """Forward intersection for known demo graphs; never used by inversion.

    Quadratics retain the analytic solver. Smooth sphere/freeform graphs use
    Newton iteration of z(t)-height(x(t),y(t)), with analytic graph gradients.
    This local solver assumes the gently sloped, single-crossing demo geometry.
    """
    if surface.get('kind', 'quadratic') == 'quadratic':
        return intersect_quadratic(origin, direction, surface)
    direction = unit(direction)
    distance = (surface_height(surface, origin[..., 0], origin[..., 1]) - origin[..., 2])/direction[..., 2]
    for _ in range(40):
        point = origin + distance[..., None]*direction
        residual = point[..., 2] - surface_height(surface, point[..., 0], point[..., 1])
        if np.max(abs(residual)) < 1e-11:
            if np.any(distance <= 0):
                raise ValueError('No forward surface intersection.')
            return point
        normal = surface_normal(surface, point[..., 0], point[..., 1])
        derivative = np.sum(normal*direction, axis=-1)/normal[..., 2]
        if np.any(abs(derivative) < 1e-9):
            raise ValueError('Grazing ray in surface intersection.')
        distance = distance - residual/derivative
    raise RuntimeError('Surface intersection did not converge.')


def simulate(front, back, *, grid_size=21, half_width=10.0,
             spot_noise_mm=0.0, direction_noise_rad=0.0, seed=7,
             incident_directions=None):
    """Generate matched air/glass/air rays, plus separately stored ground truth.

    All demos use a collimated incident beam: every direction is (0,0,1).
    incident_directions is an optional (ny,nx,3) calibration override for tests
    or explicitly supplied sources; it is never used by the demo runners.
    Noise is applied ONLY to exit measurements; entrance calibration and anchors
    are treated as exact. Direction noise is per Cartesian perturbation component
    before normalization, not a prescribed polar-angle RMS.
    """
    if (not isinstance(grid_size, (int, np.integer)) or grid_size < 3
            or grid_size % 2 != 1 or not np.isfinite(half_width) or half_width <= 0):
        raise ValueError("Use an odd grid_size >=3 and a positive half_width.")
    if min(spot_noise_mm, direction_noise_rad) < 0:
        raise ValueError("Noise standard deviations cannot be negative.")
    x = y = np.linspace(-half_width, half_width, grid_size)
    X, Y = np.meshgrid(x, y)
    origin = np.stack([X, Y, np.zeros_like(X)], axis=-1)
    incoming = np.stack([np.zeros_like(X), np.zeros_like(Y), np.ones_like(X)], axis=-1)
    if incident_directions is not None:
        incoming = unit(incident_directions)
        if incoming.shape != origin.shape or np.any(incoming[..., 2] <= 0):
            raise ValueError('incident_directions must have shape (ny,nx,3) and positive z.')
    p1 = intersect_surface(origin, incoming, front)
    internal = refract(incoming, surface_normal(front, p1[..., 0], p1[..., 1]), 1.0, 1.52)
    p2 = intersect_surface(p1, internal, back)
    outgoing = refract(internal, surface_normal(back, p2[..., 0], p2[..., 1]), 1.52, 1.0)
    h2 = 35.0
    screen = p2 + ((h2-p2[..., 2])/outgoing[..., 2])[..., None]*outgoing
    if np.any(p1[..., 2] <= 0) or np.any(p2[..., 2] >= h2):
        raise ValueError("Demo surfaces must lie between z=0 and z=35 mm.")
    if np.any(p2[..., 2] <= p1[..., 2]):
        raise ValueError("Demo surfaces are not ordered along the beam.")
    rng = np.random.default_rng(seed)
    noisy_spots = screen[..., :2]+rng.normal(0, spot_noise_mm, X.shape+(2,))
    noisy_direction = unit(outgoing+rng.normal(0, direction_noise_rad, outgoing.shape))
    observations = make_ray_data(x, y, incoming, noisy_spots, noisy_direction)
    center = grid_size//2
    anchors = make_anchors(center, center, float(p1[center, center, 2]), float(p2[center, center, 2]))
    truth = {'p1': p1, 'p2': p2, 'internal': internal, 'screen': screen, 'w_out': outgoing}
    return observations, anchors, truth


# %% Block 6 - Validation against physical ground truth (never used in inversion)
def surface_errors(result, front, back):
    """Compare reconstructed z to exact z at the reconstructed physical XY points."""
    metrics = {}
    for name, points, surface in [('front', result['p1'], front), ('back', result['p2'], back)]:
        error = points[..., 2]-surface_height(surface, points[..., 0], points[..., 1])
        metrics[f'{name}_height_rmse_mm'] = float(np.sqrt(np.mean(error**2)))
        metrics[f'{name}_height_max_abs_mm'] = float(np.max(abs(error)))
    return metrics


def inspect_reconstruction(data, result, front=None, back=None):
    """Return notebook-friendly intermediate results as named arrays.

    With real data omit front/back: residuals and internal rays remain available.
    With synthetic data supply both known surfaces to also obtain height errors.
    Every field is reshaped onto the original grid, so field[row,col] is one ray.
    This function computes values only; it does not display, save or modify data.
    """
    system = prepare_system(data)
    f, g = result['f'], result['g']
    shape = ray_shape(data)
    names = ('fx', 'fy', 'gx', 'gy')
    residuals = pde_residuals(system, f, g)
    targets = paper_rhs(system, f, g)
    _, _, internal = surface_points(system, f, g)
    report = {
        'internal_directions': internal.reshape(shape + (3,)),
        'target_slopes': {name: field.reshape(shape) for name, field in zip(names, targets)},
        'residual_maps': {name: field.reshape(shape) for name, field in zip(names, residuals)},
        'energy': pde_energy(system, f, g),
    }
    if (front is None) != (back is None):
        raise ValueError('Supply both known surfaces, or neither.')
    if front is not None:
        report['height_errors_mm'] = {
            name: points[..., 2] - surface_height(surface, points[..., 0], points[..., 1])
            for name, points, surface in [('front', result['p1'], front), ('back', result['p2'], back)]
        }
        report['height_metrics'] = surface_errors(result, front, back)
    return report
