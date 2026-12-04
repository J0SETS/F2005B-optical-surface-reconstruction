"""Same four paper PDE residuals with raywise ordering for bent thin glass.

The research solver's global disjoint-Z brackets exclude curved thin sheets.
This app-only parameterization allows overlapping face ranges while enforcing
g>f on every ray and each face's supplied bounds. No shape truth or thickness
prior enters the inverse solve; both calibrated reference heights remain exact.
"""
import numpy as np
from scipy import sparse
from scipy.optimize import least_squares

from reconstruction import mesh_diagnostics, pde_residuals, prepare_system, surface_points


def reconstruct_ordered(data, anchors, *, f_bounds, g_bounds, max_nfev=400):
    """Fit front f and a bounded posterior coordinate t with g=L(f)+t*(gu-L).

    L(f)=max(gl,f+epsilon); t in [0,1]. Thus posterior bounds and forward ordering
    hold for every trial, even when front/back global Z ranges overlap. Unlike a
    thickness fit, g-f remains free and is determined by measured ray fields.
    """
    fl, fu = map(float, f_bounds)
    gl, gu = map(float, g_bounds)
    epsilon = 1e-5  # Strictly positive trial separation, in mm; not glass thickness.
    if not data['h1'] < fl < anchors['f'] < fu < data['h2'] or not data['h1'] < gl < anchors['g'] < gu < data['h2']:
        raise ValueError('Each surface reference must lie strictly inside its bounds and measurement planes.')
    if fu >= gu-epsilon or anchors['g'] <= anchors['f']+epsilon:
        raise ValueError('Posterior upper bound must exceed the front upper bound, and g_ref must exceed f_ref.')
    system = prepare_system(data)
    ny, nx = len(data['y']), len(data['x'])
    if not (0 <= anchors['row'] < ny and 0 <= anchors['col'] < nx):
        raise ValueError('Anchor index is outside the measured grid.')
    count = nx*ny
    anchor_index = anchors['row']*nx+anchors['col']
    free = np.setdiff1d(np.arange(2*count), [anchor_index, count+anchor_index])
    initial_t = (anchors['g']-max(gl, anchors['f']+epsilon))/(gu-max(gl, anchors['f']+epsilon))
    initial = np.r_[np.full(count, anchors['f']), np.full(count, initial_t)]

    def heights(parameters):
        values = initial.copy()
        values[free] = parameters
        front = values[:count]
        lower = np.maximum(gl, front+epsilon)
        back = lower+values[count:]*(gu-lower)
        # Exact references do not depend on arithmetic through t.
        back[anchor_index] = anchors['g']
        return front, back

    def residual(parameters):
        front, back = heights(parameters)
        return (pde_residuals(system, front, back)*system['weights']).ravel()

    identity = sparse.eye(count, format='csr')
    sx, sy = abs(system['dx'])+identity, abs(system['dy'])+identity
    # Differentiating g also differentiates its local dependence on f and t.
    pattern = sparse.bmat([[sx, identity], [sy, identity], [sx, sx], [sy, sy]], format='csr')[:, free]
    lower = np.r_[np.full(count, fl), np.zeros(count)][free]
    upper = np.r_[np.full(count, fu), np.ones(count)][free]
    fit = least_squares(residual, initial[free], bounds=(lower, upper),
                        jac_sparsity=pattern, method='trf', tr_solver='lsmr',
                        tr_options={'atol': 1e-11, 'btol': 1e-11},
                        x_scale='jac', ftol=1e-11, xtol=1e-11, gtol=1e-11,
                        max_nfev=max_nfev)
    if not fit.success:
        raise RuntimeError(f'Reconstruction failed to converge: {fit.message}')
    front, back = heights(fit.x)
    p1, p2, internal = surface_points(system, front, back)
    diagnostic = dict(success=True, message=fit.message, function_evaluations=int(fit.nfev),
                      initial_energy=float(np.sum(residual(initial[free])**2)),
                      energy=float(2*fit.cost), pde_slope_rms=float(np.sqrt(np.mean(pde_residuals(system, front, back)**2))),
                      optimality=float(fit.optimality), active_bounds=int(np.count_nonzero(fit.active_mask)),
                      minimum_ray_z_separation_mm=float(np.min(back-front)),
                      parameterization='raywise ordered heights; overlapping Z ranges allowed')
    for label, points, incoming, outgoing, n0, n1 in (
        ('front', p1, system['win'], internal, data['n1'], data['n2']),
        ('back', p2, internal, system['wout'], data['n2'], data['n3']),
    ):
        diagnostic.update({f'{label}_{key}': value for key, value in
                           mesh_diagnostics(system, points, incoming, outgoing, n0, n1).items()})
    return dict(f=front.reshape(ny, nx), g=back.reshape(ny, nx),
                p1=p1.reshape(ny, nx, 3), p2=p2.reshape(ny, nx, 3), diagnostics=diagnostic)
