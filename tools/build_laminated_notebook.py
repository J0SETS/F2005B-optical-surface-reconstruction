"""Build the self-contained, explained multilayer reconstruction notebook.

Run from the repository root. This replaces only laminated_glass_reconstruction.ipynb.
All numerical functions are written into notebook cells, so they can be read and
modified there without following imports into another project module.
"""
from pathlib import Path
from textwrap import dedent
import nbformat


def build():
    """Assemble a functional-programming walkthrough with equations before code."""
    cells = []

    def section(explanation, source):
        cells.append(nbformat.v4.new_markdown_cell(dedent(explanation).strip()))
        cells.append(nbformat.v4.new_code_cell(dedent(source).strip()))

    cells.append(nbformat.v4.new_markdown_cell(r"""# Laminated glass reconstruction

An explained, functional example of **jointly reconstructing four refracting
interfaces** from matched entrance/exit rays. The laminate is
**air → glass → polymer → glass → air**. Material indices and the three uniform
normal thicknesses are known. We fit the shape of one base surface; all other
interfaces are its normal offsets. A measured reference height fixes placement.

This follows the cost-minimization idea used in `geometria_optica.ipynb`, based on
Rubinstein & Wolansky (2001), DOI: [10.1007/s10043-001-0281-4](https://doi.org/10.1007/s10043-001-0281-4).
**The multilayer extension here is a proposed constrained forward-ray fitting
model, not a direct implementation of that paper's two-surface PDEs.** The loss
compares predicted and observed external rays rather than PDE derivatives.

Run the blocks in order. Every numerical function takes explicit arguments and
returns new values; there are no custom classes or mutable global solver state.
The few local arrays/lists used to assemble outputs do not modify caller inputs.
Plotting and file export are isolated at the end. Random errors use a local seed.

**Scope:** smooth, mildly curved, homogeneous isotropic layers with known order,
one transmitted ray branch, and regular normal offsets. Reflection, absorption,
interference, missing-ray correspondence and unknown material indices are not
modeled. The 3 × 3 cm aperture covers the faces; edge geometry is not reconstructed.
Numerical calculations use mm, plot positions use cm, and height errors use µm.
Plot labels and exported figure descriptions are in Spanish.
"""))

    section(r"""## Block 1 — Imports, known inputs and measurement units

For three layers of thicknesses $t_1,t_2,t_3$, there are four interfaces at normal
offsets $D=(0,t_1,t_1+t_2,t_1+t_2+t_3)$. Five refractive indices specify the media
on each side of the four refractions. The illustrative polymer index is **1.48**;
replace it with your measured material index at the experimental wavelength.

The entrance plane is $h_1=0$, the exit plane $h_2=35$ mm. The entrance aperture is
$[-15,15]^2$ mm. All incoming directions are $(0,0,1)$. A calibration supplies
$F(0,0)=z_{ref}=10$ mm; that height is fixed, not inferred from the rays.
""", '''
    from pathlib import Path
    import json
    import numpy as np
    from scipy.optimize import least_squares
    import plotly.graph_objects as go
    import plotly.io as pio
    from plotly.subplots import make_subplots
    from IPython.display import Markdown, display

    pio.renderers.default = "plotly_mimetype"
    PLOT_CONFIG = dict(scrollZoom=True, displaylogo=False,
                       toImageButtonOptions=dict(format="png", width=1600, height=1000, scale=2))
    pio.renderers['plotly_mimetype'].config = PLOT_CONFIG
    OUTPUT = Path("output/laminated_glass")
    OUTPUT.mkdir(parents=True, exist_ok=True)
    ''')

    section(r"""## Block 2 — Build the known laminate configuration

We prescribe $t=(3,0.76,3)$ mm and $n=(1,1.52,1.48,1.52,1)$. The total normal
thickness is **6.76 mm**. The relation `len(indices) = len(thicknesses)+2` expresses
the two exterior media plus one medium per layer. These constants are supplied
to both simulation and reconstruction; their uncertainty is not fitted here.
""", '''
    def make_model(thicknesses_mm, indices, reference_z_mm, lateral_scale_mm=15.0):
        """Return validated, copied constants for a transmitted multilayer model."""
        thicknesses = np.array(thicknesses_mm, dtype=float, copy=True)
        indices = np.array(indices, dtype=float, copy=True)
        if thicknesses.ndim != 1 or len(thicknesses) < 1 or np.any(thicknesses <= 0):
            raise ValueError("Supply positive layer thicknesses.")
        if indices.ndim != 1 or len(indices) != len(thicknesses)+2 or np.any(indices <= 0):
            raise ValueError("Need one positive index per layer plus both exterior media.")
        if not np.all(np.isfinite(np.r_[thicknesses, indices, reference_z_mm, lateral_scale_mm])):
            raise ValueError("All model constants must be finite.")
        if lateral_scale_mm <= 0:
            raise ValueError("The coordinate scale must be positive.")
        return dict(thicknesses_mm=thicknesses, indices=indices,
                    offsets_mm=np.r_[0.0, np.cumsum(thicknesses)],
                    reference_z_mm=float(reference_z_mm), scale_mm=float(lateral_scale_mm))

    model = make_model([3.0, 0.76, 3.0], [1.0, 1.52, 1.48, 1.52, 1.0], 10.0)
    print("Desplazamientos normales de las interfaces (mm):", model['offsets_mm'])
    ''')

    section(r"""## Block 3 — Define the unknown base surface

Let $\xi=X/L$, $\eta=Y/L$, with $L=15$ mm. We fit five coefficients:
$$F(X,Y;\theta)=z_{ref}+a\xi+b\eta+c\xi^2+d\xi\eta+e\eta^2.$$
All five coefficients have units mm. The first two control tilt; the last three
control curvature. Scaling X and Y keeps parameter magnitudes comparable.

The derivatives required for normals are
$$F_X=(a+2c\xi+d\eta)/L,\quad F_Y=(b+d\xi+2e\eta)/L.$$
This is a **restricted quadratic shape family**, not an arbitrary-surface solver.
The demonstration truth belongs to that family; a different real shape can cause
model bias. The calibration fixes $z_{ref}$, leaving five free parameters.
""", '''
    def base_height(parameters, x, y, model):
        """Height in mm at physical coordinates x,y in mm; no input mutation."""
        a, b, c, d, e = parameters
        xi, eta = np.asarray(x)/model['scale_mm'], np.asarray(y)/model['scale_mm']
        return model['reference_z_mm'] + a*xi + b*eta + c*xi**2 + d*xi*eta + e*eta**2

    def base_slopes(parameters, x, y, model):
        """Return dimensionless physical derivatives dF/dX and dF/dY."""
        a, b, c, d, e = parameters
        scale = model['scale_mm']
        xi, eta = np.asarray(x)/scale, np.asarray(y)/scale
        return (a+2*c*xi+d*eta)/scale, (b+d*xi+2*e*eta)/scale

    def normalize(vectors):
        """Normalize on the last axis, rejecting zero and nonfinite vectors."""
        vectors = np.asarray(vectors, dtype=float)
        lengths = np.linalg.norm(vectors, axis=-1, keepdims=True)
        if not np.all(np.isfinite(vectors)) or np.any(lengths < 1e-14):
            raise ValueError("Directions must be finite and nonzero.")
        return vectors / lengths

    def base_normal(parameters, x, y, model):
        """Forward unit normal (-F_X,-F_Y,1)/sqrt(1+F_X²+F_Y²)."""
        slope_x, slope_y = base_slopes(parameters, x, y, model)
        return normalize(np.stack([-slope_x, -slope_y, np.ones_like(slope_x)], axis=-1))
    ''')

    section(r"""## Block 4 — Enforce constant normal thickness exactly

At base coordinates $(u,v)$, the interface at offset D is
$$P_D(u,v)=(u,v,F(u,v))+D\,N(u,v).$$
Thus $\|P_{D_{i+1}}-P_{D_i}\|=t_i$ at corresponding normal foot points. The
optimizer cannot create local thickness fluctuations: only the base coefficients
change. Offset surfaces generally are not themselves exact paraboloids.

For tracing a ray, we need the offset graph's height at physical $(X,Y)$. Solve
$$u=X-DN_x(u,v),\qquad v=Y-DN_y(u,v).$$
Then $H_D(X,Y)=F(u,v)+DN_z(u,v)$. Fixed-point iteration works for this gently
curved demo; it is not a general algorithm for folded or self-intersecting offsets.
The offset normal equals the base normal at the recovered foot point.
""", '''
    def offset_points(parameters, u, v, offset_mm, model):
        """Construct 3D points from common base coordinates (useful for plots/tests)."""
        base = np.stack([u, v, base_height(parameters, u, v, model)], axis=-1)
        return base + offset_mm*base_normal(parameters, u, v, model)

    def offset_height_normal(parameters, x, y, offset_mm, model):
        """Return physical height and forward normal at x,y on an offset interface."""
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        u, v = x.copy(), y.copy()
        for iteration in range(100):
            normal = base_normal(parameters, u, v, model)
            new_u = x-offset_mm*normal[..., 0]
            new_v = y-offset_mm*normal[..., 1]
            change = max(np.max(abs(new_u-u)), np.max(abs(new_v-v)))
            u, v = new_u, new_v
            if change < 1e-12:
                normal = base_normal(parameters, u, v, model)
                height = base_height(parameters, u, v, model)+offset_mm*normal[..., 2]
                return height, normal
        raise RuntimeError("Normal-offset coordinates did not converge; reduce curvature or thickness.")
    ''')

    section(r"""## Block 5 — Apply vector Snell refraction at one interface

The normal N points into the next medium. With incident unit direction w,
$c=w\cdot N>0$, and $\rho=n_{before}/n_{after}$, the transmitted tangent is
$$T=\rho(w-cN),\qquad w_{next}=T+\sqrt{1-\|T\|^2}\,N.$$
This applies Snell's law without a small-angle approximation. A negative square
root argument means total internal reflection; this transmitted-ray demo rejects
that case. Notice that both **geometry (N)** and indices are needed.
""", '''
    def refract_ray(direction, normal, n_before, n_after):
        """Return transmitted unit vectors; reject backward incidence and TIR."""
        direction, normal = normalize(direction), normalize(normal)
        cosine = np.sum(direction*normal, axis=-1, keepdims=True)
        if np.any(cosine <= 0):
            raise ValueError("The ray meets the wrong side of an interface.")
        tangent = (n_before/n_after)*(direction-cosine*normal)
        normal_component_squared = 1-np.sum(tangent*tangent, axis=-1, keepdims=True)
        if np.any(normal_component_squared < -1e-12):
            raise ValueError("Total internal reflection: this path has no transmitted branch.")
        return normalize(tangent + np.sqrt(np.maximum(normal_component_squared, 0))*normal)
    ''')

    section(r"""## Block 6 — Locate a ray/interface intersection

The current ray is $R(s)=O+s\,w$. Its intersection with the offset graph solves
$$\phi(s)=O_z+sw_z-H_D(O_x+sw_x,O_y+sw_y)=0.$$
Newton's iteration is $s_{new}=s-\phi/\phi'$, with
$$\phi'=w_z-H_Xw_x-H_Yw_y,\quad H_X=-N_x/N_z,\ H_Y=-N_y/N_z.$$
The initial estimate uses the local graph height and the ray's Z component.
Only strictly forward intersections are accepted. This local root solver is
appropriate for the single-crossing, gently curved geometry used here.
""", '''
    def intersect_interface(parameters, origins, directions, offset_mm, model):
        """Vectorized forward intersections for an (N,3) bundle of rays."""
        directions = normalize(directions)
        if np.any(directions[:, 2] <= 1e-8):
            raise ValueError("This example requires forward propagation in Z.")
        initial_height, _ = offset_height_normal(parameters, origins[:, 0], origins[:, 1], offset_mm, model)
        distance = (initial_height-origins[:, 2])/directions[:, 2]
        for iteration in range(40):
            points = origins+distance[:, None]*directions
            height, normal = offset_height_normal(parameters, points[:, 0], points[:, 1], offset_mm, model)
            error = points[:, 2]-height
            if np.max(abs(error)) < 1e-10:
                if np.any(distance <= 0):
                    raise ValueError("An interface intersection lies behind the current ray.")
                return points, normal
            slope_x, slope_y = -normal[:, 0]/normal[:, 2], -normal[:, 1]/normal[:, 2]
            derivative = directions[:, 2]-slope_x*directions[:, 0]-slope_y*directions[:, 1]
            if np.any(abs(derivative) < 1e-9):
                raise ValueError("A grazing intersection makes Newton iteration singular.")
            distance = distance-error/derivative
        raise RuntimeError("Ray/interface intersection did not converge.")
    ''')

    section(r"""## Block 7 — Trace the complete laminate

For each interface i, calculate its intersection $P_i$ and normal $N_i$, then
apply Snell's law using $(n_i,n_{i+1})$. The exit-plane position is
$$Q=P_{last}+\frac{h_2-P_{last,z}}{w_{out,z}}\,w_{out}.$$
This function predicts all internal directions from a **trial geometry**. Internal
rays are not supplied as observations and cannot be calculated independently of
the unknown surface normals. Every interface is fitted jointly through this trace.
""", '''
    def trace_laminate(parameters, model, origins, directions, exit_plane_z_mm):
        """Pure forward model: return all intersections, normals, directions and exit rays."""
        points = np.asarray(origins, dtype=float).copy()
        direction = normalize(directions)
        intersections, normals = [], []
        ray_directions = [direction]
        for index, offset in enumerate(model['offsets_mm']):
            points, normal = intersect_interface(parameters, points, direction, offset, model)
            direction = refract_ray(direction, normal, model['indices'][index], model['indices'][index+1])
            intersections.append(points)
            normals.append(normal)
            ray_directions.append(direction)
        if np.any(direction[:, 2] <= 0) or np.any(points[:, 2] >= exit_plane_z_mm):
            raise ValueError("The exit measurement plane must be ahead of the laminate.")
        travel = (exit_plane_z_mm-points[:, 2])/direction[:, 2]
        exit_points = points+travel[:, None]*direction
        return dict(intersections=np.stack(intersections), normals=np.stack(normals),
                    directions=np.stack(ray_directions), exit_points=exit_points,
                    exit_directions=direction)
    ''')

    section(r"""## Block 8 — Construct the measurement schema and synthetic observations

The measurement dictionary retains the earlier notebook's convention:
`x,y` define a rectangular entrance grid; `w_in,w_out` have shape `(ny,nx,3)`;
`exit_xy` has shape `(ny,nx,2)`. The entry point is $(x_j,y_i,h_1)$.
Matching indices refer to the **same ray** before and after the laminate.

Known truth is used here to generate observations and is stored separately. The
inverse solver will receive only external observations, model constants, an
initial guess, and parameter bounds. Incoming rays are all parallel to +Z.
""", '''
    def make_measurements(x, y, w_in, exit_xy, w_out, h1, h2):
        """Validate external ray data; copy arrays and normalize directions."""
        x, y = np.array(x, dtype=float, copy=True), np.array(y, dtype=float, copy=True)
        for axis in (x, y):
            if axis.ndim != 1 or len(axis) < 2 or np.any(np.diff(axis) <= 0):
                raise ValueError("Entrance coordinates must be increasing 1D arrays.")
        shape = (len(y), len(x))
        incoming, outgoing = normalize(w_in), normalize(w_out)
        spots = np.array(exit_xy, dtype=float, copy=True)
        if incoming.shape != shape+(3,) or outgoing.shape != shape+(3,) or spots.shape != shape+(2,):
            raise ValueError("Expected grid-shaped direction and exit-position arrays.")
        if not np.all(np.isfinite(np.r_[x, y, spots.ravel(), h1, h2])) or h2 <= h1:
            raise ValueError("Finite measurements with h1<h2 are required.")
        if np.any(incoming[..., 2] <= 0) or np.any(outgoing[..., 2] <= 0):
            raise ValueError("This notebook supports forward transmitted rays only.")
        return dict(x=x, y=y, w_in=incoming, exit_xy=spots, w_out=outgoing,
                    h1=float(h1), h2=float(h2))

    def entrance_bundle(data):
        """Flatten only for numerical tracing; preserve grid shape in the observations."""
        X, Y = np.meshgrid(data['x'], data['y'])
        origins = np.column_stack([X.ravel(), Y.ravel(), np.full(X.size, data['h1'])])
        return origins, data['w_in'].reshape(-1, 3)

    def simulate_measurements(parameters, model, grid_size=21, half_width_mm=15.0, h1=0.0, h2=35.0):
        """Generate ideal observations and return truth separately for later validation."""
        if grid_size < 3 or half_width_mm <= 0:
            raise ValueError("Use at least three samples per axis and a positive aperture.")
        x = y = np.linspace(-half_width_mm, half_width_mm, grid_size)
        X, Y = np.meshgrid(x, y)
        incoming = np.stack([np.zeros_like(X), np.zeros_like(Y), np.ones_like(X)], axis=-1)
        origins = np.column_stack([X.ravel(), Y.ravel(), np.full(X.size, h1)])
        truth = trace_laminate(parameters, model, origins, incoming.reshape(-1, 3), h2)
        data = make_measurements(x, y, incoming, truth['exit_points'][:, :2].reshape(X.shape+(2,)),
                                 truth['exit_directions'].reshape(X.shape+(3,)), h1, h2)
        return data, truth

    parameter_names = ['a', 'b', 'c', 'd', 'e']
    true_parameters = np.array([0.25, -0.15, 0.90, 0.18, 0.55])  # Only simulator/validation use this.
    clean_data, true_trace = simulate_measurements(true_parameters, model)
    print('Rayos asociados:', clean_data['exit_xy'].shape[:2], '= 441 rayos')
    print('Interfaces:', true_trace['intersections'].shape)  # (4,441,3)
    ''')

    section(r"""## Block 9 — Add reproducible Gaussian measurement errors

The noisy observations are
$$q^{obs}=q^{true}+\epsilon_p,\quad
w^{obs}=\frac{w^{true}+\epsilon_d}{\|w^{true}+\epsilon_d\|}.$$
Independent position components have $\sigma_p=0.002$ mm (2 µm); direction-vector
components have $\sigma_d=2\times10^{-5}$ before normalization. At small angles,
the transverse component scale is approximately 20 µrad, not the total angular
RMS. Entrance calibration, indices, thicknesses and reference height remain exact.
Position/direction errors are assumed independent; measurements from two screens
may require a correlated noise model instead. This is one seeded realization.
""", '''
    def add_measurement_noise(data, position_sigma_mm, direction_sigma, seed=7):
        """Return new measurements without changing the clean observations."""
        if min(position_sigma_mm, direction_sigma) < 0:
            raise ValueError("Noise standard deviations cannot be negative.")
        rng = np.random.default_rng(seed)
        noisy_positions = data['exit_xy']+rng.normal(0, position_sigma_mm, data['exit_xy'].shape)
        noisy_directions = data['w_out']+rng.normal(0, direction_sigma, data['w_out'].shape)
        return make_measurements(data['x'], data['y'], data['w_in'], noisy_positions,
                                 noisy_directions, data['h1'], data['h2'])

    sensor_scales = dict(position_mm=0.002, direction=0.00002)
    noisy_data = add_measurement_noise(clean_data, sensor_scales['position_mm'], sensor_scales['direction'])
    ''')

    section(r"""## Block 10 — Define the cost function from external rays

For each ray r, compare the predicted exit position and direction with observations:
$$E(\theta)=\frac1M\sum_{r=1}^{M}\left[
\frac{\|q_r^{pred}(\theta)-q_r^{obs}\|^2}{\sigma_p^2}
+\frac{\|w_r^{pred}(\theta)-w_r^{obs}\|^2}{\sigma_d^2}\right].$$
Division by the sensor scales makes the residuals dimensionless. We use the same
positive weights for clean and noisy fits. For small angular errors the direction
chord approximates the angle. Its three components are not three independent
angular measurements, so this objective is an approximate weighting model, not
an exact likelihood or a confidence-interval calculation.

`least_squares` minimizes half the sum of squared residuals; our reported E is
twice that cost. There is no extra smoothing term: the five-parameter shape family
already restricts the geometry, and normal thickness/reference height are exact.
""", '''
    def measurement_residuals(parameters, data, model, scales):
        """Return one flat residual vector; no truth geometry enters this function."""
        origins, incoming = entrance_bundle(data)
        prediction = trace_laminate(parameters, model, origins, incoming, data['h2'])
        position_error = (prediction['exit_points'][:, :2]-data['exit_xy'].reshape(-1, 2))/scales['position_mm']
        direction_error = (prediction['exit_directions']-data['w_out'].reshape(-1, 3))/scales['direction']
        return np.r_[position_error.ravel(), direction_error.ravel()]/np.sqrt(len(origins))

    def measurement_energy(parameters, data, model, scales):
        """Mean weighted external-ray discrepancy, E(theta)."""
        residual = measurement_residuals(parameters, data, model, scales)
        return float(residual @ residual)
    ''')

    section(r"""## Block 11 — Fit all interfaces through the shared base shape

Solve $\min_{\theta_{min}\leq\theta\leq\theta_{max}}E(\theta)$, keeping indices,
thicknesses and $z_{ref}$ fixed. The initial guess is a flat laminate ($\theta=0$).
Bounds keep the demo in a mild-curvature regime; they are supplied independently
of the true coefficients. All four interfaces change together at each iteration.
This is a local nonlinear optimizer; successful termination alone does not prove
global uniqueness or that the chosen surface family matches a real object.
""", '''
    def fit_laminate(data, model, initial_parameters, lower_bounds, upper_bounds, scales):
        """Fit five shape coefficients and return named results; write no files."""
        if scales['position_mm'] <= 0 or scales['direction'] <= 0:
            raise ValueError("Residual weighting scales must be positive.")
        optimization = least_squares(
            measurement_residuals, np.array(initial_parameters, dtype=float, copy=True),
            args=(data, model, scales), bounds=(lower_bounds, upper_bounds),
            method='trf', jac='3-point', x_scale='jac',
            ftol=1e-11, xtol=1e-11, gtol=1e-11, max_nfev=150,
        )
        if not optimization.success:
            raise RuntimeError(optimization.message)
        origins, incoming = entrance_bundle(data)
        prediction = trace_laminate(optimization.x, model, origins, incoming, data['h2'])
        return dict(parameters=optimization.x.copy(), prediction=prediction, optimizer=optimization,
                    initial_energy=measurement_energy(initial_parameters, data, model, scales),
                    final_energy=float(2*optimization.cost))

    initial_parameters = np.zeros(5)
    lower_bounds = np.array([-1.0, -1.0, -0.2, -0.6, -0.2])
    upper_bounds = np.array([ 1.0,  1.0,  1.5,  0.6,  1.5])
    clean_fit = fit_laminate(clean_data, model, initial_parameters, lower_bounds, upper_bounds, sensor_scales)
    noisy_fit = fit_laminate(noisy_data, model, initial_parameters, lower_bounds, upper_bounds, sensor_scales)
    fits = {'sin_ruido': clean_fit, 'con_ruido': noisy_fit}
    table = ['| Parámetro (mm) | Real | Inicial | Sin ruido | Con ruido |', '|---|---:|---:|---:|---:|']
    for i, name in enumerate(parameter_names):
        table.append(f"| {name} | {true_parameters[i]:.6f} | 0 | {clean_fit['parameters'][i]:.6f} | {noisy_fit['parameters'][i]:.6f} |")
    display(Markdown('\\n'.join(table)))
    for label, fit in fits.items():
        print(label, 'E inicial / final:', fit['initial_energy'], fit['final_energy'])
    ''')

    section(r"""## Block 12 — Validate geometry at physical coordinates, including a denser grid

For reconstructed point $P_i^{rec}$, evaluate the true interface graph at that
point's **physical XY**, then compute
$$e_i=P_{i,z}^{rec}-H_{D_i}^{true}(P_{i,x}^{rec},P_{i,y}^{rec}).$$
The height RMSE is $\sqrt{\operatorname{mean}(e_i^2)}$. This avoids comparing
different physical XY locations as if they were identical. A separate 41×41
entrance grid evaluates the fitted shapes beyond the 21×21 fitting samples.
This validates a synthetic experiment; truth-based height errors are unavailable
for real measurements unless an independent reference shape is measured.
""", '''
    def geometry_errors(prediction, true_parameters, true_model):
        """Return per-interface physical height errors in mm."""
        errors = []
        for i, points in enumerate(prediction['intersections']):
            true_height, _ = offset_height_normal(true_parameters, points[:, 0], points[:, 1],
                                                   true_model['offsets_mm'][i], true_model)
            errors.append(points[:, 2]-true_height)
        return np.stack(errors)

    dense_data, dense_truth = simulate_measurements(true_parameters, model, grid_size=41)
    dense_origins, dense_incoming = entrance_bundle(dense_data)
    validation = {}
    table = ['| Interfaz | RMS sin ruido (µm) | RMS con ruido (µm) |', '|---|---:|---:|']
    for label, fit in fits.items():
        dense_prediction = trace_laminate(fit['parameters'], model, dense_origins, dense_incoming, dense_data['h2'])
        errors = geometry_errors(dense_prediction, true_parameters, model)
        validation[label] = dict(prediction=dense_prediction, height_errors_mm=errors,
                                  height_rmse_um=1000*np.sqrt(np.mean(errors**2, axis=1)))
    for i in range(len(model['offsets_mm'])):
        table.append(f"| S{i+1} | {validation['sin_ruido']['height_rmse_um'][i]:.5f} | {validation['con_ruido']['height_rmse_um'][i]:.5f} |")
    display(Markdown('\\n'.join(table)))
    ''')

    section(r"""## Block 13 — Check which parameters the observations actually distinguish

The Jacobian $J_{ij}=\partial r_i/\partial\theta_j$ describes the weighted
measurement sensitivity. Its singular values reveal locally weak parameter
combinations. Five well-separated, nonzero singular values support local recovery
of these five coefficients under this setup. This does not establish uniqueness
for every multilayer model, and changing the shape family can change observability.

For a flat stack, moving all interfaces along Z leaves the observed rays unchanged.
The second calculation demonstrates why fixing $z_{ref}$ is a geometric input,
not something the flat-slab optical data can determine.
""", '''
    singular_values = np.linalg.svd(clean_fit['optimizer'].jac, compute_uv=False)
    sensitivity_rank = int(np.sum(singular_values > singular_values[0]*1e-8))
    sensitivity_condition = float(singular_values[0]/singular_values[-1])
    print('Valores singulares:', singular_values)
    print('Rango local / parámetros libres:', sensitivity_rank, '/ 5')
    print('Condición de sensibilidad:', sensitivity_condition)

    shifted_model = make_model(model['thicknesses_mm'], model['indices'], reference_z_mm=12.0)
    flat_a = trace_laminate(np.zeros(5), model, dense_origins, dense_incoming, 35.0)
    flat_b = trace_laminate(np.zeros(5), shifted_model, dense_origins, dense_incoming, 35.0)
    print('Cambio de posición de salida al trasladar la lámina plana (mm):',
          np.max(abs(flat_a['exit_points']-flat_b['exit_points'])))
    ''')

    section(r"""## Block 14 — Independent physics and geometry checks

Besides fit accuracy, check: (1) unit ray directions; (2) constant normal layer
thickness; (3) tangential Snell momentum, $(n_iw_i-n_{i+1}w_{i+1})\times N_i=0$;
(4) known analytic transmission through a **tilted parallel-plane stack**.

For parallel planes the normal is constant. Each internal direction is obtained
directly from its tangential component relative to the first incident ray, and
its travel length across layer j is $t_j/(w_j\cdot N)$. Summing these displacements
gives an analytic reference for the numerical intersection/tracing algorithm.
All checks run with ordinary assertions, directly in this notebook.
""", '''
    def analytic_tilted_stack(parameters, model, origins, exit_plane_z_mm):
        """Independent closed-form reference for +Z incidence on parallel planes."""
        normal = base_normal(parameters, np.array([0.0]), np.array([0.0]), model)[0]
        incoming = np.array([0.0, 0.0, 1.0])
        tangent_in = incoming-(incoming @ normal)*normal
        points = np.column_stack([origins[:, :2], base_height(parameters, origins[:, 0], origins[:, 1], model)])
        for thickness, index in zip(model['thicknesses_mm'], model['indices'][1:-1]):
            tangent = model['indices'][0]/index*tangent_in
            direction = tangent+np.sqrt(1-tangent @ tangent)*normal
            points = points+(thickness/(direction @ normal))*direction
        # Both exterior media are air; the final direction is the incident one.
        return points+(exit_plane_z_mm-points[:, 2])[:, None]*incoming

    # Check exact normal spacing at shared foot coordinates, not along ray paths.
    u, v = np.meshgrid(np.linspace(-15, 15, 11), np.linspace(-15, 15, 11))
    offset_meshes = np.stack([offset_points(true_parameters, u, v, D, model) for D in model['offsets_mm']])
    distances = np.linalg.norm(np.diff(offset_meshes, axis=0), axis=-1)
    np.testing.assert_allclose(distances, np.broadcast_to(model['thicknesses_mm'][:, None, None], distances.shape), atol=1e-12)
    # Check that the inverse XY mapping evaluates the same offset geometry.
    for offset, mesh in zip(model['offsets_mm'], offset_meshes):
        height, normal = offset_height_normal(true_parameters, mesh[..., 0], mesh[..., 1], offset, model)
        np.testing.assert_allclose(height, mesh[..., 2], atol=2e-11)
        np.testing.assert_allclose(normal, base_normal(true_parameters, u, v, model), atol=2e-12)
    np.testing.assert_allclose(np.linalg.norm(true_trace['directions'], axis=-1), 1, atol=1e-13)
    for i, normal in enumerate(true_trace['normals']):
        momentum = model['indices'][i]*true_trace['directions'][i]-model['indices'][i+1]*true_trace['directions'][i+1]
        np.testing.assert_allclose(np.cross(momentum, normal), 0, atol=1e-13)
    plane_parameters = np.array([.3, -.2, 0., 0., 0.])
    numerical_plane = trace_laminate(plane_parameters, model, dense_origins, dense_incoming, 35.)
    analytic_plane = analytic_tilted_stack(plane_parameters, model, dense_origins, 35.)
    np.testing.assert_allclose(numerical_plane['exit_points'], analytic_plane, atol=2e-10)
    np.testing.assert_allclose(numerical_plane['exit_directions'], dense_incoming, atol=1e-13)
    np.testing.assert_allclose(flat_a['exit_points'], flat_b['exit_points'], atol=1e-13)
    np.testing.assert_allclose(clean_fit['parameters'], true_parameters, atol=1e-6)
    assert sensitivity_rank == 5
    for fit in fits.values():
        assert fit['final_energy'] < fit['initial_energy']
        assert np.count_nonzero(fit['optimizer'].active_mask) == 0
    np.testing.assert_array_equal(clean_data['w_in'][..., :2], 0)
    np.testing.assert_array_equal(clean_data['w_in'][..., 2], 1)
    print('Verificaciones físicas, geométricas, de recuperación y sensibilidad: correctas.')
    ''')

    section(r"""## Block 15 — Plot the reconstructed laminate and internal rays

Colored meshes show all four recovered interfaces; dark wireframes show the known
synthetic truth at corresponding base foot coordinates. Purple paths contain the
entrance segment, every internal segment, and the outgoing segment to $h_2$.
The geometry uses centimetres on all axes and equal physical scale. Each clean/noisy
reconstruction is a separate interactive figure. Plot construction returns a new
figure and does not modify the model or data.
""", '''
    def geometry_figure(parameters, true_parameters, model, data, prediction, title):
        """Create one independently exportable geometry plot, with Spanish labels."""
        fig = go.Figure()
        u, v = np.meshgrid(np.linspace(-15, 15, 31), np.linspace(-15, 15, 31))
        colors = ['#16878a', '#55b4ba', '#e6bd65', '#dc8b28']
        for i, (offset, color) in enumerate(zip(model['offsets_mm'], colors)):
            recovered = offset_points(parameters, u, v, offset, model)/10
            exact = offset_points(true_parameters, u, v, offset, model)/10
            fig.add_trace(go.Surface(x=recovered[..., 0], y=recovered[..., 1], z=recovered[..., 2],
                                     name=f'S{i+1}: reconstrucción', showlegend=True, opacity=.65,
                                     colorscale=[[0, color], [1, color]], showscale=False,
                                     hovertemplate='X=%{x:.3f} cm<br>Y=%{y:.3f} cm<br>Z=%{z:.5f} cm<extra></extra>'))
            wire_x, wire_y, wire_z = [], [], []
            for axis in (0, 1):
                for j in range(0, len(u), 5):
                    section = (j, slice(None)) if axis == 0 else (slice(None), j)
                    for values, coordinates in zip((wire_x, wire_y, wire_z), np.moveaxis(exact[section], -1, 0)):
                        values.extend(coordinates.tolist()+[None])
            fig.add_trace(go.Scatter3d(x=wire_x, y=wire_y, z=wire_z, mode='lines',
                                       name=f'S{i+1}: exacta', line=dict(color='#243746', width=2), hoverinfo='skip'))
        origins, _ = entrance_bundle(data)
        ray_x, ray_y, ray_z = [], [], []
        ny, nx = len(data['y']), len(data['x'])
        for row in np.linspace(2, ny-3, 3, dtype=int):
            for col in np.linspace(2, nx-3, 3, dtype=int):
                index = row*nx+col
                ray = np.vstack([origins[index], prediction['intersections'][:, index], prediction['exit_points'][index]])/10
                ray_x.extend(ray[:, 0].tolist()+[None])
                ray_y.extend(ray[:, 1].tolist()+[None])
                ray_z.extend(ray[:, 2].tolist()+[None])
        fig.add_trace(go.Scatter3d(x=ray_x, y=ray_y, z=ray_z, mode='lines', name='Rayos calculados',
                                   line=dict(color='#a04d9a', width=3), hoverinfo='skip'))
        fig.update_layout(title=title, template='plotly_white', height=760,
                          scene=dict(xaxis_title='X (cm)', yaxis_title='Y (cm)', zaxis_title='Z (cm)',
                                     aspectmode='data', camera=dict(eye=dict(x=1.6, y=-1.9, z=1.1))),
                          legend=dict(orientation='h', y=-.05), margin=dict(l=20, r=30, t=80, b=100))
        return fig

    figures = {}
    for label, fit in fits.items():
        fig = geometry_figure(fit['parameters'], true_parameters, model, clean_data, fit['prediction'],
                               f'Vidrio laminado: cuatro interfaces — {label.replace("_", " ")}')
        figures[f'geometria_{label}'] = fig
        fig.show(config=PLOT_CONFIG)
    ''')

    section(r"""## Block 16 — Plot each interface's height error separately

Each figure plots $1000e_i$ in µm over the **physical reconstructed XY** positions
from the denser validation grid. The geometry error is small compared with the
centimetre-scale part; the mixed-unit error figures use a display aspect ratio to
make it visible. Their Z axis is error, not the physical height of an interface.
The clean and noisy height RMSE values are listed in Block 12.
""", '''
    def height_error_figure(points, errors_mm, shape, interface_number):
        """Create a separate error surface; no export or display side effects."""
        limit = max(float(np.max(abs(errors_mm)))*1000, 1e-9)
        fig = go.Figure(go.Surface(x=points[:, 0].reshape(shape)/10,
                                   y=points[:, 1].reshape(shape)/10,
                                   z=errors_mm.reshape(shape)*1000,
                                   colorscale='RdBu_r', cmin=-limit, cmax=limit,
                                   colorbar=dict(title='Error (µm)'),
                                   hovertemplate='X=%{x:.3f} cm<br>Y=%{y:.3f} cm<br>Error=%{z:.4f} µm<extra></extra>'))
        fig.update_layout(title=f'Error de altura — interfaz S{interface_number} — mediciones con ruido',
                          template='plotly_white', height=650,
                          scene=dict(xaxis_title='X (cm)', yaxis_title='Y (cm)', zaxis_title='Error (µm)',
                                     aspectmode='manual', aspectratio=dict(x=1, y=1, z=.5)))
        return fig

    dense_shape = (len(dense_data['y']), len(dense_data['x']))
    for i in range(len(model['offsets_mm'])):
        fig = height_error_figure(validation['con_ruido']['prediction']['intersections'][i],
                                   validation['con_ruido']['height_errors_mm'][i], dense_shape, i+1)
        figures[f'error_interfaz_{i+1}'] = fig
        fig.show(config=PLOT_CONFIG)
    ''')

    section(r"""## Block 17 — Inspect external residuals and the total vertical height map

The residual maps compare predicted rays against noisy observations: exit-position
errors are shown in µm and transverse direction errors in µrad-scale units.
They do not measure geometric truth error.

The total height map is $Z_{last}-Z_{first}$ **along matched rays**, in cm. It
need not equal the constant 0.676 cm normal thickness: the ray intersects the
curved interfaces at different normal foot coordinates.
""", '''
    def ray_residual_figure(data, prediction):
        """Create residual maps in the incoming-ray coordinate grid."""
        shape = data['exit_xy'].shape[:2]
        position = (prediction['exit_points'][:, :2]-data['exit_xy'].reshape(-1, 2))*1000
        direction = (prediction['exit_directions']-data['w_out'].reshape(-1, 3))*1e6
        maps = [position[:, 0], position[:, 1], direction[:, 0], direction[:, 1]]
        titles = ['Posición X (µm)', 'Posición Y (µm)', 'Dirección X (µrad aprox.)', 'Dirección Y (µrad aprox.)']
        fig = make_subplots(rows=2, cols=2, subplot_titles=titles)
        for i, values in enumerate(maps):
            limit = max(float(np.max(abs(values))), 1e-9)
            fig.add_trace(go.Heatmap(x=data['x']/10, y=data['y']/10, z=values.reshape(shape),
                                     colorscale='RdBu_r', zmin=-limit, zmax=limit, showscale=False),
                          row=i//2+1, col=i%2+1)
        fig.update_xaxes(title_text='x de entrada (cm)')
        fig.update_yaxes(title_text='y de entrada (cm)')
        fig.update_layout(title='Residuos de los rayos de salida — mediciones con ruido',
                          template='plotly_white', height=720)
        return fig

    figures['residuos_salida'] = ray_residual_figure(noisy_data, noisy_fit['prediction'])
    figures['residuos_salida'].show(config=PLOT_CONFIG)
    intersections = noisy_fit['prediction']['intersections']
    total_height_map_mm = (intersections[-1, :, 2]-intersections[0, :, 2]).reshape(noisy_data['exit_xy'].shape[:2])
    fig = go.Figure(go.Heatmap(x=noisy_data['x']/10, y=noisy_data['y']/10,
                               z=total_height_map_mm/10, colorscale='Viridis',
                               colorbar=dict(title='Separación Z (cm)')))
    fig.update_layout(title='Separación vertical total por rayo — vidrio laminado con ruido',
                      xaxis_title='x de entrada (cm)', yaxis_title='y de entrada (cm)',
                      template='plotly_white', height=620, yaxis=dict(scaleanchor='x'))
    figures['mapa_altura_total'] = fig
    fig.show(config=PLOT_CONFIG)
    ''')

    section(r"""## Block 18 — Save named results and use the model with real measurements

The inverse problem needs external ray data, known indices/thicknesses, a calibrated
reference height, and a justified surface family. No internal rays or true surface
coefficients are needed by `fit_laminate`. For measured data, construct the same
dictionary with `make_measurements`, then call `fit_laminate` as in Block 11.

`results` below gathers the outputs. NPZ stores arrays in **mm**; JSON stores the
known constants and scalar diagnostics. HTML figures preserve interactive rotation.
Truth arrays/parameters are saved separately and clearly labeled for this demo.
The raw SciPy optimization objects remain in memory and are not serialized.
""", '''
    results = dict(model=model, measurements=dict(clean=clean_data, noisy=noisy_data),
                   fits=fits, validation=validation, figures=figures,
                   total_height_map_mm=total_height_map_mm,
                   sensitivity=dict(singular_values=singular_values, rank=sensitivity_rank,
                                    condition=sensitivity_condition))
    metadata = {key: value.tolist() if isinstance(value, np.ndarray) else value
                for key, value in model.items()}
    metadata['sensor_scales'] = sensor_scales
    metadata['seed'] = 7
    metadata['parameter_names'] = parameter_names
    metadata['lower_bounds'] = lower_bounds.tolist()
    metadata['upper_bounds'] = upper_bounds.tolist()
    metadata['initial_parameters'] = initial_parameters.tolist()
    metadata['sensitivity_singular_values'] = singular_values.tolist()
    metadata['sensitivity_rank'] = sensitivity_rank
    metadata['sensitivity_condition'] = sensitivity_condition
    for label, fit in fits.items():
        metadata[label] = dict(parameters=fit['parameters'].tolist(), initial_energy=fit['initial_energy'],
                                final_energy=fit['final_energy'], success=bool(fit['optimizer'].success),
                                height_rmse_um=validation[label]['height_rmse_um'].tolist())
        np.savez_compressed(OUTPUT/f'reconstruccion_{label}.npz', parameters=fit['parameters'],
                            intersections_mm=fit['prediction']['intersections'],
                            directions=fit['prediction']['directions'],
                            exit_points_mm=fit['prediction']['exit_points'])
    np.savez_compressed(OUTPUT/'mediciones_sin_ruido.npz', **clean_data)
    np.savez_compressed(OUTPUT/'mediciones_con_ruido.npz', **noisy_data)
    np.savez_compressed(OUTPUT/'verdad_simulada.npz', parameters=true_parameters,
                        intersections_mm=true_trace['intersections'])
    (OUTPUT/'configuracion_y_resultados.json').write_text(json.dumps(metadata, indent=2), encoding='utf-8')
    for name, figure in figures.items():
        figure.write_html(OUTPUT/f'{name}.html', include_plotlyjs=True, config=PLOT_CONFIG)
    print('Resultados y figuras:', OUTPUT.resolve())
    # Example: results['fits']['con_ruido']['prediction']['intersections'][2]
    # gives the recovered physical points on interface S3, shape (441,3), in mm.
    ''')

    section(r"""### Block 18b — Reconstruct from saved measurements without reading truth

    A real-data workflow should receive only the external observations and the
    independently calibrated model constants. This cell reloads those two files
    and reconstructs again, without opening `verdad_simulada.npz` or using the true
    coefficients. In your experiment, replace the measurement file with your own
    calibrated arrays of the same shapes and preserve ray correspondence.

    The unknowns remain the five coefficients of F. The measured reference height,
    layer thicknesses and indices are fixed inputs; no error map relative to the
    true surface is available in the experimental workflow unless you independently
    measure that surface.
    """, '''
    with np.load(OUTPUT/'mediciones_con_ruido.npz', allow_pickle=False) as archive:
        loaded_data = make_measurements(**{key: archive[key] for key in archive.files})
    loaded_metadata = json.loads((OUTPUT/'configuracion_y_resultados.json').read_text(encoding='utf-8'))
    calibrated_model = make_model(loaded_metadata['thicknesses_mm'], loaded_metadata['indices'],
                                  loaded_metadata['reference_z_mm'], loaded_metadata['scale_mm'])
    loaded_fit = fit_laminate(loaded_data, calibrated_model, loaded_metadata['initial_parameters'],
                              loaded_metadata['lower_bounds'], loaded_metadata['upper_bounds'],
                              loaded_metadata['sensor_scales'])
    np.testing.assert_allclose(loaded_fit['parameters'], noisy_fit['parameters'], atol=1e-8)
    print('Coeficientes recuperados únicamente desde mediciones y calibración:', loaded_fit['parameters'])
    ''')

    section(r"""## Block 19 — Download independent high-resolution PNG figures

The camera button on every plot exports a PNG at **3200×2000 pixels**. Setting
`EXPORT_PNG=True` also saves every figure in `output/laminated_glass/png` and
packages them in a ZIP. This optional rendering step requires Kaleido and an
available Chrome/Chromium installation and may take a few minutes. It does not
rerun optimization. Set the flag to False if you only need numerical results.
""", '''
    EXPORT_PNG = True
    if EXPORT_PNG:
        from zipfile import ZipFile, ZIP_DEFLATED
        png_folder = OUTPUT/'png'
        png_folder.mkdir(exist_ok=True)
        png_files = []
        for name, figure in figures.items():
            path = png_folder/f'{name}.png'
            figure.write_image(path, width=1600, height=1000, scale=2)
            if path.stat().st_size < 24:
                raise RuntimeError(f'Error al exportar {path}')
            png_files.append(path)
            display(Markdown(f'[Descargar {name}]({path.as_posix()})'))
        with ZipFile(OUTPUT/'figuras_alta_calidad.zip', 'w', ZIP_DEFLATED) as archive:
            for path in png_files:
                archive.write(path, arcname=path.name)
        print('Imágenes exportadas:', len(png_files))
    ''')

    cells.append(nbformat.v4.new_markdown_cell("""## Interpretation and next steps

This demonstrates recovery **within the assumed five-parameter shape family**,
with exact indices, thicknesses and one exact reference height. The noisy/clean
comparison does not quantify instrument accuracy or uncertainty in those inputs.
The dense validation grid tests sampling, but it still uses the same synthetic
shape family and physics. Real deployment needs independently measured validation.

More complex base surfaces, uncertain thicknesses, or jointly estimated material
indices introduce additional unknowns and may require new information. Multiple
illumination directions can help distinguish parameter effects, but all exposures
must fit the same physical base surface. Small residuals and local full rank do
not by themselves prove globally unique geometry. Reflection would require a
different ray-branch model; this notebook reconstructs transmitted laminates.
"""))
    notebook = nbformat.v4.new_notebook(cells=cells)
    notebook.metadata['kernelspec'] = dict(display_name='Python (project .venv)', language='python', name='python3')
    notebook.metadata['language_info'] = dict(name='python', version='3.13')
    target = Path(__file__).resolve().parents[1]/'laminated_glass_reconstruction.ipynb'
    nbformat.write(notebook, target)
    print(f'Wrote {target.name}: {len(cells)} cells.')


if __name__ == '__main__':
    build()
