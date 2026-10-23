"""Generate the documented notebook from ordered Markdown/code blocks.

Run from the project root. This intentionally overwrites geometria_optica.ipynb;
edit the notebook directly for experiments and only rebuild when that is wanted.
"""
from pathlib import Path
from textwrap import dedent

import nbformat as nbf


def build():
    """Assemble a readable walkthrough without duplicating the reusable solver."""
    cells = []

    def markdown(text):
        """Append an explanatory block with indentation removed."""
        cells.append(nbf.v4.new_markdown_cell(dedent(text).strip()))

    def code(text):
        """Append an executable block with indentation removed."""
        cells.append(nbf.v4.new_code_cell(dedent(text).strip()))

    markdown(r'''
    # Two-interface reconstruction of glass from ray data

    **Air (n=1.00) → effective glass (n=1.52) → air (n=1.00)**

    This notebook implements the two-unknown-surface formulation of Rubinstein &
    Wolansky (2001), *Reconstruction of Optical Surfaces from Ray Data*,
    [DOI: 10.1007/s10043-001-0281-4](https://doi.org/10.1007/s10043-001-0281-4).
    We minimize the squared residuals of Eqs. (4)–(7), following the cost-function
    approach in Section 3 and its extension in Section 4.

    The laminate is treated as one homogeneous material. Both **outer interfaces**
    are unknown. All positions are in **mm**. No individual polymer/glass layers
    are reconstructed.

    Run blocks in order with the project's `.venv/Scripts/python.exe` kernel.
    The solver is documented in six `# %%` blocks in `reconstruction.py`, and
    plotting/export is in four blocks in `demo.py`. `README.md` contains the full
    equations, input requirements, and limitations. The notebook remains editable.

    **Start here:** choose parameters in Block 1, then **Run All**. All three
    interactive demos, error maps, convergence results, and the test suite run
    inside this notebook. No terminal commands are necessary.

    The calculation is a chain of functions:
    `measurements → trial heights → physical points → Snell slopes → PDE errors → fitted heights`.
    Each function takes its inputs explicitly and returns a value; no project
    classes or hidden object state are used. File export is a separate step.

    Data are plain Python dictionaries: `data['w_in']` means "incoming directions",
    and `result['p1']` means "reconstructed front points". Arrays use `[row, column]`;
    points use `[row, column, coordinate]`, where coordinate 0/1/2 means X/Y/Z.
    `@` means matrix multiplication; `[..., 2]` selects all Z coordinates;
    `.ravel()` arranges a grid as one vector for the optimizer.
    ''')
    markdown('''
    ## Block 1 — Imports and editable experimental settings

    The default uses 441 matched rays. Set `CASE = "planes"` for two tilted planes,
    or keep `"curved"` for two gentle quadratic surfaces. `GRID_SIZE` must be odd
    so a central ray can supply both reference heights. The broad height brackets
    are independent geometric priors, not fitted truth parameters.
    ''')
    code('''

    from pathlib import Path
    import inspect
    import json
    import numpy as np
    import plotly.io as pio
    from IPython.display import Code, Markdown, display

    from reconstruction import (
        ray_shape, save_ray_data, load_ray_data, surface_points, paper_rhs,
        pde_residuals, pde_energy, snell_slopes, inspect_reconstruction,
        make_ray_data, make_anchors, prepare_system, reconstruct,
        simulate, surface_errors,
    )
    from demo import demo_surfaces, demo_bounds, make_figure, write_html, run_demo
    from plots import make_error_figures, export_figures, NAMES, CONFIG

    # VS Code and JupyterLab support this interactive Plotly MIME representation.
    pio.renderers.default = "plotly_mimetype"
    pio.renderers['plotly_mimetype'].config = CONFIG
    CASE = "curved"
    GRID_SIZE = 41
    HALF_WIDTH_MM = 15.0
    F_BOUNDS_MM, G_BOUNDS_MM = demo_bounds(CASE)
    OUTPUT = Path("output")
    OUTPUT.mkdir(exist_ok=True)
    ''')
    markdown(r'''
    ## Block 2 — Choose the known sample (used only for simulation and validation)

    For the curved example, the physical surface graphs are:

    $$F(X,Y)=10+0.015X-0.010Y+0.002X^2+0.0015Y^2,$$
    $$G(X,Y)=16-0.010X+0.018Y+0.001X^2+0.002Y^2.$$

    The capital coordinates are physical coordinates. These coefficients are
    **never passed to the inverse solver**. The solver has one free height per
    sampled ray per surface (apart from the two anchors), not a quadratic fit.
    ''')
    code('''
    front, back = demo_surfaces(CASE)
    print("Known front:", front)
    print("Known back: ", back)
    ''')
    markdown('''
    ## Block 3 — Generate external measurements by independent ray tracing

    Rays start on `z=0` over a 30×30 mm (3×3 cm) square; they are measured again on `z=35`.
    Every incoming direction is exactly `(0, 0, 1)`: a known collimated source
    parallel to +Z. Refraction at each surface determines subsequent directions.
    Analytic ray/quadric intersections plus vector Snell refraction generate the
    observations. The default has no noise; Block 10 adds measurement noise.

    The two anchor heights are extracted here from the synthetic sample to mimic
    independent calibration. For real glass you must supply those values from
    measured geometry or implement other suitable constraints. They are **not**
    two heights at a common XY point: they belong to the same matched ray.
    ''')
    code('''
    data, anchors, truth = simulate(front, back, grid_size=GRID_SIZE, half_width=HALF_WIDTH_MM)
    np.testing.assert_array_equal(data['w_in'][..., :2], 0)
    np.testing.assert_array_equal(data['w_in'][..., 2], 1)
    print(f"Indices: {data['n1']:.2f} / {data['n2']:.2f} / {data['n3']:.2f}")
    print("Grid:", ray_shape(data), "  Rays:", np.prod(ray_shape(data)))
    print("Known calibration:", anchors)
    # Save measurements separately: the file contains neither surfaces nor internal rays.
    save_ray_data(data, OUTPUT / f"{CASE}_measurements.npz")
    ''')
    markdown(r'''
    ## Block 4 — Relate ray labels to physical interface points

    Let $(x,y)$ label each incoming ray; $s=(α/γ,β/γ)$,
    $t=(a/c,b/c)$, and $q=(ξ,η)$ be its measured exit point.
    The unknown fields $f(x,y),g(x,y)$ are **intersection heights**.

    $$P_1=((x,y)+s(f-h_1),f),\quad
    P_2=(q+t(g-h_2),g),\quad w_2=(P_2-P_1)/\|P_2-P_1\|.$$

    The code below makes the same initial guess used by the optimizer: two flat
    height fields at the anchor values. The true surfaces are not used here.
    ''')
    code('''
    system = prepare_system(data)
    f_initial = np.full(ray_shape(data), anchors['f'])
    g_initial = np.full(ray_shape(data), anchors['g'])
    p1_initial, p2_initial, w2_initial = surface_points(system, f_initial, g_initial)
    print("Initial physical front mesh shape:", p1_initial.shape)
    print("Initial PDE slope RMS:", np.sqrt(np.mean(
        pde_residuals(system, f_initial, g_initial)**2)))
    initial_energy = pde_energy(system, f_initial, g_initial)
    print("Initial loss:", initial_energy)
    # Inspect the center ray: incoming direction and its two trial intersections.
    center_index = anchors['row'] * len(data['x']) + anchors['col']
    print("Trial front point (mm):", p1_initial[center_index])
    print("Trial back point (mm): ", p2_initial[center_index])
    print("Trial internal direction:", w2_initial[center_index])
    ''')
    markdown(r'''
    ## Block 5 — Inspect the exact equations being solved

    Snell's law provides physical slopes $u=∇F$ and $v=∇G$.
    The chain rule converts them to derivatives in incoming-ray coordinates:

    $$e_{fx}=\frac{u_1+(f-h_1)u\cdot\partial_xs}{1-u\cdot s},\qquad
    e_{fy}=\frac{u_2+(f-h_1)u\cdot\partial_ys}{1-u\cdot s},$$
    $$e_{gx}=\frac{v\cdot\partial_xq+(g-h_2)v\cdot\partial_xt}{1-v\cdot t},\qquad
    e_{gy}=\frac{v\cdot\partial_yq+(g-h_2)v\cdot\partial_yt}{1-v\cdot t}.$$

    These are Eqs. (4)–(7). The implementation shown below is the actual function
    used by the solver. `snell_slopes` computes the physical slopes at either
    interface. `paper_rhs` then converts those slopes to ray-grid derivatives.
    These two steps are separate functions so you can inspect them independently.
    ''')
    code('''
    # Display the live source so the formulas are visible without duplicating them.
    display(Code(inspect.getsource(snell_slopes), language="python"))
    display(Code(inspect.getsource(paper_rhs), language="python"))
    ''')
    markdown(r'''
    ## Block 6 — Minimize the joint PDE cost

    $$E=\frac{1}{|\Omega|}\int_\Omega
    \left[(f_x-e_{fx})^2+(f_y-e_{fy})^2+
    (g_x-e_{gx})^2+(g_y-e_{gy})^2\right]\,dx\,dy.$$

    Second-order differences and trapezoidal area weights discretize this energy.
    Sparse nonlinear least squares fits both surfaces jointly. The two anchors
    are fixed exactly by removing them from the unknown vector. No additional
    boundary heights or curvature coefficients are supplied. A 21×21 grid has
    880 unknown values and 1764 residuals.
    ''')
    code('''
    result = reconstruct(data, anchors, f_bounds=F_BOUNDS_MM, g_bounds=G_BOUNDS_MM)
    print(json.dumps(result['diagnostics'], indent=2))
    inspection = inspect_reconstruction(data, result, front, back)
    print("Loss before:", initial_energy)
    print("Loss after: ", inspection['energy'])
    assert inspection['energy'] < initial_energy
    assert result['f'][anchors['row'], anchors['col']] == anchors['f']
    assert result['g'][anchors['row'], anchors['col']] == anchors['g']
    # p1 and p2 are the recovered PHYSICAL meshes for plotting or export.
    np.savez_compressed(OUTPUT / f"{CASE}_reconstruction.npz",
                        f=result['f'], g=result['g'], p1=result['p1'], p2=result['p2'])
    ''')
    markdown('''
    ## Block 7 — Compare the reconstruction with the known physical graphs

    Error is reconstructed Z minus known Z at each reconstructed physical XY
    coordinate. The Snell diagnostics separately compare refracted directions
    using normals obtained from the recovered meshes. Inspect convergence and
    whether any bounds are active before interpreting a solution.

    Clean synthetic errors reflect finite-difference discretization and optimizer
    tolerance. They are **not** a claim of nanometre accuracy on real laminated glass.
    ''')
    code('''
    errors = surface_errors(result, front, back)
    metrics = {**result['diagnostics'], **errors, "ray_count": int(np.prod(ray_shape(data))),
               "case": CASE, "grid_size": GRID_SIZE, "anchors": anchors,
               "front_truth": front, "back_truth": back,
               "f_bounds_mm": F_BOUNDS_MM, "g_bounds_mm": G_BOUNDS_MM,
               "spot_noise_mm": 0.0, "direction_noise_rad": 0.0, "seed": 7}
    for interface in ["front", "back"]:
        print(f"{interface.capitalize()} height RMSE: "
              f"{errors[interface + '_height_rmse_mm']*1000:.6f} micrometres")
    (OUTPUT / f"{CASE}_metrics.json").write_text(json.dumps(metrics, indent=2), encoding="utf-8")
    # Convenient named arrays for inspecting individual rays or making new plots.
    front_points = result['p1']                       # shape (ny,nx,3), mm
    back_points = result['p2']                        # shape (ny,nx,3), mm
    internal_directions = inspection['internal_directions']
    front_error_mm = inspection['height_errors_mm']['front']
    back_error_mm = inspection['height_errors_mm']['back']
    residual_maps = inspection['residual_maps']       # fx, fy, gx, gy
    print("Available residual maps:", list(residual_maps))
    ''')
    markdown('''
    ## Block 8 — Rotate the reconstructed glass freely

    **Drag** to orbit, **scroll** to zoom, and use the toolbar to pan or reset.
    The left view shows both reconstructed interfaces, known wireframes, and sample
    ray paths. The right view colors each physical surface by its height error.
    Both views use the same physical scale on X, Y, and Z; Z is not exaggerated.
    Toggle items by clicking the legend. The two view cameras operate independently.
    ''')
    code('''
    figure = make_figure(data, result, front, back,
                         title=f"{NAMES[CASE]} | n = 1.00 / 1.52 / 1.00")
    separate_figures = dict(geometry=figure, **make_error_figures(result, front, back))
    export_figures(separate_figures, OUTPUT, CASE)
    for error_figure in make_error_figures(result, front, back).values():
        error_figure.show()
    html_path = OUTPUT / f"{CASE}_reconstruction.html"
    write_html(figure, html_path, metrics, CASE)
    figure.show(config={"scrollZoom": True, "displaylogo": False})
    print("Standalone offline plot:", html_path.resolve())
    ''')
    markdown('''
    ### Inspect where the four equations are least well satisfied

    Each map shows `computed derivative - Snell target` on the **incoming ray grid**.
    Values close to zero mean that equation is satisfied. These are dimensionless
    slope errors, distinct from height errors in mm. Hover to inspect a sample.
    ''')
    code('''
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    residual_figure = make_subplots(rows=2, cols=2, subplot_titles=list(residual_maps))
    limit = max(float(np.max(abs(field))) for field in residual_maps.values())
    for index, (name, field) in enumerate(residual_maps.items()):
        residual_figure.add_trace(
            go.Heatmap(x=data['x']/10, y=data['y']/10, z=field, coloraxis="coloraxis", name=name),
            row=index//2 + 1, col=index%2 + 1,
        )
    residual_figure.update_layout(
        title="Residuos de las cuatro ecuaciones en la malla de entrada", height=620,
        coloraxis=dict(colorscale="RdBu_r", cmin=-limit, cmax=limit,
                       colorbar=dict(title="Error de pendiente")),
    )
    residual_figure.update_xaxes(title_text="x de entrada (cm)")
    residual_figure.update_yaxes(title_text="y de entrada (cm)")
    residual_figure.show()
    ''')
    markdown('''
    ## Block 9 — Check that finer sampling reduces numerical error

    This repeats the same **curved** experiment at three grid spacings. We expect
    roughly second-order convergence for clean smooth data. Grid refinement is a
    numerical accuracy check, not a substitute for uncertainty analysis.
    ''')
    code('''
    convergence_front, convergence_back = demo_surfaces("curved")
    convergence = []
    for count in [11, 21, 41]:
        sample, calibration, _ = simulate(convergence_front, convergence_back, grid_size=count, half_width=HALF_WIDTH_MM)
        recovered = reconstruct(sample, calibration, f_bounds=F_BOUNDS_MM, g_bounds=G_BOUNDS_MM)
        error = surface_errors(recovered, convergence_front, convergence_back)
        row = {"grid": count, "spacing_mm": 2*HALF_WIDTH_MM/(count-1), **error}
        convergence.append(row)
        print(f"{count} x {count}: front {error['front_height_rmse_mm']*1e6:.4f} nm, "
              f"back {error['back_height_rmse_mm']*1e6:.4f} nm")
    (OUTPUT / "grid_convergence.json").write_text(json.dumps(convergence, indent=2), encoding="utf-8")
    ''')
    markdown('''
    ## Block 10 — Repeat with measurement noise and with two planes

    We add 2 µm Gaussian noise to each exit-position component and 20 µrad-scale
    component perturbations to exit directions before normalization, with seed 7.
    Input calibration and the reference heights remain exact. Differentiation of
    noisy measurements affects the PDE residual; least squares finds a compromise.
    These results describe this particular noise model, not an instrument specification.

    The last call also exports the simple two-plane example, so both demos are
    available even when the main notebook uses curved surfaces.
    ''')
    code('''
    noisy_run = run_demo("curved", GRID_SIZE, OUTPUT,
                         spot_noise_mm=0.002, direction_noise_rad=0.00002)
    noisy_metrics = noisy_run['metrics']
    print("Noisy curved sample:")
    for interface in ["front", "back"]:
        print(f"  {interface}: {noisy_metrics[interface + '_height_rmse_mm']*1000:.3f} micrometres RMS")
    planes_run = run_demo("planes", GRID_SIZE, OUTPUT)
    print("Additional plots:")
    print((OUTPUT / "curved_noisy_reconstruction.html").resolve())
    print((OUTPUT / "planes_reconstruction.html").resolve())
    # Both results are visible here, as well as in their exported HTML files.
    noisy_run['figure'].show(config={"scrollZoom": True, "displaylogo": False})
    planes_run['figure'].show(config={"scrollZoom": True, "displaylogo": False})

    # One place to access the important outputs after Run All.
    results = {
        'main': dict(figures=separate_figures, measurements=data, anchors=anchors, reconstruction=result,
                     metrics=metrics, inspection=inspection, figure=figure),
        'noisy': noisy_run,
        'planes': planes_run,
        'grid_convergence': convergence,
    }
    # Example: results['noisy']['inspection']['height_errors_mm']['front']
    ''')
    markdown('''
    ## Block 11 — Load measured ray data for a future experiment

    `make_ray_data(...)` returns only external measurements and optical constants. The code
    below demonstrates the format by reloading our exported measurements. Replace
    the filename and supply independently calibrated anchors for an actual sample.
    Ray correspondence and the rectangular entrance-ray grid must be preserved.

    A single downstream screen generally cannot provide both outgoing position
    and direction; two calibrated downstream screens/planes can provide that
    direction by tracking the same ray. If your only extra datum is thickness at
    one common XY point, that is a different constraint from the two ray-height
    anchors used here and needs an extension of this implementation.
    ''')
    code('''
    reloaded = load_ray_data(OUTPUT / f"{CASE}_measurements.npz")
    print("Loaded only these data fields:", list(reloaded))
    # Real-data usage after filling measured arrays and calibration:
    # measured = make_ray_data(x, y, w_in, exit_xy, w_out, h1, h2, 1.0, 1.52, 1.0)
    # reference = make_anchors(row, col, f_measured, g_measured)
    # recovered = reconstruct(measured, reference, f_bounds=(...), g_bounds=(...))
    ''')
    markdown('''
    ## Block 12 — Scope and identifiability

    A parallel glass slab at normal incidence leaves external rays unchanged, so
    those rays cannot reveal its thickness or axial position. The anchors provide
    necessary geometric information in this example. They do not guarantee global
    uniqueness for every optical setup, and the optimizer is local.

    The implementation supports smooth graphs in disjoint z brackets, forward
    transmission, and nonsingular ray maps. It rejects total internal reflection
    and detected local folds. General overhangs, missing rays, unknown indices,
    uncertain anchors, multilayer refraction, and strong measurement noise need
    additional modeling. `g-f` compares heights on the same ray; it is generally
    not the material thickness at a common physical XY point.

    The next block checks physics, planes, curved refinement, noisy data, and an
    intentionally ambiguous normal-incidence slab, directly from the notebook.
    ''')
    markdown('''
    ## Block 13 — Run all automated checks from the notebook

    This includes comparing every recovered height and 3D point in all three demos
    with outputs saved **before the functional rewrite** (tolerance 1e-8 mm).
    It also checks that numerical functions leave their input data unchanged.
    A failing test stops this cell with an error. Successful execution displays OK.

    After Run All, explore `results`, `residual_maps`, `front_error_mm`, or
    `back_error_mm` in a new cell. For example,
    `results['planes']['reconstruction']['p1'][10,10]` gives a physical front point
    for the default 21-by-21 demo.
    ''')
    code('''
    import unittest

    suite = unittest.defaultTestLoader.discover("tests", pattern="test_*.py")
    test_result = unittest.TextTestRunner(verbosity=2).run(suite)
    assert test_result.testsRun > 0, "No tests were discovered. Run from the project folder."
    assert test_result.wasSuccessful(), "A reconstruction test failed; inspect the output above."
    results['tests_passed'] = test_result.testsRun
    print(f"All {test_result.testsRun} checks passed.")
    ''')
    markdown('''
    ## Block 14 — Two planes and a more eccentric curved sample

    The two-plane sample uses different tilts, forming a simple wedge. The new
    `eccentric` sample has stronger, unequal quadratic curvatures and mixed XY
    terms, giving elongated, rotated curvature contours. Here "eccentric" means
    anisotropic curvature, not the eccentricity parameter of a conic surface.
    All lengths and coefficients use the same units as the earlier examples.
    Outgoing rays now extend to the measurement plane at z=35 mm so that the
    refraction is easier to see. Drag the view to look along either side.
    ''')
    code('''
    eccentric_run = run_demo("eccentric", GRID_SIZE, OUTPUT)
    results['eccentric'] = eccentric_run
    for name in ('planes', 'eccentric'):
        experiment = results[name]
        print(name, "front:", experiment['metrics']['front_truth'])
        print(name, "back: ", experiment['metrics']['back_truth'])
        print("Front/back height RMSE (mm):",
              experiment['metrics']['front_height_rmse_mm'],
              experiment['metrics']['back_height_rmse_mm'])
        for error_figure in experiment.get('figures', {}).values():
            if error_figure is not experiment['figure']:
                error_figure.show()
        experiment['figure'].show(config={"scrollZoom": True, "displaylogo": False})
    ''')
    markdown('''
    ## Block 15 — Glass height maps: g − f

    For each matched ray, subtract its entrance-surface height from its
    exit-surface height: `height_map = g - f`. Each figure includes a 2D map
    and an interactive 3D view, with separation in millimetres. The horizontal
    coordinates label incoming rays. The two intersection points usually have
    different physical XY coordinates, so this quantity is not normal thickness
    or vertical thickness evaluated at a common XY point.

    Arrays and figures remain available in `height_maps` and `height_map_figures`.
    For example, `height_maps['eccentric']` is the new curved sample's g-f array.
    ''')
    code('''
    from demo import make_height_map

    height_maps = {}
    height_map_figures = {}
    for name in ('main', 'planes', 'eccentric'):
        experiment = results[name]
        recovered = experiment['reconstruction']
        height_maps[name] = recovered['g'] - recovered['f']
        assert np.all(height_maps[name] > 0)
        figure = make_height_map(experiment['measurements'], recovered,
                                 title=f"{NAMES.get(name, name)}: separación vertical g − f")
        height_map_figures[name] = figure
        figure.show(config={"scrollZoom": True, "displaylogo": False})
        figure.write_html(OUTPUT / f"{name}_height_map.html", include_plotlyjs=True)
        print(name, "minimum / maximum separation (mm):",
              height_maps[name].min(), height_maps[name].max())
    results['height_maps'] = height_maps
    ''')
    markdown('''
    ## Block 16 — Gaussian measurement errors: two horizontal parallel planes

    Here the true interfaces are **Z=10 mm and Z=16 mm**, perpendicular to +Z,
    with constant 6 mm separation. All incident rays are exactly (0,0,1), and
    the true outgoing rays are also (0,0,1). Only the measured outgoing rays are
    perturbed. The default errors are independent, zero-mean Gaussian samples:

    * Exit position: standard deviation **2 µm per X/Y component**.
    * Exit direction: **20 µrad-scale per Cartesian component**, then normalize.

    At small angles the two transverse direction perturbations approximate angular
    errors; their combined angular RMS is approximately sqrt(2) times the component
    scale. Position and direction errors are independent here. Measurements derived
    from two screens may instead have correlated errors; this example assumes
    separately calibrated position and direction measurements. Seed 7 makes the
    experiment repeatable. The input calibration and the two reference heights
    remain exact. Adjust the two noise parameters below to try other precisions.

    We compare clean data, position noise alone, direction noise alone, both errors,
    and five times both errors. The inverse solver still fits arbitrary height
    fields: it is not told the surfaces must be planes or parallel. Consequently,
    noise may be interpreted as false slopes, ripples, and separation variations.
    Differentiation of noisy measured fields can amplify errors, while least squares
    distributes incompatible equations over the reconstructed surfaces.

    **Identifiability:** normal-incidence rays through horizontal parallel planes
    do not reveal axial position or thickness. The clean solution is selected by
    the supplied heights (10 and 16 mm). This comparison measures sensitivity with
    those anchors fixed, not an independent optical measurement of slab thickness.
    A single random realization does not provide statistical confidence intervals.
    ''')
    code('''
    from demo import compare_parallel_noise

    parallel_noise = compare_parallel_noise(
        grid=GRID_SIZE, spot_sigma_mm=0.002, direction_sigma_rad=0.00002,
    )
    results['parallel_noise'] = parallel_noise
    for noise_name, noise_run in parallel_noise['experiments'].items():
        export_figures(noise_run['figures'], OUTPUT, 'parallel_' + noise_name.lower().replace(' ', '_'))
    header = '| Case | Position σ (µm) | Direction component σ (µrad) | Front RMS (µm) | Back RMS (µm) | g-f RMS (µm) |'
    table = [header, '|---|---:|---:|---:|---:|---:|']
    for row in parallel_noise['summary']:
        table.append(f"| {row['case']} | {row['spot_sigma_um']:.1f} | "
                     f"{row['direction_component_sigma_urad']:.1f} | "
                     f"{row['front_rmse_um']:.4f} | {row['back_rmse_um']:.4f} | "
                     f"{row['separation_rmse_um']:.4f} |")
    display(Markdown('\\n'.join(table)))
    parallel_noise['figure'].show()
    parallel_noise['figure'].write_html(OUTPUT / 'parallel_noise_comparison.html', include_plotlyjs=True)
    (OUTPUT / 'parallel_noise_summary.json').write_text(
        json.dumps(parallel_noise['summary'], indent=2), encoding='utf-8')
    ''')
    markdown('''
    ### Rotate the clean and noisy reconstructions

    Surface deviations are small compared with the glass dimensions. The error
    maps above show them in micrometres on one shared color scale. The 3D views
    below use true geometric scale, so use the error colors to see small changes.
    The purple outgoing segments in the noisy view represent measured directions;
    they do not indicate genuine refraction by the known horizontal slab.

    Access arrays using, for example,
    `parallel_noise['experiments']['Combined']['reconstruction']['f']`.
    ''')
    code('''
    for label in ('Clean', 'Combined'):
        experiment = parallel_noise['experiments'][label]
        experiment['figure'].update_layout(title=f"Lámina paralela: {NAMES[label]}")
        for error_figure in experiment.get('figures', {}).values():
            if error_figure is not experiment['figure']:
                error_figure.show()
        experiment['figure'].show(config={"scrollZoom": True, "displaylogo": False})
        experiment['figure'].write_html(
            OUTPUT / f"parallel_{label.lower()}_reconstruction.html", include_plotlyjs=True)

    clean = parallel_noise['experiments']['Clean']
    np.testing.assert_allclose(clean['truth']['w_out'], clean['measurements']['w_in'], atol=1e-14)
    np.testing.assert_allclose(clean['reconstruction']['g']-clean['reconstruction']['f'], 6, atol=1e-8)
    assert all(row['active_bounds'] == 0 for row in parallel_noise['summary'])
    print('Clean slab transmits straight rays; its reconstructed separation is 6 mm.')
    ''')
    markdown('''
    ## Block 17 — Noisy parallel glass: reconstructed height map g − f

    This is the actual reconstructed separation in mm for the combined Gaussian
    noise case (2 µm position/component and 20 µrad-scale direction/component).
    It is centered near the true 6 mm separation. The previous block plotted the
    error relative to 6 mm; this figure plots `g-f` itself. Hover to read values.
    ''')
    code('''
    noisy_parallel = parallel_noise['experiments']['Combined']
    noisy_height_map = (noisy_parallel['reconstruction']['g']
                        - noisy_parallel['reconstruction']['f'])
    noisy_height_figure = make_height_map(
        noisy_parallel['measurements'], noisy_parallel['reconstruction'],
        title='Vidrio paralelo con ruido: separación g − f (cm)',
    )
    noisy_height_figure.show(config={"scrollZoom": True, "displaylogo": False})
    noisy_height_figure.write_html(OUTPUT / 'parallel_noisy_height_map.html', include_plotlyjs=True)
    np.savez_compressed(OUTPUT / 'parallel_noisy_height_map.npz',
                        x=noisy_parallel['measurements']['x'],
                        y=noisy_parallel['measurements']['y'], g_minus_f_mm=noisy_height_map)
    height_maps['parallel_noisy'] = noisy_height_map
    height_map_figures['parallel_noisy'] = noisy_height_figure
    print('Minimum / maximum g-f (mm):', noisy_height_map.min(), noisy_height_map.max())
    ''')
    markdown(r'''
    ## Block 18 — Spherical, parabolic, tilted and freeform optics

    Four new examples use the same +Z illumination, air/glass/air indices, and
    two-surface reconstruction. Here X,Y are physical coordinates, in mm.

    1. **Spherical caps:** concentric spheres with common center Z=70 mm and
       radii 60 and 54 mm. Their normal thickness is exactly 6 mm.
    2. **Parabolic glass:** the front is F=10+0.008(X²+Y²). The back is the
       normal offset Q=P+6N, where N is the forward unit normal. An exact normal
       offset of a paraboloid is generally not itself a paraboloid.
    3. **Tilted parallel planes:** F=10+0.12X+0.06Y and G=F+6; normal separation
       is 6/sqrt(1+0.12²+0.06²) mm. Their outgoing rays remain parallel to +Z.
    4. **Freeforms:** F=10+H_0, G=16+H_1.4, where
       H_p=0.35 sin(0.4u+p) cos(0.3v)+0.20 cos(0.035(u²+v²)+p)
       +0.12 sin(0.25u+0.45v), with u=X/1.5 and v=Y/1.5. Widening
       the oscillations keeps the ray map free of folds on the larger aperture.

    All examples now cover a 3×3 cm entrance aperture. Computation remains in mm;
    plot coordinates use cm and height errors use µm. Geometry, front error and
    back error are independent figures and HTML files. The camera toolbar button
    exports a high-resolution PNG. Spanish titles and labels are used throughout.
    Matched-ray g−f is still a vertical ray-indexed separation; uniform normal
    thickness does not imply that g−f must be constant.
    ''')
    code('''
    optical_demos = {}
    for case in ('spheres', 'paraboloids', 'tilted_slab', 'freeform'):
        experiment = run_demo(case, grid=41, output=OUTPUT)
        optical_demos[case] = experiment
        results[case] = experiment
        for error_figure in experiment.get('figures', {}).values():
            if error_figure is not experiment['figure']:
                error_figure.show()
        experiment['figure'].show(config={"scrollZoom": True, "displaylogo": False})
        height_figure = make_height_map(experiment['measurements'], experiment['reconstruction'],
                                        title=f"{NAMES[case]}: separación g − f por rayo")
        height_figure.show()
        height_figure.write_html(OUTPUT / f"{case}_height_map.html", include_plotlyjs=True)
        height_maps[case] = experiment['reconstruction']['g'] - experiment['reconstruction']['f']
        height_map_figures[case] = height_figure
        print(case, 'front/back height RMS (µm):',
              1000*experiment['metrics']['front_height_rmse_mm'],
              1000*experiment['metrics']['back_height_rmse_mm'])
        assert experiment['metrics']['active_bounds'] == 0
    ''')
    markdown('''
    ## Block 19 — Descargar todas las figuras como PNG de alta calidad

    Esta celda guarda todas las figuras de los ejemplos, mapas de altura y residuos
    en `output/png`, con resolución de **3200 × 2000 píxeles**. Cada figura tiene
    su propio archivo. También puedes usar el botón de cámara de cada gráfica.
    La exportación requiere Kaleido y un navegador Chrome/Chromium disponible.
    ''')
    code('''
    from plots import export_example_pngs
    png_files = export_example_pngs(
        results, height_map_figures, {'residuos': residual_figure},
    )
    print(f"Se exportaron {len(png_files)} imágenes PNG en output/png")
    for path in png_files:
        display(Markdown(f"[Descargar {path.name}]({path.as_posix()})"))
    ''')
    notebook = nbf.v4.new_notebook(cells=cells)
    notebook.metadata['kernelspec'] = {'display_name': 'Python (project .venv)',
                                      'language': 'python', 'name': 'python3'}
    notebook.metadata['language_info'] = {'name': 'python', 'version': '3.13'}
    root = Path(__file__).resolve().parents[1]
    nbf.write(notebook, root/'geometria_optica.ipynb')
    print(f"Wrote {len(cells)} documented notebook cells.")


if __name__ == '__main__':
    build()
