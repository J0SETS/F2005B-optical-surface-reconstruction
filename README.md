# Optical glass surface reconstruction

This repository contains an interactive Streamlit application and research tools for reconstructing the **two exterior surfaces** of a glass object from calibrated optical ray measurements. Its intended application is laminated automotive glass, represented during reconstruction as one homogeneous medium with an effective refractive index, typically **1.52**, surrounded by air with index **1.00**.

The app accepts synthetic examples, a displacement CSV with calibration, or ray data in NPZ format. It reconstructs the outer surfaces, displays interactive plots, exports a closed STL mesh and, when possible, an approximate STEP solid. A separate forward calculation compares measured rays with rays traced through a hypothetical multilayer model or user-supplied CAD interfaces. The internal interfaces in the interpolated model are assumptions; they are not independently recovered by the inverse reconstruction.

```text
Input rays + two-screen displacement measurements + calibration
                              |
                              v
             outgoing ray positions and directions
                              |
                              v
             inverse fit: two exterior glass surfaces
                       /                 \
                      v                   v
             STL / optional STEP    forward ray tracing
                                    and measurement comparison
```

All computational coordinates, heights, and displacements use **millimetres**; directions are unit vectors. Rays propagate in `+Z`. The initial 3D view shows incoming rays from the left and outgoing rays toward the right.

## Contents

- [Software, licenses and dependencies](#software-licenses-and-dependencies)
- [Installation and execution](#installation-and-execution)
- [Measurement inputs](#measurement-inputs)
- [Using the app and interpreting outputs](#using-the-app-and-interpreting-outputs)
- [Reproducible noisy curved example](#reproducible-noisy-curved-example)
- [Reconstruction and forward validation](#reconstruction-and-forward-validation)
- [Assumptions, limitations and accuracy](#assumptions-limitations-and-accuracy)
- [Command-line tools, notebooks and tests](#command-line-tools-notebooks-and-tests)
- [Repository structure and deployment](#repository-structure-and-deployment)

## Software, licenses and dependencies

Python **3.13, 64-bit**, is recommended and is used by the supplied Docker image. The app runs in a web browser. Dependencies are pinned in [app/requirements.txt](app/requirements.txt); the root [requirements.txt](requirements.txt) includes that file.

| Software | App version | Purpose | Main license |
|---|---:|---|---|
| Python | 3.13 recommended | Runtime | Python Software Foundation License |
| NumPy | 2.5.4 | Arrays and geometry | BSD; additional bundled notices apply |
| SciPy | 1.18.1 | Optimization and spatial searches | BSD; additional bundled notices apply |
| Streamlit | 1.68.0 | Web interface | Apache 2.0 |
| Plotly | 7.1.0 | Interactive plots | MIT |
| Numba | 0.68.1 | Numerical dependency | BSD |
| CadQuery | 2.8.0 | STEP import and export | Apache 2.0; dependencies have separate notices |
| pytest | 9.2.0 | Automated tests | MIT |

The repository does **not currently declare a project license** in a `LICENSE` file. The owners must choose the terms for their code and data. Third-party packages retain their own licenses and notices; see [software and license details](docs/LICENCIAS.md). The research notebooks have additional dependencies in [notebooks/requirements.txt](notebooks/requirements.txt).

## Installation and execution

From the repository root, using Windows PowerShell:

```powershell
py -3.13 -m venv .venv
.venv/Scripts/python.exe -m pip install -r requirements.txt
.venv/Scripts/python.exe -m streamlit run app/main.py
```

On Linux or macOS, with Python 3.13 installed:

```bash
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m streamlit run app/main.py
```

Open the address printed by Streamlit, usually `http://localhost:8501`. Stop the server with `Ctrl+C`. CadQuery is included in the app requirements; if it cannot be imported, reconstruction and STL remain available while STEP controls are hidden.

To use the supplied container, start Docker and run from the repository root:

```bash
docker build -t optical-glass .
docker run --rm -p 7860:7860 optical-glass
```

Open `http://localhost:7860`. The image includes CAD dependencies. For Streamlit Community Cloud, use `app/main.py` as the entry point: `app/requirements.txt` is beside the entry point and includes CadQuery. Optional shared-password access uses `APP_PASSWORD`; the existing [deployment guide](docs/OPERACION.md) explains password setup and hosting in Spanish. The password is not a substitute for the hosting provider's access controls.

## Measurement inputs

The app accepts a **Synthetic example**, **Displacement CSV** plus calibration JSON, or **RayData NPZ**. CSV measurements must form a complete rectangular grid of at least `3 × 3` identified rays, with increasing source X by column and Y by row. Duplicate IDs/cells, missing samples and nonfinite values are rejected.

### Displacement CSV

Each row describes one matched ray. Use UTF-8, comma delimiters, a header and decimal points. The ray is measured on two calibrated downstream screens in the same laboratory coordinate system. The displacement at each screen is the spot position **with glass minus without glass**. Both screen planes are parallel to XY in the converter and must lie beyond the entire sample. They may be measured sequentially by moving one screen if the source, sample and registration remain fixed.

| Column | Meaning |
|---|---|
| `ray_id` | Unique ray identifier shared across acquisitions. |
| `row`, `col` | Zero-based grid indices. |
| `source_x_mm`, `source_y_mm` | Incident ray XY position on the entrance plane `h1_mm`. |
| `screen1_dx_mm`, `screen1_dy_mm` | Signed XY displacement at screen 1, in mm. |
| `screen2_dx_mm`, `screen2_dy_mm` | Signed XY displacement at screen 2, in mm. |
| `in_x`, `in_y`, `in_z` | Optional incident direction per ray; provide all three columns together. |

The converter starts with physical coordinates in mm. Camera pixel calibration, distortion correction, screen alignment, reference acquisition and ray matching must be performed before import.

### Calibration JSON and independent references

| Field | Meaning |
|---|---|
| `schema`, `units` | Must be `ray-displacements-v1` and `mm`. |
| `h1_mm` | Z coordinate of the incident-position plane. |
| `screen1_z_mm`, `screen2_z_mm` | Z coordinates of the two screens, with `h1 < screen1 < screen2`. |
| `incident_direction` | Common incident direction if `in_*` columns are absent; `[0,0,1]` represents a collimated +Z source. |
| `n1`, `n2`, `n3` | Refractive indices of the entrance medium, effective glass, and exit medium. |
| `anchors.ray_id` | Identifier of the reference ray in the CSV. |
| `anchors.f_mm`, `anchors.g_mm` | Independently known Z heights where that same ray intersects the front and back surfaces. |
| `f_bounds_mm`, `g_bounds_mm` | Plausible lower and upper Z bounds for the two surfaces. |

The references must lie strictly inside their respective bounds and between the entrance and first observation planes. The back reference must be above the front reference. Bounds may overlap in Z for curved surfaces. References and bounds can instead be entered in the app; they are not contained in a measurement-only NPZ. A nominal thickness alone does not generally give the two reference heights, because the two intersections of a refracted ray may have different physical XY coordinates.

An illustrative calibration is shown below. Replace its values with independently established information for the actual experiment.

```json
{
  "schema": "ray-displacements-v1",
  "units": "mm",
  "h1_mm": 0.0,
  "screen1_z_mm": 1000.0,
  "screen2_z_mm": 1500.0,
  "incident_direction": [0.0, 0.0, 1.0],
  "n1": 1.0,
  "n2": 1.52,
  "n3": 1.0,
  "anchors": {"ray_id": "R010_C010", "f_mm": 300.0, "g_mm": 306.38},
  "f_bounds_mm": [100.0, 550.0],
  "g_bounds_mm": [100.0, 565.0]
}
```

For incident direction `u`, the converter calculates the no-glass baseline `Bₖ`, the measured point `Qₖ`, and the outgoing direction:

```text
Bₖ = source_xy + (zₖ − h1) * u_xy / u_z
Qₖ = Bₖ + displacementₖ
w_out = normalize(Q₂.x − Q₁.x, Q₂.y − Q₁.y, z₂ − z₁)
exit_xy = Q₁
```

Two screen positions define the outgoing line; one screen alone generally does not determine both exit position and direction. The first screen becomes the ray-data observation plane `h2`.

### RayData NPZ

The alternative NPZ contains `x: (nx,)`, `y: (ny,)`, `w_in` and `w_out: (ny,nx,3)`, `exit_xy: (ny,nx,2)`, and scalars `h1`, `h2`, `n1`, `n2`, `n3`. Positions are in mm. Enter reference heights and bounds separately in the UI.

## Using the app and interpreting outputs

1. Select **Synthetic example**, **Displacement CSV**, or **RayData NPZ** and click the corresponding load/prepare button.
2. Check the known front and back reference heights, bounds, refractive indices and plane positions. Click **Reconstruct**. The `max_nfev` control limits optimizer evaluations.
3. Explore the 3D geometry, rays, reconstruction diagnostics, the 2D `g − f` heatmap and separate views of each interface. Plotly controls allow rotation, zoom and PNG export. Z exaggeration and individual reference-plane shifts change the display only.
4. Under **Export to CAD**, click **Prepare STL and report** and download the files. When CadQuery is available, **Prepare approximate STEP** is also offered; the download appears only if the approximation passes validation.
5. Under **Forward validation**, adjust the interpolated middle-layer fraction and indices or select **Interfaces CAD STEP**. Forward controls reuse the stored reconstruction rather than fitting it again. CSV uploads support this same validation once reconstruction succeeds.

| Output | Meaning |
|---|---|
| 3D surfaces and ray segments | Physical reconstructed surfaces and incident, internal and measured outgoing paths. |
| `f`, `g` | `(ny,nx)` heights where each input ray meets the front/back interface. |
| `p1`, `p2` | `(ny,nx,3)` physical XYZ intersection grids used to construct exports. |
| `g − f` heatmap | Z separation between intersections of the same ray, in mm. It is not generally normal thickness or thickness at common physical XY. |
| Diagnostics | Solver status, energy, PDE/Snell residuals, active bounds and mesh checks. Convergence alone does not prove accuracy or uniqueness. |
| STL and JSON report | Closed triangulated surface over the measured aperture, with mesh-quality information. Import STL as mm because STL has no standard unit metadata. |
| Optional STEP and JSON report | Approximate spline solid. Its shell must be closed and valid and its volume must differ from the STL by less than 0.5%; this does not certify surface distance. |
| RayData NPZ | Downloadable measurement data, not a file containing reconstructed surface arrays. |
| Forward metrics | Position RMSE/max in mm and angular RMSE/max in mrad, evaluated over common valid rays; invalid and edge-ray counts are shown. |

STL and STEP side walls are inferred closures of the measured aperture, not measurements of the manufactured part boundary. The STEP surface is an approximation and is not the original parametric CAD model.

## Reproducible noisy curved example

Use this specific pair:

- [desplazamientos_curve_noisy.csv](examples/curved_noisy/desplazamientos_curve_noisy.csv)
- [calibracion.json](examples/curved_noisy/calibracion.json)

Despite its historical filename, the CSV represents the **paraboloid** example. It contains a `21 × 21` ray grid over a `1500 × 1000 mm` input aperture, with a simulated normal thickness of `6.38 mm`, indices `1 / 1.52 / 1`, and +Z illumination. Independent Gaussian noise with standard deviation **0.001 mm per final displacement component** was added using seed `42`. The supplied JSON matches this geometry; its `noise` field records the original ideal data rather than the added noise and is not used by the solver.

Do not pair this CSV with `app/examples/calibracion.json`: that calibration belongs to the gentler curved example and has different height bounds.

1. Start the app, select **Displacement CSV**, upload both files and click **Prepare CSV**.
2. Verify the `21 × 21` grid, anchor row/column `10`, reference heights `f=300 mm`, `g=306.38 mm`, front bounds `[100,550] mm`, back bounds `[100,565] mm`, and screen heights `1000` and `1500 mm`.
3. Click **Reconstruct**, inspect the height map and choose **Prepare STL and report**.
4. Under **Forward validation**, leave the middle fraction at `1/3` and all internal indices at `1.52`; the equal-index consistency check should pass. Change the middle index to `1.48` to examine another hypothetical stack.

On the documented local run, the optimizer converged in 36 evaluations, the STL had 882 vertices and 1,760 triangles, and all 441 baseline forward rays were valid. The front/back height RMSE against the known synthetic surfaces was approximately **1.86/1.66 mm**. This illustrates sensitivity to noise; convergence is not evidence of industrial accuracy. In this case the STEP approximation was rejected because its volume differed from the STL by approximately **0.679%**, above the existing 0.5% acceptance limit. STL remains available.

To regenerate the CSV without overwriting the supplied file:

```powershell
New-Item -ItemType Directory -Force output | Out-Null
.venv/Scripts/python.exe -m app.add_displacement_noise app/examples/paraboloids/desplazamientos.csv output/noisy_reproduced.csv --sigma-mm 0.001 --seed 42
Get-FileHash examples/curved_noisy/desplazamientos_curve_noisy.csv -Algorithm SHA256
Get-FileHash output/noisy_reproduced.csv -Algorithm SHA256
```

The hashes should match for the supplied data and current generator. The [example details](examples/curved_noisy/README.md) include the complete verification figures and a Python-only reproduction.

The app also supplies ideal windshield-scale examples: gentle curvature, two planes, a tilted slab, cylindrical curvature, spheres, paraboloids, eccentric curvature and freeform surfaces. They are synthetic test shapes, not production windshield specifications. The downloadable CSV and NPZ for a preset describe the same simulated experiment; `truth.json` is used for independent testing and is not supplied to the inverse fit.

## Reconstruction and forward validation

The inverse method implements the two-interface equations of Rubinstein and Wolansky, *Reconstruction of Optical Surfaces from Ray Data*, Optical Review 8, 281–283 (2001), [DOI: 10.1007/s10043-001-0281-4](https://doi.org/10.1007/s10043-001-0281-4). This repository is a numerical implementation, not software supplied by the authors.

For each ray, the unknown fields `f(x,y)` and `g(x,y)` give its front and back intersection heights. These heights determine the physical points and the internal ray. Snell's law gives required surface slopes, which are related to derivatives of `f` and `g` by the ray parameterization. The solver minimizes the weighted sum of squared discrepancies for the four derivatives `f_x`, `f_y`, `g_x`, `g_y` using `scipy.optimize.least_squares`; both surfaces are fitted jointly. Reference heights are fixed and height bounds are enforced. Overlapping bounds use an ordered parameterization that maintains `g > f` for each ray.

For the interpolated forward model, the two exterior points for a matched ray are `p1` and `p2`. For middle-layer fraction `m`, the four modeled interfaces are placed at fractions `0`, `(1−m)/2`, `(1+m)/2`, and `1` along `p1 → p2`. Rays are traced through air, outer layer, middle layer, outer layer and air using their specified indices. These connectors are not generally surface normals, so displayed layer widths need not equal normal thickness.

The comparisons distinguish **multilayer vs. measured**, **multilayer vs. baseline**, and **baseline vs. measured**. The last is the pre-existing reconstruction and discretization floor; it is not assumed zero. The equal-index consistency check compares the multilayer trace with the homogeneous baseline. The reported optical-path-weighted effective index describes traced optical path length; it does not reproduce all multilayer refraction by itself.

The optional middle-index sweep compares each multilayer trace **against the reconstructed two-interface baseline**, using their common valid rays. Its position RMSE plot and position/direction RMSE table show how changing the assumed middle index changes the predicted exit rays. When the two outer-layer indices and middle index all equal the baseline index, the models should agree up to numerical error. A minimum of this model-to-model deviation does not estimate the actual interlayer index; use the separate comparisons against measurements to assess agreement with the experiment.

For STEP validation, select the optical faces or shells, assign their order and refractive indices, and register their units, rotation and translation in the measurement frame. The app does not identify the correct materials, interfaces or registration automatically. CAD tracing uses tessellated facets and excludes invalid rays.

## Assumptions, limitations and accuracy

- The inverse solver assumes smooth single-valued surfaces with unfolded XY projections, correct ray correspondence, known indices, forward transmission and a complete rectangular grid. Arbitrary overhangs, missing rays and multiple reflections are outside its scope.
- It does not independently estimate the actual internal interfaces, refractive indices or measurement uncertainty. The assumed index should be calibrated for the material and wavelength.
- References establish prescribed heights but do not guarantee a unique solution for every configuration. For example, a normal-incidence plane slab can be translated along Z without changing the outgoing rays.
- Differentiation can amplify measurement noise. Small residuals, convergence, a valid STL or a successful forward comparison do not on their own certify geometry or manufacturing tolerances.
- The 6.38 mm thickness and 1.5 × 1.0 m aperture are simulation conditions, not a validated range of applicability. Real measurements should be compared with independently measured surfaces and application-specific tolerances before industrial use.

## Command-line tools, notebooks and tests

The original small-aperture example can run without the UI:

```powershell
.venv/Scripts/python.exe measurements_to_rays.py examples/displacements/measurements.csv --calibration examples/displacements/calibration.json --output output/measurement_pipeline/rays.npz --reconstruct
.venv/Scripts/python.exe reconstruction_to_stl.py output/measurement_pipeline/rays_reconstruction.npz --output output/measurement_pipeline/glass.stl
```

The command-line reconstruction uses the original solver with disjoint height bounds. For overlapping bounds, use the app or `app.io_adapters.run_reconstruction`. `read_csv_upload(csv_bytes, json_bytes)` returns `(data, settings)`; the reconstruction wrapper returns `f`, `g`, `p1`, `p2` and diagnostics.

Research notebooks are in [notebooks/](notebooks/). Install [their optional dependencies](notebooks/requirements.txt) and run them with the repository root as the working directory. `tools/build_notebook.py` and `tools/build_laminated_notebook.py` retain their historical output paths and can overwrite generated notebooks in the root. The generated laminated notebook fits a constrained base shape with known layer thicknesses and indices; its objective is a forward-ray fit, not the paper's original two-interface PDE system.

Run the test suite from the repository root:

```powershell
.venv/Scripts/python.exe -m pytest app_tests tests -q
```

Tests cover physics, conversion, reconstruction, UI, forward tracing, CAD, export and HTTP startup. The previous organization audit recorded **98 passes and one CAD performance threshold failure**, both before and after the move; see [verification details](docs/VERIFICACION.md). Timing depends on the machine. A local test run does not certify a Docker build, cloud deployment or experimental accuracy.

## Repository structure and deployment

| Path | Purpose |
|---|---|
| `app/` | Streamlit interface, forward engines, CAD, exports and integrated examples. |
| `reconstruction.py` | Two-interface inverse model and Snell calculations. |
| `measurements_to_rays.py`, `reconstruction_to_stl.py` | Measurement conversion and original STL pipeline. |
| `demo.py`, `plots.py` | Research demos and plotting support reused by the app. |
| `examples/curved_noisy/` | Reproducible noisy paraboloid CSV and matching calibration. |
| `examples/displacements/` | Smaller research example used by integration tests. |
| `notebooks/`, `tools/` | Historical research notebooks, generators and execution tools. |
| `app_tests/`, `tests/` | App and numerical tests, with regression fixtures. |
| `docs/` | Operating, input/output, architecture, licensing and verification documents. |
| `Dockerfile`, `app/deployment/` | Container and hosting configuration. |

`output/` is ignored by Git and holds locally generated results. App state and cached results are held in the server session and can be lost on restart; download needed files. Keep secrets and real company measurements out of a public repository. Supplementary documents retain their historical Spanish text; this README and the current app interface are in English.
