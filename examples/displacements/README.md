# From measured ray displacements to a closed STL

This example uses the existing **two-interface, effective-index** reconstruction.
Air has index 1, and the representative homogeneous glass has index 1.52. It
recovers two outer faces, not the individual layers of laminated glass.

`measurements.csv` contains **synthetic measurements**, not company or laboratory
data. It has the same columns expected from a calibrated experiment: 441 matched
rays on a 21 x 21 entrance grid spanning 30 x 30 mm (3 x 3 cm). Independent Gaussian
spot errors have standard deviation 0.002 mm per coordinate on each screen.
Source positions, incident directions, baseline and reference heights are treated
as exact. This example does not simulate camera distortion or correspondence errors.

## Run the complete example

Run these commands in PowerShell from the repository root, with the project
dependencies installed in `.venv`:

```powershell
.venv/Scripts/python.exe measurements_to_rays.py examples/displacements/measurements.csv --calibration examples/displacements/calibration.json --output output/measurement_pipeline/rays.npz --reconstruct
.venv/Scripts/python.exe reconstruction_to_stl.py output/measurement_pipeline/rays_reconstruction.npz --output output/measurement_pipeline/glass.stl
```

Omit `--reconstruct` to convert measurements only. The output is directly accepted
by `reconstruction.load_ray_data()`. Reuse the same solver functions in a notebook:

```python
import json
from pathlib import Path
from reconstruction import load_ray_data
from measurements_to_rays import reconstruct_measurements
from reconstruction_to_stl import surfaces_to_mesh, write_binary_stl

data = load_ray_data('output/measurement_pipeline/rays.npz')
settings = json.loads(Path('output/measurement_pipeline/rays.calibration.json').read_text())
result = reconstruct_measurements(data, settings)
vertices, faces = surfaces_to_mesh(result['p1'], result['p2'])
report = write_binary_stl(vertices, faces, 'output/measurement_pipeline/from_notebook.stl')
```

The scripts use ordinary functions and explicit file I/O, organized into commented
blocks. No GUI, CAD package or additional Python dependency is required.

## What the experiment must provide

Use a common right-handed Cartesian laboratory frame; all positions are in **mm**.
Entrance rays advance in +Z, normally parallel to Z. `source_x_mm,source_y_mm` are
the coordinates where each incident ray crosses the calibrated plane Z=`h1_mm`.
They are not the location of a single point emitter.

Measure the corresponding spot of each ray on **two** downstream planes at known
Z coordinates. Here the planes are Z=35 and Z=60 mm, both beyond the glass and
in the same homogeneous ambient medium. They can be measured sequentially by
moving the screen while keeping the sample and source fixed. Maintain the same
ray IDs in both acquisitions. No additional refracting element may lie between
these two measured planes.

First calibrate camera pixels, distortion, axes and screen poses into physical XY
coordinates in the same frame. This converter starts after that calibration; it
does not process images or establish ray correspondences. It supports screens
parallel to the laboratory XY plane; tilted-screen pixel coordinates cannot be
passed directly. A single screen generally gives a spot position, but not the
outgoing direction required by this method.

For an incident unit direction **u**, source point **s** in XY, and entrance height
h1, the no-object baseline at screen k is:

`Bk = s + (zk - h1) * u_xy / u_z`.

Record the displacement with the sign convention:

`delta_k = spot_with_glass_k - spot_without_glass_k`.

The converter evaluates `Qk = Bk + delta_k`, then obtains the outgoing unit ray:

`v = normalize([Q2x - Q1x, Q2y - Q1y, z2 - z1])`.

Thus the first screen supplies the solver's `exit_xy`, and both screens supply
`w_out`. For +Z illumination the baseline XY equals source XY at both screens.
If your instrument uses the opposite displacement sign, reverse it before import.
The calibrated baseline must agree with the specified source point/direction;
baseline measurement uncertainty is not separately propagated by this converter.

The original solver differentiates the measured fields. Small spot errors can
therefore cause appreciable geometry errors; the existing unweighted PDE fit is
not a full statistical model of these measurements. For example, with screen
separation L and independent spot uncertainty sigma, outgoing slope uncertainty
is approximately `sqrt(2)*sigma/L` per component. The first-screen position and
derived direction errors are correlated because Q1 enters both.

## CSV columns

| Column | Meaning and format |
|---|---|
| `ray_id` | Unique nonempty string shared between acquisitions |
| `row`, `col` | Zero-based integer labels of the entrance grid |
| `source_x_mm`, `source_y_mm` | Incident ray's XY position at Z=h1 |
| `screen1_dx_mm`, `screen1_dy_mm` | Signed first-screen displacement from no-object baseline |
| `screen2_dx_mm`, `screen2_dy_mm` | Signed second-screen displacement from no-object baseline |
| `in_x`, `in_y`, `in_z` (optional) | All three direction components per ray; normalized by the converter |

Use a UTF-8, comma-delimited CSV with a header and decimal points. CSV row order
does not matter: `row,col` establish correspondence. The source must form a
complete rectangular grid with increasing X along columns and Y along rows, at
least 3 x 3 samples. Missing rays, duplicate IDs/grid cells, nonfinite data and
invalid directions are rejected. They are not silently interpolated. For a common
collimated beam, omit `in_*` and set `incident_direction` in calibration instead.

## Calibration and independent geometric references

`calibration.json` declares `schema: ray-displacements-v1`, `units: mm`, entrance
and screen heights, incident direction, and indices `n1,n2,n3`. The indices are
inputs, not fitted outputs. Establish the effective index experimentally for
your material and measurement conditions before applying it to real samples.

Conversion alone does not need reference surface heights. Reconstruction also
requires:

- `anchors.ray_id`: a measured ray used for the geometric reference.
- `anchors.f_mm`, `anchors.g_mm`: independently calibrated Z heights of that
  ray's intersections with the front and back faces, respectively. They are two
  absolute heights, not just thickness or the back height at the front XY point.
- `f_bounds_mm`, `g_bounds_mm`: conservative, disjoint Z brackets around each face.
  The solver requires `h1 < f_low < anchor_f < f_high < g_low < anchor_g < g_high < screen1_z`.

Supplying these references fixes the values used by this model; exit measurements
alone do not guarantee unique placement or unique recovery for every possible
shape. The example's references are known from simulation, representing independent
metrology. `truth.json` contains separate known surface coefficients **only for
validation**. Neither conversion nor fitting reads that file.

## Saved files and function inputs/outputs

| File | Contents |
|---|---|
| `rays.npz` | `x: (nx,)`, `y: (ny,)`, `w_in/w_out: (ny,nx,3)`, `exit_xy: (ny,nx,2)`; scalar `h1,h2,n1,n2,n3`. Here `h2` is screen 1 height. Positions in mm, directions unitless. |
| `rays.calibration.json` | Normalized settings, grid shape, anchor indices, height bounds and optical model |
| `rays_reconstruction.npz` | `f,g: (ny,nx)` ray-intersection heights and `p1,p2: (ny,nx,3)` physical surface coordinates, all in mm |
| `rays_diagnostics.json` | Optimizer status, energy, PDE/Snell residuals, active bounds and separation checks |
| `glass.stl` | Closed binary triangle mesh, numeric coordinates in mm |
| `glass.stl.json` | Mesh counts, area, signed volume, bounding box, units, topology checks and closure limitations |

`displacements_to_ray_data(rows, calibration)` is the pure numerical converter;
it returns `(data, settings)` without changing its inputs. `read_displacement_csv`
reads the CSV. `reconstruct_measurements(data, settings)` calls the existing cost
minimization and returns its result dictionary. `convert_measurement_files` handles
the complete file conversion and optional reconstruction, returning output paths.

`surfaces_to_mesh(p1, p2)` returns XYZ vertices and integer triangle indices.
`write_binary_stl(vertices, faces, path)` writes the mesh and returns its quality
report. `export_reconstruction(input_path, output_path, input_unit='mm')` loads the
NPZ and also writes the report sidecar. Use `--input-unit cm` or `m` only if your
input NPZ actually uses that unit; the project's own solver outputs mm.

Use physical **p1/p2**, not f/g on the source XY grid, when exporting. Refraction
changes the intersection coordinates, particularly on the back face. Existing
in-memory notebook results can be saved with
`np.savez_compressed('surfaces.npz', p1=result['p1'], p2=result['p2'])`.

## What the CAD export represents

Each recovered face is triangulated without smoothing, and corresponding perimeter
vertices are joined by side-wall triangles. This makes a closed solid over the
**measured aperture**. The side walls are an inferred closure, not a measurement
of the actual manufactured edges. Sample the full usable part and supply separate
edge information if the company's CAD workflow needs the real outline.

Import the STL as **millimetres**: STL has no standard unit metadata. This is a
faceted mesh suitable for mesh-capable CAD tools; it is not an editable parametric
STEP (`.stp`) model. CAD programs that need analytic BREP faces require an additional
surface-fitting/conversion step, outside these two scripts.

The exporter requires matching structured grids with unfolded XY cells and
separated Z ranges, as in the current solver. It rejects missing/nonfinite points,
degenerate triangles, float32 coordinate collapse, open edges, inconsistent winding
and nonpositive volume. It checks the coordinates actually stored in the STL.
These tests do not certify arbitrary self-intersections or manufacturing accuracy.
The method still represents two single-valued Z surfaces; overhangs and arbitrary
closed glass shapes are outside the current model.

## Reproduce and test

```powershell
.venv/Scripts/python.exe tools/generate_displacement_example.py
.venv/Scripts/python.exe -m unittest discover -s tests -v
```

The generator uses seed 42. Set `--spot-sigma-mm 0` and a separate `--output`
folder for an ideal measurement fixture. Tests check an oblique-source coordinate
conversion, clean forward-ray agreement, invalid measurements, required references,
an analytic plane solid's area/volume, units, and float32 export behavior. An
integration test runs both command-line scripts on the provided noisy CSV, compares
the recovered heights with separate truth, and independently decodes the binary
STL to check closure and winding. This is synthetic validation, not validation
against measured company glass or certification of CAD manufacturing tolerances.
