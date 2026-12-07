# Reproducible example: curved glass with measurement noise

This folder contains the supplied `desplazamientos_curve_noisy.csv` and its matching `calibracion.json`. Despite its historical name, the CSV uses the **paraboloid** preset, not the gentler example in `app/examples/calibracion.json`. That other calibration has different bounds and should not be paired with this CSV.

The dataset contains 441 rays on a 21 × 21 grid over a 1500 × 1000 mm input aperture. The synthetic surfaces have 6.38 mm normal separation, and incident rays are parallel to +Z. Independent zero-mean Gaussian errors of standard deviation 0.001 mm were added to each displacement component using seed 42. The baseline, reference heights, screen calibration and indices are treated as exact; biases and drift are not simulated.

The JSON values match `app/examples/paraboloids/calibracion.json`. Its `noise.spot_sigma_mm` field describes the original ideal data and remains zero; the added noise is documented here. The converter does not use this metadata field.

From the repository root, install and launch the app:

```powershell
.venv/Scripts/python.exe -m pip install -r requirements.txt
.venv/Scripts/python.exe -m streamlit run app/main.py
```

1. Select **Displacement CSV**, upload the CSV and JSON in this folder, and click **Prepare CSV**.
2. Check the 21 × 21 grid; reference ray `R010_C010`, row/column 10; `f=300 mm`, `g=306.38 mm`; bounds `[100,550]` and `[100,565]` mm. Screens are at 1000 and 1500 mm and indices are `1 / 1.52 / 1`.
3. Click **Reconstruct** and inspect the 3D surfaces and `g − f` heatmap. Click **Prepare STL and report** to download the mesh and report. Import STL in mm.
4. Under **Forward validation**, use middle fraction `1/3` and all internal indices `1.52` to check equal-index consistency. Try middle index `1.48` to compare a hypothetical stack.

The following values were observed in the documented environment; small differences between platforms are possible.

| Result | Approximate value |
|---|---:|
| Optimizer | Converged in 36 evaluations |
| Final energy | 1.33324 × 10⁻⁶ |
| Front/back height RMSE against synthetic truth | 1.857 / 1.658 mm |
| STL | 882 vertices, 1760 triangles; closed with consistent winding |
| STL volume | 10,038,297 mm³ |
| Valid baseline forward rays | 441 / 441 |
| Baseline position / direction RMSE vs. measured | 0.32889 mm / 0.50480 mrad |
| Maximum equal-index position difference | 2.34 × 10⁻¹³ mm |
| Position / direction RMSE with middle index 1.48 | 0.32072 mm / 0.49181 mrad |

The synthetic truth is in `app/examples/paraboloids/truth.json` for independent assessment and is not passed to the fit. Numerical convergence does not establish geometric accuracy. For this example, the STEP solid is valid and closed but its volume differs from the STL by approximately 0.679373%, exceeding the existing 0.5% threshold. STEP export is rejected and STL remains available.

To regenerate the exact realization, choose a new output path; the generator refuses to overwrite existing files:

```powershell
New-Item -ItemType Directory -Force output | Out-Null
.venv/Scripts/python.exe -m app.add_displacement_noise app/examples/paraboloids/desplazamientos.csv output/noisy_reproduced.csv --sigma-mm 0.001 --seed 42
Get-FileHash examples/curved_noisy/desplazamientos_curve_noisy.csv -Algorithm SHA256
Get-FileHash output/noisy_reproduced.csv -Algorithm SHA256
```

The supplied CSV has SHA-256 `a8c7b7217e49d7bea0863084f0f0c1988c457402e442abd0faeb1788e7029278`. The repository preserves its line endings for this check.

The fit and STL export also work without a browser, from the repository root:

```powershell
@'
from pathlib import Path
from app.io_adapters import read_csv_upload, run_reconstruction
from app.export import stl_downloads

example = Path('examples/curved_noisy')
data, settings = read_csv_upload(
    (example/'desplazamientos_curve_noisy.csv').read_bytes(),
    (example/'calibracion.json').read_bytes(),
)
result = run_reconstruction(data, settings['anchors'],
                            settings['f_bounds_mm'], settings['g_bounds_mm'])
assert result['diagnostics']['success']
binary, report = stl_downloads(result['p1'], result['p2'])
output = Path('output/reproducible_example')
output.mkdir(parents=True, exist_ok=True)
(output/'vidrio.stl').write_bytes(binary)
(output/'vidrio.stl.json').write_bytes(report)
print(result['diagnostics'])
'@ | .venv/Scripts/python.exe -
```
