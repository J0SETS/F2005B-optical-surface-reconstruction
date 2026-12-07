# Ejemplo reproducible: geometría curva con ruido

## Archivos y procedencia

- `desplazamientos_curve_noisy.csv`: archivo suministrado por el usuario, trasladado
  sin cambios. Contiene 441 rayos (21 × 21) y nueve columnas.
- `calibracion.json`: calibración de paraboloides suministrada junto a los datos;
  sus valores JSON coinciden con `app/examples/paraboloids/calibracion.json`.

El nombre histórico “curve” no identifica el preset de curvatura suave. Se verificó
que el CSV es exactamente el resultado de aplicar `app.add_displacement_noise`
al CSV de `app/examples/paraboloids/`, con `sigma_mm=0.001`, `seed=42` y el orden
actual de filas. El hash SHA-256 del archivo, incluyendo saltos de línea, es:

```text
a8c7b7217e49d7bea0863084f0f0c1988c457402e442abd0faeb1788e7029278
```

Se añaden errores independientes a las cuatro componentes finales de desplazamiento.
La referencia sin vidrio se supone exacta. No se simulan sesgos, deriva,
distorsión, errores de correspondencia ni incertidumbre de las alturas de anclaje.
El sigma observado de los 1764 errores es aproximadamente `0.001002 mm`.

El JSON se conserva sin editar y su campo `noise.spot_sigma_mm=0` describe el
experimento ideal de origen. **Para esta realización el ruido efectivo es
0.001 mm por componente de desplazamiento**, como registra este documento;
el conversor no utiliza el campo descriptivo `noise` para el ajuste.

No use `app/examples/calibracion.json` con este CSV: ese archivo corresponde
al ejemplo suave con cotas `[297,303]` y `[303.3,311]`, incompatibles con la
extensión en altura de estos paraboloides. Para probar la pareja suave use
`app/examples/desplazamientos.csv` y su JSON juntos.

## Procedimiento en Streamlit

Desde la raíz instale las dependencias y arranque la aplicación:

```powershell
.venv/Scripts/python.exe -m pip install -r requirements.txt
.venv/Scripts/python.exe -m streamlit run app/main.py
```

1. Abra la URL local y seleccione **CSV de desplazamientos**.
2. Cargue el CSV y el JSON de esta carpeta, y pulse **Preparar CSV**.
3. Verifique los datos antes de reconstruir:

   | Parámetro | Valor |
   |---|---|
   | Fuente | +Z; plano de entrada Z=0 mm |
   | Pantallas | Z=1000 y Z=1500 mm |
   | Índices | 1 / 1.52 / 1 |
   | Apertura de entrada | 1500 × 1000 mm |
   | Cuadrícula | 21 × 21 |
   | Rayo de referencia | `R010_C010`, fila/columna 10 |
   | Alturas conocidas | f=300 mm; g=306.38 mm |
   | Cotas | f=[100,550] mm; g=[100,565] mm |

4. Pulse **Reconstruir** con el límite predeterminado de 400 evaluaciones.
5. Explore las figuras y el mapa `g − f`; pulse **Preparar STL y reporte** y
   descargue ambos archivos. Importe STL en mm.
6. En forward, mantenga fracción central `1/3` e índices interiores `1.52`.
   Debe pasar la comprobación de índices iguales. Después pruebe índice central
   `1.48` manteniendo los exteriores en `1.52` para comparar hipótesis.

## Resultados observados

Valores obtenidos con las versiones declaradas y el código actual; pequeñas
diferencias numéricas entre plataformas son posibles. Compare las cifras
redondeadas, no cada dígito del optimizador.

| Resultado | Valor aproximado |
|---|---:|
| Convergencia | Sí; 36 evaluaciones |
| Energía final | 1.33324 × 10⁻⁶ |
| Alturas en cotas | 0 |
| Error RMS de altura frontal frente a verdad sintética | 1.857 mm |
| Error RMS de altura posterior frente a verdad sintética | 1.658 mm |
| STL cerrado / orientación consistente | Sí / sí |
| Vértices / triángulos STL | 882 / 1760 |
| Volumen STL | 10 038 297 mm³ |
| Rayos válidos forward homogéneo | 441 / 441 |
| RMSE posición homogéneo frente a medición | 0.32889 mm |
| RMSE dirección homogéneo frente a medición | 0.50480 mrad |
| Máxima diferencia de posición con índices interiores iguales | 2.34 × 10⁻¹³ mm |
| RMSE posición con capa central n=1.48 | 0.32072 mm |
| RMSE dirección con capa central n=1.48 | 0.49181 mrad |

Los errores de altura se calculan contra `app/examples/paraboloids/truth.json`,
solo disponible por tratarse de una simulación y no suministrado al inversor.
El ligero cambio de métricas al alterar el índice central no prueba la existencia
de esas capas: son comparaciones con una hipótesis y mediciones ruidosas.

**STEP:** en este caso la aproximación produce un sólido válido y cerrado, pero
su diferencia relativa de volumen es `0.00679373` (0.679373 %), mayor al 0.5 %
permitido. El comportamiento esperado es un mensaje de rechazo y conservar la
descarga STL. No cambie la tolerancia para hacer pasar el ejemplo. Los controles
STEP visibles y la aceptación de una aproximación son dos cuestiones distintas.

## Regenerar el CSV

Desde la raíz, use una ruta nueva porque el generador evita sobrescribir archivos:

```powershell
New-Item -ItemType Directory -Force output | Out-Null
.venv/Scripts/python.exe -m app.add_displacement_noise app/examples/paraboloids/desplazamientos.csv output/noisy_reproduced.csv --sigma-mm 0.001 --seed 42
Get-FileHash examples/curved_noisy/desplazamientos_curve_noisy.csv -Algorithm SHA256
Get-FileHash output/noisy_reproduced.csv -Algorithm SHA256
```

Los hashes deben coincidir en esta copia del repositorio. Use el JSON de esta
carpeta con el CSV regenerado. El espesor normal verdadero de 6.38 mm no se impone
como restricción uniforme del ajuste; por eso el resultado puede presentar errores
considerables de geometría cuando las mediciones tienen ruido.

## Reproducir el cálculo sin navegador

Este bloque se ejecuta desde la raíz en PowerShell, usando las mismas funciones
que la aplicación. Crea un STL y su reporte dentro de `output/`:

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
