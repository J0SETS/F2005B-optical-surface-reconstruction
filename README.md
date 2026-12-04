# Reconstrucción óptica de vidrio a partir de rayos

Este repositorio contiene una aplicación Streamlit y herramientas de investigación para estimar la geometría de **las dos caras exteriores** de un vidrio a partir de rayos incidentes y salientes. El caso de uso es un parabrisas laminado: durante la reconstrucción, toda la pila se aproxima por un material homogéneo de índice representativo `n₂ = 1.52`, entre aire de índice `n₁ = n₃ = 1`. Después se puede ensayar una **hipótesis** de capas interiores mediante trazado de rayos y comparar su salida con las mediciones. Esa segunda etapa no recupera por sí sola las interfaces interiores reales.

La aplicación web está en [app/main.py](app/main.py). El modelo inverso, los conversores y los cuadernos también pueden utilizarse sin interfaz. Todas las coordenadas, desplazamientos y alturas de cálculo están en **milímetros**; las direcciones son vectores unitarios sin unidades. Los rayos avanzan en `+Z`. La cámara 3D inicial los muestra entrando por la izquierda y saliendo por la derecha.

## Qué hace el repositorio

```text
Fuente y rayos incidentes + desplazamientos en dos pantallas
                         + calibración y referencias geométricas
                                │
                                ▼
                CSV → posiciones y direcciones de salida
                                │
                                ▼
           ajuste inverso → dos superficies exteriores P₁ y P₂
                                │
                   ┌────────────┴────────────┐
                   ▼                         ▼
          STL / STEP aproximado     hipótesis de capas interiores
                                             │
                                             ▼
                               trazado forward y comparación
                               con los rayos de salida medidos
```

El ajuste inverso minimiza una pérdida basada en las ecuaciones de dos interfaces de Rubinstein y Wolansky, [*Reconstruction of Optical Surfaces from Ray Data*](https://doi.org/10.1007/s10043-001-0281-4). La validación multicapa es una simulación adicional del proyecto. **No** se ajustan conjuntamente las capas reales de un laminado a partir de un solo índice efectivo. Los ejemplos son sintéticos; no constituyen validación de precisión en un parabrisas de producción.

## Inicio rápido: aplicación Streamlit

Desde la raíz del repositorio, en PowerShell, con Python compatible instalado:

```powershell
py -3.13 -m venv .venv
.venv/Scripts/python.exe -m pip install -r app/requirements.txt
.venv/Scripts/python.exe -m streamlit run app/main.py
```

Abra la dirección que muestre Streamlit, normalmente `http://localhost:8501`. Si ya existe `.venv`, omita su creación. Para importar o exportar STEP localmente, instale además la dependencia CAD opcional:

```powershell
.venv/Scripts/python.exe -m pip install -r app/requirements-cad.txt
```

La reconstrucción, el STL y el análisis de capas interpoladas funcionan sin CadQuery. El arranque, los controles y el despliegue están explicados con mayor detalle en [app/README.md](app/README.md).

### Recorrido por la interfaz

1. En **1. Reconstrucción**, seleccione un ejemplo sintético, **CSV de desplazamientos** más JSON de calibración, o **RayData NPZ**. Pulse el botón de preparación correspondiente. Para comenzar sin datos propios, elija **Curvatura suave** y **Cargar ejemplo sintético**.
2. Revise los índices, planos de medición, **dos alturas conocidas sobre un mismo rayo** y cotas de altura de cada cara. Esas referencias geométricas son entradas independientes del experimento. Pulse **Reconstruir**. Solo este botón ejecuta la optimización inversa.
3. Examine la geometría 3D, los rayos, los diagnósticos, el mapa 2D de `g − f` y las vistas independientes de cada cara. El mapa muestra separación **en Z entre intersecciones del mismo rayo**; por lo general no es espesor normal ni distancia entre puntos con el mismo XY físico. La exageración vertical afecta solo la vista.
4. Pulse **Preparar STL y reporte** para descargar una malla cerrada y su informe de calidad. Si CadQuery está instalado y la aproximación pasa sus comprobaciones, también puede preparar un STEP aproximado. Las paredes laterales cierran la apertura medida: **no son bordes de pieza medidos**.
5. En **2. Validación forward**, compare los rayos calculados con las salidas medidas. Puede interpolar dos interfaces interiores entre las caras recuperadas, asignar índices a tres regiones y variar la fracción de la capa central. Con CadQuery también puede cargar caras de un STEP, registrarlas manualmente y trazarlas en el orden elegido.

Mover los controles de la validación reutiliza la reconstrucción guardada en la sesión. La app funciona también con un CSV cargado por el usuario: la validación forward requiere que la reconstrucción de ese CSV haya terminado satisfactoriamente.

## Qué debe medir el experimento

Cada fila del CSV representa **un rayo identificado**, no una superficie. Se necesita conocer dónde cruza ese rayo un plano de entrada `z = h₁`, su dirección incidente y el lugar donde aparece su punto luminoso en **dos planos de observación** después del vidrio. Los dos planos pueden obtenerse moviendo una pantalla calibrada entre dos posiciones conocidas, siempre que la fuente, la muestra, el registro espacial y la correspondencia de rayos se mantengan.

En cada plano se compara la posición del punto **con vidrio** con la posición de referencia **sin vidrio**. El CSV guarda la diferencia en X e Y, ya convertida a mm. No son desplazamientos de la superficie ni mediciones de espesor. Una pantalla entrega una posición; las dos posiciones permiten calcular la dirección de salida. Ambas pantallas deben estar registradas en el mismo sistema cartesiano, ser paralelas al plano XY que usa este conversor y quedar después de todas las interfaces ópticas.

| Columna CSV | Significado |
|---|---|
| `ray_id` | Identificador único que vincula las adquisiciones del mismo rayo. |
| `row`, `col` | Fila y columna, desde cero, de la cuadrícula de rayos incidentes. |
| `source_x_mm`, `source_y_mm` | Posición XY del rayo en el plano de entrada `h1_mm`. |
| `screen1_dx_mm`, `screen1_dy_mm` | Posición con vidrio menos posición sin vidrio en la primera pantalla. |
| `screen2_dx_mm`, `screen2_dy_mm` | La misma diferencia en la segunda pantalla. |
| `in_x`, `in_y`, `in_z` | Opcionales: dirección incidente individual; si se usan, deben estar las tres en cada fila. |

El CSV es UTF-8, separado por comas, con encabezado y punto decimal. La cuadrícula debe ser rectangular, completa, creciente en X e Y y de al menos `3 × 3`; faltantes, duplicados y números no finitos se rechazan. La calibración JSON establece `schema: "ray-displacements-v1"`, `units: "mm"`, `h1_mm`, `screen1_z_mm`, `screen2_z_mm`, `n1`, `n2`, `n3` y `incident_direction` cuando no hay columnas `in_*`. También puede contener `anchors` y las cotas `f_bounds_mm`, `g_bounds_mm`.

Este es un ejemplo **de formato** con fuente paralela a Z. Los valores de alturas de referencia y cotas deben sustituirse por la calibración independiente de la pieza que se mida:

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

`screen1_z_mm` pasa a ser el plano de salida `h2` de RayData. Si faltan `anchors` o las cotas en el JSON, la aplicación permite introducirlas antes del ajuste; el NPZ de mediciones tampoco las contiene. El identificador del ancla debe coincidir exactamente con un `ray_id` del CSV.

Para una dirección incidente `u` y una pantalla en `zₖ`, el conversor calcula la posición sin pieza `Bₖ` y la posición medida `Qₖ`:

```text
Bₖ = fuente_xy + (zₖ − h₁) · u_xy / u_z
Qₖ = Bₖ + desplazamientoₖ
w_out = normalizar(Q₂x − Q₁x, Q₂y − Q₁y, z₂ − z₁)
exit_xy = Q₁
```

Así se construye el archivo interno **RayData NPZ**. El conversor parte de coordenadas físicas calibradas: no lee imágenes de cámara, no calcula centroides, no calibra distorsión y no asocia automáticamente puntos entre pantallas. La explicación detallada del montaje, las columnas, los signos y las salidas de archivo está en [examples/displacements/README.md](examples/displacements/README.md).

### Referencias necesarias además de los rayos

La app pide las alturas `f_ref` y `g_ref` de la cara frontal y posterior en las intersecciones de **un mismo rayo**, más rangos plausibles `f_bounds_mm` y `g_bounds_mm`. También necesita planos y posiciones calibrados e índices de refracción conocidos. Esas alturas no se deducen automáticamente del espesor nominal ni de los rayos salientes. Por ejemplo, una lámina plana iluminada normalmente puede trasladarse en Z sin modificar sus rayos de salida: su colocación necesita una referencia externa.

Las cotas de las dos caras pueden solaparse en Z en muestras curvas. En ese caso, la app mantiene `g > f` para cada rayo con [app/curved_reconstruction.py](app/curved_reconstruction.py). El script de investigación `measurements_to_rays.py --reconstruct` usa el solucionador original y requiere cotas separadas; para ejemplos curvos de escala de parabrisas use la app o `app.io_adapters.run_reconstruction`.

## Entradas y salidas del cálculo

| Objeto | Contenido y dimensiones |
|---|---|
| CSV + JSON | Desplazamientos de dos pantallas; calibración óptica y geométrica. |
| RayData NPZ | `x: (nx,)`, `y: (ny,)`, `w_in` y `w_out: (ny,nx,3)`, `exit_xy: (ny,nx,2)`; escalares `h1,h2,n1,n2,n3`. |
| Reconstrucción | `f,g: (ny,nx)` son alturas en las intersecciones de rayos; `p1,p2: (ny,nx,3)` son puntos XYZ **físicos** de las dos caras. Incluye diagnósticos de ajuste, residuos, cotas y refracción. |
| Vista de espesores | `g − f: (ny,nx)` es separación en Z por rayo incidente; no equivale necesariamente a espesor normal. |
| STL | Triángulos de ambas caras más paredes laterales inferidas; coordenadas numéricas en mm. STL no declara sus unidades: seleccione mm al importarlo. |
| STEP opcional | Sólido aproximado con caras spline y lados inferidos, sujeto a comprobación geométrica y diferencia de volumen frente al STL inferior a 0.5 %. |
| Validación forward | Puntos y direcciones de salida predichos, rayos válidos, diferencias de posición en mm, diferencias angulares en mrad, mapas, OPL e índice efectivo descriptivo. |

Las superficies `p1/p2` se usan para exportar CAD: sus XY físicos pueden diferir de las coordenadas `x/y` que etiquetan los rayos de entrada. El informe STL comprueba propiedades de la malla, pero no certifica intersecciones globales ni tolerancias de fabricación. El STEP es una aproximación de las caras medidas y no un modelo paramétrico original del fabricante.

## Cómo funciona la reconstrucción

Para cada rayo, el método busca dos alturas desconocidas `f(x,y)` y `g(x,y)`. Con ellas localiza los puntos físicos donde el rayo corta cada cara, calcula el segmento interior y aplica la ley de Snell en ambas interfaces. Las ecuaciones del artículo relacionan las derivadas espaciales de `f` y `g` con las pendientes exigidas por esas direcciones y por los índices conocidos.

El código discretiza las derivadas sobre la cuadrícula de entrada y minimiza la suma ponderada de los **cuatro residuos**: derivada en X e Y de cada una de las dos alturas menos la derivada exigida por Snell. Usa `scipy.optimize.least_squares`, fija exactamente las dos referencias de altura y respeta las cotas. Las dos superficies se ajustan conjuntamente. El ajuste no recibe la geometría verdadera de los ejemplos sintéticos. Una función objetivo pequeña o un optimizador convergente no demuestran por sí solos que la geometría física sea única o precisa.

Para la validación opcional de capas, si `P₁` y `P₂` son puntos recuperados del mismo rayo y `m` es la fracción central, se forman cuatro interfaces en las fracciones `0`, `(1−m)/2`, `(1+m)/2` y `1` del segmento `P₁ → P₂`. Se traza la luz por los índices de aire/capa exterior/capa central/capa exterior/aire. Las dos caras interiores son **interpolaciones hipotéticas**; sus anchos siguen el conector entre puntos correspondientes, que puede diferir de la normal geométrica. La app compara **multicapa frente a medición**, **multicapa frente al modelo homogéneo** y **modelo homogéneo frente a medición**. La última comparación muestra el error que ya existía antes de ensayar nuevas capas.

Si se proporciona un STEP con interfaces identificables, la app puede usar sus caras teseladas en lugar de las interfaces interpoladas para una comparación forward. El usuario debe revisar orden, unidades, entidades ópticas y registro espacial; el archivo CAD no identifica automáticamente materiales ni caras válidas.

## Ejemplos incluidos y ruido

Los ejemplos de [app/examples/](app/examples/) son **simulaciones ideales**, no mediciones de laboratorio. Cubren una apertura de entrada de `1500 × 1000 mm`, con **6.38 mm de separación normal en la geometría verdadera**, índices `1 / 1.52 / 1`, fuente paralela a `+Z`, plano de entrada `Z = 0 mm` y pantallas en `Z = 1000` y `1500 mm`. La app incluye curvatura suave, dos planos, lámina inclinada, curvatura cilíndrica, esferas, paraboloides, curvatura excéntrica y forma libre. Las geometrías intensas son casos de prueba, no especificaciones de parabrisas.

Cada carpeta contiene `desplazamientos.csv`, `calibracion.json`, `ray_data.npz`, `referencias_npz.json` y `truth.json`. El CSV y el NPZ expresan el mismo experimento; `truth.json` contiene la forma conocida para comprobación y **no entra en el ajuste**. La app también permite descargar el CSV, la calibración y el NPZ de la cuadrícula seleccionada. Los archivos en [examples/displacements/](examples/displacements/) son un ejemplo de investigación más pequeño, de `30 × 30 mm`, con ruido simulado.

Puede generar una versión con ruido del [CSV de paraboloides](app/examples/paraboloids/desplazamientos.csv) mediante [app/add_displacement_noise.py](app/add_displacement_noise.py). El comando siguiente añade ruido gaussiano independiente con desviación estándar **0.001 mm (1 µm)** a cada componente de desplazamiento:

```powershell
.venv/Scripts/python.exe -m app.add_displacement_noise app/examples/paraboloids/desplazamientos.csv desplazamientos_paraboloides_ruido.csv --sigma-mm 0.001 --seed 42
```

El script crea un archivo nuevo y conserva el original. Cargue el CSV generado con [la calibración de paraboloides](app/examples/paraboloids/calibracion.json); su campo `noise` describe los datos originales ideales, por lo que debe actualizarlo a su ruido simulado si va a archivar ambos archivos como pareja. Este ruido es ilustrativo, no una incertidumbre medida del instrumento. En el ejemplo de paraboloides, una realización de 1 µm por componente elevó el error RMS de altura reconstruida de aproximadamente `0.00009 mm` a `1.86 mm` en la cara frontal, y de `0.00007 mm` a `1.66 mm` en la posterior. Las derivadas espaciales de datos ruidosos pueden amplificar los errores. La precisión real debe evaluarse con calibración experimental, repeticiones y metrología independiente.

## Uso sin la interfaz

Para el ejemplo pequeño de conversión, reconstrucción y STL con cotas separadas:

```powershell
.venv/Scripts/python.exe measurements_to_rays.py examples/displacements/measurements.csv --calibration examples/displacements/calibration.json --output output/measurement_pipeline/rays.npz --reconstruct
.venv/Scripts/python.exe reconstruction_to_stl.py output/measurement_pipeline/rays_reconstruction.npz --output output/measurement_pipeline/glass.stl
```

Para datos propios con cotas que se solapan, use la carga y el ajuste de [app/io_adapters.py](app/io_adapters.py), o la interfaz. En Python, `read_csv_upload(csv_bytes, json_bytes)` devuelve `(data, settings)` y `run_reconstruction(data, anchors, f_bounds, g_bounds)` devuelve `f`, `g`, `p1`, `p2` y `diagnostics`. El NPZ se puede cargar con `reconstruction.load_ray_data`.

El cuaderno [geometria_optica.ipynb](geometria_optica.ipynb) explica el método original de dos caras, sus ecuaciones y demostraciones. [forward_multicapa_vidrio_laminado.ipynb](forward_multicapa_vidrio_laminado.ipynb) aborda el trazado de varias interfaces. [tools/build_laminated_notebook.py](tools/build_laminated_notebook.py) puede generar `laminated_glass_reconstruction.ipynb`, un cuaderno independiente con una extensión **restringida** de cuatro interfaces: una forma base ajustada y las demás caras como desplazamientos normales con espesores e índices conocidos. Ese cuaderno generado no forma parte de los archivos presentes hasta ejecutar el generador. Su función objetivo compara rayos predichos y medidos; no es la extensión directa de las PDE de dos caras del artículo.

Para los cuadernos use también las dependencias de [requirements.txt](requirements.txt). `tools/build_notebook.py` **sobrescribe** el cuaderno original si se ejecuta; `tools/execute_notebook.py` ejecuta el cuaderno existente.

## Pruebas y límites

```powershell
.venv/Scripts/python.exe -m pytest app_tests tests -q
```

[app_tests/](app_tests/) verifica la interfaz, importación, reconstrucción, comparación forward, exportaciones, ejemplos y despliegue. [tests/](tests/) cubre física, ecuaciones e integración de los scripts originales. Las pruebas que requieren CadQuery se omiten cuando no está instalado. Las pruebas sintéticas y de consistencia no sustituyen una validación con mediciones reales y geometría conocida de forma independiente.

El modelo inverso presupone superficies suaves representables como altura `Z(X,Y)`, correspondencia correcta de rayos, transmisión hacia `+Z`, índices conocidos y una cuadrícula completa. Puede fallar o ser ambiguo con sobrepliegues, pérdidas de rayos, reflexiones, dispersión, datos mal registrados, errores sistemáticos, cambios de índice con la longitud de onda o geometrías fuera de las cotas. El ajuste actual no estima incertidumbres, espesores de capas reales ni índices desconocidos. El índice efectivo `1.52` es una aproximación que debe calibrarse para el material y la longitud de onda del experimento.

## Organización y despliegue

| Ruta | Función |
|---|---|
| [app/](app/) | Streamlit, ejemplos de parabrisas, visualización, validación forward, CAD y exportación. |
| [reconstruction.py](reconstruction.py) | Modelo inverso original de dos caras, ley de Snell, pérdida y solver. |
| [measurements_to_rays.py](measurements_to_rays.py) | Conversión de CSV y JSON calibrados a RayData. |
| [reconstruction_to_stl.py](reconstruction_to_stl.py) | Malla STL y controles de calidad del flujo de investigación. |
| [demo.py](demo.py), [plots.py](plots.py) | Demostraciones y figuras del método original. |
| [app/INPUTS_OUTPUTS.md](app/INPUTS_OUTPUTS.md), [app/IMPLEMENTATION.md](app/IMPLEMENTATION.md) | Contratos de datos y detalles de implementación de la aplicación. |
| [app/README.md](app/README.md) | Guía de uso detallada, limitaciones, contraseña y despliegue. |

La app puede ejecutarse con [Dockerfile](Dockerfile) y publicarse en un servicio que admita contenedores y WebSockets. La imagen incluye CadQuery. La guía de [app/README.md](app/README.md) explica Docker local, la contraseña opcional `APP_PASSWORD` y opciones de alojamiento. Antes de cargar datos de empresa en una instancia pública, configure los permisos de acceso del proveedor y evite incluir archivos o secretos reales en Git. Las cargas y resultados de la app permanecen en la sesión del servidor y se pierden al reiniciarla; descargue lo que necesite conservar.
