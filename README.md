# Reconstrucción óptica de vidrio

Aplicación Streamlit para estimar **las dos superficies exteriores** de un vidrio
a partir de desplazamientos ópticos calibrados. Integra carga de mediciones,
reconstrucción mediante optimización, visualización, exportación STL/STEP y
comparación de rayos mediante simulación forward.

El vidrio laminado se representa durante el ajuste por un medio homogéneo de
índice efectivo conocido, normalmente `1.52`, entre aire de índice `1`. La app
permite después evaluar capas interiores supuestas o interfaces de un CAD.
Esas capas interiores no se identifican de forma independiente en el ajuste.
Los ejemplos incluidos son sintéticos y la precisión industrial queda pendiente
de validación experimental.

## Contenido

- [Software, licencias y dependencias](#software-licencias-y-dependencias)
- [Instalación y ejecución](#instalación-y-ejecución)
- [Entradas](#entradas)
- [Guía de uso y salidas](#guía-de-uso-y-salidas)
- [Ejemplo reproducible con mediciones curvas y ruido](#ejemplo-reproducible-con-mediciones-curvas-y-ruido)
- [Método y limitaciones](#método-y-limitaciones)
- [Pruebas, estructura y documentación](#pruebas-estructura-y-documentación)

## Software, licencias y dependencias

Se recomienda **Python 3.13 de 64 bits**, como en la imagen Docker. La interfaz
funciona en un navegador. Los cálculos y archivos usan **mm**; las direcciones
son vectores unitarios y los rayos avanzan hacia `+Z`.

| Dependencia | Versión de la app | Uso | Licencia principal |
|---|---|---|---|
| NumPy | 2.5.4 | Arreglos y geometría | BSD y avisos de componentes |
| SciPy | 1.18.1 | Optimización y búsqueda espacial | BSD y avisos de componentes |
| Streamlit | 1.68.0 | Aplicación web | Apache 2.0 |
| Plotly | 7.1.0 | Figuras interactivas y PNG | MIT |
| Numba | 0.68.1 | Dependencia numérica del proyecto | BSD |
| CadQuery | 2.8.0 | Importación y exportación STEP | Apache 2.0 |
| pytest | 9.2.0 | Pruebas | MIT |

`requirements.txt` delega en [app/requirements.txt](app/requirements.txt), que
declara estas versiones e incluye soporte STEP para el servidor. Los cuadernos
de investigación tienen dependencias adicionales en
[notebooks/requirements.txt](notebooks/requirements.txt).

**El proyecto todavía no declara una licencia propia en un archivo LICENSE.**
La decisión corresponde a sus titulares. Las dependencias conservan sus licencias
y avisos; consulte [software y licencias](docs/LICENCIAS.md). Esta entrega no
otorga permisos adicionales sobre código, datos o marcas de terceros.

## Instalación y ejecución

Ejecute los comandos desde la raíz del repositorio. En Windows/PowerShell:

```powershell
py -3.13 -m venv .venv
.venv/Scripts/python.exe -m pip install -r requirements.txt
.venv/Scripts/python.exe -m streamlit run app/main.py
```

En Linux/macOS, con Python 3.13 disponible:

```bash
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m streamlit run app/main.py
```

Abra la dirección indicada, normalmente `http://localhost:8501`. Para detener
el servidor use `Ctrl+C` en su terminal. No necesita activar el entorno si usa
directamente su ejecutable como en los comandos anteriores.

Para ejecutar la imagen con dependencias CAD y bibliotecas del sistema incluidas:

```bash
docker build -t vidrio-optico .
docker run --rm -p 7860:7860 vidrio-optico
```

Abra `http://localhost:7860`. Esto requiere un motor Docker activo. Las instrucciones
de contraseña `APP_PASSWORD`, alojamiento y configuración de servidor están en
[operación y despliegue](docs/OPERACION.md). En Streamlit Community Cloud conserve
`app/main.py` como entrada y `app/requirements.txt` junto a ella; esa lista incluye
CadQuery para que STEP esté disponible también en la instancia remota.

## Entradas

La app admite tres orígenes: **ejemplo sintético**, **CSV de desplazamientos más
calibración JSON** o **RayData NPZ**. Se debe conservar la correspondencia del
mismo rayo en todas las mediciones y usar una cuadrícula rectangular completa,
de al menos `3 × 3`, sin celdas duplicadas ni números no finitos.

### CSV de desplazamientos

Cada fila representa un rayo. El archivo es UTF-8, separado por comas, con
encabezado y punto decimal. Se mide la posición de cada punto luminoso con y
sin vidrio sobre dos pantallas situadas después de toda la muestra. Las pantallas
son planos XY a diferentes Z, registrados en el mismo marco cartesiano. Se pueden
adquirir secuencialmente si la muestra, la fuente y el registro permanecen estables.

| Columna | Significado |
|---|---|
| `ray_id` | Identificador único compartido por las dos adquisiciones. |
| `row`, `col` | Índices de cuadrícula desde cero. X aumenta por columnas; Y por filas. |
| `source_x_mm`, `source_y_mm` | XY donde el rayo incidente cruza el plano `h1_mm`. |
| `screen1_dx_mm`, `screen1_dy_mm` | Posición con vidrio menos posición sin vidrio en pantalla 1. |
| `screen2_dx_mm`, `screen2_dy_mm` | La misma diferencia en pantalla 2. |
| `in_x`, `in_y`, `in_z` | Opcionales: dirección incidente por rayo; deben existir las tres. |

La app recibe posiciones ya calibradas en mm. La conversión desde píxeles,
corrección de distorsión, alineación de pantallas e identificación de rayos se
realizan previamente en el experimento.

### Calibración JSON y referencias geométricas

| Campo | Información requerida |
|---|---|
| `schema`, `units` | `ray-displacements-v1` y `mm`. |
| `h1_mm` | Z del plano de posiciones incidentes. |
| `screen1_z_mm`, `screen2_z_mm` | Z de las pantallas; `h1 < screen1 < screen2`. |
| `incident_direction` | Dirección común si no existen columnas `in_*`; `[0,0,1]` para fuente colimada en Z. |
| `n1`, `n2`, `n3` | Índices de entrada, vidrio representativo y salida. |
| `anchors.ray_id` | Identificador del rayo de referencia. |
| `anchors.f_mm`, `anchors.g_mm` | Dos alturas Z conocidas donde ese mismo rayo corta las caras. |
| `f_bounds_mm`, `g_bounds_mm` | Límites plausibles de altura para cada cara. |

Las alturas de referencia deben obtenerse independientemente y estar estrictamente
dentro de las cotas de su cara y entre los planos de entrada y salida. La altura
posterior de referencia debe superar la frontal. Las cotas pueden solaparse en Z
en la app para superficies curvas. Si faltan referencias o cotas en el JSON,
introdúzcalas en el formulario. El espesor nominal por sí solo no sustituye estas
dos alturas de intersección de un mismo rayo.

El JSON debe corresponder a la geometría y al montaje del CSV. El ejemplo de entrega
incluye su [calibración correcta](examples/curved_noisy/calibracion.json).

### Alternativa RayData NPZ

Contiene `x: (nx,)`, `y: (ny,)`, `w_in` y `w_out: (ny,nx,3)`,
`exit_xy: (ny,nx,2)` y escalares `h1,h2,n1,n2,n3`. `h2` corresponde a la primera
pantalla. Las referencias geométricas se introducen por separado en la UI.

El conversor obtiene la dirección saliente normalizando el vector que une los
dos puntos medidos. Una sola pantalla generalmente no determina simultáneamente
posición y dirección. Véase [entradas y salidas](docs/ENTRADAS_SALIDAS.md).

## Guía de uso y salidas

1. Seleccione el origen y pulse **Preparar CSV**, **Preparar NPZ** o **Cargar
   ejemplo sintético**, según corresponda.
2. Revise referencias, cotas, índices y planos en **1. Reconstrucción**. Pulse
   **Reconstruir** para ejecutar el ajuste. `max_nfev` limita las evaluaciones.
3. Examine los diagnósticos y las figuras. Puede girar la cámara y exportar PNG
   desde la barra de Plotly. La vista inicial coloca entrada a la izquierda y
   salida a la derecha. Exagerar Z o desplazar la vista de una cara no altera CAD.
4. Pulse **Preparar STL y reporte** y descargue ambos. Con soporte CAD disponible,
   puede usar **Preparar STEP aproximado** y descargarlo si pasa sus comprobaciones.
5. En **2. Validación forward**, modifique fracción central e índices o seleccione
   interfaces STEP. Los controles reutilizan la geometría ya reconstruida.

| Salida | Interpretación |
|---|---|
| Geometría 3D y rayos | Dos caras reconstruidas y segmentos incidentes/interiores/salientes. |
| Mapa 2D `g − f` | Separación Z entre intersecciones del mismo rayo, en mm; no necesariamente espesor normal. |
| Vistas de cada cara | Forma frontal y posterior sobre sus propios planos de referencia visuales. |
| Diagnósticos | Convergencia, energía, residuos de PDE/Snell, cotas y comprobaciones geométricas. |
| `vidrio.stl` y reporte JSON | Malla cerrada en mm y comprobaciones de calidad. |
| STEP y reporte opcionales | Aproximación spline; exige sólido válido y diferencia de volumen respecto al STL menor de 0.5 %. |
| `mediciones.npz` | Mediciones RayData portables; no es el archivo de superficies reconstruidas. |
| Métricas forward | RMSE y máximo de posición en mm y dirección en mrad, con conteos de rayos válidos. |

El STL cierra la **apertura medida** con paredes inferidas. No mide el contorno
real de fabricación. Seleccione mm al importarlo porque STL no guarda unidades
estándar. La comprobación de volumen STEP no certifica distancia superficial ni
tolerancia de fabricación. El resultado numérico interno contiene `f,g: (ny,nx)`
y `p1,p2: (ny,nx,3)`; estos últimos son los puntos físicos usados para exportación.

## Ejemplo reproducible con mediciones curvas y ruido

Use exclusivamente esta pareja de archivos:

- [desplazamientos_curve_noisy.csv](examples/curved_noisy/desplazamientos_curve_noisy.csv)
- [calibracion.json](examples/curved_noisy/calibracion.json)

El CSV original se conserva sin cambios. Aunque su nombre dice “curve”, contiene
el caso de **paraboloides**, `21 × 21` rayos sobre `1500 × 1000 mm`, con ruido
gaussiano de `σ = 0.001 mm` por componente y semilla `42`. La geometría verdadera
tiene separación normal de `6.38 mm`, fuente `+Z` e índices `1 / 1.52 / 1`.

**No lo combine con `app/examples/calibracion.json`:** ese JSON pertenece a la
curvatura suave ideal y tiene cotas diferentes. La pareja de entrega usa la
calibración correspondiente a `app/examples/paraboloids/`. El historial y los
comandos para regenerar la realización están en el [README del ejemplo](examples/curved_noisy/README.md).

Para reproducirlo en la app:

1. Arranque Streamlit según la instalación anterior.
2. Elija **CSV de desplazamientos** y cargue los dos archivos de esta sección.
3. Pulse **Preparar CSV**. Debe reconocer `21 × 21` rayos. La referencia está en
   fila/columna `10`, con `f = 300 mm`, `g = 306.38 mm`; cotas frontales `[100,550]`
   y posteriores `[100,565]` mm. Pantallas en Z `1000` y `1500` mm.
4. Pulse **Reconstruir**, examine el mapa `g − f` y descargue STL y reporte.
5. En validación deje inicialmente los tres índices interiores en `1.52` y la
   fracción central en `1/3`. Revise la consistencia entre trazado homogéneo y
   multicapa de índices iguales, los rayos excluidos y el error frente a medición.
6. Cambie el índice central para estudiar la hipótesis de laminado. Esto no vuelve
   a estimar las superficies ni identifica el material real.

El ruido puede inducir errores apreciables de forma aun con convergencia. Esta
demostración sirve para reproducir y estudiar el método, no para acreditar una
precisión industrial. Los resultados verificados y sus tolerancias de lectura
están en la documentación del ejemplo.

## Método y limitaciones

La reconstrucción se basa en Rubinstein y Wolansky, *Reconstruction of Optical
Surfaces from Ray Data*, Optical Review 8, 281–283 (2001),
[DOI: 10.1007/s10043-001-0281-4](https://doi.org/10.1007/s10043-001-0281-4).
Se buscan conjuntamente dos campos de altura. Las direcciones incidentes,
salientes e interiores exigen pendientes por Snell; se minimiza el desacuerdo
con las derivadas discretas de las dos alturas mediante `least_squares`. Las
referencias se fijan exactamente. La geometría verdadera no entra en el ajuste.

La validación forward compara capas supuestas con mediciones y con el modelo
homogéneo. También muestra el error homogéneo frente a medición, que incluye el
error previo de reconstrucción y discretización. Las caras internas interpoladas
siguen conectores entre puntos del mismo rayo y no garantizan espesor normal
uniforme. El trazado STEP requiere selección, orden y registro explícitos de caras.

Se presuponen caras suaves sin pliegues en su proyección XY, correspondencia de
rayos correcta, transmisión hacia `+Z` e índices conocidos. Faltantes, dispersión,
reflexiones múltiples y formas con voladizos quedan fuera del ajuste actual.
No se estiman índices, incertidumbre ni capas internas desconocidas. Las derivadas
amplifican ruido; converger no prueba unicidad ni exactitud. La referencia de
`6.38 mm` es una condición de simulación, no un rango de aplicabilidad validado.

## Pruebas, estructura y documentación

Desde la raíz, en el mismo entorno:

```powershell
.venv/Scripts/python.exe -m pytest app_tests tests -q
```

Las pruebas cubren física, reconstrucción, conversión, STL/STEP, interfaz, forward
y arranque HTTP real. Incluyen comparaciones independientes y casos de refinamiento.
Las pruebas CAD requieren CadQuery; el build Docker requiere su motor y no se
deduce del arranque local. Los datos de regresión se conservan con las pruebas.
La revisión de organización obtuvo 98 pruebas aprobadas y una aserción de tiempo
CAD fallida, presente también en la ejecución inicial; consulte los
[resultados y límites de verificación](docs/VERIFICACION.md).

```text
app/                  Interfaz y servicios; ejemplos integrados y despliegue
docs/                 Operación, formatos, arquitectura y licencias
examples/curved_noisy/ Ejemplo reproducible de entrega
examples/displacements/ Ejemplo pequeño del flujo de investigación
notebooks/            Investigación histórica y dependencias opcionales
tools/                Generadores y ejecutor originales
app_tests/, tests/    Pruebas de aplicación y del núcleo
reconstruction.py     Modelo inverso y física reutilizada
measurements_to_rays.py Conversor de mediciones
reconstruction_to_stl.py Exportador del flujo original
demo.py, plots.py     Soporte reutilizado por la app y las demos
Dockerfile            Imagen desplegable con CAD
```

Los módulos conservan sus rutas e importaciones para mantener el comportamiento
existente. `output/` contiene resultados locales regenerables y se excluye de Git.
Las cargas/resultados de la app viven en la sesión del servidor; descargue lo que
necesite conservar. Los archivos `.streamlit/secrets.toml` y `.env` son locales.

- [Arquitectura y cambios de organización](docs/ARQUITECTURA.md)
- [Operación avanzada y despliegue](docs/OPERACION.md)
- [Entradas y salidas detalladas](docs/ENTRADAS_SALIDAS.md)
- [Implementación](docs/IMPLEMENTACION.md)
- [Software y licencias](docs/LICENCIAS.md)
- [Resultados de verificación](docs/VERIFICACION.md)
- [Cuadernos de investigación](notebooks/README.md)
