# Resumen de la aplicación y significado de entradas y salidas

La aplicación ajusta **dos caras externas** de un vidrio a rayos de entrada y
salida conocidos. El laminado se aproxima por un medio homogéneo de índice n2.
Después compara una hipótesis de capas interpoladas o interfaces CAD con las
mediciones originales. El ajuste inverso solo se ejecuta al pulsar **Reconstruir**.

Los nuevos ejemplos tienen 1.50 m de extensión en X, 1.00 m en Y y espesor normal
de 6.38 mm. Los cálculos, CSV, NPZ y CAD usan **mm**, nunca metros implícitos.
La vista inicial sitúa entrada a la izquierda y salida a la derecha; los rayos
siguen avanzando en +Z en el sistema físico.

## Entradas de reconstrucción

| Entrada | Formato / unidades | Significado |
|---|---|---|
| Origen de mediciones | Ejemplo, CSV+JSON o NPZ | Forma de introducir los mismos campos de rayos |
| Geometría del ejemplo | Lista de ocho casos | Superficies conocidas usadas solo para generar datos sintéticos |
| Puntos por eje | Entero impar, 5–81 en la UI | Cantidad de rayos por dimensión; N² rayos en los ejemplos |
| Fila/columna del rayo de referencia | Enteros desde 0 | Identifica un rayo coincidente entre entrada/salida |
| f y g de referencia | mm | Alturas Z medidas de sus intersecciones con cara frontal/posterior; no espesor a XY común |
| Cotas inferior/superior f | Dos valores en mm | Intervalo admisible para todas las alturas frontales |
| Cotas inferior/superior g | Dos valores en mm | Intervalo admisible para todas las alturas posteriores |
| n1 | Sin unidades; defecto 1 | Índice del medio antes del vidrio |
| n2 | Sin unidades; defecto 1.52 | Índice representativo del vidrio homogéneo; no se estima al ajustar |
| n3 | Sin unidades; defecto 1 | Índice después del vidrio |
| h1 | mm; ejemplos 0 | Altura del plano donde se conocen los puntos y direcciones incidentes |
| h2 | mm; ejemplos 1000 | Altura de la primera pantalla; allí se especifica `exit_xy` |
| max_nfev | Entero; defecto 400 | Máximo de evaluaciones del optimizador |

Cada referencia debe estar dentro de las cotas de su propia cara y de los planos
h1/h2. Debe cumplirse `g_ref>f_ref` y `g_sup>f_sup`. Las cotas globales pueden
solaparse: el nuevo ajuste de la app mantiene `g>f` en cada rayo.
Si faltan referencias/cotas, sus casillas quedan vacías: deben introducirse
antes de ajustar. Conocer el índice y espesor por sí solos no garantiza una
reconstrucción única para cualquier conjunto de rayos.

### CSV de desplazamientos

| Columna | Tipo / unidades | Significado |
|---|---|---|
| `ray_id` | Cadena única | Correspondencia del mismo rayo en ambas pantallas |
| `row`, `col` | Enteros desde 0 | Posición del rayo en la cuadrícula de entrada |
| `source_x_mm`, `source_y_mm` | mm | Punto donde el rayo cruza Z=h1; no posición de un emisor puntual |
| `screen1_dx_mm`, `screen1_dy_mm` | mm con signo | Punto con vidrio menos punto sin vidrio en pantalla 1 |
| `screen2_dx_mm`, `screen2_dy_mm` | mm con signo | El mismo desplazamiento en pantalla 2 |
| `in_x`, `in_y`, `in_z` | Opcionales, las tres columnas | Dirección incidente calibrada por rayo; el lector la normaliza |

La calibración JSON fija `schema=ray-displacements-v1`, `units=mm`, `h1_mm`,
`screen1_z_mm`, `screen2_z_mm`, `n1,n2,n3` y `incident_direction` si no hay
columnas de dirección por rayo. Puede incluir `anchors` mediante ray_id y f/g
en mm, más `f_bounds_mm,g_bounds_mm`.

Para cada pantalla se obtiene la posición absoluta `Qk = Bk + delta_k`, con
`Bk = fuente_xy + (zk-h1)*w_in_xy/w_in_z`. La dirección emergente es
`normalizar(Q2x-Q1x, Q2y-Q1y, z2-z1)`. Así, las dos pantallas determinan una línea.
Se requiere calibración previa de cámaras a mm y un marco cartesiano común.

En los archivos nuevos hay 441 registros. Ambas pantallas están después del
vidrio, en Z=1000 y Z=1500 mm. La cuadrícula de entrada es 1500×1000 mm; la fuente
es paralela a +Z y los desplazamientos sin objeto se calculan exactamente.

### RayData NPZ

| Campo | Forma NumPy | Significado |
|---|---|---|
| `x` | `(nx,)` | X de entrada por columna, en mm, creciente |
| `y` | `(ny,)` | Y de entrada por fila, en mm, creciente |
| `w_in` | `(ny,nx,3)` | Direcciones incidentes unitarias |
| `exit_xy` | `(ny,nx,2)` | Puntos de la primera pantalla Z=h2, en mm |
| `w_out` | `(ny,nx,3)` | Direcciones emergentes unitarias |
| `h1,h2` | Escalares | Planos de entrada/observación, en mm |
| `n1,n2,n3` | Escalares | Índices antes/dentro/después |

Este NPZ **no contiene referencias ni cotas**. El archivo
`referencias_npz.json` permite copiarlas al formulario para los datos sintéticos.
No intercambie el NPZ de mediciones con un NPZ que solo contenga superficies.

## Entradas de visualización y validación

| Control | Significado |
|---|---|
| Número de rayos reconstruidos / forward | Cantidad de trayectorias dibujadas; no descarta datos del ajuste ni de las métricas |
| Exageración Z | Factor visual del eje Z; 1 conserva escala física; no cambia resultados ni CAD |
| Mostrar superficies / rayos | Visibilidad de las trazas |
| Cámara Plotly | Giro/zoom libre; la vista inicial proyecta +Z hacia la derecha |
| Vista de cada interfaz | Alterna dos superficies 3D o dos mapas 2D lado a lado, después de g−f; cada cara usa su propia altura central como plano de referencia |
| Fracción central m | Fracción del ancho geométrico entre puntos correspondientes asignada a la capa central; limitada a [0.02,0.98] |
| Índice central | Índice de esa capa para forward; defecto n2; exige 1<n<3 |
| Índice de capas exteriores | Índice de las otras dos capas; defecto n2 |
| Ampliación de desviaciones | Amplía únicamente los vectores de comparación en la pantalla |
| Barrido / índices mínimo y máximo | Traza nueve índices centrales para comparar errores; no estima automáticamente el índice |

Las fracciones son `(1-m)/2,m,(1-m)/2`. Las caras internas se generan como
`S(λ)=p1+λ(p2-p1)`, con λ=0,(1-m)/2,(1+m)/2,1. No son interfaces recuperadas
de forma independiente. Sus anchos siguen los conectores entre rayos y no
equivalen necesariamente a espesores normales.

### Entradas CAD opcionales

- STEP/STP, agrupación por cara o shell, área mínima y tolerancia de teselación:
  determinan qué entidades se inspeccionan y con qué discretización.
- Selección y orden de interfaces: asignación explícita en el sentido de propagación.
- Corrección de unidad mm/cm/m: escala conocida; OCC normalmente ya convierte las
  unidades declaradas por STEP a mm.
- Traslaciones XYZ en mm y rotaciones XYZ en grados: registro explícito, aplicado
  alrededor del origen; se muestra la matriz y una superposición.
- Índice por capa CAD y confirmación de registro: datos para trazar las interfaces
  elegidas. El deslizador de ancho se desactiva porque los triángulos STEP no
  conservan correspondencia de rayos entre mallas.

## Salidas

| Salida | Formato / unidades | Interpretación |
|---|---|---|
| f y g | Arrays `(ny,nx)`, mm, en sesión | Alturas Z de intersección sobre los rayos correspondientes |
| p1 y p2 | Arrays `(ny,nx,3)`, mm, en sesión | Coordenadas XYZ físicas de las dos caras; se usan para CAD |
| Gráfico de reconstrucción | Plotly interactivo | Dos caras y tres tramos: incidente, interior y salida medida |
| Vistas individuales f/g | Dos figuras contiguas | ΔZ=Z−z₀ sobre el plano central de cada cara; coordenadas absolutas disponibles al pasar el cursor |
| Estado/mensaje del optimizador | Texto y booleano | Si terminó numéricamente; no certifica exactitud física |
| function_evaluations | Entero | Evaluaciones empleadas por el ajuste |
| energy / pde_slope_rms | Escalares | Coste integrado normalizado y RMS de las ecuaciones de pendientes |
| optimality | Escalar numérico | Indicador de estacionariedad usado por el optimizador |
| active_bounds | Entero | Alturas en las cotas; se advierte si no es cero |
| minimum_ray_z_separation_mm | mm | Mínimo g-f en Z sobre rayos; no espesor normal mínimo |
| front/back_snell_angle_rms_mrad | mrad | Discrepancia RMS con Snell usando normales de las mallas |
| front/back_minimum_xy_jacobian | Escalares | Comprobación de orientación y ausencia de pliegues XY locales |
| Anchos de capas | Media/mínimo/máximo en mm y porcentaje | Distancia interpolada entre puntos correspondientes |
| Gráfico forward | Plotly interactivo | Capas o CAD y trayectorias refractadas por tramo |
| RMSE/máximo de posición | mm | Diferencias de puntos de salida en la primera pantalla |
| RMSE/máximo de dirección | mrad | Ángulo entre direcciones emergentes |
| Rayos válidos / inválidos / borde | Enteros | Cobertura de las métricas; TIR/miss se excluyen; la extrapolación estructurada de media celda se marca como borde |
| Piso: base vs. medido | Las mismas métricas | Error de reconstrucción y discretización previo a cambiar índices/capas |
| Insignia de consistencia | Verde/rojo y error máximo en mm | Con índices internos iguales a n2, multicapa y base deben coincidir a menos de 1e-8 mm |
| Mapa/puntos/vectores de salida | Plotly | Dónde difieren modelo y mediciones; el mapa se etiqueta por coordenadas de entrada |
| OPL interno | Longitud óptica en mm, array de cálculo | Σ nᵢLᵢ dentro del vidrio; no incluye tramos de aire |
| n_eff_opl | Sin unidades; media/intervalo | Σ nᵢLᵢ / Σ Lᵢ, descriptor del camino, no índice equivalente exacto para todas las refracciones |
| Barrido | Gráfico y tabla | Error y rayos válidos al variar n central |
| RayData descargable | NPZ | Las mediciones que usa la reconstrucción |
| CSV/JSON sintéticos descargables | Archivos | El experimento ideal y sus referencias, para cargarlo de nuevo |
| STL y reporte | `.stl` binario, `.stl.json` | Superficies físicas trianguladas y cierre lateral inferido, en mm; reporte de área/volumen/topología |
| STEP y validación | `.step`, `.step.json` | Aproximación spline opcional; solo se ofrece si el sólido es válido/cerrado y su volumen concuerda con STL dentro del 0.5 % |

Las métricas se calculan con todos los rayos válidos comunes, no solo los dibujados.
STL/STEP cubren la apertura observada: sus paredes laterales no son bordes reales
medidos. La contraseña opcional controla acceso, no modifica el modelo óptico.

El primer ejemplo conserva su curvatura suave. Los demás usan inclinaciones,
cúpulas, curvatura cilíndrica, una silla de montar y ondas de amplitud mucho mayor,
con offset normal verdadero de 6.38 mm. La app permite rangos Z solapados usando
las mismas ecuaciones y una parametrización que conserva el orden por rayo. No
admite caras plegadas arbitrarias ni demuestra precisión industrial de un
parabrisas real; el error de discretización aumenta con la curvatura y debe
evaluarse refinando la cuadrícula.
