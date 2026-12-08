# Aplicación de reconstrucción óptica de vidrio

Guía detallada de **1. Reconstrucción**, **2. Validación forward**, entrada CAD
y despliegue. Para instalación y ejemplo de entrega consulte el [README principal](../README.md).
Las rutas de comandos de este documento son relativas a la raíz del repositorio.

## Ejecutar

Desde la raíz del repositorio, en PowerShell:

```powershell
.venv/Scripts/python.exe -m pip install -r app/requirements.txt
# CadQuery también está incluido en app/requirements.txt; esta lista separada se conserva para instalaciones específicas.
.venv/Scripts/python.exe -m pip install -r app/requirements-cad.txt
.venv/Scripts/python.exe -m streamlit run app/main.py
```

Abra la dirección local indicada por Streamlit, normalmente `http://localhost:8501`.
La aplicación conserva mediciones y resultados en la sesión del servidor. Las
cargas usan memoria o archivos temporales eliminados al terminar la lectura;
no se escriben en una base de datos. El caché de cálculo es en memoria y separado
por sesión, sin persistencia en disco. El despliegue y acceso opcional por
contraseña se explican al final. No se han publicado datos ni creado servidores
externos como parte de esta implementación.

## 1. Reconstrucción

1. Elija **Ejemplo sintético**, seleccione una geometría y pulse **Cargar ejemplo
   sintético**. Todos los ejemplos de la aplicación tienen apertura de **1500 ×
   1000 mm (1.50 × 1.00 m)** y **6.38 mm de espesor normal nominal**. La
   cuadrícula es impar y la fuente está colimada en +Z. También
   puede cargar **CSV de desplazamientos + calibración JSON** o **RayData NPZ**.
2. Complete las alturas frontales/posteriores conocidas sobre un mismo rayo y
   las cotas de ambas caras. Las alturas son referencias independientes, no
   parámetros recuperados de manera única a partir de cualquier medición.
   Si el CSV no incluye referencias/cotas en su JSON, el formulario permite
   introducirlas. El NPZ de mediciones nunca incluye estas referencias.
3. Revise índices y planos bajo **Avanzado**, si la calibración lo requiere.
   Cada referencia debe estar dentro de las cotas de su propia cara, entre h1
   y h2. Debe cumplirse `g_ref > f_ref` y `g_sup > f_sup`. Las cotas de ambas
   caras pueden solaparse en Z cuando el vidrio es curvo.
   `max_nfev` limita el número de evaluaciones del optimizador.
4. Pulse **Reconstruir**. Es el único control que ejecuta el ajuste inverso.
   Los controles posteriores usan la reconstrucción guardada y no vuelven a
   ajustar las superficies. Se muestran los diagnósticos y una advertencia
   cuando hay alturas en las cotas.
5. Explore las superficies y los tramos incidente/interior/salida medidos.
   Todas las longitudes se muestran en mm. A exageración Z=1 la escala es física.
   La cámara inicial coloca +Z de izquierda a derecha, con Y hacia arriba:
   entrada por la izquierda y salida por la derecha. No se rotan ni alteran
   las coordenadas físicas, el cálculo o los archivos CAD. La vista es ortográfica
   y se puede girar libremente.
   La barra de Plotly permite guardar figuras PNG de alta resolución.
   Después del mapa g−f aparecen **dos vistas lado a lado**, una por interfaz,
   cada una referida a la altura central de esa cara. Puede alternar superficies
   3D con planos de referencia y mapas 2D. El desplazamiento visual de Z no cambia
   las coordenadas recuperadas ni las exportaciones.
6. Pulse **Preparar STL y reporte**, luego descargue ambos archivos. El STL es
   una malla facetada en mm; impórtelo con esas unidades. La pared lateral cierra
   la apertura observada y **no mide los bordes reales de la pieza**. No es un
   sólido STEP paramétrico. No requiere cadquery. Con cadquery instalado puede
   preparar un **STEP aproximado**: ajusta caras spline y paredes regladas,
   cose un sólido y comprueba su validez/cierre y volumen. El botón de descarga
   solo aparece si el volumen difiere del STL menos de 0.5 %. Esta tolerancia
   no es una certificación de distancia superficial ni de fabricación.

El resultado de sesión contiene `data`, `anchors`, `p1,p2: (ny,nx,3)`,
`f,g: (ny,nx)` y diagnósticos escalares; no se conserva el objeto `optimizer`.

### Formatos y ejemplos

Todos los cálculos usan mm y rayos que avanzan en +Z. El NPZ debe contener
`x,y,w_in,exit_xy,w_out,h1,h2,n1,n2,n3` según el contrato existente.
`x` etiqueta columnas, `y` filas; direcciones `(ny,nx,3)`, puntos de salida
`(ny,nx,2)`. La cuadrícula debe ser completa, creciente y al menos 3×3.

El CSV necesita `ray_id,row,col,source_x_mm,source_y_mm,screen1_dx_mm,screen1_dy_mm,
screen2_dx_mm,screen2_dy_mm`. La dirección incidente se especifica como
`incident_direction` en el JSON o con las tres columnas `in_x,in_y,in_z`.
Las dos pantallas están en planos XY de alturas conocidas y en el mismo marco
cartesiano, después de toda la pieza. Los desplazamientos son «con vidrio menos
sin vidrio». La calibración convierte píxeles a mm antes de usar la aplicación.

Para cada pantalla: `Qk = fuente_xy + (zk-h1)*w_in_xy/w_in_z + desplazamiento_k`.
La salida es `w_out = normalizar(Q2x-Q1x, Q2y-Q1y, z2-z1)`; `exit_xy = Q1`.
Una pantalla sola no determina generalmente la dirección de salida.

En `app/examples/` se incluyen entradas **sintéticas ideales** de 21×21 rayos:

- `desplazamientos.csv` + `calibracion.json`: se cargan en la opción CSV.
- `ray_data.npz`: se carga en la opción NPZ. Para sus referencias, consulte
  `referencias_npz.json` y cópielas al formulario; ese JSON no es otra medición.
- `truth.json`: coeficientes de la geometría conocida, separados para pruebas.
  No se entrega esta forma al ajuste inverso.

Los archivos raíz corresponden a **curved**. Las subcarpetas `planes`,
`tilted_slab`, `parallel`, `spheres`, `paraboloids`, `eccentric` y `freeform`
contienen el mismo conjunto de archivos para las otras geometrías. Cada CSV
y NPZ representa exactamente el mismo experimento; no son simulaciones distintas.
Desde el desplegable **Descargar datos simulados de este ejemplo** también puede
obtener los archivos correspondientes al ejemplo y cuadrícula que haya elegido.

Los nuevos ejemplos usan índices 1/1.52/1 y no incluyen ruido. El plano de entrada
es Z=0 mm, la cara frontal se sitúa cerca de Z=300 mm, y las pantallas están en
Z=1000 y Z=1500 mm. En la cuadrícula 21×21, los pasos de entrada son 75 mm en X
y 50 mm en Y. La forma posterior es un offset normal exacto de 6.38 mm de la
frontal; el segmento refractado entre puntos correspondientes puede medir algo
más y no debe confundirse con ese espesor normal. Las alturas de referencia
exactas de cada caso están en sus JSON. Se pueden regenerar con
`.venv/Scripts/python.exe -m app.generate_examples`.
El generador puro `make_windshield_experiment` permite añadir ruido de pantalla
con `spot_sigma_mm`, pero los archivos suministrados son ideales. Los antiguos
datos de investigación en `examples/displacements/` siguen siendo compatibles.

El **primer ejemplo suave conserva todas sus mediciones originales**. Los otros
presets cambian de forma: planos inclinados al 7 % o 20 % en X, cilindro con
87.5 mm de sagita en Y, esfera de radio 2200 mm (aprox. 193 mm de sagita),
paraboloide de 117.5 mm de sagita, silla de montar y ondas con torsión. El ID
histórico `parallel` ahora corresponde al preset **Curvatura cilíndrica**.
Todos conservan 6.38 mm de separación normal en su geometría verdadera.

Para permitir vidrio delgado con curvatura importante, la app usa las mismas
cuatro ecuaciones y el mismo coste del artículo con una parametrización nueva
cuando se solapan las cotas Z. Se ajustan f y t∈[0,1], y se calcula
`g=L(f)+t*(g_sup-L(f))`, `L(f)=max(g_inf,f+ε)`, con ε=0.00001 mm. Así se
mantiene g>f por rayo sin exigir que todos los puntos frontales estén debajo
de todos los posteriores. Las referencias se mantienen exactas y no se usa la
forma verdadera ni un espesor fijo para inicializar o restringir la solución.
Con cotas disjuntas se sigue llamando al optimizador original sin modificarlo.

La ordenación es por rayos correspondientes y no certifica intersecciones
globales arbitrarias. Se sigue suponiendo que las caras son grafos suaves con
proyección XY no plegada y que los rayos transmitidos avanzan en +Z. No se
presentan estas mallas sintéticas como diseños de producción. La discretización
21×21 deja un error de forma apreciable en las funciones más intensas: el ejemplo
ondulado tiene aproximadamente 0.30 mm RMS de altura en esta prueba ideal,
frente a aproximadamente 1.26 mm con 11×11. Aumentar la cuadrícula permite evaluar
ese piso; no se debe confundir convergencia del ajuste con precisión industrial.
El espesor 6.38 mm describe la verdad de la simulación: el ajuste recupera ambas
caras y no impone espesor normal uniforme en toda la apertura.

Para estos nuevos archivos de cotas solapadas use la aplicación o
`app.io_adapters.run_reconstruction`. El script de investigación
`measurements_to_rays.py --reconstruct` mantiene su limitación original de cotas
disjuntas; su conversión CSV→NPZ sin ajuste sigue siendo compatible.

## 2. Validación forward

Se usan exactamente las caras reconstruidas `S0=p1`, `S3=p2`. Las otras dos son:

`S1 = p1 + ((1-m)/2)*(p2-p1)`

`S2 = p1 + ((1+m)/2)*(p2-p1)`

El deslizador limita `m` a [0.02,0.98]. Los tres porcentajes son
`(1-m)/2, m, (1-m)/2`; la suma es 100 %. Los anchos mostrados son las longitudes
del conector entre puntos correspondientes, con media/mínimo/máximo en la
apertura. **No equivalen en general al espesor normal**: la correspondencia se
estableció por rayos refractados, no por normales geométricas. En una lámina
plana la interpolación genera planos paralelos; coincide con offsets normales
para correspondencia normal. Estas caras interiores son una hipótesis geométrica,
no una reconstrucción adicional de las capas reales.

El motor busca celdas vecinas mediante un árbol espacial XY y prueba sus
triángulos en lotes NumPy. Las normales suaves usan las derivadas de segundo
orden del mismo modelo inverso, interpoladas en el punto de intersección. Las
intersecciones incluyen vértices/aristas. Se permite extrapolar hasta media
celda en el borde y se identifican esos rayos como **borde**. Al refinar mucho
la malla esa tolerancia física se reduce; un rayo que sale más allá se invalida.

Cada interfaz aplica Snell vectorial. Reflexión interna total, rayos perdidos o
direcciones no válidas producen una máscara de invalidez, no un fallo completo.
Las estadísticas usan solo rayos válidos comunes; se muestran también los
conteos excluidos y los rayos de borde. Las búsquedas están diseñadas para grafos
suaves y rayos próximos a +Z, no para objetos con pliegues o formas arbitrarias.

Las comparaciones son:

- **Multicapa vs. medido**: diferencia entre la hipótesis de capas y el experimento.
- **Multicapa vs. base**: efecto respecto al trazado homogéneo de dos interfaces.
- **Piso: base vs. medido**: error existente antes de cambiar capas/índices;
  incluye reconstrucción y discretización. No se presenta como cero.

Se muestran RMSE/máximo de posición en mm y dirección en mrad, puntos de salida,
vectores de desviación y un mapa de error etiquetado por coordenadas de entrada.
La ampliación de vectores es solo visual; no modifica puntos ni estadísticas.

La insignia verifica que un trazado con los tres índices internos iguales a n2
coincide con el trazado base a menos de `1e-8 mm`, manteniendo las máscaras de
validez. Esta prueba se sigue mostrando aunque el índice central seleccionado
sea diferente. El índice efectivo mostrado es `n_eff = Σ(n_i L_i)/Σ L_i`, usando
longitudes **trazadas**, no los anchos geométricos interpolados; describe el
camino óptico y no reproduce por sí solo la refracción multicapa completa.

Los cálculos forward se almacenan en caché por geometría, datos ópticos, fracción
e índices. Mover esos controles no vuelve a ejecutar la optimización inversa.
También se reutiliza el trazado base.

El control **Show middle-index sweep** compara el trazado multicapa con el trazado
base de dos interfaces para nueve índices del intervalo elegido; muestra RMSE de
posición/dirección y rayos válidos comunes. Con todos los índices internos iguales
al índice base, la diferencia debe aproximarse a cero. El mínimo de este barrido
entre modelos no estima por sí solo el índice real del intercalario.
Las demás propiedades se mantienen en los valores seleccionados.

## Entrada CAD opcional

Con cadquery instalado aparece **Interfaces CAD STEP** en la validación.

1. Suba un `.step` o `.stp`; en **Avanzado** elija caras o shells, área mínima
   y tolerancia de teselación. Pulse **Analizar STEP**. El archivo de carga
   temporal se elimina inmediatamente tras convertirlo en triángulos.
2. Revise la tabla de área, centro Z, caja XYZ y número de triángulos. No se
   presuponen números de shell. Se propone inicialmente el par de entidades
   más grandes, ordenadas por Z, pero debe elegir las caras ópticas pertinentes.
   Un shell cerrado puede incluir paredes laterales y no equivale a una interfaz.
3. Seleccione las entidades y asigne su orden explícito de entrada a salida.
   El orden por centro Z es una ayuda, no una prueba de orden local de intersección.
4. Revise la superposición con la reconstrucción. El registro aplica escala,
   rotación sobre X, luego Y, luego Z, alrededor del origen, y finalmente una
   traslación en mm. La matriz aplicada se muestra y no se estima automáticamente.
   OCC interpreta las unidades declaradas por STEP como mm: las opciones cm/m
   son correcciones explícitas, no una segunda conversión obligatoria.
5. Introduzca un índice por región interna y confirme orden/unidades/registro.
   Las dos caras CAD sustituyen las exteriores para ese trazado; con tres o
   más interfaces se traza la pila tal como fue asignada.

La teselación STEP es una colección de triángulos sin correspondencia estructurada
entre capas. Por eso el deslizador de anchos queda desactivado; no se generan
interfaces interiores ficticias a partir de triángulos no correspondientes. El
índice se introduce por capa, en lugar de asumir un índice central especial.

El motor CAD usa normales por faceta y un árbol de cajas envolventes (BVH) que
descarta conjuntos completos de triángulos. Incluye vértices/aristas pero no
extrapola sus bordes. Muestra métricas frente a las mediciones y frente al forward
de la reconstrucción, el piso de referencia, rayos válidos, OPL y mapas de salida.
El trazado supone transmisión por interfaces ordenadas, orientables hacia +Z;
una cara perdida, orden incorrecto o reflexión interna total invalida ese rayo.
No interpreta automáticamente materiales, interfaces ópticas o regiones cerradas
complejas del CAD. Si cadquery falta, el resto de la aplicación sigue funcionando.

## Organización del código y pruebas

| Módulo | Responsabilidad |
|---|---|
| `main.py` | Formularios, estado de sesión, caché y paneles en español |
| `io_adapters.py` | Carga, validación de referencias y llamada explícita al ajuste |
| `layers.py` | Interpolación, orden y estadísticas de anchos |
| `forward_engine.py` | Mallas preparadas, normales, búsqueda espacial, Snell y OPL |
| `validation.py` | Métricas y prueba de consistencia |
| `viz.py` | Figuras independientes de superficies verdaderas conocidas |
| `export.py` | Exportación STL temporal con las funciones existentes |
| `cad_to_mesh.py`, `triangle_engine.py` | Lectura/registro STEP y búsqueda BVH de intersecciones CAD |
| `cad_panel.py` | Inspección, asignación, registro y comparación CAD |
| `auth.py`, `launch.py` | Contraseña opcional y arranque portable para contenedores |
| `windshield_examples.py` | Geometrías de escala de parabrisas, Snell analítico y mediciones de dos pantallas |
| `curved_reconstruction.py`, `geometry.py` | Ajuste por rayos ordenados y malla cerrada con rangos Z solapados |
| `example_surfaces.py` | Superficie ondulada analítica y offset normal, sin modificar el módulo de investigación |
| `theme.py` | Presentación blanca con azul #005776 y acentos turquesa |

```powershell
.venv/Scripts/python.exe -m pytest app_tests tests -q -s
```

Las pruebas cubren Snell, índices iguales para varias fracciones, comparación
con el trazador escalar del notebook (modo de normales por faceta), orden de
interfaces, reflexión interna total, rayos fuera de apertura, exportación STL,
ejemplos planos reconstruidos, refinamiento curvo y ejecución única del ajuste
al mover controles UI. Las pruebas Streamlit no requieren abrir un navegador.

En la validación curva se limita el RMSE angular forward a cuatro veces la suma
de los diagnósticos RMS de Snell de ambas caras: permite propagación del error
y cambios de punto de intersección. Se imprime el valor observado para las
cuadrículas 11/21/41 y se exige que el piso decrezca con el refinamiento. El
benchmark incluye preparación y trazado de cuatro interfaces con 41×41 rayos;
la prueba grande usa mallas estructuradas de 200 978 triángulos por interfaz.
Las duraciones dependen del equipo y se imprimen durante las pruebas. Hay además
pruebas de STEP real (importación, exportación y recarga), registro explícito,
CAD sin cuadrícula, ausencia de cadquery, acceso/cierre de sesión y arranque HTTP
en un puerto libre. El benchmark CAD traza cuatro interfaces de 200 978 triángulos
cada una, incluidos los costes de construir sus BVH.

Las pruebas CAD que requieren cadquery se omiten si no está instalado. Instálelo
para ejecutar la validación completa. El Dockerfile tiene comprobaciones estáticas
y el comando de arranque tiene una prueba HTTP real; un build Docker requiere un
motor Docker activo y no se infiere de esas pruebas.

Las cifras corresponden a simulaciones del modelo, no especificaciones de un
instrumento ni evidencia de precisión en vidrio laminado real.

La presentación usa una base blanca y el azul digital publicado por Vitro
[#005776 / PMS 7701](https://www.vitroglass.com/media/bxadnoys/2021179_vitro_logoguide_architecturalglass_fa_web.pdf),
con acentos turquesa y sin copiar el logotipo corporativo. El tema nativo se
configura en `.streamlit/config.toml` y se incluye también en la imagen Docker.

## Contraseña y uso compartido

La variable `APP_PASSWORD` activa la pantalla de acceso antes de mostrar cargas
o resultados. En local también puede definir `APP_PASSWORD` en
`.streamlit/secrets.toml`; la variable de entorno tiene prioridad. No incluya
ese archivo en Git ni en la imagen. Una cadena vacía desactiva la contraseña.

Para probarla en PowerShell sin escribir la clave en este documento:

```powershell
$env:APP_PASSWORD = Read-Host 'Contraseña de acceso'
.venv/Scripts/python.exe -m streamlit run app/main.py
```

La clave no se guarda en el navegador ni en los datos exportados. El botón
**Cerrar sesión** elimina los datos y widgets de la sesión y vuelve al acceso.
El caché es por sesión; cambiar la contraseña invalida el acceso autenticado
anterior en la próxima ejecución. Es una contraseña compartida, no un sistema
de cuentas, SSO ni auditoría de usuarios. Para datos de empresa, use también
la visibilidad privada y los permisos del proveedor de alojamiento.

## Docker local

Desde la raíz del repositorio, con Docker Desktop/motor Docker iniciado:

```powershell
docker build -t vidrio-optico .
$env:APP_PASSWORD = Read-Host 'Contraseña de acceso'
docker run --rm -p 7860:7860 --env APP_PASSWORD vidrio-optico
```

Abra `http://localhost:7860`. La imagen incluye cadquery, usa un usuario sin
privilegios UID 1000 y copia solo código de ejecución y ejemplos sintéticos;
no incluye notebooks, salidas, entornos locales ni secretos. El puerto por
defecto es 7860 y puede cambiarse mediante `PORT` sin modificar el Dockerfile.
La comprobación de salud consulta `/_stcore/health`. No requiere volúmenes.

## Hugging Face Spaces: paso a paso

1. Cree un Space y elija **Docker SDK**. Use visibilidad **Private** para los
   datos de empresa; los miembros autorizados accederán con su cuenta de HF.
2. Suba o sincronice el código de este repositorio y el `Dockerfile` raíz al
   repositorio del Space. No suba archivos de medición reales ni secretos.
3. En el README **del Space**, conserve o añada los metadatos YAML `sdk: docker`
   y `app_port: 7860`. `app/deployment/README.md` es una plantilla lista para
   copiar a ese README. No es necesario sustituir el README local de investigación.
4. En **Settings → Variables and secrets**, cree el secreto `APP_PASSWORD`.
   No lo introduzca como variable pública ni dentro del Dockerfile.
   Para usar los cargadores dentro del iframe HTTPS de Spaces, configure también
   la variable `STREAMLIT_SERVER_XSRF_COOKIE_SAME_SITE=none`. Mantenga la protección
   XSRF activada: `none` permite la cookie entre orígenes y requiere HTTPS.
   Si el navegador bloquea cookies de terceros, abra la URL directa HTTPS
   `*.hf.space` en una pestaña propia para cargar archivos.
5. Espere el build y compruebe los logs. Abra **App**, entre con la contraseña
   y ejecute primero un ejemplo sintético pequeño.
6. Compruebe descarga STL/STEP y validación antes de usar mediciones reales.
   Comparta el acceso privado con las personas autorizadas.

La aplicación es de sesión: reinicios, suspensión o desconexión pueden perder
el estado y el caché. Descargue los resultados que necesite conservar. No se
configura almacenamiento persistente de mediciones.

Referencia oficial: [Docker Spaces](https://huggingface.co/docs/hub/spaces-sdks-docker)
y [configuración de Spaces](https://huggingface.co/docs/hub/spaces-config-reference).

## Otros proveedores: la misma imagen

- **Render**: cree un Web Service Docker desde el repositorio, con contexto raíz
  y `Dockerfile` raíz. Configure `APP_PASSWORD` como secreto y la comprobación
  de salud `/_stcore/health`. Se incluye una plantilla Blueprint en
  `app/deployment/render.yaml`; úsela como Blueprint con esa ruta o copie sus
  valores a la configuración del servicio. `PORT` se respeta automáticamente.
- **Fly.io**: cree una aplicación con nombre propio; ajuste el nombre de
  `app/deployment/fly.toml` o use `--app`. Configure `APP_PASSWORD` con el gestor
  de secretos de Fly y despliegue desde la raíz con
  `fly deploy --config app/deployment/fly.toml --app SU_NOMBRE`.
  El puerto interno configurado es 7860.
- **Cloud Run**: construya y publique la misma imagen en Artifact Registry;
  cree el servicio con puerto 7860 (o con el puerto inyectado en `PORT`).
  Guarde `APP_PASSWORD` en Secret Manager y asígnelo como variable secreta.
  Use autenticación IAM para el servicio de empresa; no habilite acceso anónimo
  salvo decisión explícita de su organización. Active afinidad de sesión si
  usa más de una instancia: el estado Streamlit vive en la memoria de cada una.
  La afinidad es de mejor esfuerzo; una reconexión puede perder el estado.

Referencias: [Blueprints de Render](https://render.com/docs/infrastructure-as-code),
[configuración de Fly](https://fly.io/docs/reference/configuration/) y
[WebSockets en Cloud Run](https://docs.cloud.google.com/run/docs/triggering/websockets).

Streamlit usa WebSockets; el balanceador/proveedor debe permitirlos y mantener
la afinidad de conexión. Para cargas en un iframe de otro origen, revise la
configuración XSRF/cookies del proveedor en lugar de desactivar la protección.
Véase la [configuración oficial de Streamlit](https://docs.streamlit.io/develop/api-reference/configuration/config.toml).
