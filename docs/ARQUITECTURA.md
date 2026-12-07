# Arquitectura y criterio de organización

## Carpetas

| Ruta | Responsabilidad |
|---|---|
| `app/` | Interfaz, trazado forward, CAD, exportación y ejemplos integrados. |
| Módulos Python de la raíz | Núcleo inverso y conversores reutilizados por la app. |
| `examples/curved_noisy/` | Pareja CSV/JSON y procedimiento reproducible de entrega. |
| `examples/displacements/` | Ejemplo pequeño usado por pruebas de integración y scripts. |
| `docs/` | Documentación técnica y de operación. |
| `notebooks/` | Cuadernos históricos de investigación, independientes de la app. |
| `tools/` | Generadores y ejecutor de cuadernos originales. |
| `app_tests/`, `tests/` | Pruebas de aplicación y del núcleo, respectivamente. |
| `app/deployment/` | Plantillas de despliegue existentes. |
| `output/` | Resultados locales regenerables; excluidos de Git. |

## Decisiones

La organización conserva sin editar los módulos Python, sus importaciones y las
rutas de arranque. `app/main.py` sigue siendo el punto de entrada de Streamlit y
el Dockerfile mantiene su contexto raíz. Los módulos `reconstruction.py`,
`measurements_to_rays.py`, `reconstruction_to_stl.py`, `demo.py` y `plots.py`
permanecen en la raíz porque forman el contrato de importación del código actual.
Moverlos a un paquete `src/` exigiría modificar código y despliegue.

Se conserva `app/examples/` porque los generadores y las pruebas esperan esa
ubicación. Las pruebas mantienen su estructura para conservar referencias y
fixtures. La raíz `requirements.txt` delega en `app/requirements.txt`, que es la
lista usada junto a `app/main.py` por Community Cloud. CadQuery está incluido en
esa lista para ofrecer STEP también en el servidor.

Los cuadernos se agrupan por separado conservando sus bytes. Su ejecución debe
usar la raíz como directorio de trabajo, como se explica en su README. Los
generadores históricos conservan sus rutas de salida originales.

Se retiran las salidas generadas de HTML, PNG, ZIP, NPZ y STL antes guardadas en
`output/`, dos capturas de ejemplo sin referencias de código y el experimento CAD
independiente de `Convertir .stp a matriz en python/`.
El importador CAD usado por la aplicación es `app/cad_to_mesh.py`; no depende de
ese experimento ni del STEP particular que contenía. Los archivos retirados que
ya estaban versionados permanecen recuperables en el historial de Git.

## Flujo de datos

`CSV + JSON → read_csv_upload → RayData + referencias → run_reconstruction`
produce `f,g,p1,p2` y diagnósticos. Desde esos resultados, la UI llama a las
exportaciones STL/STEP y al trazado homogéneo o multicapa. Las interfaces internas
interpoladas son hipótesis geométricas. El trazado CAD usa interfaces seleccionadas
en un modelo proporcionado por el usuario. Ninguno de estos pasos vuelve a ajustar
automáticamente la geometría exterior al mover controles de validación.
