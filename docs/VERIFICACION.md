# Verificación de la organización

Comprobaciones realizadas el 6 de diciembre de 2026 con el entorno local Python
del proyecto y las versiones declaradas en `app/requirements.txt`.

## Integridad y dependencias

- Los 41 archivos Python retenidos mantienen sus hashes SHA-256 respecto a la
  copia previa a esta organización. No se editó el código de la aplicación,
  los módulos reutilizados, las pruebas ni los generadores.
- Los dos cuadernos movidos a `notebooks/` mantienen sus bytes originales.
- `app/main.py`, `app/requirements.txt` y Dockerfile conservan su contenido y rutas.
- La nueva raíz `requirements.txt` delega en la lista de la app. Se verificó con
  `python -m pip install --dry-run --no-index -r requirements.txt` en el entorno
  existente. Esto no equivale a instalar desde cero en todos los sistemas.
- Se comprobaron las rutas de los enlaces locales de la guía y documentación.

## Pruebas antes y después

Comando:

```powershell
.venv/Scripts/python.exe -m pytest app_tests tests -q
```

Ambas ejecuciones dieron **98 pruebas y 15 subpruebas aprobadas, y una prueba
fallida**. La prueba que falla es
`app_tests/test_cad.py::test_cad_tree_200k_triangle_runtime`: todos los rayos del
caso son válidos, pero el tiempo supera su umbral estricto de 10 segundos.
El tiempo fue 11.81 s en la ejecución inicial y 14.64 s en la posterior. No se
alteró el código ni se relajó la aserción. La suite, por tanto, no se declara
completamente aprobada; ese límite de rendimiento sigue pendiente de evaluación.

Las pruebas aprobadas incluyen ejecución de la UI, CAD, conversión, reconstrucción,
exportaciones y un arranque HTTP real del servidor con puerto asignado. No se
realizó un build de la imagen Docker ni un despliegue remoto en esta revisión.

## Ejemplo de entrega

Se ejecutaron las funciones de carga, reconstrucción, exportación STL y trazado
homogéneo/multicapa con la pareja de `examples/curved_noisy/`. Se verificó también
la reconstrucción y preparación de descargas desde Streamlit AppTest, reutilizando
el adaptador de CSV y sus referencias. Se comprobó la ausencia de errores UI y la
consistencia de índices iguales. Esta ejecución de AppTest carga datos convertidos
en el estado de sesión; no automatiza el selector de archivos del navegador.

El CSV se regeneró byte a byte con semilla 42 y sigma 0.001 mm. El STL es cerrado,
con orientación consistente, volumen positivo y 1760 triángulos. La comparación
forward conserva 441 rayos válidos. Los valores esperados figuran en el
[README del ejemplo](../examples/curved_noisy/README.md).

La exportación STEP de esta realización se intentó y fue rechazada por diferencia
de volumen 0.679373 %, superior a la tolerancia existente de 0.5 %. Es una
limitación observable de esa aproximación, documentada sin cambiar el código.

Los artefactos de verificación locales se generaron bajo
`output/reproducible_example/`, excluido de Git. La reproducibilidad de los datos
y el éxito del flujo de software no certifican la precisión geométrica experimental.
