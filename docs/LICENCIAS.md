# Software y licencias

## Código del proyecto

Al preparar esta entrega no existe una licencia explícita del proyecto en un
archivo `LICENSE`. Esta organización no asigna una licencia en nombre de sus
autores o de Vitro. Antes de redistribuir o autorizar usos externos, los titulares
deben definir las condiciones que correspondan. La disponibilidad del repositorio
no se presenta aquí como una concesión de licencia de uso del código o de los datos.

## Dependencias principales

La tabla resume los metadatos de las distribuciones Python usadas en el entorno
verificado. Las licencias completas incluidas en cada distribución son la referencia;
las dependencias transitivas y bibliotecas binarias pueden tener avisos adicionales.

| Software | Versión declarada por la app | Licencia principal |
|---|---|---|
| Python | 3.13 en Docker y entorno recomendado | Python Software Foundation |
| NumPy | 2.5.4 | BSD de tres cláusulas; incluye avisos de componentes adicionales |
| SciPy | 1.18.1 | BSD de tres cláusulas; incluye avisos de componentes adicionales |
| Plotly | 7.1.0 | MIT |
| Streamlit | 1.68.0 | Apache 2.0 |
| Numba | 0.68.1 | BSD |
| CadQuery | 2.8.0 | Apache 2.0; su motor CAD y dependencias tienen sus propios avisos |
| pytest | 9.2.0 | MIT |

Los cuadernos añaden herramientas de Jupyter, Matplotlib, tqdm y Kaleido. Estas
dependencias se instalan por separado con `notebooks/requirements.txt` y conservan
sus propias licencias. Chrome/Chromium solo es necesario para ciertas exportaciones
PNG de investigación; no es requisito del cálculo ni del STL de la app.

El método de reconstrucción se basa en Rubinstein y Wolansky, *Reconstruction of
Optical Surfaces from Ray Data*, Optical Review 8, 281–283 (2001),
DOI: 10.1007/s10043-001-0281-4. La cita identifica el origen del método; no implica
que el código sea software distribuido por los autores del artículo.
