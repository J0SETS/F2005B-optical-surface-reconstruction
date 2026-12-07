# Cuadernos de investigación

Estos cuadernos documentan la investigación que dio origen a la aplicación. Su
ejecución es opcional para usar Streamlit y no forma parte del ejemplo de entrega.
Los archivos se conservaron sin editar su código ni sus resultados guardados.

- `geometria_optica.ipynb`: reconstrucción de dos interfaces, ecuaciones y demos.
- `forward_multicapa_vidrio_laminado.ipynb`: investigación de trazado multicapa.

Instale las dependencias adicionales desde la raíz del repositorio:

```powershell
.venv/Scripts/python.exe -m pip install -r notebooks/requirements.txt
```

Los cuadernos originales usan importaciones y salidas relativas a la raíz. Para
ejecutar el primero con el directorio de trabajo correcto use el ejecutor existente:

```powershell
.venv/Scripts/python.exe tools/execute_notebook.py --notebook notebooks/geometria_optica.ipynb
```

Este comando ejecuta todas las celdas, genera resultados en `output/` y actualiza
el cuaderno. Puede ser lento y la exportación PNG requiere Chrome/Chromium además
de Kaleido. Para ejecución interactiva configure el directorio de trabajo del
kernel en la raíz; no suponga que coincide con la carpeta del cuaderno.

Los generadores de `tools/build_notebook.py` y `tools/build_laminated_notebook.py`
conservan sus rutas históricas: generan cuadernos en la **raíz** y el primero
sobrescribe ese archivo si existe. No son pasos de instalación de la aplicación.
Si usa un generador, revise el resultado antes de incorporarlo a `notebooks/`.
