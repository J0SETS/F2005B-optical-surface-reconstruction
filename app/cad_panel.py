"""Spanish optional CAD controls; computation remains in pure helper modules."""
import numpy as np
import streamlit as st

from app.cad_to_mesh import cad_available, read_step_bytes, register_records, select_interfaces
from app.forward_engine import incident_origins, mesh_hash, trace_stack
from app.validation import compare_exits, scalar_metrics
from app.viz import PLOT_CONFIG, error_heatmap, exit_figure, geometry_figure, reconstruction_paths


@st.cache_data(scope='session', max_entries=4, show_spinner=False)
def cad_trace(interfaces, indices, data, content_hash):
    """Cache a CAD trace by selected surfaces, explicit registration and optics."""
    return trace_stack(interfaces, indices, incident_origins(data), data['w_in'], data['h2'])


def cad_validation_panel(solved, baseline):
    """Inspect, assign, register and trace STEP boundaries without an inverse refit."""
    if not cad_available():
        st.info('CAD opcional no disponible. Instale app/requirements-cad.txt; la reconstrucción y STL siguen funcionando.')
        return
    st.write('Importe caras o shells, asigne su orden de entrada a salida y confirme su registro en el sistema de medición.')
    uploaded = st.file_uploader('Archivo STEP de referencia', type=['step', 'stp'])
    with st.expander('Avanzado: importación CAD'):
        group = st.selectbox('Entidades a inspeccionar', ['Caras', 'Shells'])
        area_min = st.number_input('Área mínima CAD (mm²)', min_value=0., value=1.)
        tolerance = st.number_input('Tolerancia de teselación CAD (mm)', min_value=.0001, value=.05, format='%.4f')
    if st.button('Analizar STEP', disabled=uploaded is None):
        try:
            with st.spinner('Importando y teselando STEP…'):
                st.session_state['cad_records'] = read_step_bytes(uploaded.getvalue(), area_min, tolerance,
                                                                 'face' if group == 'Caras' else 'shell')
            st.session_state['cad_version'] = st.session_state.get('cad_version', 0)+1
        except (ValueError, RuntimeError, ImportError, OSError) as error:
            st.error(f'No se pudo importar STEP. Detalle técnico: {error}')
    if 'cad_records' not in st.session_state:
        return
    records = st.session_state['cad_records']
    version = st.session_state['cad_version']
    st.dataframe([{'ID': r['id'], 'Tipo': r['kind'], 'Área (mm²)': r['area_mm2'],
                   'Centro Z (mm)': r['centroid_mm'][2], 'Caja XYZ (mm)': str(r['bbox_mm']),
                   'Triángulos': r['triangle_count']} for r in records], hide_index=True)
    st.caption('Las entidades están ordenadas automáticamente por centro Z. Los shells pueden incluir paredes laterales; seleccione solo límites ópticos válidos.')
    defaults = sorted(sorted(records, key=lambda record: record['area_mm2'], reverse=True)[:2],
                      key=lambda record: record['centroid_mm'][2])
    chosen = st.multiselect('Entidades que serán interfaces', [r['id'] for r in records],
                           default=[r['id'] for r in defaults], key=f'cad_chosen_{version}')
    if len(chosen) < 2:
        st.info('Seleccione por lo menos dos interfaces distintas.')
        return
    ordered = []
    st.write('Orden de propagación (+Z):')
    for index in range(len(chosen)):
        ordered.append(st.selectbox(f'Interfaz CAD {index+1}', chosen, index=index,
                                    key=f'cad_order_{version}_{index}_{len(chosen)}'))
    try:
        selected = select_interfaces(records, ordered)
    except ValueError as error:
        st.warning(f'Asignación no válida: {error}')
        return
    st.write('Registro explícito: escala → rotación X/Y/Z sobre el origen → traslación en mm.')
    st.caption('STEP normalmente declara sus unidades y OCC las convierte a mm. Use cm/m solo como corrección conocida; no se aplica alineación automática.')
    unit = st.selectbox('Corrección de unidad CAD', ['mm', 'cm', 'm'])
    columns = st.columns(3)
    translation = [columns[i].number_input(f'Traslación {axis} (mm)', value=0.) for i, axis in enumerate('XYZ')]
    columns = st.columns(3)
    rotation = [columns[i].number_input(f'Rotación {axis} (grados)', value=0.) for i, axis in enumerate('XYZ')]
    registered, matrix = register_records(selected, unit, translation, rotation)
    st.caption('Transformación aplicada a la vista previa (no a la reconstrucción):')
    st.dataframe(matrix)
    st.plotly_chart(geometry_figure([solved['p1'], solved['p2']]+registered,
                                    reconstruction_paths(solved['data'], solved), ray_count=15,
                                    title='Registro CAD frente a la reconstrucción'), config=PLOT_CONFIG, width='stretch')
    st.slider('Fracción central CAD (sin correspondencia estructurada)', .02, .98, 1/3, disabled=True)
    st.caption('La teselación STEP no conserva una cuadrícula estructurada con correspondencia de rayos. El deslizador de ancho está desactivado; se trazan las interfaces CAD seleccionadas, con normales por faceta.')
    data = solved['data']
    indices = [data['n1']]
    for layer in range(len(registered)-1):
        indices.append(st.number_input(f'Índice CAD de la capa {layer+1}', min_value=1.0001,
                                       max_value=2.9999, value=float(np.clip(data['n2'], 1.0001, 2.9999)),
                                       format='%.5f', key=f'cad_n_{version}_{layer}'))
    indices.append(data['n3'])
    if not st.checkbox('Confirmo el orden, las unidades y el registro CAD', key=f'cad_confirm_{version}'):
        st.info('Revise la superposición y confirme el registro antes de calcular métricas.')
        return
    try:
        key = mesh_hash([r['triangles'] for r in registered])
        with st.spinner('Trazando las interfaces CAD…'):
            traced = cad_trace(registered, indices, data, key)
        measurements = compare_exits(traced, data)
        comparison = compare_exits(traced, baseline)
        floor = compare_exits(baseline, data)
        labels = {'valid_count': 'Rayos comparables', 'total_count': 'Rayos totales',
                  'position_rmse_mm': 'RMSE posición (mm)', 'position_max_mm': 'Máximo posición (mm)',
                  'direction_rmse_mrad': 'RMSE dirección (mrad)', 'direction_max_mrad': 'Máximo dirección (mrad)'}
        st.dataframe([{'Comparación': label, **{labels[k]: v for k, v in scalar_metrics(metrics).items()}}
                      for label, metrics in [('CAD vs. medido', measurements), ('CAD vs. reconstrucción forward', comparison),
                                             ('Piso: reconstrucción vs. medido', floor)]], hide_index=True)
        invalid = int(traced['valid'].size-traced['valid'].sum())
        st.info(f"Rayos CAD válidos: {int(traced['valid'].sum())}/{traced['valid'].size}; inválidos: {invalid}.")
        if invalid:
            st.warning('Se excluyen rayos fuera de las caras, con reflexión interna total o con orden/proyección incompatibles. No hay extrapolación de bordes en CAD.')
        effective = traced['n_eff_opl'][traced['valid']]
        if effective.size:
            st.metric('Índice efectivo OPL del CAD (media)', f'{effective.mean():.8f}',
                      delta=f"{effective.mean()-data['n2']:+.8f} frente a n2")
        st.plotly_chart(geometry_figure(registered, traced['paths'], 35, title='Interfaces CAD y rayos trazados'),
                        config=PLOT_CONFIG, width='stretch')
        st.plotly_chart(exit_figure(traced, baseline, data), config=PLOT_CONFIG, width='stretch')
        st.plotly_chart(error_heatmap(measurements['position_errors_mm'], data['x'], data['y']), config=PLOT_CONFIG, width='stretch')
    except (ValueError, RuntimeError) as error:
        st.error(f'No se pudo trazar el CAD. Detalle técnico: {error}')
