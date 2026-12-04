"""Spanish Streamlit UI. Launch: python -m streamlit run app/main.py."""
from pathlib import Path
import sys

# Streamlit executes this file by path; imports still resolve from the repo root.
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import numpy as np
import streamlit as st

from app.auth import require_access
from app.cad_to_mesh import cad_available
from app.export import step_downloads, stl_downloads
from app.forward_engine import incident_origins, mesh_hash, trace_stack
from app.io_adapters import (ray_data_bytes, read_csv_upload, read_npz_upload,
                             run_reconstruction, synthetic_example, validate_reference)
from app.layers import build_layers
from app.validation import compare_exits, consistency_check, scalar_metrics
from app.viz import (PLOT_CONFIG, error_heatmap, exit_figure, geometry_figure,
                     height_difference_heatmap, individual_surface_figure, reconstruction_paths)
from app.theme import apply_theme
from reconstruction import make_anchors, make_ray_data


# %% Block 1 - Cache only forward calculations and export, never the inverse fit
@st.cache_data(scope='session', max_entries=8, show_spinner=False)
def baseline_trace(p1, p2, data):
    """Two-interface baseline, including the same physical interpolation floor."""
    return trace_stack([p1, p2], [data['n1'], data['n2'], data['n3']],
                       incident_origins(data), data['w_in'], data['h2'], x=data['x'], y=data['y'])


@st.cache_data(scope='session', max_entries=12, show_spinner=False)
def multilayer_trace(p1, p2, data, m, n_mid, n_outer, content_hash):
    """Cache keyed by all optical inputs, the width fraction and mesh content."""
    layers = build_layers(p1, p2, m)
    trace = trace_stack(layers['interfaces'], [data['n1'], n_outer, n_mid, n_outer, data['n3']],
                        incident_origins(data), data['w_in'], data['h2'], x=data['x'], y=data['y'])
    return layers, trace


@st.cache_data(scope='session', max_entries=3, show_spinner=False)
def cached_stl(p1, p2):
    """Keep download bytes in memory, never uploaded files on disk."""
    return stl_downloads(p1, p2)


@st.cache_data(scope='session', max_entries=2, show_spinner=False)
def cached_step(p1, p2):
    """Best-effort export; only accepted valid solids become download buttons."""
    return step_downloads(p1, p2)


def install_input(data, settings, label):
    """Install new measurements and invalidate the previous reconstruction display."""
    st.session_state['input_data'] = data
    st.session_state['input_settings'] = settings
    st.session_state['input_label'] = label
    st.session_state['input_version'] = st.session_state.get('input_version', 0)+1
    st.session_state.pop('solved', None)


def show_error(context, error):
    """Keep the original useful exception inside an explicit Spanish frame."""
    st.error(f'{context}. Detalle técnico: {error}')


def optional_float(value):
    """Keep missing metrology empty instead of suggesting fictitious calibration."""
    return None if value is None else float(value)


# %% Block 2 - Acquisition: known examples, displacement CSV or RayData NPZ
def input_panel():
    st.subheader('1. Reconstrucción')
    source = st.radio('Origen de las mediciones', ['Ejemplo sintético', 'CSV de desplazamientos', 'RayData NPZ'], horizontal=True)
    if source == 'Ejemplo sintético':
        st.caption('Apertura 1.50 × 1.00 m · Espesor normal 6.38 mm · n₂ = 1.52. El primer ejemplo conserva su forma suave; los demás exploran inclinaciones, cúpulas, silla de montar y ondas más pronunciadas.')
        cases = {'Curvatura suave': 'curved', 'Dos planos': 'planes', 'Lámina inclinada': 'tilted_slab',
                 'Curvatura cilíndrica': 'parallel', 'Esferas': 'spheres', 'Paraboloides': 'paraboloids',
                 'Curvatura excéntrica': 'eccentric', 'Forma libre': 'freeform'}
        case = st.selectbox('Geometría del ejemplo', list(cases))
        grid = st.slider('Puntos por eje (impar)', 5, 81, 21, step=2)
        if st.button('Cargar ejemplo sintético', type='primary', width='stretch'):
            try:
                data, settings = synthetic_example(cases[case], grid)
                install_input(data, settings, case+' (sintético)')
            except (ValueError, RuntimeError) as error:
                show_error('No se pudo generar el ejemplo', error)
    elif source == 'CSV de desplazamientos':
        st.caption('Dos pantallas calibradas; posiciones y desplazamientos en mm. Los rayos deben estar identificados y formar una cuadrícula completa.')
        csv_file = st.file_uploader('Mediciones CSV', type=['csv'])
        calibration = st.file_uploader('Calibración JSON', type=['json'])
        if st.button('Preparar CSV', disabled=csv_file is None or calibration is None):
            try:
                data, settings = read_csv_upload(csv_file.getvalue(), calibration.getvalue())
                install_input(data, settings, csv_file.name)
                if not all(key in settings for key in ('anchors', 'f_bounds_mm', 'g_bounds_mm')):
                    st.info('Complete las referencias geométricas y cotas en el formulario siguiente.')
            except (ValueError, KeyError, TypeError, OSError) as error:
                show_error('No se pudieron leer las mediciones y su calibración', error)
    else:
        uploaded = st.file_uploader('Mediciones RayData NPZ', type=['npz'])
        if st.button('Preparar NPZ', disabled=uploaded is None):
            try:
                data, settings = read_npz_upload(uploaded.getvalue())
                install_input(data, settings, uploaded.name)
            except (ValueError, KeyError, TypeError, OSError) as error:
                show_error('No se pudo leer el archivo NPZ', error)


# %% Block 3 - The inverse solver is reachable ONLY through this submit action
def reconstruction_form():
    if 'input_data' not in st.session_state:
        st.info('Cargue un ejemplo o sus mediciones para comenzar.')
        return
    data, settings = st.session_state['input_data'], st.session_state['input_settings']
    ny, nx = len(data['y']), len(data['x'])
    st.caption(f"Datos: {st.session_state['input_label']} · {ny} × {nx} rayos · unidades: mm")
    st.caption(f"Apertura de entrada: {np.ptp(data['x'])/1000:.3f} m × {np.ptp(data['y'])/1000:.3f} m. La vista inicial coloca +Z de izquierda a derecha.")
    if settings.get('profile') == 'windshield':
        from app.windshield_examples import example_downloads
        files = example_downloads(data, settings)
        with st.expander('Descargar datos simulados de este ejemplo'):
            st.caption('Mediciones ideales sintéticas, sin ruido. CSV y RayData representan exactamente el mismo experimento; el JSON proporciona las referencias conocidas de la simulación.')
            st.download_button('CSV desplazamientos simulado', files['csv'], 'desplazamientos.csv', 'text/csv')
            st.download_button('Calibración del CSV simulado', files['calibration'], 'calibracion.json', 'application/json')
            st.download_button('RayData simulado', ray_data_bytes(data), 'ray_data.npz', 'application/octet-stream')
            st.download_button('Referencias para RayData', files['references'], 'referencias_npz.json', 'application/json')
    if ny*nx > 6400:
        st.warning('Cuadrícula mayor que aproximadamente 80 × 80. La reconstrucción puede tardar considerablemente.')
    anchors = settings.get('anchors', dict(row=ny//2, col=nx//2, f=None, g=None))
    fb, gb = settings.get('f_bounds_mm', [None, None]), settings.get('g_bounds_mm', [None, None])
    if any(value is None for value in [anchors['f'], anchors['g'], *fb, *gb]):
        st.info('Faltan referencias independientes: introduzca las alturas medidas y las cotas antes de reconstruir.')
    with st.form(f"references_{st.session_state['input_version']}"):
        st.write('Referencias medidas sobre un mismo rayo; no son espesor a XY común.')
        a, b, c, d = st.columns(4)
        row = a.number_input('Fila del rayo (desde 0)', min_value=0, max_value=ny-1, value=int(anchors['row']), step=1)
        col = b.number_input('Columna del rayo (desde 0)', min_value=0, max_value=nx-1, value=int(anchors['col']), step=1)
        f = c.number_input('Altura frontal conocida f (mm)', value=optional_float(anchors['f']), format='%.8f')
        g = d.number_input('Altura posterior conocida g (mm)', value=optional_float(anchors['g']), format='%.8f')
        a, b, c, d = st.columns(4)
        fl = a.number_input('Cota inferior f (mm)', value=optional_float(fb[0]))
        fh = b.number_input('Cota superior f (mm)', value=optional_float(fb[1]))
        gl = c.number_input('Cota inferior g (mm)', value=optional_float(gb[0]))
        gh = d.number_input('Cota superior g (mm)', value=optional_float(gb[1]))
        with st.expander('Avanzado: planos, índices y optimización'):
            a, b, c = st.columns(3)
            n1 = a.number_input('Índice de entrada n1', min_value=.01, value=float(data['n1']))
            n2 = b.number_input('Índice representativo n2', min_value=.01, value=float(data['n2']))
            n3 = c.number_input('Índice de salida n3', min_value=.01, value=float(data['n3']))
            a, b, c = st.columns(3)
            h1 = a.number_input('Plano de entrada h1 (mm)', value=float(data['h1']))
            h2 = b.number_input('Plano de observación h2 (mm)', value=float(data['h2']))
            max_nfev = c.number_input('Máximo de evaluaciones (max_nfev)', min_value=1, max_value=10000, value=400, step=50)
            st.caption('Cambiar h1/h2 implica corregir una calibración conocida, no trasladar automáticamente los puntos medidos.')
        st.caption('Cada referencia debe quedar dentro de sus cotas. Se permite que los rangos Z de las caras se solapen; el ajuste mantiene g > f sobre cada rayo.')
        submitted = st.form_submit_button('Reconstruir', type='primary', width='stretch')
    if submitted:
        try:
            calibrated = make_ray_data(**{**data, 'n1': n1, 'n2': n2, 'n3': n3, 'h1': h1, 'h2': h2})
            reference = make_anchors(int(row), int(col), f, g)
            validate_reference(calibrated, reference, (fl, fh), (gl, gh))
            with st.spinner('Reconstruyendo las dos interfaces…'):
                result = run_reconstruction(calibrated, reference, (fl, fh), (gl, gh), int(max_nfev))
            st.session_state['solved'] = dict(data=calibrated, anchors=reference, **result)
        except (ValueError, RuntimeError) as error:
            show_error('No se pudo reconstruir la geometría; revise las referencias y cotas', error)


def reconstruction_output(solved):
    data = solved['data']
    st.success('Reconstrucción guardada en esta sesión. Los controles de visualización y validación no repiten el ajuste.')
    if solved['diagnostics']['active_bounds'] > 0:
        st.warning('Hay alturas en las cotas del optimizador. Revise los límites y la calidad de las mediciones.')
    summary = st.columns(4)
    summary[0].metric('Apertura X', f"{np.ptp(data['x'])/1000:.2f} m")
    summary[1].metric('Apertura Y', f"{np.ptp(data['y'])/1000:.2f} m")
    summary[2].metric('Separación media en Z', f"{np.mean(solved['g']-solved['f']):.3f} mm")
    summary[3].metric('Rayos de medición', f"{solved['f'].size:,}")
    with st.expander('Diagnóstico de reconstrucción'):
        st.json(solved['diagnostics'])
    a, b, c, d = st.columns(4)
    count = a.slider('Número de rayos reconstruidos', 0, min(200, data['w_in'].shape[0]*data['w_in'].shape[1]), min(35, data['w_in'].shape[0]*data['w_in'].shape[1]))
    exaggeration = b.slider('Exageración Z', 1., 10., 1., .5)
    surfaces = c.checkbox('Mostrar superficies', True)
    rays = d.checkbox('Mostrar rayos', True)
    figure = geometry_figure([solved['p1'], solved['p2']], reconstruction_paths(data, solved),
                             count, exaggeration, surfaces, rays,
                             segment_names=['Incidente', 'Interior', 'Salida medida'])
    st.plotly_chart(figure, config=PLOT_CONFIG, width='stretch')
    st.caption('Vista inicial: entrada a la izquierda y salida a la derecha (+Z). Escala física real a 1×; longitudes en mm. Puede girar la cámara libremente.')
    st.plotly_chart(height_difference_heatmap(data, solved), config=PLOT_CONFIG, width='stretch')
    st.caption('g − f es la separación en Z entre las intersecciones del mismo rayo, en mm. Los ejes identifican el punto de entrada del rayo; no representa necesariamente el espesor normal ni la separación a XY físico común.')
    st.subheader('Cada interfaz, por separado')
    mode = st.radio('Vista de cada interfaz', ['Superficies 3D', 'Mapas 2D'], horizontal=True)
    front_column, back_column = st.columns(2, gap='medium')
    for column, points, label in [(front_column, solved['p1'], 'Frontal · f'), (back_column, solved['p2'], 'Posterior · g')]:
        with column:
            st.plotly_chart(individual_surface_figure(points, label, view='2D' if mode == 'Mapas 2D' else '3D',
                                                      x=data['x'], y=data['y'], exaggeration=exaggeration),
                            config=PLOT_CONFIG, width='stretch')
    st.caption('Cada cara se muestra sobre su propio plano de referencia central z₀. ΔZ = Z − z₀ permite apreciar la forma; las coordenadas del ajuste y del CAD permanecen en el marco original.')
    st.subheader('Exportar a CAD')
    st.caption('STL: malla facetada en mm. La pared lateral es un cierre inferido de la apertura medida, no un borde medido de la pieza.')
    if st.button('Preparar STL y reporte'):
        try:
            st.session_state['stl_downloads'] = cached_stl(solved['p1'], solved['p2'])
            st.session_state['stl_hash'] = mesh_hash([solved['p1'], solved['p2']])
        except (ValueError, RuntimeError, OSError) as error:
            show_error('No se pudo generar una malla STL válida', error)
    if st.session_state.get('stl_hash') == mesh_hash([solved['p1'], solved['p2']]):
        binary, report = st.session_state['stl_downloads']
        st.download_button('Descargar STL', binary, 'vidrio.stl', 'model/stl')
        st.download_button('Descargar reporte de calidad', report, 'vidrio.stl.json', 'application/json')
    st.download_button('Descargar mediciones RayData', ray_data_bytes(data), 'mediciones.npz', 'application/octet-stream')
    if cad_available():
        st.caption('STEP opcional: aproximación spline con cierre inferido; se ofrece solo si el sólido es válido y su volumen difiere del STL menos de 0.5 %. Esta comprobación no certifica la distancia entre superficies.')
        if st.button('Preparar STEP aproximado'):
            try:
                with st.spinner('Aproximando y verificando el sólido STEP…'):
                    st.session_state['step_downloads'] = cached_step(solved['p1'], solved['p2'])
                st.session_state['step_hash'] = mesh_hash([solved['p1'], solved['p2']])
            except Exception as error:
                # CAD kernel errors are optional-export failures, never inverse failures.
                st.session_state.pop('step_downloads', None)
                st.session_state.pop('step_hash', None)
                show_error('No se ofrece STEP: el ajuste o la validación del sólido no fue satisfactorio; puede seguir usando STL', error)
        if st.session_state.get('step_hash') == mesh_hash([solved['p1'], solved['p2']]):
            binary, report = st.session_state['step_downloads']
            st.download_button('Descargar STEP aproximado', binary, 'vidrio.step', 'application/step')
            st.download_button('Descargar validación STEP', report, 'vidrio.step.json', 'application/json')
    else:
        st.caption('Importación/exportación STEP opcional no disponible: instale app/requirements-cad.txt. STL no necesita cadquery.')


# %% Block 4 - Forward validation depends on the stored solve, never on form drafts
def validation_panel(solved):
    st.subheader('2. Validación forward')
    data, p1, p2 = solved['data'], solved['p1'], solved['p2']
    if cad_available():
        model = st.radio('Geometría para la validación', ['Capas interpoladas', 'Interfaces CAD STEP'], horizontal=True)
        if model == 'Interfaces CAD STEP':
            from app.cad_panel import cad_validation_panel
            cad_validation_panel(solved, baseline_trace(p1, p2, data))
            return
    st.write('Las interfaces interiores interpolan las caras reconstruidas sobre la cuadrícula de rayos; no se han medido ni reconstruido por separado.')
    st.caption('S(λ) = p1 + λ(p2 − p1), con λ = 0, (1−m)/2, (1+m)/2, 1. El espesor mostrado sigue el conector entre puntos correspondientes; no es necesariamente el espesor normal.')
    m = st.slider('Fracción de la capa central', .02, .98, 1/3, .01)
    version = st.session_state['input_version']
    n_mid = st.number_input('Índice de la capa central', min_value=1.0001, max_value=2.9999, value=float(np.clip(data['n2'], 1.0001, 2.9999)), format='%.5f', key=f'n_mid_{version}')
    with st.expander('Avanzado: índice exterior y comparación'):
        n_outer = st.number_input('Índice de las dos capas exteriores', min_value=1.0001, max_value=2.9999, value=float(np.clip(data['n2'], 1.0001, 2.9999)), format='%.5f', key=f'n_outer_{version}')
        vector_scale = st.number_input('Ampliación de vectores de desviación', min_value=1., max_value=1000., value=1.)
    try:
        with st.spinner('Trazando rayos y comparando salidas…'):
            baseline = baseline_trace(p1, p2, data)
            key = mesh_hash([p1, p2])
            layers, stack = multilayer_trace(p1, p2, data, m, n_mid, n_outer, key)
            _, transparent = multilayer_trace(p1, p2, data, m, data['n2'], data['n2'], key)
        st.dataframe([{'Capa': s['layer'], 'Porcentaje (%)': s['percent'], 'Ancho medio (mm)': s['mean_mm'],
                       'Ancho mínimo (mm)': s['min_mm'], 'Ancho máximo (mm)': s['max_mm']} for s in layers['statistics']], hide_index=True)
        measured_comparison = compare_exits(stack, data)
        floor = compare_exits(baseline, data)
        model_comparison = compare_exits(stack, baseline)
        labels = {'valid_count': 'Rayos comparables', 'total_count': 'Rayos totales',
                  'position_rmse_mm': 'RMSE posición (mm)', 'position_max_mm': 'Máximo posición (mm)',
                  'direction_rmse_mrad': 'RMSE dirección (mrad)', 'direction_max_mrad': 'Máximo dirección (mrad)'}
        rows = []
        for label, values in [('Multicapa vs. medido', measured_comparison), ('Multicapa vs. base', model_comparison),
                               ('Piso: base vs. medido', floor)]:
            rows.append({'Comparación': label, **{labels[k]: v for k, v in scalar_metrics(values).items()}})
        st.dataframe(rows, hide_index=True)
        invalid = int(stack['valid'].size-stack['valid'].sum())
        edge = int(np.count_nonzero(stack['boundary'] & stack['valid']))
        st.info(f"Rayos válidos: {int(stack['valid'].sum())}/{stack['valid'].size}. Inválidos: {invalid}. Válidos marcados «borde»: {edge}.")
        if invalid:
            st.warning('Rayos inválidos por reflexión interna total, salida de la apertura o propagación no válida; se excluyen de las métricas. Las comparaciones usan su máscara común.')
        st.caption('El piso incluye error de reconstrucción y discretización de mallas y normales. No se supone cero. «Borde» usa extrapolación de la celda exterior hasta media celda.')
        badge = consistency_check(baseline, transparent)
        message = f"Consistencia con índices iguales: máximo {badge['max_error_mm']} mm; tolerancia < 1e-8 mm."
        (st.success if badge['passed'] else st.error)(message)
        effective = stack['n_eff_opl'][stack['valid']]
        if effective.size:
            st.metric('Índice efectivo ponderado por camino óptico (media)', f'{effective.mean():.8f}', delta=f"{effective.mean()-data['n2']:+.8f} frente a n2")
            st.caption(f"Intervalo n_eff: {effective.min():.8f}–{effective.max():.8f}. OPL interno = Σ nᵢ Lᵢ; n_eff = OPL / Σ Lᵢ. Es un descriptor del camino, no un índice que reproduzca toda refracción.")
        count = st.slider('Número de rayos forward', 0, min(200, data['w_in'].shape[0]*data['w_in'].shape[1]), min(35, data['w_in'].shape[0]*data['w_in'].shape[1]))
        st.plotly_chart(geometry_figure(layers['interfaces'], stack['paths'], count, title='Capas interpoladas y rayos trazados',
                                       segment_names=['Entrada', 'Capa 1', 'Capa central', 'Capa 3', 'Salida']), config=PLOT_CONFIG, width='stretch')
        st.plotly_chart(exit_figure(stack, baseline, data, vector_scale), config=PLOT_CONFIG, width='stretch')
        st.plotly_chart(error_heatmap(measured_comparison['position_errors_mm'], data['x'], data['y']), config=PLOT_CONFIG, width='stretch')
        if st.checkbox('Mostrar barrido del índice central'):
            lower, upper = st.columns(2)
            low = lower.number_input('Índice central mínimo del barrido', min_value=1.0001, max_value=2.9998, value=1.4)
            high = upper.number_input('Índice central máximo del barrido', min_value=1.0002, max_value=2.9999, value=1.6)
            if high <= low:
                st.warning('El máximo del barrido debe ser mayor que el mínimo.')
            else:
                import plotly.graph_objects as go
                values = np.linspace(low, high, 9)
                records = []
                with st.spinner('Evaluando nueve índices centrales…'):
                    for index in values:
                        _, trial = multilayer_trace(p1, p2, data, m, float(index), n_outer, key)
                        metrics = scalar_metrics(compare_exits(trial, data))
                        records.append({'Índice central': float(index), 'RMSE posición (mm)': metrics['position_rmse_mm'],
                                        'RMSE dirección (mrad)': metrics['direction_rmse_mrad'], 'Rayos válidos': metrics['valid_count']})
                fig = go.Figure(go.Scatter(x=values, y=[r['RMSE posición (mm)'] for r in records], mode='lines+markers'))
                fig.update_layout(title='Desviación frente a mediciones al variar el índice central',
                                  xaxis_title='Índice central', yaxis_title='RMSE posición (mm)')
                st.plotly_chart(fig, config=PLOT_CONFIG, width='stretch')
                st.dataframe(records, hide_index=True)
    except (ValueError, RuntimeError) as error:
        show_error('No se pudo validar la geometría interior o el trazado', error)


def main():
    st.set_page_config(page_title='Reconstrucción óptica de vidrio', layout='wide')
    apply_theme(st)
    if not require_access(st):
        return
    st.title('Reconstrucción óptica de vidrio')
    st.caption('Modelo homogéneo de dos interfaces y validación de capas interpoladas. Los resultados describen el modelo; no certifican la geometría real de vidrio laminado.')
    input_panel()
    reconstruction_form()
    if 'solved' in st.session_state:
        solved = st.session_state['solved']
        reconstruction_output(solved)
        validation_panel(solved)


if __name__ == '__main__':
    main()
