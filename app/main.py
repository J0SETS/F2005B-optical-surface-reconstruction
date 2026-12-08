"""Streamlit UI. Launch: python -m streamlit run app/main.py."""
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
    """Display the original exception with a clear user-facing context."""
    st.error(f'{context}. Technical details: {error}')


def optional_float(value):
    """Keep missing metrology empty instead of suggesting fictitious calibration."""
    return None if value is None else float(value)


# %% Block 2 - Acquisition: known examples, displacement CSV or RayData NPZ
def input_panel():
    st.subheader('1. Reconstruction')
    source = st.radio('Measurement source', ['Synthetic example', 'Displacement CSV', 'RayData NPZ'], horizontal=True)
    if source == 'Synthetic example':
        st.caption('Aperture 1.50 × 1.00 m · Normal thickness 6.38 mm · n₂ = 1.52. Examples include tilted planes, domes, saddles and waves.')
        cases = {'Gentle curvature': 'curved', 'Two planes': 'planes', 'Tilted slab': 'tilted_slab',
                 'Cylindrical curvature': 'parallel', 'Spheres': 'spheres', 'Paraboloids': 'paraboloids',
                 'Eccentric curvature': 'eccentric', 'Freeform': 'freeform'}
        case = st.selectbox('Example geometry', list(cases))
        grid = st.slider('Points per axis (odd)', 5, 81, 21, step=2)
        if st.button('Load synthetic example', type='primary', width='stretch'):
            try:
                data, settings = synthetic_example(cases[case], grid)
                install_input(data, settings, case+' (synthetic)')
            except (ValueError, RuntimeError) as error:
                show_error('Could not generate the example', error)
    elif source == 'Displacement CSV':
        st.caption('Two calibrated screens; positions and displacements are in mm. Identified rays must form a complete grid.')
        csv_file = st.file_uploader('CSV measurements', type=['csv'])
        calibration = st.file_uploader('Calibration JSON', type=['json'])
        if st.button('Prepare CSV', disabled=csv_file is None or calibration is None):
            try:
                data, settings = read_csv_upload(csv_file.getvalue(), calibration.getvalue())
                install_input(data, settings, csv_file.name)
                if not all(key in settings for key in ('anchors', 'f_bounds_mm', 'g_bounds_mm')):
                    st.info('Enter the geometric references and bounds in the form below.')
            except (ValueError, KeyError, TypeError, OSError) as error:
                show_error('Could not read the measurements and calibration', error)
    else:
        uploaded = st.file_uploader('RayData NPZ measurements', type=['npz'])
        if st.button('Prepare NPZ', disabled=uploaded is None):
            try:
                data, settings = read_npz_upload(uploaded.getvalue())
                install_input(data, settings, uploaded.name)
            except (ValueError, KeyError, TypeError, OSError) as error:
                show_error('Could not read the NPZ file', error)


# %% Block 3 - The inverse solver is reachable ONLY through this submit action
def reconstruction_form():
    if 'input_data' not in st.session_state:
        st.info('Load an example or your measurements to begin.')
        return
    data, settings = st.session_state['input_data'], st.session_state['input_settings']
    ny, nx = len(data['y']), len(data['x'])
    st.caption(f"Data: {st.session_state['input_label']} · {ny} × {nx} rays · units: mm")
    st.caption(f"Input aperture: {np.ptp(data['x'])/1000:.3f} m × {np.ptp(data['y'])/1000:.3f} m. The initial view shows +Z from left to right.")
    if settings.get('profile') == 'windshield':
        from app.windshield_examples import example_downloads
        files = example_downloads(data, settings)
        with st.expander('Download simulated data for this example'):
            st.caption('Ideal synthetic measurements without noise. CSV and RayData represent the same experiment; the JSON supplies the simulation references.')
            st.download_button('Simulated displacement CSV', files['csv'], 'desplazamientos.csv', 'text/csv')
            st.download_button('Simulated CSV calibration', files['calibration'], 'calibracion.json', 'application/json')
            st.download_button('Simulated RayData', ray_data_bytes(data), 'ray_data.npz', 'application/octet-stream')
            st.download_button('RayData references', files['references'], 'referencias_npz.json', 'application/json')
    if ny*nx > 6400:
        st.warning('Grids larger than approximately 80 × 80 may take considerable time to reconstruct.')
    anchors = settings.get('anchors', dict(row=ny//2, col=nx//2, f=None, g=None))
    fb, gb = settings.get('f_bounds_mm', [None, None]), settings.get('g_bounds_mm', [None, None])
    if any(value is None for value in [anchors['f'], anchors['g'], *fb, *gb]):
        st.info('Independent references are missing: enter measured heights and bounds before reconstruction.')
    with st.form(f"references_{st.session_state['input_version']}"):
        st.write('References are measured along the same ray; they are not thickness at common XY.')
        a, b, c, d = st.columns(4)
        row = a.number_input('Ray row (zero-based)', min_value=0, max_value=ny-1, value=int(anchors['row']), step=1)
        col = b.number_input('Ray column (zero-based)', min_value=0, max_value=nx-1, value=int(anchors['col']), step=1)
        f = c.number_input('Known front height f (mm)', value=optional_float(anchors['f']), format='%.8f')
        g = d.number_input('Known back height g (mm)', value=optional_float(anchors['g']), format='%.8f')
        a, b, c, d = st.columns(4)
        fl = a.number_input('Lower f bound (mm)', value=optional_float(fb[0]))
        fh = b.number_input('Upper f bound (mm)', value=optional_float(fb[1]))
        gl = c.number_input('Lower g bound (mm)', value=optional_float(gb[0]))
        gh = d.number_input('Upper g bound (mm)', value=optional_float(gb[1]))
        with st.expander('Advanced: planes, indices and optimization'):
            a, b, c = st.columns(3)
            n1 = a.number_input('Entrance index n1', min_value=.01, value=float(data['n1']))
            n2 = b.number_input('Effective index n2', min_value=.01, value=float(data['n2']))
            n3 = c.number_input('Exit index n3', min_value=.01, value=float(data['n3']))
            a, b, c = st.columns(3)
            h1 = a.number_input('Entrance plane h1 (mm)', value=float(data['h1']))
            h2 = b.number_input('Observation plane h2 (mm)', value=float(data['h2']))
            max_nfev = c.number_input('Maximum evaluations (max_nfev)', min_value=1, max_value=10000, value=400, step=50)
            st.caption('Changing h1/h2 corrects a known calibration; it does not move measured points automatically.')
        st.caption('Each reference must be inside its bounds. Surface Z ranges may overlap; the fit maintains g > f along each ray.')
        submitted = st.form_submit_button('Reconstruct', type='primary', width='stretch')
    if submitted:
        try:
            calibrated = make_ray_data(**{**data, 'n1': n1, 'n2': n2, 'n3': n3, 'h1': h1, 'h2': h2})
            reference = make_anchors(int(row), int(col), f, g)
            validate_reference(calibrated, reference, (fl, fh), (gl, gh))
            with st.spinner('Reconstructing both interfaces…'):
                result = run_reconstruction(calibrated, reference, (fl, fh), (gl, gh), int(max_nfev))
            st.session_state['solved'] = dict(data=calibrated, anchors=reference, **result)
        except (ValueError, RuntimeError) as error:
            show_error('Could not reconstruct the geometry; check references and bounds', error)


def reconstruction_output(solved):
    data = solved['data']
    st.success('Reconstruction saved in this session. Visualization and validation controls do not repeat the fit.')
    if solved['diagnostics']['active_bounds'] > 0:
        st.warning('Some heights reached optimization bounds. Check the limits and measurement quality.')
    summary = st.columns(4)
    summary[0].metric('X aperture', f"{np.ptp(data['x'])/1000:.2f} m")
    summary[1].metric('Y aperture', f"{np.ptp(data['y'])/1000:.2f} m")
    summary[2].metric('Mean Z separation', f"{np.mean(solved['g']-solved['f']):.3f} mm")
    summary[3].metric('Measurement rays', f"{solved['f'].size:,}")
    with st.expander('Reconstruction diagnostics'):
        st.json(solved['diagnostics'])
    a, b, c, d = st.columns(4)
    count = a.slider('Number of reconstructed rays', 0, min(200, data['w_in'].shape[0]*data['w_in'].shape[1]), min(35, data['w_in'].shape[0]*data['w_in'].shape[1]))
    exaggeration = b.slider('Z exaggeration', 1., 10., 1., .5)
    surfaces = c.checkbox('Show surfaces', True)
    rays = d.checkbox('Show rays', True)
    figure = geometry_figure([solved['p1'], solved['p2']], reconstruction_paths(data, solved),
                             count, exaggeration, surfaces, rays,
                             segment_names=['Incident', 'Internal', 'Measured exit'])
    st.plotly_chart(figure, config=PLOT_CONFIG, width='stretch')
    st.caption('Initial view: entrance on the left and exit on the right (+Z). True physical scale at 1×; lengths in mm. Rotate the camera freely.')
    st.plotly_chart(height_difference_heatmap(data, solved), config=PLOT_CONFIG, width='stretch')
    st.caption('g − f is the Z separation between intersections of the same ray, in mm. Axes label incident ray positions; it is not necessarily normal thickness or separation at common physical XY.')
    st.subheader('Each interface separately')
    mode = st.radio('Interface view', ['3D surfaces', '2D maps'], horizontal=True)
    front_column, back_column = st.columns(2, gap='medium')
    for column, points, label in [(front_column, solved['p1'], 'Front · f'), (back_column, solved['p2'], 'Back · g')]:
        with column:
            st.plotly_chart(individual_surface_figure(points, label, view='2D' if mode == '2D maps' else '3D',
                                                      x=data['x'], y=data['y'], exaggeration=exaggeration),
                            config=PLOT_CONFIG, width='stretch')
    st.caption('Each surface is shown relative to its central reference height z₀. ΔZ = Z − z₀ highlights its shape; fitted and CAD coordinates remain in the original frame.')
    st.subheader('Export to CAD')
    st.caption('STL: faceted mesh in mm. The side wall closes the measured aperture and does not represent a measured part edge.')
    if st.button('Prepare STL and report'):
        try:
            st.session_state['stl_downloads'] = cached_stl(solved['p1'], solved['p2'])
            st.session_state['stl_hash'] = mesh_hash([solved['p1'], solved['p2']])
        except (ValueError, RuntimeError, OSError) as error:
            show_error('Could not generate a valid STL mesh', error)
    if st.session_state.get('stl_hash') == mesh_hash([solved['p1'], solved['p2']]):
        binary, report = st.session_state['stl_downloads']
        st.download_button('Download STL', binary, 'vidrio.stl', 'model/stl')
        st.download_button('Download quality report', report, 'vidrio.stl.json', 'application/json')
    st.download_button('Download RayData measurements', ray_data_bytes(data), 'mediciones.npz', 'application/octet-stream')
    if cad_available():
        st.caption('Optional STEP: spline approximation with inferred closure; offered only for a valid solid with volume differing from STL by less than 0.5%. This does not certify surface distance.')
        if st.button('Prepare approximate STEP'):
            try:
                with st.spinner('Approximating and checking the STEP solid…'):
                    st.session_state['step_downloads'] = cached_step(solved['p1'], solved['p2'])
                st.session_state['step_hash'] = mesh_hash([solved['p1'], solved['p2']])
            except Exception as error:
                # CAD kernel errors are optional-export failures, never inverse failures.
                st.session_state.pop('step_downloads', None)
                st.session_state.pop('step_hash', None)
                show_error('STEP is unavailable: solid validation failed; STL remains available', error)
        if st.session_state.get('step_hash') == mesh_hash([solved['p1'], solved['p2']]):
            binary, report = st.session_state['step_downloads']
            st.download_button('Download approximate STEP', binary, 'vidrio.step', 'application/step')
            st.download_button('Download STEP validation', report, 'vidrio.step.json', 'application/json')
    else:
        st.caption('Optional STEP import/export is unavailable: install app/requirements-cad.txt. STL does not require CadQuery.')


# %% Block 4 - Forward validation depends on the stored solve, never on form drafts
def validation_panel(solved):
    st.subheader('2. Forward validation')
    data, p1, p2 = solved['data'], solved['p1'], solved['p2']
    if cad_available():
        model = st.radio('Validation geometry', ['Interpolated layers', 'Interfaces CAD STEP'], horizontal=True)
        if model == 'Interfaces CAD STEP':
            from app.cad_panel import cad_validation_panel
            cad_validation_panel(solved, baseline_trace(p1, p2, data))
            return
    st.write('Internal interfaces interpolate the reconstructed faces on the ray grid; they were not measured or reconstructed separately.')
    st.caption('S(λ) = p1 + λ(p2 − p1), where λ = 0, (1−m)/2, (1+m)/2, 1. The displayed thickness follows the connector between corresponding points and is not necessarily normal thickness.')
    m = st.slider('Middle layer fraction', .02, .98, 1/3, .01)
    version = st.session_state['input_version']
    n_mid = st.number_input('Middle layer refractive index', min_value=1.0001, max_value=2.9999, value=float(np.clip(data['n2'], 1.0001, 2.9999)), format='%.5f', key=f'n_mid_{version}')
    with st.expander('Advanced: outer index and comparison'):
        n_outer = st.number_input('Refractive index of both outer layers', min_value=1.0001, max_value=2.9999, value=float(np.clip(data['n2'], 1.0001, 2.9999)), format='%.5f', key=f'n_outer_{version}')
        vector_scale = st.number_input('Deviation vector magnification', min_value=1., max_value=1000., value=1.)
    try:
        with st.spinner('Tracing rays and comparing exits…'):
            baseline = baseline_trace(p1, p2, data)
            key = mesh_hash([p1, p2])
            layers, stack = multilayer_trace(p1, p2, data, m, n_mid, n_outer, key)
            _, transparent = multilayer_trace(p1, p2, data, m, data['n2'], data['n2'], key)
        st.dataframe([{'Layer': s['layer'], 'Percentage (%)': s['percent'], 'Mean width (mm)': s['mean_mm'],
                       'Minimum width (mm)': s['min_mm'], 'Maximum width (mm)': s['max_mm']} for s in layers['statistics']], hide_index=True)
        measured_comparison = compare_exits(stack, data)
        floor = compare_exits(baseline, data)
        model_comparison = compare_exits(stack, baseline)
        labels = {'valid_count': 'Comparable rays', 'total_count': 'Total rays',
                  'position_rmse_mm': 'Position RMSE (mm)', 'position_max_mm': 'Maximum position error (mm)',
                  'direction_rmse_mrad': 'Direction RMSE (mrad)', 'direction_max_mrad': 'Maximum direction error (mrad)'}
        rows = []
        for label, values in [('Multilayer vs. measured', measured_comparison), ('Multilayer vs. baseline', model_comparison),
                               ('Floor: baseline vs. measured', floor)]:
            rows.append({'Comparison': label, **{labels[k]: v for k, v in scalar_metrics(values).items()}})
        st.dataframe(rows, hide_index=True)
        invalid = int(stack['valid'].size-stack['valid'].sum())
        edge = int(np.count_nonzero(stack['boundary'] & stack['valid']))
        st.info(f"Valid rays: {int(stack['valid'].sum())}/{stack['valid'].size}. Invalid: {invalid}. Valid rays marked as edge: {edge}.")
        if invalid:
            st.warning('Rays invalidated by total internal reflection, aperture loss or invalid propagation are excluded. Comparisons use their common valid mask.')
        st.caption('The floor includes reconstruction and discretization errors and is not assumed zero. Edge rays use extrapolation up to half a cell.')
        badge = consistency_check(baseline, transparent)
        message = f"Equal-index consistency: maximum {badge['max_error_mm']} mm; tolerance < 1e-8 mm."
        (st.success if badge['passed'] else st.error)(message)
        effective = stack['n_eff_opl'][stack['valid']]
        if effective.size:
            st.metric('Optical-path-weighted effective index (mean)', f'{effective.mean():.8f}', delta=f"{effective.mean()-data['n2']:+.8f} relative to n2")
            st.caption(f"n_eff range: {effective.min():.8f}–{effective.max():.8f}. Internal OPL = Σ nᵢ Lᵢ; n_eff = OPL / Σ Lᵢ. This describes the path and does not reproduce all refraction.")
        count = st.slider('Number of forward rays', 0, min(200, data['w_in'].shape[0]*data['w_in'].shape[1]), min(35, data['w_in'].shape[0]*data['w_in'].shape[1]))
        st.plotly_chart(geometry_figure(layers['interfaces'], stack['paths'], count, title='Interpolated layers and traced rays',
                                       segment_names=['Entrance', 'Layer 1', 'Middle layer', 'Layer 3', 'Exit']), config=PLOT_CONFIG, width='stretch')
        st.plotly_chart(exit_figure(stack, baseline, data, vector_scale), config=PLOT_CONFIG, width='stretch')
        st.plotly_chart(error_heatmap(measured_comparison['position_errors_mm'], data['x'], data['y']), config=PLOT_CONFIG, width='stretch')
        if st.checkbox('Show middle-index sweep'):
            st.caption('Each multilayer trace is compared with the reconstructed two-interface baseline on their common valid rays. If all internal indices equal the baseline index, the deviation should be near zero.')
            lower, upper = st.columns(2)
            low = lower.number_input('Minimum middle index', min_value=1.0001, max_value=2.9998, value=1.4)
            high = upper.number_input('Maximum middle index', min_value=1.0002, max_value=2.9999, value=1.6)
            if high <= low:
                st.warning('Sweep maximum must exceed minimum.')
            else:
                import plotly.graph_objects as go
                values = np.linspace(low, high, 9)
                records = []
                with st.spinner('Evaluating nine middle indices…'):
                    for index in values:
                        _, trial = multilayer_trace(p1, p2, data, m, float(index), n_outer, key)
                        metrics = scalar_metrics(compare_exits(trial, baseline))
                        records.append({'Middle index': float(index), 'Position RMSE (mm)': metrics['position_rmse_mm'],
                                        'Direction RMSE (mrad)': metrics['direction_rmse_mrad'], 'Valid rays': metrics['valid_count']})
                fig = go.Figure(go.Scatter(x=values, y=[r['Position RMSE (mm)'] for r in records], mode='lines+markers'))
                fig.update_layout(title='Multilayer deviation from baseline while varying the middle index',
                                  xaxis_title='Middle index', yaxis_title='Position RMSE (mm)')
                st.plotly_chart(fig, config=PLOT_CONFIG, width='stretch')
                st.dataframe(records, hide_index=True)
    except (ValueError, RuntimeError) as error:
        show_error('Could not validate internal geometry or tracing', error)


def main():
    st.set_page_config(page_title='Optical glass reconstruction', layout='wide')
    apply_theme(st)
    if not require_access(st):
        return
    st.title('Optical glass reconstruction')
    st.caption('Homogeneous two-interface model with interpolated-layer validation. Results describe the model and do not certify actual laminated-glass geometry.')
    input_panel()
    reconstruction_form()
    if 'solved' in st.session_state:
        solved = st.session_state['solved']
        reconstruction_output(solved)
        validation_panel(solved)


if __name__ == '__main__':
    main()
