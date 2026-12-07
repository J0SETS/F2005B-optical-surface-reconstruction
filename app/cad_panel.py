"""Optional CAD controls; computation remains in pure helper modules."""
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
        st.info('Optional CAD support is unavailable. Install app/requirements-cad.txt; reconstruction and STL remain available.')
        return
    st.write('Import faces or shells, assign their entrance-to-exit order, and confirm registration in the measurement frame.')
    uploaded = st.file_uploader('Reference STEP file', type=['step', 'stp'])
    with st.expander('Advanced: CAD import'):
        group = st.selectbox('Entities to inspect', ['Faces', 'Shells'])
        area_min = st.number_input('Minimum CAD area (mm²)', min_value=0., value=1.)
        tolerance = st.number_input('CAD tessellation tolerance (mm)', min_value=.0001, value=.05, format='%.4f')
    if st.button('Analyze STEP', disabled=uploaded is None):
        try:
            with st.spinner('Importing and tessellating STEP…'):
                st.session_state['cad_records'] = read_step_bytes(uploaded.getvalue(), area_min, tolerance,
                                                                 'face' if group == 'Faces' else 'shell')
            st.session_state['cad_version'] = st.session_state.get('cad_version', 0)+1
        except (ValueError, RuntimeError, ImportError, OSError) as error:
            st.error(f'Could not import STEP. Technical details: {error}')
    if 'cad_records' not in st.session_state:
        return
    records = st.session_state['cad_records']
    version = st.session_state['cad_version']
    st.dataframe([{'ID': r['id'], 'Type': r['kind'], 'Area (mm²)': r['area_mm2'],
                   'Z center (mm)': r['centroid_mm'][2], 'XYZ bounds (mm)': str(r['bbox_mm']),
                   'Triangles': r['triangle_count']} for r in records], hide_index=True)
    st.caption('Entities are sorted by Z center. Shells may include side walls; select only valid optical boundaries.')
    defaults = sorted(sorted(records, key=lambda record: record['area_mm2'], reverse=True)[:2],
                      key=lambda record: record['centroid_mm'][2])
    chosen = st.multiselect('Entities to use as interfaces', [r['id'] for r in records],
                           default=[r['id'] for r in defaults], key=f'cad_chosen_{version}')
    if len(chosen) < 2:
        st.info('Select at least two distinct interfaces.')
        return
    ordered = []
    st.write('Propagation order (+Z):')
    for index in range(len(chosen)):
        ordered.append(st.selectbox(f'CAD interface {index+1}', chosen, index=index,
                                    key=f'cad_order_{version}_{index}_{len(chosen)}'))
    try:
        selected = select_interfaces(records, ordered)
    except ValueError as error:
        st.warning(f'Invalid assignment: {error}')
        return
    st.write('Explicit registration: scale → X/Y/Z rotation about the origin → translation in mm.')
    st.caption('STEP normally declares units and OCC converts them to mm. Use cm/m only as a known correction; alignment is not automatic.')
    unit = st.selectbox('CAD unit correction', ['mm', 'cm', 'm'])
    columns = st.columns(3)
    translation = [columns[i].number_input(f'Translation {axis} (mm)', value=0.) for i, axis in enumerate('XYZ')]
    columns = st.columns(3)
    rotation = [columns[i].number_input(f'Rotation {axis} (degrees)', value=0.) for i, axis in enumerate('XYZ')]
    registered, matrix = register_records(selected, unit, translation, rotation)
    st.caption('Transformation applied to the preview (not the reconstruction):')
    st.dataframe(matrix)
    st.plotly_chart(geometry_figure([solved['p1'], solved['p2']]+registered,
                                    reconstruction_paths(solved['data'], solved), ray_count=15,
                                    title='CAD registration against reconstruction'), config=PLOT_CONFIG, width='stretch')
    st.slider('CAD middle fraction (no structured correspondence)', .02, .98, 1/3, disabled=True)
    st.caption('STEP tessellation does not preserve structured ray correspondence. The width slider is disabled; selected CAD interfaces use facet normals.')
    data = solved['data']
    indices = [data['n1']]
    for layer in range(len(registered)-1):
        indices.append(st.number_input(f'CAD refractive index for layer {layer+1}', min_value=1.0001,
                                       max_value=2.9999, value=float(np.clip(data['n2'], 1.0001, 2.9999)),
                                       format='%.5f', key=f'cad_n_{version}_{layer}'))
    indices.append(data['n3'])
    if not st.checkbox('I confirm the CAD order, units and registration', key=f'cad_confirm_{version}'):
        st.info('Review the overlay and confirm registration before calculating metrics.')
        return
    try:
        key = mesh_hash([r['triangles'] for r in registered])
        with st.spinner('Tracing CAD interfaces…'):
            traced = cad_trace(registered, indices, data, key)
        measurements = compare_exits(traced, data)
        comparison = compare_exits(traced, baseline)
        floor = compare_exits(baseline, data)
        labels = {'valid_count': 'Comparable rays', 'total_count': 'Total rays',
                  'position_rmse_mm': 'Position RMSE (mm)', 'position_max_mm': 'Maximum position error (mm)',
                  'direction_rmse_mrad': 'Direction RMSE (mrad)', 'direction_max_mrad': 'Maximum direction error (mrad)'}
        st.dataframe([{'Comparison': label, **{labels[k]: v for k, v in scalar_metrics(metrics).items()}}
                      for label, metrics in [('CAD vs. measured', measurements), ('CAD vs. forward reconstruction', comparison),
                                             ('Floor: reconstruction vs. measured', floor)]], hide_index=True)
        invalid = int(traced['valid'].size-traced['valid'].sum())
        st.info(f"Valid CAD rays: {int(traced['valid'].sum())}/{traced['valid'].size}; invalid: {invalid}.")
        if invalid:
            st.warning('Rays outside faces, with total internal reflection or incompatible order/projection are excluded. CAD edges are not extrapolated.')
        effective = traced['n_eff_opl'][traced['valid']]
        if effective.size:
            st.metric('CAD OPL effective index (mean)', f'{effective.mean():.8f}',
                      delta=f"{effective.mean()-data['n2']:+.8f} relative to n2")
        st.plotly_chart(geometry_figure(registered, traced['paths'], 35, title='CAD interfaces and traced rays'),
                        config=PLOT_CONFIG, width='stretch')
        st.plotly_chart(exit_figure(traced, baseline, data), config=PLOT_CONFIG, width='stretch')
        st.plotly_chart(error_heatmap(measurements['position_errors_mm'], data['x'], data['y']), config=PLOT_CONFIG, width='stretch')
    except (ValueError, RuntimeError) as error:
        st.error(f'Could not trace the CAD. Technical details: {error}')
