"""Spanish Plotly views requiring only recovered/measured geometry, never truth."""
import numpy as np
import plotly.graph_objects as go

from app.forward_engine import incident_origins
from app.theme import BLUE, TEAL, SURFACE_SCALE, style_figure

COLORS = [BLUE, TEAL, '#5C7D99', '#88C9CC', '#D9A257']
# With Y up, this eye places physical +Z to screen-right. Data is never rotated.
LEFT_TO_RIGHT_CAMERA = dict(eye=dict(x=-1.7, y=.8, z=-1.3),
                            up=dict(x=0., y=1., z=0.), projection=dict(type='orthographic'))
PLOT_CONFIG = dict(scrollZoom=True, displaylogo=False,
                   toImageButtonOptions=dict(format='png', width=1800, height=1200, scale=2))


def ray_subset(count, requested):
    """Deterministic evenly spread ray indices, capped by the available count."""
    return np.unique(np.linspace(0, count-1, min(count, max(0, int(requested))), dtype=int))


def geometry_figure(interfaces, paths, ray_count=35, exaggeration=1., show_surfaces=True,
                    show_rays=True, title='Geometría reconstruida', segment_names=None):
    """Draw physical XYZ with default +Z left-to-right; exaggeration=1 is true scale."""
    fig = go.Figure()
    if show_surfaces:
        for index, points in enumerate(interfaces):
            if isinstance(points, dict) and 'triangles' in points:
                triangles = points['triangles']
                vertices = triangles.reshape(-1, 3)
                faces = np.arange(len(vertices)).reshape(-1, 3)
                fig.add_trace(go.Mesh3d(x=vertices[:, 0], y=vertices[:, 1], z=vertices[:, 2],
                                        i=faces[:, 0], j=faces[:, 1], k=faces[:, 2],
                                        color=COLORS[index % len(COLORS)], opacity=.4,
                                        name=f"CAD {points.get('id', index+1)}", showlegend=True))
                continue
            fig.add_trace(go.Surface(x=points[..., 0], y=points[..., 1], z=points[..., 2],
                                    name=f'Interfaz {index+1}', showscale=False, opacity=.55,
                                    colorscale=[[0, COLORS[index % len(COLORS)]], [1, COLORS[index % len(COLORS)]]],
                                    showlegend=True, hovertemplate='X: %{x:.4f} mm<br>Y: %{y:.4f} mm<br>Z: %{z:.4f} mm<extra></extra>'))
    paths = np.asarray(paths).reshape(-1, paths.shape[-2], 3)
    if show_rays:
        chosen = ray_subset(len(paths), ray_count)
        for segment in range(paths.shape[1]-1):
            pieces = paths[chosen, segment:segment+2]
            separated = np.full((len(chosen), 3, 3), np.nan)
            separated[:, :2] = pieces
            lines = separated.reshape(-1, 3)
            label = segment_names[segment] if segment_names else f'Tramo {segment+1}'
            fig.add_trace(go.Scatter3d(x=lines[:, 0], y=lines[:, 1], z=lines[:, 2], mode='lines',
                                      name=label, line=dict(color=COLORS[segment % len(COLORS)], width=3)))
    coordinates = np.vstack([p['triangles'].reshape(-1, 3) if isinstance(p, dict) else p.reshape(-1, 3)
                             for p in interfaces]+[paths.reshape(-1, 3)])
    finite = coordinates[np.isfinite(coordinates).all(axis=1)]
    spans = np.maximum(np.ptp(finite, axis=0), 1e-8)
    aspect = spans/spans.max()
    aspect[2] *= exaggeration
    fig.update_layout(title=title, height=650, uirevision='physical-z-left-to-right-v1',
                      scene=dict(xaxis_title='X (mm)', yaxis_title='Y (mm)', zaxis_title='Z (mm)',
                                 aspectmode='manual', aspectratio=dict(zip(('x', 'y', 'z'), aspect)),
                                 camera=LEFT_TO_RIGHT_CAMERA))
    return style_figure(fig)


def reconstruction_paths(data, result):
    """Three segments: incident, internal and measured exit to screen h2."""
    screen = np.concatenate([data['exit_xy'], np.full(data['exit_xy'].shape[:-1]+(1,), data['h2'])], -1)
    return np.stack([incident_origins(data), result['p1'], result['p2'], screen], -2)


def height_difference_heatmap(data, result):
    """Plot g-f in mm on the entrance-ray grid, without resampling surfaces.

    f/g are matched-ray intersection heights. Their difference is axial Z
    separation, not a normal thickness or separation at common physical XY.
    """
    front, back = np.asarray(result['f']), np.asarray(result['g'])
    figure = go.Figure(go.Heatmap(
        x=data['x'], y=data['y'], z=back-front, customdata=np.stack([front, back], axis=-1),
        colorscale=SURFACE_SCALE, zsmooth=False, colorbar=dict(title='g − f (mm)'),
        hovertemplate='X de entrada: %{x:.3f} mm<br>Y de entrada: %{y:.3f} mm'
                      '<br>f: %{customdata[0]:.6f} mm<br>g: %{customdata[1]:.6f} mm'
                      '<br>g − f: %{z:.6f} mm<extra></extra>'))
    figure.update_layout(title='Mapa de alturas entre superficies: g − f',
                         xaxis_title='X de entrada (mm)', yaxis_title='Y de entrada (mm)',
                         yaxis=dict(scaleanchor='x', scaleratio=1), height=550)
    return style_figure(figure)


def individual_surface_figure(points, label, *, view='3D', x=None, y=None, exaggeration=1.):
    """One face on its own center-height reference plane, or its 2D ray-grid map.

    Only plotted Z is translated: z_relative=Z-Z_center. Raw XYZ, geometry exports
    and reconstruction outputs remain in the original calibrated laboratory frame.
    """
    ny, nx = points.shape[:2]
    reference = float(points[ny//2, nx//2, 2])
    relative = points[..., 2]-reference
    if view == '2D':
        figure = go.Figure(go.Heatmap(x=x, y=y, z=relative, colorscale=SURFACE_SCALE,
                                     colorbar=dict(title='ΔZ (mm)', len=.7, thickness=14), zsmooth=False,
                                     customdata=points[..., 2],
                                     hovertemplate='X de entrada: %{x:.2f} mm<br>Y de entrada: %{y:.2f} mm<br>Z: %{customdata:.4f} mm<br>ΔZ: %{z:.4f} mm<extra></extra>'))
        figure.update_layout(xaxis_title='X de entrada (mm)', yaxis_title='Y de entrada (mm)',
                             yaxis=dict(scaleanchor='x', scaleratio=1))
    else:
        figure = go.Figure(go.Surface(x=points[..., 0], y=points[..., 1], z=relative,
                                     colorscale=SURFACE_SCALE, colorbar=dict(title='ΔZ (mm)', len=.7, thickness=14),
                                     customdata=points[..., 2], opacity=1.,
                                     lighting=dict(ambient=.65, diffuse=.8, specular=.15, roughness=.8),
                                     hovertemplate='X: %{x:.2f} mm<br>Y: %{y:.2f} mm<br>Z: %{customdata:.4f} mm<br>ΔZ: %{z:.4f} mm<extra></extra>'))
        # A quiet reference plane makes positive/negative sag visible in isolation.
        figure.add_trace(go.Surface(x=[points[..., 0].min(), points[..., 0].max()],
                                    y=[points[..., 1].min(), points[..., 1].max()],
                                    z=np.zeros((2, 2)), colorscale=[[0, '#B7D3DC'], [1, '#B7D3DC']],
                                    opacity=.12, showscale=False, hoverinfo='skip'))
        span = np.maximum(np.ptp(points.reshape(-1, 3), axis=0), 1e-6)
        span[2] *= exaggeration
        ratio = span/span.max()
        figure.update_layout(scene=dict(xaxis_title='X (mm)', yaxis_title='Y (mm)',
                                        zaxis_title='Z − z₀ (mm)', aspectmode='manual',
                                        aspectratio=dict(zip(('x', 'y', 'z'), ratio)),
                                        camera=dict(eye=dict(x=.9, y=-1.1, z=.8))),
                             uirevision=f'individual-{label}')
    figure.update_layout(title=f'{label} · z₀ = {reference:.3f} mm', height=470)
    return style_figure(figure)


def exit_figure(multilayer, baseline, data, vector_scale=1.):
    """Compare actual screen spots with a selectable magnification of deviations."""
    fig = go.Figure()
    for label, values, color in [('Medido', data['exit_xy'], '#222222'),
                                  ('Base de dos interfaces', baseline['exit_xy'], '#2980b9'),
                                  ('Multicapa', multilayer['exit_xy'], '#c0392b')]:
        flat = values.reshape(-1, 2)
        fig.add_trace(go.Scatter(x=flat[:, 0], y=flat[:, 1], mode='markers', name=label,
                                marker=dict(size=4, color=color)))
    measured = data['exit_xy'].reshape(-1, 2)
    traced = multilayer['exit_xy'].reshape(-1, 2)
    segments = np.full((len(measured), 3, 2), np.nan)
    segments[:, 0] = measured
    segments[:, 1] = measured+vector_scale*(traced-measured)
    lines = segments.reshape(-1, 2)
    fig.add_trace(go.Scatter(x=lines[:, 0], y=lines[:, 1], mode='lines',
                            name=f'Desviación ×{vector_scale:g}', line=dict(color='#999999', width=1)))
    fig.update_layout(title='Puntos de salida en el plano de observación',
                      xaxis_title='X (mm)', yaxis_title='Y (mm)', yaxis=dict(scaleanchor='x'), height=550)
    return style_figure(fig)


def error_heatmap(errors, x, y):
    """Screen-position error labeled by incident ray coordinates."""
    figure = go.Figure(go.Heatmap(z=errors, x=x, y=y, colorscale=SURFACE_SCALE, colorbar=dict(title='Error (mm)'))).update_layout(
        title='Desviación de posición frente a la medición', xaxis_title='X de entrada (mm)', yaxis_title='Y de entrada (mm)')
    return style_figure(figure)
