"""Spanish, independently exportable figures. Calculations use mm; plots use cm."""
from pathlib import Path
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from reconstruction import surface_height

NAMES = {'curved': 'Vidrio curvo', 'planes': 'Planos inclinados',
         'parallel': 'Lámina paralela', 'eccentric': 'Curvatura excéntrica',
         'spheres': 'Superficies esféricas concéntricas',
         'paraboloids': 'Paraboloide con espesor normal uniforme',
         'tilted_slab': 'Lámina paralela inclinada', 'freeform': 'Superficies libres',
         'main': 'Ejemplo principal', 'Clean': 'Sin ruido', 'Combined': 'Con ruido'}
CONFIG = dict(scrollZoom=True, displaylogo=False, responsive=True,
              toImageButtonOptions=dict(format='png', width=1600, height=1000, scale=2))


def export_example_pngs(results, height_figures, extra_figures=None, folder='output/png'):
    """Export all distinct example figures as 3200-by-2000 PNGs using Kaleido.

    File names follow dictionary paths, so each example and interface is easy to
    identify. Figures are rendered sequentially to limit browser GPU usage.
    """
    import plotly.io as pio
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    figures, paths, seen = [], [], set()

    def collect(value, name):
        if isinstance(value, go.Figure):
            if id(value) not in seen:
                seen.add(id(value))
                figures.append(value)
                paths.append(folder / (name.replace(' ', '_').lower() + '.png'))
        elif isinstance(value, dict):
            for key, item in value.items():
                collect(item, f'{name}_{key}')

    collect(results, 'ejemplo')
    collect(height_figures, 'mapa_altura')
    collect(extra_figures or {}, 'adicional')
    # Render sequentially: exporting dozens of WebGL scenes concurrently can
    # exhaust browser GPU resources and leave empty files.
    for figure, path in zip(figures, paths):
        pio.write_image(figure, path, format='png', width=1600, height=1000, scale=2)
        if path.stat().st_size < 24:
            raise RuntimeError(f'La exportación PNG falló: {path}')
    # Package the verified files for a single download as well.
    from zipfile import ZipFile, ZIP_DEFLATED
    with ZipFile(folder.parent / 'imagenes_alta_calidad.zip', 'w', ZIP_DEFLATED) as archive:
        for path in paths:
            archive.write(path, arcname=path.name)
    return paths


def configure_3d(figure, title, z_title='Z (cm)'):
    """Apply physical aspect ratio and Spanish axes to a newly created figure."""
    figure.update_layout(title=title, template='plotly_white', height=720,
                         margin=dict(l=40, r=100, t=80, b=80),
                         scene=dict(xaxis_title='X (cm)', yaxis_title='Y (cm)',
                                    zaxis_title=z_title, aspectmode='data',
                                    camera=dict(eye=dict(x=1.6, y=-1.9, z=1.3))),
                         legend=dict(orientation='h', y=-.06))
    return figure


def make_geometry_figure(data, result, front, back, title='Geometría recuperada'):
    """Geometry only, with both interfaces, true wireframes and extended rays."""
    figure = go.Figure()
    for label, points, surface, color in (
        ('Entrada', result['p1'], front, '#16878a'),
        ('Salida', result['p2'], back, '#e49b36'),
    ):
        X, Y, Z = np.moveaxis(points/10, -1, 0)
        figure.add_trace(go.Surface(x=X, y=Y, z=Z, name=f'{label}: reconstrucción',
                                    colorscale=[[0,color],[1,color]], showscale=False,
                                    showlegend=True, opacity=.75,
                                    hovertemplate=f'{label}<br>X=%{{x:.3f}} cm<br>Y=%{{y:.3f}} cm<br>Z=%{{z:.5f}} cm<extra></extra>'))
        true_z = surface_height(surface, points[...,0], points[...,1])/10
        wx, wy, wz = [], [], []
        for axis in (0,1):
            for i in range(0, points.shape[axis], max(1,points.shape[axis]//6)):
                section = (i,slice(None)) if axis == 0 else (slice(None),i)
                wx.extend(X[section].tolist()+[None])
                wy.extend(Y[section].tolist()+[None])
                wz.extend(true_z[section].tolist()+[None])
        figure.add_trace(go.Scatter3d(x=wx,y=wy,z=wz,mode='lines',
                                      name=f'{label}: superficie exacta',
                                      line=dict(color='#213547',width=2),hoverinfo='skip'))
    rx,ry,rz = [],[],[]
    for row in np.linspace(1,len(data['y'])-2,3,dtype=int):
        for col in np.linspace(1,len(data['x'])-2,3,dtype=int):
            a,b = result['p1'][row,col],result['p2'][row,col]
            direction = data['w_out'][row,col]
            end = b+(data['h2']-b[2])/direction[2]*direction
            ray = np.array([a-6*data['w_in'][row,col],a,b,end])/10
            rx.extend(ray[:,0].tolist()+[None])
            ry.extend(ray[:,1].tolist()+[None])
            rz.extend(ray[:,2].tolist()+[None])
    figure.add_trace(go.Scatter3d(x=rx,y=ry,z=rz,mode='lines',name='Rayos asociados',
                                  line=dict(color='#a04d9a',width=3),hoverinfo='skip'))
    return configure_3d(figure,title)


def make_error_figures(result, front, back):
    """One independent figure per interface; error is Z_rec-Z_true in micrometres."""
    figures = {}
    for key, label, points, surface in (
        ('front_error','entrada',result['p1'],front),
        ('back_error','salida',result['p2'],back),
    ):
        error = 1000*(points[...,2]-surface_height(surface,points[...,0],points[...,1]))
        limit = max(float(np.max(abs(error))),1e-9)
        fig = go.Figure(go.Surface(x=points[...,0]/10,y=points[...,1]/10,z=error,
                                  colorscale='RdBu_r',cmin=-limit,cmax=limit,
                                  colorbar=dict(title='Error (µm)'),
                                  hovertemplate='X=%{x:.3f} cm<br>Y=%{y:.3f} cm<br>Error=%{z:.4f} µm<extra></extra>'))
        configure_3d(fig,f'Error de altura — interfaz de {label}','Error de altura (µm)')
        # Mixed units: explicitly use a display aspect ratio, not a physical scale.
        fig.update_layout(scene=dict(aspectmode='manual',aspectratio=dict(x=1,y=1,z=.5)))
        figures[key] = fig
    return figures


def make_figure(data,result,front,back,title='Geometría recuperada'):
    """Compatibility function: now returns only the geometry figure."""
    return make_geometry_figure(data,result,front,back,title)


def make_height_map(data,result,title='Separación vertical g − f'):
    """2D and 3D ray-indexed separation, with all geometric axes in centimetres."""
    separation = (result['g']-result['f'])/10
    x,y = data['x']/10,data['y']/10
    X,Y = np.meshgrid(x,y)
    fig = make_subplots(rows=1,cols=2,specs=[[{'type':'xy'},{'type':'scene'}]],
                        subplot_titles=['Mapa de separación','Separación en tres dimensiones'])
    fig.add_trace(go.Heatmap(x=x,y=y,z=separation,coloraxis='coloraxis',
                             hovertemplate='x=%{x:.3f} cm<br>y=%{y:.3f} cm<br>g−f=%{z:.6f} cm<extra></extra>'),1,1)
    fig.add_trace(go.Surface(x=X,y=Y,z=separation,coloraxis='coloraxis'),1,2)
    fig.update_xaxes(title_text='x de entrada (cm)')
    fig.update_yaxes(title_text='y de entrada (cm)',scaleanchor='x')
    fig.update_layout(title=title,template='plotly_white',height=650,
                      coloraxis=dict(colorscale='Viridis',colorbar=dict(title='g−f (cm)')),
                      scene=dict(xaxis_title='x de entrada (cm)',yaxis_title='y de entrada (cm)',
                                 zaxis_title='g−f (cm)',aspectmode='data',
                                 camera=dict(eye=dict(x=2.3,y=-2.3,z=1.9))))
    return fig


def export_figures(figures, folder, stem):
    """Export each independent plot to HTML; the camera button downloads a PNG."""
    folder = Path(folder)
    folder.mkdir(parents=True,exist_ok=True)
    for name, figure in figures.items():
        figure.write_html(folder/f'{stem}_{name}.html',include_plotlyjs=True,config=CONFIG)


def write_html(fig,path,metrics,case):
    """Standalone Spanish plot export, with the high-resolution PNG camera button."""
    fig.write_html(path,include_plotlyjs=True,config=CONFIG)
