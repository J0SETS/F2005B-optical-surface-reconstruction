"""White, dark-blue and turquoise presentation inspired by Vitro's palette.

The published PMS 7701 digital color is #005776. No corporate logo is copied.
Source: https://www.vitroglass.com/media/bxadnoys/2021179_vitro_logoguide_architecturalglass_fa_web.pdf
"""
BLUE = '#005776'
TEAL = '#00A3AD'
INK = '#173443'
SURFACE_SCALE = [[0., '#E6F5F5'], [.35, '#70C8CF'], [.7, '#1595AA'], [1., BLUE]]


def style_figure(figure):
    """Apply a consistent light Plotly style without changing numerical data."""
    figure.update_layout(template='plotly_white', paper_bgcolor='#FFFFFF', plot_bgcolor='#FFFFFF',
                         font=dict(family='Segoe UI, Arial, sans-serif', color=INK, size=12),
                         title_font=dict(color=BLUE, size=18),
                         margin=dict(l=24, r=24, t=62, b=35))
    return figure


def apply_theme(st):
    """Style native Streamlit elements and render a compact optical-workspace header."""
    st.html('''
    <style>
      .stApp { background: #fff; color: #173443; }
      .stMainBlockContainer { max-width: 1540px; padding-top: 2rem; padding-bottom: 4rem; }
      h1, h2, h3 { color: #005776 !important; letter-spacing: -.025em; }
      h1 { font-weight: 650 !important; font-size: 2.45rem !important; }
      h3 { font-weight: 620 !important; margin-top: .5rem; }
      [data-testid="stHeader"] { background: rgba(255,255,255,.96); }
      [data-testid="stSidebar"] { background: #f4f9fa; border-right: 1px solid #dce9ed; }
      [data-testid="stMetric"] { background: #f4f9fa; padding: 1rem 1.2rem;
        border: 1px solid #e0edf0; border-radius: 12px; }
      [data-testid="stMetricLabel"] { color: #607d8b; }
      [data-testid="stMetricValue"] { color: #005776; font-size: 1.6rem; font-weight: 600; }
      [data-testid="stForm"] { border-color: #e0edf0; border-radius: 14px; padding: 1.2rem; }
      [data-testid="stExpander"] { border-color: #e0edf0; border-radius: 10px; }
      [data-testid="stPlotlyChart"] { border: 1px solid #e4edf0; border-radius: 14px;
        padding: .3rem; background: #fff; }
      .stButton button, .stDownloadButton button { border-radius: 8px; font-weight: 550; }
      .stButton button:hover, .stDownloadButton button:hover { border-color: #00a3ad; color: #005776; }
      [data-testid="stCaptionContainer"] { color: #617d88; }
      .optical-header { display:flex; align-items:center; gap:12px; margin: .2rem 0 .8rem;
        padding-bottom: 1rem; border-bottom: 1px solid #dfedef; }
      .optical-mark { width:32px; height:32px; border-radius: 8px;
        background: linear-gradient(140deg,#00a3ad,#005776); display:inline-block; }
      .optical-kicker { color:#005776; font-size: .74rem; font-weight:700;
        letter-spacing:.16em; text-transform:uppercase; }
      .optical-sub { color:#65828d; font-size:.78rem; margin-top:3px; }
      @media (max-width: 700px) { .stMainBlockContainer { padding: 1rem; }
        h1 { font-size: 1.8rem !important; } }
    </style>
    <div class="optical-header"><span class="optical-mark"></span><div>
      <div class="optical-kicker">Laboratorio óptico · Vidrio automotriz</div>
      <div class="optical-sub">Geometría · Reconstrucción · Validación</div>
    </div></div>
    ''')
