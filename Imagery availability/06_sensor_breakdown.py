"""Mapa de sensor (igual que 03_maps.py) + panel extra con el desglose de escenas de cada sensor.

Panel c: cada punto es una escena (poligono del mosaico Esri) recortada al area de estudio,
ubicada en su fecha de adquisicion; el tamanio es proporcional al area que aporta.
Tambien guarda la tabla de desglose en sensor_breakdown_current_mosaic{suf}.csv.
uso: python 06_sensor_breakdown.py [actual] [2025] [2021]
"""
import os, sys, importlib.util, numpy as np, pandas as pd, matplotlib.pyplot as plt, matplotlib.dates as mdates
from matplotlib.lines import Line2D
from shapely.strtree import STRtree
from pathlib import Path

HERE = Path(__file__).parent
DATA = Path(os.environ.get('FOOTPRINTS_DIR', HERE))  # footprints built with 02 and 04 (not distributed)
FIG = HERE.parent / 'figures' / 'supplementary'
spec = importlib.util.spec_from_file_location('m03', HERE / '03_maps.py'); m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)  # reutiliza aoi, base(), SENSOR_NAMES, SENSOR_ORDER, PAL, VERSIONS
import geopandas as gpd


def load(tag):
    fname, suf, label = m.VERSIONS[tag]
    g = gpd.read_file(DATA / fname).clip(m.aoi)
    g = g.sort_values('date', ascending=False).reset_index(drop=True)
    geoms = list(g.geometry); tree = STRtree(geoms)
    for i in range(len(geoms)):  # mismo tratamiento de solapes que 03_maps.py
        for j in tree.query(geoms[i]):
            if j < i and not geoms[i].is_empty: geoms[i] = geoms[i].difference(geoms[j])
    g = g.set_geometry(geoms); g = g[~g.is_empty].copy()
    g['km2'] = g.to_crs(32719).area / 1e6
    g['dt'] = pd.to_datetime(g['date'].astype(str), format='%Y%m%d')
    return g, suf, label


def figure(tag='actual'):
    g, suf, label = load(tag)
    tot = m.aoi.to_crs(32719).area.sum() / 1e6
    sens = g.groupby('sensor')['km2'].sum().sort_values(ascending=False)
    known = m.SENSOR_ORDER + sorted(set(sens.index) - set(m.SENSOR_ORDER))
    colors = {s: m.PAL[known.index(s) % len(m.PAL)] for s in sens.index}
    order = list(sens.index)[::-1]  # de abajo hacia arriba
    ypos = {s: k for k, s in enumerate(order)}

    fig = plt.figure(figsize=(18, 9))
    gs = fig.add_gridspec(1, 4, width_ratios=[2.2, 0.5, 0.9, 1.6], wspace=0.06)  # col 1 = hueco para etiquetas
    ax = fig.add_subplot(gs[0]); axb = fig.add_subplot(gs[2]); axc = fig.add_subplot(gs[3], sharey=axb)

    # a) mapa
    g.plot(ax=ax, color=g['sensor'].map(colors), lw=0.1, edgecolor='w', zorder=2)
    m.base(ax, f'a) Sensor of the high-resolution image\ncurrent Esri World Imagery mosaic (2026)' if tag == 'actual' else f'a) Sensor of the high-resolution image\nEsri World Imagery, {label}')

    # b) % del area por sensor
    pct = sens / tot * 100
    axb.barh([ypos[s] for s in sens.index], pct.values, color=[colors[s] for s in sens.index], height=0.75)
    for s, v in pct.items(): axb.text(v + 0.4, ypos[s], f'{v:.1f}%', va='center', fontsize=7)
    axb.set_yticks(range(len(order))); axb.set_yticklabels([m.SENSOR_NAMES.get(s, s) for s in order], fontsize=7)
    axb.set_xlabel('% of study area'); axb.tick_params(axis='x', labelsize=7); axb.set_xlim(0, pct.max() * 1.22)
    axb.set_ylim(-0.6, len(order) - 0.4)
    axb.set_title('b) Coverage by sensor', fontsize=11, loc='left')

    # c) desglose: escenas por fecha
    rng = np.random.default_rng(0)
    smax = g['km2'].max()
    for s in order:
        d = g[g.sensor == s]
        y = ypos[s] + rng.uniform(-0.22, 0.22, len(d))
        axc.scatter(d['dt'], y, s=4 + 140 * np.sqrt(d['km2'] / smax), color=colors[s], alpha=0.55,
                    edgecolor='k', lw=0.2, zorder=3)
        n_esc, n_fech = len(d), d['date'].nunique()
        txt = (f"{n_esc} scenes, {n_fech} dates  |  {d['dt'].min():%m/%Y} - {d['dt'].max():%m/%Y}")
        axc.text(0.01, ypos[s] + 0.36, txt, transform=axc.get_yaxis_transform(), fontsize=6.3, va='center',
                 color='0.15')
    for k in range(len(order) + 1): axc.axhline(k - 0.5, color='0.85', lw=0.5, zorder=1)
    axc.xaxis.set_major_locator(mdates.YearLocator()); axc.xaxis.set_major_formatter(mdates.DateFormatter('%Y'))
    axc.tick_params(axis='x', labelsize=7, rotation=0); axc.tick_params(axis='y', left=False, labelleft=False)
    axc.grid(axis='x', lw=0.3, alpha=0.5)
    x0, x1 = g['dt'].min(), g['dt'].max()
    axc.set_xlim(pd.Timestamp(x0.year, 1, 1) - pd.Timedelta(days=60), pd.Timestamp(x1.year + 1, 1, 1))
    axc.set_xlabel('Acquisition date')
    axc.set_title('c) Scenes by sensor', fontsize=11, loc='left')
    ref = [100, 500, 1000]
    hs = [Line2D([], [], ls='', marker='o', mfc='0.7', mec='k', mew=0.2,
                 markersize=np.sqrt(4 + 140 * np.sqrt(a / smax))) for a in ref]
    axc.legend(hs, [f'{a} km$^2$' for a in ref], title='Area within study area', fontsize=6.5, title_fontsize=7,
               loc='upper left', bbox_to_anchor=(0.0, -0.08), ncol=3, frameon=False)

    fig.savefig(FIG / f'Figure_S7_current_mosaic_sensors{suf}.png', dpi=250, bbox_inches='tight'); plt.close(fig)

    # tabla de desglose
    g['year'] = g['dt'].dt.year
    tab = g.groupby('sensor').agg(n_escenas=('oid', 'count'), n_fechas=('date', 'nunique'),
                                  primera=('dt', 'min'), ultima=('dt', 'max'), km2=('km2', 'sum'))
    tab['pct_area'] = tab.km2 / tot * 100
    by_year = (g.groupby(['sensor', 'year'])['km2'].sum() / tot * 100).unstack(fill_value=0).round(2)
    by_year.columns = [f'pct_{c}' for c in by_year.columns]
    tab = tab.join(by_year).loc[sens.index]
    tab.insert(0, 'nombre', [m.SENSOR_NAMES.get(s, s) for s in tab.index])
    tab.to_csv(HERE / f'sensor_breakdown_current_mosaic{suf}.csv', float_format='%.3f')
    print(tab[['nombre', 'n_escenas', 'n_fechas', 'primera', 'ultima', 'pct_area']].to_string())


if __name__ == '__main__':
    for w in sys.argv[1:] or ['actual']:
        figure(w)
