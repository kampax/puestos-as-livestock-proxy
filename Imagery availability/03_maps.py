"""Mapas de disponibilidad de imagenes para el area de estudio (Puna)."""
import sys, geopandas as gpd, pandas as pd, numpy as np, matplotlib.pyplot as plt, matplotlib as mpl
from matplotlib.patches import Patch
from pathlib import Path
HERE = Path(__file__).parent; ROOT = HERE.parent
aoi = gpd.read_file(ROOT / 'Study area' / 'StudyArea_edited.shp').to_crs(4326)
prov = gpd.read_file(ROOT / 'Provinces' / 'provincia.shp').to_crs(4326)
xmin, ymin, xmax, ymax = aoi.total_bounds; pad = 0.3

def base(ax, title):
    prov.boundary.plot(ax=ax, color='0.6', lw=0.5, zorder=3)
    aoi.boundary.plot(ax=ax, color='k', lw=1.2, zorder=4)
    ax.set_xlim(xmin - pad, xmax + pad); ax.set_ylim(ymin - pad, ymax + pad)
    ax.set_title(title, fontsize=11, loc='left'); ax.set_aspect(1 / np.cos(np.radians(-26)))
    ax.tick_params(labelsize=7); ax.grid(lw=0.3, alpha=0.4)

SENSOR_NAMES = {'WV01': 'WorldView-1 (0.5 m, pan)', 'WV02': 'WorldView-2 (0.46 m)', 'WV03': 'WorldView-3 (0.31 m)',
                'WV04': 'WorldView-4 (0.31 m)', 'GE01': 'GeoEye-1 (0.46 m)', 'QB02': 'QuickBird-2 (0.61 m)',
                'IK02': 'IKONOS (0.82 m)', 'PHR1A': 'Pleiades-1A (0.5 m)', 'PHR1B': 'Pleiades-1B (0.5 m)',
                'SPOT6': 'SPOT-6 (1.5 m)', **{f'LG0{i}': f'WorldView Legion-{i} (0.30 m)' for i in range(1,7)}, 'SPOT7': 'SPOT-7 (1.5 m)'}

VERSIONS = {  # tag -> (archivo, sufijo de salida, version del mosaico)
    'actual': ('esri_highres_footprints.geojson', '', 'version actual (2026)'),
    '2025': ('esri_highres_footprints_2025.geojson', '_2025', 'version del 18-12-2025 (Esri Wayback)'),
    '2021': ('esri_highres_footprints_2021.geojson', '_2021', 'version del 21-12-2021 (Esri Wayback)'),
}
# orden fijo -> mismo color para cada sensor en todos los mapas
SENSOR_ORDER = ['WV03', 'WV02', 'LG02', 'GE01', 'LG04', 'LG03', 'LG06', 'LG01', 'LG05', 'WV01',
                'QB02', 'IK02', 'WV04', 'PHR1A', 'PHR1B', 'SPOT6', 'SPOT7']
PAL = list(plt.get_cmap('tab10').colors) + list(plt.get_cmap('Dark2').colors)

def year_range():  # misma escala de anios en todas las versiones
    ys = [int(str(d)[:4]) for f, _, _ in VERSIONS.values() if (HERE / f).exists() for d in gpd.read_file(HERE / f)['date']]
    return min(ys), max(ys)

def esri_maps(tag='actual'):
    fname, suf, label = VERSIONS[tag]
    g = gpd.read_file(HERE / fname)
    g['year'] = g['date'].astype(str).str[:4].astype(int)
    g = g.clip(aoi)
    # quitar solapes entre poligonos vecinos (queda arriba la escena mas reciente) para que los % sumen 100
    g = g.sort_values('date', ascending=False).reset_index(drop=True)
    from shapely.strtree import STRtree
    geoms = list(g.geometry); tree = STRtree(geoms)
    for i in range(len(geoms)):
        for j in tree.query(geoms[i]):
            if j < i and not geoms[i].is_empty: geoms[i] = geoms[i].difference(geoms[j])
    g = g.set_geometry(geoms); g = g[~g.is_empty]
    utm = g.to_crs(32719); g['km2'] = utm.area / 1e6
    tot = aoi.to_crs(32719).area.sum() / 1e6
    # --- sensor
    fig, (ax, axb) = plt.subplots(1, 2, figsize=(11, 9), gridspec_kw={'width_ratios': [2.2, 1]})
    sens = g.groupby('sensor')['km2'].sum().sort_values(ascending=False)
    known = SENSOR_ORDER + sorted(set(sens.index) - set(SENSOR_ORDER))
    colors = {s: PAL[known.index(s) % len(PAL)] for s in sens.index}
    g.plot(ax=ax, color=g['sensor'].map(colors), lw=0.1, edgecolor='w', zorder=2)
    base(ax, f'a) Sensor de la imagen de alta resolucion\nmosaico Esri World Imagery, {label}')
    pct = sens / tot * 100
    for k, (s_, v) in enumerate(list(pct.items())[::-1]): axb.text(v + 0.4, k, f'{v:.1f}%', va='center', fontsize=7)
    axb.barh([SENSOR_NAMES.get(s, s) for s in sens.index][::-1], (sens / tot * 100).values[::-1], color=[colors[s] for s in sens.index][::-1])
    axb.set_xlabel('% del area de estudio'); axb.tick_params(labelsize=7); axb.set_xlim(0, pct.max() * 1.15)
    fig.tight_layout(); fig.savefig(HERE / f'Mapa_HighRes_sensor{suf}.png', dpi=250); plt.close(fig)
    # --- fecha
    fig, (ax, axb) = plt.subplots(1, 2, figsize=(11, 9), gridspec_kw={'width_ratios': [2.2, 1]})
    y0, y1 = year_range()
    norm = mpl.colors.Normalize(y0, y1); cm = plt.get_cmap('viridis')
    g.plot(ax=ax, column='year', cmap=cm, norm=norm, lw=0.1, edgecolor='w', zorder=2)
    base(ax, f'b) Anio de adquisicion de la imagen de alta resolucion\nmosaico Esri World Imagery, {label}')
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cm), ax=ax, shrink=0.5, pad=0.02); cb.set_label('Anio')
    yr = g.groupby('year')['km2'].sum() / tot * 100
    axb.bar(yr.index, yr.values, color=cm(norm(yr.index))); axb.set_ylabel('% del area de estudio'); axb.set_xlabel('Anio')
    axb.tick_params(labelsize=7); axb.set_xlim(y0 - 0.7, y1 + 0.7)
    fig.tight_layout(); fig.savefig(HERE / f'Mapa_HighRes_fecha{suf}.png', dpi=250); plt.close(fig)
    summ = g.groupby(['sensor', 'year']).agg(n_poligonos=('oid', 'count'), km2=('km2', 'sum')).reset_index()
    summ['pct_area'] = summ.km2 / tot * 100; summ.to_csv(HERE / f'esri_highres_resumen{suf}.csv', index=False)
    print(summ.groupby('sensor').pct_area.sum(), g.date.min(), g.date.max(), 'cobertura', g.km2.sum() / tot * 100)

def gee_maps():
    t = gpd.read_file(HERE / 'gee_tiles.geojson'); y = pd.read_csv(HERE / 'gee_yearly.csv')
    fig, axs = plt.subplots(1, 3, figsize=(16, 9), gridspec_kw={'width_ratios': [1, 1, 1.1]})
    for ax, fam, ttl in [(axs[0], 'landsat', 'a) Landsat 4-9 (30 m) por path/row WRS-2'), (axs[1], 's2', 'b) Sentinel-2 SR (10 m) por tesela MGRS')]:
        d = t[t.family == fam]
        agg = d.groupby('tile').agg(n=('n', 'sum'), nc=('n_clear20', 'sum'), first=('first', 'min'), last=('last', 'max'),
                                    geometry=('geometry', 'first')).reset_index()
        agg = gpd.GeoDataFrame(agg, crs=4326)
        agg.plot(ax=ax, column='nc', cmap='YlGnBu', alpha=0.55, edgecolor='0.3', lw=0.4, legend=True,
                 legend_kwds={'shrink': 0.45, 'label': 'n escenas con nubes <20 %'})
        for _, r in agg.iterrows():
            c = r.geometry.intersection(aoi.geometry.union_all()).representative_point() if r.geometry.intersects(aoi.geometry.union_all()) else None
            if c is None or c.is_empty: continue
            ax.annotate(f"{r.tile}\n{r['first'][:4]}-{r['last'][:4]}\nn={r.n}", (c.x, c.y), fontsize=4.2, ha='center', va='center', zorder=5)
        base(ax, ttl)
    ax = axs[2]
    p = y.pivot_table(index='year', columns='sensor', values='n', aggfunc='sum').fillna(0)
    p.plot.bar(stacked=True, ax=ax, width=0.85, colormap='tab10'); ax.set_ylabel('Escenas sobre el area de estudio')
    ax.set_title('c) Escenas por anio y sensor (Google Earth Engine)', loc='left', fontsize=11)
    ax.tick_params(labelsize=6); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(HERE / 'Mapa_GEE_Landsat_Sentinel2.png', dpi=250); plt.close(fig)

if __name__ == '__main__':
    # uso: python 03_maps.py [actual] [2025] [2021] [gee]
    for w in sys.argv[1:] or [v for v in VERSIONS if (HERE / VERSIONS[v][0]).exists()]:
        gee_maps() if w == 'gee' else esri_maps('actual' if w == 'esri' else w)
