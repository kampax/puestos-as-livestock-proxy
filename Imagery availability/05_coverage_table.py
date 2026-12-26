"""Tabla de cobertura de imagen de alta resolucion (<=1 m) sobre la Puna por quinquenio de adquisicion.
Une todas las escenas vistas en las versiones descargadas del mosaico Esri World Imagery (actual + Wayback)
-> catalogo de escenas unicas (sensor + fecha). Para cada periodo: % del area de estudio con al menos una
imagen adquirida en ese periodo, total y por sensor.
Salidas: catalogo_escenas_highres.geojson, tabla_cobertura_quinquenios.csv / .xlsx"""
import geopandas as gpd, pandas as pd
from pathlib import Path
HERE = Path(__file__).parent
aoi = gpd.read_file(HERE.parent / 'Study area' / 'StudyArea_edited.shp').to_crs(32719)
AOI = aoi.geometry.union_all(); TOT = AOI.area
files = sorted(HERE.glob('esri_highres_footprints*.geojson'))
parts = []
for f in files:
    g = gpd.read_file(f); g['version'] = f.stem.replace('esri_highres_footprints', '').strip('_') or 'actual'
    parts.append(g)
g = pd.concat(parts, ignore_index=True).to_crs(32719)
g = g[g.res_m <= 1.0]  # solo alta resolucion
g['date'] = g['date'].astype(str)
# misma escena en distintas versiones = mismo sensor + misma fecha -> se une la huella
cat = g.dissolve(by=['sensor', 'date'], aggfunc={'res_m': 'min', 'version': lambda v: ','.join(sorted(set(v)))}).reset_index()
cat['geometry'] = cat.geometry.intersection(AOI); cat = cat[~cat.is_empty]
cat['year'] = cat.date.str[:4].astype(int); cat['km2'] = cat.area / 1e6
cat.to_crs(4326).to_file(HERE / 'catalogo_escenas_highres.geojson', driver='GeoJSON')

NAMES = {'QB02': 'QuickBird-2', 'IK02': 'IKONOS', 'Ikonos': 'IKONOS', 'QB': 'QuickBird-2', 'WV01': 'WorldView-1', 'WV02': 'WorldView-2', 'WV03': 'WorldView-3', 'WV03_VNIR': 'WorldView-3', 'WV03_SWIR': 'WorldView-3',
         'WV04': 'WorldView-4', 'GE01': 'GeoEye-1', 'PHR1A': 'Pleiades-1A', 'PHR1B': 'Pleiades-1B',
         **{f'LG0{i}': 'WorldView Legion' for i in range(1, 7)}}
cat['sat'] = cat.sensor.map(NAMES).fillna(cat.sensor)
PER = [(2000, 2004), (2005, 2009), (2010, 2014), (2015, 2019), (2020, 2024), (2025, 2026)]
rows = []
for a, b in PER:
    d = cat[(cat.year >= a) & (cat.year <= b)]
    lab = f'{a}-{b}' if b < 2026 else f'{a}-presente'
    cov = d.geometry.union_all().area / TOT * 100 if len(d) else 0
    acum = cat[cat.year <= b].geometry.union_all().area / TOT * 100 if (cat.year <= b).any() else 0
    r = {'Periodo': lab, 'Escenas': len(d), 'Cobertura del periodo (%)': round(cov, 1), 'Cobertura acumulada (%)': round(acum, 1)}
    for s, ds in d.groupby('sat'): r[f'{s} (%)'] = round(ds.geometry.union_all().area / TOT * 100, 1)
    rows.append(r)
t = pd.DataFrame(rows).fillna(0)
order = ['Periodo', 'Escenas', 'Cobertura del periodo (%)', 'Cobertura acumulada (%)']
sat_cols = sorted([c for c in t.columns if c not in order], key=lambda c: -t[c].sum())
t = t[order + sat_cols]
t.to_csv(HERE / 'tabla_cobertura_quinquenios.csv', index=False)
by_year = cat.groupby(['year', 'sat']).apply(lambda d: round(d.geometry.union_all().area / TOT * 100, 2)).unstack(fill_value=0)
with pd.ExcelWriter(HERE / 'tabla_cobertura_quinquenios.xlsx') as xw:
    t.to_excel(xw, sheet_name='Quinquenios', index=False)
    by_year.to_excel(xw, sheet_name='Por anio y sensor (% area)')
    cat.drop(columns='geometry').sort_values('date').to_excel(xw, sheet_name='Catalogo escenas', index=False)
pd.set_option('display.width', 250); print(t.to_string(index=False))
print('versiones usadas:', [f.stem for f in files]); print('escenas unicas:', len(cat))
