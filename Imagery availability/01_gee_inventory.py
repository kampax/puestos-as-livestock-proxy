"""Inventario de imagenes disponibles en Google Earth Engine sobre el area de estudio (Puna).
Por tesela (Landsat WRS-2 path/row, Sentinel-2 MGRS): n de escenas, n con nubes <20 %, primera y ultima fecha.
Salida: gee_tiles.geojson, gee_yearly.csv
"""
import os
import ee, json, geopandas as gpd, pandas as pd
from pathlib import Path

ee.Initialize(project=os.environ['EE_PROJECT'])  # your own Earth Engine project
HERE = Path(__file__).parent
aoi_gdf = gpd.read_file(HERE.parent / 'Study area' / 'StudyArea_edited.shp').to_crs(4326)
aoi = ee.Geometry(json.loads(aoi_gdf.geometry.union_all().simplify(0.01).to_json() if hasattr(aoi_gdf.geometry.union_all(),'to_json') else gpd.GeoSeries([aoi_gdf.geometry.union_all().simplify(0.01)]).to_json())['features'][0]['geometry'])

COLS = {
    'Landsat 4 TM':  ('LANDSAT/LT04/C02/T1_L2', 'landsat'),
    'Landsat 5 TM':  ('LANDSAT/LT05/C02/T1_L2', 'landsat'),
    'Landsat 7 ETM+':('LANDSAT/LE07/C02/T1_L2', 'landsat'),
    'Landsat 8 OLI': ('LANDSAT/LC08/C02/T1_L2', 'landsat'),
    'Landsat 9 OLI-2':('LANDSAT/LC09/C02/T1_L2', 'landsat'),
    'Sentinel-2 MSI':('COPERNICUS/S2_SR_HARMONIZED', 's2'),
}

def prep(ic, kind):
    if kind == 'landsat':
        return ic.map(lambda i: i.set({
            'tile': ee.String(ee.Number(i.get('WRS_PATH')).format('%03d')).cat('/').cat(ee.Number(i.get('WRS_ROW')).format('%03d')),
            'cc': i.get('CLOUD_COVER'), 'year': i.date().get('year')}))
    return ic.map(lambda i: i.set({'tile': i.get('MGRS_TILE'),
            'cc': i.get('CLOUDY_PIXEL_PERCENTAGE'), 'year': i.date().get('year')}))

tile_rows, year_rows, geoms = [], [], {}
for name, (cid, kind) in COLS.items():
    ic = prep(ee.ImageCollection(cid).filterBounds(aoi), kind)
    stats = ic.reduceColumns(
        ee.Reducer.min().combine(ee.Reducer.max(), sharedInputs=True).combine(ee.Reducer.count(), sharedInputs=True)
          .group(groupField=1, groupName='tile'), ['system:time_start', 'tile']).get('groups').getInfo()
    clear = ic.filter(ee.Filter.lt('cc', 20)).reduceColumns(
        ee.Reducer.count().group(groupField=1, groupName='tile'), ['system:time_start', 'tile']).get('groups').getInfo()
    clear = {g['tile']: g['count'] for g in clear}
    yrs = ic.reduceColumns(ee.Reducer.count().group(groupField=1, groupName='year'), ['system:time_start', 'year']).get('groups').getInfo()
    for y in yrs: year_rows.append({'sensor': name, 'year': int(y['year']), 'n': y['count']})
    # huella de cada tesela: union de la geometria de 1 imagen por tesela
    fp = ic.distinct('tile').map(lambda i: ee.Feature(i.geometry(), {'tile': i.get('tile')})).getInfo()['features']
    for f in fp: geoms[(kind, f['properties']['tile'])] = f['geometry']
    for g in stats:
        tile_rows.append({'sensor': name, 'family': kind, 'tile': g['tile'], 'n': g['count'],
                          'n_clear20': clear.get(g['tile'], 0),
                          'first': pd.to_datetime(g['min'], unit='ms').date().isoformat(),
                          'last': pd.to_datetime(g['max'], unit='ms').date().isoformat()})
    print(name, len(stats), 'teselas', sum(g['count'] for g in stats), 'escenas')

from shapely.geometry import shape
df = pd.DataFrame(tile_rows)
df['geometry'] = [shape(geoms[(f, t)]) for f, t in zip(df.family, df.tile)]
gdf = gpd.GeoDataFrame(df, crs=4326)
gdf.to_file(HERE / 'gee_tiles.geojson', driver='GeoJSON')
df.drop(columns='geometry').to_csv(HERE / 'gee_tiles.csv', index=False)
pd.DataFrame(year_rows).to_csv(HERE / 'gee_yearly.csv', index=False)

# Alta resolucion en GEE: chequeo de Planet NICFI (unico mosaico de alta res. de acceso general)
try:
    n = ee.ImageCollection('projects/planet-nicfi/assets/basemaps/americas').filterBounds(aoi).size().getInfo()
    print('Planet NICFI sobre el AOI:', n)
except Exception as e:
    print('Planet NICFI: sin acceso ->', str(e)[:150])
