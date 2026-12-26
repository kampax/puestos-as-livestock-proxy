"""Rellena los huecos (zonas en blanco) del inventario de Esri: muestrea con grilla densa solo donde
todavia no hay poligono, y si la capa de 1.2 m no devuelve nada prueba las capas mas gruesas.
Repite hasta que la cobertura no mejore. Actualiza esri_highres_footprints.geojson."""
import time, requests, numpy as np, geopandas as gpd, pandas as pd
from shapely.geometry import shape, Point
from shapely.prepared import prep
from pathlib import Path
HERE = Path(__file__).parent
URL = 'https://services.arcgisonline.com/arcgis/rest/services/World_Imagery/MapServer/identify'
aoi = gpd.read_file(HERE.parent / 'Study area' / 'StudyArea_edited.shp').to_crs(4326).geometry.union_all()
g = gpd.read_file(HERE / 'esri_highres_footprints.geojson')
feats = {int(r.oid): r.to_dict() for _, r in g.iterrows()}
s = requests.Session(); s.headers['User-Agent'] = 'research-imagery-inventory'

def ident(p, layer):
    params = dict(geometry=f'{p.x},{p.y}', geometryType='esriGeometryPoint', sr=4326, layers=f'all:{layer}',
                  tolerance=0, mapExtent=f'{p.x-.01},{p.y-.01},{p.x+.01},{p.y+.01}', imageDisplay='800,800,96',
                  returnGeometry='true', maxAllowableOffset=0.001, f='json')
    for _ in range(4):
        try: return s.get(URL, params=params, timeout=60).json().get('results', [])
        except Exception: time.sleep(5)
    return []

for step in [0.02, 0.008, 0.004]:
    gaps = aoi.difference(gpd.GeoSeries([f['geometry'] for f in feats.values()]).union_all()).buffer(-0.0005)
    print(f'paso {step}: hueco {gaps.area / aoi.area * 100:.2f}% del AOI')
    if gaps.is_empty: break
    pg = prep(gaps); minx, miny, maxx, maxy = gaps.bounds
    pts = [Point(x, y) for y in np.arange(miny, maxy, step) for x in np.arange(minx, maxx, step)]
    pts = [p for p in pts if pg.contains(p)]
    print(' ', len(pts), 'puntos'); new = []
    for p in pts:
        if any(n.contains(p) for n in new): continue
        for layer in (11, 12, 13, 14):
            res = ident(p, layer)
            if res: break
        for r in res:
            a = r['attributes']; oid = int(a['OBJECTID'])
            if oid in feats: continue
            geom = shape({'type': 'Polygon', 'coordinates': r['geometry']['rings']}).buffer(0)
            feats[oid] = dict(oid=oid, date=a['SRC_DATE'], res_m=float(a['SRC_RES']), sensor=a['SRC_DESC'],
                              provider=a.get('NICE_DESC'), product=a.get('NICE_NAME'), geometry=geom)
            new.append(geom)
        time.sleep(0.03)
    print('  nuevos poligonos:', len(new))

gdf = gpd.GeoDataFrame(list(feats.values()), crs=4326)
gdf.to_file(HERE / 'esri_highres_footprints.geojson', driver='GeoJSON')
gaps = aoi.difference(gdf.geometry.union_all())
print(len(gdf), 'poligonos; hueco final', round(gaps.area / aoi.area * 100, 3), '%')
print(gdf.groupby(['sensor', 'product']).size())
