"""Metadatos de versiones historicas del mosaico Esri World Imagery (Esri Wayback).
Uso: python 04_wayback_harvest.py 2025_r12 2025   -> esri_highres_footprints_2025.geojson
     python 04_wayback_harvest.py 2021_r17 2021   -> esri_highres_footprints_2021.geojson
La release se elige del listado https://s3-us-west-2.amazonaws.com/config.maptiles.arcgis.com/waybackconfig.json
(2025_r12 = version publicada el 2025-12-18; 2021_r17 = 2021-12-21, la ultima de cada anio).
Grilla progresivamente mas fina solo donde aun no hay poligono (0.08, 0.02, 0.008, 0.004 grados).
Capas: 6 = nivel 1.2 m; si no responde se prueban 7-9 (mas gruesas)."""
import sys, time, requests, numpy as np, geopandas as gpd
from shapely.geometry import shape, Point
from shapely.prepared import prep
from pathlib import Path
release, tag = sys.argv[1], sys.argv[2]
HERE = Path(__file__).parent
URL = f'https://metadata.maptiles.arcgis.com/arcgis/rest/services/World_Imagery_Metadata_{release}/MapServer/identify'
aoi = gpd.read_file(HERE.parent / 'Study area' / 'StudyArea_edited.shp').to_crs(4326).geometry.union_all()
s = requests.Session(); s.headers['User-Agent'] = 'research-imagery-inventory'
feats = {}

def ident(p, layer):
    params = dict(geometry=f'{p.x},{p.y}', geometryType='esriGeometryPoint', sr=4326, layers=f'all:{layer}',
                  tolerance=0, mapExtent=f'{p.x-.01},{p.y-.01},{p.x+.01},{p.y+.01}', imageDisplay='800,800,96',
                  returnGeometry='true', maxAllowableOffset=0.001, f='json')
    for _ in range(4):
        try: return s.get(URL, params=params, timeout=60).json().get('results', [])
        except Exception: time.sleep(5)
    return []

for step in [0.08, 0.02, 0.008, 0.004]:
    gaps = aoi if not feats else aoi.difference(gpd.GeoSeries([f['geometry'] for f in feats.values()]).union_all()).buffer(-0.0005)
    print(f'paso {step}: hueco {gaps.area / aoi.area * 100:.2f}%', flush=True)
    if gaps.is_empty: break
    pg = prep(gaps); minx, miny, maxx, maxy = gaps.bounds
    pts = [p for p in (Point(x, y) for y in np.arange(miny, maxy, step) for x in np.arange(minx, maxx, step)) if pg.contains(p)]
    new = []
    for p in pts:
        if any(n.contains(p) for n in new): continue
        for layer in (6, 7, 8, 9):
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
    print(f'  {len(pts)} puntos, {len(new)} poligonos nuevos', flush=True)

gdf = gpd.GeoDataFrame(list(feats.values()), crs=4326)
gdf.to_file(HERE / f'esri_highres_footprints_{tag}.geojson', driver='GeoJSON')
print(len(gdf), 'poligonos; hueco final', round(aoi.difference(gdf.geometry.union_all()).area / aoi.area * 100, 3), '%')
print(gdf.groupby('sensor').size(), gdf.date.min(), gdf.date.max())
