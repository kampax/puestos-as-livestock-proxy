"""Metadatos de la imagen de alta resolucion (Esri World Imagery: Maxar/Vantor WorldView, GeoEye, QuickBird, Airbus...)
sobre el area de estudio. Google Earth no publica sus metadatos, Esri si (servicio publico World_Imagery, capa 11 = nivel 1.2 m).
Muestrea una grilla y recupera cada poligono de adquisicion una sola vez (sensor, fecha, resolucion).
Salida: esri_highres_footprints.geojson
"""
import json, time, requests, numpy as np, geopandas as gpd
from shapely.geometry import shape, Point
from shapely.prepared import prep
from pathlib import Path

HERE = Path(__file__).parent
URL = 'https://services.arcgisonline.com/arcgis/rest/services/World_Imagery/MapServer/identify'
aoi = gpd.read_file(HERE.parent / 'Study area' / 'StudyArea_edited.shp').to_crs(4326).geometry.union_all()
paoi = prep(aoi)
STEP = 0.08  # grados (~8-9 km); los poligonos de Esri suelen medir decenas a cientos de km2
minx, miny, maxx, maxy = aoi.bounds
pts = [Point(x, y) for y in np.arange(miny, maxy, STEP) for x in np.arange(minx, maxx, STEP)]
pts = [p for p in pts if paoi.contains(p)]
print(len(pts), 'puntos')

feats, covered = {}, []
s = requests.Session(); s.headers['User-Agent'] = 'research-imagery-inventory'
for k, p in enumerate(pts):
    if any(g.contains(p) for g in covered[-400:]) or any(g.contains(p) for g in covered):
        continue
    params = dict(geometry=f'{p.x},{p.y}', geometryType='esriGeometryPoint', sr=4326, layers='all:11',
                  tolerance=0, mapExtent=f'{p.x-.01},{p.y-.01},{p.x+.01},{p.y+.01}', imageDisplay='800,800,96',
                  returnGeometry='true', maxAllowableOffset=0.002, f='json')
    for attempt in range(4):
        try:
            r = s.get(URL, params=params, timeout=60).json(); break
        except Exception:
            time.sleep(5)
    else:
        continue
    for res in r.get('results', []):
        a = res['attributes']; oid = a['OBJECTID']
        if oid in feats: continue
        g = shape({'type': 'Polygon', 'coordinates': res['geometry']['rings']}).buffer(0)
        feats[oid] = dict(oid=oid, date=a['SRC_DATE'], res_m=float(a['SRC_RES']), sensor=a['SRC_DESC'],
                          provider=a.get('NICE_DESC'), product=a.get('NICE_NAME'), geometry=g)
        covered.append(g)
    if k % 200 == 0: print(k, len(feats))
    time.sleep(0.05)

gdf = gpd.GeoDataFrame(list(feats.values()), crs=4326)
gdf.to_file(HERE / 'esri_highres_footprints.geojson', driver='GeoJSON')
print(len(gdf), 'poligonos'); print(gdf.groupby('sensor').size()); print(gdf.date.min(), gdf.date.max())
