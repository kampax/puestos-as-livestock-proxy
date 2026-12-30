"""Población rural dispersa (radios <=500 hab.) vs. estructuras pastoriles por departamento.
Réplica a escala departamental del análisis por subcuenca (script R, sección 2).
Run: python -X utf8 exploratory/population_departments.py
"""
import geopandas as gpd, pandas as pd, numpy as np
from scipy import stats
import statsmodels.api as sm
from pathlib import Path

B = Path(__file__).resolve().parents[1]; OUT = B/'exploratory/tables/population_departments'; OUT.mkdir(parents=True, exist_ok=True)
CRS = 32719
rad = gpd.read_file(B/'Census radios/join_todos.shp').to_crs(CRS)
dep = gpd.read_file(B/'Departaments/departamentos_puna_32719.shp').to_crs(CRS)[['FNA','geometry']]
sub = gpd.read_file(B/'Subwatersheds/Subcuencas_Puna_Argentina_32719.shp').to_crs(CRS)
pts = gpd.read_file(B/'Puestos Database/Maps_of_corrals_and_cattleRanches_in_the_ArgentinePuna_REVISADO_v2_EPSG32719.shp').to_crs(CRS)
pts = pts[pts.category < 5]
puna = sub.union_all()
dep_puna = dep.copy(); dep_puna['geometry'] = dep.geometry.intersection(puna)
dep_puna = dep_puna[dep_puna.area > 1e6]
dep_puna['area_puna_km2'] = dep_puna.area/1e6
dep_puna['area_total_km2'] = dep.set_index('FNA').loc[dep_puna.FNA].area.values/1e6

def fit(df, y, x, label):
    d = df[[x, y]].dropna()
    r, p = stats.pearsonr(d[x], d[y]); rho, prho = stats.spearmanr(d[x], d[y])
    m = sm.OLS(d[y], sm.add_constant(d[x])).fit()
    return dict(analisis=label, n=len(d), pearson_r=r, R2=r**2, p=p, spearman_rho=rho, p_spearman=prho,
                pendiente=m.params[x], intercepto=m.params['const'])

def assign(units, key, rural, how):
    if how == 'centroide':
        c = rural.copy(); c['geometry'] = rural.centroid
        j = gpd.sjoin(c, units[[key,'geometry']], predicate='within')
        return j.groupby(key).P_TOTAL.sum()
    r = rural[['P_TOTAL','geometry']].copy(); r['a0'] = r.area
    ov = gpd.overlay(r, units[[key,'geometry']], how='intersection')
    ov['pob'] = ov.P_TOTAL*ov.area/ov.a0
    return ov.groupby(key).pob.sum()

def tabla(units, key, area_col, rural, how):
    t = units[[key, area_col]].set_index(key).copy()
    t['n_estructuras'] = gpd.sjoin(pts[['geometry']], units[[key,'geometry']], predicate='within').groupby(key).size()
    t['pob_rural'] = assign(units, key, rural, how)
    t = t.fillna(0)
    t['dens_estr'] = t.n_estructuras/t[area_col]; t['dens_pob'] = t.pob_rural/t[area_col]
    return t

res = []
for umbral in [500, 1000, 2000]:
    rural = rad[rad.P_TOTAL <= umbral]
    for how in ['centroide', 'area']:
        # control: subcuencas (debe reproducir R2 conocidos: 0,83 conteos / 0,67 densidad con centroide)
        s = sub.copy(); s['area_km2'] = s.area/1e6
        ts = tabla(s, 'Subcca', 'area_km2', rural, how)
        res.append({**fit(ts,'pob_rural','n_estructuras','subcuenca-conteos'), 'umbral':umbral,'asignacion':how})
        res.append({**fit(ts,'dens_pob','dens_estr','subcuenca-densidades'), 'umbral':umbral,'asignacion':how})
        td = tabla(dep_puna, 'FNA', 'area_puna_km2', rural, how)
        td = td.join(dep_puna.set_index('FNA')[['area_total_km2']])
        if umbral == 500: td.round(2).to_csv(OUT/f'departamentos_{how}.csv')
        for nombre, sel in [('todos', td), ('con poblacion>0', td[td.pob_rural > 0]),
                            ('>=50% en Puna', td[td.area_puna_km2/td.area_total_km2 >= .5])]:
            res.append({**fit(sel,'pob_rural','n_estructuras',f'departamento-conteos [{nombre}]'),'umbral':umbral,'asignacion':how})
            res.append({**fit(sel,'dens_pob','dens_estr',f'departamento-densidades [{nombre}]'),'umbral':umbral,'asignacion':how})
        if umbral == 500 and how == 'centroide':
            d = td[td.pob_rural > 0]
            m = sm.OLS(d.pob_rural, sm.add_constant(d[['n_estructuras','area_puna_km2']])).fit()
            print('Múltiple conteos ~ estructuras + área (centroide, <=500):'); print(m.summary2().tables[1].round(4)); print('R2', round(m.rsquared,3))
            infl = sm.OLS(d.pob_rural, sm.add_constant(d.n_estructuras)).fit().get_influence()
            print('Cook D max:', d.index[np.argmax(infl.cooks_distance[0])], round(infl.cooks_distance[0].max(),2))
            loo = []
            for k in d.index:
                dd = d.drop(k); loo.append((k, stats.pearsonr(dd.n_estructuras, dd.pob_rural)[0]))
            print('r omitiendo uno (min, max):', min(loo,key=lambda z:z[1]), max(loo,key=lambda z:z[1]))
r = pd.DataFrame(res)[['umbral','asignacion','analisis','n','pearson_r','R2','p','spearman_rho','p_spearman','pendiente','intercepto']]
r.to_csv(OUT/'correlaciones.csv', index=False, float_format='%.4g')
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 200)
print(r.round(3).to_string(index=False))
print(pd.read_csv(OUT/'departamentos_centroide.csv').to_string(index=False))
