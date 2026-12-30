# -*- coding: utf-8 -*-
"""
07_senasa_validation.py - Independent evaluation with SENASA-RENSPA camelid records (2016)
Outputs: Tables S3a-b and an exploratory proximity/scale figure.

The source spreadsheet contains personal data (names and tax IDs) and is NOT distributed.
Request it from SENASA and point the script to it:
    SENASA_XLSX=/path/to/file.xlsx python scripts/07_senasa_validation.py
Names and tax IDs are dropped on load; only aggregated metrics are written.
"""
import os, sys, warnings
import numpy as np, pandas as pd, geopandas as gpd
import rasterio
from rasterio.vrt import WarpedVRT
from rasterio.enums import Resampling
from shapely.geometry import box
import shapely
from scipy import stats
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import time
T0=time.time()
def tick(m): print(f"[{time.time()-T0:6.0f}s] {m}", flush=True)

warnings.filterwarnings("ignore")
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = BASE
OUT = os.path.join(BASE, "tables", "supplementary")
FIG = os.path.join(BASE, "exploratory", "figures"); os.makedirs(FIG, exist_ok=True)
RNG = np.random.default_rng(2016)
CRS = 32719

# ---------------------------------------------------------------- datos
xls = os.environ.get("SENASA_XLSX")
if not xls: sys.exit("Set SENASA_XLSX to the restricted SENASA-RENSPA spreadsheet (see header).")
raw = pd.read_excel(xls, header=None)
hrow = raw.index[raw.apply(lambda r: r.astype(str).str.strip().eq("TITULAR").any(), axis=1)][0]
hdr = [str(h).strip() if pd.notna(h) else None for h in raw.loc[hrow].tolist()]
s = raw.loc[hrow + 1:].copy(); s.columns = hdr
s = s.loc[:, [c for c in s.columns if isinstance(c, str)]]
s = s.drop(columns=["TITULAR", "CUIT"])  # privacidad
for c in ["Latitud", "Longitud", "Total Camélidos", "Guanaco Hembra", "Guanaco Macho"]:
    s[c] = pd.to_numeric(s[c], errors="coerce")
s = s.dropna(subset=["Latitud", "Longitud"])
s["guanacos"] = s["Guanaco Hembra"].fillna(0) + s["Guanaco Macho"].fillna(0)
s["llamas"] = s["Total Camélidos"].fillna(0) - s["guanacos"]
sg = gpd.GeoDataFrame(s, geometry=gpd.points_from_xy(s.Longitud, s.Latitud), crs=4326).to_crs(CRS)

study = gpd.read_file(os.path.join(ROOT, "Study area/StudyArea_edited.shp")).to_crs(CRS)
study_geom = study.union_all()
sg = sg[sg.within(study_geom)].copy()
sg["xy"] = sg.geometry.x.round(1).astype(str) + "_" + sg.geometry.y.round(1).astype(str)

pu = gpd.read_file(os.path.join(ROOT, "Puestos Database/Maps_of_corrals_and_cattleRanches_in_the_ArgentinePuna_REVISADO_v2_EPSG32719.shp")).to_crs(CRS)
pu = pu[~pu.geometry.is_empty & pu.geometry.notna()].copy()
pu["geometry"] = pu.geometry.representative_point()
pu["category"] = pd.to_numeric(pu["category"], errors="coerce")
pz = pu[pu.category.isin([1, 2, 3, 4])].copy()
act = pz[pz.category.isin([1, 3])]
dwell = pz[pz.category.isin([3, 4])]
sett = pu[pu.category.isin([5, 6])]

subw = gpd.read_file(os.path.join(ROOT, "Subwatersheds/Subcuencas_Puna_Argentina_32719.shp")).to_crs(CRS)
dept = gpd.read_file(os.path.join(ROOT, "Departaments/departamentos_puna_32719.shp"))
dept = dept.set_crs(4326, allow_override=True).to_crs(CRS)
dept = gpd.overlay(dept[["FNA", "geometry"]], study[["geometry"]], how="intersection")
dept = dept.dissolve("FNA").reset_index()
radios = gpd.read_file(os.path.join(ROOT, "Census radios/radio_32719.geojson")).to_crs(CRS)

summary = {}
summary["renspa_records"] = int(len(sg)); summary["camelids"] = float(sg["Total Camélidos"].sum())
summary["llamas"] = float(sg.llamas.sum()); summary["guanacos"] = float(sg.guanacos.sum())
summary["unique_xy"] = int(sg.xy.nunique()); summary["establishments"] = int(sg["ID. ESTABLECIMIENTO"].nunique())
summary["puestos_n"] = int(len(pz)); summary["settlements_n"] = int(len(sett))
prov = sg.groupby("PROVINCIA").agg(records=("llamas", "size"), camelids=("Total Camélidos", "sum"), xy=("xy", "nunique"))

# Sitios únicos (agregados) -> única unidad que se analiza espacialmente
sites = sg.groupby("xy").agg(records=("llamas", "size"), llamas=("llamas", "sum"),
                             camelids=("Total Camélidos", "sum"), prov=("PROVINCIA", "first"),
                             geometry=("geometry", "first")).reset_index()
sites = gpd.GeoDataFrame(sites, geometry="geometry", crs=CRS)

def nn_dist(src, ref):
    t = cKDTree(np.c_[ref.geometry.x, ref.geometry.y])
    d, _ = t.query(np.c_[src.geometry.x, src.geometry.y]); return d / 1000

sites["d_puesto"] = nn_dist(sites, pz)
sites["d_activo"] = nn_dist(sites, act)
sites["d_vivienda"] = nn_dist(sites, dwell)
sites["d_poblado"] = nn_dist(sites, sett)

tick("(1) hipótesis")
# ---------------------------------------------------------------- (1) hipótesis de nodos de vacunación
# Los sitios con muchos registros (nodos) deberían coincidir con poblados mapeados (cat. 5-6)
sites["clase"] = pd.cut(sites.records, [0, 1, 5, 20, 1e9], labels=["1", "2–5", "6–20", ">20"])
hub = sites.groupby("clase").agg(sitios=("records", "size"), registros=("records", "sum"),
                                 llamas=("llamas", "sum"),
                                 d_poblado_med=("d_poblado", "median"),
                                 pct_poblado_2km=("d_poblado", lambda x: 100 * np.mean(x <= 2)),
                                 d_puesto_med=("d_puesto", "median"))
hub["pct_llamas"] = 100 * hub.llamas / hub.llamas.sum()
rho_hub = stats.spearmanr(sites.records, sites.d_poblado)
summary["hub_spearman_records_vs_dsettlement"] = [float(rho_hub.correlation), float(rho_hub.pvalue)]
summary["pct_records_within2km_settlement"] = float(100 * sites.loc[sites.d_poblado <= 2, "records"].sum() / sites.records.sum())
summary["pct_llamas_within2km_settlement"] = float(100 * sites.loc[sites.d_poblado <= 2, "llamas"].sum() / sites.llamas.sum())
summary["pct_sites_within2km_settlement"] = float(100 * np.mean(sites.d_poblado <= 2))
# por provincia
hubp = sites.groupby("prov").apply(lambda g: pd.Series({
    "sitios": len(g), "registros": g.records.sum(), "registros_por_sitio": g.records.sum() / len(g),
    "pct_llamas_en_sitios_>20reg": 100 * g.loc[g.records > 20, "llamas"].sum() / g.llamas.sum(),
    "pct_llamas_<=2km_poblado": 100 * g.loc[g.d_poblado <= 2, "llamas"].sum() / g.llamas.sum()}))

tick("(2) nulos")
# ---------------------------------------------------------------- (2) nulos espaciales
def random_in(geom, n):
    minx, miny, maxx, maxy = geom.bounds; pts = []
    while len(pts) < n:
        xs = RNG.uniform(minx, maxx, n * 3); ys = RNG.uniform(miny, maxy, n * 3)
        g = gpd.GeoSeries(gpd.points_from_xy(xs, ys), crs=CRS)
        pts.extend(g[g.within(geom)].tolist())
    return gpd.GeoDataFrame(geometry=pts[:n], crs=CRS)

null_u = random_in(study_geom, 5000)
# nulo estratificado: mismo nº de puntos por subcuenca que sitios RENSPA (x10)
sj = gpd.sjoin(sites, subw[["OBJECTID", "geometry"]], predicate="within")
strat = []
for oid, k in sj.groupby("OBJECTID").size().items():
    strat.append(random_in(subw.loc[subw.OBJECTID == oid].geometry.iloc[0], int(k) * 10))
null_s = pd.concat(strat, ignore_index=True)
# nulo "centrado en poblados": puntos a 0–2 km de poblados mapeados (desplazados al azar)
k = len(sites) * 5
base = sett.sample(k, replace=True, random_state=1)
ang = RNG.uniform(0, 2 * np.pi, k); r = np.sqrt(RNG.uniform(0, 1, k)) * 2000
null_v = gpd.GeoDataFrame(geometry=gpd.points_from_xy(base.geometry.x.values + r * np.cos(ang),
                                                      base.geometry.y.values + r * np.sin(ang)), crs=CRS)

rows = []
for name, g, w in [("RENSPA (unique sites)", sites, None), ("RENSPA (llama-weighted)", sites, sites.llamas.values),
                   ("Null: uniform in Puna", null_u, None), ("Null: stratified by sub-watershed", null_s, None),
                   ("Null: <= 2 km from mapped settlements", null_v, None)]:
    d = nn_dist(g, pz)
    if w is None:
        q = np.percentile(d, [50, 90, 95]); p25 = 100 * np.mean(d <= 2.5); p1 = 100 * np.mean(d <= 1)
    else:
        o = np.argsort(d); cw = np.cumsum(w[o]) / w.sum()
        q = [d[o][np.searchsorted(cw, x)] for x in (.5, .9, .95)]
        p25 = 100 * w[d <= 2.5].sum() / w.sum(); p1 = 100 * w[d <= 1].sum() / w.sum()
    rows.append(dict(conjunto=name, n=len(g), mediana_km=q[0], media_km=float(np.mean(d)), max_km=float(np.max(d)), p90_km=q[1], p95_km=q[2],
                     pct_le_1km=p1, pct_le_2_5km=p25))
    if name == "Null: stratified by sub-watershed": d_strat = d
    if name == "Null: uniform in Puna": d_unif = d
dist_tab = pd.DataFrame(rows); dist_tab.to_csv(os.path.join(OUT, "Table_S3a_SENASA_distances.csv"), index=False)
summary["MW_vs_stratified_p"] = float(stats.mannwhitneyu(sites.d_puesto, d_strat, alternative="less").pvalue)
summary["MW_vs_uniform_p"] = float(stats.mannwhitneyu(sites.d_puesto, d_unif, alternative="less").pvalue)

tick("utilidades de grilla")
# ---------------------------------------------------------------- utilidades de grilla
def make_grid(size, dx=0, dy=0):
    minx, miny, maxx, maxy = study_geom.bounds
    xs = np.arange(minx - size + dx, maxx + size, size); ys = np.arange(miny - size + dy, maxy + size, size)
    X, Y = np.meshgrid(xs, ys); X = X.ravel(); Y = Y.ravel()
    cells = shapely.box(X, Y, X + size, Y + size)
    shapely.prepare(study_geom)
    keep = shapely.intersects(study_geom, cells); cells = cells[keep]
    inside = shapely.contains_properly(study_geom, cells)
    geoms = cells.copy()
    geoms[~inside] = shapely.intersection(cells[~inside], study_geom)
    g = gpd.GeoDataFrame(geometry=geoms, crs=CRS)
    g = g[~g.is_empty].copy()
    def _poly(x):
        if x.geom_type in ("Polygon", "MultiPolygon"): return x
        parts = [p for p in shapely.get_parts(x) if p.geom_type in ("Polygon", "MultiPolygon")]
        return shapely.union_all(parts) if parts else None
    g["geometry"] = g.geometry.apply(_poly); g = g[g.geometry.notna() & ~g.is_empty].copy()
    g["cid"] = np.arange(len(g)); g["area_km2"] = g.area / 1e6
    return g.reset_index(drop=True)

def count_in(units, pts, col=None, key="cid"):
    j = gpd.sjoin(pts, units[[key, "geometry"]], predicate="within")
    return (j.groupby(key)[col].sum() if col else j.groupby(key).size()).reindex(units[key]).fillna(0).values

tick("(4) sensibilidad")
# ---------------------------------------------------------------- (4) sensibilidad de escala (densidades, 4 orígenes)
scale_rows = []
for size_km in [1, 2, 3, 5, 10, 15, 25, 40, 50]:
    size = size_km * 1000
    offs = [(0, 0)] if size_km <= 3 else [(0, 0), (size / 2, 0), (0, size / 2), (size / 2, size / 2)]
    tick(f"escala {size_km}")
    for (dx, dy) in offs:
        g = make_grid(size, dx, dy)
        g = g[g.area_km2 >= 0.25 * size_km ** 2].reset_index(drop=True); g["cid"] = np.arange(len(g))
        g["np"] = count_in(g, pz); g["ll"] = count_in(g, sites, "llamas")
        g["nrec"] = count_in(g, sites)
        pos = g[g.nrec > 0]
        cov_cells = 100 * np.mean(pos.np > 0); cov_ll = 100 * pos.loc[pos.np > 0, "ll"].sum() / pos.ll.sum()
        # nulo estratificado: % puntos nulos cuya celda tiene puestos
        jn = gpd.sjoin(null_s, g[["cid", "geometry"]], predicate="within")
        cov_null = 100 * np.mean(g.set_index("cid").loc[jn.cid, "np"].values > 0)
        dens_p = g.np / g.area_km2; dens_l = g.ll / g.area_km2
        r2_all = stats.pearsonr(dens_p, dens_l)[0] ** 2
        rho_all = stats.spearmanr(dens_p, dens_l).correlation
        # Jujuy: celdas cuyo centroide cae en provincia Jujuy (aprox. por y > 7.35e6 y x > 6.5e5 no es robusto) -> usar sitios
        scale_rows.append(dict(celda_km=size_km, dx=dx, dy=dy, n_celdas=len(g), celdas_renspa=len(pos),
                               cobertura_celdas=cov_cells, cobertura_llamas=cov_ll, cobertura_nulo=cov_null,
                               R2_densidad=r2_all, rho_densidad=rho_all,
                               R2_log=stats.pearsonr(np.log1p(dens_p), np.log1p(dens_l))[0] ** 2))
scale = pd.DataFrame(scale_rows)
scale_sum = scale.groupby("celda_km").agg(["mean", "min", "max"])
s3b = scale.groupby("celda_km").agg(
    pct_llamas_in_occupied_cells=("cobertura_llamas", "mean"), pct_null_in_occupied_cells=("cobertura_nulo", "mean"),
    R2_density_mean=("R2_densidad", "mean"), R2_density_min=("R2_densidad", "min"), R2_density_max=("R2_densidad", "max"),
    spearman_rho=("rho_densidad", "mean"))
s3b.to_csv(os.path.join(OUT, "Table_S3b_SENASA_cell_size.csv"))

tick("subcuencas (reproducción")
# ---------------------------------------------------------------- subcuencas (reproducción + robustez)
subw["area_km2"] = subw.area / 1e6; subw["cid"] = subw.OBJECTID
subw["np"] = count_in(subw, pz); subw["ll"] = count_in(subw, sites, "llamas"); subw["nrec"] = count_in(subw, sites)
def r2(x, y): return stats.pearsonr(x, y)[0] ** 2
sw = {}
sw["counts_R2"] = r2(subw.np, subw.ll); sw["dens_R2"] = r2(subw.np / subw.area_km2, subw.ll / subw.area_km2)
sw["dens_rho"] = stats.spearmanr(subw.np / subw.area_km2, subw.ll / subw.area_km2).correlation
sw["dens_log_R2"] = r2(np.log1p(subw.np / subw.area_km2), np.log1p(subw.ll / subw.area_km2))
pos = subw[subw.nrec > 0]
sw["n_pos"] = len(pos); sw["dens_R2_pos"] = r2(pos.np / pos.area_km2, pos.ll / pos.area_km2)
sw["dens_rho_pos"] = stats.spearmanr(pos.np / pos.area_km2, pos.ll / pos.area_km2).correlation
# leave-one-out en densidad (todas)
x = (subw.np / subw.area_km2).values; y = (subw.ll / subw.area_km2).values
loo = [r2(np.delete(x, i), np.delete(y, i)) for i in range(len(x))]
sw["dens_R2_LOO_min"] = float(np.min(loo)); sw["dens_R2_LOO_max"] = float(np.max(loo))
# Cook's distance aproximado: subcuenca más influyente
sw["most_influential"] = subw.iloc[int(np.argmin(loo))]["Subcca"]
summary["subwatersheds"] = sw

tick("figuras")
# ---------------------------------------------------------------- figuras
plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans", "axes.spines.top": False})
COL = {"puestos": "#1b6e3c", "puestos_activos": "#5aae61", "gld": "#c46b1a", "poblacion": "#6a51a3", "area": "#8c8c8c", "rf": "#2b8cbe"}
LAB = {"puestos": "Mapped infrastructure (all)", "puestos_activos": "Mapped infrastructure (active)", "gld": "GLD-1km sheep+goats",
       "poblacion": "Census population 2022", "area": "Area (uniform)", "rf": "RF suitability (1 km)"}

# ---- Figura 3: proximidad frente a nulos + sensibilidad de escala
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for name, g, c, ls in [("RENSPA sites (n = 560)", sites, "#1b6e3c", "-"),
                       ("Null: ≤ 2 km of mapped settlements", null_v, "#6a51a3", "-."),
                       ("Null: stratified by sub-watershed", null_s, "#c46b1a", "--"),
                       ("Null: uniform within the Puna", null_u, "#8c8c8c", ":")]:
    d = np.sort(nn_dist(g, pz)); ax[0].plot(d, np.arange(1, len(d) + 1) / len(d) * 100, c=c, ls=ls, lw=1.8,
                                            label=f"{name}; median = {np.median(d):.2f} km")
ax[0].set_xscale("log"); ax[0].set_xlim(0.01, 200); ax[0].axvline(2.5, c="k", lw=.6, ls=":")
ax[0].text(2.7, 3, "2.5 km", fontsize=7)
ax[0].set_xlabel("Distance to nearest mapped pastoral structure (km, log scale)"); ax[0].set_ylabel("Cumulative % of points")
ax[0].legend(frameon=True, framealpha=.9, fontsize=7, loc="lower right"); ax[0].set_title("a) Proximity vs. null models", loc="left")
ss = scale.groupby("celda_km").agg(covl=("cobertura_llamas", "mean"), covn=("cobertura_nulo", "mean"),
                                   r2=("R2_densidad", "mean"), r2lo=("R2_densidad", "min"), r2hi=("R2_densidad", "max"),
                                   rho=("rho_densidad", "mean"))
x_ = np.arange(len(ss)); lbl = [str(v) for v in ss.index.values]
ax[1].plot(x_, ss.covl, "o-", c="#1b6e3c", label="% RENSPA llamas in cells with mapped features")
ax[1].plot(x_, ss.covn, "o--", c="#c46b1a", label="% null points (stratified) in cells with mapped features")
ax[1].fill_between(x_, ss.covn, ss.covl, color="#1b6e3c", alpha=.08)
ax[1].set_xticks(x_); ax[1].set_xticklabels(lbl)
ax[1].set_ylabel("Spatial coincidence (%)"); ax[1].set_xlabel("Cell size (km)"); ax[1].set_ylim(0, 105)
b2 = ax[1].twinx(); b2.spines["top"].set_visible(False)
b2.fill_between(x_, ss.r2lo, ss.r2hi, color="#2b8cbe", alpha=.25)
b2.plot(x_, ss.r2, "s-", c="#2b8cbe", label="Density R² (mean of 4 grid origins; band = range)")
b2.plot(x_, ss.rho, "^:", c="#08519c", label="Spearman ρ (densities)")
b2.set_ylim(0, 1.05); b2.set_ylabel("R² / ρ (densities, clipped cells)")
h1, l1 = ax[1].get_legend_handles_labels(); h2, l2 = b2.get_legend_handles_labels()
ax[1].legend(h1 + h2, l1 + l2, frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
ax[1].set_title("b) Sensitivity to cell size", loc="left")
plt.tight_layout(); plt.savefig(os.path.join(FIG, "SENASA_proximity_scale.png"), dpi=300); plt.close()

