# -*- coding: utf-8 -*-
"""
05_random_forest.py - Random Forest models of pastoral infrastructure occurrence
Outputs: Tables S5b-c, Figure S6 and RF_1km/rf_sdm_probability_1km.tif
  * point level (presence/background, 30 m predictors): out-of-bag and random 5-fold CV
  * 1 km cells (occupied + the same number of unoccupied cells): random 5-fold CV and
    5-fold CV withholding whole 50 x 50 km blocks; permutation importance on held-out blocks
Run: python scripts/05_random_forest.py     (about 2 minutes)
"""
from pathlib import Path
import numpy as np, pandas as pd, geopandas as gpd, rasterio as rio, shapely
from sklearn.ensemble import RandomForestClassifier
from sklearn.inspection import permutation_importance
from sklearn.metrics import cohen_kappa_score, confusion_matrix, roc_auc_score, roc_curve
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
TAB, FIG = ROOT / "tables/supplementary", ROOT / "figures/supplementary"
CRS, SEED = 32719, 42
COLS = ["NDVI", "Precipitation", "Cost_distance", "LST", "Slope", "DEM", "NBR", "Vegas"]
LABEL = {"Vegas": "Peatlands"}

study = gpd.read_file(ROOT / "Study area/StudyArea_edited.shp").to_crs(CRS).union_all()
shapely.prepare(study)
pts = gpd.read_file(ROOT / "Puestos Database/Maps_of_corrals_and_cattleRanches_in_the_ArgentinePuna_REVISADO_v2_EPSG32719.shp").to_crs(CRS)
category = pts.category.values
pts = pts[pts.category <= 4].copy()
pts.geometry = pts.representative_point()
pts = pts[shapely.contains(study, pts.geometry)]

# Presences: the second field of system:index is the (hexadecimal) row of the inventory layer.
# Points that version 2 of the layer no longer classifies as corral or dwelling are dropped.
env = pd.read_csv(ROOT / "Environmental_Variables.csv")
row = env["system:index"].str.split("_").str[1].where(env.presence == 1, "0").map(lambda s: int(s, 16))
env = env[(env.presence == 0) | (category[row] <= 4)]
print(f"Points: {(env.presence == 1).sum()} presences + {(env.presence == 0).sum()} background")

# --- 1 km cells -------------------------------------------------------------------------
with rio.open(ROOT / "RF_1km/predictors_1km.tif") as src:   # bands follow COLS
    assert src.crs.to_epsg() == CRS
    tr, prof, X = src.transform, src.profile, src.read().transpose(1, 2, 0)
ii, jj = np.indices(X.shape[:2])
xx, yy = tr * (jj + .5, ii + .5)
valid = shapely.contains_xy(study, xx, yy) & np.isfinite(X).all(2) & (X[:, :, 5] > 0) & (X[:, :, 2] < 1e8)
occ = np.zeros(valid.shape, int)
occ[rio.transform.rowcol(tr, pts.geometry.x, pts.geometry.y)] = 1
rng = np.random.default_rng(SEED)
pres = np.flatnonzero((occ == 1) & valid)
back = rng.choice(np.flatnonzero((occ == 0) & valid), len(pres), replace=False)
idx = np.r_[pres, back]; rng.shuffle(idx)
xg, yg = X.reshape(-1, len(COLS))[idx], occ.ravel()[idx]
blocks = ((xx // 50000) * 1000 + yy // 50000).ravel()[idx]
print(f"1 km cells: {len(pres)} occupied + {len(back)} unoccupied; {len(np.unique(blocks))} blocks")

def model():
    return RandomForestClassifier(n_estimators=500, max_features=2, random_state=SEED, n_jobs=5, oob_score=True)

def metrics(label, y, s):
    p = s >= .5
    tn, fp, fn, tp = confusion_matrix(y, p).ravel()
    se, sp = tp / (tp + fn), tn / (tn + fp)
    return dict(Scheme=label, n=len(y), AUC=roc_auc_score(y, s), Accuracy=(tn + tp) / len(y), Sensitivity=se,
                Specificity=sp, TSS=se + sp - 1, Kappa=cohen_kappa_score(y, p), Threshold=.5)

xp, yp = env[COLS].values, env.presence.values
m = model().fit(xp, yp)
rows = [metrics("Out-of-bag (point level, ntree = 500)", yp, m.oob_decision_function_[:, 1])]
roc, drop = {}, []
for label, x, y, grp in [("Random 5-fold CV (point level)", xp, yp, None),
                         ("Random 5-fold CV (1 km thinned cells)", xg, yg, None),
                         ("Spatial-block 5-fold CV (50 x 50 km blocks)", xg, yg, blocks)]:
    cv = (StratifiedKFold if grp is None else StratifiedGroupKFold)(5, shuffle=True, random_state=SEED)
    s = np.zeros(len(y))
    for a, b in cv.split(x, y, grp):
        m = model().fit(x[a], y[a]); s[b] = m.predict_proba(x[b])[:, 1]
        if grp is not None:
            assert not set(grp[a]) & set(grp[b])
            drop.append(permutation_importance(m, x[b], y[b], n_repeats=3, scoring="roc_auc", random_state=SEED).importances_mean)
    rows.append(metrics(label, y, s)); roc[label] = (*roc_curve(y, s)[:2], rows[-1]["AUC"])
s5b = pd.DataFrame(rows); s5b.to_csv(TAB / "Table_S5b_RF_validation.csv", index=False, float_format="%.6g")
s5c = pd.DataFrame({"Variable": [LABEL.get(c, c) for c in COLS], "Mean_AUC_drop": np.mean(drop, 0), "SD_folds": np.std(drop, 0)})
s5c = s5c.sort_values("Mean_AUC_drop", ascending=False); s5c.to_csv(TAB / "Table_S5c_RF_permutation.csv", index=False, float_format="%.6g")
print(s5b.round(3).to_string()); print(s5c.round(3).to_string())

# --- Projection and Figure S6 -----------------------------------------------------------
m = model().fit(xg, yg)
prob = np.full(occ.shape, -9999, np.float32); prob[valid] = m.predict_proba(X[valid])[:, 1]
prof.update(dtype="float32", count=1, nodata=-9999, compress="deflate")
with rio.open(ROOT / "RF_1km/rf_sdm_probability_1km.tif", "w", **prof) as dst: dst.write(prob, 1)
print(f"Area with predicted probability >= 0.5: {100 * (prob[valid] >= .5).mean():.1f}%")

plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "font.size": 11})
fig = plt.figure(figsize=(11, 7)); ax = fig.add_axes([.07, .2, .36, .566])
for (lab, (fpr, tpr, auc)), c, nm in zip(list(roc.items())[1:], ["#e63946", "#1d3557"], ["Random", "Spatial blocks 50 km"]):
    ax.plot(fpr, tpr, c=c, lw=2, label=f"{nm} (AUC = {auc:.3f})")
ax.plot([0, 1], [0, 1], "--", c=".5", lw=1); ax.legend(frameon=False, loc="lower right", fontsize=10)
ax.set(xlabel="1 – specificity", ylabel="Sensitivity", aspect="equal"); ax.spines[["top", "right"]].set_visible(False)
ax.set_title("a) ROC, 1 km cells", loc="left")
h, w = prob.shape; ext = (tr.c, tr.c + tr.a * w, tr.f + tr.e * h, tr.f)
ax = fig.add_axes([.5, .06, .36, .86])
im = ax.imshow(np.ma.masked_equal(prob, -9999), extent=ext, cmap="magma", vmin=0, vmax=1, interpolation="nearest")
gpd.GeoSeries([study]).boundary.plot(ax=ax, color="k", lw=.8)
b = study.bounds; ax.set_xlim(b[0] - 9e3, b[2] + 9e3); ax.set_ylim(b[1] - 9e3, b[3] + 9e3); ax.set_xticks([]); ax.set_yticks([])
x0, y0 = b[2] - 115000, b[1] + 18000
for i in (0, 1): ax.add_patch(plt.Rectangle((x0 + 5e4 * i, y0), 5e4, 9e3, fc="kw"[i], ec="k"))
ax.text(x0 + 5e4, y0 + 14000, "100 km", ha="center", fontsize=9)
ax.annotate("", xy=(b[0] + 3e4, b[3] - 1e4), xytext=(b[0] + 3e4, b[3] - 7e4), arrowprops=dict(arrowstyle="->", lw=1.5))
ax.text(b[0] + 3e4, b[3] - 6e3, "N", ha="center", va="bottom")
ax.set_title("b) Probability of mapped pastoral infrastructure (RF-SDM, 1 km)", loc="left", fontsize=11)
fig.colorbar(im, cax=fig.add_axes([.88, .35, .018, .25])).set_label("Predicted probability")
for e in ("png", "pdf"): fig.savefig(FIG / f"Figure_S6_RF_SDM_1km.{e}", dpi=300)
