# -*- coding: utf-8 -*-
"""09_imagery_figure.py — Tabla S1 y Figura S2: disponibilidad de imágenes submétricas (≤ 1 m)
en el área de estudio por quinquenio y sensor. Fuente: Imagery availability/
tabla_cobertura_quinquenios.csv (generada por Imagery availability/05_coverage_table.py)."""
import os, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
B = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
t = pd.read_csv(os.path.join(B, "Imagery availability", "tabla_cobertura_quinquenios.csv"))
t = t.rename(columns={"Periodo": "Period", "Escenas": "Scenes", "Cobertura del periodo (%)": "Period coverage (%)",
                      "Cobertura acumulada (%)": "Cumulative coverage (%)"})
t["Period"] = t["Period"].str.replace("presente", "present")
t.to_csv(os.path.join(B, "tables", "supplementary", "Table_S1_imagery_coverage.csv"), index=False)
sens = [c for c in t.columns if c.endswith("(%)") and "coverage" not in c]
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.2)); x = np.arange(len(t))
ax[0].bar(x, t["Period coverage (%)"], 0.6, color="#457b9d", label="Coverage within period (%)")
ax[0].plot(x, t["Cumulative coverage (%)"], "o-", c="#e63946", lw=2, label="Cumulative coverage (%)")
for i, r in t.iterrows():
    ax[0].text(i, r["Period coverage (%)"] / 2, f'{r["Period coverage (%)"]:.1f}%\n({r["Scenes"]})', ha="center", va="center",
               fontsize=7.5, color="white" if r["Period coverage (%)"] > 15 else "black")
ax[0].set_xticks(x); ax[0].set_xticklabels(t.Period, rotation=15); ax[0].set_ylim(0, 112)
ax[0].set_ylabel("Study area covered (%)"); ax[0].legend(frameon=False, loc="upper left", fontsize=8)
ax[0].set_title("a) Sub-metre (≤ 1 m) imagery by 5-year period (scenes)", loc="left")
for c in sens:
    if t[c].max() > 0.5: ax[1].plot(x, t[c], "o-", lw=1.6, label=c.replace(" (%)", ""))
ax[1].set_xticks(x); ax[1].set_xticklabels(t.Period, rotation=15); ax[1].set_ylabel("Study area covered by sensor (%)")
ax[1].legend(frameon=False, fontsize=7.5, ncol=2); ax[1].set_title("b) Sensor composition of the archive", loc="left")
plt.tight_layout()
for e in ("png", "pdf"): plt.savefig(os.path.join(B, "figures", "supplementary", f"Figure_S2_imagery_coverage.{e}"), dpi=300)
print(t.to_string())
