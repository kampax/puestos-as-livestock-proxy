"""Figura: población rural (radios <=500 hab.) vs. estructuras por departamento, estilo Fig. 4b.
Run after population_departments.py: python -X utf8 exploratory/population_departments_figure.py
"""
import pandas as pd, numpy as np, matplotlib.pyplot as plt
from scipy import stats
from pathlib import Path

R = Path(__file__).resolve().parent; T = R/'tables/population_departments'; F = R/'figures'; F.mkdir(exist_ok=True)
t = pd.read_csv(T/'departamentos_centroide.csv')
t['puna'] = t.area_puna_km2/t.area_total_km2 >= .5
plt.rcParams.update({'font.family': 'Arial', 'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
fig, axs = plt.subplots(1, 2, figsize=(10, 4.4))

def panel(ax, d, x, y, fitmask, xlab, ylab, tag, note):
    f = d[fitmask]; o = d[~fitmask]
    ax.scatter(o[x], o[y], s=28, facecolors='none', edgecolors='gray', lw=1, zorder=2)
    ax.scatter(f[x], f[y], s=30, color='gray', alpha=.75, edgecolors='none', zorder=3)
    r, p = stats.pearsonr(f[x], f[y]); b, a = np.polyfit(f[x], f[y], 1)
    xs = np.linspace(0, d[x].max()*1.03, 50); ax.plot(xs, a+b*xs, 'k-', lw=1.4, zorder=1)
    ptxt = 'p < 0.0001' if p < 1e-4 else f'p = {p:.4f}'
    ax.text(.03, .97, f'y = {a:.3g} + {b:.3g}x\nR² = {r*r:.2f}, r = {r:.2f}\n{ptxt}, n = {len(f)}',
            transform=ax.transAxes, va='top', fontsize=9.5)
    for _, s in f.nlargest(5, y).iterrows():
        ax.annotate(s.FNA.title(), (s[x], s[y]), xytext=(4, -10), textcoords='offset points', fontsize=7.5, color='0.3')
    ax.set_xlabel(xlab, fontweight='bold'); ax.set_ylabel(ylab, fontweight='bold')
    ax.set_xlim(left=0); ax.set_ylim(bottom=0)
    ax.text(-.14, 1.04, tag, transform=ax.transAxes, fontweight='bold', fontsize=13)
    if note: ax.text(.97, .03, note, transform=ax.transAxes, ha='right', fontsize=8, color='0.35')

panel(axs[0], t, 'n_estructuras', 'pob_rural', np.ones(len(t), bool),
      'Pastoral structures (n)', 'Rural population (tracts ≤ 500 inhab.)', 'a', 'All departments in the Puna')
panel(axs[1], t, 'dens_estr', 'dens_pob', t.puna.values,
      'Pastoral structures (km$^{-2}$)', 'Rural population (inhab. km$^{-2}$)', 'b',
      'Filled: ≥ 50% of area in the Puna (fitted)\nOpen: marginal departments (not fitted)')
fig.tight_layout()
for ext in ['png', 'pdf']: fig.savefig(F/f'poblacion_departamentos.{ext}', dpi=300)
