"""Рисунок допуска на масштаб фазы (scale_tolerance.csv): худшее по углам отношение мощности в заданном
направлении к калиброванному прибору и худший боковой лепесток против s для N = 16, 32, 64; отмечены
масштабы ЭДП-TM и ЭДП-TE трёх ФИМ. Выход: results_jc/scale_tolerance.png."""
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = Path(__file__).resolve().parents[1] / "results_jc"
rows = list(csv.DictReader((R / "scale_tolerance.csv").open(encoding="utf-8")))
MARK = {"GSST": (1.106, 1.037), "Sb$_2$S$_3$": (1.745, 0.942), "Sb$_2$Se$_3$": (1.382, 0.989)}
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
for n, ls in ((16, ":"), (32, "-"), (64, "--")):
    rs = [r for r in rows if int(r["N"]) == n]
    s = [float(r["scale"]) for r in rs]
    axes[0].plot(s, [float(r["min_eta_ratio"]) for r in rs], ls, color="k", label="N = %d" % n)
    axes[1].plot(s, [float(r["worst_sll_db"]) for r in rs], ls, color="k", label="N = %d" % n)
for ax in axes:
    for name, (tm, te) in MARK.items():
        ax.axvline(tm, color="0.3", lw=0.8)
        ax.axvline(te, color="0.65", lw=0.8, ls="-.")
        ax.text(tm, 0.02 if ax is axes[0] else -1.0, name + " TM", rotation=90, fontsize=7, va="bottom",
                transform=ax.get_xaxis_transform() if ax is axes[0] else ax.transData)
    ax.axvspan(0.5, 2.0, color="none")
    ax.set_xlabel("Масштаб фазы s = L$_{π,модель}$ / L$_π$")
    ax.grid(alpha=0.3)
axes[0].set_ylabel("Худшее η / η$_{кал}$ по углам ±60°")
axes[1].set_ylabel("Худший боковой лепесток, дБ")
axes[1].axhline(-10, color="0.5", ls="--", lw=0.8)
axes[0].axhline(0.9, color="0.5", ls="--", lw=0.8)
axes[0].legend(fontsize=8)
fig.tight_layout()
fig.savefig(R / "scale_tolerance.png", dpi=200)
print("saved", R / "scale_tolerance.png")
