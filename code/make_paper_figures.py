"""Recreates Xu et al. 1997 Fig. 2a, Fig. 2b and Fig. 3 from my own results.
Input : outputs/area_results.csv (written by code/area_correlation.py): my H-bond count and buried area per interface.
Output: outputs/fig2a_hbond_distribution.png, fig2b_hbond_density.png, fig3_hbonds_vs_area.png, fig_summary.txt
Usage : python code/make_paper_figures.py
"""
import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "outputs")
rows = list(csv.DictReader(open(os.path.join(OUT, "area_results.csv"))))
n = np.array([int(r["my_hb"]) for r in rows], float)
s = np.array([float(r["my_buried_area"]) for r in rows])
dens = n / (s / 100.0)                                   # H-bonds per 100 A^2 of buried area
BLUE = "#14213D"

# Fig 2a: number of interfaces vs number of H-bonds (paper: narrow bins, long tail to 74)
fig, ax = plt.subplots(figsize=(6.4, 4.2))
ax.hist(n, bins=np.arange(0, n.max() + 2, 1), color="white", edgecolor="black")
ax.set_xlabel("number of hydrogen bonds"); ax.set_ylabel("number of interfaces")
ax.set_title(f"Fig. 2a (reproduced): {len(n)} interfaces", fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig2a_hbond_distribution.png"), dpi=200); plt.close(fig)

# Fig 2b: number of interfaces vs H-bond density (per 100 A^2); paper bins about 0.05 wide, axis to ~1.8
fig, ax = plt.subplots(figsize=(6.4, 4.2))
ax.hist(dens, bins=np.arange(0, max(1.9, dens.max() + 0.1), 0.05), color="white", edgecolor="black")
ax.set_xlabel("hydrogen bond density  (1/100 Å$^2$)"); ax.set_ylabel("number of interfaces")
ax.set_title("Fig. 2b (reproduced)", fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig2b_hbond_density.png"), dpi=200); plt.close(fig)

# Fig 3: n vs s with the linear fit. Paper: n = 5.34 s x 1e-3 (no intercept), r = 0.89
slope0 = float((n * s).sum() / (s * s).sum())             # least-squares line through the origin
b, a = np.polyfit(s, n, 1)                                # free line n = a + b s
r = float(np.corrcoef(n, s)[0, 1])
fig, ax = plt.subplots(figsize=(6.4, 4.6))
ax.scatter(s, n, s=6, color="black")
xs = np.linspace(0, 12000, 50)
ax.plot(xs, slope0 * xs, color="#B45309", lw=1.6, label=f"mine: n = {slope0*1000:.2f} s × 10$^{{-3}}$")
ax.plot(xs, 5.34e-3 * xs, color="#0F766E", lw=1.6, ls="--", label="paper: n = 5.34 s × 10$^{-3}$")
ax.set_xlim(0, 12000); ax.set_ylim(0, 80)
ax.set_xlabel("s (Å$^2$)"); ax.set_ylabel("n"); ax.legend(frameon=False, fontsize=9)
ax.set_title(f"Fig. 3 (reproduced): r = {r:.2f}  (paper 0.89)", fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig3_hbonds_vs_area.png"), dpi=200); plt.close(fig)

lines = [f"Interfaces: {len(n)}",
         f"Mean H-bonds {n.mean():.2f}, SD {n.std(ddof=1):.2f}, max {int(n.max())}",
         f"Interfaces with 0-10 H-bonds: {(n<=10).sum()} ({100*(n<=10).mean():.0f}%)",
         f"Mean H-bond density {dens.mean()*1e-2:.2e} per A^2 (paper: 4.74e-3), SD {dens.std(ddof=1)*1e-2:.2e}",
         f"Fit through origin: n = {slope0*1000:.2f} s x 1e-3 (paper: 5.34)",
         f"Free fit: n = {a:.2f} + {b*1000:.2f} s x 1e-3",
         f"Pearson r(n, s) = {r:.3f} (paper: 0.89)"]
open(os.path.join(OUT, "fig_summary.txt"), "w").write("\n".join(lines) + "\n"); print("\n".join(lines))
