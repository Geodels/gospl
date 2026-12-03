"""
Figures of the rift_2d example from a coupled run: ASPECT's output folder
(``output-rift-2d``) and goSPL's (``gospl_rift``).

    python plot_results.py [--aspect output-rift-2d] [--gospl gospl_rift] [--out figures]

Writes:

- ``rift_surface.png``: goSPL's strip (200 x 20 km): elevation with the
  river network and the coastline at three times, and the cumulative
  erosion and deposition at the last;
- ``rift_profiles.png``: across the rift, ASPECT's top surface against
  goSPL's strip-averaged elevation, and goSPL's cumulative erosion and
  deposition, every 200 kyr;
- ``rift_budget.png``: through time, the volumes goSPL eroded and deposited
  (per metre of strip width), and the lowest and highest points of ASPECT's
  surface.
"""
import argparse
import glob
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LogNorm, TwoSlopeNorm  # noqa: E402
from matplotlib.tri import Triangulation  # noqa: E402

from gospl.analyse.runinspect import Output  # noqa: E402

ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
ap.add_argument("--aspect", default="output-rift-2d", help="ASPECT output folder")
ap.add_argument("--gospl", default="gospl_rift", help="goSPL output folder")
ap.add_argument("--out", default="figures", help="folder for the figures")
ap.add_argument("--sea", type=float, default=-200.0, help="goSPL sea level (m)")
args = ap.parse_args()
os.makedirs(args.out, exist_ok=True)

# ---- goSPL outputs, in one node order ------------------------------------
g = Output(args.gospl)
x, y = g.coords[:, 0] / 1e3, g.coords[:, 1] / 1e3
tri = Triangulation(x, y, g.cells)
gtime = {s: g.time(s) for s in g.steps}

# ---- ASPECT top surface (topography postprocessor) ------------------------
asp = {}
for f in glob.glob(os.path.join(args.aspect, "topography", "topography.*")):
    d = np.loadtxt(f)
    o = np.argsort(d[:, 0])
    asp[int(f.rsplit(".", 1)[1])] = (d[o, 0] / 1e3, d[o, 2])
# statistics: step, time (yr), ..., minimum and maximum topography (m); the
# columns are found by their header (it also holds text columns)
sfile = os.path.join(args.aspect, "statistics")
cols = {}
for line in open(sfile):
    if not line.startswith("#"):
        break
    num, name = line[1:].split(":", 1)
    cols[name.strip()] = int(num) - 1
want = [cols["Time (years)"], cols["Minimum topography (m)"], cols["Maximum topography (m)"]]
stats = np.loadtxt(sfile, usecols=want)              # time, min, max
dt_asp = stats[1, 0] - stats[0, 0]                   # years per ASPECT step


def aspect_at(t):
    """ASPECT's surface at time t (the topography file of that step)."""
    k = int(round(t / dt_asp))
    return asp.get(k)


def strip_mean(field, nbin=100):
    """Average of a goSPL field across the strip, in bins along x."""
    edges = np.linspace(x.min(), x.max(), nbin + 1)
    i = np.clip(np.digitize(x, edges) - 1, 0, nbin - 1)
    s = np.bincount(i, weights=field * g.area, minlength=nbin)
    a = np.bincount(i, weights=g.area, minlength=nbin)
    return 0.5 * (edges[1:] + edges[:-1]), s / a


# ---- 1. maps of the strip (y stretched: the strip is 10 times longer) ---
show = [s for s in g.steps if gtime[s] in (3.0e5, 6.0e5, 1.0e6)] or g.steps[-3:]
VEX = 2.0
fig, axs = plt.subplots(len(show) + 1, 1, figsize=(12, 2.3 * (len(show) + 1) + 0.6),
                        sharex=True, constrained_layout=True)
for r, s in enumerate(show):
    e, fa = g.field(s, "elev"), g.field(s, "FA")
    ax = axs[r]
    im0 = ax.tripcolor(tri, e, cmap="terrain", vmin=-2600, vmax=1600, shading="gouraud")
    ax.tricontour(tri, e, levels=[args.sea], colors="k", linewidths=0.8, linestyles="--")
    riv = (fa > np.nanpercentile(fa[e > args.sea], 92)) & (e > args.sea)
    ax.scatter(x[riv], y[riv], s=2.0, c="k", lw=0)
    ax.set_title("%d kyr: elevation, rivers (black) and coastline (dashed, sea level %g m)"
                 % (gtime[s] / 1e3, args.sea), fontsize=9)
s = show[-1]
ed = g.field(s, "erodep")
lim = np.nanpercentile(np.abs(ed), 99.5)
ax = axs[-1]
im1 = ax.tripcolor(tri, ed, cmap="RdBu", norm=TwoSlopeNorm(0.0, -lim, lim), shading="gouraud")
ax.set_title("%d kyr: cumulative erosion (red) and deposition (blue)" % (gtime[s] / 1e3),
             fontsize=9)
for ax in axs:
    ax.set_aspect(VEX)
    ax.set_ylabel("y (km)")
axs[-1].set_xlabel("x (km)  (y stretched %gx)" % VEX)
fig.colorbar(im0, ax=axs[:-1], label="elevation (m)", shrink=0.9, aspect=30)
fig.colorbar(im1, ax=axs[-1], label="erosion / deposition (m)", shrink=0.9)
fig.savefig(os.path.join(args.out, "rift_surface.png"), dpi=130)
plt.close(fig)

# ---- 2. profiles across the rift ------------------------------------------
fig, axs = plt.subplots(2, 1, figsize=(10, 7), sharex=True, constrained_layout=True)
prof = [s for s in g.steps if gtime[s] % 2.0e5 == 0 and gtime[s] > 0]
cm = plt.cm.viridis
for i, s in enumerate(prof):
    c = cm(i / max(len(prof) - 1, 1))
    t = gtime[s]
    xm, em = strip_mean(g.field(s, "elev"))
    axs[0].plot(xm, em, color=c, lw=1.6, label="%d kyr, goSPL (strip mean)" % (t / 1e3))
    a = aspect_at(t)
    if a is not None:
        axs[0].plot(a[0], a[1], "o", color=c, ms=3, label="%d kyr, ASPECT top surface" % (t / 1e3))
    xm, edm = strip_mean(g.field(s, "erodep"))
    axs[1].plot(xm, edm, color=c, lw=1.6, label="%d kyr" % (t / 1e3))
axs[0].axhline(args.sea, color="0.5", ls=":", lw=0.8)
axs[0].set_ylabel("elevation (m)")
axs[0].legend(ncol=2, fontsize=7)
axs[0].set_title("ASPECT's top surface and goSPL's elevation across the rift")
axs[1].axhline(0.0, color="0.5", lw=0.8)
axs[1].set_ylabel("cumulative erosion (-) / deposition (+) (m)")
axs[1].set_xlabel("x (km)")
axs[1].legend(fontsize=7)
axs[1].set_title("goSPL: erosion of the rift shoulders, deposition in the rift (strip mean)")
for ax in axs:
    ax.grid(alpha=0.3)
fig.savefig(os.path.join(args.out, "rift_profiles.png"), dpi=130)
plt.close(fig)

# ---- 3. budget through time -------------------------------------------------
width = (y.max() - y.min()) * 1e3                     # strip width (m)
t, ero, dep = [], [], []
for s in g.steps:
    ed = g.field(s, "erodep")
    t.append(gtime[s] / 1e3)
    ero.append(-np.sum(np.minimum(ed, 0.0) * g.area) / width)
    dep.append(np.sum(np.maximum(ed, 0.0) * g.area) / width)
fig, axs = plt.subplots(1, 2, figsize=(12, 3.8), constrained_layout=True)
axs[0].plot(t, np.array(ero) / 1e6, "o-", color="tab:red", label="eroded")
axs[0].plot(t, np.array(dep) / 1e6, "o-", color="tab:blue", label="deposited")
axs[0].set_xlabel("time (kyr)")
axs[0].set_ylabel("km$^3$ per km of strip width")
axs[0].set_title("goSPL: cumulative volumes")
axs[0].legend()
axs[1].plot(stats[:, 0] / 1e3, stats[:, 1], color="tab:blue", label="lowest point")
axs[1].plot(stats[:, 0] / 1e3, stats[:, 2], color="tab:brown", label="highest point")
axs[1].set_xlabel("time (kyr)")
axs[1].set_ylabel("topography (m)")
axs[1].set_title("ASPECT: top surface")
axs[1].legend()
for ax in axs:
    ax.grid(alpha=0.3)
fig.savefig(os.path.join(args.out, "rift_budget.png"), dpi=130)
plt.close(fig)
print("figures in", args.out)
