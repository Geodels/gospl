"""
Figures of the shell_3d example from a coupled run: ASPECT's output folder
(``output-shell-3d``) and goSPL's (``gospl_globe``).

    python plot_results.py [--aspect output-shell-3d] [--gospl gospl_globe] [--out figures]

Writes:

- ``shell_3d_view.png``: the sphere in 3-D, cut open: ASPECT's mantle
  temperature anomaly (plumes and downwellings) inside, goSPL's surface
  (elevation, exaggerated) outside, at the last output;
- ``shell_maps.png``: global maps at the last output: goSPL's elevation and
  its cumulative erosion and deposition, ASPECT's surface topography and
  its temperature anomaly at 1,000 km depth;
- ``shell_history.png``: through time, the surface range of both codes,
  ASPECT's velocity and goSPL's eroded and deposited volumes.

It also prints the run time and the share of each code (from ASPECT's timer
table in ``log.txt``).

Needs pyvista (3-D view, off-screen) and cartopy (maps).
"""
import argparse
import glob
import os
import re

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import TwoSlopeNorm  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

from gospl.analyse.runinspect import Output  # noqa: E402

ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
ap.add_argument("--aspect", default="output-shell-3d", help="ASPECT output folder")
ap.add_argument("--gospl", default="gospl_globe", help="goSPL output folder")
ap.add_argument("--out", default="figures", help="folder for the figures")
ap.add_argument("--exaggeration", type=float, default=40.0,
                help="vertical exaggeration of goSPL's surface in the 3-D view")
args = ap.parse_args()
os.makedirs(args.out, exist_ok=True)

# ---- run information: ASPECT's timers and statistics -----------------------
log = open(os.path.join(args.aspect, "log.txt")).read()


def timer(name):
    m = re.search(r"\|\s*%s\s*\|\s*(\d+)\s*\|\s*([\d.e+-]+)s" % re.escape(name), log)
    return float(m.group(2)) if m else 0.0


total = float(re.search(r"Total wallclock time elapsed since start\s*\|\s*([\d.e+]+)s", log).group(1))
nranks = int(re.search(r"running with (\d+) MPI processes", log).group(1))
t_gospl = timer("goSPL: update") + timer("goSPL: Create Grid")
t_exchange = timer("Parallel Unstructured Interface: update velocity") + \
    timer("Parallel Unstructured Interface: setup communication")
t_stokes = timer("Assemble Stokes system") + timer("Build Stokes preconditioner") + \
    timer("Solve Stokes system")
t_mesh = timer("Mesh deformation") + timer("Mesh deformation initialize") - t_gospl - t_exchange
t_other = total - t_gospl - t_exchange - t_stokes - t_mesh

sfile = os.path.join(args.aspect, "statistics")
cols = {}
for line in open(sfile):
    if not line.startswith("#"):
        break
    num, name = line[1:].split(":", 1)
    cols[name.strip()] = int(num) - 1
st = np.loadtxt(sfile, usecols=[cols["Time (years)"], cols["Minimum topography (m)"],
                                cols["Maximum topography (m)"], cols["RMS velocity (m/year)"]])
nsteps = len(st) - 1
t_end = st[-1, 0]
info = ("ASPECT + goSPL, %.0f Myr in %d ASPECT steps, %d MPI ranks (goSPL on 4): %.0f s; "
        "goSPL %.0f %%, exchange %.0f %%, ASPECT %.0f %%"
        % (t_end / 1e6, nsteps, nranks, total, 100 * t_gospl / total,
           100 * t_exchange / total, 100 * (t_stokes + t_mesh + t_other) / total))
print(info)
for name, t in (("ASPECT: Stokes (assembly, preconditioner, solve)", t_stokes),
                ("ASPECT: mesh deformation (without goSPL)", t_mesh),
                ("ASPECT: other", t_other),
                ("exchange ASPECT-goSPL (point evaluation)", t_exchange),
                ("goSPL (grid and updates)", t_gospl)):
    print("  %-50s %6.1f s  %4.1f %%" % (name, t, 100 * t / total))

# ---- goSPL outputs (global node order) and ASPECT's last outputs -----------
g = Output(args.gospl)
gl = g.steps[-1]
gxyz = g.coords / np.linalg.norm(g.coords, axis=1)[:, None]
gelev = g.field(gl, "elev")
gerodep = g.field(gl, "erodep")
gtime = g.time(gl)

import pyvista as pv  # noqa: E402

vol_files = sorted(glob.glob(os.path.join(args.aspect, "solution", "solution-*.pvtu")))
surf_files = sorted(glob.glob(os.path.join(args.aspect, "solution", "solution_surface-*.pvtu")))
vol = pv.read(vol_files[-1])
surf = pv.read(surf_files[-1])
r_out = np.linalg.norm(vol.points, axis=1).max()

# temperature anomaly: T minus its mean at the same radius (plumes > 0)
r = np.linalg.norm(vol.points, axis=1)
bins = np.linspace(r.min(), r.max(), 60)
ib = np.clip(np.digitize(r, bins) - 1, 0, len(bins) - 2)
tmean = np.bincount(ib, weights=vol["T"]) / np.maximum(np.bincount(ib), 1)
vol["dT"] = vol["T"] - tmean[ib]

# ---- 1. 3-D view ---------------------------------------------------------------
# A wedge between longitudes B and A is cut out, facing the camera. The
# initial anomaly varies as sin(4 lon): cut along 22.5 and -67.5 degrees, where
# it is largest (along 0 or 90 degrees it is zero).
A, B = np.radians(22.5), np.radians(-67.5)
n_a = np.array([np.sin(A), -np.cos(A), 0.0])     # n_a.x > 0: lon in (A - 180, A)
n_b = np.array([-np.sin(B), np.cos(B), 0.0])     # n_b.x > 0: lon in (B, B + 180)
pv.global_theme.font.color = "black"
pl = pv.Plotter(off_screen=True, window_size=(1600, 1400))
pl.set_background("white")
part1 = vol.clip(normal=-n_a, origin=(0, 0, 0), invert=False)
part2 = vol.clip(normal=n_a, origin=(0, 0, 0), invert=False).clip(
    normal=-n_b, origin=(0, 0, 0), invert=False)
inside = part1.merge(part2)
# ASPECT's mantle below the deepest exaggerated goSPL point, so that its outer
# face does not hide goSPL's surface
inside["radius"] = np.linalg.norm(inside.points, axis=1)
depth_cut = max(args.exaggeration * max(-gelev.min(), 0.0) * 1.05, 1.0e5)
inside = inside.clip_scalar(scalars="radius", value=r_out - depth_cut, invert=True)
lim = np.percentile(np.abs(vol["dT"]), 98)
pl.add_mesh(inside.extract_surface(), scalars="dT", cmap="RdBu_r", clim=(-lim, lim),
            ambient=0.3, scalar_bar_args={"title": "ASPECT: mantle temperature anomaly (K)",
                                          "vertical": False, "position_x": 0.06,
                                          "position_y": 0.04, "width": 0.4, "height": 0.05,
                                          "title_font_size": 20, "label_font_size": 18,
                                          "fmt": "%.0f"})
# goSPL's surface, on ASPECT's outer radius, elevation exaggerated, same cut
tri = np.hstack([np.full((len(g.cells), 1), 3), g.cells]).ravel()
gpts = gxyz * (r_out + args.exaggeration * gelev)[:, None]
gsurf = pv.PolyData(gpts, tri)
gsurf["elevation"] = gelev
cut = (gxyz @ n_a > 0) & (gxyz @ n_b > 0)
gsurf = gsurf.extract_points(~cut, adjacent_cells=False).extract_surface()
pl.add_mesh(gsurf, scalars="elevation", cmap="gist_earth", ambient=0.25, specular=0.0,
            clim=(np.percentile(gelev, 1), np.percentile(gelev, 99)),
            scalar_bar_args={"title": "goSPL: surface elevation (m)", "vertical": False,
                             "position_x": 0.54, "position_y": 0.04, "width": 0.4, "height": 0.05,
                             "title_font_size": 20, "label_font_size": 18, "fmt": "%.0f"})
mid = 0.5 * (A + B)
eye = np.array([np.cos(mid), np.sin(mid), 0.55])
eye = 4.6 * r_out * eye / np.linalg.norm(eye)
pl.camera_position = [tuple(eye), (0, 0, 0), (0, 0, 1)]
pl.screenshot(os.path.join(args.out, "shell_3d_view.png"))
pl.close()

# ---- 2. global maps -----------------------------------------------------------
import cartopy.crs as ccrs  # noqa: E402

lon = np.linspace(-180, 180, 721)
lat = np.linspace(-90, 90, 361)
LON, LAT = np.meshgrid(lon, lat)
grid = np.column_stack([np.cos(np.radians(LAT.ravel())) * np.cos(np.radians(LON.ravel())),
                        np.cos(np.radians(LAT.ravel())) * np.sin(np.radians(LON.ravel())),
                        np.sin(np.radians(LAT.ravel()))])


def to_grid(xyz_unit, values, k=4):
    d, i = cKDTree(xyz_unit).query(grid, k=k)
    w = 1.0 / np.maximum(d, 1e-12)
    return (np.sum(values[i] * w, axis=1) / np.sum(w, axis=1)).reshape(LAT.shape)


sxyz = surf.points / np.linalg.norm(surf.points, axis=1)[:, None]
asp_topo = to_grid(sxyz, np.asarray(surf["surface_elevation"]))
rr = np.linalg.norm(vol.points, axis=1)
shell = np.abs(rr - (r_out - 1.0e6)) < 60.0e3          # 1,000 km depth
dT1000 = to_grid(vol.points[shell] / rr[shell][:, None], np.asarray(vol["dT"])[shell])
panels = [
    (to_grid(gxyz, gelev), "goSPL: elevation (m)", "gist_earth", None),
    (to_grid(gxyz, gerodep), "goSPL: cumulative erosion (-) / deposition (+) (m)", "RdBu", "div"),
    (asp_topo, "ASPECT: surface topography (m)", "gist_earth", None),
    (dT1000, "ASPECT: temperature anomaly at 1,000 km depth (K)", "RdBu_r", "div"),
]
fig = plt.figure(figsize=(14, 7.6))
for k, (field, title, cmap, kind) in enumerate(panels):
    ax = fig.add_subplot(2, 2, k + 1, projection=ccrs.Mollweide())
    if kind == "div":
        lim = np.nanpercentile(np.abs(field), 99)
        norm = TwoSlopeNorm(0.0, -lim, lim)
        im = ax.pcolormesh(LON, LAT, field, cmap=cmap, norm=norm, transform=ccrs.PlateCarree(),
                           shading="auto", rasterized=True)
    else:
        im = ax.pcolormesh(LON, LAT, field, cmap=cmap, transform=ccrs.PlateCarree(),
                           vmin=np.nanpercentile(field, 1), vmax=np.nanpercentile(field, 99),
                           shading="auto", rasterized=True)
        if "elevation" in title:
            ax.contour(LON, LAT, field, levels=[0.0], colors="k", linewidths=0.5,
                       transform=ccrs.PlateCarree())
    ax.set_global()
    ax.set_title(title, fontsize=10)
    fig.colorbar(im, ax=ax, orientation="horizontal", shrink=0.6, pad=0.04)
fig.suptitle("%.0f Myr: goSPL (top) and ASPECT (bottom)" % (gtime / 1e6), fontsize=11)
fig.savefig(os.path.join(args.out, "shell_maps.png"), dpi=120, bbox_inches="tight")
plt.close(fig)

# ---- 3. history and computing time ---------------------------------------------
gt, gmin, gmax, ero, dep = [], [], [], [], []
for s in g.steps:
    e, ed = g.field(s, "elev"), g.field(s, "erodep")
    gt.append(g.time(s) / 1e3)
    gmin.append(e.min())
    gmax.append(e.max())
    ero.append(-np.sum(np.minimum(ed, 0.0) * g.area) * 1e-9)
    dep.append(np.sum(np.maximum(ed, 0.0) * g.area) * 1e-9)
fig, axs = plt.subplots(1, 2, figsize=(12, 4.2), constrained_layout=True)
ax = axs[0]
ax.plot(st[:, 0] / 1e3, st[:, 1], "-", color="tab:blue", label="ASPECT lowest")
ax.plot(st[:, 0] / 1e3, st[:, 2], "-", color="tab:brown", label="ASPECT highest")
ax.plot(gt, gmin, "o", color="tab:blue", ms=4, label="goSPL lowest")
ax.plot(gt, gmax, "o", color="tab:brown", ms=4, label="goSPL highest")
ax.set_xlabel("time (kyr)")
ax.set_ylabel("surface (m)")
ax.set_title("surface range: the two codes carry the same surface")
ax.legend(fontsize=8)
ax2 = ax.twinx()
ax2.plot(st[:, 0] / 1e3, st[:, 3] * 100, ":", color="0.4")
ax2.set_ylabel("ASPECT RMS velocity (cm/yr, dotted)")
ax = axs[1]
ax.plot(gt, np.array(ero) / 1e6, "o-", color="tab:red", label="eroded")
ax.plot(gt, np.array(dep) / 1e6, "o-", color="tab:blue", label="deposited")
ax.set_xlabel("time (kyr)")
ax.set_ylabel("10$^6$ km$^3$")
ax.set_title("goSPL: cumulative volumes")
ax.legend()
for ax in axs[:2]:
    ax.grid(alpha=0.3)
fig.savefig(os.path.join(args.out, "shell_history.png"), dpi=120, bbox_inches="tight")
plt.close(fig)
print("figures in", args.out)
