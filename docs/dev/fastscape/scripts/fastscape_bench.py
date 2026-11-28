"""
FastScape counterpart of run_bench.py (same domain, physics and timing rule),
calling the fastscapelib-fortran kernel directly (xarray-simlab 0.5 does not
run with the numpy 2.5 / zarr 3 of the `fastscape` environment, and the
kernel alone is the cleaner comparison).

    ~/.local/share/mamba/envs/fastscape/bin/python fastscape_bench.py mesh_100k
    ~/.local/share/mamba/envs/fastscape/bin/python fastscape_bench.py mesh_100k --spinup

Set-up, as the goSPL runs: 100 x 100 km regular grid (nx from the goSPL mesh
file, same initial elevation: 100 m plus the same 5 cm noise), fixed-value
borders (bc 1111, base level), single flow direction (p = 0) with
fastscapelib's depression handling, detachment-limited SPL E = Kf A^m S^n
(Kf 2e-5, m 0.5, n 1, G 0), linear diffusion Kd 0.01 m2/yr (ADI), uplift 1
mm/yr (0 on the fixed borders, as fastscape's BlockUplift), dt 1 kyr, 21 steps. Reported: median
wall time of fastscape_execute_step over steps 2-21, the routine timings of
fastscape_debug (whole run), peak resident memory.

--spinup first runs 1 Myr with dt 5 kyr from the flat surface (FastScape's
own dissected landscape), then times 21 steps with dt 1 kyr from there.
"""
import argparse, json, os, resource, statistics, sys, time
import numpy as np
import fastscapelib_fortran as fs

ap = argparse.ArgumentParser()
ap.add_argument("mesh"); ap.add_argument("--steps", type=int, default=21)
ap.add_argument("--dt", type=float, default=1000.0); ap.add_argument("--spinup", action="store_true")
ap.add_argument("--p", type=float, default=0.0, help="flow exponent passed to FastScape (0: single flow)")
ap.add_argument("--scenario", default="base", choices=("base", "mfd", "ed", "marine", "flex", "all", "dual"),
                help="options shared with the goSPL runs (run_bench.py --scenario)")
a = ap.parse_args()
sc = a.scenario
p_mfd = -1.0 if sc in ("mfd", "all") else a.p          # -1: slope-dependent MFD exponent
g = 1.0 if sc in ("ed", "all") else 0.0               # transport-limited deposition
marine = sc in ("marine", "all", "dual")
flex = sc in ("flex", "all")
here = os.path.dirname(os.path.abspath(__file__))
m = np.load(os.path.join(here, a.mesh + ".npz"))
nx = int(round(np.sqrt(len(m["z"])))); n = nx * nx

fs.fastscape_init()
fs.fastscape_set_nx_ny(nx, nx)
fs.fastscape_setup()
fs.fastscape_set_xl_yl(1.0e5, 1.0e5)
fs.fastscape_set_bc(1111)
h = m["z"].astype(np.float64).copy()          # row-major (y, x), x fastest: FastScape's order
fs.fastscape_init_h(h)
fs.fastscape_set_erosional_parameters(np.full(n, 2.0e-5), 2.0e-5, 0.5, 1.0,
                                      np.full(n, 0.01), 0.01, g, g, p_mfd)
if marine:
    # sea level 0, no porosity, sand/silt ratio 0.5, 100 m averaging depth, marine
    # diffusivities 10 m2/yr (goSPL: hillslopeKm 10, nonlinKm 10)
    if sc == "dual":
        # sand/silt with their own porosity and diffusivity (goSPL dual lithology:
        # phi0 0.49/0.63, z0 3700/1960 m, fine diffusing twice as fast)
        fs.fastscape_set_marine_parameters(0.0, 0.49, 0.63, 3700.0, 1960.0, 0.5, 1.0e2, 10.0, 20.0)
    else:
        fs.fastscape_set_marine_parameters(0.0, 0.0, 0.0, 1.0e3, 1.0e3, 0.5, 1.0e2, 10.0, 10.0)
RHOS = np.full(n, 2650.0)


def step():
    """One FastScape step; with `flex`, the isostatic rebound of the step's load
    change (fastscape's Isostasy process: fs.flexure on post- vs pre-step
    elevation, Te 20 km, rhos 2650, rhoa 3300)."""
    if flex:
        h0 = np.empty(n); fs.fastscape_copy_h(h0)
    fs.fastscape_execute_step()
    if flex:
        h1 = np.empty(n); fs.fastscape_copy_h(h1)
        fs.flexure(h1, h0, nx, nx, 1.0e5, 1.0e5, RHOS, 3300.0, 20000.0, 1111)
        fs.fastscape_set_h(h1)
fs.fastscape_set_u(m["t"].astype(np.float64))   # 1 mm/yr, 0 on the borders (as fastscape's BlockUplift)

if a.spinup:
    fs.fastscape_set_dt(5.0e3)
    t0 = time.perf_counter()
    for _ in range(200):
        step()
    fs.fastscape_copy_h(h)
    print("spin-up 1 Myr (dt 5 kyr) in %.1f s: z %.1f to %.1f m (mean %.1f)"
          % (time.perf_counter() - t0, h.min(), h.max(), h.mean()), flush=True)

fs.fastscape_set_dt(a.dt)
wall = []
for _ in range(a.steps):
    t = time.perf_counter()
    step()
    wall.append(time.perf_counter() - t)
fs.fastscape_copy_h(h)
lake = np.zeros(n); fs.fastscape_copy_lake_depth(lake)
area = np.zeros(n); fs.fastscape_copy_drainage_area(area)
print("lakes: %d nodes with water, max depth %.2f m; max drainage area %.3e m2 (domain %.0e)"
      % ((lake > 0).sum(), lake.max(), area.max(), 1.0e10), flush=True)
med = statistics.median(wall[1:])
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)
tag = a.mesh + ("_dev" if a.spinup else "") + ("" if sc == "base" else "_" + sc)
res = {"scenario": sc, "mesh": a.mesh, "surface": "dev" if a.spinup else "flat", "nodes": n, "p": a.p,
       "steps_timed": len(wall) - 1, "step_s": med, "first_step_s": wall[0],
       "z_end": [float(h.min()), float(h.max()), float(h.mean())], "peak_rss_mb": rss / 2**20}
os.makedirs(os.path.join(here, "runs_fastscape"), exist_ok=True)
json.dump(res, open(os.path.join(here, "runs_fastscape", tag + ".json"), "w"), indent=1)
print("FastScape %s %s (%s): %d nodes | median step %.3f s over %d steps (first %.3f s) | "
      "peak RSS %.0f MB | z %.1f-%.1f" % (a.mesh, sc, res["surface"], n, med, len(wall) - 1, wall[0],
                                         res["peak_rss_mb"], h.min(), h.max()), flush=True)
print("fastscape_debug (routine times, whole run incl. spin-up):", flush=True)
fs.fastscape_debug()
fs.fastscape_destroy()
