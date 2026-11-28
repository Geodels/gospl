"""Spin a benchmark mesh up to a dissected landscape (1 Myr, dt 5 kyr, same
physics as run_bench.py), then write <mesh>_dev.npz with that surface as `z`.

    python spinup.py mesh_100k -n 4
"""
import argparse, glob, os, subprocess, sys
import h5py, numpy as np, yaml
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ap = argparse.ArgumentParser(); ap.add_argument("mesh"); ap.add_argument("-n", type=int, default=4)
ap.add_argument("--end", type=float, default=1.0e6); ap.add_argument("--dt", type=float, default=5.0e3)
a = ap.parse_args()
here = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(here, "run_bench.py")).read().split("ap = argparse")[0])   # config()
out = os.path.join(here, "runs", "spinup_" + a.mesh)
cfg = config(a.mesh, int(a.end / a.dt), a.dt, out)
yml = os.path.join(here, "_spinup_%s.yml" % a.mesh); yaml.safe_dump(cfg, open(yml, "w"), sort_keys=False)
subprocess.run(["mpirun", "-n", str(a.n), sys.executable, "-c",
                "import sys; from gospl.model import Model; m=Model(sys.argv[1], verbose=False, showlog=False); "
                "m.runProcesses(); m.destroy()", yml], cwd=here, check=True)
last = max(int(p.split("gospl.")[1].split(".")[0]) for p in glob.glob(out + "/h5/gospl.*.p0.h5"))
xy, z = [], []
for r in range(a.n):
    xy.append(h5py.File("%s/h5/topology.p%d.h5" % (out, r))["coords"][:, :2])
    z.append(h5py.File("%s/h5/gospl.%d.p%d.h5" % (out, last, r))["elev"][:].ravel())
xy, z = np.vstack(xy), np.concatenate(z)
m = dict(np.load(a.mesh + ".npz"))
d, i = cKDTree(xy).query(m["v"][:, :2])
assert d.max() < 1.0, d.max()
m["z"] = z[i].astype(np.float64)
np.savez(a.mesh + "_dev", **m)
print("%s_dev: z %.1f to %.1f m (mean %.1f) after %.0f yr" % (a.mesh, m["z"].min(), m["z"].max(), m["z"].mean(), a.end))
