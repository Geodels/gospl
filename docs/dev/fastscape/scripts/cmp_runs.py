"""Compare the final output of two benchmark runs (fields in input-mesh order).

    python cmp_runs.py <mesh> <run_dir_a> <np_a> <run_dir_b> <np_b>
"""
import sys, glob, h5py, numpy as np
from scipy.spatial import cKDTree
mesh = np.load(sys.argv[1] + ".npz")


STEP = int(sys.argv[6]) if len(sys.argv) > 6 else None


def load(d, n):
    last = STEP if STEP is not None else max(int(f.split("gospl.")[1].split(".")[0]) for f in glob.glob(d + "/h5/gospl.*.p0.h5"))
    xy, F = [], {}
    for p in range(n):
        xy.append(h5py.File("%s/h5/topology.p%d.h5" % (d, p))["coords"][:, :2])
        h = h5py.File("%s/h5/gospl.%d.p%d.h5" % (d, last, p))
        for k in ("elev", "erodep", "sedLoad", "FA"):
            if k in h:
                F.setdefault(k, []).append(h[k][:].ravel())
    _, i = cKDTree(np.vstack(xy)).query(mesh["v"][:, :2])
    return {k: np.concatenate(v)[i] for k, v in F.items()}


a = load(sys.argv[2], int(sys.argv[3]))
b = load(sys.argv[4], int(sys.argv[5]))
z0 = mesh["z"] if "z" in mesh else None
for k in a:
    d = a[k] - b[k]
    print("%-8s rms %.4e  max %.4e  (ref rms %.4e, ref max |.| %.4e)" % (
        k, np.sqrt(np.mean(d**2)), np.abs(d).max(), np.sqrt(np.mean(b[k]**2)), np.abs(b[k]).max()))
ed_a, ed_b = a["erodep"], b["erodep"]
print("deposit  total %.6e vs %.6e  (ratio %.5f)" % (ed_a[ed_a > 0].sum(), ed_b[ed_b > 0].sum(), ed_a[ed_a > 0].sum() / ed_b[ed_b > 0].sum()))
print("erosion  total %.6e vs %.6e  (ratio %.5f)" % (ed_a[ed_a < 0].sum(), ed_b[ed_b < 0].sum(), ed_a[ed_a < 0].sum() / ed_b[ed_b < 0].sum()))
sea = b["elev"] < 0.0
for nm, m in (("sea", sea), ("land", ~sea)):
    d = a["erodep"][m] - b["erodep"][m]
    print("%-5s erodep rms %.4e max %.4e (ref rms %.4e) ; cells %d ; net vol diff ratio %.5f" % (
        nm, np.sqrt(np.mean(d**2)), np.abs(d).max(), np.sqrt(np.mean(b["erodep"][m]**2)), m.sum(),
        a["erodep"][m].sum() / b["erodep"][m].sum()))
