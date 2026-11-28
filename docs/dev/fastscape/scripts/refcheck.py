"""Bitwise check of a code change: run a case for a few steps, gather the final
elev/FA/erodep in input-mesh order, save or compare.

    python refcheck.py save    # reference (before the change)
    python refcheck.py check   # compare with the reference
"""
import glob, os, subprocess, sys
import h5py, numpy as np, yaml
from scipy.spatial import cKDTree
here = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(here, "run_bench.py")).read().split("ap = argparse")[0])   # config()
CASES = [("mesh_100k", 1, 1), ("mesh_100k", 3, 1), ("mesh_100k_dev", 1, 1), ("mesh_100k_dev", 3, 1),
         ("mesh_100k", 1, 6), ("mesh_100k", 3, 6), ("mesh_100k_dev", 1, 6), ("mesh_100k_dev", 3, 6),
         ("mesh_100k_margin", 1, "marine"), ("mesh_100k_margin", 3, "marine"),
         ("mesh_100k_dev", 1, "ed"), ("mesh_100k_dev", 3, "ed"),
         ("mesh_100k_dev", 1, "flex"), ("mesh_100k_dev", 3, "flex"),
         ("mesh_100k_margin", 1, "all"), ("mesh_100k_margin", 3, "all")]
exec(open(os.path.join(here, "run_bench.py")).read().split("ap = argparse")[0].split("def config")[0])
_src = open(os.path.join(here, "run_bench.py")).read()
exec("def scenario" + _src.split("def scenario")[1].split("ap = argparse")[0])
only = sys.argv[2] if len(sys.argv) > 2 else None
STEPS = 6
mode = sys.argv[1]
os.makedirs(os.path.join(here, "ref"), exist_ok=True)
bad = 0
for mesh, n, fd in CASES:
    sc = fd if isinstance(fd, str) else None
    if only == "mfd" and fd == 1:
        continue
    if only == "sc" and sc is None:
        continue
    if only == "sc0" and sc is not None:
        continue
    tag = "%s_np%d%s" % (mesh, n, ("_" + sc) if sc else ("" if fd == 1 else "_mfd%d" % fd))
    out = os.path.join(here, "runs", "ref_" + tag)
    yml = os.path.join(here, "_ref.yml")
    cfg = config(mesh, STEPS, 1000.0, out)
    cfg["time"]["tout"] = STEPS * 1000.0
    if sc:
        cfg = scenario(cfg, sc)
    else:
        cfg["domain"]["flowdir"] = fd
    yaml.safe_dump(cfg, open(yml, "w"), sort_keys=False)
    r = subprocess.run(["mpirun", "-n", str(n), sys.executable, "-c",
                        "import sys; from gospl.model import Model; m=Model(sys.argv[1], verbose=False, showlog=False); m.runProcesses(); m.destroy()", yml],
                       cwd=here, capture_output=True, text=True)
    if r.returncode:
        print("FAILED", mesh, n, r.stderr[-1500:]); bad += 1; continue
    m = np.load(os.path.join(here, mesh + ".npz"))
    fields = {}
    for key in ("elev", "FA", "erodep"):
        xy, val = [], []
        for p in range(n):
            xy.append(h5py.File("%s/h5/topology.p%d.h5" % (out, p))["coords"][:, :2])
            val.append(h5py.File("%s/h5/gospl.1.p%d.h5" % (out, p))[key][:].ravel())
        d, i = cKDTree(np.vstack(xy)).query(m["v"][:, :2])
        fields[key] = np.concatenate(val)[i]
    f = os.path.join(here, "ref", tag + ".npz")
    if mode == "save":
        np.savez(f, **fields); print("saved", f)
    else:
        ref = np.load(f)
        diffs = {k: float(np.abs(fields[k] - ref[k]).max()) for k in fields}
        same = all(v == 0.0 for v in diffs.values())
        bad += not same
        print("%-22s %s %s" % (tag, "IDENTICAL" if same else "DIFFERENT", diffs))
os.remove(os.path.join(here, "_ref.yml"))
sys.exit(1 if bad else 0)
