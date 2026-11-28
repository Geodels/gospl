"""Core goSPL timing (SPL + linear hillslope, uplift, uniform rain), with the
methodology of scripts/option_cost.py (feature branch copy option_cost_feat.py):
median wall time of the steps after the first from the --summary records,
peak RSS per rank (rank 0 and the largest other rank).

    python run_bench.py mesh_100k -n 1 --steps 21
"""
import argparse, json, os, subprocess, sys
import yaml
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import option_cost_feat as oc

def config(mesh, steps, dt, out):
    return {
        "name": "core benchmark (FastScape-like)",
        "domain": {"npdata": [mesh, "v", "c", "z"], "flowdir": 1, "bc": "oooo",
                   "seadepo": False, "nodep": True},
        "time": {"start": 0.0, "end": steps * dt, "tout": steps * dt, "dt": dt},
        "spl": {"K": 2.0e-5, "d": 0.0, "m": 0.5},
        "diffusion": {"hillslopeKa": 0.01, "hillslopeKm": 0.0},
        "sea": {"position": -1.0e3},
        "climate": [{"start": 0.0, "uniform": 1.0}],
        "tectonics": [{"start": 0.0, "end": 1.0e9, "upsub": [mesh, "t"]}],
        "output": {"dir": out, "makedir": False},
    }

def scenario(cfg, name):
    """Options shared with FastScape (see RESULTS.md, scenarios)."""
    if name in ("mfd", "all"):
        cfg["domain"]["flowdir"] = 6
    if name in ("ed", "marine", "all", "dual"):
        cfg["domain"]["nodep"] = False
    if name in ("ed", "all"):
        cfg["spl"]["G"] = 1.0
    if name in ("marine", "all", "dual"):
        cfg["domain"]["seadepo"] = True
        cfg["sea"]["position"] = 0.0
        cfg["diffusion"].update({"hillslopeKm": 10.0, "nonlinKm": 10.0})
        if os.environ.get("MARINE_SOLVER"):
            cfg["diffusion"]["marineSolver"] = os.environ["MARINE_SOLVER"]
        if os.environ.get("PICARD_DIFF"):
            cfg["diffusion"]["picardDiff"] = float(os.environ["PICARD_DIFF"])
        if os.environ.get("PICARD_ITS"):
            cfg["diffusion"]["picardIts"] = int(os.environ["PICARD_ITS"])
        if os.environ.get("PICARD_SUB"):
            cfg["diffusion"]["picardSub"] = int(os.environ["PICARD_SUB"])
    if name in ("flex", "all"):
        cfg["flexure"] = {"method": "fem", "thick": 20000.0, "rhoc": 2650.0, "rhoa": 3300.0}
    if name == "dual":
        # two lithologies (FastScape: marine sand/silt with their own diffusivity)
        cfg["time"]["strat"] = 3000.0          # divides the 21 kyr output interval
        cfg["strata"] = {"dual": True, "coarse": {"phi0": 0.49, "z0": 3700.0},
                         "fine": {"phi0": 0.63, "z0": 1960.0, "k_factor": 1.0},
                         "bedrock_coarse_frac": 0.5, "fine_diff_factor": 2.0}
    if name in ("ed", "flex"):
        cfg["domain"]["seadepo"] = False
    if os.environ.get("SPL_K"):
        cfg["spl"]["K"] = float(os.environ["SPL_K"])
    if os.environ.get("REUSE_FLOW"):
        cfg["domain"]["reuseflow"] = True
    if os.environ.get("MARINE_EVERY"):
        cfg["diffusion"]["marineRouteEvery"] = int(os.environ["MARINE_EVERY"])
    return cfg

ap = argparse.ArgumentParser()
ap.add_argument("mesh"); ap.add_argument("-n", type=int, default=1)
ap.add_argument("--steps", type=int, default=21); ap.add_argument("--dt", type=float, default=1000.)
ap.add_argument("--scenario", default="base", choices=("base", "mfd", "ed", "marine", "flex", "all", "dual"))
a = ap.parse_args()
here = os.path.dirname(os.path.abspath(__file__))
tag = "%s_np%d" % (a.mesh, a.n) + ("" if a.scenario == "base" else "_" + a.scenario) + os.environ.get("TAG", "")
work = os.path.join(here, "runs", tag); os.makedirs(work, exist_ok=True)
# GOSPL_SNAPSHOT=dir: import goSPL from a frozen copy (package + compiled
# extension) instead of the editable checkout, so edits do not leak into a
# running benchmark.
PRELUDE = """import os, sys
_snap = os.environ.get("GOSPL_SNAPSHOT")
if _snap:
    sys.meta_path[:] = [m for m in sys.meta_path if type(m).__name__ != "MesonpyMetaFinder"]
    sys.path.insert(0, _snap)
"""
child = os.path.join(work, "_child.py"); open(child, "w").write(PRELUDE + oc._CHILD)
yml = os.path.join(here, "_%s.yml" % tag)
_cfg = scenario(config(a.mesh, a.steps, a.dt, os.path.join(work, "out")), a.scenario)
if os.environ.get("TOUT"):
    _cfg["time"]["tout"] = float(os.environ["TOUT"])
yaml.safe_dump(_cfg, open(yml, "w"), sort_keys=False)
summ, res = os.path.join(work, "summary.jsonl"), os.path.join(work, "res.json")
for f in (summ, res):
    if os.path.exists(f): os.remove(f)
r = subprocess.run(["mpirun", "-n", str(a.n), sys.executable, child, yml, summ, res],
                   cwd=here, capture_output=True, text=True)
if r.returncode != 0 or not os.path.exists(res):
    sys.exit("FAILED: " + (r.stderr or r.stdout)[-2000:])
d = json.load(open(res))
d["step_s"], d["phases"] = oc._stats(summ)
rows = [json.loads(l) for l in open(summ) if '"wall_s"' in l and '"end"' not in l]
d["first_step_s"] = rows[0]["wall_s"]; d["nsteps_timed"] = len(rows) - 1
json.dump(d, open(os.path.join(work, "result.json"), "w"), indent=1)
print("%s %s: %d nodes, np=%d | median step %.3f s over %d steps (first %.2f s) | init %.1f s | "
      "peak RSS rank0 %.0f MB, other ranks max %.0f MB | phases %s" % (
      a.mesh, a.scenario, d["mpoints"], a.n, d["step_s"], d["nsteps_timed"], d["first_step_s"], d["init_s"],
      d["rss0"] / 2**20, d["rss_other"] / 2**20,
      {k: round(v, 3) for k, v in sorted(d["phases"].items()) if v > 0}))
