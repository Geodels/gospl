"""Rerun the goSPL-examples inputs with the merged branch (perf/feat-merge) on N
ranks and record the run durations; outputs go to bench_feature/examples/, the
goSPL-examples folders are not written to.

    python run_examples.py [-n 4] [--only Local-examples] [--skip-done]

One line per input in examples_runs.jsonl: total wall time (set-up included),
set-up time, median time per step (from the --summary record, steps after the
first), steps, nodes, peak RSS (rank 0 / max other rank), return code.
"""
import argparse
import glob
import json
import os
import subprocess
import sys
import time

import yaml

EX = "/Users/tsalles/Workspace/goSPL-examples"
HERE = os.path.dirname(os.path.abspath(__file__))
SITE = os.path.join(HERE, "..", ".wtsite")
OUT = os.path.join(HERE, "examples")
LOG = os.path.join(HERE, "examples_runs.jsonl")

CHILD = r'''
import json, resource, sys, time
from mpi4py import MPI
t0 = time.perf_counter()
from gospl.model import Model
m = Model(sys.argv[1], verbose=False, showlog=False, summary=sys.argv[2])
t1 = time.perf_counter()
m.runProcesses()
t2 = time.perf_counter()
npts = m.mpoints
m.destroy()
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
allr = MPI.COMM_WORLD.gather(rss, root=0)
if MPI.COMM_WORLD.rank == 0:
    json.dump({"setup_s": t1 - t0, "run_s": t2 - t1, "mpoints": int(npts),
               "rss0_mb": allr[0] / 2**20,
               "rss_other_mb": (max(allr[1:]) if len(allr) > 1 else allr[0]) / 2**20},
              open(sys.argv[3], "w"))
'''


def main():
    global OUT, LOG
    ap = argparse.ArgumentParser()
    ap.add_argument("-n", type=int, default=4)
    ap.add_argument("--only", default=None)
    ap.add_argument("--skip-done", action="store_true")
    ap.add_argument("--site", default=SITE, help="sitecustomize folder selecting the code")
    ap.add_argument("--log", default=LOG)
    ap.add_argument("--outdir", default=OUT)
    ap.add_argument("--inputs", default=None, help="comma-separated relative inputs")
    ap.add_argument("--picarddiff", type=float, default=None, help="set diffusion: picardDiff")
    a = ap.parse_args()
    OUT, LOG = a.outdir, a.log
    os.makedirs(OUT, exist_ok=True)
    child = os.path.join(HERE, "_examples_child.py")
    open(child, "w").write(CHILD)
    done = set()
    if a.skip_done and os.path.exists(LOG):
        done = {json.loads(l)["input"] for l in open(LOG) if l.strip()}
    ymls = sorted(glob.glob(os.path.join(EX, "Local-examples", "*", "input*.yml"))) + \
        sorted(glob.glob(os.path.join(EX, "Global-examples", "*", "input*.yml")))
    for yml in ymls:
        rel = os.path.relpath(yml, EX)
        if a.only and not rel.startswith(a.only):
            continue
        if a.inputs and rel not in a.inputs.split(","):
            continue
        if rel in done:
            continue
        d = os.path.dirname(yml)
        c = yaml.safe_load(open(yml))
        name = (c.get("output") or {}).get("dir", "out")
        tag = rel.replace("/", "__").replace(".yml", "")
        odir = os.path.join(OUT, tag)
        c.setdefault("output", {})["dir"] = os.path.join(odir, os.path.basename(name))
        if a.picarddiff is not None:
            c.setdefault("diffusion", {})["picardDiff"] = a.picarddiff
        c["output"]["makedir"] = False
        ymlr = os.path.join(OUT, tag + ".yml")
        yaml.safe_dump(c, open(ymlr, "w"), sort_keys=False)
        summ = os.path.join(OUT, tag + ".jsonl")
        res = os.path.join(OUT, tag + ".res.json")
        for f in (summ, res):
            if os.path.exists(f):
                os.remove(f)
        env = dict(os.environ, PYTHONPATH=a.site)
        t = time.perf_counter()
        r = subprocess.run(["mpirun", "-n", str(a.n), sys.executable, child, ymlr, summ, res],
                           cwd=d, env=env, capture_output=True, text=True)
        wall = time.perf_counter() - t
        rec = {"input": rel, "ranks": a.n, "rc": r.returncode, "wall_s": wall,
               "output": c["output"]["dir"], "ref_output": os.path.join(d, name)}
        if os.path.exists(res):
            rec.update(json.load(open(res)))
        if os.path.exists(summ):
            st = [json.loads(l)["wall_s"] for l in open(summ)
                  if '"wall_s"' in l and '"end"' not in l]
            if len(st) > 1:
                s = sorted(st[1:])
                rec["step_median_s"] = s[len(s) // 2]
                rec["steps"] = len(st)
        if r.returncode:
            rec["stderr"] = r.stderr[-1500:]
        open(LOG, "a").write(json.dumps(rec) + "\n")
        print("%-70s rc=%d wall %.1f s step %.3f s" % (
            rel, r.returncode, wall, rec.get("step_median_s", float("nan"))), flush=True)


if __name__ == "__main__":
    main()
