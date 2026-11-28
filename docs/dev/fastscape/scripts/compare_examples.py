"""Compare the rerun goSPL-examples outputs (run_examples.py) with the outputs
already in goSPL-examples: last output step, nodes matched by coordinates.

    python compare_examples.py            # all finished runs -> examples_compare.jsonl
    python compare_examples.py --table    # markdown table from examples_compare.jsonl
"""
import glob
import json
import os
import sys

import h5py
import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, "examples_runs.jsonl")
OUTF = os.path.join(HERE, "examples_compare.jsonl")
FIELDS = ("elev", "erodep")


def last_step(d):
    st = [int(f.split("gospl.")[1].split(".")[0]) for f in glob.glob(os.path.join(d, "h5", "gospl.*.p0.h5"))]
    return max(st) if st else None


def load(d, step):
    nproc = len(glob.glob(os.path.join(d, "h5", "topology.p*.h5")))
    xyz, F = [], {k: [] for k in FIELDS}
    for p in range(nproc):
        xyz.append(h5py.File(os.path.join(d, "h5", "topology.p%d.h5" % p), "r")["coords"][:])
        h = h5py.File(os.path.join(d, "h5", "gospl.%d.p%d.h5" % (step, p)), "r")
        for k in FIELDS:
            if k in h:
                F[k].append(h[k][:].ravel())
    xyz = np.vstack(xyz)
    return xyz, {k: np.concatenate(v) for k, v in F.items() if v}


def compare(rec):
    a_dir, b_dir = rec["output"], rec["ref_output"]
    sa, sb = last_step(a_dir), last_step(b_dir)
    out = {"input": rec["input"], "step_new": sa, "step_ref": sb}
    if sa is None or sb is None or sa != sb:
        out["note"] = "missing or different last step"
        if sa is None or sb is None:
            return out
        s = min(sa, sb)
        sa = sb = s
    xa, A = load(a_dir, sa)
    xb, B = load(b_dir, sb)
    d, i = cKDTree(xa).query(xb)          # new values in the reference node order
    # duplicates (ghosts) are fine: same coordinates carry the same value
    out["n"] = int(len(xb))
    out["match_maxdist"] = float(d.max())
    for k in FIELDS:
        if k in A and k in B:
            a, b = A[k][i], B[k]
            df = a - b
            out[k + "_rms"] = float(np.sqrt(np.mean(df ** 2)))
            out[k + "_max"] = float(np.abs(df).max())
            out[k + "_ref_rms"] = float(np.sqrt(np.mean(b ** 2)))
    if "erodep" in A and "erodep" in B:
        a, b = A["erodep"][i], B["erodep"]
        out["dep_ratio"] = float(a[a > 0].sum() / b[b > 0].sum()) if (b > 0).any() else None
        out["ero_ratio"] = float(a[a < 0].sum() / b[b < 0].sum()) if (b < 0).any() else None
    return out


def table():
    runs = {json.loads(l)["input"]: json.loads(l) for l in open(RUNS) if l.strip()}
    cmp = {json.loads(l)["input"]: json.loads(l) for l in open(OUTF) if l.strip()}
    print("| Example | input | nodes | steps | total (min) | per step (s) | erodep rms diff / ref rms | elev rms diff (m) | deposit ratio | erosion ratio |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for k, r in runs.items():
        c = cmp.get(k, {})
        ex, inp = k.split("/")[1], os.path.basename(k).replace(".yml", "")
        rel = (c.get("erodep_rms", float("nan")) / c["erodep_ref_rms"]) if c.get("erodep_ref_rms") else float("nan")
        fmt = lambda v, f: (f % v) if isinstance(v, (int, float)) and v is not None else "-"
        print("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
            ex, inp, fmt(r.get("mpoints"), "%d"), fmt(r.get("steps"), "%d"),
            fmt(r["wall_s"] / 60.0, "%.1f"), fmt(r.get("step_median_s"), "%.2f"),
            fmt(100 * rel, "%.1f %%"), fmt(c.get("elev_rms"), "%.2f"),
            fmt(c.get("dep_ratio"), "%.3f"), fmt(c.get("ero_ratio"), "%.3f")))


if __name__ == "__main__":
    if "--table" in sys.argv:
        table()
        sys.exit(0)
    done = set()
    if os.path.exists(OUTF):
        done = {json.loads(l)["input"] for l in open(OUTF) if l.strip()}
    for l in open(RUNS):
        rec = json.loads(l)
        if rec["input"] in done or rec.get("rc"):
            continue
        try:
            out = compare(rec)
        except Exception as e:  # noqa: BLE001
            out = {"input": rec["input"], "error": repr(e)}
        open(OUTF, "a").write(json.dumps(out) + "\n")
        print(out["input"], {k: (round(v, 4) if isinstance(v, float) else v) for k, v in out.items() if k != "input"}, flush=True)
