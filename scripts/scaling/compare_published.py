#!/usr/bin/env python3
"""
Compare a new scaling sweep with the sweep published in the user guide before
November 2026 (``docs/user_guide/scaling/scaling_<res>km.csv``).

The published sweeps timed the whole run of a few steps, the first step (solver
set-up) included (``run_wall_s``). The new records keep the wall time of every
step, so the like-for-like value is the sum of the new run's first
``--old-steps`` steps; the table also gives the new median step.

    python compare_published.py scaling_10km_default --res 10 [--old-steps 3]
        [--png compare_10km.png]

The step count of the published sweeps is not stored in their CSV: give it with
``--old-steps`` (3 in the worked example of scripts/scaling/README.md). Use the
same input and time step as the published sweep, or the comparison is not
like-for-like.
"""

import argparse
import csv
import glob
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
PUBLISHED = os.path.normpath(os.path.join(HERE, "..", "..", "docs", "user_guide", "scaling"))


def load_new(indir):
    recs = []
    for path in sorted(glob.glob(os.path.join(indir, "scaling_p*.json"))):
        recs.append(json.load(open(path)))
    recs.sort(key=lambda r: r["nranks"])
    return recs


def load_old(res):
    path = os.path.join(PUBLISHED, "scaling_%dkm.csv" % res)
    rows = list(csv.DictReader(open(path)))
    return {int(r["nranks"]): r for r in rows}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("indir", help="folder with the new scaling_p*.json records")
    ap.add_argument("--res", type=int, required=True, help="mesh resolution in km (10, 8, 5)")
    ap.add_argument("--old-steps", type=int, default=3,
                    help="steps of the published sweep (default 3)")
    ap.add_argument("--png", default=None, help="write a comparison figure")
    a = ap.parse_args(argv)

    new = load_new(a.indir)
    if not new:
        raise SystemExit("no scaling_p*.json in %s" % a.indir)
    old = load_old(a.res)
    k = a.old_steps

    print("%d km: published sweep (first %d steps, set-up step included) vs new code"
          % (a.res, k))
    print("| ranks | published (s) | new, first %d steps (s) | published / new "
          "| new median step (s) | published RSS max (GB) | new RSS rank 0 / others (GB) |" % k)
    print("|---:|---:|---:|---:|---:|---:|---:|")
    pts = []
    for r in new:
        p = r["nranks"]
        sw = r.get("step_wall_s") or []
        first = sum(sw[:k]) if len(sw) >= k else float("nan")
        o = old.get(p)
        ot = float(o["run_wall_s"]) if o else float("nan")
        orss = float(o["rss_max_mb_per_rank"]) / 1024.0 if o else float("nan")
        med = r.get("step_median_s") or float("nan")
        print("| %d | %.1f | %.1f | %.2f | %.2f | %.1f | %.1f / %.1f |" % (
            p, ot, first, ot / first if first == first and first > 0 else float("nan"),
            med, orss, r.get("rss_rank0_mb", float("nan")) / 1024.0,
            r.get("rss_other_max_mb", float("nan")) / 1024.0))
        pts.append((p, ot, first, med))

    if a.png:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6.5, 4.6))
        po = sorted(old)
        ax.plot(po, [float(old[p]["run_wall_s"]) for p in po], "o--", color="0.45",
                label="published (before Nov 2026), %d steps" % k)
        ax.plot([q[0] for q in pts], [q[2] for q in pts], "o-", color="#1b6ca8",
                label="new code, first %d steps" % k)
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.set_xticks([q[0] for q in pts])
        ax.set_xticklabels([str(q[0]) for q in pts], rotation=45, ha="right")
        ax.set_xlabel("MPI ranks")
        ax.set_ylabel("wall time (s)")
        ax.set_title("%d km global mesh" % a.res)
        ax.grid(True, which="both", alpha=0.3)
        ax.legend()
        fig.tight_layout()
        fig.savefig(a.png, dpi=150)
        print("wrote", a.png)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
