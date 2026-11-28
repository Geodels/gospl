"""Markdown table: goSPL (1/4/8 ranks; default, reuseflow, linear+reuseflow)
vs FastScape (serial), median time per step, from compare_sweep.log and
compare_final.log.

    python make_fastscape_table.py
"""
import collections
import os

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
# logs next to the scripts in the benchmark folder, in ../logs in docs/dev/fastscape
if not os.path.exists(os.path.join(here, "compare_final.log")):
    here = os.path.join(here, "..", "logs")
SCEN = ["base", "mfd", "ed", "flex", "marine", "all", "dual"]
fs = collections.defaultdict(list)
fsm = {}
for line in open(os.path.join(here, "compare_final.log")):
    p = line.split()
    if len(p) >= 8 and p[5] == "FastScape" and p[6] != "FAILED":
        fs[(p[0], p[1])].append(float(p[6]))
        fsm[(p[0], p[1])] = p[7]
fs = {k: float(np.mean(v)) for k, v in fs.items()}
gs, mem = {}, {}
for line in open(os.path.join(here, "compare_sweep.log")).readlines() + (
        open(os.path.join(here, "compare_sweep_np8.log")).readlines()
        if os.path.exists(os.path.join(here, "compare_sweep_np8.log")) else []):
    p = line.split()
    if len(p) >= 6 and p[4] != "FAILED":
        size = p[0].split("_")[1]
        gs[(size, p[1], int(p[2][2:]), p[3])] = float(p[4])
        mem[(size, p[1], int(p[2][2:]), p[3])] = p[5]


def cell(size, s, npr, var):
    t = gs.get((size, s, npr, var))
    f = fs.get((size, s))
    if t is None or f is None:
        return "-"
    return "%.3f (%.1fx)" % (t, t / f)


print("| Nodes | Scenario | FastScape 1 core | goSPL 1 rank | 4 ranks | 8 ranks |")
print("|---|---|---|---|---|---|")
for size in ("100k", "500k"):
    for s in SCEN:
        print("| %s | %s | %.3f | %s | %s | %s |" % (
            size, s, fs.get((size, s), float("nan")),
            cell(size, s, 1, "default"), cell(size, s, 4, "default"), cell(size, s, 8, "default")))
print()
print("Options (goSPL, s/step and ratio to FastScape):")
print()
print("| Nodes | Scenario | ranks | default | reuseflow | linear + reuseflow |")
print("|---|---|---|---|---|---|")
for size in ("100k", "500k"):
    for s in ("ed", "marine", "all", "dual"):
        for npr in (1, 4, 8):
            lr = cell(size, s, npr, "linreuse") if s != "ed" else "n/a"
            print("| %s | %s | %d | %s | %s | %s |" % (
                size, s, npr, cell(size, s, npr, "default"), cell(size, s, npr, "reuse"), lr))
print()
print("Peak RSS (MB), goSPL rank 0 / largest other rank, default; FastScape:")
print()
print("| Nodes | Scenario | FastScape | goSPL 1 rank | 4 ranks | 8 ranks |")
print("|---|---|---|---|---|---|")
for size in ("100k", "500k"):
    for s in SCEN:
        print("| %s | %s | %s | %s | %s | %s |" % (
            size, s, fsm.get((size, s), "-"),
            *(mem.get((size, s, n, "default"), "-") for n in (1, 4, 8))))
