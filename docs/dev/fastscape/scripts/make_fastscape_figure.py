"""Figure: goSPL (1 and 4 ranks) vs FastScape (serial), time per step.

    python make_fastscape_figure.py [--variant default|reuse|linreuse] [--out fig.png]

goSPL times: compare_sweep.log (goSPL 4a49db3, frozen snapshot, median step of
21 steps). FastScape times: compare_final.log (fastscapelib-fortran 2.8.4,
same machine, unchanged since). Both on the same meshes and options (RESULTS.md).
"""
import argparse
import collections
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
# logs next to the scripts in the benchmark folder, in ../logs in docs/dev/fastscape
if not os.path.exists(os.path.join(here, "compare_final.log")):
    here = os.path.join(here, "..", "logs")
ap = argparse.ArgumentParser()
ap.add_argument("--variant", default="default")
ap.add_argument("--out", default=os.path.join(here, "fig_fastscape_comparison.png"))
ap.add_argument("--ranks", default="1,4", help="goSPL rank counts to show, e.g. 4 or 1,4")
a = ap.parse_args()

SCEN = ["base", "mfd", "ed", "flex", "marine", "all", "dual"]
LABEL = {"base": "base\n(SFD)", "mfd": "MFD", "ed": "erosion +\ndeposition", "flex": "flexure",
         "marine": "marine", "all": "all\noptions", "dual": "dual\nlithology"}

fs = collections.defaultdict(list)
for line in open(os.path.join(here, "compare_final.log")):
    p = line.split()
    if len(p) >= 7 and p[5] == "FastScape" and p[6] != "FAILED":
        fs[(p[0], p[1])].append(float(p[6]))
fs = {k: float(np.mean(v)) for k, v in fs.items()}

gs = {}
for line in open(os.path.join(here, "compare_sweep.log")).readlines() + (
        open(os.path.join(here, "compare_sweep_np8.log")).readlines()
        if os.path.exists(os.path.join(here, "compare_sweep_np8.log")) else []):
    p = line.split()
    if len(p) >= 5 and p[4] != "FAILED":
        size = p[0].split("_")[1]
        gs[(size, p[1], int(p[2][2:]), p[3])] = float(p[4])

# Palette (dataviz reference palette): FastScape a categorical hue, goSPL rank
# counts one ordinal blue ramp (light -> dark = more ranks).
C_FS = "#eb6834"
C_NP = {1: "#86b6ef", 4: "#2a78d6", 8: "#104281"}
NPS = tuple(int(v) for v in a.ranks.split(","))
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"

plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "text.color": INK})
fig, axs = plt.subplots(2, 2, figsize=(10.5, 6.6), sharey="row", facecolor=SURF,
                        gridspec_kw={"height_ratios": [1.25, 1.0]})
x = np.arange(len(SCEN))
w = 0.26
for j, size in enumerate(["100k", "500k"]):
    ax, axr = axs[0, j], axs[1, j]
    for ax_ in (ax, axr):
        ax_.set_facecolor(SURF)
        ax_.grid(axis="y", color=GRID, lw=0.6, which="both")
        ax_.set_axisbelow(True)
        for s in ("top", "right"):
            ax_.spines[s].set_visible(False)
    tf = np.array([fs.get((size, s), np.nan) for s in SCEN])
    off0 = -(len(NPS)) * w / 2.0
    ax.bar(x + off0, tf, w * 0.92, color=C_FS, label="FastScape (1 core)")
    for k, npr in enumerate(NPS):
        def pick(s_):
            if a.variant != "fastest":
                return gs.get((size, s_, npr, a.variant), np.nan)
            for v in ("linreuse", "reuse", "default"):
                if (size, s_, npr, v) in gs:
                    return gs[(size, s_, npr, v)]
            return np.nan
        tg = np.array([pick(s) for s in SCEN])
        ax.bar(x + off0 + (k + 1) * w, tg, w * 0.92, color=C_NP[npr],
               label="goSPL, %d rank%s" % (npr, "" if npr == 1 else "s"))
        r = tg / tf
        axr.bar(x + (k - (len(NPS) - 1) / 2.0) * w, r, w * 0.92, color=C_NP[npr])
        if npr == NPS[-1]:
            for xi, ri in zip(x, r):
                if np.isfinite(ri):
                    axr.text(xi + (k - (len(NPS) - 1) / 2.0) * w, ri * 1.06, "%.1f" % ri, ha="center",
                             va="bottom", fontsize=7, color=INK2)
    ax.set_yscale("log")
    axr.set_yscale("log")
    ax.set_ylim(0.01, 10.0)
    axr.set_ylim(0.5, 30.0)
    for ax_ in (ax, axr):
        ax_.set_xlim(-0.6, len(SCEN) - 0.4)
    axr.axhline(1.0, color=C_FS, lw=1.2)
    nodes = "100,489" if size == "100k" else "501,264"
    ax.set_title("%s nodes" % nodes, fontsize=10, color=INK, loc="left")
    ax.set_xticks(x, [""] * len(SCEN))
    axr.set_xticks(x, [LABEL[s] for s in SCEN])
    if j == 0:
        ax.set_ylabel("time per step (s)")
        axr.set_ylabel("goSPL time / FastScape time\n(orange line: equal)")
h, l = axs[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", ncol=len(NPS) + 1, frameon=False, bbox_to_anchor=(0.5, 1.0))
var = {"default": "default settings",
       "reuse": "goSPL with domain: reuseflow",
       "linreuse": "goSPL with marineSolver: linear and domain: reuseflow",
       "fastest": "goSPL's fastest configuration (marineSolver: linear + reuseflow for "
                  "marine/all/dual, reuseflow for erosion + deposition, default otherwise)"}[a.variant]
import textwrap
cap = textwrap.fill("Median time of a step over 21 steps of 1 kyr, %s; Apple M4 Max. "
                    "Labels: %d-rank ratio." % (var, NPS[-1]), 150)
fig.text(0.5, 0.005, cap, ha="center", va="bottom", fontsize=7.5, color=INK2)
fig.tight_layout(rect=(0, 0.035 if "\n" in cap else 0.02, 1, 0.95))
fig.savefig(a.out, dpi=200, facecolor=SURF)
print("wrote", a.out)
