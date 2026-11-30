#!/usr/bin/env python3
"""
Figure of the strong-scaling sweeps re-measured on Gadi with the November 2026
code (docs/user_guide/hpc_scaling.rst, section "Re-measured with the November
2026 code"), from ``compare_published.csv`` in this folder:

  one panel per global mesh: the wall time of the first three steps (set-up
  step included) of the published sweep and of the new code, and the median
  step time of the new code, against the MPI rank count (log-log), with the
  ideal 1/p line from the smallest rank count of the new sweep.

    python docs/user_guide/scaling/nov2026/make_figures.py

writes ``docs/images/scaling_nov2026.png``. ``compare_published.csv`` comes
from the sweep records (``scaling_p*.json``) of ``scripts/scaling/campaign.sh``
and the published CSVs (``../scaling_<N>km.csv``).

It also writes ``docs/images/scaling_phases_nov2026.png``: the per-phase wall
time per step (each phase's total over the run, mean over the ranks, divided
by the number of steps, the set-up step included) against the rank count, one
panel per mesh, from the sweep summaries ``scaling_<N>km.csv`` here
(``scripts/scaling/analyze_scaling.py``), with the phases and colours of the
published figure (``../make_scaling_figure.py``).
"""
import csv
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter, ScalarFormatter  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "..", "..", "images", "scaling_nov2026.png"))

# fixed series colours (identity follows the series, not its rank)
C_PUB = "#7a7a7a"
C_NEW3 = "#1f5fa8"
C_MED = "#d1600f"


def load():
    data = {}
    for r in csv.DictReader(open(os.path.join(HERE, "compare_published.csv"))):
        d = data.setdefault(int(r["res_km"]), {"pub": [], "new3": [], "med": []})
        n = int(r["nranks"])
        if r["published_3steps_s"]:
            d["pub"].append((n, float(r["published_3steps_s"])))
        if r["new_3steps_s"]:
            d["new3"].append((n, float(r["new_3steps_s"])))
        if r["new_median_step_s"]:
            d["med"].append((n, float(r["new_median_step_s"])))
    return data


def phase_figure():
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "msf", os.path.join(HERE, "..", "make_scaling_figure.py"))
    msf = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(msf)
    cmap = plt.get_cmap("tab10")
    colours = {col: cmap(i) for i, (col, _) in enumerate(msf.PHASES)}
    files = sorted((f for f in os.listdir(HERE) if f.startswith("scaling_") and f.endswith("km.csv")),
                   key=lambda f: -int("".join(c for c in f if c.isdigit())))
    fig, axes = plt.subplots(1, len(files), figsize=(5.6 * len(files), 5.0), squeeze=False)
    for ax, f in zip(axes[0], files):
        km = int("".join(c for c in f if c.isdigit()))
        rows = sorted(csv.DictReader(open(os.path.join(HERE, f))), key=lambda r: int(r["nranks"]))
        p = [int(r["nranks"]) for r in rows]
        series = {col: [float(r[col]) / float(r["steps"]) for r in rows]
                  for col, _ in msf.PHASES if col in rows[0]}
        anchor = max(v[0] for v in series.values())
        ax.plot([p[0], p[-1]], [anchor, anchor * p[0] / p[-1]], "--", color="0.55",
                lw=1.0, zorder=0, label="ideal $\\propto 1/p$")
        for col, lbl in msf.PHASES:
            if col in series:
                ax.plot(p, series[col], "-o", color=colours[col], label=lbl, lw=1.6,
                        ms=5, mec="white", mew=0.5)
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        lt = msf._label_ticks(sorted(set(p)))
        ax.set_xticks(lt)
        ax.set_xticklabels([str(t) for t in lt], rotation=45, ha="right")
        ax.minorticks_off()
        ax.set_xlabel("MPI ranks (cores)")
        ax.set_title(msf.MESH.get(km, "%d km" % km))
        ax.grid(True, alpha=0.3)
    axes[0][0].set_ylabel("phase wall time per step (s)")
    axes[0][0].legend(frameon=True, framealpha=0.9, fontsize=9.5, loc="lower left")
    fig.tight_layout()
    out = os.path.normpath(os.path.join(HERE, "..", "..", "..", "images", "scaling_phases_nov2026.png"))
    fig.savefig(out, bbox_inches="tight", dpi=150)
    plt.close(fig)
    print("wrote", out)


def main():
    phase_figure()
    data = load()
    res = sorted(data, reverse=True)
    fig, axes = plt.subplots(1, len(res), figsize=(4.6 * len(res), 4.4))
    for ax, km in zip(axes, res):
        d = data[km]
        for key, col, ls, lab in (("pub", C_PUB, "--", "published, first 3 steps"),
                                  ("new3", C_NEW3, "-", "new code, first 3 steps"),
                                  ("med", C_MED, "-", "new code, median step")):
            if d[key]:
                x, y = zip(*sorted(d[key]))
                ax.plot(x, y, ls, color=col, lw=2, marker="o", ms=5, label=lab)
        if d["med"]:
            x, y = zip(*sorted(d["med"]))
            ax.plot([x[0], x[-1]], [y[0], y[0] * x[0] / x[-1]], ":", color=C_MED,
                    lw=1.2, label="ideal 1/p (median step)")
        ticks = sorted({n for k in ("pub", "new3", "med") for n, _ in d[k]})
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks(ticks)
        ax.set_xticklabels([str(t) for t in ticks], rotation=45)
        ax.minorticks_off()
        ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0)))
        ax.yaxis.set_major_formatter(ScalarFormatter())
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.grid(True, alpha=0.3)
        ax.set_title("%d km global mesh" % km)
        ax.set_xlabel("MPI ranks")
    axes[0].set_ylabel("wall time (s)")
    axes[0].legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(OUT, dpi=150)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
