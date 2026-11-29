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


def main():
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
