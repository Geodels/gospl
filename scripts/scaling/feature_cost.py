#!/usr/bin/env python3
"""
Cost of each feature variant of the campaign (campaign.sh, part ``features``)
against the same model without it: median step time, its ratio to the default
variant at the same rank count, the speedup between the smallest and largest
rank counts, memory of rank 0 and of the other ranks, and the phases that
grew most.

    python feature_cost.py <folder with scaling_<res>_<variant>/> --res 10km
        [--md feature_cost.md] [--png feature_cost.png]
"""

import argparse
import glob
import json
import os


def load(folder, res):
    out = {}
    for d in sorted(glob.glob(os.path.join(folder, "scaling_%s_*" % res))):
        v = os.path.basename(d)[len("scaling_%s_" % res):]
        recs = {}
        for f in glob.glob(os.path.join(d, "scaling_p*.json")):
            r = json.load(open(f))
            recs[r["nranks"]] = r
        if recs:
            out[v] = recs
    return out


def phase_steps(r):
    """Median per-step time of each phase, steps after the first (rank 0)."""
    sp = r.get("step_phases") or []
    later = sp[1:] if len(sp) > 1 else sp
    names = set(k for p in later for k in p)
    med = {}
    for n in names:
        vals = sorted(p.get(n, 0.0) for p in later)
        med[n] = vals[len(vals) // 2]
    return med


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("folder")
    ap.add_argument("--res", default="10km")
    ap.add_argument("--md", default=None)
    ap.add_argument("--png", default=None)
    a = ap.parse_args(argv)

    data = load(a.folder, a.res)
    if "default" not in data:
        raise SystemExit("no scaling_%s_default/ in %s" % (a.res, a.folder))
    base = data["default"]
    # the rank counts of the feature runs (the default sweep may have more)
    feat = set(p for v, recs in data.items() if v != "default" for p in recs)
    ranks = sorted((feat or set(base)) & set(base))
    lines = ["# Feature cost, %s mesh" % a.res, "",
             "Median step time (s) and ratio to the model without the feature, "
             "same rank count; memory in GB (rank 0 / largest other rank).", ""]
    hdr = "| variant | " + " | ".join("%d ranks" % p for p in ranks) + \
        " | speedup %d -> %d | memory at %d ranks | phases that grew most (s/step at %d ranks) |" % (
            ranks[0], ranks[-1], ranks[-1], ranks[-1])
    lines += [hdr, "|---" * (len(ranks) + 4) + "|"]
    ratios = {}
    for v in ["default"] + sorted(k for k in data if k != "default"):
        recs = data[v]
        cells, rr = [], []
        for p in ranks:
            r = recs.get(p)
            b = base.get(p)
            if not r or not r.get("step_median_s"):
                cells.append("-")
                rr.append(None)
                continue
            t = r["step_median_s"]
            ratio = t / b["step_median_s"] if b and b.get("step_median_s") else float("nan")
            cells.append("%.2f (%.2fx)" % (t, ratio))
            rr.append(ratio)
        ratios[v] = rr
        r0, r1 = recs.get(ranks[0]), recs.get(ranks[-1])
        sp = (r0["step_median_s"] / r1["step_median_s"]
              if r0 and r1 and r0.get("step_median_s") and r1.get("step_median_s") else float("nan"))
        mem = ("%.1f / %.1f" % (r1["rss_rank0_mb"] / 1024, r1["rss_other_max_mb"] / 1024)
               if r1 and "rss_rank0_mb" in r1 else "-")
        grew = "-"
        if r1 and base.get(ranks[-1]) and v != "default":
            pv, pb = phase_steps(r1), phase_steps(base[ranks[-1]])
            d = sorted(((pv.get(n, 0.0) - pb.get(n, 0.0), n) for n in set(pv) | set(pb)),
                       reverse=True)[:3]
            grew = ", ".join("%s +%.2f" % (n, x) for x, n in d if x > 0.005) or "-"
        lines.append("| %s | %s | %.2f | %s | %s |" % (v, " | ".join(cells), sp, mem, grew))
    text = "\n".join(lines)
    print(text)
    if a.md:
        open(a.md, "w").write(text + "\n")

    if a.png:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
        vs = [v for v in ratios if v != "default"]
        x = np.arange(len(vs))
        w = 0.8 / len(ranks)
        blues = ["#9ecae1", "#4292c6", "#08519c", "#08306b"]
        fig, ax = plt.subplots(figsize=(max(6.5, 0.9 * len(vs) + 2), 4.2))
        for i, p in enumerate(ranks):
            vals = [ratios[v][i] if ratios[v][i] is not None else np.nan for v in vs]
            ax.bar(x + (i - (len(ranks) - 1) / 2) * w, vals, w * 0.92,
                   color=blues[i % len(blues)], label="%d ranks" % p)
        ax.axhline(1.0, color="0.4", lw=1.0, ls="--")
        ax.set_xticks(x)
        ax.set_xticklabels(vs, rotation=30, ha="right")
        ax.set_ylabel("step time / step time without the feature")
        ax.set_title("Cost of the features, %s global mesh" % a.res)
        ax.grid(True, axis="y", alpha=0.3)
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(a.png, dpi=150)
        print("wrote", a.png)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
