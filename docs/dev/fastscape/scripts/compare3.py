"""Attribution of the example differences: for the inputs rerun with the
feature branch as it is (examples_runs_feat.jsonl), compare
  feature branch vs stored output (changes made before the merge) and
  merged branch vs feature branch (the merge itself),
last output step, erosion/deposition (erodep) and elevation, at 4 ranks.

    python compare3.py
"""
import json
import os

from compare_examples import last_step, load
from scipy.spatial import cKDTree
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
merged = {json.loads(l)["input"]: json.loads(l) for l in open(os.path.join(HERE, "examples_runs.jsonl"))}
feat = {json.loads(l)["input"]: json.loads(l) for l in open(os.path.join(HERE, "examples_runs_feat.jsonl"))}


def diff(a_dir, b_dir):
    s = min(last_step(a_dir), last_step(b_dir))
    xa, A = load(a_dir, s)
    xb, B = load(b_dir, s)
    _, i = cKDTree(xa).query(xb)
    a, b = A["erodep"][i], B["erodep"]
    ea, eb = A["elev"][i], B["elev"]
    rel = np.sqrt(np.mean((a - b) ** 2)) / max(np.sqrt(np.mean(b ** 2)), 1e-30)
    dep = a[a > 0].sum() / b[b > 0].sum() if (b > 0).any() else float("nan")
    return 100 * rel, np.sqrt(np.mean((ea - eb) ** 2)), dep


print("| Example | input | feature vs stored: erodep rms % / elev rms m / deposit ratio "
      "| merged vs feature: erodep rms % / elev rms m / deposit ratio | merged time / feature time |")
print("|---|---|---|---|---|")
for k, f in feat.items():
    if f.get("rc") or k not in merged:
        continue
    m = merged[k]
    r1 = diff(f["output"], f["ref_output"])
    r2 = diff(m["output"], f["output"])
    ex, inp = k.split("/")[1], os.path.basename(k).replace(".yml", "")
    print("| %s | %s | %.1f %% / %.2f / %.3f | %.1f %% / %.2f / %.3f | %.2f |" % (
        ex, inp, *r1, *r2, m["wall_s"] / f["wall_s"]))
