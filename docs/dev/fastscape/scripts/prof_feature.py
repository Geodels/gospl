"""Profile a goSPL run on one rank: per-phase time (profiler phases) and the
goSPL functions with the largest own and cumulative time, over the steps after
the first (the first sets up solvers and caches).

    PYTHONPATH=../.wtsite python prof_feature.py input.yml [ntop]
"""
import cProfile
import pstats
import sys
import time

from gospl.model import Model

yml = sys.argv[1]
ntop = int(sys.argv[2]) if len(sys.argv) > 2 else 35
m = Model(yml, verbose=False, showlog=False)
steps = int(round((m.tEnd - m.tNow) / m.dt))
# first step outside the profile
end = m.tEnd
m.tEnd = m.tNow + m.dt
m.runProcesses()
m.tEnd = end
pr = cProfile.Profile()
t0 = time.perf_counter()
pr.enable()
m.runProcesses()
pr.disable()
wall = time.perf_counter() - t0
n = max(1, steps - 1)
print("wall per step %.3f s over %d steps" % (wall / n, n))
st = pstats.Stats(pr)
st.stats = {k: v for k, v in st.stats.items() if "gospl" in k[0] or k[0] == "~"}
print("---- cumulative (gospl functions), s per step")
for (f, l, fn), (cc, nc, tt, ct, _) in sorted(st.stats.items(), key=lambda kv: -kv[1][3])[:ntop]:
    print("%8.3f %8.3f  %6d  %s:%d %s" % (ct / n, tt / n, nc // n, f.split("gospl/")[-1], l, fn))
print("---- own time (incl. compiled calls made from it), s per step")
for (f, l, fn), (cc, nc, tt, ct, _) in sorted(st.stats.items(), key=lambda kv: -kv[1][2])[:20]:
    print("%8.3f  %6d  %s:%d %s" % (tt / n, nc // n, f.split("gospl/")[-1], l, fn))
m.destroy()
