"""Run-to-run determinism probe: run K steps of an input (with --yaml edits),
gather elevation and discharge in input-mesh order on rank 0, print a hash.

    mpirun -n 4 python scripts/det_probe.py input.yml K [SECTION.KEY=VALUE ...]

With DET_SAVE=prefix the gathered fields are also saved (prefix_elev.npy,
prefix_FA.npy) for a comparison. Run it twice: different hashes at the same rank count mean the run is not
reproducible (see AGENTS.md > Known bugs, flat flexure).
"""
import hashlib
import os
import sys
import tempfile

import numpy as np
from mpi4py import MPI

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "scaling"))
from run_scaling import _write_job_yaml  # noqa: E402
from gospl.model import Model  # noqa: E402

comm = MPI.COMM_WORLD
inp, k, sets = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
tmp = None
if comm.rank == 0:
    tmp = tempfile.mkdtemp(prefix="det_")
    _write_job_yaml(inp, os.path.join(tmp, "in.yml"), sets, os.path.join(tmp, "out"))
tmp = comm.bcast(tmp, root=0)
m = Model(os.path.join(tmp, "in.yml"), verbose=False, showlog=False)
m.tEnd = min(m.tEnd, m.tStart + k * m.dt)
m.saveTime = m.saveStrat = 1e20
m.runProcesses()
own = np.zeros(m.lpoints, dtype=bool)
own[m.glIDs] = True
ids = m.locIDs[own]
out = {}
for name, vec in (("elev", m.hLocal), ("FA", m.FAL)):
    a = vec.getArray()[own]
    allids = comm.gather(ids, root=0)
    alla = comm.gather(a, root=0)
    if comm.rank == 0:
        i = np.concatenate(allids)
        v = np.concatenate(alla)
        full = np.zeros(i.max() + 1)
        full[i] = v
        out[name] = hashlib.sha1(full.tobytes()).hexdigest()[:12]
        if os.environ.get("DET_SAVE"):
            np.save(os.environ["DET_SAVE"] + "_%s.npy" % name, full)
m.destroy()
if comm.rank == 0:
    print("HASH", " ".join("%s=%s" % kv for kv in out.items()), " ".join(sets), flush=True)
