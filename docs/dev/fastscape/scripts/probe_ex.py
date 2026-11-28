"""Per-step sweep vs rounds on a goSPL-examples input (from the same state each step).
    cd <example dir>; PYTHONPATH=.../.wtsite python probe_ex.py input.yml nsteps"""
import sys, yaml, numpy as np
from mpi4py import MPI
import gospl.sed.sedplex as sp
from gospl.model import Model
c = yaml.safe_load(open(sys.argv[1])); n = int(sys.argv[2])
c["time"]["end"] = float(c["time"]["start"]) + n * float(c["time"]["dt"]); c["time"]["tout"] = c["time"]["end"] - float(c["time"]["start"])
c["output"] = {"dir": "/tmp/probe_ex_out", "makedir": False}
yaml.safe_dump(c, open("/tmp/probe_ex.yml", "w"))
orig = sp.SEDMesh._distributeSediment
k = [0]
def both(self, hl):
    snap = (self.lsink.copy(), self.pitVol.copy(), self.sedFilled.copy(), self.vSedLocal.getArray().copy(),
            self.vSedFLocal.getArray().copy(), None if getattr(self, "_closedDepo", None) is None else 1)
    res = {}
    for on in (False, True):
        self.lsink = snap[0].copy(); self.pitVol = snap[1].copy(); self.sedFilled = snap[2].copy()
        self.vSedLocal.setArray(snap[3]); self.vSedFLocal.setArray(snap[4])
        self._sedSweepOn = on; self._sedSweepPasses = 0
        orig(self, hl)
        cd = self._closedDepo.copy()
        res[on] = (self.pitVol.copy(), cd, self._sedSweepPasses, self.vSedLocal.getArray().copy())
    cap = self.pitParams[:, 0]
    kr, ks = (cap - res[False][0]).clip(0).sum(), (cap - res[True][0]).clip(0).sum()
    own = self.inIDs == 1
    cr, cs = MPI.COMM_WORLD.allreduce(float(res[False][1][own].sum())), MPI.COMM_WORLD.allreduce(float(res[True][1][own].sum()))
    k[0] += 1
    if MPI.COMM_WORLD.rank == 0 and (abs(ks - kr) > 1e-6 * max(kr, 1) or abs(cs - cr) > 1e-6 * max(cr, 1) or k[0] % 10 == 0):
        print("step %3d kept rounds %.4e sweep %.4e | closed rounds %.4e sweep %.4e | passes %d | npits %d" % (k[0], kr, ks, cr, cs, res[True][2], len(cap)), flush=True)
    # continue with the rounds
    self._sedSweepOn = False
sp.SEDMesh._distributeSediment = both
m = Model("/tmp/probe_ex.yml", verbose=False, showlog=False); m.runProcesses(); m.destroy()
