"""Run both continental cascades (iterative rounds and the one-pass sweep)
from the same state at every sedChange and compare what they produce.

    mpirun -n N python probe_sweep.py <mesh> <scenario> <steps>

The run continues with the iterative result, so the comparison is per step
on the reference trajectory.
"""
import os, sys, yaml
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
_src = open(os.path.join(here, "run_bench.py")).read()
exec(_src.split("ap = argparse")[0])
from mpi4py import MPI
import gospl.sed.sedplex as sp
from gospl.model import Model

mesh, sc, steps = sys.argv[1], sys.argv[2], int(sys.argv[3])
rank = MPI.COMM_WORLD.rank
out = os.path.join(here, "runs", "probe_sweep_%s_%s_np%d" % (mesh, sc, MPI.COMM_WORLD.size))
cfg = config(mesh, steps, 1000.0, out)
cfg = scenario(cfg, sc)
if os.environ.get("PROBE_G"):
    cfg["spl"]["G"] = float(os.environ["PROBE_G"])
    cfg["domain"]["nodep"] = False
yml = out + ".yml"
if rank == 0:
    yaml.safe_dump(cfg, open(yml, "w"), sort_keys=False)
MPI.COMM_WORLD.Barrier()

orig = sp.SEDMesh._distributeSediment
REC = []


def wrapped(self, hl):
    snap = dict(lsink=self.lsink.copy(), pitVol=self.pitVol.copy(),
                sedFilled=self.sedFilled.copy(),
                vs=self.vSedLocal.getArray().copy(),
                vf=self.vSedFLocal.getArray().copy())
    res = {}
    for on in (True, False):
        self.lsink = snap["lsink"].copy()
        self.pitVol = snap["pitVol"].copy()
        self.sedFilled = snap["sedFilled"].copy()
        self.vSedLocal.setArray(snap["vs"])
        self.vSedFLocal.setArray(snap["vf"])
        self._sedSweepOn = on
        ma = self.maxarea.copy()
        if not on and os.environ.get("NOTHR"):
            self.maxarea[:] = 0.0
        t = MPI.Wtime()
        orig(self, hl)
        self.maxarea[:] = ma
        t = MPI.Wtime() - t
        own = self.inIDs == 1
        res[on] = dict(pitVol=self.pitVol.copy(), sedFilled=self.sedFilled[own].copy(),
                       vs=self.vSedLocal.getArray()[own].copy(),
                       vf=self.vSedFLocal.getArray()[own].copy(),
                       cd=self._closedDepo[own].copy(), t=t,
                       rf=getattr(self, "_pitRetFine", None),
                       passes=self._sedSweepPasses)
    a, b = res[True], res[False]
    cap = self.pitParams[:, 0]
    keptA = cap - a["pitVol"]
    keptB = cap - b["pitVol"]
    sea = (self.lFill <= self.sealevel)[self.inIDs == 1]
    tot = MPI.COMM_WORLD.allreduce(float(keptB.sum()), op=MPI.SUM) / MPI.COMM_WORLD.size
    dk = float(np.abs(keptA - keptB).max(initial=0.0))
    dks = float(np.abs(keptA - keptB).sum())
    dvs = MPI.COMM_WORLD.allreduce(float(np.abs(a["vs"] - b["vs"]).max(initial=0)), op=MPI.MAX)
    vsmax = MPI.COMM_WORLD.allreduce(float(np.abs(b["vs"]).max(initial=0)), op=MPI.MAX)
    # load delivered to the sea (marine sink nodes) and closed deposits
    mA = MPI.COMM_WORLD.allreduce(float(a["vs"][sea].sum()) if sea is not None else 0.0, op=MPI.SUM)
    mB = MPI.COMM_WORLD.allreduce(float(b["vs"][sea].sum()) if sea is not None else 0.0, op=MPI.SUM)
    cdA = MPI.COMM_WORLD.allreduce(float(a["cd"].sum()), op=MPI.SUM)
    cdB = MPI.COMM_WORLD.allreduce(float(b["cd"].sum()), op=MPI.SUM)
    nfull = int(((a["pitVol"] == 0) != (b["pitVol"] == 0)).sum())
    tA = MPI.COMM_WORLD.allreduce(a["t"], op=MPI.MAX)
    tB = MPI.COMM_WORLD.allreduce(b["t"], op=MPI.MAX)
    rfd = 0.0
    if a["rf"] is not None and b["rf"] is not None and self.stratLith:
        rfd = float(np.abs(a["rf"] - b["rf"]).max(initial=0.0))
    ownm = self.inIDs == 1
    outl = np.zeros(self.lpoints, bool); outl[self.outletIDs] = True; outl = outl[ownm]
    sk = (self.lFill <= self.sealevel)[ownm]
    v0 = snap["vs"][ownm]
    for nm, r in (("sweep", a), ("iter", b)):
        d = (r["vs"] - v0) * self.dt
        dl = MPI.COMM_WORLD.allreduce(float(d[outl].sum()), op=MPI.SUM)
        ds = MPI.COMM_WORLD.allreduce(float(d[sk].sum()), op=MPI.SUM)
        da = MPI.COMM_WORLD.allreduce(float(d.sum()), op=MPI.SUM)
        f_ = (r["vf"] - snap["vf"][ownm]) * self.dt
        fs = MPI.COMM_WORLD.allreduce(float(f_[sk].sum()), op=MPI.SUM)
        fo = MPI.COMM_WORLD.allreduce(float(f_[outl].sum()), op=MPI.SUM)
        rft = float(r["rf"].sum()) if (r["rf"] is not None and self.stratLith) else 0.0
        if rank == 0:
            print("  %s: fine added at sea %.6e outlets %.6e; fine kept in pits %.6e" % (nm, fs, fo, rft))
        if rank == 0:
            print("  %s: added load at outlets %.6e at marine sinks %.6e everywhere %.6e" % (nm, dl, ds, da))
    dd = (a["vs"] - b["vs"]) * self.dt
    big = np.abs(dd) > 1e-6 * max(1.0, np.abs(b["vs"]).max() * self.dt)
    on = np.where(ownm)[0][big]
    hl_ = self.hLocal.getArray()
    if big.any():
        print("  DIFF nodes %d, sum %.4e; in pit %d (sea pit %d), lFill<=sl %d, sinkIDs %d, hl<sl %d" % (
            big.sum(), dd[big].sum(), int((self.pitIDs[on] >= 0).sum()),
            int(((self.pitIDs[on] >= 0) & (self.lFill[on] <= self.sealevel)).sum()),
            int((self.lFill[on] <= self.sealevel).sum()), int(getattr(self, "sinkIDs", np.zeros(self.lpoints, bool))[on].sum()),
            int((hl_[on] < self.sealevel).sum())))
        print("  DIFF sum on pit cells %.4e, on non-pit %.4e" % (dd[big][self.pitIDs[on] >= 0].sum(), dd[big][self.pitIDs[on] < 0].sum()))
    if rank == 0:
        print("PROBE npits=%d kept(it)=%.4e |dkept|max=%.3e sum=%.3e full-differ=%d "
              "|dsedLoad|max=%.3e (max %.3e) sea-load sweep/it=%.6f closed %.3e/%.3e "
              "dRetFine=%.3e passes=%d t sweep %.4f it %.4f"
              % (len(cap), tot, dk, dks, nfull, dvs, vsmax, mA / mB if mB else 1.0,
                 cdA, cdB, rfd, a["passes"], tA, tB), flush=True)
    # continue with the iterative result (state already from the last run)


sp.SEDMesh._distributeSediment = wrapped
m = Model(yml, verbose=False, showlog=False)
m.runProcesses()
m.destroy()
