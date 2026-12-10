"""
Lithology list (``strata: lithologies:``, docs/DESIGN_CARBONATES.md 2.7, phase
C0): more lithologies than the dual-lithology fine fraction, each with its own
pile, compaction, erodibility, diffusivity and grain-size behaviour.

The checks split an existing fraction into two identical lithologies: the run
must then be the dual run (totals and the fine pile to round-off), and each
lithology must be conserved on its own. The dual-lithology run itself is
unchanged (its own tests, and the bitwise baseline of the C0 refactor).
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys

import numpy as np
import pytest

from _helpers import FIXTURES_DIR, MPI_TIMEOUT, mpi_child_env

pytest.importorskip(
    "gospl._fortran", reason="goSPL Fortran extension not built"
)

pytestmark = [pytest.mark.strata]

GRAV = (
    "gravity:\n"
    "    runout: 3.0e5\n"
    "    runout_fine: 1.2e6\n"
    "    fraction: 0.5\n\n"
)

FINE2 = ("    lithologies:\n      - {name: fine2, size: fine, phi0: 0.63, z0: 1960.0, "
         "k_factor: 1.5, diff_factor: 2.0, bedrock_frac: 0.2}\n")
COARSE2 = ("    lithologies:\n      - {name: coarse2, size: coarse, phi0: 0.49, "
           "z0: 3700.0, k_factor: 1.0, diff_factor: 1.0, bedrock_frac: 0.3}\n")


TOL_CARRY = 1.0e-3   # columns vs deposit, relative to the 30 m input


def _case(tmp_path, name, split=None, extra=""):
    """minimal_dual.yml in tmp_path, optionally with a lithology split
    (``fine``: fine + identical fine2, the fine bedrock share halved;
    ``coarse``: an identical coarse-like coarse2 with half the coarse
    bedrock share) and extra blocks."""
    src = FIXTURES_DIR / "minimal_dual.yml"
    if not src.exists() or not (FIXTURES_DIR / "mesh.npz").exists():
        pytest.skip("minimal_dual.yml / mesh.npz not present")
    if not (tmp_path / "mesh.npz").exists():
        shutil.copy(FIXTURES_DIR / "mesh.npz", tmp_path / "mesh.npz")
    text = re.sub(r"dir: '[^']*'", f"dir: '{name}_out'", src.read_text())
    if split == "fine":
        text = text.replace("    dual: True\n", "    dual: True\n" + FINE2)
        text = text.replace("bedrock_coarse_frac: 0.6", "bedrock_coarse_frac: 0.8")
    elif split == "coarse":
        text = text.replace("    dual: True\n", "    dual: True\n" + COARSE2)
    if extra:
        text = text.replace("output:", extra + "output:", 1)
    (tmp_path / f"{name}.yml").write_text(text)
    return f"{name}.yml"


def _run(tmp_path, yml):
    """Run a case serially; return the final state needed by the checks."""
    from gospl.model import Model

    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        m = Model(yml, verbose=False, showlog=False)
        try:
            m.runProcesses()
            top = m.stratStep + 1
            out = {
                "h": m.hLocal.getArray().copy(),
                "H": m.stratH[:, :top].copy(),
                "fine": m._fineGroup([h[:, :top] for h in m.stratHL]).copy(),
                "piles": [h[:, :top].copy() for h in m.stratHL],
                "ero": m._litEroded.copy(),
                "dep": m._litDeposited.copy(),
                "litNb": m.litNb,
            }
        finally:
            m.destroy()
    finally:
        os.chdir(cwd)
    return out


def _rel(a, b):
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(a)), 1.0e-30))


def test_lithology_table_parse(tmp_path):
    """The dual fine fraction is lithology 0; ``strata: lithologies:``
    appends entries with their properties; bad entries are refused."""
    from gospl.model import Model

    yml = _case(tmp_path, "parse", split="coarse")
    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        m = Model(yml, verbose=False, showlog=False)
        try:
            assert m.litNb == 2 and m.litName == ["fine", "coarse2"]
            assert m.litFine == [True, False]
            assert m.litK[0] == 1.5 and m.litD[0] == 2.0      # dual keys
            assert abs(m.litBed[0] - 0.4) < 1e-12 and m.litBed[1] == 0.3
            assert len(m.stratHL) == 2 and m.stratHf is m.stratHL[0]
        finally:
            m.destroy()
        for bad, msg in (("size: medium", "size"), ("name: fine,", "already used"),
                         ("bedrock_frac: 0.3", "sum to more than 1")):
            text = (tmp_path / yml).read_text()
            if msg == "size":
                text = text.replace("size: coarse", bad)
            elif msg == "already used":
                text = text.replace("name: coarse2,", bad)
            else:
                text = text.replace("bedrock_frac: 0.3", "bedrock_frac: 0.7")
            (tmp_path / "bad.yml").write_text(text)
            with pytest.raises(ValueError, match=msg):
                Model("bad.yml", verbose=False, showlog=False)
    finally:
        os.chdir(cwd)


@pytest.mark.slow
@pytest.mark.parametrize("split", ["fine", "coarse"])
def test_lithology_split_matches_dual(tmp_path, split, monkeypatch):
    """
    Protects: the routed composition of several lithologies (river routing,
    pit cascade, marine lockstep and balancing, gravity currents).

    A fraction split into two identical lithologies gives the dual run: same
    elevation and layer thickness, same fine pile (sum of the fine-like
    piles), and each lithology conserved (eroded = deposited, closed fixture
    with gravity currents on). Both runs use the iterative marine cascade
    (`GOSPL_OCEAN_SWEEP=0`): by default the dual run, without columns, takes
    the one-pass sweep and the split run, with columns, the iterative cascade,
    which agree only to the iterative cascade's stopping threshold (~1e-6).
    """
    monkeypatch.setenv("GOSPL_OCEAN_SWEEP", "0")
    ref = _run(tmp_path, _case(tmp_path, "ref", extra=GRAV))
    spl = _run(tmp_path, _case(tmp_path, "spl", split=split, extra=GRAV))
    assert spl["litNb"] == 2
    assert _rel(ref["h"], spl["h"]) < 1.0e-9
    assert _rel(ref["H"], spl["H"]) < 1.0e-9
    assert _rel(ref["fine"], spl["fine"]) < 1.0e-9
    for l in range(2):
        err = abs(spl["ero"][l] - spl["dep"][l]) / max(spl["ero"][l], 1.0)
        assert err < 1.0e-3, f"lithology {l}: eroded {spl['ero'][l]:.4e}, " \
                             f"deposited {spl['dep'][l]:.4e}"
    # the two halves of the split behave identically
    if split == "fine":
        assert _rel(spl["piles"][0][:, 1:], spl["piles"][1][:, 1:]) < 1.0e-9


_PILE_SCRIPT = '''\
"""Child for test_lithology_partition_invariant (mpirun -n N)."""
import sys
import numpy as np
from mpi4py import MPI
from gospl.model import Model

m = Model(sys.argv[1], verbose=False, showlog=False)
try:
    m.runProcesses()
    own = m.inIDs == 1
    top = m.stratStep + 1
    rows = np.column_stack([m.locIDs[own].astype(float)]
                           + [h[own, :top] for h in m.stratHL])
    allr = MPI.COMM_WORLD.gather(rows, root=0)
    if MPI.COMM_WORLD.rank == 0:
        a = np.vstack(allr)
        np.save(sys.argv[2], a[np.argsort(a[:, 0])])
finally:
    m.destroy()
'''


@pytest.mark.mpi
@pytest.mark.slow
def test_lithology_partition_invariant(tmp_path):
    """Several lithologies (coarse split, gravity currents) give the same
    piles at np=1 and np=3, to the solver round-off."""
    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    yml = _case(tmp_path, "part", split="coarse", extra=GRAV)
    child = tmp_path / "_piles.py"
    child.write_text(_PILE_SCRIPT)
    out = {}
    for n in (1, 3):
        f = tmp_path / f"piles{n}.npy"
        r = subprocess.run(["mpirun", "-n", str(n), sys.executable, str(child), yml, str(f)],
                           cwd=tmp_path, capture_output=True, text=True,
                           env=mpi_child_env(), timeout=MPI_TIMEOUT)
        assert r.returncode == 0, r.stderr[-2000:]
        out[n] = np.load(f)
    a, b = out[1], out[3]
    assert np.array_equal(a[:, 0], b[:, 0])
    # skip the bedrock sentinel column of each pile (1e5 m scale)
    nlay = (a.shape[1] - 1) // 2
    for l in range(2):
        cols = slice(1 + l * nlay + 1, 1 + (l + 1) * nlay)
        d = np.max(np.abs(a[:, cols] - b[:, cols]))
        assert d < 1.0e-5, f"lithology {l}: np=1 vs np=3 differ by {d:.3e} m"


def test_marine_balancing_degenerate_priors(tmp_path):
    """
    Protects: the marine balancing of the lithologies (``_marineLitShare``)
    on degenerate routed mixes. A node whose routed mix holds only a
    lithology with no input, and priors of ~1e-310 (subnormal), made the
    former in-place rescaling overflow; the NaN shares collapsed a whole
    carbonate run to a flat surface (2026-11-24). The shares must stay finite
    in [0, 1] and every lithology must deposit its share of the group input.
    """
    from gospl.model import Model

    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        m = Model(_case(tmp_path, "deg", split="fine"), verbose=False, showlog=False)
        try:
            n = m.lpoints
            mdep = np.full(n, 0.5)
            m.depoFineFrac[:] = 0.6
            prior = np.zeros((n, m.litNb))
            prior[:, 0] = 1.0
            prior[::3, 0] = 0.0
            prior[::3, 1] = 1.0              # only the lithology with no input
            prior[1::5, 0] = 1.0e-310        # subnormal priors
            m._marDiffLit = prior
            casIn = np.zeros((n, m.litNb))
            casIn[:, 0] = 1.0                # fine2 has no input at all
            sed = np.full(n, 2.0)
            m._marineLitShare(mdep, casIn, sed, casIn[:, 0].copy())
            sh = np.asarray(m.litShare)
            assert np.all(np.isfinite(sh)) and sh.min() >= 0.0 and sh.max() <= 1.0 + 1e-12
            own = m.inIDs == 1
            vol = mdep * m.larea * m.depoFineFrac
            dep = [(vol * sh[l])[own].sum() for l in range(m.litNb)]
            assert dep[1] <= 1.0e-6 * dep[0]       # no input, (almost) nothing deposited
            assert np.isclose(dep[0] + dep[1], vol[own].sum(), rtol=1e-9)
        finally:
            m.destroy()
    finally:
        os.chdir(cwd)


def test_marine_columns_read_as_composition(tmp_path):
    """
    Protects: the coarse-clastic column of the marine lithology split
    (``_marineLitShare``). The lithology columns diffuse with the linear
    operator of ``_diffuseProvTracers`` and the deposit with the non-linear
    solve, so a node's columns are not volumes of its deposit: on the 10 km
    Earth mesh they summed to 6 to 660 times the deposit at thick nodes, the
    coarse clastic (then the deposit minus the columns) was zero there and
    the coarse group was labelled carbonate sand (2026-12-10). The columns,
    coarse clastic included (``_marDiffRest``), are a composition: here half
    the nodes carry coarse2:clastic 1:9 and half 9:1, with columns twenty
    times the deposit, and each node must keep its own mix.
    """
    from gospl.model import Model

    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        m = Model(_case(tmp_path, "comp", split="coarse"), verbose=False, showlog=False)
        try:
            n = m.lpoints
            assert m.litNb == 2 and not m.litFine[1]
            mdep = np.full(n, 0.5)
            m.depoFineFrac[:] = 0.0
            vol = mdep * m.larea
            a = np.arange(n) % 2 == 0
            prior = np.zeros((n, m.litNb))
            rest = np.zeros(n)
            prior[a, 1], rest[a] = 2.0 * vol[a], 18.0 * vol[a]
            prior[~a, 1], rest[~a] = 18.0 * vol[~a], 2.0 * vol[~a]
            m._marDiffLit = prior
            m._marDiffRest = rest
            casIn = np.zeros((n, m.litNb))
            casIn[:, 1] = 1.0
            sed = np.full(n, 2.0)                # coarse2 and clastic 50/50
            m._marineLitShare(mdep, casIn, sed, np.zeros(n))
            sh = np.asarray(m.litShare)[1]
            assert np.all(np.isfinite(sh)) and sh.min() >= 0.0 and sh.max() <= 1.0
            assert sh[a].max() < 0.3 and sh[~a].min() > 0.7
        finally:
            m.destroy()
    finally:
        os.chdir(cwd)


def test_marine_columns_follow_the_deposit(tmp_path):
    """
    Protects: ``hillSLP._carryColumns``. The marine diffusion moves the
    deposit by the slope of the whole seafloor; the tracer columns must move
    with it, so after the diffusion each node's columns add up to its
    diffused deposit and each column keeps its volume. Before 2026-12-10 the
    columns were diffused separately by their own thickness gradients: a
    deposit sliding down a slope left them behind (trenches of the 10 km
    Earth mesh filled with 100 m a step and held almost no column, and the
    lithology balance then labelled them carbonate mud); here they were up
    to 300 times the deposit.
    """
    from mpi4py import MPI
    from gospl.model import Model

    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        m = Model(_case(tmp_path, "carry", split="fine"), verbose=False, showlog=False)
        try:
            assert m.marineSolver == "picard"
            m.tEnd = m.tNow + 0.5 * m.dt
            m.runProcesses()                     # one step: sea mask, operators
            h = m.hLocal.getArray()
            sea = np.zeros(m.lpoints, dtype=bool)
            sea[m.seaID] = True
            assert sea.sum() > 20
            # 30 m on the shallow half of the sea, two columns by node parity
            depth = m.sealevel - h
            dh = np.where(sea & (depth < np.median(depth[sea])), 30.0, 0.0)
            a = (np.arange(m.lpoints) % 2 == 0).astype(float)
            cols = np.column_stack([dh * a, dh * (1.0 - a)])
            # a diffusion number of order one on the fixture's 100 km cells
            m.nlK, m.dt = 1.0e6, 1.0e4
            m._diffuseOcean(dh, provThick=cols)
            m.dm.globalToLocal(m.tmp, m.tmpL)
            nd = m.tmpL.getArray().copy()
            q = m._marDiffProv
            own = m.inIDs == 1
            comm = MPI.COMM_WORLD
            moved = comm.allreduce(float((np.abs(nd - dh) * m.larea)[own].sum()))
            assert moved > 0.05 * comm.allreduce(float((dh * m.larea)[own].sum()))
            # each node's columns are its deposit (to the solver tolerance)
            err = np.abs(q.sum(axis=1) - nd)[own]
            assert err.max() < TOL_CARRY * 30.0, err.max()
            # the deposit spread onto bare cells carries both columns
            gained = own & (dh == 0.0) & (nd > 0.1)
            gq = comm.allreduce(q[gained].sum(axis=0))
            assert np.all(gq > 0.0)
            for c in range(2):
                vin = comm.allreduce(float((cols[own, c] * m.larea[own]).sum()))
                vout = comm.allreduce(float((q[own, c] * m.larea[own]).sum()))
                np.testing.assert_allclose(vout, vin, rtol=1.0e-6)
        finally:
            m.destroy()
    finally:
        os.chdir(cwd)


CARRIED = "    fine_fraction: carried\n    depth_bias: {fine2: 0.}\n"


def _platform_and_basin(m):
    """Marine deposit of 0.5 m everywhere: a shallow platform (10 m, the
    west half) carrying only ``fine2`` and a deep basin (2000 m, the east
    half) carrying only ``fine``, coarse clastic the rest (60 %); both fine
    lithologies supply the same volume. Returns the depositing arguments and
    the deposited volume of each fine lithology on the platform and in the
    basin."""
    n = m.lpoints
    west = m.lcoords[:, 0] < np.median(m.lcoords[:, 0])
    hl = m.sealevel - np.where(west, 10.0, 2000.0)
    mdep = np.full(n, 0.5)
    vol = mdep * m.larea
    prior = np.zeros((n, m.litNb))
    prior[west, 1] = 0.4 * vol[west]
    prior[~west, 0] = 0.4 * vol[~west]
    m._marDiffLit = prior
    m._marDiffRest = 0.6 * vol
    casIn = np.ones((n, m.litNb))
    sed, fine = np.full(n, 5.0), np.full(n, 2.0)        # fine fraction 0.4
    m._marineFineFraction(hl, sed, fine, mdep=mdep, litArgs=(casIn, sed, fine))
    m._marineLitShare(mdep, casIn, sed, fine)
    own = m.inIDs == 1
    fv = vol * m.depoFineFrac
    dep = {k: [float((fv * np.asarray(m.litShare[l]))[own & msk].sum())
               for l in range(2)] for k, msk in (("platform", west), ("basin", ~west))}
    return dep, float(fv[own].sum()), float(vol[own].sum())


def test_marine_fine_fraction_carried(tmp_path):
    """
    Protects: ``strata: fine_fraction: carried`` (``_carriedFineFraction``).
    With the depth rule (the default) the fine room of a marine deposit is
    set by the water depth alone, so a shallow platform carrying lime mud
    gets almost none and the balancing puts the mud in the deep basins
    (docs/DESIGN_MARINE_FINE_FRACTION.md: 34 % carbonate mud in the Middle
    America trench, which received 5 %). With ``carried`` each fine
    lithology's room follows where it was carried: the platform keeps its
    ``fine2`` and the basin its ``fine``. Each lithology deposits its share
    of the fine input exactly, in both rules.
    """
    from gospl.model import Model

    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        yml = _case(tmp_path, "ffc", split="fine")
        text = (tmp_path / yml).read_text().replace("    dual: True\n", "    dual: True\n" + CARRIED)
        (tmp_path / yml).write_text(text)
        m = Model(yml, verbose=False, showlog=False)
        try:
            assert m.fineCarried and m.litBias == [1.0, 0.0]
            for carried in (True, False):
                m.fineCarried = carried
                dep, ftot, vtot = _platform_and_basin(m)
                np.testing.assert_allclose(ftot, 0.4 * vtot, rtol=1e-9)
                for l in range(2):         # equal inputs: half the fine each
                    np.testing.assert_allclose(dep["platform"][l] + dep["basin"][l],
                                               0.2 * vtot, rtol=1e-9)
                misplaced = dep["basin"][1] / (0.2 * vtot)
                if carried:
                    assert misplaced < 1.0e-3, misplaced
                    assert dep["platform"][0] < 1.0e-3 * 0.2 * vtot
                else:
                    assert misplaced > 0.5, misplaced     # the depth rule
            assert m._fineRoom is None                    # depth rule: no rooms
        finally:
            m.destroy()
        for bad, msg in (("depth_bias: {fine2: 0.}", "depth_bias: {coarse: 1.}"),
                         ("fine_fraction: carried", "fine_fraction: deep")):
            (tmp_path / "bad.yml").write_text(text.replace(bad, msg))
            with pytest.raises(ValueError, match="fine"):
                Model("bad.yml", verbose=False, showlog=False)
        dual = _case(tmp_path, "ffd")
        (tmp_path / "bad.yml").write_text((tmp_path / dual).read_text().replace(
            "    dual: True\n", "    dual: True\n    fine_fraction: carried\n"))
        with pytest.raises(ValueError, match="several lithologies"):
            Model("bad.yml", verbose=False, showlog=False)
    finally:
        os.chdir(cwd)


@pytest.mark.parametrize("split", ["fine", "coarse"])
def test_continental_sweep_carries_lithologies(tmp_path, split):
    """Protects: ``sedplex._distributeSedimentSweep`` with several
    lithologies (Fortran ``sedsweepc``, size groups). Each depression must
    keep the same volume of every lithology as the iterative rounds
    (``_pitRetL``) and the same per-lithology load must reach every node
    (``_litFlux``), at every call, with a load heavy enough for depressions to
    overflow."""
    from gospl.model import Model
    import gospl.sed.sedplex as sp

    yml = _case(tmp_path, "sw" + split, split=split)
    orig = sp.SEDMesh._distributeSediment
    rec = []

    def both(self, hl):
        snap = (self.lsink.copy(), self.pitVol.copy(), self.sedFilled.copy(),
                self.vSedLocal.getArray().copy() * 1.0e3,
                self.vSedFLocal.getArray().copy() * 1.0e3,
                self._litFlux.copy() * 1.0e3)
        res = {}
        for on in (False, True):
            self.lsink = snap[0].copy()
            self.pitVol = snap[1].copy()
            self.sedFilled = snap[2].copy()
            self.vSedLocal.setArray(snap[3])
            self.vSedFLocal.setArray(snap[4])
            self._litFlux = snap[5].copy()
            self._sedSweepOn = on
            self._sedSweepPasses = 0
            orig(self, hl)
            res[on] = (self.pitVol.copy(), self._pitRetL.copy(), self._litFlux.copy(),
                       self._sedSweepPasses)
        own = self.inIDs == 1
        out = own & (self.pitIDs < 0)
        k = max(float((self.pitParams[:, 0] - res[False][0]).sum()), 1e-30)
        lf = max(float(np.abs(res[False][2][out]).max(initial=0.0)), 1e-30)
        rec.append((float(np.abs(res[True][0] - res[False][0]).sum()) / k,
                    float(np.abs(res[True][1] - res[False][1]).sum()) / k,
                    float(np.abs(res[True][2] - res[False][2])[out].max(initial=0.0)) / lf,
                    res[True][3]))
        return None

    cwd = os.getcwd()
    os.chdir(tmp_path)
    sp.SEDMesh._distributeSediment = both
    try:
        m = Model(yml, verbose=False, showlog=False)
        try:
            assert m._litMulti
            m._sedSweepOn = True
            m.runProcesses()
        finally:
            m.destroy()
    finally:
        sp.SEDMesh._distributeSediment = orig
        os.chdir(cwd)
    assert rec
    assert any(r[3] > 0 for r in rec), "no depression overflowed: the sweep never ran"
    assert max(r[0] for r in rec) < 1.0e-6, rec
    assert max(r[1] for r in rec) < 1.0e-6, rec
    assert max(r[2] for r in rec) < 1.0e-6, rec
