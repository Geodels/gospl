"""
A run restarted from an output step reproduces the continuous run.

Restart had three faults (2026-11-24): the stratigraphic layer counter and the
next-layer time were one interval ahead (a restarted run skipped one layer and
its compaction), the first sea level was taken one step ahead, and the
surface fields read back were stored in single precision (the 1-ulp tilts of
the depression fill were lost and flow paths switched on flat ground). The
carbonate state carried between steps (previous clastic deposition rate,
mud throughflow, pelagic carry-over) was not saved.
"""
from __future__ import annotations

import os
import re
import shutil

import numpy as np
import pytest

from _helpers import FIXTURES_DIR

pytest.importorskip(
    "gospl._fortran", reason="goSPL Fortran extension not built"
)

pytestmark = [pytest.mark.sediment]

CARB = ("carbonate:\n    factories:\n"
        "      - {name: reef, growth: 2000., extinction: 0.1, framework: 0.5, sand: 0.7, "
        "response: [{control: sedrate, x: [0., 1.e-3], f: [1., 0.]}, "
        "{control: turbidity, length: 4.e5, x: [0., 1.e-3], f: [1., 0.2]}]}\n"
        "      - {name: deep, growth: 200., extinction: 0.005, sand: 0.3}\n\n"
        "pelagic:\n  - start: 0.\n    carbonate: 50.\n    lysocline: 3500.\n"
        "    ccd: 4500.\n    clay: 20.\n\n")
# part of the loose carbonate shed to the gravity currents (carbonate: shed)
SHED = (CARB.replace("carbonate:\n", "carbonate:\n    shed: 0.3\n    shed_runout: 2.e4\n"
                       "    shed_bypass_depth: 100.\n", 1)
        + "gravity:\n    runout: 3.0e5\n    runout_fine: 1.2e6\n    fraction: 0.2\n\n")
# the reef factory colonises newly flooded nodes over 60 yr (carbonate:
# colonisation): the time since each node was flooded is carried state
COLON = CARB.replace("framework: 0.5, sand: 0.7, ", "framework: 0.5, sand: 0.7, colonisation: 60., ", 1)
# a bedrock of 70 % carbonate dissolved by the runoff, focused on the drainage
KARST = "karst:\n    rate: 1.e-4\n    lithologies: [carb]\n    focus: 0.5\n\n"


def _case(tmp_path, name, extra="", restart=False):
    src = FIXTURES_DIR / "minimal_dual.yml"
    if not src.exists() or not (FIXTURES_DIR / "mesh.npz").exists():
        pytest.skip("minimal_dual.yml / mesh.npz not present")
    if not (tmp_path / "mesh.npz").exists():
        shutil.copy(FIXTURES_DIR / "mesh.npz", tmp_path / "mesh.npz")
        # a sea level rising 0.3 m/yr: an off-by-one-step level matters
        np.savetxt(tmp_path / "sea.csv", np.array([[0.0, -100.0], [400.0, 20.0]]),
                   delimiter=",", fmt="%.1f")
    text = re.sub(r"dir: '[^']*'", "dir: 'out'", src.read_text())
    text = text.replace("    end: 100\n", "    end: 200\n" + ("    rstep: 2\n" if restart else ""))
    text = text.replace("    strat: 50\n", "    strat: 25\n")         # 2 layers per output
    text = text.replace("    position: -100.\n", "    position: -100.\n    curve: 'sea.csv'\n")
    text = text.replace("output:", extra + "output:", 1)
    if "karst:" in extra:
        text = text.replace("    bedrock_coarse_frac: 0.6\n",
                            "    bedrock_coarse_frac: 1.0\n    lithologies:\n"
                            "      - {name: carb, size: coarse, phi0: 0.3, bedrock_frac: 0.7}\n")
    (tmp_path / f"{name}.yml").write_text(text)
    return f"{name}.yml"


def _run(tmp_path, yml):
    from gospl.model import Model

    m = Model(yml, verbose=False, showlog=False)
    try:
        m.runProcesses()
        top = m.stratStep + 1
        out = {"h": m.hLocal.getArray().copy(), "H": m.stratH[:, :top].copy(),
               "ed": m.cumEDLocal.getArray().copy(), "top": top}
        if getattr(m, "carbOn", False):
            out["reef"] = m.stratHL[m.litName.index("reef")][:, :top].copy()
        if getattr(m, "litNb", 1) > 1:
            # every lithology pile and porosity, not only the total
            out["L"] = np.stack([m.stratHL[l][:, :top] for l in range(m.litNb)])
            out["phiL"] = np.stack([m.phiL[l][:, :top] for l in range(m.litNb)])
        if getattr(m, "karstOn", False):
            out["karst"] = m.karstDiss.copy()
        if getattr(m, "_carbAge", None) is not None:
            out["age"] = m._carbAge.copy()
    finally:
        m.destroy()
    return out


@pytest.mark.slow
@pytest.mark.parametrize("extra", ["", CARB, SHED, KARST, COLON],
                         ids=["base", "carbonate", "shed", "karst", "colonisation"])
def test_restart_reproduces_continuous_run(tmp_path, monkeypatch, extra):
    """Restarted from the output at 100 yr, the run ends (200 yr) with the
    elevation, cumulative erosion-deposition and stratigraphy of the run that
    did not stop (to the solver tolerances), with dual lithology, two layers
    per output, a sea-level curve and, in the second case, carbonate
    production with the sedrate and turbidity controls and pelagic rain."""
    monkeypatch.chdir(tmp_path)
    a = _run(tmp_path, _case(tmp_path, "full", extra))
    b = _run(tmp_path, _case(tmp_path, "rst", extra, restart=True))
    assert a["top"] == b["top"]
    scale = max(np.abs(a["h"]).max(), 1.0)
    np.testing.assert_allclose(b["h"], a["h"], rtol=0.0, atol=1.0e-6 * scale)
    np.testing.assert_allclose(b["ed"], a["ed"], rtol=0.0, atol=1.0e-6 * scale)
    np.testing.assert_allclose(b["H"], a["H"], rtol=0.0, atol=1.0e-6 * scale)
    if "karst" in a:
        assert a["karst"].max() > 0.0
        np.testing.assert_allclose(b["karst"], a["karst"], rtol=0.0, atol=1.0e-6 * scale)
    elif extra:
        assert a["reef"].sum() > 0.0
        np.testing.assert_allclose(b["reef"], a["reef"], rtol=0.0, atol=1.0e-6 * scale)
    if "L" in a:
        np.testing.assert_allclose(b["L"], a["L"], rtol=0.0, atol=1.0e-6 * scale)
        np.testing.assert_allclose(b["phiL"], a["phiL"], rtol=0.0, atol=1.0e-9)
    if "age" in a:
        # nodes flooded during the run (finite ages) and the colonised ones
        assert np.any(np.isfinite(a["age"]) & (a["age"] > 0.0))
        assert np.array_equal(b["age"], a["age"])


# --------------------------------------------------------------------------
# Restart at any time from a checkpoint (Model.checkpoint / Model(restart=))
# --------------------------------------------------------------------------
# Two climate events, one before and one after the restart time: until
# 2026-12 a restart dropped the event active at the restart time when it was
# not the last one (the 150-yr event was applied from 100 yr).
EVENTS = "climate:\n  - start: 0.\n    uniform: 1\n  - start: 50.\n    uniform: 2\n  - start: 150.\n    uniform: 0.5\n"


def _tec_maps(tmp_path):
    """Rates on the minimal (global) mesh: two rotations and two uplift maps."""
    v = np.load(tmp_path / "mesh.npz")["v"]
    R = np.linalg.norm(v[0])
    n = v / np.linalg.norm(v, axis=1)[:, None]
    w1 = np.array([0.0, 0.0, 2.0e-4])          # rad/yr: ~ a tenth of a cell per step
    w2 = np.array([1.5e-4, 0.0, 0.0])
    np.savez(tmp_path / "tec.npz", h1=np.cross(w1, v), h2=np.cross(w2, v),
             u1=0.05 * n[:, 2] * R / R, u2=-0.03 * n[:, 0])


def _tec_block(kind):
    if kind == "upwind":
        ev = [(0.0, 150.0, "h1", "u1"), (150.0, 200.0, "h2", "u2")]
    elif kind == "remap":
        ev = [(0.0, 120.0, "h1", "u1"), (120.0, 200.0, "h2", "u2")]
    else:   # a single interpolation displacement due exactly at the checkpoint
        ev = [(0.0, 130.0, "h1", "u1"), (130.0, 200.0, "h2", "u2")]
    return "tectonics:\n" + "".join(
        "  - start: %r\n    end: %r\n    hdisp: ['tec', '%s']\n    upsub: ['tec', '%s']\n"
        % e for e in ev) + "\n"


def _ck_case(tmp_path, name, extra="", events=False, tec=None, restart=False):
    yml = _case(tmp_path, name, extra, restart=restart)
    text = (tmp_path / yml).read_text()
    if events:
        text = text.replace("climate:\n  - start: 0.\n    uniform: 1\n", EVENTS)
    if tec is not None:
        _tec_maps(tmp_path)
        adv = {"upwind": "    advect: 'upwind'\n", "remap": "    advect: 'interp'\n    interp_remap: 0.5\n",
               "single": "    advect: 'interp'\n"}[tec]
        text = text.replace("domain:\n", "domain:\n" + adv, 1)
        text = text.replace("output:", _tec_block(tec) + "output:", 1)
    (tmp_path / yml).write_text(text)
    return yml


def _state(m):
    top = m.stratStep + 1
    out = {"h": m.hLocal.getArray().copy(), "ed": m.cumEDLocal.getArray().copy(),
           "top": top, "t": m.tNow}
    if m.stratH is not None:
        out["H"] = m.stratH[:, :top].copy()
    if getattr(m, "carbOn", False):
        out["reef"] = m.stratHL[m.litName.index("reef")][:, :top].copy()
    if getattr(m, "litNb", 1) > 1:
        out["L"] = np.stack([m.stratHL[l][:, :top] for l in range(m.litNb)])
    if getattr(m, "karstOn", False):
        out["karst"] = m.karstDiss.copy()
    if getattr(m, "_carbAge", None) is not None:
        out["age"] = np.where(np.isfinite(m._carbAge), m._carbAge, -1.0)
    return out


def _run_ck(yml, t_ck, ck=None):
    """The run to the end; with ``ck``, stopped at ``t_ck``, checkpointed and
    continued from the checkpoint by a new model."""
    from gospl.model import Model

    m = Model(yml, verbose=False, showlog=False)
    try:
        if ck is not None:
            m.advance(t_ck)
            m.checkpoint(ck)
            m.destroy()
            m = Model(yml, verbose=False, showlog=False, restart=ck)
            assert m.tNow == t_ck
        m.advance(m.tEnd)
        m.finalise()
        return _state(m)
    finally:
        m.destroy()


def _same(a, b):
    assert a["top"] == b["top"] and a["t"] == b["t"]
    scale = max(np.abs(a["h"]).max(), 1.0)
    for k in a:
        if k not in ("top", "t"):
            np.testing.assert_allclose(b[k], a[k], rtol=0.0, atol=1.0e-6 * scale, err_msg=k)


@pytest.mark.slow
@pytest.mark.parametrize("extra,tec", [("", None), (CARB, None), (SHED, None), (KARST, None),
                                       (COLON, None), ("", "upwind"), ("", "remap"),
                                       ("", "single")],
                         ids=["base", "carbonate", "shed", "karst", "colonisation", "upwind",
                              "interp-remap", "interp-single"])
def test_checkpoint_restart_reproduces_continuous_run(tmp_path, monkeypatch, extra, tec):
    """A run checkpointed at 130 yr (not an output time: outputs every 50 yr,
    layers every 25) and continued by a new model from the checkpoint ends
    (200 yr) as the run that did not stop: climate events before and after
    the checkpoint, a sea-level curve, dual lithology, carbonates, karst, and
    tectonic events with horizontal motion across the checkpoint (upwind; plate
    interpolation with remaps; a single interpolation displacement due at the
    checkpoint itself, applied once)."""
    monkeypatch.chdir(tmp_path)
    yml = _ck_case(tmp_path, "run", extra, events=True, tec=tec)
    a = _run_ck(yml, 130.0)
    b = _run_ck(yml, 130.0, ck="ck130")
    _same(a, b)
    if tec == "single":
        # the displacement at 130 yr moved the surface (so a second one would show)
        c = _ck_case(tmp_path, "still", extra, events=True)
        assert not np.allclose(_run_ck(c, 130.0)["h"], a["h"])


@pytest.mark.slow
def test_rstep_restart_keeps_the_active_events(tmp_path, monkeypatch):
    """Restart from output 2 (100 yr) with climate events at 0, 50 and 150 yr
    and tectonic events switching at 150 yr: the event active at 100 yr (50
    yr) is used until 150 yr, as in the continuous run (it was dropped and the
    150-yr event used from 100 yr, 2026-12)."""
    monkeypatch.chdir(tmp_path)
    a = _run(tmp_path, _ck_case(tmp_path, "full", events=True, tec="upwind"))
    b = _run(tmp_path, _ck_case(tmp_path, "rst", events=True, tec="upwind", restart=True))
    scale = max(np.abs(a["h"]).max(), 1.0)
    np.testing.assert_allclose(b["h"], a["h"], rtol=0.0, atol=1.0e-6 * scale)
    np.testing.assert_allclose(b["H"], a["H"], rtol=0.0, atol=1.0e-6 * scale)


@pytest.mark.slow
@pytest.mark.parametrize("interval", [1, 2])
def test_checkpoint_restart_with_flexure(tmp_path, monkeypatch, interval):
    """Flat mesh with flexure (every step, or every 2 steps with the
    checkpoint in the middle of an interval, after 3 steps): right after the
    restart the state equals the continuous run's (elevation, deflection,
    load reference of the interval, interval counter), and the steps up to
    the end of the interrupted interval agree to round-off (1e-9 m).
    (Over many steps the runs drift apart: the iterative solves start from
    the previous step's solution, which a checkpoint does not keep, and
    drainage knife-edges amplify that round-off, 1 cm at 0.5 % of the nodes
    after 5 steps of this strongly eroding case.)"""
    from gospl.model import Model

    monkeypatch.chdir(tmp_path)
    for f in ("flat_advect.yml", "flat_advect.npz"):
        shutil.copy(FIXTURES_DIR / f, tmp_path / f)
    text = (tmp_path / "flat_advect.yml").read_text()
    text = text.replace("spl:\n    K: 0.", "spl:\n    K: 2.e-5")
    text = text.replace("    end: 1.e4\n", "    end: 2.e4\n")
    text = text.replace("output:", "flexure:\n    method: 'fem'\n    thick: 5000.\n"
                        "    rhoc: 2300.\n    rhoa: 3300.\n    interval: %d\n\noutput:" % interval, 1)
    (tmp_path / "flex.yml").write_text(text)

    def snap(m):
        return [m.hLocal.getArray().copy(), np.array(m.localFlex), m.hOldFlex.getArray().copy(),
                m.cumEDLocal.getArray().copy()]

    a = Model("flex.yml", verbose=False, showlog=False)
    b = None
    try:
        a.advance(7500.0)
        a.checkpoint("ck")
        b = Model("flex.yml", verbose=False, showlog=False, restart="ck")
        assert b.flexCount == a.flexCount
        for x, y in zip(snap(a), snap(b)):
            assert np.array_equal(x, y)
        for _ in range(interval):          # to the end of the interrupted interval
            a.runStep()
            b.runStep()
            for x, y in zip(snap(a), snap(b)):
                np.testing.assert_allclose(y, x, rtol=0.0, atol=1.0e-9)
        assert np.abs(a.localFlex).max() > 1.0e-3      # flexure acted
    finally:
        if b is not None:
            b.destroy()
        a.destroy()


# The state each module carries from one step to the next (`WriteMesh.
# _carriedState`): before 2026-12 a restart rebuilt it from the viewing
# outputs (ice thickness floored and 1 m on the sea, water-table depth from
# the end-of-step surface) or lost it (groundwater recharge/baseflow, previous
# surface, solute concentrations, dissolvable pools, crust records): 3 cm to
# 0.8 m off after one step.
_MODULE_FIELDS = ["hLocal", "cumEDLocal", "Lsoil", "headL", "duriHL", "iceHL", "gwSolute",
                  "gwSourcePool", "gwCrustBySpecies", "gwCrustType", "stratH", "stratHf", "stratP",
                  "marineSolute", "wtDepth", "gwZlast", "iceFlex", "hOldFlex"]


def _module_snap(m):
    out = {}
    for k in _MODULE_FIELDS:
        v = getattr(m, k, None)
        if v is None:
            continue
        out[k] = np.array(v.getArray() if hasattr(v, "getArray") else v, dtype=np.float64)
    return out


@pytest.mark.slow
@pytest.mark.parametrize("fixture", ["minimal_gw.yml", "minimal_gw_combo.yml",
                                     "minimal_gw_geochem_prov.yml",
                                     "minimal_gw_river2.yml", "minimal_ice.yml",
                                     "minimal_ice_flex.yml", "minimal_ice_flex.yml:3"])
def test_checkpoint_restart_module_state(tmp_path, monkeypatch, fixture):
    """Groundwater (water table, duricrust, recharge/baseflow), Level-B
    geochemistry (solutes, pools, crusts, provenance of the crust, river and
    marine solute), the glacial model (ice thickness, ice flexure), and the
    composition of the last routing that a transport-limited (G > 0) river
    deposit of the next step is recorded with (dual lithology, provenance;
    `minimal_gw_combo`, 6 mm of fine sediment off after one step before):
    checkpointed after two steps, the restarted model has the continuous
    run's state exactly, and both agree to round-off over the next two
    steps. ``minimal_ice_flex.yml:3`` solves the flexure every 3 steps, so
    the checkpoint falls inside an interval (the ice loaded on the plate,
    ``iceFlex``, then differs from the current ice)."""
    from gospl.model import Model

    monkeypatch.chdir(tmp_path)
    fixture, _, interval = fixture.partition(":")
    src = FIXTURES_DIR / fixture
    if not src.exists():
        pytest.skip("%s not present" % fixture)
    for f in FIXTURES_DIR.glob("*.npz"):
        os.symlink(f, tmp_path / f.name)
    text = re.sub(r"dir: *'[^']*'", "dir: 'out'", src.read_text())
    if interval:
        text = text.replace("flexure:\n", "flexure:\n    interval: %s\n" % interval, 1)
    (tmp_path / fixture).write_text(text)
    a = Model(fixture, verbose=False, showlog=False)
    b = None
    try:
        end = max(a.tEnd, a.tNow + 4 * a.dt)
        a.tEnd = end
        a.advance(a.tNow + 2 * a.dt)
        a.checkpoint("ck")
        b = Model(fixture, verbose=False, showlog=False, restart="ck")
        b.tEnd = end
        sa, sb = _module_snap(a), _module_snap(b)
        assert sa.keys() == sb.keys()
        for k in sa:
            assert np.array_equal(sa[k], sb[k]), k
        for _ in range(2):
            a.runStep()
            b.runStep()
            sa, sb = _module_snap(a), _module_snap(b)
            for k in sa:
                np.testing.assert_allclose(sb[k], sa[k], rtol=1.0e-9, atol=1.0e-8, err_msg=k)
    finally:
        if b is not None:
            b.destroy()
        a.destroy()


@pytest.mark.slow
def test_outputs_hold_the_carried_state(tmp_path, monkeypatch):
    """The outputs (what a restart from ``rstep`` reads) hold the carried
    state in their ``restart`` group, in double precision."""
    import h5py
    from gospl.model import Model

    monkeypatch.chdir(tmp_path)
    for f in FIXTURES_DIR.glob("*.npz"):
        os.symlink(f, tmp_path / f.name)
    text = re.sub(r"dir: *'[^']*'", "dir: 'out'", (FIXTURES_DIR / "minimal_gw_geochem.yml").read_text())
    (tmp_path / "gw.yml").write_text(text)
    m = Model("gw.yml", verbose=False, showlog=False)
    try:
        m.runProcesses()
    finally:
        m.destroy()
    with h5py.File(tmp_path / "out" / "h5" / "gospl.1.p0.h5", "r") as h:
        g = h["restart"]
        for k in ("gwZlast", "wtDepth", "rechargeL", "baseflowL", "gwSolute", "gwSourcePool",
                  "gwCrustBySpecies", "gwCrustType"):
            assert k in g, k
        assert g["gwSolute"].dtype == np.float64


_NP_SCRIPT = r'''
import sys, json
import numpy as np
from mpi4py import MPI
from gospl.model import Model

mode, yml, out = sys.argv[1], sys.argv[2], sys.argv[3]
comm = MPI.COMM_WORLD
NODE = ["hLocal", "cumEDLocal", "Lsoil", "headL", "duriHL", "gwZlast", "wtDepth",
        "fineFrac", "depoFineFrac", "gwSolute", "gwSourcePool", "gwCrustBySpecies",
        "stratH", "stratHf", "stratP", "provFrac", "depoProvFrac"]


def dump(m):
    own = m.getOwnedNodes()
    ids = m.getLocalIDs()[own]
    res = {}
    for k in NODE:
        v = getattr(m, k, None)
        if v is None:
            continue
        a = np.asarray(v.getArray() if hasattr(v, "getArray") else v, dtype=np.float64)
        if k.startswith("strat"):
            a = a[:, : m.stratStep + 1]
        parts = comm.gather((ids, a[own]), root=0)
        if comm.rank == 0:
            n = sum(len(p[0]) for p in parts)
            full = np.zeros((n,) + parts[0][1].shape[1:])
            for i, x in parts:
                full[i] = x
            res[k] = full
    for k in ("gwDissolved", "gwPrecip", "gwOceanFlux"):
        v = getattr(m, k, None)
        if v is not None:
            tot = comm.allreduce(np.asarray(v, dtype=np.float64), op=MPI.SUM)
            res[k] = tot
    res["t"] = np.array(m.tNow)
    if comm.rank == 0:
        np.savez(out, **res)


if mode == "ck":            # run, checkpoint at 2 steps, dump
    m = Model(yml, verbose=False, showlog=False)
    m.advance(m.tNow + 2 * m.dt)
    m.checkpoint("ck")
    dump(m)
elif mode == "restart":      # restart from the checkpoint, dump, continue
    m = Model(yml, verbose=False, showlog=False, restart="ck")
    dump(m)
    m.advance(m.tEnd)
elif mode == "out":          # run with outputs, dump at the second output
    m = Model(yml, verbose=False, showlog=False)
    m.advance(m.tStart + m.tout)
    dump(m)
    m.advance(m.tEnd)
else:                        # rstep restart from the outputs, dump
    m = Model(yml, verbose=False, showlog=False)
    dump(m)
    m.advance(m.tEnd)
m.finalise()
m.destroy()
'''


@pytest.mark.mpi
@pytest.mark.parallel
@pytest.mark.parametrize("fixture", ["minimal_gw_combo.yml", "minimal_gw_geochem.yml"])
@pytest.mark.parametrize("np_from,np_to", [(2, 3), (3, 1)])
def test_restart_on_another_number_of_ranks(tmp_path, fixture, np_from, np_to):
    """A checkpoint written on ``np_from`` ranks restarts on ``np_to``: right
    after the restart every field (surface, stratigraphy with dual lithology
    and provenance, groundwater, duricrust, geochemistry, the composition of
    the last routing) equals the checkpointed state node by node, the
    per-rank geochemistry budgets keep their totals, and the run continues.
    The same from outputs (``rstep``) written on 2 ranks, read on 3."""
    import subprocess
    import sys

    from _helpers import MPI_TIMEOUT, mpi_child_env

    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    for f in FIXTURES_DIR.glob("*.npz"):
        os.symlink(f, tmp_path / f.name)
    text = re.sub(r"dir: *'[^']*'", "dir: 'out'", (FIXTURES_DIR / fixture).read_text())
    (tmp_path / "run.yml").write_text(text)
    (tmp_path / "child.py").write_text(_NP_SCRIPT)

    def run(n, mode, yml, out):
        r = subprocess.run(["mpirun", "-n", str(n), sys.executable, "child.py", mode, yml, out],
                           cwd=tmp_path, env=mpi_child_env(), capture_output=True, text=True,
                           timeout=MPI_TIMEOUT)
        assert r.returncode == 0, r.stdout[-2500:] + r.stderr[-2500:]
        return dict(np.load(tmp_path / out))

    def same(a, b):
        assert set(a) == set(b)
        for k in a:
            if k.startswith("gw") and a[k].ndim == 1 and len(a[k]) < 10:
                np.testing.assert_allclose(b[k], a[k], rtol=1e-12, err_msg=k)
            else:
                assert np.array_equal(a[k], b[k]), k

    a = run(np_from, "ck", "run.yml", "a.npz")
    b = run(np_to, "restart", "run.yml", "b.npz")
    same(a, b)
    if (np_from, np_to) == (2, 3):
        c = run(2, "out", "run.yml", "c.npz")
        tout = float(re.search(r"tout: *([0-9.e+-]+)", text).group(1))
        dt = float(re.search(r"dt: *([0-9.e+-]+)", text).group(1))
        assert tout >= dt
        (tmp_path / "rst.yml").write_text(
            re.sub(r"(\n    tout: *[^\n]+\n)", r"\1    rstep: 1\n", text, count=1))
        d = run(3, "rstep", "rst.yml", "d.npz")
        same(c, d)


def _outputs(folder):
    """Every dataset of every output file of a run, by file and dataset name."""
    import glob

    import h5py

    out = {}
    for f in sorted(glob.glob(os.path.join(folder, "h5", "gospl.*.h5"))):
        with h5py.File(f, "r") as h:
            def keep(name, obj, f=f):
                if isinstance(obj, h5py.Dataset):
                    out[(os.path.basename(f), name)] = obj[()]
            h.visititems(keep)
    return out


def test_checkpoint_at_an_output_time_writes_that_output(tmp_path, monkeypatch):
    """A checkpoint taken when an output is due (between steps, at an output
    time) writes that output before saving the state, as the next step would:
    the restarted run does not write it again; it continues in the run's
    output folder, and every output file equals the continuous run's. Until
    2026-12 the restarted run wrote that output at its first step with the
    discharge recomputed on the restored surface (coupled ASPECT run on Gadi:
    `FA` differed on 14 % of the nodes of the output at the restart time,
    every later output identical), a run stopped there had no output at its
    last time, and the restarted model deleted the output folder (with
    `makedir`, wrote to a new one)."""
    from gospl.model import Model

    monkeypatch.chdir(tmp_path)
    yml = _ck_case(tmp_path, "conta")
    text = (tmp_path / yml).read_text()
    (tmp_path / "contb.yml").write_text(text.replace("dir: 'out'", "dir: 'outb'"))

    m = Model(yml, verbose=False, showlog=False)
    try:
        m.advance(m.tEnd)
        m.finalise()
    finally:
        m.destroy()

    m = Model("contb.yml", verbose=False, showlog=False)
    try:
        m.advance(150.0)                    # an output time (every 50 yr)
        m.checkpoint("ck")
        assert os.path.exists(os.path.join("outb", "h5", "gospl.3.p0.h5"))
    finally:
        m.destroy()
    m = Model("contb.yml", verbose=False, showlog=False, restart="ck")
    try:
        m.advance(m.tEnd)
        m.finalise()
    finally:
        m.destroy()

    # the restarted model continues in the run's folder: outputs 0 to 2 of
    # the first model are kept, 3 (150 yr) is the checkpoint's, 4 (200 yr)
    # the restarted model's
    a, b = _outputs("out"), _outputs("outb")
    assert sorted(a) == sorted(b)
    assert ("gospl.4.p0.h5", "FA") in b
    for k in a:
        assert np.array_equal(a[k], b[k]), k


@pytest.mark.slow
def test_restart_rewrites_the_solute_budget(tmp_path, monkeypatch):
    """A run restarted from an output leaves the geochemistry budget file
    (``gw_solute_budget.csv``) of the continuous run: the rows from the restart
    time on, written by the run that went on, are replaced, not followed by the
    restarted run's (2026-12-13: a showcase restart at 400 kyr of a 500 kyr run
    had its 400-500 kyr rows twice, and the flux plotted against time went back)."""
    from gospl.model import Model

    monkeypatch.chdir(tmp_path)
    for f in FIXTURES_DIR.glob("*.npz"):
        os.symlink(f, tmp_path / f.name)
    text = re.sub(r"dir: *'[^']*'", "dir: 'out'", (FIXTURES_DIR / "minimal_gw_geochem.yml").read_text())
    (tmp_path / "gw.yml").write_text(text)
    (tmp_path / "gw_r.yml").write_text(text.replace("    strat: 10.\n", "    strat: 10.\n    rstep: 1\n"))
    for yml in ("gw.yml", "gw_r.yml"):
        m = Model(yml, verbose=False, showlog=False)
        try:
            m.runProcesses()
        finally:
            m.destroy()
        if yml == "gw.yml":
            full = (tmp_path / "out" / "gw_solute_budget.csv").read_text()
    rows = [r.split(",") for r in full.strip().split("\n")]
    again = [r.split(",") for r in (tmp_path / "out" / "gw_solute_budget.csv").read_text().strip().split("\n")]
    assert [r[0] for r in again] == [r[0] for r in rows]          # header, then each time once
    assert again[0] == rows[0]
    np.testing.assert_allclose(np.array(again[1:], dtype=float), np.array(rows[1:], dtype=float),
                               rtol=1e-4, atol=1e-30)
