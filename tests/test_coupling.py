"""
Step-by-step driving (`Model.runStep`, `advance`, `finalise`, `getField`) and
tectonic rates set in memory (`Tectonics.setTectonics`), the goSPL side of a
coupling with another code (e.g. a geodynamic model).

Every test compares a run driven from memory with the same run driven by
`runProcesses` and the input file's tectonic events: they must be bitwise
equal (serial).
"""
import os
import shutil
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("petsc4py")

pytestmark = [pytest.mark.coupling, pytest.mark.slow]

FIX = Path(__file__).resolve().parent / "fixtures"


def _model(tmp_path, name, yml):
    from gospl.model import Model

    (tmp_path / name).write_text(yml)
    return Model(name, verbose=False, showlog=False)


def _state(model):
    return {k: model.getField(k) for k in ("elev", "erodep", "EDrate", "FA")}


def _run(tmp_path, name, yml, drive):
    cwd = os.getcwd()
    os.chdir(tmp_path)
    model = None
    try:
        model = _model(tmp_path, name, yml)
        drive(model)
        out = _state(model)
        out["t"] = model.time
        if model.stratH is not None:
            out["stratH"] = model.stratH.copy()
            out["stratZ"] = model.stratZ.copy()
        return out
    finally:
        if model is not None:
            model.destroy()
        os.chdir(cwd)


def _same(a, b):
    assert a.keys() == b.keys()
    for k in a:
        assert np.array_equal(np.asarray(a[k]), np.asarray(b[k])), k


def _with_output(yml, d):
    return yml.replace("dir: 'flat_advect'", "dir: '%s'" % d).replace(
        "dir: 'minimal_strat'", "dir: '%s'" % d)


@pytest.fixture
def flat(tmp_path):
    for f in ("flat_advect.yml", "flat_advect.npz"):
        shutil.copy(FIX / f, tmp_path / f)
    d = dict(np.load(tmp_path / "flat_advect.npz"))
    d["up"] = 1.0e-3 * d["v"][:, 0] / 16000.0
    np.savez(tmp_path / "flat_advect.npz", **d)
    return tmp_path, d


def test_runstep_and_advance_equal_runprocesses(flat):
    """`advance` in two calls (and `finalise`) gives the run of `runProcesses`,
    including the last output (written at the end time)."""
    tmp, _ = flat
    yml = (tmp / "flat_advect.yml").read_text()

    def drive(m):
        assert m.advance(5.0e3) == 5.0e3
        assert m.advance(2.0e4) == m.tEnd           # stops at the end time
        assert not m.runStep()                      # nothing left to run
        m.finalise()
        m.finalise()                                # second call: no-op

    a = _run(tmp, "a.yml", _with_output(yml, "outA"), lambda m: m.runProcesses())
    b = _run(tmp, "b.yml", _with_output(yml, "outB"), drive)
    _same(a, b)
    import h5py
    with h5py.File(tmp / "outA/h5/gospl.1.p0.h5") as fa, h5py.File(tmp / "outB/h5/gospl.1.p0.h5") as fb:
        assert np.array_equal(fa["elev"][:], fb["elev"][:])


def test_runprocesses_resumes_when_tend_is_raised(flat):
    """Calling `runProcesses` again after raising `tEnd` resumes the run (as
    before the step API: the geochemistry tests drive runs this way), and
    `advance` then continues from there; equal to one run to the later end."""
    tmp, _ = flat
    yml = (tmp / "flat_advect.yml").read_text()

    def drive(m):
        end = m.tEnd
        m.tEnd = 5.0e3
        m.runProcesses()
        assert m.time == 5.0e3
        m.runProcesses()                  # same end: nothing more
        assert m.time == 5.0e3
        m.tEnd = end
        m.runProcesses()
        assert m.time == end

    a = _run(tmp, "a.yml", _with_output(yml, "outA"), lambda m: m.runProcesses())
    b = _run(tmp, "b.yml", _with_output(yml, "outB"), drive)
    _same(a, b)


@pytest.mark.parametrize("scheme", ["upwind", "iioe2"])
def test_set_tectonics_equals_file_event_eulerian(flat, scheme):
    """Rates set in memory (whole mesh, and per rank in local order) equal
    the same rates read from the input file's event (Eulerian schemes)."""
    tmp, d = flat
    yml = (tmp / "flat_advect.yml").read_text().replace("'iioe2'", "'%s'" % scheme)
    filed = yml.replace("hdisp: ['flat_advect','uv']",
                        "hdisp: ['flat_advect','uv']\n      upsub: ['flat_advect','up']")
    nofile = yml[: yml.index("tectonics:")] + yml[yml.index("output:"):]

    def whole(m):
        m.setTectonics(upsub=d["up"], hdisp=d["uv"], whole=True)
        m.advance(m.tEnd)

    def local(m):
        ids = m.getLocalIDs()
        m.setTectonics(upsub=d["up"][ids], hdisp=d["uv"][ids])
        m.advance(m.tEnd)

    a = _run(tmp, "a.yml", _with_output(filed, "outA"), lambda m: m.runProcesses())
    b = _run(tmp, "b.yml", _with_output(nofile, "outB"), whole)
    c = _run(tmp, "c.yml", _with_output(nofile, "outC"), local)
    _same(a, b)
    _same(a, c)
    # the rates did move and lift the surface
    assert not np.array_equal(a["elev"], np.load(tmp / "flat_advect.npz")["z"])


@pytest.mark.parametrize("remap", [None, 1.0])
def test_set_tectonics_equals_file_events_interp(tmp_path, remap):
    """`advect: interp` (and `interp_remap`) with stratigraphy: two coupling
    intervals set in memory equal two file events with the same rates; the
    displacement of the first interval, due when the second is set, is
    applied, not dropped."""
    for f in ("minimal_strat.yml", "mesh.npz"):
        shutil.copy(FIX / f, tmp_path / f)
    v = np.load(tmp_path / "mesh.npz")["v"]
    vel = np.zeros_like(v)
    vel[:, 0] = (np.ptp(v[:, 0]) / 600.0) * (v[:, 1] - v[:, 1].mean()) / np.ptp(v[:, 1])
    vel2 = -0.5 * vel
    up = 1.0e-2 * (v[:, 0] - v[:, 0].min()) / np.ptp(v[:, 0])
    np.savez(tmp_path / "rates.npz", h1=vel, h2=vel2, up=up)
    yml = (tmp_path / "minimal_strat.yml").read_text()
    dom = "domain:\n    advect: 'interp'\n"
    if remap is not None:
        dom += "    interp_remap: %r\n" % remap
    yml = yml.replace("domain:\n", dom, 1)
    filed = yml + ("\ntectonics:\n  - start: 0.\n    end: 60.\n"
                   "    hdisp: ['rates', 'h1']\n    upsub: ['rates', 'up']\n"
                   "  - start: 60.\n    end: 100.\n    hdisp: ['rates', 'h2']\n")

    def drive(m):
        m.setTectonics(upsub=up, hdisp=vel, duration=60.0, whole=True)
        m.advance(60.0)
        m.setTectonics(hdisp=vel2, duration=40.0, whole=True)
        m.advance(m.tEnd)
        m.finalise()

    a = _run(tmp_path, "a.yml", _with_output(filed, "outA"), lambda m: m.runProcesses())
    b = _run(tmp_path, "b.yml", _with_output(yml, "outB"), drive)
    _same(a, b)


def test_set_tectonics_checks(flat):
    tmp, d = flat
    yml = (tmp / "flat_advect.yml").read_text()
    nofile = yml[: yml.index("tectonics:")] + yml[yml.index("output:"):]

    def drive(m):
        with pytest.raises(ValueError, match="shape"):
            m.setTectonics(upsub=d["up"][:10])
        with pytest.raises(KeyError, match="unknown field"):
            m.getField("nope")
        own = m.getOwnedNodes()
        assert np.array_equal(np.sort(m.getLocalIDs()[own]), np.arange(len(d["z"])))

    _run(tmp, "b.yml", _with_output(nofile, "outB"), drive)


@pytest.mark.parametrize("scheme", ["upwind", "iioe2", "interp"])
def test_moved_erodep(flat, scheme):
    """`movedErodep` records the change of ``erodep`` made by the horizontal
    motion: with no surface process (K = 0) and a non-zero ``erodep``, the
    whole change over two intervals is the moved part (the first call starts
    the record)."""
    tmp, d = flat
    yml = (tmp / "flat_advect.yml").read_text().replace("'iioe2'", "'%s'" % scheme)
    nofile = yml[: yml.index("tectonics:")] + yml[yml.index("output:"):]
    v = d["v"]
    hd = np.column_stack([d["uv"][:, 0], d["uv"][:, 1], 0.0 * v[:, 0]])
    ed = 50.0 * np.exp(-((v[:, 0] - 8000.0) ** 2 + (v[:, 1] - 8000.0) ** 2) / 4.0e6)
    res = {}

    def drive(m):
        ids = m.getLocalIDs()
        m.cumEDLocal.setArray(ed[ids])
        m.localToGlobal(m.cumEDLocal, m.cumED)
        assert np.array_equal(m.movedErodep(), np.zeros(m.lpoints))
        for t in (5000.0, 10000.0):
            e0 = m.getField("erodep")
            if scheme == "interp":
                m.setTectonics(upsub=d["up"], hdisp=hd, duration=t - m.tNow, whole=True)
            else:
                m.setTectonics(upsub=d["up"][ids], hdisp=hd[ids])
            m.advance(t)
            m.flushTectonics()
            de = m.getField("erodep") - e0
            mv = m.movedErodep()
            assert np.abs(de).max() > 0.1
            np.testing.assert_allclose(mv, de, rtol=0.0, atol=1.0e-12)
        res["ok"] = True

    _run(tmp, "b.yml", _with_output(nofile, "outB"), drive)
    assert res["ok"]


_MPI_SCRIPT = r'''
import sys
import numpy as np
from mpi4py import MPI
from gospl.model import Model

def gather(m):
    own = m.getOwnedNodes()
    ids = m.getLocalIDs()[own]
    out = {}
    for k in ("elev", "erodep"):
        v = m.getField(k)[own]
        allv = MPI.COMM_WORLD.gather((ids, v), root=0)
        if MPI.COMM_WORLD.rank == 0:
            full = np.zeros(sum(len(a) for a, _ in allv))
            for a, b in allv:
                full[a] = b
            out[k] = full
    return out

case, yml, outfile = sys.argv[1], sys.argv[2], sys.argv[3]
m = Model(yml, verbose=False, showlog=False)
d = np.load("rates.npz")
if case == "file":
    m.runProcesses()
elif case == "local":
    ids = m.getLocalIDs()
    m.setTectonics(upsub=d["up"][ids], hdisp=d["h1"][ids])
    m.advance(m.tEnd)
else:
    m.setTectonics(upsub=d["up"], hdisp=d["h1"], duration=60.0, whole=True)
    m.advance(60.0)
    m.setTectonics(hdisp=d["h2"], duration=40.0, whole=True)
    m.advance(m.tEnd)
m.finalise()
res = gather(m)
m.destroy()
if MPI.COMM_WORLD.rank == 0:
    np.savez(outfile, **res)
'''


@pytest.mark.mpi
@pytest.mark.parallel
@pytest.mark.parametrize("scheme", ["upwind", "interp"])
def test_set_tectonics_equals_file_events_np2(tmp_path, scheme):
    """At np=2, rates set in memory (this rank's nodes in local order for the
    Eulerian scheme; whole mesh over two intervals with `interp_remap`) give
    bitwise the run of the same rates read from the input file's events."""
    import subprocess
    import sys

    from _helpers import MPI_TIMEOUT, mpi_child_env

    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    for f in ("minimal_strat.yml", "mesh.npz"):
        shutil.copy(FIX / f, tmp_path / f)
    v = np.load(tmp_path / "mesh.npz")["v"]
    vel = np.zeros_like(v)
    vel[:, 0] = (np.ptp(v[:, 0]) / 600.0) * (v[:, 1] - v[:, 1].mean()) / np.ptp(v[:, 1])
    if scheme == "upwind":
        vel *= 1.0e-2           # stable for the Eulerian scheme at dt = 10 yr
    up = 1.0e-2 * (v[:, 0] - v[:, 0].min()) / np.ptp(v[:, 0])
    np.savez(tmp_path / "rates.npz", h1=vel, h2=-0.5 * vel, up=up)
    yml = (tmp_path / "minimal_strat.yml").read_text()
    if scheme == "interp":
        yml = yml.replace("domain:\n", "domain:\n    advect: 'interp'\n    interp_remap: 1.0\n", 1)
        tec = ("\ntectonics:\n  - start: 0.\n    end: 60.\n"
               "    hdisp: ['rates', 'h1']\n    upsub: ['rates', 'up']\n"
               "  - start: 60.\n    end: 100.\n    hdisp: ['rates', 'h2']\n")
        mem = "whole"
    else:
        yml = yml.replace("domain:\n", "domain:\n    advect: 'upwind'\n", 1)
        tec = ("\ntectonics:\n  - start: 0.\n    end: 100.\n"
               "    hdisp: ['rates', 'h1']\n    upsub: ['rates', 'up']\n")
        mem = "local"
    (tmp_path / "file.yml").write_text(_with_output(yml, "outF") + tec)
    (tmp_path / "mem.yml").write_text(_with_output(yml, "outM"))
    (tmp_path / "child.py").write_text(_MPI_SCRIPT)
    res = {}
    for case, y in (("file", "file.yml"), (mem, "mem.yml")):
        out = tmp_path / ("%s.npz" % case)
        r = subprocess.run(["mpirun", "-n", "2", sys.executable, "child.py", case, y, str(out)],
                           cwd=tmp_path, env=mpi_child_env(), capture_output=True, text=True,
                           timeout=MPI_TIMEOUT)
        assert r.returncode == 0 and out.exists(), r.stdout[-2000:] + r.stderr[-2000:]
        res[case] = dict(np.load(out))
    for k in ("elev", "erodep"):
        assert np.array_equal(res["file"][k], res[mem][k]), k


_SUBCOMM_SCRIPT = r'''
import sys
import numpy as np
from mpi4py import MPI

# argv: mode (init | set | world), ranks per goSPL model, one input per model
world = MPI.COMM_WORLD
mode, per, ymls = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
color = world.rank // per
comm = world.Split(color, world.rank)
import petsc4py
if mode == "init":
    # the program initialises PETSc on goSPL's ranks only
    petsc4py.init(sys.argv[:1], comm=comm)
else:
    # PETSc on all the ranks, as deal.II does when built with PETSc
    petsc4py.init(sys.argv[:1])
import gospl
if mode == "set":
    gospl.set_comm(comm)
if color < len(ymls):
    from gospl.model import Model

    yml = ymls[color]
    m = Model(yml, verbose=False, showlog=False)
    m.runProcesses()
    own = m.getOwnedNodes()
    ids = m.getLocalIDs()[own]
    parts = gospl.COMM.gather((ids, m.getField("elev")[own], m.getField("erodep")[own],
                               m.getField("FA")[own]), root=0)
    size = gospl.COMM.Get_size()
    m.destroy()
    if gospl.COMM.Get_rank() == 0:
        n = sum(len(p[0]) for p in parts)
        out = {k: np.zeros(n) for k in ("elev", "erodep", "FA")}
        for p in parts:
            for j, k in enumerate(("elev", "erodep", "FA")):
                out[k][p[0]] = p[1 + j]
        np.savez(yml.replace(".yml", ".npz"), size=size, **out)
# the other ranks (another code's) wait here: a goSPL collective on the world
# communicator would hang the job or mix the models' data
world.Barrier()
'''


def _run_child(tmp_path, nproc, args):
    import subprocess
    import sys

    from _helpers import MPI_TIMEOUT, mpi_child_env

    r = subprocess.run(["mpirun", "-n", str(nproc), sys.executable, "child.py"] + args,
                       cwd=tmp_path, env=mpi_child_env(), capture_output=True, text=True,
                       timeout=MPI_TIMEOUT)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]


@pytest.mark.mpi
@pytest.mark.parallel
@pytest.mark.parametrize("case", ["petsc-on-sub", "set-comm-halves", "set-comm-one-rank"])
def test_models_on_part_of_the_ranks(tmp_path, case):
    """goSPL on part of the ranks of a 4-rank job gives bitwise the run of the
    same model alone: (petsc-on-sub) PETSc initialised on goSPL's ranks only,
    two different models on the two halves; (set-comm-halves) PETSc
    initialised on all the ranks, as by a deal.II built with PETSc, and
    `gospl.set_comm` on each half; (set-comm-one-rank) the same with one
    goSPL rank and three idle ones, ASPECT's Landlab-plugin layout. A goSPL
    collective or PETSc object on the world communicator would hang the job
    or mix the models' data."""
    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    for f in ("minimal_strat.yml", "mesh.npz"):
        shutil.copy(FIX / f, tmp_path / f)
    yml = (tmp_path / "minimal_strat.yml").read_text()
    texts = {"a": _with_output(yml, "outA"),
             "b": _with_output(yml, "outB").replace("K: 4.0e-6", "K: 8.0e-6").replace("dt: 10.", "dt: 20.")}
    (tmp_path / "child.py").write_text(_SUBCOMM_SCRIPT)
    mode, per, names = {"petsc-on-sub": ("init", 2, "ab"), "set-comm-halves": ("set", 2, "ab"),
                        "set-comm-one-rank": ("set", 1, "a")}[case]
    for tag in ("job", "alone"):
        for k in names:
            (tmp_path / ("%s_%s.yml" % (k, tag))).write_text(
                texts[k].replace("dir: 'out", "dir: '%s_out" % tag))
    _run_child(tmp_path, 4, [mode, str(per)] + ["%s_job.yml" % k for k in names])
    for k in names:
        _run_child(tmp_path, per, ["world", str(per), "%s_alone.yml" % k])
    res = {tag: {k: dict(np.load(tmp_path / ("%s_%s.npz" % (k, tag)))) for k in names}
           for tag in ("job", "alone")}
    for k in names:
        assert int(res["job"][k]["size"]) == per
        for f in ("elev", "erodep", "FA"):
            assert np.array_equal(res["job"][k][f], res["alone"][k][f]), (k, f)
    if len(names) == 2:
        assert not np.array_equal(res["job"]["a"]["elev"], res["job"]["b"]["elev"])


def test_set_comm_after_import_is_refused():
    """`gospl.set_comm` after goSPL's modules are imported would leave them
    on the old communicator: refused with a clear message."""
    import gospl
    import gospl.model  # noqa: F401

    with pytest.raises(RuntimeError, match="before importing"):
        gospl.set_comm(gospl.COMM)
