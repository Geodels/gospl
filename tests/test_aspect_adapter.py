"""
gospl.coupling.aspect (the module ASPECT's surface-process plugin loads),
driven by gospl.coupling.mock_aspect (ASPECT's calls, without ASPECT).

Each case runs in its own process (the adapter sets goSPL's communicator
before importing the model): a coupled run through the mock, and goSPL driven
directly (`setTectonics` + `advance`) or by file events with the same rates.
"""
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("petsc4py")
pytest.importorskip("scipy")

pytestmark = [pytest.mark.coupling, pytest.mark.slow]

FIX = Path(__file__).resolve().parent / "fixtures"
YEAR = 60.0 * 60.0 * 24.0 * 365.2425
TIMES = [0.0, 1700.0, 4800.0, 7100.0, 10000.0]          # ASPECT times (yr)

_CHILD = r'''
import json, sys
import numpy as np
from mpi4py import MPI

cfg = json.loads(sys.argv[1])
case, mode = cfg["case"], cfg["mode"]
Y = 60.0 * 60.0 * 24.0 * 365.2425
world = MPI.COMM_WORLD


def rates_box(p, t):
    v = np.zeros((len(p), 3))
    v[:, 0] = 0.01 / Y + 0.0 * p[:, 0]
    v[:, 1] = -0.004 / Y
    v[:, 2] = (1.0e-3 + 2.0e-8 * (p[:, 0] - 2000.0)) / Y
    return v


def rates_profile(p, t):
    v = np.zeros((len(p), 2))
    v[:, 0] = (0.005 + 2.0e-7 * p[:, 0]) / Y
    v[:, 1] = (1.0e-3 - 3.0e-8 * p[:, 0]) / Y
    return v * cfg.get("vscale", 1.0)


def rates_trench(p, t):
    # surface velocity converging on a trench at x = 12 km (ASPECT frame):
    # 4 cm/yr from the left, -2 cm/yr from the right, the vertical velocity
    # a bump of 1 cm/yr at the stagnation point
    x = p[:, 0]
    v = np.zeros((len(p), 2))
    v[:, 0] = np.interp(x, [11.0e3, 13.0e3], [0.04, -0.02]) / Y
    v[:, 1] = 0.01 * np.maximum(0.0, 1.0 - np.abs(x - 12.0e3 - 1.0e3 / 3.0) / 2.0e3) / Y
    return v


W = np.array([0.0, 0.0, cfg.get("w", 2.0e-9)])         # rad/yr about z
VR = cfg.get("vr", 2.0e-3)


def rates_sphere(p, t):
    n = p / np.linalg.norm(p, axis=1)[:, None]
    return (np.cross(W, p) + VR * n) / Y


def gather_fields(m, comm, arr=None):
    own = m.getOwnedNodes()
    ids = m.getLocalIDs()[own]
    arr = m.getField("elev") if arr is None else arr
    parts = comm.gather((ids, arr[own]), root=0)
    if comm.Get_rank() != 0:
        return None, None
    order = np.concatenate([p[0] for p in parts])
    z = np.zeros(len(order))
    for i, v in parts:
        z[i] = v
    return z, order


if mode == "coupled":
    from gospl.coupling import mock_aspect as ma
    import gospl.coupling.aspect as A

    vel = {"box": rates_box, "interp": rates_box, "profile": rates_profile,
           "sphere": rates_sphere}[case]
    if cfg.get("vel") == "trench":
        vel = rates_trench
    times = np.array(cfg["times"]) * Y
    if case == "sphere":
        surf = ma.sphere_surface(800, 6371.0e3)
        dim, sph = 3, True
    elif case == "profile":
        surf = ma.profile_surface(2000.0, 18000.0, 33, 30.0e3)
        if cfg.get("surf_x") is not None:
            sx = np.asarray(cfg["surf_x"], dtype=np.float64)
            surf = np.column_stack([sx, np.full(len(sx), 30.0e3)])
        dim, sph = 2, False
    else:
        surf = ma.box_surface(2000.0, 18000.0, 2000.0, 18000.0, 9, 9, 30.0e3)
        dim, sph = 3, False
    snaps = []

    def on_step(k, t):
        import gospl
        snaps.append(gather_fields(A.get_model(), gospl.COMM)[0])

    res = ma.run(cfg["script"], vel, times, surf, dim=dim, spherical=sph,
                 n_ranks=cfg["n_ranks"], finalize=False, on_step=on_step,
                 checkpoint_at=cfg.get("checkpoint_at"), resume=cfg.get("resume"),
                 module_state=cfg.get("module_state", True),
                 mesh_degree=cfg.get("degree"), mesh_info=cfg.get("mesh_info", True))
    out = {}
    if world.Get_rank() < cfg["n_ranks"]:
        import gospl
        m = A.get_model()
        z, order = gather_fields(m, gospl.COMM)
        area = gather_fields(m, gospl.COMM, m.larea)[0]
        car = m.getCarried(A._RELIEF)
        car = gather_fields(m, gospl.COMM, car)[0] if car is not None else None
        spc = (gather_fields(m, gospl.COMM, A._st.aspectSpacing())[0]
               if cfg.get("spacing") else None)
        hist = A._st.history
        npts = gospl.COMM.allreduce(len(A._st.points))
        if case == "sphere" and not A._st.coarse:
            # the rates the adapter gives goSPL, against omega x x_goSPL
            pts = A._st.points
            v = rates_sphere(pts, 0.0)
            up, hd = A._st.rates({"x velocity": v[:, 0], "y velocity": v[:, 1],
                                  "z velocity": v[:, 2]})
            ex = np.cross(W, m.lcoords)
            herr = np.abs(hd - ex).max() / np.abs(ex).max()
            uerr = np.abs(up - VR).max() / VR
            errs = gospl.COMM.gather((herr, uerr), root=0)
        if world.Get_rank() == 0:
            out = dict(z=z, order=order, npts=npts, steps=[h["steps"] for h in hist],
                       vol=[h["volume"] for h in hist], volret=[h["volume_returned"] for h in hist],
                       volsplit=[(h["volume_uplift"], h["volume_sediment"], h["volume_advection"])
                                 for h in hist],
                       volload=[h["volume_load"] for h in hist],
                       voloff=[h.get("volume_offset", 0.0) for h in hist],
                       volrel=[h.get("volume_relief", 0.0) for h in hist],
                       disp=res["displacement"], initial=res["initial"], near=res["near"],
                       z_steps=np.array(snaps),
                       disp_steps=np.array([h["displacement"] for h in res["history"]]))
            if car is not None:
                out["car"] = car
            if spc is not None:
                out["L"] = spc
            if case == "sphere" and not A._st.coarse:
                out["herr"] = max(e[0] for e in errs)
                out["uerr"] = max(e[1] for e in errs)
            if case == "profile":
                out["dh"] = res["dh"]
                out["centres"] = A._st.centres
                out["area"] = area
        A.finalize()
    world.Barrier()
    if world.Get_rank() == 0:
        np.savez(cfg["out"], **out)
else:
    # goSPL alone, the same rates on its own nodes
    from gospl.model import Model
    import gospl

    m = Model(cfg["yml"], verbose=False, showlog=False)
    z_init, _ = gather_fields(m, gospl.COMM)
    x = m.lcoords
    if case == "box":
        p = x[:, :2] + 2000.0
        v = rates_box(np.column_stack([p, np.zeros(len(p))]), 0.0) * Y
        m.setTectonics(upsub=v[:, 2], hdisp=np.column_stack([v[:, 0], v[:, 1], 0.0 * v[:, 0]]))
        m.advance(cfg["t_end"])
    elif case == "profile":
        v = rates_profile(np.column_stack([x[:, 0] + 2000.0]), 0.0) * Y
        m.setTectonics(upsub=v[:, 1], hdisp=np.column_stack([v[:, 0], 0.0 * v[:, 0], 0.0 * v[:, 0]]))
        m.advance(cfg["t_end"])
    elif case == "sphere":
        # the adapter's arithmetic: ASPECT's velocity on its sphere (m/s),
        # radial part as uplift, tangential part scaled to goSPL's radius
        Rg, Ra = float(np.linalg.norm(x[0])), 6371.0e3
        n = x / np.linalg.norm(x, axis=1)[:, None]
        v = rates_sphere(n * Ra, 0.0) * Y
        up = np.einsum("ij,ij->i", v, n)
        m.setTectonics(upsub=up, hdisp=(v - up[:, None] * n) * (Rg / Ra))
        m.advance(cfg["t_end"])
    else:
        m.runProcesses()           # file events
    m.finalise()
    z, order = gather_fields(m, gospl.COMM)
    m.destroy()
    if world.Get_rank() == 0:
        np.savez(cfg["out"], z=z, z_init=z_init)
'''


def _child(tmp, nproc, cfg):
    from _helpers import MPI_TIMEOUT, mpi_child_env

    if nproc > 1 and shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    cmd = ([sys.executable] if nproc == 1 else
           ["mpirun", "-n", str(nproc), sys.executable]) + ["child.py", json.dumps(cfg)]
    r = subprocess.run(cmd, cwd=tmp, env=mpi_child_env(), capture_output=True, text=True,
                       timeout=MPI_TIMEOUT)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
    return dict(np.load(tmp / cfg["out"]))


def _flat(tmp, scheme="upwind", extra=""):
    for f in ("flat_advect.yml", "flat_advect.npz"):
        shutil.copy(FIX / f, tmp / f)
    yml = (tmp / "flat_advect.yml").read_text().replace("'iioe2'", "'%s'%s" % (scheme, extra))
    head, rest = yml.split("tectonics:")
    yml = head + rest[rest.index("output:"):]
    (tmp / "flat_advect.yml").write_text(yml)
    (tmp / "child.py").write_text(_CHILD)
    return yml


def _script(tmp, name, **opts):
    args = ", ".join("%s=%r" % kv for kv in opts.items())
    (tmp / (name + ".py")).write_text(
        "from gospl.coupling.aspect import *\nconfigure(%s)\n" % args)
    return name + ".py"


@pytest.mark.parametrize("np_job,n_ranks", [(1, 1), (4, 2)])
def test_box_coupling_equals_gospl_alone(tmp_path, np_job, n_ranks):
    """3-D box, ASPECT time steps that are not multiples of goSPL's: whole
    goSPL steps each call (0, 0, 1, 1, 2 steps), the coupled run bitwise equal
    to goSPL driven directly with the same rates; ASPECT's surface = goSPL's
    elevation - datum at the nearest goSPL node. (4, 2): goSPL on 2 of 4
    ranks, PETSc initialised on all of them (`initialize` gets the handle)."""
    if np_job > 1:
        pytest.importorskip("mpi4py")
    _flat(tmp_path)
    s = _script(tmp_path, "gospl_surface", input="flat_advect.yml",
                xy_offset=(2000.0, 2000.0), datum=100.0)
    c = _child(tmp_path, np_job, dict(case="box", mode="coupled", script=s, times=TIMES,
                                      n_ranks=n_ranks, out="c.npz"))
    r = _child(tmp_path, n_ranks, dict(case="box", mode="alone", yml="flat_advect.yml",
                                       t_end=1.0e4, out="r.npz"))
    assert list(c["steps"]) == [0, 0, 1, 1, 2]
    assert np.array_equal(c["z"], r["z"])
    ids = c["order"][c["near"]]
    np.testing.assert_allclose(c["disp"], c["z"][ids] - 100.0, rtol=0, atol=1e-9)
    # after EVERY ASPECT step its surface is goSPL's current elevation (no lag)
    for zk, dk in zip(c["z_steps"], c["disp_steps"]):
        np.testing.assert_allclose(dk, zk[ids] - 100.0, rtol=0, atol=1e-9)
    # ASPECT's initial surface: goSPL's initial elevation (after its set-up)
    np.testing.assert_allclose(c["initial"], r["z_init"][ids] - 100.0, rtol=0, atol=1e-12)


def test_interp_coupling_equals_file_events(tmp_path):
    """`advect: interp` with remaps: the coupled run applies each interval's
    displacement once, when goSPL reaches the end of the interval
    (`flushTectonics`), as the file events of the same intervals do."""
    yml = _flat(tmp_path, scheme="interp", extra="\n    interp_remap: 0.5")
    yml = yml.replace("tout: 1.e4", "tout: 2500.")
    (tmp_path / "flat_advect.yml").write_text(yml)
    s = _script(tmp_path, "gospl_surface", input="flat_advect.yml",
                xy_offset=(2000.0, 2000.0))
    c = _child(tmp_path, 1, dict(case="interp", mode="coupled", script=s, times=TIMES,
                                 n_ranks=1, out="c.npz"))
    # file events: the intervals goSPL ran ([0, 2500], [2500, 5000], [5000, 10000])
    d = dict(np.load(tmp_path / "flat_advect.npz"))
    x = d["v"]
    p = x[:, :2] + 2000.0
    d["hv"] = np.column_stack([0.01 + 0 * p[:, 0], -0.004 + 0 * p[:, 0], 0 * p[:, 0]])
    d["up"] = 1.0e-3 + 2.0e-8 * (p[:, 0] - 2000.0)
    # the same m/s -> m/yr round trip as the adapter
    d["hv"] = (d["hv"] / YEAR) * YEAR
    d["up"] = (d["up"] / YEAR) * YEAR
    np.savez(tmp_path / "rates.npz", **d)
    ev = "".join("  - start: %r\n    end: %r\n    hdisp: ['rates', 'hv']\n    upsub: ['rates', 'up']\n"
                 % (a, b) for a, b in ((0.0, 2500.0), (2500.0, 5000.0), (5000.0, 10000.0)))
    head, tail = yml.split("output:")
    (tmp_path / "file.yml").write_text(head + "tectonics:\n" + ev + "\noutput:" +
                                       tail.replace("dir: 'flat_advect'", "dir: 'fileout'"))
    r = _child(tmp_path, 1, dict(case="interp", mode="alone", yml="file.yml", out="r.npz"))
    assert list(c["steps"]) == [0, 0, 1, 1, 2]
    assert np.array_equal(c["z"], r["z"])
    # each interval's displacement is in the change returned for it: ASPECT's
    # surface after the call that brought goSPL to 5000 yr (ASPECT 7100 yr)
    # is goSPL's output at 5000 yr, which includes the displacement due then
    import h5py
    ids = c["order"][c["near"]]
    with h5py.File(tmp_path / "flat_advect" / "h5" / "gospl.2.p0.h5", "r") as h:
        z5 = np.zeros(len(c["order"]))
        z5[c["order"]] = h["elev"][:, 0]
    np.testing.assert_allclose(c["disp_steps"][3], z5[ids], rtol=0, atol=1e-9)
    for zk, dk in zip(c["z_steps"], c["disp_steps"]):
        np.testing.assert_allclose(dk, zk[ids], rtol=0, atol=1e-9)


def test_profile_coupling(tmp_path):
    """2-D ASPECT box: the profile's velocity reaches every goSPL node
    (linear in x: interpolation exact), and the change returned at each
    profile point is the area- and hat-weighted mean of goSPL's change (each
    node shared linearly between its two nearest points), whose volume,
    linear between points, is goSPL's."""
    _flat(tmp_path)
    s = _script(tmp_path, "gospl_surface", input="flat_advect.yml",
                xy_offset=(2000.0, 2000.0), profile_spacing=500.0)
    c = _child(tmp_path, 1, dict(case="profile", mode="coupled", script=s, times=TIMES,
                                 n_ranks=1, out="c.npz"))
    r = _child(tmp_path, 1, dict(case="profile", mode="alone", yml="flat_advect.yml",
                                 t_end=1.0e4, out="r.npz"))
    np.testing.assert_allclose(c["z"], r["z"], rtol=0, atol=1e-9)
    d = np.load(tmp_path / "flat_advect.npz")
    v = d["v"]
    z0 = c["z_steps"][0]          # after ASPECT's first call (step 0: nothing returned)
    cen, a = c["centres"], c["area"]
    nb = len(cen)
    u = np.clip((v[:, 0] + 2000.0 - cen[0]) / (cen[1] - cen[0]), 0.0, nb - 1.0)
    i0 = np.minimum(np.floor(u).astype(int), nb - 2)
    t = u - i0
    dz = c["z"] - z0

    def hat(f):
        return np.bincount(i0, f * (1 - t), nb) + np.bincount(i0 + 1, f * t, nb)

    np.testing.assert_allclose(c["dh"], hat(a * dz) / hat(a), rtol=1e-10, atol=1e-12)
    # the profile's volume: each point's value times its hat area is goSPL's
    np.testing.assert_allclose(np.sum(hat(a) * c["dh"]), np.sum(a * dz), rtol=1e-10)
    # a bin mean (each node to its nearest point only) differs
    b = np.rint(u).astype(int)
    assert np.abs(c["dh"] - np.bincount(b, a * dz, nb) / np.bincount(b, a, nb)).max() > 1e-6


@pytest.mark.parametrize("degree", [2, None])
def test_profile_spacing_from_aspect(tmp_path, degree):
    """``profile_spacing="aspect"`` and ``smoothing="aspect"`` on a 2-D box:
    the 33 surface nodes the plugin sends (500 m apart) are the support
    points of degree-2 elements, so ASPECT's vertices are 1000 m apart; the
    run equals the one with both set by hand to 1000 m. ``degree=None``: an
    older plugin that does not send the degree, taken as 2 (ASPECT's
    default)."""
    _flat(tmp_path)
    runs = {}
    for tag, opts in (("hand", dict(profile_spacing=1000.0, smoothing=1000.0)),
                      ("auto", dict(profile_spacing="aspect", smoothing="aspect"))):
        s = _script(tmp_path, "gs_" + tag, input="flat_advect.yml",
                    xy_offset=(2000.0, 2000.0), **opts)
        runs[tag] = _child(tmp_path, 1, dict(case="profile", mode="coupled", script=s,
                                             times=TIMES, n_ranks=1, degree=degree,
                                             spacing=tag == "auto", out=tag + ".npz"))
    hand, auto = runs["hand"], runs["auto"]
    np.testing.assert_allclose(auto["centres"], hand["centres"], rtol=0, atol=1e-9)
    np.testing.assert_allclose(auto["L"], 1000.0, rtol=1e-12)
    assert np.abs(hand["dh"]).max() > 1.0
    np.testing.assert_allclose(auto["dh"], hand["dh"], rtol=0, atol=1e-9 * np.abs(hand["dh"]).max())
    np.testing.assert_allclose(auto["z"], hand["z"], rtol=0, atol=1e-9)


def test_profile_spacing_from_aspect_graded(tmp_path):
    """``profile_spacing="aspect"`` on a graded ASPECT surface (cells of
    2000 m, then 1000 m, then 500 m, degree 2): the profile points are the
    vertices, the hat weights follow the unequal intervals so the returned
    volume is goSPL's, and ``smoothing="aspect"`` takes each node's local
    vertex spacing."""
    _flat(tmp_path)
    verts = np.concatenate([np.arange(2000.0, 8000.0, 2000.0), np.arange(8000.0, 13000.0, 1000.0),
                            np.arange(13000.0, 18000.1, 500.0)])
    sx = np.unique(np.concatenate([verts, 0.5 * (verts[1:] + verts[:-1])]))
    s = _script(tmp_path, "gospl_surface", input="flat_advect.yml", xy_offset=(2000.0, 2000.0),
                profile_spacing="aspect", smoothing="aspect")
    c = _child(tmp_path, 1, dict(case="profile", mode="coupled", script=s, times=TIMES,
                                 n_ranks=1, degree=2, surf_x=sx.tolist(), spacing=True,
                                 out="c.npz"))
    np.testing.assert_array_equal(c["centres"], verts)
    vol, ret = np.asarray(c["vol"]), np.asarray(c["volret"])
    moved = np.abs(vol) > 0
    assert moved.any()
    np.testing.assert_allclose(ret[moved], vol[moved], rtol=1e-10)
    x = np.load(tmp_path / "flat_advect.npz")["v"][:, 0] + 2000.0
    L = c["L"]
    np.testing.assert_allclose(L[x < 7000.0], 2000.0)
    np.testing.assert_allclose(L[(x > 9000.0) & (x < 12000.0)], 1000.0)
    np.testing.assert_allclose(L[x > 13500.0], 500.0)


@pytest.mark.parametrize("case", ["box", "sphere"])
def test_smoothing_from_aspect_3d(tmp_path, case):
    """``smoothing="aspect"`` on a 3-D box (a 9 x 9 grid of surface nodes
    2000 m apart, degree 2: vertices 4000 m apart) and a shell (800 nodes
    sent, degree 1): the smoothing length is the degree times the distance
    between ASPECT's surface nodes, and the box run equals the one with
    ``smoothing=4000``."""
    if case == "box":
        _flat(tmp_path)
        base = dict(input="flat_advect.yml", xy_offset=(2000.0, 2000.0))
        deg, hand = 2, 4000.0
    else:
        _sphere(tmp_path)
        yml = tmp_path / "sph.yml"
        yml.write_text(yml.read_text().replace("    K: 1.e-6", "    K: 0."))
        base = dict(input="sph.yml", outer_radius=6371.0e3)
        deg, hand = 1, None
    s = _script(tmp_path, "gs_auto", smoothing="aspect", **base)
    auto = _child(tmp_path, 1, dict(case=case, mode="coupled", script=s, times=TIMES, n_ranks=1,
                                    degree=deg, spacing=True, out="auto.npz"))
    L = auto["L"]
    if case == "box":
        np.testing.assert_allclose(L, hand, rtol=1e-12)
        s = _script(tmp_path, "gs_hand", smoothing=hand, **base)
        ref = _child(tmp_path, 1, dict(case=case, mode="coupled", script=s, times=TIMES,
                                       n_ranks=1, out="hand.npz"))
        np.testing.assert_allclose(auto["z"], ref["z"], rtol=0, atol=1e-9)
        np.testing.assert_allclose(auto["disp"], ref["disp"], rtol=0, atol=1e-9)
    else:
        # 800 quasi-uniform nodes on the sphere: about sqrt(4 pi R^2 / 800)
        # apart (Fibonacci lattice nearest neighbours, 0.85-1.0 of it)
        d = np.sqrt(4.0 * np.pi * 6371.0e3 ** 2 / 800.0)
        assert 0.7 * d < L.min() and L.max() < 1.1 * d


def test_aspect_spacing_options_checked(tmp_path):
    """``smoothing``/``profile_spacing`` take a positive length, None or
    'aspect'; ``"aspect"`` without the plugin's surface nodes stops with a
    message."""
    import gospl.coupling.aspect as A

    for bad in ("auto", -1.0, 0.0):
        with pytest.raises(ValueError):
            A.configure(smoothing=bad)
        with pytest.raises(ValueError):
            A.configure(profile_spacing=bad)
    _flat(tmp_path)
    s = _script(tmp_path, "gs", input="flat_advect.yml", xy_offset=(2000.0, 2000.0),
                profile_spacing="aspect")
    with pytest.raises(AssertionError, match="did not send its surface nodes"):
        _child(tmp_path, 1, dict(case="profile", mode="coupled", script=s, times=TIMES,
                                 n_ranks=1, mesh_info=False, out="c.npz"))


def _sphere(tmp):
    from scipy.spatial import ConvexHull

    n, R = 3000, 6378137.0
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n)
    th = np.pi * (1 + 5 ** 0.5) * k
    v = R * np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
    cells = ConvexHull(v).simplices.astype(np.int32)
    z = 500.0 + 2000.0 * np.exp(-((v[:, 0] / R - 1.0) ** 2 + (v[:, 1] / R) ** 2 + (v[:, 2] / R) ** 2) / 0.05)
    np.savez(tmp / "sph.npz", v=v, c=cells, z=z)
    (tmp / "sph.yml").write_text("""name: sphere coupling
domain:
    npdata: ['sph','v','c','z']
    flowdir: 5
    advect: 'upwind'
time:
    start: 0.
    end: 1.e4
    tout: 1.e4
    dt: 2500.
spl:
    K: 1.e-6
    d: 0.
    m: 0.5
sea:
    position: -1000.
climate:
  - start: 0.
    uniform: 1.
output:
    dir: 'out'
""")
    (tmp / "child.py").write_text(_CHILD)


@pytest.mark.parametrize("smoothing", [None, 3.0e5])
def test_sphere_coupling(tmp_path, smoothing):
    """Spherical shell with ASPECT's radius (6371 km) != goSPL's (6378 km): a
    rigid rotation plus a radial uplift give goSPL `omega x x_goSPL` and the
    uplift (round-off), and the run equals goSPL driven with them; with
    `smoothing` the returned change keeps the volume (no open edges)."""
    _sphere(tmp_path)
    opts = dict(input="sph.yml", outer_radius=6371.0e3)
    if smoothing:
        opts["smoothing"] = smoothing
    s = _script(tmp_path, "gospl_surface", **opts)
    c = _child(tmp_path, 1, dict(case="sphere", mode="coupled", script=s, times=TIMES,
                                 n_ranks=1, out="c.npz"))
    assert float(c["herr"]) < 1e-12 and float(c["uerr"]) < 1e-12
    if smoothing is None:
        r = _child(tmp_path, 1, dict(case="sphere", mode="alone", yml="sph.yml",
                                     t_end=1.0e4, out="r.npz"))
        assert np.array_equal(c["z"], r["z"])
        np.testing.assert_allclose(c["vol"], c["volret"], rtol=0, atol=0)
    else:
        vol, ret = np.asarray(c["vol"]), np.asarray(c["volret"])
        moved = np.abs(vol) > 0
        assert moved.any()
        np.testing.assert_allclose(ret[moved], vol[moved], rtol=1e-8)


def test_smoothing_keeps_volume_flat(tmp_path):
    """`smoothing` on a flat mesh with open edges: the returned change keeps
    goSPL's volume. The smoothing used the hillslope operator, whose open
    (outlet) edge rows are held fixed: the change smoothed towards them was
    lost (4 % of the mean of the GMD rebound example)."""
    _flat(tmp_path)
    s = _script(tmp_path, "gospl_surface", input="flat_advect.yml",
                xy_offset=(2000.0, 2000.0), smoothing=3000.0)
    c = _child(tmp_path, 1, dict(case="box", mode="coupled", script=s, times=TIMES,
                                 n_ranks=1, out="c.npz"))
    vol, ret = np.asarray(c["vol"]), np.asarray(c["volret"])
    moved = np.abs(vol) > 0
    assert moved.any()
    np.testing.assert_allclose(ret[moved], vol[moved], rtol=1e-8)


@pytest.mark.mpi
@pytest.mark.parametrize("case", ["sphere", "box"])
def test_exchange_at_aspect_nodes(tmp_path, case):
    """`configure(exchange="aspect")`: the plugin sends ASPECT's surface nodes
    (`set_mesh_information`), goSPL evaluates ASPECT there (split across its
    ranks, none lost or repeated) and returns the change at them, so each
    ASPECT node takes its own value (the nearest point is the node itself)
    instead of a neighbour's; the returned volume is goSPL's, and the surface
    stays within 1 % of the run that evaluates ASPECT at every goSPL node."""
    if case == "sphere":
        _sphere(tmp_path)
        yml = tmp_path / "sph.yml"
        yml.write_text(yml.read_text().replace("    K: 1.e-6", "    K: 0."))
        base = dict(input="sph.yml", outer_radius=6371.0e3)
        nnodes = 800
    else:
        _flat(tmp_path)
        base = dict(input="flat_advect.yml", xy_offset=(2000.0, 2000.0))
        nnodes = 81
    runs = {}
    for tag, opts in (("full", base), ("nodes", dict(base, exchange="aspect"))):
        s = _script(tmp_path, "gs_" + tag, **opts)
        runs[tag] = _child(tmp_path, 2, dict(case=case, mode="coupled", script=s, times=TIMES,
                                             n_ranks=2, out=tag + ".npz"))
    full, nodes = runs["full"], runs["nodes"]
    assert int(nodes["npts"]) == nnodes
    np.testing.assert_array_equal(nodes["near"], np.arange(nnodes))
    vol, ret = np.asarray(nodes["vol"]), np.asarray(nodes["volret"])
    moved = np.abs(vol) > 0
    assert moved.any()
    np.testing.assert_allclose(ret[moved], vol[moved], rtol=1e-10)
    dz_full = full["z"] - full["z_steps"][0]
    dz_nodes = nodes["z"] - nodes["z_steps"][0]
    err = np.sqrt(np.mean((dz_nodes - dz_full) ** 2)) / np.sqrt(np.mean(dz_full ** 2))
    assert err < 0.01, err


def test_relative_coupling_spinup(tmp_path):
    """`configure(relative=True, spinup=5000)`: ASPECT's surface starts
    undeformed (goSPL keeps its relief), moves with ASPECT's own vertical
    velocity until 5 kyr, including the part of the step that crosses it
    (4.8 -> 7.1 kyr: 200 yr), with goSPL frozen; goSPL's clock then starts and
    its run equals goSPL alone over 5 kyr with the same rates."""
    _sphere(tmp_path)
    s = _script(tmp_path, "gospl_surface", input="sph.yml", outer_radius=6371.0e3,
                relative=True, spinup=5000.0)
    c = _child(tmp_path, 1, dict(case="sphere", mode="coupled", script=s, times=TIMES,
                                 n_ranks=1, out="c.npz"))
    assert np.abs(c["initial"]).max() == 0.0
    assert list(c["steps"]) == [0, 0, 0, 0, 2]
    # ASPECT's surface during the spin-up: the radial velocity VR over the
    # elapsed spin-up time (the uplift is uniform), goSPL's relief untouched
    disp = c["disp_steps"]
    for k, free in ((1, 1700.0), (2, 4800.0), (3, 5000.0)):
        np.testing.assert_allclose(disp[k], 2.0e-3 * free, rtol=1e-10)
        np.testing.assert_array_equal(c["z_steps"][k], c["z_steps"][0])
    # the reported split: uplift + erosion/deposition + advection = change;
    # only the uplift in the spin-up; after it, the closed sphere conserves
    # its sediment and a rigid rotation moves no volume
    split, vol = np.asarray(c["volsplit"]), np.asarray(c["vol"])
    np.testing.assert_allclose(split.sum(axis=1), vol, rtol=1e-12, atol=1.0)
    np.testing.assert_allclose(split[1:4, 0], vol[1:4], rtol=1e-12)
    assert np.all(split[:4, 1:] == 0.0)
    up, sed, adv = split[4]
    assert abs(sed) < 1.0e-6 * abs(up) and abs(adv) < 1.0e-3 * abs(up), split[4]
    r = _child(tmp_path, 1, dict(case="sphere", mode="alone", yml="sph.yml",
                                 t_end=5000.0, out="r.npz"))
    assert np.array_equal(c["z"], r["z"])
    # after the spin-up ASPECT's surface follows goSPL's change
    dz = c["z"] - c["z_steps"][0]
    assert np.abs(dz).max() > 1.0


@pytest.mark.parametrize("scheme", ["upwind", "interp"])
def test_relative_relief_not_advected(tmp_path, scheme):
    """``relative=True``: ASPECT's surface does not hold goSPL's initial
    relief, so the horizontal motion of that relief is not returned (it is
    carried with `Model.setCarried`). A rigid rotation of the sphere without
    erosion or uplift leaves ASPECT's surface at zero (both advection paths:
    the Eulerian scheme and the plate interpolation), while goSPL's relief
    moves; ``advect_relief=True`` returns goSPL's whole change, as before
    2026-12-15. goSPL's own run is the same either way."""
    _sphere(tmp_path)
    yml = tmp_path / "sph.yml"
    yml.write_text(yml.read_text().replace("    K: 1.e-6", "    K: 0.")
                   .replace("'upwind'", "'%s'" % scheme))
    base = dict(input="sph.yml", outer_radius=6371.0e3, relative=True)
    runs = {}
    for tag, opts in (("new", base), ("old", dict(base, advect_relief=True))):
        runs[tag] = _child(tmp_path, 1, dict(case="sphere", mode="coupled", times=TIMES,
                                             n_ranks=1, w=1.0e-7, vr=0.0, out=tag + ".npz",
                                             script=_script(tmp_path, "gs_" + tag, **opts)))
    new, old = runs["new"], runs["old"]
    np.testing.assert_array_equal(new["z"], old["z"])
    dz = new["z"] - new["z_steps"][0]
    assert np.abs(dz).max() > 1.0                   # goSPL's relief moved
    ids = old["order"][old["near"]]
    np.testing.assert_allclose(old["disp"], dz[ids], rtol=0, atol=1e-9 * np.abs(dz).max())
    assert np.abs(old["disp"]).max() > 1.0
    assert np.abs(new["disp"]).max() < 1e-9 * np.abs(dz).max()
    assert np.abs(np.asarray(new["volrel"])).max() > 0.0
    assert np.all(np.asarray(old["volrel"]) == 0.0)


@pytest.mark.parametrize("scheme", ["upwind", "interp"])
def test_relative_water_not_moved_with_relief(tmp_path, scheme):
    """``relative=True`` with the sea's load (``load: water=True``): the
    relief ASPECT does not hold is not a load, so its horizontal motion is
    not one either. A rigid rotation of an island (sea level at +1500 m on
    the test sphere's 2.5 km bump) without erosion or uplift leaves ASPECT's
    surface at zero. The sea's depth was measured at fixed nodes before and
    after the step, so the island's motion loaded ASPECT with the water it
    displaced (the leak of the plate-over-plume example, 2026-12-15)."""
    _sphere(tmp_path)
    yml = tmp_path / "sph.yml"
    yml.write_text(yml.read_text().replace("    K: 1.e-6", "    K: 0.")
                   .replace("position: -1000.", "position: 1500.")
                   .replace("'upwind'", "'%s'" % scheme))
    s = _script(tmp_path, "gospl_surface", input="sph.yml", outer_radius=6371.0e3,
                relative=True, load=dict(top_density=3300.0, porosity=0.0, water=True))
    c = _child(tmp_path, 1, dict(case="sphere", mode="coupled", times=TIMES, n_ranks=1,
                                 w=1.0e-7, vr=0.0, out="c.npz", script=s))
    dz = c["z"] - c["z_steps"][0]
    assert np.abs(dz).max() > 1.0                   # the island moved
    assert np.abs(c["disp"]).max() < 1e-9 * np.abs(dz).max()


def test_relative_offset_carried(tmp_path):
    """``relative=True`` with erosion and the load correction: the carried
    field is goSPL's surface minus ASPECT's, so ASPECT's surface equals
    goSPL's elevation minus that field after every exchange, and only the
    horizontal motion of ASPECT's own surface is returned. Until the second
    fix of 2026-12-15 only the initial relief was carried: the part of the
    erosion the load correction does not pass on (1 - rho_e / rho_top) was
    still moved sideways into ASPECT (the drift of the GMD rebound example)."""
    _sphere(tmp_path)
    s = _script(tmp_path, "gospl_surface", input="sph.yml", outer_radius=6371.0e3,
                relative=True, load=dict(top_density=3300.0, porosity=0.0, water=False))
    c = _child(tmp_path, 1, dict(case="sphere", mode="coupled", script=s, n_ranks=1,
                                 w=1.0e-7, times=TIMES, out="c.npz"))
    ids = c["order"][c["near"]]
    s_gospl = (c["z"] - c["car"])[ids]
    ed = c["z"] - c["z_steps"][0]
    assert np.abs(c["disp"]).max() > 1.0
    assert np.abs(c["car"] - c["z_steps"][0]).max() > 1.0     # the field moved
    np.testing.assert_allclose(c["disp"], s_gospl, rtol=0.0, atol=1.0e-9 * np.abs(ed).max())


def test_relative_carried_still_without_motion(tmp_path):
    """``relative=True`` on a flat mesh with ASPECT at rest: the carried
    field (goSPL's surface minus ASPECT's) does not change between exchanges,
    so ASPECT receives goSPL's change plus the load correction. The flat-model
    edge reset re-extrapolates the edge nodes at every step; applied to the
    carried field it changed it at the edges without any motion, and the
    adapter returned that as load (2.2 % of the erosion in 500 kyr of the
    GMD rebound example)."""
    _flat(tmp_path)
    y = tmp_path / "flat_advect.yml"
    y.write_text(y.read_text().replace("K: 0.", "K: 1.e-5"))       # erosion
    s = _script(tmp_path, "gospl_surface", input="flat_advect.yml",
                xy_offset=(2000.0, 2000.0), profile_spacing=500.0, relative=True,
                load=dict(top_density=3300.0, porosity=0.0, water=False))
    c = _child(tmp_path, 1, dict(case="profile", mode="coupled", script=s, times=TIMES,
                                 n_ranks=1, vscale=0.0, out="c.npz"))
    assert np.abs(c["volload"]).max() > 0.0                  # it eroded
    np.testing.assert_array_equal(c["volrel"], 0.0)
    np.testing.assert_allclose(c["volret"], np.array(c["vol"]) + np.array(c["volload"]),
                               rtol=1e-10, atol=1e-6)


def _trench_run(tmp_path, smooth, n_ranks, tag="c"):
    """Relative coupling on a flat start without erosion, the mock ASPECT's
    surface velocity converging on a trench (`rates_trench`), 200 kyr."""
    _flat(tmp_path, scheme="upwind")
    d = dict(np.load(tmp_path / "flat_advect.npz"))
    d["z"] = np.zeros_like(d["z"])
    np.savez(tmp_path / "flat_advect.npz", **d)
    s = _script(tmp_path, "gs_" + tag, input="flat_advect.yml",
                xy_offset=(2000.0, 2000.0), profile_spacing=2000.0, smoothing=2000.0,
                relative=True, smooth_motion=smooth)
    times = [k * 5.0e3 for k in range(41)]
    y = tmp_path / "flat_advect.yml"
    y.write_text(y.read_text().replace("end: 1.e4", "end: 2.e5").replace("tout: 1.e4", "tout: 2.e5"))
    return _child(tmp_path, n_ranks, dict(case="profile", mode="coupled", script=s, times=times,
                                          n_ranks=n_ranks, vel="trench", out=tag + ".npz"))


@pytest.mark.parametrize("smooth", [False, True])
def test_relative_smooth_motion(tmp_path, smooth):
    """``relative=True`` with ``smooth_motion``: where the surface velocity
    converges (a trench), the tectonic change below the exchange spacing,
    which ASPECT never receives, piles up at the stagnation point into the
    carried field (the km-scale wiggles at the trench of the coupled Andes
    and subduction runs); with ``smooth_motion`` goSPL's surface takes the
    tectonic change smoothed as it is returned, so on a flat start without
    erosion the carried field stays zero. The returned volume is goSPL's."""
    c = _trench_run(tmp_path, smooth, 1)
    amp = np.abs(c["dh"]).max()
    assert amp > 300.0                       # the trench moved ASPECT's surface
    car = np.abs(c["car"]).max()
    if smooth:
        assert car < 1.0e-6 * amp
    else:
        assert car > 0.3 * amp
    np.testing.assert_allclose(c["volret"], c["vol"], rtol=1e-8, atol=1e-6 * amp * 16.0e3 ** 2)


@pytest.mark.mpi
def test_relative_smooth_motion_partition(tmp_path):
    """``smooth_motion`` at np=2 (the smoothing is a collective solve, the
    elevation shift rank-local on halo-synced values): the carried field
    stays zero and goSPL's surface is np=1's."""
    one = _trench_run(tmp_path, True, 1, tag="one")
    two = _trench_run(tmp_path, True, 2, tag="two")
    amp = np.abs(one["dh"]).max()
    assert amp > 300.0
    assert np.abs(two["car"]).max() < 1.0e-6 * amp
    np.testing.assert_allclose(two["z"], one["z"], rtol=0, atol=1.0e-6 * amp)


def test_relative_relief_restart(tmp_path):
    """The carried relief of the relative coupling is saved with the
    checkpoints (``aspect_adapter_relief.npy``): a run restarted after
    ASPECT's step 2 ends as the run that did not stop (rotation, uplift and
    erosion)."""
    _sphere(tmp_path)
    s = _script(tmp_path, "gospl_surface", input="sph.yml", outer_radius=6371.0e3,
                relative=True)
    cfg = dict(case="sphere", mode="coupled", script=s, n_ranks=1, w=1.0e-7)
    full = _child(tmp_path, 1, dict(cfg, times=TIMES, out="full.npz"))
    _child(tmp_path, 1, dict(cfg, times=TIMES[:3], checkpoint_at=2, out="part.npz"))
    assert (tmp_path / "gospl_checkpoints" / "2" / "aspect_adapter_relief.npy").exists()
    rest = _child(tmp_path, 1, dict(cfg, times=TIMES, resume=2, out="rest.npz"))
    scale = max(np.abs(full["z"]).max(), 1.0)
    np.testing.assert_allclose(rest["z"], full["z"], rtol=0.0, atol=1.0e-9 * scale)
    dscale = max(np.abs(full["disp"]).max(), 1.0)
    np.testing.assert_allclose(rest["disp"], full["disp"], rtol=0.0, atol=1.0e-9 * dscale)


def test_load_correction_analytic():
    """`_loadCorrection` (``configure(load=...)``): a deposit under the sea
    weighs its grains minus the water they displace, a deposit on land its
    dry bulk density, an eroded node its rock, and the change of the sea's
    depth (ASPECT's own subsidence here) its water; each over ASPECT's top
    density."""
    from gospl.coupling.aspect import _LOAD, _loadCorrection

    class M(object):
        sealevel = 0.0

        def __init__(self):
            self.f = {}

        def getField(self, k):
            return self.f[k].copy()

        def movedErodep(self):
            return np.array([0.0, 0.0, 0.0, 0.0, 3.0])

    m = M()
    #           sea deposit, land deposit, land erosion, sea subsidence, moved
    h0 = np.array([-100.0, 50.0, 300.0, -20.0, 10.0])
    e0 = np.zeros(5)
    m.f["erodep"] = np.array([10.0, 2.0, -4.0, 0.0, 3.0])
    m.f["elev"] = h0 + np.array([10.0, 2.0, -4.0, -5.0, 3.0])
    ld = dict(_LOAD, top_density=3300.0)
    c = _loadCorrection(m, ld, np.full(5, 3300.0), h0, e0, 0.0)
    g, phi, rw = 2650.0, 0.4, 1030.0
    exp = np.array([(1 - phi) * (g - rw) * 10.0 / 3300.0 - 10.0,
                    (1 - phi) * g * 2.0 / 3300.0 - 2.0,
                    -g * 4.0 / 3300.0 + 4.0,
                    rw * 5.0 / 3300.0,
                    0.0])
    np.testing.assert_allclose(c, exp, rtol=1e-14, atol=1e-14)
    # load_factor 2: the mass of e and the water it displaces doubled, the
    # water of ASPECT's own subsidence (node 3) not
    c2 = _loadCorrection(m, ld, np.full(5, 3300.0), h0, e0, 0.0, factor=2.0)
    exp2 = np.array([2.0 * (1 - phi) * (g - rw) * 10.0 / 3300.0 - 10.0,
                     2.0 * (1 - phi) * g * 2.0 / 3300.0 - 2.0,
                     -2.0 * g * 4.0 / 3300.0 + 4.0,
                     rw * 5.0 / 3300.0,
                     0.0])
    np.testing.assert_allclose(c2, exp2, rtol=1e-14, atol=1e-12)
    # factor 1 is the default exactly; replay offsets: ASPECT's surface at
    # node 3 did not subside (offset +5 m at the end), so no water there
    np.testing.assert_array_equal(
        _loadCorrection(m, ld, np.full(5, 3300.0), h0, e0, 0.0, factor=1.0), c)
    off1 = np.array([0.0, 0.0, 0.0, 5.0, 0.0])
    co = _loadCorrection(m, ld, np.full(5, 3300.0), h0, e0, 0.0, off0=np.zeros(5), off1=off1)
    np.testing.assert_allclose(co, np.where(np.arange(5) == 3, 0.0, exp), rtol=1e-14, atol=1e-12)
    ld["water"] = False
    c = _loadCorrection(m, ld, np.full(5, 3300.0), h0, e0, 0.0)
    exp[0] = (1 - phi) * g * 10.0 / 3300.0 + phi * rw * 10.0 / 3300.0 - 10.0
    exp[3] = 0.0
    np.testing.assert_allclose(c, exp, rtol=1e-14, atol=1e-14)


def test_load_densities_coupling(tmp_path):
    """``configure(load=...)`` on the sphere (rotation, uplift, all land):
    goSPL's run is unchanged; with the deposits' and the rock's density equal
    to ASPECT's top density the change returned to ASPECT is unchanged
    (round-off), and with a top density twice the load density the returned
    change loses half of goSPL's own erosion and deposition (the motion of
    ``erodep`` by the rotation excluded)."""
    _sphere(tmp_path)
    base = dict(input="sph.yml", outer_radius=6371.0e3, relative=True)
    same = dict(grain_density=2650.0, porosity=0.0, eroded_density=2650.0)
    runs = {}
    for name, ld in (("off", None), ("same", dict(same, top_density=2650.0)),
                     ("half", dict(same, top_density=5300.0))):
        opts = dict(base) if ld is None else dict(base, load=ld)
        s = _script(tmp_path, "gs_" + name, **opts)
        runs[name] = _child(tmp_path, 1, dict(case="sphere", mode="coupled", script=s,
                                              times=TIMES, n_ranks=1, out=name + ".npz"))
    off, same, half = runs["off"], runs["same"], runs["half"]
    for r in (same, half):
        np.testing.assert_array_equal(r["z"], off["z"])
    assert np.all(off["volload"] == 0.0)
    scale = np.abs(off["disp"]).max()
    np.testing.assert_allclose(same["disp"], off["disp"], rtol=0.0, atol=1e-9 * scale)
    np.testing.assert_allclose(same["volload"], 0.0, atol=1e-9 * np.abs(off["vol"]).max())
    sed = np.asarray(off["volsplit"])[:, 1]
    assert np.abs(sed).max() > 0.0
    # per node the correction is -e/2, which moves ASPECT's surface; on the
    # closed sphere goSPL's own erosion and deposition balance, so its volume
    # is near zero, while the change of ``erodep`` (``sed``, carried by the
    # rotation) is not: counting that motion as a load would give -sed/2
    assert np.abs(half["disp"] - off["disp"]).max() > 1e-3
    assert np.abs(half["volload"]).max() < 1e-3 * np.abs(sed).max(), (half["volload"], sed)


def test_record_and_replay(tmp_path):
    """``configure(record=..., replay=...)`` (one-way runs): a run records
    ASPECT's velocity at the exchange points; replaying it with the same
    ASPECT reproduces that run bitwise (goSPL's surface and ASPECT's), with
    load densities too; with an ASPECT that moves differently (radial 5 mm/yr
    against the recorded 2) goSPL's run is still the recorded one (no
    feedback) while ASPECT's surface takes its own extra motion, about 3 mm/yr
    over goSPL's 10 kyr; and a missing step stops the run with a message."""
    import os

    _sphere(tmp_path)
    base = dict(input="sph.yml", outer_radius=6371.0e3, exchange="aspect", relative=True)
    ld = dict(top_density=3300.0)
    runs = {}
    for name, opts, vr in (("rec", dict(base, record="vel"), 2.0e-3),
                           ("same", dict(base, replay="vel"), 2.0e-3),
                           ("fast", dict(base, replay="vel"), 5.0e-3),
                           ("recl", dict(base, record="vell", load=ld), 2.0e-3),
                           ("samel", dict(base, replay="vell", load=ld), 2.0e-3),
                           ("fastl", dict(base, replay="vell", load=ld), 5.0e-3)):
        s = _script(tmp_path, "gs_" + name, **opts)
        runs[name] = _child(tmp_path, 1, dict(case="sphere", mode="coupled", script=s,
                                              times=TIMES, n_ranks=1, vr=vr, out=name + ".npz"))
    files = sorted(os.listdir(tmp_path / "vel"))
    assert files == ["points.npy"] + ["v_%06d.npz" % k for k in range(len(TIMES))], files
    for rec, same, fast in (("rec", "same", "fast"), ("recl", "samel", "fastl")):
        r, a, b = runs[rec], runs[same], runs[fast]
        np.testing.assert_array_equal(a["z"], r["z"])
        np.testing.assert_array_equal(a["disp"], r["disp"])
        assert np.all(np.asarray(a["voloff"]) == 0.0)
        # goSPL does not feel the faster ASPECT
        np.testing.assert_array_equal(b["z"], r["z"])
        extra = b["disp"] - r["disp"]
        np.testing.assert_allclose(extra, 3.0e-3 * 1.0e4, rtol=2e-2)
    # without the sea the load densities change nothing in the extra motion
    np.testing.assert_allclose(runs["fastl"]["disp"] - runs["recl"]["disp"],
                               runs["fast"]["disp"] - runs["rec"]["disp"], rtol=1e-9, atol=1e-9)
    # a step the recorded run did not reach
    os.remove(tmp_path / "vel" / ("v_%06d.npz" % 3))
    s = _script(tmp_path, "gs_miss", **dict(base, replay="vel"))
    cfg = dict(case="sphere", mode="coupled", script=s, times=TIMES, n_ranks=1, out="miss.npz")
    r = subprocess.run([sys.executable, "child.py", json.dumps(cfg)], cwd=tmp_path,
                       capture_output=True, text=True, timeout=600)
    assert r.returncode != 0
    assert "no recorded velocity for ASPECT step 3" in r.stderr, r.stderr[-2000:]


def test_replay_offset_restart(tmp_path):
    """Replay with load densities under the sea: the offset of ASPECT's
    surface (the motion goSPL did not take) sets the sea's depth there, is
    saved with the checkpoints, and a restart from one continues the run
    bitwise; without the saved offset the restarted run differs."""
    import os

    _sphere(tmp_path)
    yml = tmp_path / "sph.yml"
    yml.write_text(yml.read_text().replace("position: -1000.", "position: 1500."))
    base = dict(input="sph.yml", outer_radius=6371.0e3, exchange="aspect", relative=True,
                load=dict(top_density=3300.0))
    s = _script(tmp_path, "gs_rec", **dict(base, record="vel"))
    _child(tmp_path, 1, dict(case="sphere", mode="coupled", script=s, times=TIMES, n_ranks=1,
                             out="rec.npz"))
    s = _script(tmp_path, "gs_rep", **dict(base, replay="vel"))
    run = dict(case="sphere", mode="coupled", script=s, times=TIMES, n_ranks=1, vr=5.0e-3)
    full = _child(tmp_path, 1, dict(run, checkpoint_at=[2], out="full.npz"))
    off = tmp_path / "gospl_checkpoints" / "2" / "aspect_adapter_offset.npy"
    assert off.exists() and np.abs(np.load(off)).max() > 0.0
    rest = _child(tmp_path, 1, dict(run, resume=2, out="rest.npz"))
    np.testing.assert_array_equal(rest["z"], full["z"])
    np.testing.assert_array_equal(rest["disp"], full["disp"])
    os.remove(off)
    lost = _child(tmp_path, 1, dict(run, resume=2, out="lost.npz"))
    assert np.abs(lost["disp"] - full["disp"]).max() > 1.0e-3


def test_load_factor(tmp_path):
    """``configure(load_factor=f)`` without load densities, on a sphere that
    does not rotate (no horizontal motion of ``erodep``): goSPL's run is
    unchanged; f = 1 is the default bitwise; each step returns the volume of
    f = 1 plus (f - 1) times goSPL's erosion and deposition."""
    _sphere(tmp_path)
    base = dict(input="sph.yml", outer_radius=6371.0e3, relative=True)
    runs = {}
    for name, opts in (("def", base), ("f1", dict(base, load_factor=1.0)),
                       ("f0", dict(base, load_factor=0.0)), ("f2", dict(base, load_factor=2.0))):
        s = _script(tmp_path, "gs_" + name, **opts)
        runs[name] = _child(tmp_path, 1, dict(case="sphere", mode="coupled", script=s,
                                              times=TIMES, n_ranks=1, w=0.0, out=name + ".npz"))
    d = runs["def"]
    np.testing.assert_array_equal(runs["f1"]["disp"], d["disp"])
    sed = np.asarray(d["volsplit"])[:, 1]
    assert np.abs(sed).max() > 0.0
    scale = np.abs(np.asarray(d["volret"])).max()
    for f in (0.0, 2.0):
        r = runs["f%d" % f]
        np.testing.assert_array_equal(r["z"], d["z"])
        np.testing.assert_allclose(np.asarray(r["volret"]),
                                   np.asarray(d["volret"]) + (f - 1.0) * sed,
                                   rtol=0.0, atol=1e-9 * scale)


def test_adapter_checks(tmp_path):
    """Clear errors: no input configured; flexure on; a global mesh without
    ASPECT's radius; unknown option."""
    code = r'''
import gospl.coupling.aspect as A
try:
    A.configure(nope=1)
except TypeError as e:
    print("ERR1", e)
try:
    A.initialize(None)
except ValueError as e:
    print("ERR2", e)
try:
    A.configure(record="a", replay="b")
except ValueError as e:
    print("ERR5", e)
try:
    A.configure(load_factor=-1.0)
except ValueError as e:
    print("ERR6", e)
A.configure(input="sph.yml")
A.initialize(None)
try:
    A.get_grid_x(3)
except ValueError as e:
    print("ERR3", e)
try:
    A.start_after_restart({})
except ValueError as e:
    print("ERR4", e)
A.finalize()
'''
    _sphere(tmp_path)
    (tmp_path / "chk.py").write_text(code)
    r = subprocess.run([sys.executable, "chk.py"], cwd=tmp_path, capture_output=True, text=True,
                       timeout=300)
    assert r.returncode == 0, r.stderr[-2000:]
    assert "ERR1" in r.stdout and "ERR2" in r.stdout and "ERR3 configure(outer_radius" in r.stdout
    assert "ERR4 a restart from a checkpoint without goSPL state needs" in r.stdout
    assert "ERR5 configure: record and replay cannot be used together" in r.stdout
    assert "ERR6 configure(load_factor=...)" in r.stdout


@pytest.mark.parametrize("np_job,n_ranks", [(1, 1), (4, 2)])
def test_restart_from_aspect_checkpoint(tmp_path, np_job, n_ranks):
    """ASPECT checkpoints after its step 2 (goSPL at 2500 yr): goSPL writes its
    state in gospl_checkpoints/2/; a new job restarting from it (ASPECT's
    order: initialize, load_model_grid, evaluation points) ends as the coupled
    run that did not stop: goSPL's elevation and ASPECT's surface."""
    _flat(tmp_path)
    s = _script(tmp_path, "gospl_surface", input="flat_advect.yml",
                xy_offset=(2000.0, 2000.0), datum=100.0)
    full = _child(tmp_path, np_job, dict(case="box", mode="coupled", script=s, times=TIMES,
                                         n_ranks=n_ranks, out="full.npz"))
    _child(tmp_path, np_job, dict(case="box", mode="coupled", script=s, times=TIMES[:3],
                                  n_ranks=n_ranks, checkpoint_at=2, out="part.npz"))
    assert (tmp_path / "gospl_checkpoints" / "2" / "gospl_state.json").exists()
    rest = _child(tmp_path, np_job, dict(case="box", mode="coupled", script=s, times=TIMES,
                                         n_ranks=n_ranks, resume=2, out="rest.npz"))
    assert list(rest["steps"]) == [1, 2]                # 4800 -> 7100 -> 10000 yr
    scale = max(np.abs(full["z"]).max(), 1.0)
    np.testing.assert_allclose(rest["z"], full["z"], rtol=0.0, atol=1.0e-9 * scale)
    np.testing.assert_allclose(rest["disp"], full["disp"], rtol=0.0, atol=1.0e-9 * scale)


def test_start_from_checkpoint_without_gospl(tmp_path):
    """A coupled run started from the checkpoint of a run without goSPL (an
    ASPECT-alone spin-up: ASPECT's free surface, goSPL frozen, its state then
    removed) at step 2 (4800 yr): the plugin calls `start_after_restart`,
    goSPL starts from its input with its clock at 4800 yr, and the run equals
    a continuous one with `spinup=4800` (goSPL's elevation and ASPECT's
    surface), instead of catching up 4800 yr in one call. A checkpoint of the
    restarted run keeps that spin-up for a further restart."""
    _sphere(tmp_path)
    base = dict(input="sph.yml", outer_radius=6371.0e3, relative=True)
    ref = _child(tmp_path, 1, dict(case="sphere", mode="coupled", times=TIMES, n_ranks=1,
                                   script=_script(tmp_path, "gs_ref", spinup=4800.0, **base),
                                   out="ref.npz"))
    assert list(ref["steps"]) == [0, 0, 0, 0, 2]
    # the "ASPECT-alone" spin-up to step 2, then its goSPL state removed
    _child(tmp_path, 1, dict(case="sphere", mode="coupled", times=TIMES[:3], n_ranks=1,
                             script=_script(tmp_path, "gs_free", spinup=1.0e9, **base),
                             checkpoint_at=2, out="free.npz"))
    shutil.rmtree(tmp_path / "gospl_checkpoints" / "2")
    s = _script(tmp_path, "gs_cpl", **base)
    rest = _child(tmp_path, 1, dict(case="sphere", mode="coupled", times=TIMES, n_ranks=1,
                                    script=s, resume=2, module_state=False, checkpoint_at=3,
                                    out="rest.npz"))
    assert list(rest["steps"]) == [0, 2]
    scale = max(np.abs(ref["z"]).max(), 1.0)
    np.testing.assert_allclose(rest["z"], ref["z"], rtol=0.0, atol=1.0e-9 * scale)
    dscale = np.abs(ref["disp"]).max()
    np.testing.assert_allclose(rest["disp"], ref["disp"], rtol=0.0, atol=1.0e-9 * dscale)
    state = json.loads((tmp_path / "gospl_checkpoints" / "3" / "aspect_adapter.json").read_text())
    assert state["spinup"] == 4800.0
    again = _child(tmp_path, 1, dict(case="sphere", mode="coupled", times=TIMES, n_ranks=1,
                                     script=s, resume=3, out="again.npz"))
    assert list(again["steps"]) == [2]
    np.testing.assert_allclose(again["z"], ref["z"], rtol=0.0, atol=1.0e-9 * scale)
    np.testing.assert_allclose(again["disp"], ref["disp"], rtol=0.0, atol=1.0e-9 * dscale)


def test_contrib_aspect_rift_example(tmp_path):
    """The goSPL side of contrib/aspect/examples/rift_2d (2-D ASPECT box,
    goSPL strip along the profile) runs through the mock ASPECT with a
    rift-like surface velocity, subsides the axis, and checkpoints where the
    plugin asks (gospl_checkpoints/<id>/)."""
    ex = Path(__file__).resolve().parents[1] / "contrib" / "aspect" / "examples" / "rift_2d"
    for f in ("make_mesh.py", "gospl_rift.yml", "gospl_surface.py"):
        shutil.copy(ex / f, tmp_path / f)
    subprocess.run([sys.executable, "make_mesh.py"], cwd=tmp_path, check=True,
                   capture_output=True)
    (tmp_path / "drive.py").write_text(r"""
import numpy as np
from gospl.coupling import mock_aspect as ma
Y = ma.YEAR
def vel(p, t):
    x = p[:, 0]
    v = np.zeros((len(p), 2))
    v[:, 0] = np.where(x < 100e3, -0.01, 0.01) / Y
    v[:, 1] = -1.0e-3 * np.exp(-((x - 100e3) / 30e3) ** 2) / Y
    return v
times = np.array([0, 15e3, 32e3, 50e3]) * Y
res = ma.run("gospl_surface.py", vel, times, ma.profile_surface(0.0, 200e3, 41, 100e3),
             dim=2, checkpoint_at=2, checkpoint_dir="out/gospl_checkpoints/")
d = res["displacement"]
np.savez("res.npz", d=d)
""")
    r = subprocess.run([sys.executable, "drive.py"], cwd=tmp_path, capture_output=True, text=True,
                       timeout=600)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    d = np.load(tmp_path / "res.npz")["d"]
    assert d.min() < -20.0                        # the axis subsided (~1 mm/yr for 50 kyr)
    assert (tmp_path / "out" / "gospl_checkpoints" / "2" / "gospl_state.json").exists()


def test_fields_hook_receives_aspect_fields(tmp_path):
    """`configure(fields_hook=f)`: at each ASPECT step `f(model, fields)` gets
    ASPECT's other solution fields on goSPL's local nodes (pressure,
    temperature, and here the `strain rate` of `List of additional ASPECT
    quantities`), exactly the values ASPECT sent at the owned nodes, before
    goSPL runs; it can set goSPL parameters (the erodibility factor here)."""
    _flat(tmp_path)
    (tmp_path / "gospl_surface.py").write_text('''
import numpy as np
from gospl.coupling.aspect import *

def hook(model, fields):
    sr = fields["strain rate"]
    model.sedfacVal = 1.0 + sr / 1.0e-15        # more erodible where it deforms
    x = model.lcoords[:, 0] + 2000.0
    np.savez("hook.npz", keys=np.array(sorted(fields)), sr=sr,
             expected=1.0e-15 * (1.0 + x / 2.0e4), fac=model.sedfacVal)

configure(input="flat_advect.yml", xy_offset=(2000.0, 2000.0), fields_hook=hook)
''')
    (tmp_path / "drive.py").write_text(r"""
import numpy as np
from gospl.coupling import mock_aspect as ma
Y = ma.YEAR
def vel(p, t):
    v = np.zeros((len(p), 3)); v[:, 2] = 1.0e-3 / Y; return v
times = np.array([0.0, 5000.0]) * Y
ma.run("gospl_surface.py", vel, times, ma.box_surface(2000, 18000, 2000, 18000, 9, 9, 30e3),
       dim=3, fields={"strain rate": lambda p, t: 1.0e-15 * (1.0 + p[:, 0] / 2.0e4)})
""")
    r = subprocess.run([sys.executable, "drive.py"], cwd=tmp_path, capture_output=True, text=True,
                       timeout=600)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    d = np.load(tmp_path / "hook.npz")
    assert set(d["keys"]) == {"pressure", "temperature", "strain rate"}
    np.testing.assert_allclose(d["sr"], d["expected"], rtol=1e-12)
    np.testing.assert_allclose(d["fac"], 1.0 + d["expected"] / 1.0e-15, rtol=1e-12)


def test_contrib_aspect_shell_example(tmp_path):
    """The goSPL side of contrib/aspect/examples/shell_3d (3-D spherical
    shell, global goSPL mesh, the strain-rate erodibility hook) runs through
    the mock ASPECT with a plume-like radial velocity and a slow rotation
    (coarser mesh than the example's, for time)."""
    ex = Path(__file__).resolve().parents[1] / "contrib" / "aspect" / "examples" / "shell_3d"
    for f in ("make_mesh.py", "gospl_globe.yml", "gospl_surface.py"):
        shutil.copy(ex / f, tmp_path / f)
    subprocess.run([sys.executable, "make_mesh.py", "4000"], cwd=tmp_path, check=True,
                   capture_output=True)
    (tmp_path / "drive.py").write_text(r"""
import numpy as np
from gospl.coupling import mock_aspect as ma
import gospl.coupling.aspect as A
Y = ma.YEAR
W = np.array([0.0, 0.0, 1.0e-9])
def vel(p, t):
    r = np.linalg.norm(p, axis=1)[:, None]; n = p / r
    lon = np.arctan2(p[:, 1], p[:, 0]); colat = np.arccos(n[:, 2])
    vr = 0.02 * np.sin(4 * lon) * np.sin(3 * colat)
    return (np.cross(W, p) + vr[:, None] * n) / Y
sr = lambda p, t: 1.0e-15 * np.abs(np.cos(4 * np.arctan2(p[:, 1], p[:, 0])))
res = ma.run("gospl_surface.py", vel, np.array([0, 1e5, 2e5]) * Y, ma.sphere_surface(800, 6336e3),
             dim=3, spherical=True, fields={"strain rate": sr}, finalize=False)
fac = A.get_model().sedfacVal
np.savez("res.npz", d=res["displacement"], fac=fac)
A.finalize()
""")
    r = subprocess.run([sys.executable, "drive.py"], cwd=tmp_path, capture_output=True, text=True,
                       timeout=900)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    d = np.load(tmp_path / "res.npz")
    assert d["d"].max() > 1000.0 and d["d"].min() < -1000.0      # plumes up, downwellings down
    assert d["fac"].min() >= 1.0 and d["fac"].max() > 2.5          # the hook set the erodibility


_PLUGIN_START = r'''
import sys, re, traceback
from mpi4py import MPI
world = MPI.COMM_WORLD
def _abort(*exc):                     # an error on one rank must not hang the others
    traceback.print_exception(*exc)
    sys.stdout.flush(); sys.stderr.flush()
    world.Abort(1)
sys.excepthook = _abort
n_gospl = int(sys.argv[1])
runs = world.Get_rank() < n_gospl
sub = world.Split(1 if runs else 0, world.Get_rank())
if runs:
    # the plugin's start-up (contrib/aspect/gospl.cc, initialize()): this
    # Python code from gospl.cc, then the import of the script, then
    # initialize(); the other ranks never import goSPL
    src = open(sys.argv[2]).read()
    code = re.search(r'petsc_init =\s*((?:"[^"]*"\s*)+)\+ std::to_string', src).group(1)
    code = "".join(re.findall(r'"([^"]*)"', code)).encode().decode("unicode_escape")
    exec(code + "%d))\n" % MPI.Comm.py2f(sub))
    import importlib.util
    spec = importlib.util.spec_from_file_location("gospl_surface", "gospl_surface.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.initialize(None if n_gospl == 1 else MPI.Comm.py2f(sub))
    mod.set_mesh_information(None)              # builds the goSPL model
    import gospl
    assert gospl.COMM.Get_size() == n_gospl
    mod.finalize()
else:
    assert "gospl" not in sys.modules
world.Barrier()
if world.Get_rank() == 0:
    open("done", "w").write("ok")
'''


@pytest.mark.mpi
@pytest.mark.parametrize("n_gospl", [1, 2])
def test_plugin_start_on_part_of_the_ranks(tmp_path, n_gospl):
    """
    Protects: contrib/aspect/gospl.cc initialises petsc4py on goSPL's ranks
    before importing the script. On Gadi (deal.II without PETSc, 4 ASPECT
    ranks, 1 goSPL rank) the run hung at "importing 'gospl_surface'": the
    import of `gospl` called petsc4py.init() on MPI_COMM_WORLD, a collective
    call made by the goSPL ranks only. The mock ASPECT could not show it (it
    lives in the gospl package, so every rank had initialised PETSc). Here 3
    ranks run the plugin's start-up, with goSPL on the first 1 or 2 and the
    others never importing goSPL, using the Python code of gospl.cc itself.
    """
    from _helpers import MPI_TIMEOUT, mpi_child_env

    if shutil.which("mpirun") is None:
        pytest.skip("mpirun not on PATH")
    for f in ("minimal.yml", "mesh.npz"):
        shutil.copy(FIX / f, tmp_path / f)
    _script(tmp_path, "gospl_surface", input="minimal.yml")
    (tmp_path / "start.py").write_text(_PLUGIN_START)
    cc = Path(__file__).resolve().parents[1] / "contrib" / "aspect" / "gospl.cc"
    r = subprocess.run(["mpirun", "-n", "3", sys.executable, "start.py", str(n_gospl), str(cc)],
                       cwd=tmp_path, env=mpi_child_env(), capture_output=True, text=True,
                       timeout=MPI_TIMEOUT)
    assert r.returncode == 0 and (tmp_path / "done").exists(), r.stdout[-3000:] + r.stderr[-3000:]


@pytest.mark.mpi
@pytest.mark.parametrize("case", ["sphere", "box"])
def test_coarse_exchange(tmp_path, case):
    """`configure(exchange=...)`: ASPECT is evaluated at coarse points split
    across goSPL's ranks (none lost or repeated), goSPL interpolates the
    velocity to its nodes (linearly in the points' triangles), and the change
    returned at each point is the mean of its nearest nodes, so the returned
    volume is goSPL's change. The surface stays within 1 % of the run that
    evaluates ASPECT at every node (sphere: 0.35 % with 589 points for 3,000
    nodes, erosion off)."""
    if case == "sphere":
        _sphere(tmp_path)
        # no erosion: on this small closed sphere goSPL's erosion amplifies
        # any 0.5 % change of the uplift pattern into metres (a smooth 0.5 %
        # perturbation with every node evaluated does the same), so the
        # comparison isolates the exchange
        yml = tmp_path / "sph.yml"
        yml.write_text(yml.read_text().replace("    K: 1.e-6", "    K: 0."))
        base = dict(input="sph.yml", outer_radius=6371.0e3)
        spacing = 1.0e6
    else:
        _flat(tmp_path)
        base = dict(input="flat_advect.yml", xy_offset=(2000.0, 2000.0))
        spacing = 1000.0
    runs = {}
    for tag, opts in (("full", base), ("coarse", dict(base, exchange=spacing))):
        s = _script(tmp_path, "gs_" + tag, **opts)
        runs[tag] = _child(tmp_path, 2, dict(case=case, mode="coupled", script=s, times=TIMES,
                                             n_ranks=2, out=tag + ".npz"))
    full, coarse = runs["full"], runs["coarse"]
    assert int(coarse["npts"]) < int(full["npts"])
    if case == "sphere":
        n = int(round(4.0 * np.pi * 6371.0e3 ** 2 / (0.5 * np.sqrt(3.0) * spacing ** 2)))
        assert int(coarse["npts"]) == n
    vol, ret = np.asarray(coarse["vol"]), np.asarray(coarse["volret"])
    moved = np.abs(vol) > 0
    assert moved.any()
    np.testing.assert_allclose(ret[moved], vol[moved], rtol=1e-10)
    dz_full = full["z"] - full["z_steps"][0]
    dz_coarse = coarse["z"] - coarse["z_steps"][0]
    err = np.sqrt(np.mean((dz_coarse - dz_full) ** 2)) / np.sqrt(np.mean(dz_full ** 2))
    assert err < 0.01, err


def test_replay_step0_refinement_passes(tmp_path):
    """ASPECT repeats step 0 after each initial adaptive refinement, on more
    exchange points every time; a record keeps the last pass of step 0 (and,
    before the points were stored with each step, the first pass's points in
    points.npy). The replay gives a zero velocity to an earlier pass (step size
    0), the recorded velocity to the last one, and still stops on a count
    mismatch at a step that moves (the 2026-12-17 one-way plume run stopped at
    its first pass: 34626 recorded points against 12290)."""
    import types
    import gospl.coupling.aspect as A

    class Comm:
        def Get_rank(self):
            return 0

        def Barrier(self):
            pass

    def state(npts):
        pts = np.random.default_rng(npts).normal(size=(npts, 3))
        return types.SimpleNamespace(nc=npts, allPoints=pts, cstart=np.array([0, npts]),
                                     comm=Comm(), _replayChecked=0,
                                     _gatherCoarse=lambda v: v)

    rec = tmp_path / "rec"
    old = dict(A._cfg)
    try:
        # record: three passes of step 0 (8, 12, 20 points), then step 1
        A._cfg["record"] = str(rec)
        last = state(20)
        for npts in (8, 12, 20):
            s = state(npts)
            v = np.full((npts, 3), float(npts))
            A._recordVelocity(s, {"x velocity": v[:, 0], "y velocity": v[:, 1],
                                  "z velocity": v[:, 2]}, 0, 0.0, 0.0)
        v1 = np.arange(60.0).reshape(20, 3)
        A._recordVelocity(last, {"x velocity": v1[:, 0], "y velocity": v1[:, 1],
                                 "z velocity": v1[:, 2]}, 1, 1.0e10, 1.0e10)
        assert np.load(rec / "points.npy").shape == (20, 3)
        with np.load(rec / "v_000000.npz") as r:
            assert r["v"].shape == (20, 3) and r["points"].shape == (20, 3)
        A._cfg["record"] = None
        A._cfg["replay"] = str(rec)
        # replay: the first passes get zeros, the last pass and step 1 the record
        for npts in (8, 12):
            out = A._replayVelocity(state(npts), 0, 0.0, 0.0)
            assert out["x velocity"].shape == (npts,) and not np.any(out["z velocity"])
        s = state(20)
        out = A._replayVelocity(s, 0, 0.0, 0.0)
        assert np.all(out["x velocity"] == 20.0)
        out = A._replayVelocity(s, 1, 1.0e10, 1.0e10)
        np.testing.assert_array_equal(out["y velocity"], v1[:, 1])
        # a count mismatch at a step that moves still stops the run
        with pytest.raises(ValueError, match="holds 20 points, this run exchanges at 12"):
            A._replayVelocity(state(12), 1, 1.0e10, 1.0e10)
        # an older record: no points in the step files, points.npy of the first pass
        for f in rec.glob("v_*.npz"):
            with np.load(f) as r:
                d = {k: r[k] for k in r.files if k != "points"}
            np.savez(f, **d)
        np.save(rec / "points.npy", state(8).allPoints)
        out = A._replayVelocity(state(20), 1, 1.0e10, 1.0e10)
        np.testing.assert_array_equal(out["z velocity"], v1[:, 2])
        # other points of the same count are still refused
        np.save(rec / "points.npy", state(21).allPoints[:20])
        with pytest.raises(ValueError, match="exchanged at other points"):
            A._replayVelocity(state(20), 1, 1.0e10, 1.0e10)
    finally:
        A._cfg.clear()
        A._cfg.update(old)
