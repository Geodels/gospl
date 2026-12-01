"""
scripts/aspect_to_gospl.py: ASPECT surface motion -> goSPL tectonic events.

Synthetic ASPECT outputs (volume points, a .pvtu split in two pieces sharing
points, a .pvd with the times) with velocity fields that are linear at the
surface, so the linear interpolation must be exact (box) or second-order
accurate (sphere); then a goSPL run with the written tectonics block.
"""
import importlib.util
import os
import shutil
from pathlib import Path

import numpy as np
import pytest

vtk = pytest.importorskip("vtk")
pytest.importorskip("scipy")
from vtk.util.numpy_support import numpy_to_vtk  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("a2g", ROOT / "scripts" / "aspect_to_gospl.py")
a2g = importlib.util.module_from_spec(spec)
spec.loader.exec_module(a2g)


def _write_piece(path, xyz, vel, extra=None):
    g = vtk.vtkUnstructuredGrid()
    pts = vtk.vtkPoints()
    pts.SetData(numpy_to_vtk(np.ascontiguousarray(xyz, dtype=np.float64), deep=1))
    g.SetPoints(pts)
    for name, a in [("velocity", vel)] + list((extra or {}).items()):
        arr = numpy_to_vtk(np.ascontiguousarray(a, dtype=np.float64), deep=1)
        arr.SetName(name)
        g.GetPointData().AddArray(arr)
    w = vtk.vtkXMLUnstructuredGridWriter()
    w.SetFileName(str(path))
    w.SetInputData(g)
    w.Write()


def _write_output(d, k, xyz, vel, extra=None):
    """One ASPECT output: two .vtu pieces overlapping by a slab + .pvtu."""
    half = xyz[:, 0] <= np.median(xyz[:, 0]) + 1e-9 * np.ptp(xyz[:, 0])
    other = xyz[:, 0] >= np.median(xyz[:, 0]) - 1e-9 * np.ptp(xyz[:, 0])
    names = []
    for p, m in enumerate((half, other)):
        name = "solution-%05d.%04d.vtu" % (k, p)
        _write_piece(d / name, xyz[m], vel[m], {n: a[m] for n, a in (extra or {}).items()})
        names.append(name)
    arrays = "".join('<PDataArray type="Float64" Name="%s" NumberOfComponents="%d"/>'
                     % (n, 1 if np.ndim(a) == 1 else a.shape[1])
                     for n, a in [("velocity", vel)] + list((extra or {}).items()))
    (d / ("solution-%05d.pvtu" % k)).write_text(
        '<?xml version="1.0"?><VTKFile type="PUnstructuredGrid" version="0.1">'
        '<PUnstructuredGrid GhostLevel="0"><PPointData>%s</PPointData>'
        '<PPoints><PDataArray type="Float64" NumberOfComponents="3"/></PPoints>%s'
        '</PUnstructuredGrid></VTKFile>'
        % (arrays, "".join('<Piece Source="%s"/>' % n for n in names)))
    return "solution/solution-%05d.pvtu" % k


def _write_pvd(out, entries):
    (out / "solution.pvd").write_text(
        '<?xml version="1.0"?><VTKFile type="Collection" version="0.1"><Collection>%s'
        '</Collection></VTKFile>' % "".join('<DataSet timestep="%r" group="" part="0" file="%s"/>'
                                           % (t, f) for t, f in entries))


def _box3d(tmp_path, times, topo):
    out = tmp_path / "aspect"
    (out / "solution").mkdir(parents=True)
    x = np.linspace(0, 20000, 21)
    y = np.linspace(0, 20000, 17)
    zl = np.linspace(0, 1, 9)
    X, Y, Z = np.meshgrid(x, y, zl, indexing="ij")
    X, Y, Z = X.ravel(), Y.ravel(), Z.ravel()
    entries = []
    for k, t in enumerate(times):
        top = 10000.0 + topo(X, Y, t)           # free surface moves vertically
        zz = Z * top
        vel = np.column_stack([1e-3 + 1e-8 * X, 2e-3 - 2e-8 * Y, (5e-4 + 1e-9 * X) * (1 + t / 1e4)])
        entries.append((t, _write_output(out / "solution", k, np.column_stack([X, Y, zz]), vel)))
    _write_pvd(out, entries)
    return out / "solution.pvd"


def test_box3d_exact_and_surface_rate(tmp_path):
    topo = lambda X, Y, t: 1e-3 * t * (1 + X / 20000.0 + 0.5 * Y / 20000.0)  # noqa: E731
    pvd = _box3d(tmp_path, [0.0, 5000.0, 10000.0], topo)
    gx, gy = np.meshgrid(np.linspace(0, 16000, 9), np.linspace(0, 16000, 7))
    gv = np.column_stack([gx.ravel(), gy.ravel(), np.zeros(gx.size)])
    np.savez(tmp_path / "mesh.npz", v=gv)
    ev = a2g.main(["--aspect", str(pvd), "--mesh", str(tmp_path / "mesh.npz"),
                   "--outdir", str(tmp_path / "tec"), "--xy-offset", "2000", "2000",
                   "--time-offset=-1e4"])
    assert ev == 0
    X, Y = gv[:, 0] + 2000, gv[:, 1] + 2000
    d = np.load(tmp_path / "tec" / "tec_00001.npz")
    # mean of the outputs at 5 and 10 kyr; linear in x, y -> exact
    assert np.allclose(d["h"][:, 0], 1e-3 + 1e-8 * X, rtol=1e-12)
    assert np.allclose(d["h"][:, 1], 2e-3 - 2e-8 * Y, rtol=1e-12)
    assert np.all(d["h"][:, 2] == 0)
    assert np.allclose(d["t"], (5e-4 + 1e-9 * X) * 1.75, rtol=1e-12)
    yml = (tmp_path / "tec" / "tectonics.yml").read_text()
    assert "start: -10000.0" in yml and "end: 0.0" in yml and "tec_00001', 'h'" in yml
    # free-surface uplift rate: d(top)/dt, linear -> exact
    a2g.main(["--aspect", str(pvd), "--mesh", str(tmp_path / "mesh.npz"),
              "--outdir", str(tmp_path / "tec2"), "--xy-offset", "2000", "2000",
              "--uplift", "surface-rate", "--no-horizontal"])
    d = np.load(tmp_path / "tec2" / "tec_00000.npz")
    assert set(d.files) == {"t"}
    assert np.allclose(d["t"], 1e-3 * (1 + X / 20000.0 + 0.5 * Y / 20000.0), rtol=1e-9)


def test_surface_points_one_per_column():
    x = np.repeat(np.arange(5.0), 4)
    z = np.tile([0.0, 1.0, 2.0, 2.0], 5)          # duplicated top point
    xyz = np.column_stack([x, np.zeros_like(x), z])
    s = a2g.surface_points(xyz[:, [0, 2, 1]], "box2d", band=0.5)
    assert len(s) == 5 and np.all(xyz[s, 2] == 2.0)


def _fib(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    th = np.pi * (1 + 5 ** 0.5) * i
    return np.column_stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)])


def test_sphere_rigid_rotation(tmp_path):
    out = tmp_path / "aspect"
    (out / "solution").mkdir(parents=True)
    u = _fib(6000)
    Ra = 6371e3
    radii = np.linspace(3481e3, Ra, 6)
    xyz = np.concatenate([u * r for r in radii])
    w = np.array([0.0, 0.0, 1e-8])                          # rad/yr about z
    vr = 1e-3                                               # uniform radial rate
    vel = np.cross(w, xyz) + vr * xyz / np.linalg.norm(xyz, axis=1)[:, None]
    entries = [(t, _write_output(out / "solution", k, xyz, vel)) for k, t in enumerate([0.0, 1e5])]
    _write_pvd(out, entries)
    Rg = 6378137.0
    q = _fib(3000)[::-1] * 0.999 + _fib(3000) * 0.001
    q /= np.linalg.norm(q, axis=1)[:, None]
    np.savez(tmp_path / "globe.npz", v=q * Rg)
    a2g.main(["--aspect", str(out / "solution.pvd"), "--mesh", str(tmp_path / "globe.npz"),
              "--outdir", str(tmp_path / "tec")])
    d = np.load(tmp_path / "tec" / "tec_00000.npz")
    exact = np.cross(w, q * Rg)                              # same angular velocity
    err = np.linalg.norm(d["h"] - exact, axis=1).max() / np.linalg.norm(exact, axis=1).max()
    assert err < 2e-3
    assert np.abs(np.einsum("ij,ij->i", d["h"], q)).max() < 1e-12
    assert np.allclose(d["t"], vr, rtol=2e-3)


def test_box2d_profile(tmp_path):
    out = tmp_path / "aspect"
    (out / "solution").mkdir(parents=True)
    x = np.linspace(0, 10000, 41)
    yl = np.linspace(0, 5000, 6)
    X, Y = [a.ravel() for a in np.meshgrid(x, yl, indexing="ij")]
    xyz = np.column_stack([X, Y, np.zeros_like(X)])
    vel = np.column_stack([1e-3 * X / 1e4, 2e-3 * (1 - X / 1e4), np.zeros_like(X)])
    _write_pvd(out, [(t, _write_output(out / "solution", k, xyz, vel)) for k, t in enumerate([0, 1e4])])
    gx, gy = np.meshgrid(np.linspace(0, 12000, 13), np.linspace(0, 3000, 4))
    gv = np.column_stack([gy.ravel(), gx.ravel(), np.zeros(gx.size)])  # profile along goSPL y
    np.savez(tmp_path / "m.npz", v=gv)
    a2g.main(["--aspect", str(out / "solution.pvd"), "--mesh", str(tmp_path / "m.npz"),
              "--outdir", str(tmp_path / "tec"), "--profile-axis", "y"])
    d = np.load(tmp_path / "tec" / "tec_00000.npz")
    yy = np.minimum(gv[:, 1], 10000.0)                      # beyond the profile: nearest
    assert np.allclose(d["h"][:, 1], 1e-3 * yy / 1e4) and np.all(d["h"][:, [0, 2]] == 0)
    assert np.allclose(d["t"], 2e-3 * (1 - yy / 1e4))


def test_gospl_runs_with_converted_tectonics(tmp_path):
    pytest.importorskip("petsc4py")
    fx = ROOT / "tests" / "fixtures"
    for f in ("flat_advect.yml", "flat_advect.npz"):
        shutil.copy(fx / f, tmp_path / f)
    pvd = _box3d(tmp_path, [0.0, 5000.0, 10000.0], lambda X, Y, t: 0.0 * X)
    cwd = os.getcwd()
    os.chdir(tmp_path)
    try:
        a2g.main(["--aspect", str(pvd), "--mesh", "flat_advect.npz", "--outdir", "tec",
                  "--xy-offset", "2000", "2000"])
        yml = (tmp_path / "flat_advect.yml").read_text()
        yml = yml[: yml.index("tectonics:")] + (tmp_path / "tec" / "tectonics.yml").read_text() \
            + "\n" + yml[yml.index("output:"):]
        (tmp_path / "run.yml").write_text(yml)
        from gospl.model import Model
        z0 = np.load("flat_advect.npz")["z"]
        model = Model("run.yml", verbose=False, showlog=False)
        try:
            model.runProcesses()
            z1 = model.hGlobal.getArray().copy()
            up = model.upsub
        finally:
            model.destroy()
    finally:
        os.chdir(cwd)
    assert up is not None and np.isfinite(z1).all()
    # the uplift of the second event (rates up to ~1.5e-3 m/yr over 10 kyr)
    # raised the surface; the fixture's ridge is advected, so compare the mean
    assert z1.mean() > z0.mean() + 5.0
