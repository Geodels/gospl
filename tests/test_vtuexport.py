"""
Tests for ``gospl-vtu`` (gospl.analyse.vtuexport): a goSPL run written as
merged .vtu files on its input mesh, and read back by ``gospl-provenance
--vtu`` with the same results as from the partitioned HDF5 outputs.
"""

import numpy as np
import pytest

pytestmark = pytest.mark.analyse

vx = pytest.importorskip("gospl.analyse.vtuexport")
prov = pytest.importorskip("gospl.analyse.provenance")


def _run(tmp_path, nsteps=3):
    """A small flat run with two partitions (shared ghost column) and xmf
    times at 250.0, 250.5, 251.0 Myr."""
    from test_provenance import _fake_run
    h5py = pytest.importorskip("h5py")
    v, c = _fake_run(tmp_path, nsteps=nsteps)
    h5 = tmp_path / "h5"
    # split the single partition into two (x <= 2 km and x >= 2 km)
    for s in range(nsteps):
        with h5py.File(h5 / ("gospl.%d.p0.h5" % s), "r") as f:
            data = {k: f[k][:] for k in f}
        for r, sel in enumerate((v[:, 0] <= 2000.0, v[:, 0] >= 2000.0)):
            with h5py.File(h5 / ("gospl.%d.p%d.h5" % (s, r)), "w") as f:
                for k, a in data.items():
                    f[k] = a[sel]
    for r, sel in enumerate((v[:, 0] <= 2000.0, v[:, 0] >= 2000.0)):
        with h5py.File(h5 / ("topology.p%d.h5" % r), "w") as f:
            f["coords"] = v[sel]
    xmf = tmp_path / "xmf"
    xmf.mkdir()
    for s in range(nsteps):
        (xmf / ("gospl%d.xmf" % s)).write_text(
            '<Xdmf><Domain><Grid><Time Type="Single" Value="%g"/></Grid></Domain></Xdmf>'
            % (250.0e6 + 0.5e6 * s))
    return v, c


def test_vtu_export_mesh_fields_and_pvd(tmp_path):
    """The .vtu files hold the input mesh and the reassembled fields exactly,
    named from the model time, listed in time order in the .pvd."""
    pytest.importorskip("vtk")
    v, c = _run(tmp_path)
    files = vx.export_vtu(str(tmp_path / "mesh.npz"), str(tmp_path / "h5"),
                          str(tmp_path / "vtu"), name="{myr:g}.vtu", verbose=False)
    assert [f.rsplit("/", 1)[1] for f in files] == ["250.vtu", "250.5.vtu", "251.vtu"]
    reader = prov.GosplOutput(str(tmp_path / "h5"), v)
    for s, f in enumerate(files):
        d = prov._read_vtu(f, ("elev", "erodep"), mesh=True)
        assert np.array_equal(d["points"], v) and np.array_equal(d["cells"], c)
        assert np.array_equal(d["erodep"], reader.field(s, "erodep"))
    pvd = (tmp_path / "vtu" / "gospl.pvd").read_text()
    assert pvd.index('file="250.vtu"') < pvd.index('file="250.5.vtu"') < pvd.index('file="251.vtu"')


def test_provenance_same_from_h5_and_vtu(tmp_path):
    """gospl-provenance gives the same results from the HDF5 outputs and from
    their .vtu export (names with decimals ordered by their value)."""
    h5py = pytest.importorskip("h5py")
    pytest.importorskip("vtk")
    v, c = _run(tmp_path)
    np.savez(tmp_path / "src.npz", rock=(v[:, 1] // 1000.0 % 3).astype(int))
    vx.export_vtu(str(tmp_path / "mesh.npz"), str(tmp_path / "h5"),
                  str(tmp_path / "vtu"), name="{myr:g}.vtu", verbose=False)
    m = str(tmp_path / "mesh.npz")
    common = ["--source", str(tmp_path / "src.npz") + ":rock", "--method", "python"]
    assert prov.main(["--mesh-npz", m + ":v", "--cells", m + ":c", "--h5dir",
                      str(tmp_path / "h5"), "--steps", "0:2",
                      "--out-prefix", str(tmp_path / "a/r")] + common) == 0
    assert prov.main(["--vtu", str(tmp_path / "vtu" / "*.vtu"),
                      "--out-prefix", str(tmp_path / "b/r")] + common) == 0
    with h5py.File(tmp_path / "a/r.h5", "r") as a, h5py.File(tmp_path / "b/r.h5", "r") as b:
        assert list(b["steps"][:]) == [0, 1, 2]
        assert np.allclose(b["step_value"][:], [250.0, 250.5, 251.0])
        for s in range(3):
            for k in ("fractions", "deposit", "dominant"):
                assert np.array_equal(a["step_%d/%s" % (s, k)][:], b["step_%d/%s" % (s, k)][:])


def test_provenance_results_as_vtu(tmp_path):
    """`gospl-provenance --vtu-out`: one .vtu per step on the run's mesh, named
    like the input .vtu files, with the class shares as frac_<code> arrays (the
    rock codes of the maps) and a .pvd; with decimal input names the steps'
    values are stored in the HDF5 (step_value), which must not be taken for a
    step group (it broke the .vtu and NetCDF exports)."""
    pytest.importorskip("h5py")
    vtk = pytest.importorskip("vtk")
    from vtk.util.numpy_support import vtk_to_numpy
    import h5py
    v, c = _run(tmp_path)
    vx.export_vtu(str(tmp_path / "mesh.npz"), str(tmp_path / "h5"),
                  str(tmp_path / "vtu"), name="{myr:g}.vtu", verbose=False)
    for s in range(3):
        np.savez(tmp_path / ("geol_%d.npz" % s), rock=100.0 + 10.0 * ((v[:, 1] // 1000.0 + s) % 3))
    assert prov.main(["--vtu", str(tmp_path / "vtu" / "*.vtu"),
                      "--maps", str(tmp_path / "geol_*.npz"), "--map-key", "rock",
                      "--method", "python", "--out-prefix", str(tmp_path / "p/r"),
                      "--vtu-out", str(tmp_path / "pv")]) == 0
    names = sorted(p.name for p in (tmp_path / "pv").glob("*.vtu"))
    assert names == ["250.5.vtu", "250.vtu", "251.vtu"]
    pvd = (tmp_path / "pv" / "provenance.pvd").read_text()
    assert pvd.index('file="250.vtu"') < pvd.index('file="250.5.vtu"')
    r = vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(str(tmp_path / "pv" / "251.vtu"))
    r.Update()
    pd = r.GetOutput().GetPointData()
    names = {pd.GetArrayName(i) for i in range(pd.GetNumberOfArrays())}
    assert {"rock", "dominant", "deposit", "frac_100", "frac_120", "step_frac_110"} <= names
    with h5py.File(tmp_path / "p/r.h5", "r") as h:
        assert np.array_equal(vtk_to_numpy(pd.GetArray("frac_110")), h["step_2/fractions"][:, 1])
