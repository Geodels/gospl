"""
Tests for the sediment-provenance post-processor (gospl.analyse.provenance):
source-to-sink attribution by fraction routing on synthetic meshes, plus the
adjacency / receiver / downhill-edge helpers. Pure NumPy — no GIS/HDF5 needed.
"""

import numpy as np
import pytest

pytestmark = pytest.mark.analyse

prov = pytest.importorskip("gospl.analyse.provenance")


def _chain():
    """A 5-node line 0->1->2->3->4 (node 4 the outlet), spacing 1, decreasing
    elevation so each node drains to the next."""
    coords = np.array([[float(i), 0.0] for i in range(5)])
    elev = np.array([4.0, 3.0, 2.0, 1.0, 0.0])
    indptr = np.array([0, 1, 3, 5, 7, 8])
    indices = np.array([1, 0, 2, 1, 3, 2, 4, 3])
    return coords, elev, (indptr, indices)


def test_build_neighbours_and_receivers():
    # Two triangles sharing an edge: vertices 0-1-2 and 1-2-3.
    cells = np.array([[0, 1, 2], [1, 2, 3]])
    indptr, indices = prov.build_neighbours(cells, 4)
    nbr = {i: set(indices[indptr[i]:indptr[i + 1]].tolist()) for i in range(4)}
    assert nbr[0] == {1, 2}
    assert nbr[1] == {0, 2, 3}
    assert nbr[2] == {0, 1, 3}
    assert nbr[3] == {1, 2}

    elev = np.array([3.0, 2.0, 2.5, 0.0])
    rcv = prov.steepest_receivers(elev, indptr, indices)
    assert rcv[0] == 1            # lowest lower neighbour of 0 is 1
    assert rcv[1] == 3            # 1 -> 3 (0.0)
    assert rcv[3] == 3            # outlet (no lower neighbour)


def test_provenance_mixing_distance_conservation():
    coords, elev, nbr = _chain()
    source_class = np.array([0, 1, 0, 0, 0])      # node0 class 0, node1 class 1
    t = prov.ProvenanceTracker(
        coords, source_class, n_classes=2, neighbours=nbr,
        basin_id=np.array([-1, -1, -1, 0, -1]),    # node 3 is the sink basin
        cu_weight=np.array([1.0, 0.0]),            # class 0 is Cu-fertile
    )
    t.step(elev, np.zeros(5))                      # prime (erodep_prev = 0)
    # Erode 2 m at node 0 and 1 m at node 1; deposit 3 m at node 3.
    t.step(elev, np.array([-2.0, -1.0, 0.0, 3.0, 0.0]))

    assert np.isclose(t.dep.sum(), 3.0)            # all eroded volume deposited
    assert np.isclose(t.exported.sum(), 0.0)
    frac = t.pixel_fractions()[3]                  # 2/3 class-0, 1/3 class-1
    assert np.allclose(frac, [2.0 / 3.0, 1.0 / 3.0])
    pct = t.basin_percentages()[0]
    assert np.allclose(pct, [200.0 / 3.0, 100.0 / 3.0])
    assert np.isclose(t.mean_distance()[3], 8.0 / 3.0)   # (2*3 + 1*2)/3
    assert np.isclose(t.cu_fraction()[3], 2.0 / 3.0)


def test_provenance_recycling():
    """Sediment deposited then re-eroded carries its mixed provenance onward."""
    coords, elev, nbr = _chain()
    source_class = np.array([0, 1, 2, 2, 2])
    t = prov.ProvenanceTracker(coords, source_class, n_classes=3, neighbours=nbr)
    t.step(elev, np.zeros(5))
    # Erode node0 (class0) + node1 (class1); deposit the mix at node 3.
    t.step(elev, np.array([-2.0, -1.0, 0.0, 3.0, 0.0]))
    assert np.allclose(t.pixel_fractions()[3], [2.0 / 3.0, 1.0 / 3.0, 0.0])

    # Re-erode node 3's pile (Δerodep[3] = -3) and deposit at node 4.
    t.step(elev, np.array([-2.0, -1.0, 0.0, 0.0, 3.0]))
    assert t.pile[3].sum() < 1.0e-9, "pile not re-entrained"
    # The recycled deposit at node 4 keeps the 2:1 class0:class1 ratio (no
    # class-2 bedrock added, since only the pile eroded).
    assert np.allclose(t.dep[4], [2.0, 1.0]) if t.dep.shape[1] == 2 else \
        np.allclose(t.dep[4], [2.0, 1.0, 0.0])


def _fan():
    """node 0 (source) drains to two lower neighbours 1 and 2 at equal distance
    but different slope; both are sinks (deposit everything)."""
    coords = np.array([[0.0, 0.0], [1.0, 0.0], [-1.0, 0.0], [0.0, -1.0]])
    elev = np.array([2.0, 1.0, 0.0, -1.0])         # slope 0->1 = 1, 0->2 = 2
    indptr = np.array([0, 2, 4, 6, 8])
    indices = np.array([1, 2, 0, 3, 0, 3, 1, 2])
    return coords, elev, (indptr, indices)


def test_mfd_splits_by_slope():
    coords, elev, nbr = _fan()
    src = np.array([0, 0, 0, 0])
    # MFD: node 0's 3 m^3 splits by slope (1 vs 2) -> 1/3 to node1, 2/3 to node2.
    t = prov.ProvenanceTracker(coords, src, n_classes=1, neighbours=nbr, routing="mfd")
    t.step(elev, np.zeros(4))
    t.step(elev, np.array([-3.0, 10.0, 10.0, 0.0]))   # erode 3 at 0; sinks at 1,2
    assert np.isclose(t.dep.sum(), 3.0)               # conserved
    assert np.isclose(t.dep[1, 0], 1.0)               # slope-1 branch
    assert np.isclose(t.dep[2, 0], 2.0)               # slope-2 branch (steeper)

    # SFD: everything goes to the single steepest neighbour (node 2).
    t2 = prov.ProvenanceTracker(coords, src, n_classes=1, neighbours=nbr, routing="sfd")
    t2.step(elev, np.zeros(4))
    t2.step(elev, np.array([-3.0, 10.0, 10.0, 0.0]))
    assert np.isclose(t2.dep[2, 0], 3.0)
    assert np.isclose(t2.dep[1, 0], 0.0)


def test_numba_matches_python():
    """The Numba-compiled sweep reproduces the pure-Python reference exactly
    (same kernel source). Skipped if numba is not installed."""
    pytest.importorskip("numba")

    def run(method, mesh, src, n):
        coords, elev, nbr = mesh
        t = prov.ProvenanceTracker(coords, src, n, neighbours=nbr, method=method)
        t.step(elev, np.zeros(len(coords)))
        t.step(elev, np.array([-2.0, -1.0, 0.0, 3.0, 0.0]) if len(coords) == 5
               else np.array([-3.0, 10.0, 10.0, 0.0]))
        return t

    py = run("python", _chain(), np.array([0, 1, 0, 0, 0]), 2)
    nb = run("numba", _chain(), np.array([0, 1, 0, 0, 0]), 2)
    assert np.allclose(py.dep, nb.dep)
    assert np.allclose(np.nan_to_num(py.mean_distance()),
                       np.nan_to_num(nb.mean_distance()))
    assert np.isclose(py.exported.sum(), nb.exported.sum())

    py_f = run("python", _fan(), np.array([0, 0, 0, 0]), 1)
    nb_f = run("numba", _fan(), np.array([0, 0, 0, 0]), 1)
    assert np.allclose(py_f.dep, nb_f.dep)


def test_source_class_validation():
    """source_class must be a full per-vertex array in [0, n_classes)."""
    coords, _, nbr = _chain()
    # -1 (unclassified) is rejected — assign a background class instead.
    with pytest.raises(ValueError):
        prov.ProvenanceTracker(coords, np.array([-1, 0, 0, 0, 0]), 2, neighbours=nbr)
    # out-of-range class is rejected.
    with pytest.raises(ValueError):
        prov.ProvenanceTracker(coords, np.array([0, 0, 0, 0, 5]), 2, neighbours=nbr)
    # wrong length is rejected.
    with pytest.raises(ValueError):
        prov.ProvenanceTracker(coords, np.array([0, 1]), 2, neighbours=nbr)
    # neither cells nor neighbours -> error.
    with pytest.raises(ValueError):
        prov.ProvenanceTracker(coords, np.zeros(5, int), 1)


def test_gospl_output_partition_reassembly(tmp_path):
    """GosplOutput stitches goSPL's per-partition HDF5 onto the global mesh
    ordering (shared ghost nodes agree)."""
    h5py = pytest.importorskip("h5py")
    pytest.importorskip("scipy")

    # Global mesh: 4 vertices in a line.
    gcoords = np.array([[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0]])
    d = tmp_path
    # Partition 0 owns global {0,1,2}; partition 1 owns {2,3} (node 2 shared).
    with h5py.File(d / "topology.p0.h5", "w") as f:
        f["coords"] = gcoords[[0, 1, 2]]
    with h5py.File(d / "topology.p1.h5", "w") as f:
        f["coords"] = gcoords[[2, 3]]
    with h5py.File(d / "gospl.0.p0.h5", "w") as f:
        f["erodep"] = np.array([[10.0], [20.0], [30.0]])
    with h5py.File(d / "gospl.0.p1.h5", "w") as f:
        f["erodep"] = np.array([[30.0], [40.0]])   # node 2 agrees (30)

    reader = prov.GosplOutput(str(d), gcoords)
    ed = reader.field(0, "erodep")
    assert np.allclose(ed, [10.0, 20.0, 30.0, 40.0])   # reassembled in global order


def test_write_xdmf(tmp_path):
    """The XDMF wrapper is well-formed XML with one grid per step referencing
    the HDF5 datasets."""
    import xml.etree.ElementTree as ET

    prefix = str(tmp_path / "prov")
    prov.write_xdmf(prefix, npoints=10, ncells=12, geom_dim=3,
                    n_classes=2, steps=[0, 5], has_cu=True)
    tree = ET.parse(prefix + ".xdmf")           # raises if malformed
    grids = tree.getroot().findall(".//Grid[@GridType='Uniform']")
    assert len(grids) == 2                       # one per step
    text = open(prefix + ".xdmf").read()
    assert "prov.h5:/mesh/coords" in text and "prov.h5:/mesh/cells" in text
    assert "/step_0/dominant" in text and "/step_5/cu_fraction" in text
    assert 'Name="frac_class0"' in text and 'Name="frac_class1"' in text


# --------------------------------------------------------------------------- #
# Source maps that change through time (2026-12-01)
# --------------------------------------------------------------------------- #

def test_cell_to_vertex_classes_majority():
    """A vertex takes the most common code of its triangles (NaN ignored)."""
    cells = np.array([[0, 1, 2], [0, 2, 3], [0, 3, 1]])
    codes = np.array([7.0, 7.0, np.nan])
    out = prov.cell_to_vertex_classes(codes, cells, 5)
    assert out[0] == 7.0 and out[1] == 7.0 and out[2] == 7.0 and out[3] == 7.0
    assert np.isnan(out[4])                         # in no triangle


def test_read_class_maps_shared_lookup(tmp_path):
    """One code -> class lookup over all the maps: a code keeps its class at
    every step, missing values go to the last class ("other")."""
    coords = np.zeros((4, 3))
    np.savez(tmp_path / "m0.npz", rock=np.array([30.0, 10.0, 10.0, np.nan]))
    np.savez(tmp_path / "m1.npz", rock=np.array([20.0, 30.0, 10.0, 10.0]))
    maps, codes = prov.read_class_maps([tmp_path / "m0.npz", tmp_path / "m1.npz"], coords)
    assert list(codes) == [10.0, 20.0, 30.0]
    assert list(maps[0]) == [2, 0, 0, 3]            # NaN -> class 3 ("other")
    assert list(maps[1]) == [1, 2, 0, 0]


def test_tracker_source_map_changes_between_steps():
    """Fresh bedrock takes the map current at each step; sediment deposited
    earlier keeps its class when it is eroded again (one tracker per run)."""
    coords, elev, nbr = _chain()
    t = prov.ProvenanceTracker(coords, np.zeros(5, dtype=int), n_classes=2,
                               neighbours=nbr)
    t.step(elev, np.zeros(5))
    t.step(elev, np.array([-1.0, 0.0, 1.0, 0.0, 0.0]))     # node 0 class 0 -> node 2
    assert np.allclose(t.step_bedrock, [1.0, 0.0])
    t.source_class = np.ones(5, dtype=int)                 # the map changes
    # node 0 erodes 1 m of fresh bedrock (now class 1); node 2 re-erodes its
    # 1 m deposit (class 0); both settle at node 3
    t.step(elev, np.array([-2.0, 0.0, 0.0, 2.0, 0.0]))
    assert np.allclose(t.step_bedrock, [0.0, 1.0])
    assert np.allclose(t.step_dep[3], [1.0, 1.0])
    assert np.allclose(t.pixel_fractions()[3], [0.5, 0.5])


def _fake_run(d, nx=6, ny=5, nsteps=3):
    """A small flat triangulated grid draining to x = 0, with goSPL-like
    single-partition outputs (elev, erodep) for nsteps steps."""
    h5py = pytest.importorskip("h5py")
    xs, ys = np.meshgrid(np.arange(nx, dtype=float), np.arange(ny, dtype=float))
    v = np.column_stack([xs.ravel() * 1000.0, ys.ravel() * 1000.0, np.zeros(nx * ny)])
    cells = []
    for j in range(ny - 1):
        for i in range(nx - 1):
            a = j * nx + i
            cells += [[a, a + 1, a + nx + 1], [a, a + nx + 1, a + nx]]
    c = np.array(cells)
    np.savez(d / "mesh.npz", v=v, c=c)
    h5 = d / "h5"
    h5.mkdir()
    with h5py.File(h5 / "topology.p0.h5", "w") as f:
        f["coords"] = v
    elev = 10.0 * xs.ravel() + 0.1 * ys.ravel()
    ed = np.zeros(nx * ny)
    for s in range(nsteps):
        with h5py.File(h5 / ("gospl.%d.p0.h5" % s), "w") as f:
            f["elev"] = elev[:, None]
            f["erodep"] = ed[:, None].copy()
        up = xs.ravel() >= nx - 2                        # erode the high side
        low = xs.ravel() <= 1                            # deposit near the outlet
        ed = ed - 0.5 * up + 0.5 * up.sum() / low.sum() * low * 0.6
    return v, c


def test_cli_maps_end_to_end(tmp_path):
    """`gospl-provenance --maps`: one map per step, class lookup, per-step
    outputs, class budget (step 1: fresh bedrock = deposited + exported per
    class, nothing to recycle yet), XDMF, and NetCDF grids when available."""
    import csv
    import xml.etree.ElementTree as ET
    h5py = pytest.importorskip("h5py")
    v, c = _fake_run(tmp_path)
    for s in range(3):                                  # rock code shifts each step
        np.savez(tmp_path / ("geol_%d.npz" % s),
                 rock=100.0 + 10.0 * ((v[:, 1] // 1000.0 + s) % 3))
    grid = []
    try:
        import xarray  # noqa: F401
        import netCDF4  # noqa: F401
        grid = ["--grid", "500"]
    except ImportError:
        pass
    m = str(tmp_path / "mesh.npz")
    rc = prov.main(["--mesh-npz", m + ":v", "--cells", m + ":c",
                    "--h5dir", str(tmp_path / "h5"), "--steps", "0:2",
                    "--maps", str(tmp_path / "geol_*.npz"), "--map-key", "rock",
                    "--method", "python", "--out-prefix", str(tmp_path / "out/p")] + grid)
    assert rc == 0
    with h5py.File(tmp_path / "out/p.h5", "r") as h:
        for name in ("rock", "fractions", "step_fractions", "dominant",
                     "step_dominant", "distance", "deposit"):
            assert name in h["step_2"]
        f = h["step_2/step_fractions"][:]
        on = f.sum(1) > 0
        assert on.any() and np.allclose(f[on].sum(1), 1.0) and f.min() >= 0.0
        assert h["class_code"].shape == (4,)            # 3 codes + "other"
    rows = list(csv.DictReader(open(tmp_path / "out/p_classes.csv")))
    for r in (r for r in rows if r["step"] == "1"):
        assert np.isclose(float(r["bedrock_eroded"]),
                          float(r["deposited"]) + float(r["exported"]), rtol=1e-6)
    assert sum(float(r["bedrock_eroded"]) for r in rows) > 0.0
    ET.parse(tmp_path / "out/p.xdmf")
    assert 'Name="step_frac_class0"' in open(tmp_path / "out/p.xdmf").read()
    if grid:
        import xarray as xr
        ds = xr.open_dataset(tmp_path / "out/p_grids/provenance_2.nc")
        tot = ds.fractions.sum("class", skipna=False)
        assert np.allclose(tot.values[np.isfinite(tot.values)], 1.0)


def test_sample_grid_codes_nearest(tmp_path):
    """NetCDF maps are sampled at the nearest grid cell (no interpolation of
    the codes), in lon/lat on a sphere."""
    xr = pytest.importorskip("xarray")
    pytest.importorskip("netCDF4")
    lon = np.array([-90.0, 0.0, 90.0])
    lat = np.array([-45.0, 0.0, 45.0])
    rock = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]])
    xr.Dataset({"rock": (("lat", "lon"), rock)},
               coords={"lon": lon, "lat": lat}).to_netcdf(tmp_path / "g.nc")
    R = 6.371e6
    def xyz(lo, la):
        lo, la = np.radians(lo), np.radians(la)
        return [R * np.cos(la) * np.cos(lo), R * np.cos(la) * np.sin(lo), R * np.sin(la)]
    v = np.array([xyz(10.0, 5.0), xyz(80.0, 40.0), xyz(-70.0, -30.0)])
    out = prov.sample_grid_codes(tmp_path / "g.nc", v, var="rock")
    assert list(out) == [5.0, 9.0, 1.0]


def _write_vtu(path, v, c, point=None, cell=None):
    vtk = pytest.importorskip("vtk")
    from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
    g = vtk.vtkUnstructuredGrid()
    pts = vtk.vtkPoints(); pts.SetData(numpy_to_vtk(np.ascontiguousarray(v, dtype=np.float64), deep=1))
    g.SetPoints(pts)
    ca = vtk.vtkCellArray()
    ca.SetData(numpy_to_vtkIdTypeArray(np.arange(0, 3 * len(c) + 1, 3, dtype=np.int64), deep=1),
               numpy_to_vtkIdTypeArray(np.ascontiguousarray(c.ravel(), dtype=np.int64), deep=1))
    g.SetCells(vtk.VTK_TRIANGLE, ca)
    for n, a in (point or {}).items():
        x = numpy_to_vtk(np.ascontiguousarray(a, dtype=np.float64), deep=1); x.SetName(n)
        g.GetPointData().AddArray(x)
    for n, a in (cell or {}).items():
        x = numpy_to_vtk(np.ascontiguousarray(a, dtype=np.float64), deep=1); x.SetName(n)
        g.GetCellData().AddArray(x)
    w = vtk.vtkXMLUnstructuredGridWriter(); w.SetFileName(str(path)); w.SetInputData(g); w.Write()


def test_cli_vtu_run_and_cell_maps(tmp_path):
    """`gospl-provenance --vtu`: a run given as merged .vtu files named by step
    without zero-padding (9.vtu, 10.vtu, 11.vtu: numeric, not alphabetical,
    order), and maps from a cell-data array of the same files; the budget of
    the first step closes."""
    import csv
    h5py = pytest.importorskip("h5py")
    pytest.importorskip("vtk")
    v, c = _fake_run(tmp_path)
    xs = v[:, 0] / 1000.0
    elev = 10.0 * xs + 0.1 * v[:, 1] / 1000.0
    up, low = xs >= 4, xs <= 1
    cen_y = v[c][:, :, 1].mean(axis=1) / 1000.0
    ed = np.zeros(len(v))
    for k, step in enumerate((9, 10, 11)):
        _write_vtu(tmp_path / ("%d.vtu" % step), v, c,
                   point={"elev": elev, "erodep": ed},
                   cell={"geology": 100.0 + 10.0 * ((cen_y // 1 + k) % 3)})
        ed = ed - 0.5 * up + 0.5 * up.sum() / low.sum() * low * 0.6
    rc = prov.main(["--vtu", str(tmp_path / "*.vtu"), "--maps", str(tmp_path / "*.vtu"),
                    "--map-var", "geology", "--method", "python",
                    "--out-prefix", str(tmp_path / "out/v")])
    assert rc == 0
    with h5py.File(tmp_path / "out/v.h5", "r") as h:
        assert list(h["steps"][:]) == [9, 10, 11]
        assert "step_11" in h and h["class_code"].shape == (4,)
    rows = list(csv.DictReader(open(tmp_path / "out/v_classes.csv")))
    assert {r["step"] for r in rows} == {"10", "11"}
    for r in (r for r in rows if r["step"] == "10"):
        assert np.isclose(float(r["bedrock_eroded"]),
                          float(r["deposited"]) + float(r["exported"]), rtol=1e-6)
    assert sum(float(r["bedrock_eroded"]) for r in rows) > 0.0
