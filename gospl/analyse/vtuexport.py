"""
Merged VTK files of a goSPL run: ``gospl-vtu``.

goSPL writes each output as one HDF5 file per MPI process
(``<base>.<step>.p<rank>.h5``) plus an XDMF wrapper. This tool reassembles them
on the input mesh (the ``npdata`` file: vertices ``v`` in their order, triangles
``c``) and writes one self-contained ``.vtu`` file per output step, with every
surface field (or a chosen list) as point data, the model time in the file
(``TimeValue`` field data) and a ``.pvd`` collection that ParaView opens as a
time series. The files are read by ParaView, VTK, meshio, PyVista and by
``gospl-provenance --vtu``, which is convenient to hand a run to someone or to
another program::

    gospl-vtu --mesh mesh.npz --h5dir run/h5 --outdir run_vtu
    gospl-vtu --mesh mesh.npz --h5dir run/h5 --fields elev erodep \\
        --name "{myr:g}.vtu" --outdir run_vtu

The file name pattern takes ``{step}`` (output number), ``{time}`` (model time,
years) and ``{myr}`` (model time, Myr); the time is read from the run's
``xmf/`` files, next to ``h5/``.
"""

import argparse
import glob
import os

import numpy as np


def _steps(h5dir, file_base):
    return sorted(int(os.path.basename(f)[len(file_base) + 1:].split(".")[0])
                  for f in glob.glob(os.path.join(h5dir, "%s.*.p0.h5" % file_base)))


def _full_field(reader, step, name):
    """Reassemble a field on the input mesh, keeping all its columns."""
    import h5py

    out = None
    for rank, m in zip(reader.ranks, reader.maps):
        f = os.path.join(reader.h5dir, "%s.%d.p%d.h5" % (reader.file_base, step, rank))
        with h5py.File(f, "r") as h:
            v = np.asarray(h[name])
        if v.ndim == 1:
            v = v[:, None]
        if out is None:
            out = np.zeros((reader.npoints, v.shape[1]), dtype=np.float64)
        out[m] = v
    return out[:, 0] if out.shape[1] == 1 else out


def write_vtu(path, coords, cells, fields, time=None, float32=False):
    """
    Write a triangle mesh and its point fields as a ``.vtu`` file (binary,
    zlib-compressed).

    :arg path: output file.
    :arg coords: (npoints, 2|3) vertex coordinates.
    :arg cells: (ntri, 3) triangles.
    :arg fields: dict ``name -> (npoints,)`` or ``(npoints, k)`` array.
    :arg time: model time stored as the ``TimeValue`` field data (optional).
    :arg float32: write the fields in single precision (half the size).
    """
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray

    xyz = np.asarray(coords, dtype=np.float64)
    if xyz.shape[1] == 2:
        xyz = np.column_stack([xyz, np.zeros(len(xyz))])
    g = vtk.vtkUnstructuredGrid()
    pts = vtk.vtkPoints()
    pts.SetData(numpy_to_vtk(np.ascontiguousarray(xyz), deep=1))
    g.SetPoints(pts)
    c = np.ascontiguousarray(np.asarray(cells, dtype=np.int64).ravel())
    ca = vtk.vtkCellArray()
    ca.SetData(numpy_to_vtkIdTypeArray(np.arange(0, len(c) + 1, 3, dtype=np.int64), deep=1),
               numpy_to_vtkIdTypeArray(c, deep=1))
    g.SetCells(vtk.VTK_TRIANGLE, ca)
    for name, a in fields.items():
        a = np.ascontiguousarray(a, dtype=np.float32 if float32 else np.float64)
        arr = numpy_to_vtk(a, deep=1)
        arr.SetName(name)
        g.GetPointData().AddArray(arr)
    if time is not None:
        t = vtk.vtkDoubleArray()
        t.SetName("TimeValue")
        t.InsertNextValue(float(time))
        g.GetFieldData().AddArray(t)
    w = vtk.vtkXMLUnstructuredGridWriter()
    w.SetFileName(str(path))
    w.SetInputData(g)
    w.SetDataModeToAppended()
    w.SetCompressorTypeToZLib()
    if not w.Write():
        raise IOError("could not write %s" % path)


def export_vtu(mesh, h5dir, outdir, steps=None, fields=None, name="gospl_{step:04d}.vtu",
               vkey="v", ckey="c", file_base="gospl", float32=False, pvd="gospl.pvd",
               verbose=True):
    """
    Write one ``.vtu`` per output step of a goSPL run on its input mesh (see
    the module documentation) and a ``.pvd`` collection.

    :arg mesh: the goSPL input mesh ``.npz`` (vertices ``vkey``, triangles ``ckey``).
    :arg h5dir: the run's ``h5/`` folder.
    :arg outdir: output folder.
    :arg steps: output steps (default: all).
    :arg fields: field names (default: every per-node field of the outputs).
    :arg name: file-name pattern with ``{step}``, ``{time}`` (years), ``{myr}``.
    :arg float32: write the fields in single precision.
    :arg pvd: name of the ``.pvd`` collection (``None``: none).
    :return: list of the files written.
    """
    from gospl.analyse.gridexport import _list_fields, _read_time
    from gospl.analyse.provenance import GosplOutput

    m = np.load(mesh)
    coords, cells = m[vkey], m[ckey]
    steps = _steps(h5dir, file_base) if steps is None else list(steps)
    if not steps:
        raise FileNotFoundError("no %s.*.p0.h5 in %s" % (file_base, h5dir))
    reader = GosplOutput(h5dir, coords, file_base=file_base)
    os.makedirs(outdir, exist_ok=True)
    written, entries = [], []
    for s in steps:
        names = fields or _list_fields(h5dir, file_base, s)
        data = {n: _full_field(reader, s, n) for n in names}
        t = _read_time(h5dir, file_base, s)
        fname = name.format(step=s, time=t if t is not None else s,
                            myr=(t / 1.0e6) if t is not None else s)
        path = os.path.join(outdir, fname)
        write_vtu(path, coords, cells, data, time=t, float32=float32)
        written.append(path)
        entries.append((t if t is not None else s, fname))
        if verbose:
            print("wrote %s (%d fields)" % (path, len(data)), flush=True)
    if pvd:
        with open(os.path.join(outdir, pvd), "w") as f:
            f.write('<?xml version="1.0"?>\n<VTKFile type="Collection" version="0.1">\n'
                    ' <Collection>\n')
            for t, fname in entries:
                f.write('  <DataSet timestep="%.10g" file="%s"/>\n' % (t, fname))
            f.write(' </Collection>\n</VTKFile>\n')
    return written


def main(argv=None):
    p = argparse.ArgumentParser(
        description="Write a goSPL run as merged .vtu files on its input mesh "
                    "(one per output step) and a .pvd collection")
    p.add_argument("--mesh", required=True, help="goSPL input mesh .npz (npdata file)")
    p.add_argument("--vkey", default="v", help="vertex key in --mesh (default v)")
    p.add_argument("--ckey", default="c", help="triangle key in --mesh (default c)")
    p.add_argument("--h5dir", required=True, help="the run's h5/ folder")
    p.add_argument("--file-base", default="gospl", help="output file base (default gospl)")
    p.add_argument("--outdir", required=True, help="folder for the .vtu files")
    p.add_argument("--steps", default=None,
                   help="output steps, 'a:b' or a comma list (default all)")
    p.add_argument("--fields", nargs="+", default=None,
                   help="fields to write (default every per-node field)")
    p.add_argument("--name", default="gospl_{step:04d}.vtu",
                   help="file-name pattern with {step}, {time} (years), {myr} (Myr); "
                        "default gospl_{step:04d}.vtu, e.g. '{myr:g}.vtu'")
    p.add_argument("--float32", action="store_true",
                   help="write the fields in single precision (half the size)")
    p.add_argument("--pvd", default="gospl.pvd", help="name of the .pvd collection")
    a = p.parse_args(argv)
    steps = None
    if a.steps:
        if ":" in a.steps and "," not in a.steps:
            lo, hi = (int(x) for x in a.steps.split(":"))
            steps = list(range(lo, hi + 1))
        else:
            steps = [int(x) for x in a.steps.split(",")]
    export_vtu(a.mesh, a.h5dir, a.outdir, steps=steps, fields=a.fields, name=a.name,
               vkey=a.vkey, ckey=a.ckey, file_base=a.file_base, float32=a.float32,
               pvd=a.pvd)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
