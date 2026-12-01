#!/usr/bin/env python3
"""
One-way coupling of ASPECT to goSPL: ASPECT surface motion -> goSPL tectonics.

Reads the visualization output of an ASPECT run (a ``solution.pvd`` collection
of ``.pvtu``/``.vtu`` files, or a list of files), takes the velocity at the top
surface of the model at each output time, interpolates it onto the vertices of
a goSPL mesh and writes, for each interval between two ASPECT outputs, one
goSPL tectonic event:

- ``upsub``: the vertical rate (m/yr), the vertical (box) or radial (sphere)
  component of the surface velocity, or, with ``--uplift surface-rate``, the
  rate of change of the surface height (free surface), or, with
  ``--uplift field-rate --uplift-field NAME``, the rate of change of a surface
  field such as ASPECT's ``dynamic_topography``;
- ``hdisp``: the horizontal velocity (m/yr), ``(vx, vy, 0)`` on a flat mesh,
  the tangential Cartesian velocity on a sphere.

It writes ``<outdir>/tec_<i>.npz`` (keys ``h`` and ``t``) and
``<outdir>/tectonics.yml``, the ``tectonics:`` block to paste into the goSPL
input file, with goSPL times ``ASPECT time + --time-offset``.

Geometries
----------
- **3-D box** (flat goSPL mesh): ASPECT x, y horizontal, z up; the goSPL x, y
  are ASPECT's x, y minus ``--xy-offset`` (same units, metres).
- **2-D box** (flat goSPL mesh): ASPECT x horizontal, y up; the profile is
  applied along the goSPL axis ``--profile-axis`` (x or y) and is uniform
  along the other one.
- **3-D spherical shell or chunk** (global goSPL mesh): both meshes centred on
  the origin with the same axes. Directions are matched on the unit sphere;
  the horizontal velocity is scaled by ``R_gospl / R_aspect`` so that a plate
  keeps its angular velocity (``--keep-speed`` keeps the linear speed instead).

The top surface is found from the points of the volume output: the highest
point of each vertical (or radial) column, within ``--surface-band`` of the
top. ASPECT's free surface moves the mesh vertically (radially), so a column
keeps its horizontal position. If the files already hold the surface only
(surface visualization output), use ``--surface all``.

Interpolation is linear (Delaunay triangles of the surface points; spherical
triangles on a sphere), never nearest-neighbour inside the ASPECT surface;
goSPL vertices outside it (a chunk or a smaller box) take the nearest surface
value, or zero with ``--outside zero``.

Units: ASPECT writes years and m/yr when ``Use years in output instead of
seconds`` is true (the default); otherwise give ``--seconds``.

Examples
--------
    python scripts/aspect_to_gospl.py --aspect output/solution.pvd \\
        --mesh data/mesh.npz --outdir data/aspect_tec

    # spherical shell, goSPL times as ages before present, free-surface uplift
    python scripts/aspect_to_gospl.py --aspect output/solution.pvd \\
        --mesh data/globe.npz --outdir data/aspect_tec \\
        --time-offset=-50e6 --uplift surface-rate --every 2

The ``tectonics:`` block uses the paths as given to ``--outdir`` (relative to
where goSPL is run). With ``hdisp`` on a flat mesh goSPL needs ``advect`` in
the ``domain`` block (``upwind``, ``iioe1``, ``iioe2`` or ``interp`` with
``interp_remap``); on a sphere ``advect: interp`` with ``interp_remap``.
"""

import argparse
import os
import re
import sys
import xml.etree.ElementTree as ET

import numpy as np

YEAR = 60.0 * 60.0 * 24.0 * 365.2425   # ASPECT's year_in_seconds


# --------------------------------------------------------------------------
# Reading ASPECT output
# --------------------------------------------------------------------------
def read_collection(paths):
    """
    List the ASPECT output files and their times.

    :arg paths: a ``.pvd`` file, or ``.pvtu``/``.vtu`` files (times then taken
        from a ``TIME`` field data array if present, else the file order).
    :return: list of ``(time, path)`` sorted by time.
    """
    if len(paths) == 1 and paths[0].endswith(".pvd"):
        root = ET.parse(paths[0]).getroot()
        base = os.path.dirname(os.path.abspath(paths[0]))
        out = []
        for ds in root.iter("DataSet"):
            f = ds.get("file")
            out.append((float(ds.get("timestep")), f if os.path.isabs(f) else os.path.join(base, f)))
        # ASPECT appends to the .pvd on restart: keep the last entry of a time
        uniq = {}
        for t, f in out:
            uniq[t] = f
        return sorted(uniq.items())
    files = sorted(paths, key=lambda p: [int(x) for x in re.findall(r"\d+", os.path.basename(p))] or [0])
    out = []
    for k, f in enumerate(files):
        t = _field_time(f)
        out.append((float(k) if t is None else t, f))
    return sorted(out)


def _reader(path, arrays):
    import vtk
    if path.endswith(".pvtu"):
        r = vtk.vtkXMLPUnstructuredGridReader()
    else:
        r = vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(path)
    r.UpdateInformation()
    sel = r.GetPointDataArraySelection()
    for i in range(sel.GetNumberOfArrays()):
        name = sel.GetArrayName(i)
        if name in arrays:
            sel.EnableArray(name)
        else:
            sel.DisableArray(name)
    r.Update()
    return r.GetOutput()


def _field_time(path):
    try:
        g = _reader(path, ())
    except Exception:
        return None
    fd = g.GetFieldData()
    for name in ("TIME", "TimeValue", "time"):
        a = fd.GetArray(name)
        if a is not None and a.GetNumberOfTuples() > 0:
            return float(a.GetValue(0))
    return None


def read_points(path, arrays):
    """Points (n, 3) and the requested point arrays of an ASPECT output file."""
    from vtk.util.numpy_support import vtk_to_numpy

    g = _reader(path, arrays)
    if g.GetNumberOfPoints() == 0:
        raise ValueError("%s has no points" % path)
    xyz = vtk_to_numpy(g.GetPoints().GetData()).astype(np.float64)
    data = {}
    pd = g.GetPointData()
    for name in arrays:
        a = pd.GetArray(name)
        if a is None:
            have = [pd.GetArrayName(i) for i in range(pd.GetNumberOfArrays())]
            raise KeyError("%s: no point array %r (enabled arrays: %s)" % (path, name, have))
        data[name] = vtk_to_numpy(a).astype(np.float64)
    return xyz, data


# --------------------------------------------------------------------------
# Top surface
# --------------------------------------------------------------------------
def surface_points(xyz, geometry, band=0.05, tol=1.0e-5):
    """
    Indices of the top-surface points of a volume output, one per column.

    :arg xyz: (n, 3) points (duplicates across ``.pvtu`` pieces allowed).
    :arg geometry: ``"box2d"``, ``"box3d"`` or ``"sphere"``.
    :arg band: keep only points within ``band`` x (height range) of the top,
        before choosing the highest point of each column.
    :arg tol: two points are in the same column when their horizontal
        positions (unit directions on a sphere) differ by less than ``tol`` x
        the horizontal extent (x 1 on the unit sphere).
    """
    from scipy.spatial import cKDTree

    if geometry == "sphere":
        r = np.linalg.norm(xyz, axis=1)
        horiz = xyz / r[:, None]
        h = r
        scale = 1.0
    elif geometry == "box3d":
        horiz, h = xyz[:, :2], xyz[:, 2]
        scale = float(np.ptp(horiz, axis=0).max())
    else:
        horiz, h = xyz[:, :1], xyz[:, 1]
        scale = float(np.ptp(horiz))
    top = h.max()
    cand = np.where(h >= top - band * max(np.ptp(h), 1.0e-30))[0]
    tree = cKDTree(horiz[cand])
    pairs = tree.query_pairs(tol * scale, output_type="ndarray")
    below = np.zeros(len(cand), dtype=bool)
    if len(pairs):
        a, b = pairs[:, 0], pairs[:, 1]
        ha, hb = h[cand[a]], h[cand[b]]
        # the lower point of a pair is not the surface; of two equal heights
        # (the same point in two .pvtu pieces) keep the first
        below[a[ha < hb]] = True
        below[b[hb < ha]] = True
        eq = ha == hb
        below[np.maximum(a[eq], b[eq])] = True
    return cand[~below]


# --------------------------------------------------------------------------
# Interpolation onto the goSPL vertices
# --------------------------------------------------------------------------
class _Interp:
    """Linear interpolation weights from surface points to goSPL vertices,
    built once per ASPECT surface and applied to every field."""

    def __init__(self, src, dst, geometry, outside="nearest"):
        self.n = len(dst)
        self.outside = outside
        if geometry == "box2d":
            self._init_1d(src[:, 0], dst)
        elif geometry == "box3d":
            self._init_2d(src, dst)
        else:
            self._init_sphere(src, dst)

    def _init_1d(self, x, xq):
        order = np.argsort(x)
        xs = x[order]
        j = np.clip(np.searchsorted(xs, xq), 1, len(xs) - 1)
        w = (xq - xs[j - 1]) / np.where(xs[j] > xs[j - 1], xs[j] - xs[j - 1], 1.0)
        inside = (xq >= xs[0]) & (xq <= xs[-1])
        w = np.clip(w, 0.0, 1.0)
        self.idx = np.stack([order[j - 1], order[j]], axis=1)
        self.w = np.stack([1.0 - w, w], axis=1)
        self.inside = inside

    def _init_2d(self, p, q):
        from scipy.spatial import Delaunay, cKDTree

        tri = Delaunay(p)
        s = tri.find_simplex(q)
        inside = s >= 0
        T = tri.transform[np.where(inside, s, 0)]
        b = np.einsum("nij,nj->ni", T[:, :2], q - T[:, 2])
        w = np.column_stack([b, 1.0 - b.sum(axis=1)])
        self.idx = tri.simplices[np.where(inside, s, 0)]
        self.w = w
        self._nearest(p, q, inside, cKDTree)

    def _init_sphere(self, p, q, k=12):
        from scipy.spatial import ConvexHull, cKDTree

        hull = ConvexHull(p)
        simp = hull.simplices
        # a chunk's hull closes the surface with long facets across it: drop them
        e = np.max([np.linalg.norm(p[simp[:, i]] - p[simp[:, (i + 1) % 3]], axis=1)
                    for i in range(3)], axis=0)
        simp = simp[e <= 5.0 * np.median(e)]
        M = np.transpose(p[simp], (0, 2, 1))           # columns = triangle vertices
        Minv = np.linalg.inv(M)
        cen = p[simp].mean(axis=1)
        cen /= np.linalg.norm(cen, axis=1)[:, None]
        _, cand = cKDTree(cen).query(q, k=min(k, len(simp)))
        cand = np.atleast_2d(cand)
        if cand.shape[0] != len(q):
            cand = cand.T
        found = np.full(len(q), -1)
        w = np.zeros((len(q), 3))
        for j in range(cand.shape[1]):
            todo = found < 0
            if not todo.any():
                break
            c = cand[todo, j]
            lam = np.einsum("nij,nj->ni", Minv[c], q[todo])
            ok = (lam >= -1.0e-9).all(axis=1) & (lam.sum(axis=1) > 0)
            ids = np.where(todo)[0][ok]
            found[ids] = c[ok]
            w[ids] = lam[ok] / lam[ok].sum(axis=1)[:, None]
        inside = found >= 0
        self.idx = simp[np.where(inside, found, 0)]
        self.w = w
        self._nearest(p, q, inside, cKDTree)

    def _nearest(self, p, q, inside, cKDTree):
        self.inside = inside
        if (~inside).any():
            nn = cKDTree(p).query(q[~inside])[1]
            self.idx[~inside] = nn[:, None]
            self.w[~inside] = 0.0
            self.w[~inside, 0] = 1.0

    def __call__(self, f):
        f = np.asarray(f)
        out = np.einsum("nk,nk...->n...", self.w, f[self.idx])
        if self.outside == "zero":
            out[~self.inside] = 0.0
        return out


# --------------------------------------------------------------------------
# Conversion
# --------------------------------------------------------------------------
def _geometry(xyz_aspect, gospl_v, choice):
    if choice != "auto":
        return choice
    flat = gospl_v.shape[1] == 2 or np.ptp(gospl_v[:, 2]) == 0.0
    if not flat:
        return "sphere"
    return "box2d" if np.ptp(xyz_aspect[:, 2]) == 0.0 else "box3d"


def surface_state(path, geometry, gospl_v, args, fields):
    """Velocity (and height, extra fields) of the ASPECT surface on the goSPL
    vertices at one output time."""
    names = [args.velocity_name] + [f for f in fields if f != args.velocity_name]
    xyz, data = read_points(path, names)
    geom = _geometry(xyz, gospl_v, geometry)
    if args.surface == "all":
        idx = np.unique(np.round(xyz, 6), axis=0, return_index=True)[1]
    else:
        idx = surface_points(xyz, geom, band=args.surface_band, tol=args.column_tol)
    s = xyz[idx]
    vel = data[args.velocity_name][idx]
    if vel.ndim == 1:
        raise ValueError("%r is not a vector field" % args.velocity_name)
    if args.seconds:
        vel = vel * YEAR

    if geom == "sphere":
        rs = np.linalg.norm(s, axis=1)
        Ra = float(np.median(rs))
        Rg = float(np.median(np.linalg.norm(gospl_v, axis=1)))
        q = gospl_v / np.linalg.norm(gospl_v, axis=1)[:, None]
        it = _Interp(s / rs[:, None], q, geom, args.outside)
        v = it(vel[:, :3])
        vr = np.einsum("ij,ij->i", v, q)
        vh = v - vr[:, None] * q
        if not args.keep_speed:
            vh *= Rg / Ra
        height = it(rs)
    elif geom == "box3d":
        p = s[:, :2]
        qx = gospl_v[:, :2] + np.asarray(args.xy_offset)
        it = _Interp(p, qx, geom, args.outside)
        v = it(vel[:, :3])
        vh = np.column_stack([v[:, 0], v[:, 1], np.zeros(len(v))])
        vr = v[:, 2]
        height = it(s[:, 2])
    else:
        ax = 0 if args.profile_axis == "x" else 1
        qx = gospl_v[:, ax] + args.xy_offset[ax]
        it = _Interp(s[:, :1], qx, geom, args.outside)
        v = it(vel[:, :2])
        vh = np.zeros((len(v), 3))
        vh[:, ax] = v[:, 0]
        vr = v[:, 1]
        height = it(s[:, 1])
    extra = {f: it(data[f][idx]) for f in fields if f != args.velocity_name}
    return {"geom": geom, "vh": vh, "vr": vr, "height": height, "extra": extra,
            "nsurf": len(idx), "outside": int((~it.inside).sum())}


def convert(args):
    m = np.load(args.mesh)
    gv = np.asarray(m[args.vkey], dtype=np.float64)
    coll = read_collection(args.aspect)
    if args.seconds:
        coll = [(t / YEAR, f) for t, f in coll]
    coll = coll[::args.every] if args.every > 1 else coll
    if args.tmin is not None:
        coll = [c for c in coll if c[0] >= args.tmin]
    if args.tmax is not None:
        coll = [c for c in coll if c[0] <= args.tmax]
    if len(coll) < 2:
        raise SystemExit("need at least two ASPECT outputs (got %d)" % len(coll))
    fields = []
    if args.uplift == "field-rate":
        if not args.uplift_field:
            raise SystemExit("--uplift field-rate needs --uplift-field")
        fields.append(args.uplift_field)

    os.makedirs(args.outdir, exist_ok=True)
    states = []
    for t, f in coll:
        st = surface_state(f, args.geometry, gv, args, fields)
        states.append(st)
        print("t = %.6g yr: %s, %d surface points, %d goSPL vertices outside (%s)"
              % (t, os.path.basename(f), st["nsurf"], st["outside"], args.outside), flush=True)
    geom = states[0]["geom"]

    events = []
    for i in range(len(coll) - 1):
        t0, t1 = coll[i][0], coll[i + 1][0]
        dt = t1 - t0
        a, b = states[i], states[i + 1]
        if args.velocity_at == "start":
            vh, vr = a["vh"], a["vr"]
        else:
            vh, vr = 0.5 * (a["vh"] + b["vh"]), 0.5 * (a["vr"] + b["vr"])
        if args.uplift == "surface-rate":
            up = (b["height"] - a["height"]) / dt
        elif args.uplift == "field-rate":
            up = (b["extra"][args.uplift_field] - a["extra"][args.uplift_field]) / dt
        else:
            up = vr
        name = os.path.join(args.outdir, "tec_%05d" % i)
        out = {}
        if not args.no_horizontal:
            out["h"] = vh
        if not args.no_vertical:
            out["t"] = up
        np.savez_compressed(name, **out)
        events.append((t0 + args.time_offset, t1 + args.time_offset, name))
        print("event %d: %.6g -> %.6g yr, max |v_h| %.3g m/yr, uplift %.3g .. %.3g m/yr"
              % (i, t0 + args.time_offset, t1 + args.time_offset,
                 np.linalg.norm(vh, axis=1).max(), up.min(), up.max()), flush=True)

    with open(os.path.join(args.outdir, "tectonics.yml"), "w") as f:
        f.write("# from %s (ASPECT, %s geometry) by scripts/aspect_to_gospl.py\n"
                % (", ".join(args.aspect), geom))
        if not args.no_horizontal:
            f.write("# hdisp needs domain: advect (%s)\n"
                    % ("interp with interp_remap" if geom == "sphere"
                       else "upwind, iioe1, iioe2, or interp with interp_remap"))
        f.write("tectonics:\n")
        for t0, t1, name in events:
            f.write("  - start: %r\n    end: %r\n" % (float(t0), float(t1)))
            if not args.no_horizontal:
                f.write("    hdisp: ['%s', 'h']\n" % name)
            if not args.no_vertical:
                f.write("    upsub: ['%s', 't']\n" % name)
    print("wrote %d events and %s" % (len(events), os.path.join(args.outdir, "tectonics.yml")))
    return events


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter,
                                epilog="See the module docstring for the geometries and units.")
    p.add_argument("--aspect", nargs="+", required=True,
                   help="ASPECT solution.pvd, or .pvtu/.vtu files")
    p.add_argument("--mesh", required=True, help="goSPL mesh .npz")
    p.add_argument("--vkey", default="v", help="vertex key of --mesh (default v)")
    p.add_argument("--outdir", required=True, help="folder for tec_<i>.npz and tectonics.yml")
    p.add_argument("--geometry", choices=["auto", "box2d", "box3d", "sphere"], default="auto")
    p.add_argument("--velocity-name", default="velocity", help="ASPECT velocity array (default velocity)")
    p.add_argument("--velocity-at", choices=["mean", "start"], default="mean",
                   help="velocity of an interval: mean of its two outputs (default) or the first")
    p.add_argument("--uplift", choices=["velocity", "surface-rate", "field-rate"], default="velocity",
                   help="vertical rate: surface velocity (default), rate of change of the "
                        "surface height (free surface), or of --uplift-field")
    p.add_argument("--uplift-field", default=None, help="surface field for --uplift field-rate")
    p.add_argument("--no-horizontal", action="store_true", help="write upsub only")
    p.add_argument("--no-vertical", action="store_true", help="write hdisp only")
    p.add_argument("--seconds", action="store_true",
                   help="ASPECT output in seconds and m/s (not years)")
    p.add_argument("--time-offset", type=float, default=0.0,
                   help="goSPL time = ASPECT time + offset (years); a negative value needs '=': --time-offset=-50e6")
    p.add_argument("--every", type=int, default=1, help="use every N-th ASPECT output")
    p.add_argument("--tmin", type=float, default=None, help="first ASPECT time used (years)")
    p.add_argument("--tmax", type=float, default=None, help="last ASPECT time used (years)")
    p.add_argument("--xy-offset", type=float, nargs=2, default=[0.0, 0.0],
                   help="box: ASPECT x, y = goSPL x, y + offset (m)")
    p.add_argument("--profile-axis", choices=["x", "y"], default="x",
                   help="2-D box: goSPL axis along the ASPECT profile")
    p.add_argument("--keep-speed", action="store_true",
                   help="sphere: keep the linear speed instead of the angular velocity")
    p.add_argument("--surface", choices=["top", "all"], default="top",
                   help="top: find the top surface in a volume output (default); "
                        "all: the files hold the surface only")
    p.add_argument("--surface-band", type=float, default=0.05,
                   help="search the surface within this fraction of the height range")
    p.add_argument("--column-tol", type=float, default=1.0e-5,
                   help="same-column tolerance, relative to the horizontal extent")
    p.add_argument("--outside", choices=["nearest", "zero"], default="nearest",
                   help="goSPL vertices outside the ASPECT surface")
    args = p.parse_args(argv)
    if args.no_horizontal and args.no_vertical:
        p.error("--no-horizontal and --no-vertical leave nothing to write")
    convert(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
