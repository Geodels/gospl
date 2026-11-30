"""
Sediment provenance / source-to-sink attribution from goSPL output.

Standalone post-processor (Approach A in ``docs/DESIGN_PROVENANCE.md``): given a
per-vertex **source class** (from user source-rock polygons) and a goSPL run, it
tracks the eroded material down the per-step flow network and accumulates, in
each sink, the deposited volume attributable to each source rock type — per
basin and per pixel (mesh node) — plus the mean transport distance and an
optional copper-fertility layer.

The core (:class:`ProvenanceTracker`) is pure NumPy and operates on arrays, so it
runs without GIS / HDF5 dependencies; the optional I/O helpers
(:func:`classes_from_shapefile`, :func:`tracker_from_gospl`) import ``geopandas``
/ ``h5py`` lazily.

Method (deterministic continuum of particle tracking, mass-conserving per step):
for each output step the net ``erodep`` change gives the eroded volume (sources)
and deposited volume (sinks); the eroded material — recycled from the local
deposited pile, plus fresh bedrock of the node's source class — is routed
downstream and laid down where the model deposits, carrying its provenance and
travelled distance. Routing is **multiple-flow-direction** by default (flux
splits across all lower neighbours by slope, so a source can feed several
basins), with single steepest descent available (``routing='sfd'``).

Caveats (see the design doc): it sees the **net** erodep per *output* step (not
the compute dt), re-derives the routing from the saved elevation, and is a
reconstruction — exact volumes need the in-model tracer (Approach B). Provenance
is not prospectivity: the Cu layer is a fertility-weighted detritus proxy,
upstream of the ore-forming process.

Inputs (all per-vertex arrays are in the **global input-mesh** ordering — the
``npdata`` mesh ``v``; build per-vertex labels with
:func:`classes_from_shapefile` and reassemble model fields with
:class:`GosplOutput`):

==================  ========  ========  ===================================================
input               shape     required  meaning / how to obtain
==================  ========  ========  ===================================================
``coords``          (N, 2|3)  yes       global mesh vertex coordinates (mesh ``v``)
``cells``           (M, 3)    yes*      triangular cells (mesh ``c``); *or* pass ``neighbours``
``source_class``    (N,)      yes       integer source-rock class per vertex, in
                                        ``[0, n_classes)`` — point-in-polygon of the source
                                        shapefiles (assign an "other"/background class to
                                        vertices outside every polygon; do **not** use -1)
``n_classes``       scalar    yes       number of source classes
``erodep``/``elev`` (N,)      yes       per step, fed to :meth:`step` (from ``GosplOutput``)
``area``            (N,)      no        Voronoi cell area (m²); defaults to 1. Provide it for
                                        correct volumes on irregular meshes (ratios/%, which
                                        are area-independent, are unaffected)
``basin_id``        (N,)      no        sink-basin label per vertex, ``-1`` = not in a sink.
                                        **Optional** — needed *only* for the per-basin %
                                        roll-up (:meth:`basin_percentages`); per-pixel
                                        provenance is produced everywhere regardless
``cu_weight``       (C,)      no        copper fertility per source class; needed only for
                                        :meth:`cu_fraction`
==================  ========  ========  ===================================================
"""

import numpy as np


def build_neighbours(cells, npoints):
    """
    Build the vertex adjacency (CSR ``indptr``/``indices``) from triangular mesh
    cells — the undirected edge graph used for steepest-descent routing.

    :arg cells: (ntri, 3) integer vertex indices.
    :arg npoints: number of vertices.
    :return: (indptr, indices) CSR adjacency arrays.
    """
    cells = np.asarray(cells)
    e = np.vstack(
        [cells[:, [0, 1]], cells[:, [1, 2]], cells[:, [2, 0]]]
    )
    e = np.vstack([e, e[:, ::-1]])                       # undirected
    e = np.unique(e, axis=0)
    counts = np.bincount(e[:, 0], minlength=npoints)
    indptr = np.zeros(npoints + 1, dtype=np.int64)
    indptr[1:] = np.cumsum(counts)
    indices = e[:, 1].astype(np.int64)                   # e sorted by col 0 via unique
    return indptr, indices


def steepest_receivers(elev, indptr, indices):
    """
    Single-flow-direction (SFD) receivers: each node points to its lowest
    neighbour strictly below it, or to itself (a sink / outlet) if none is lower.

    :return: integer receiver array (length npoints).
    """
    n = len(elev)
    rcv = np.arange(n, dtype=np.int64)
    for i in range(n):
        lo = elev[i]
        best = i
        for k in range(indptr[i], indptr[i + 1]):
            j = indices[k]
            if elev[j] < lo:
                lo = elev[j]
                best = j
        rcv[i] = best
    return rcv


def downhill_edges(elev, coords, indptr, indices, routing="mfd", exponent=1.0):
    """
    Build the weighted downhill-flow graph as CSR edges
    ``(e_indptr, e_idx, e_weight, e_seg)``: for each node, the receivers it
    routes to, the fraction of its flux each takes, and the edge length.

    - ``routing='sfd'``: a single edge to the steepest-descent neighbour
      (weight 1); empty for sinks/outlets.
    - ``routing='mfd'``: an edge to **every** lower neighbour, weight
      :math:`\\propto \\text{slope}^{exponent}` and normalised to sum to one
      (multiple-flow-direction, as goSPL routes water/sediment). ``exponent``
      is the flow-partition exponent (1 ≈ uniform-to-slope spreading).
    """
    n = len(elev)
    elev = np.asarray(elev, dtype=np.float64)
    coords = np.asarray(coords, dtype=np.float64)
    # All adjacency edges as (src -> dst), vectorised (indices is CSR-grouped by
    # source, so `src` is the run-length expansion of the node ids).
    src = np.repeat(np.arange(n), np.diff(indptr))
    dst = indices
    dz = elev[src] - elev[dst]
    down = dz > 0.0                                    # keep downhill edges only
    src, dst, dz = src[down], dst[down], dz[down]
    seg = np.linalg.norm(coords[dst] - coords[src], axis=1)
    slope = np.divide(dz, seg, out=dz.copy(), where=seg > 0.0)
    w = slope ** exponent

    if routing == "sfd":
        # One edge per source: the steepest. Edges are grouped by source; pick
        # the max-slope edge in each group.
        order = np.lexsort((-slope, src))
        s_o = src[order]
        first = np.empty(len(s_o), dtype=bool)
        first[0] = True if len(s_o) else False
        first[1:] = s_o[1:] != s_o[:-1]
        keep = order[first]
        e_src, e_idx, e_seg = src[keep], dst[keep], seg[keep]
        e_w = np.ones(len(keep))
    else:
        # MFD: normalise weights per source to sum to one.
        wsum = np.bincount(src, weights=w, minlength=n)
        e_src, e_idx, e_seg = src, dst, seg
        e_w = w / wsum[src]

    # CSR indptr from per-source edge counts (edges stay grouped by source).
    counts = np.bincount(e_src, minlength=n)
    e_indptr = np.zeros(n + 1, dtype=np.int64)
    e_indptr[1:] = np.cumsum(counts)
    return (
        e_indptr,
        np.asarray(e_idx, dtype=np.int64),
        np.asarray(e_w, dtype=np.float64),
        np.asarray(e_seg, dtype=np.float64),
    )


def _sweep_impl(order, e_indptr, e_idx, e_w, e_seg, eroded, D):
    """
    Topological routing/deposition sweep (high → low): route the per-class
    eroded flux downstream, depositing the model's volume ``D`` at each node with
    the passing composition, and accumulate travel distance. Pure-arithmetic and
    Numba-``njit``-compatible (no Python objects), so the same source serves as
    both the reference and the compiled fast path. Returns the per-step
    increments ``(dep, dep_dist, dep_vol, exported)``.
    """
    n, nc = eroded.shape
    flux = eroded.copy()
    flux_dist = np.zeros(n)
    dep = np.zeros((n, nc))
    dep_dist = np.zeros(n)
    dep_vol = np.zeros(n)
    exported = np.zeros(nc)
    for idx in range(n):
        i = order[idx]
        tot = 0.0
        for c in range(nc):
            tot += flux[i, c]
        if tot <= 0.0:
            continue
        d = D[i] if D[i] < tot else tot                 # deposit min(D, flux)
        if d > 0.0:
            mean_here = flux_dist[i] / tot
            for c in range(nc):
                inc = flux[i, c] / tot * d
                dep[i, c] += inc
                flux[i, c] -= inc
            dep_dist[i] += mean_here * d
            dep_vol[i] += d
            flux_dist[i] -= mean_here * d
            tot -= d
        a = e_indptr[i]
        b = e_indptr[i + 1]
        if a == b:                                      # outlet / sink: export
            for c in range(nc):
                exported[c] += flux[i, c]
            continue
        fd_i = flux_dist[i]
        for k in range(a, b):
            j = e_idx[k]
            w = e_w[k]
            for c in range(nc):
                flux[j, c] += w * flux[i, c]
            flux_dist[j] += w * (fd_i + tot * e_seg[k])
        for c in range(nc):
            flux[i, c] = 0.0
        flux_dist[i] = 0.0
    return dep, dep_dist, dep_vol, exported


def _get_sweep(method):
    """Resolve the sweep kernel: Numba-compiled when available/requested, else
    the pure-Python reference."""
    if method == "python":
        return _sweep_impl
    try:
        import numba
    except ImportError:
        if method == "numba":
            raise ImportError("method='numba' needs numba (`pip install numba`)")
        return _sweep_impl                              # 'auto' fallback
    if not hasattr(_get_sweep, "_njit"):
        _get_sweep._njit = numba.njit(cache=True)(_sweep_impl)
    return _get_sweep._njit


class ProvenanceTracker:
    """
    Accumulate source-to-sink sediment provenance over a goSPL run.

    Feed cumulative ``erodep`` snapshots in time order with :meth:`step`; read
    the attribution with :meth:`basin_percentages`, :meth:`pixel_fractions`,
    :meth:`mean_distance` and :meth:`cu_fraction`.
    """

    def __init__(
        self,
        coords,
        source_class,
        n_classes,
        area=None,
        cells=None,
        neighbours=None,
        basin_id=None,
        cu_weight=None,
        routing="mfd",
        flow_exp=1.0,
        method="auto",
    ):
        """
        **Required**

        :arg coords: (npoints, 2|3) global-mesh vertex coordinates (mesh ``v``);
            used for travel distance and to define the vertex ordering all the
            other per-vertex arrays must follow.
        :arg source_class: (npoints,) integer source-rock class per vertex, each
            value in ``[0, n_classes)``. Obtain by point-in-polygon of the source
            shapefiles (:func:`classes_from_shapefile`); give vertices outside
            every polygon a dedicated "other"/background class — **not** -1.
        :arg n_classes: number of source classes.

        **One of** ``cells`` / ``neighbours`` (the routing connectivity)

        :arg cells: (ntri, 3) triangular mesh cells (mesh ``c``) — adjacency is
            built from these.
        :arg neighbours: pre-built ``(indptr, indices)`` CSR adjacency (instead
            of ``cells``).

        **Optional**

        :arg area: (npoints,) Voronoi cell area (m²); defaults to 1 (volume ==
            thickness). Provide it for correct volumes on irregular meshes;
            percentages/ratios are area-independent and unaffected.
        :arg basin_id: (npoints,) sink-basin label per vertex, ``-1`` = not in a
            sink basin. **Optional** — needed *only* for :meth:`basin_percentages`
            (the per-basin roll-up). Per-pixel provenance (:meth:`pixel_fractions`)
            is produced at every depositing node regardless.
        :arg cu_weight: (n_classes,) copper fertility per source class; needed
            only for :meth:`cu_fraction`.
        :arg routing: ``'mfd'`` (default, multiple-flow-direction — flux splits
            across all lower neighbours by slope, so a source can feed several
            basins) or ``'sfd'`` (single steepest descent).
        :arg flow_exp: MFD flow-partition exponent (slope power for the weights).
        :arg method: routing-sweep backend — ``'auto'`` (default: the
            Numba-compiled sweep when ``numba`` is installed, else pure Python),
            ``'numba'`` (require Numba), or ``'python'`` (reference). All give
            **identical** results (same topological sweep, including the
            ``min(D, flux)`` deposition cap). ``numba`` removes the Python
            per-node loop — the dominant cost on large meshes — for a
            several-fold (and growing with N) per-step speedup; the vectorised
            edge build / erosion is shared, so the overall gain is modest on
            small meshes. (A sparse transport-with-loss solve was evaluated and
            rejected — slower at realistic sizes due to LU fill-in, and only
            exact when no node is sediment-undersupplied; see
            ``docs/DESIGN_PROVENANCE.md``.)
        """
        self.coords = np.asarray(coords, dtype=np.float64)
        self.npoints = self.coords.shape[0]
        self.source_class = np.asarray(source_class, dtype=np.int64)
        self.n_classes = int(n_classes)
        if self.source_class.shape != (self.npoints,):
            raise ValueError(
                "source_class must have one value per vertex (%d), got %s"
                % (self.npoints, self.source_class.shape)
            )
        if self.source_class.min() < 0 or self.source_class.max() >= self.n_classes:
            raise ValueError(
                "source_class values must lie in [0, n_classes); assign a "
                "background/'other' class to vertices outside every source "
                "polygon (do not use -1)."
            )
        self.area = (
            np.ones(self.npoints) if area is None else np.asarray(area, dtype=np.float64)
        )
        if neighbours is not None:
            self.indptr, self.indices = neighbours
        elif cells is not None:
            self.indptr, self.indices = build_neighbours(cells, self.npoints)
        else:
            raise ValueError("provide either `cells` or `neighbours`")
        self.basin_id = None if basin_id is None else np.asarray(basin_id, dtype=np.int64)
        self.cu_weight = None if cu_weight is None else np.asarray(cu_weight, dtype=np.float64)
        if routing not in ("mfd", "sfd"):
            raise ValueError("routing must be 'mfd' or 'sfd'")
        if method not in ("auto", "numba", "python"):
            raise ValueError("method must be 'auto', 'numba' or 'python'")
        self.routing = routing
        self.flow_exp = float(flow_exp)
        self.method = method
        self._sweep = _get_sweep(method)

        # State.
        self.pile = np.zeros((self.npoints, self.n_classes))     # stored deposit comp.
        self.dep = np.zeros((self.npoints, self.n_classes))      # cumulative deposited
        self._dep_dist = np.zeros(self.npoints)                  # Σ dist·vol deposited
        self._dep_vol = np.zeros(self.npoints)                   # Σ vol deposited
        self.exported = np.zeros(self.n_classes)                 # left via outlets
        # Results of the last step (for per-step outputs and budgets): fresh
        # bedrock eroded per class, deposit per node and class, export per class.
        self.step_bedrock = np.zeros(self.n_classes)
        self.step_dep = np.zeros((self.npoints, self.n_classes))
        self.step_exported = np.zeros(self.n_classes)
        self._erodep_prev = None

    def step(self, elev, erodep):
        """
        Process one output step.

        :arg elev: (npoints,) surface elevation at this step (filled elevation
            preferred — ``fillFA``'s surface — so routing has no spurious pits).
        :arg erodep: (npoints,) cumulative erosion-deposition at this step.

        Fresh bedrock eroded during the step takes the class in
        ``self.source_class`` at the time of the call, so a geological map that
        changes through time is followed by setting ``source_class`` before each
        step (one tracker for the whole run: the deposits keep their classes).
        The step's results are kept in ``step_bedrock`` (fresh bedrock eroded
        per class), ``step_dep`` (deposit per node and class) and
        ``step_exported`` (per class), in volume units (m3 with ``area``).
        """
        erodep = np.asarray(erodep, dtype=np.float64)
        if self._erodep_prev is None:
            self._erodep_prev = erodep.copy()
            self.step_bedrock[:] = 0.0
            self.step_dep[:] = 0.0
            self.step_exported[:] = 0.0
            return
        vol = (erodep - self._erodep_prev) * self.area          # +dep / -ero (m^3)
        self._erodep_prev = erodep.copy()

        # 1. Erosion sources: recycle the local pile first, then fresh bedrock.
        E = np.maximum(-vol, 0.0)
        pile_tot = self.pile.sum(axis=1)
        take = np.minimum(E, pile_tot)
        rfrac = np.divide(take, pile_tot, out=np.zeros_like(take), where=pile_tot > 0)
        recycled = self.pile * rfrac[:, None]
        self.pile -= recycled
        eroded = recycled
        bed = E - take
        np.add.at(eroded, (np.arange(self.npoints), self.source_class), bed)
        self.step_bedrock = np.bincount(self.source_class, weights=bed,
                                        minlength=self.n_classes).astype(np.float64)

        # 2. Route downstream and 3. deposit where the model does.
        elev = np.asarray(elev, dtype=np.float64)
        e_indptr, e_idx, e_w, e_seg = downhill_edges(
            elev, self.coords, self.indptr, self.indices, self.routing, self.flow_exp
        )
        D = np.maximum(vol, 0.0)                                 # deposition (m^3)
        order = np.argsort(elev)[::-1].astype(np.int64)          # high -> low
        dep_inc, dist_inc, vol_inc, exp_inc = self._sweep(
            order, e_indptr, e_idx, e_w, e_seg, eroded, D
        )
        self.dep += dep_inc
        self.pile += dep_inc                                     # deposited -> local pile
        self._dep_dist += dist_inc
        self._dep_vol += vol_inc
        self.exported += exp_inc
        self.step_dep = dep_inc
        self.step_exported = np.asarray(exp_inc, dtype=np.float64).copy()

    # ----- results -----

    def pixel_fractions(self):
        """Per-node deposited provenance fractions (npoints, n_classes); rows
        that received no deposit are all-zero."""
        tot = self.dep.sum(axis=1, keepdims=True)
        return np.divide(self.dep, tot, out=np.zeros_like(self.dep), where=tot > 0)

    def mean_distance(self):
        """Per-node flux-weighted mean source->deposition transport distance."""
        return np.divide(
            self._dep_dist, self._dep_vol,
            out=np.full(self.npoints, np.nan), where=self._dep_vol > 0,
        )

    def basin_percentages(self):
        """
        Dict ``{basin_id: array(n_classes)}`` of the % contribution of each
        source class to each sink basin. Requires ``basin_id``.
        """
        if self.basin_id is None:
            raise ValueError("basin_id was not provided")
        out = {}
        for b in np.unique(self.basin_id):
            if b < 0:
                continue
            v = self.dep[self.basin_id == b].sum(axis=0)
            s = v.sum()
            out[int(b)] = (100.0 * v / s) if s > 0 else np.zeros(self.n_classes)
        return out

    def cu_fraction(self):
        """Per-node Cu-sourced fraction of the deposit (needs ``cu_weight``)."""
        if self.cu_weight is None:
            raise ValueError("cu_weight was not provided")
        tot = self.dep.sum(axis=1)
        cu = self.dep @ self.cu_weight
        return np.divide(cu, tot, out=np.zeros_like(cu), where=tot > 0)


# --------------------------------------------------------------------------- #
# Optional I/O (lazy GIS / HDF5 imports)
# --------------------------------------------------------------------------- #

def classes_from_shapefile(
    coords, shapefile, attribute, background="other", crs=None
):
    """
    Assign each vertex an integer class by point-in-polygon against a source-rock
    (or sink-basin) polygon shapefile. The result is directly usable as the
    tracker's ``source_class``: every vertex gets a class in ``[0, n_classes)``,
    with vertices outside every polygon assigned a **background class** (so there
    are no ``-1`` sentinels). Lazily imports ``geopandas``/``shapely``.

    :arg coords: (npoints, 2|3) vertex coordinates in the shapefile's CRS
        (only the first two columns are used).
    :arg shapefile: path to a polygon shapefile.
    :arg attribute: polygon attribute holding the class label.
    :arg background: label for vertices outside every polygon (appended as its
        own class). Set to ``None`` to instead return ``-1`` for those vertices
        (e.g. when building a ``basin_id``, where -1 means "not a sink").
    :arg crs: optional CRS to reproject the polygons to before testing.
    :return: ``(class_array, {label: int} mapping)``. For ``source_class`` use
        the array as-is; for ``basin_id`` pass ``background=None``.
    """
    try:
        import geopandas as gpd
        from shapely.geometry import Point
    except ImportError as exc:  # pragma: no cover - optional dependency
        raise ImportError(
            "classes_from_shapefile needs geopandas + shapely "
            "(`pip install geopandas`)"
        ) from exc

    gdf = gpd.read_file(shapefile)
    if crs is not None:
        gdf = gdf.to_crs(crs)
    pts = gpd.GeoDataFrame(
        geometry=[Point(xy) for xy in coords[:, :2]], crs=gdf.crs
    )
    joined = gpd.sjoin(pts, gdf[[attribute, "geometry"]], how="left", predicate="within")
    joined = joined[~joined.index.duplicated(keep="first")]
    labels = joined[attribute].to_numpy()
    uniq = [u for u in np.unique(labels[~_isnull(labels)])]
    mapping = {u: i for i, u in enumerate(uniq)}
    out = np.full(len(coords), -1, dtype=np.int64)
    for i, lab in enumerate(labels):
        if not _isnull(lab):
            out[i] = mapping[lab]
    if background is not None and (out < 0).any():
        bg = len(mapping)
        mapping[background] = bg
        out[out < 0] = bg
    return out, mapping


def vertex_area(coords, cells):
    """
    Area attached to each vertex: one third of the area of the triangles around
    it (m2 for a mesh in metres). Used as the tracker's ``area`` so volumes and
    per-basin totals are in m3.

    :arg coords: (npoints, 2|3) vertex coordinates.
    :arg cells: (ntri, 3) triangles.
    """
    xyz = np.asarray(coords, dtype=np.float64)
    if xyz.shape[1] == 2:
        xyz = np.column_stack([xyz, np.zeros(len(xyz))])
    cells = np.asarray(cells, dtype=np.int64)
    a = 0.5 * np.linalg.norm(np.cross(xyz[cells[:, 1]] - xyz[cells[:, 0]],
                                      xyz[cells[:, 2]] - xyz[cells[:, 0]]), axis=1)
    area = np.zeros(len(xyz))
    for j in range(3):
        np.add.at(area, cells[:, j], a / 3.0)
    return area


def _is_sphere(coords):
    xyz = np.asarray(coords, dtype=np.float64)
    if xyz.shape[1] < 3 or np.allclose(xyz[:, 2], 0.0):
        return False
    r = np.linalg.norm(xyz, axis=1)
    return bool(r.std() < 1.0e-3 * r.mean())


def cell_to_vertex_classes(cell_codes, cells, npoints):
    """
    One code per vertex from one code per triangle: the most common code of
    the triangles around the vertex (ties go to the lower code; NaN codes are
    ignored, a vertex with none gets NaN).

    :arg cell_codes: (ntri,) code per triangle of ``cells``.
    :arg cells: (ntri, 3) triangles.
    :arg npoints: number of vertices.
    :return: (npoints,) float codes.
    """
    cell_codes = np.asarray(cell_codes, dtype=np.float64)
    ok = np.isfinite(cell_codes)
    codes, inv = np.unique(cell_codes[ok], return_inverse=True)
    votes = np.zeros((npoints, max(len(codes), 1)), dtype=np.int32)
    cc = np.asarray(cells)[ok]
    for j in range(3):
        np.add.at(votes, (cc[:, j], inv), 1)
    out = codes[votes.argmax(axis=1)] if len(codes) else np.full(npoints, np.nan)
    out = np.asarray(out, dtype=np.float64)
    out[votes.sum(axis=1) == 0] = np.nan
    return out


def sample_grid_codes(path, coords, var="rock", xname="lon", yname="lat",
                      nodata=None):
    """
    Codes of a regular NetCDF grid at the mesh vertices, from the NEAREST grid
    cell (rock types are categories: never interpolate them). A global mesh
    (a sphere) is sampled in longitude/latitude (degrees; a 0-360 grid is
    handled), a flat mesh with its x, y in the grid's coordinates. Needs
    ``xarray`` and a NetCDF backend.

    :arg path: NetCDF file.
    :arg coords: (npoints, 2|3) vertex coordinates (the input mesh ``v``).
    :arg var: variable holding the codes.
    :arg xname, yname: coordinate names of the grid.
    :arg nodata: code meaning "no data" (NaN values are always no data).
    :return: (npoints,) float codes, NaN for no data.
    """
    import xarray as xr

    xyz = np.asarray(coords, dtype=np.float64)
    ds = xr.open_dataset(path)
    da = ds[var].squeeze(drop=True)
    if _is_sphere(xyz):
        r = np.linalg.norm(xyz, axis=1)
        y = np.degrees(np.arcsin(np.clip(xyz[:, 2] / r, -1.0, 1.0)))
        x = np.degrees(np.arctan2(xyz[:, 1], xyz[:, 0]))
        if float(ds[xname].max()) > 180.0:
            x = np.mod(x, 360.0)
    else:
        x, y = xyz[:, 0], xyz[:, 1]
    vals = da.sel({xname: xr.DataArray(x), yname: xr.DataArray(y)},
                  method="nearest").values.astype(np.float64)
    ds.close()
    if nodata is not None:
        vals[vals == nodata] = np.nan
    return vals


def read_class_maps(files, coords, cells=None, var="rock", key="rock",
                    per_cell=False, xname="lon", yname="lat", nodata=None):
    """
    Source-class maps through time, one per file, on the mesh vertices, with
    ONE code -> class lookup for all of them, so a rock code keeps its class
    at every step. Codes are numbered in increasing order (classes
    ``0..K-2``) and vertices without data get the last class, "other".

    Each file is either a NetCDF grid (``.nc``, :func:`sample_grid_codes`,
    nearest cell), a ``.vtu`` file on the same mesh with a point-data or
    cell-data array ``var`` (cell data: :func:`cell_to_vertex_classes` with the
    file's triangles), or an ``.npz`` array ``key`` with one code per vertex,
    or per triangle of ``cells`` with ``per_cell``.

    :return: ``(maps, codes)``: a list of (npoints,) int class arrays and the
        array of codes of classes ``0..K-2`` (class ``K-1 = len(codes)`` is
        "other"), so ``n_classes = len(codes) + 1``.
    """
    npts = len(coords)
    raw = []
    for f in files:
        if str(f).endswith(".nc"):
            a = sample_grid_codes(f, coords, var=var, xname=xname, yname=yname,
                                  nodata=nodata)
        elif str(f).endswith(".vtu"):
            d = _read_vtu(f, (var,), (var,), mesh=True)
            if d[var] is not None and len(d[var]) == npts:
                a = d[var]
            elif d[var] is not None and len(d[var]) == len(d["cells"]):
                a = d[var]
                if nodata is not None:
                    a[a == nodata] = np.nan
                a = cell_to_vertex_classes(a, d["cells"], npts)
            else:
                raise ValueError("%s: no point or cell array %r on %d points"
                                 % (f, var, npts))
            if nodata is not None:
                a[a == nodata] = np.nan
        else:
            a = np.load(f)[key].astype(np.float64).ravel()
            if nodata is not None:
                a[a == nodata] = np.nan
            if per_cell:
                if cells is None or len(a) != len(cells):
                    raise ValueError("%s: one value per triangle expected" % f)
                a = cell_to_vertex_classes(a, cells, npts)
            elif len(a) != npts:
                raise ValueError("%s: %d values for %d vertices" % (f, len(a), npts))
        raw.append(a)
    codes = np.unique(np.concatenate([a[np.isfinite(a)] for a in raw]))
    other = len(codes)
    maps = []
    for a in raw:
        cl = np.full(npts, other, dtype=np.int64)
        ok = np.isfinite(a)
        cl[ok] = np.searchsorted(codes, a[ok])
        maps.append(cl)
    return maps, codes


def provenance_to_vtu(prefix, outdir, coords, cells, steps=None, names=None,
                      times=None, pvd="provenance.pvd"):
    """
    The provenance results (``<prefix>.h5``) as one ``.vtu`` file per step on
    the run's mesh, with a ``.pvd`` collection for ParaView. Point data:
    ``rock``, ``dominant``, ``step_dominant`` (classes, -1 = no deposit),
    ``distance`` and ``deposit`` (m), ``cu_fraction`` when present, and one
    array per class for the shares in the cumulative and in the step's deposit,
    ``frac_<code>`` and ``step_frac_<code>`` (``<code>`` the rock code of the
    class when the maps gave codes, the class number otherwise).

    :arg prefix: output prefix of ``gospl-provenance`` (reads ``<prefix>.h5``).
    :arg outdir: folder for the ``.vtu`` files.
    :arg coords, cells: the run's mesh (vertices in the order of the results).
    :arg steps: steps to write (default all).
    :arg names: ``{step: file name}`` (default ``provenance_<step>.vtu``).
    :arg times: ``{step: time}`` stored in the files and the ``.pvd``.
    :return: list of the files written.
    """
    import os

    import h5py

    from gospl.analyse.vtuexport import write_vtu

    os.makedirs(outdir, exist_ok=True)
    written, entries = [], []
    with h5py.File(prefix + ".h5", "r") as h:
        have = sorted(int(k[5:]) for k in h if k.startswith("step_") and k[5:].isdigit())
        steps = have if steps is None else [s for s in steps if s in have]
        codes = None
        if "class_code" in h:
            codes = [c.decode() if isinstance(c, bytes) else str(c) for c in h["class_code"][:]]
        for s in steps:
            g = h["step_%d" % s]
            K = g["fractions"].shape[1]
            lab = codes if codes is not None and len(codes) == K else [str(k) for k in range(K)]
            data = {}
            for n in ("rock", "dominant", "step_dominant", "distance", "deposit", "cu_fraction"):
                if n in g:
                    data[n] = g[n][:]
            for n, pre in (("fractions", "frac_"), ("step_fractions", "step_frac_")):
                if n in g:
                    f = g[n][:]
                    for k in range(K):
                        data[pre + lab[k].replace(" ", "_").replace("(", "").replace(")", "")] = f[:, k]
            fname = (names or {}).get(s, "provenance_%d.vtu" % s)
            t = (times or {}).get(s)
            path = os.path.join(outdir, fname)
            write_vtu(path, coords, cells, data, time=t)
            written.append(path)
            entries.append((t if t is not None else s, fname))
    if pvd:
        with open(os.path.join(outdir, pvd), "w") as f:
            f.write('<?xml version="1.0"?>\n<VTKFile type="Collection" version="0.1">\n'
                    ' <Collection>\n')
            for t, fname in entries:
                f.write('  <DataSet timestep="%.10g" file="%s"/>\n' % (t, fname))
            f.write(' </Collection>\n</VTKFile>\n')
    return written


def grid_provenance(prefix, mesh, h5dir, steps=None, spacing=None, latlim=None,
                    outdir=None, vkey="v", ckey="c", file_base="gospl"):
    """
    Regular NetCDF grids of the provenance results (``<prefix>.h5``), one file
    per step, ``<outdir>/provenance_<step>.nc``, on a longitude/latitude grid
    for a global mesh (``spacing`` in degrees) or the mesh x, y otherwise, built
    once with the ``gospl-grid`` machinery
    (:class:`gospl.analyse.gridexport.GridBuilder`). Classes (``rock``,
    ``dominant``, ``step_dominant``; -1 = no deposit) take the nearest mesh
    node; ``distance``, ``deposit`` and the per-class shares ``fractions`` /
    ``step_fractions`` (dimension ``class``) are interpolated in the
    triangles, the shares renormalised to sum to one (NaN where there is no
    deposit). Needs ``xarray`` and a NetCDF backend.

    :return: list of the files written.
    """
    import os

    import h5py
    import xarray as xr
    from scipy.spatial import cKDTree

    from gospl.analyse.gridexport import GridBuilder, _nearest_mesh_node

    outdir = outdir or (prefix + "_grids")
    os.makedirs(outdir, exist_ok=True)
    gb = GridBuilder(h5dir, mesh, vkey=vkey, ckey=ckey, spacing=spacing,
                     latlim=latlim, file_base=file_base)
    gx, gy = np.meshgrid(gb.xs, gb.ys)
    if gb.geographic:
        near = _nearest_mesh_node(gb.tree, gx, gy, R=gb.R)[0]
        xn, yn = "lon", "lat"
    else:
        near = cKDTree(np.column_stack([gb.x, gb.y])).query(
            np.column_stack([gx.ravel(), gy.ravel()]))[1]
        xn, yn = "x", "y"
    near = np.asarray(near).reshape(gx.shape)
    shape = gx.shape

    def interp(vals):
        return np.asarray(gb._raster(np.asarray(vals, dtype=np.float64))).reshape(shape)

    written = []
    with h5py.File(prefix + ".h5", "r") as h:
        have = sorted(int(k[5:]) for k in h if k.startswith("step_") and k[5:].isdigit())
        steps = have if steps is None else [s for s in steps if s in have]
        codes = h["class_code"][:].astype(str) if "class_code" in h else None
        for s in steps:
            g = h["step_%d" % s]
            K = g["fractions"].shape[1]
            dv = {}
            for name in ("rock", "dominant", "step_dominant"):
                if name in g:
                    dv[name] = ((yn, xn), g[name][:][near].astype(np.int32))
            for name, units in (("distance", "m"), ("deposit", "m")):
                if name in g:
                    dv[name] = ((yn, xn), interp(g[name][:]).astype(np.float32),
                                {"units": units})
            for name in ("fractions", "step_fractions"):
                if name not in g:
                    continue
                f = g[name][:]
                fg = np.stack([interp(f[:, k]) for k in range(K)])
                tot = fg.sum(axis=0)
                fg = np.where(tot > 1.0e-6, fg / np.where(tot > 0, tot, 1.0), np.nan)
                dv[name] = (("class", yn, xn), fg.astype(np.float32))
            coords = {xn: gb.xs, yn: gb.ys, "class": np.arange(K)}
            if codes is not None and len(codes) == K:
                coords["class_code"] = ("class", codes)
            ds = xr.Dataset(dv, coords=coords)
            ds.attrs["step"] = s
            out = os.path.join(outdir, "provenance_%d.nc" % s)
            ds.to_netcdf(out)
            written.append(out)
    return written


def _shares(dep, area, floor=1.0e-9):
    """
    Per-node shares of each class in a deposit ``dep`` (npoints, n_classes,
    volumes), for the outputs: the routing sweep leaves round-off negatives
    (about 1e-10 of a node's deposit), so negative entries are dropped, and a
    node whose deposit is thinner than ``floor`` (m, deposit / area) counts as
    no deposit (its shares would be ratios of round-off). Returns the shares
    and the mask of nodes with a deposit.
    """
    d = np.maximum(dep, 0.0)
    tot = d.sum(axis=1)
    has = tot > floor * np.asarray(area, dtype=np.float64)
    out = np.zeros_like(d)
    out[has] = d[has] / tot[has, None]
    return out, has


def _isnull(v):
    try:
        return bool(np.isnan(v))
    except (TypeError, ValueError):
        return v is None


def _read_vtu(path, point_arrays=(), cell_arrays=(), mesh=False):
    """
    Read a VTK unstructured-grid file (``.vtu``, triangles), loading only the
    requested point and cell arrays (the others are not decompressed).

    :return: dict with ``points`` and ``cells`` (when ``mesh``) and the arrays
        by name (``None`` when absent).
    """
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy

    r = vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(str(path))
    r.UpdateInformation()
    r.GetPointDataArraySelection().DisableAllArrays()
    r.GetCellDataArraySelection().DisableAllArrays()
    for n in point_arrays:
        r.GetPointDataArraySelection().EnableArray(n)
    for n in cell_arrays:
        r.GetCellDataArraySelection().EnableArray(n)
    r.Update()
    g = r.GetOutput()
    out = {}
    if mesh:
        out["points"] = vtk_to_numpy(g.GetPoints().GetData()).astype(np.float64)
        conn = vtk_to_numpy(g.GetCells().GetConnectivityArray())
        offs = vtk_to_numpy(g.GetCells().GetOffsetsArray())
        if not np.all(np.diff(offs) == 3):
            raise ValueError("%s: only triangle meshes are supported" % path)
        out["cells"] = conn.reshape(-1, 3).astype(np.int64)
    for n in point_arrays:
        a = g.GetPointData().GetArray(n)
        out[n] = None if a is None else vtk_to_numpy(a).astype(np.float64).reshape(-1)
    for n in cell_arrays:
        a = g.GetCellData().GetArray(n)
        out[n] = None if a is None else vtk_to_numpy(a).astype(np.float64).reshape(-1)
    return out


def _vtu_step(path):
    """Number in a file name, decimals included, used to order files in time
    (``250.vtu`` -> 250, ``gospl_0250.vtu`` -> 250, ``250.1.vtu`` -> 250.1);
    the last number of the name when there are several."""
    import os
    import re
    stem = os.path.basename(str(path))
    for ext in (".vtu", ".npz", ".nc", ".npy"):
        if stem.endswith(ext):
            stem = stem[: -len(ext)]
    d = re.findall(r"\d+(?:\.\d+)?", stem)
    if not d:
        raise ValueError("no number in the file name %s" % path)
    return float(d[-1])


class VtuOutput:
    """
    Reader of a goSPL run given as merged ``.vtu`` files, one per output, all
    on the same mesh (the same points in the same order): the mesh comes from
    the first file, the fields from each, and the steps are numbered from the
    file names (``250.vtu`` ... ``1000.vtu``). Only the arrays asked for are
    read; the last file read is kept, so asking for ``elev`` then ``erodep`` of
    a step reads it once.

    :arg files: the ``.vtu`` files (any order; sorted by step number).
    :arg fields: point arrays to read at each step.
    """

    def __init__(self, files, fields=("elev", "erodep")):
        files = sorted(files, key=_vtu_step)
        vals = [_vtu_step(f) for f in files]
        if len(set(vals)) != len(vals):
            raise ValueError("two .vtu files have the same number in their names")
        # whole numbers (250.vtu ... 1000.vtu) are the step ids; otherwise
        # (250.1.vtu, ...) the steps are 0, 1, ... in that order
        if all(v == int(v) for v in vals):
            self.steps = [int(v) for v in vals]
        else:
            self.steps = list(range(len(vals)))
        self.values = dict(zip(self.steps, vals))
        self.files = dict(zip(self.steps, files))
        self.fields = tuple(fields)
        first = _read_vtu(self.files[self.steps[0]], self.fields, mesh=True)
        self.coords, self.cells = first["points"], first["cells"]
        self.npoints = len(self.coords)
        self._cache = (self.steps[0], first)

    def field(self, step, name):
        """Point array ``name`` (npoints,) of the file of ``step``."""
        if self._cache[0] != step:
            names = tuple(dict.fromkeys(self.fields + (name,)))
            self._cache = (step, _read_vtu(self.files[step], names))
        a = self._cache[1].get(name)
        if a is None:
            a = _read_vtu(self.files[step], (name,))[name]
            if a is None:
                raise KeyError("%s: no point array %r" % (self.files[step], name))
        if len(a) != self.npoints:
            raise ValueError("%s has %d points, the first file %d: the files must "
                             "share the mesh" % (self.files[step], len(a), self.npoints))
        return a


class GosplOutput:
    """
    Reader that reassembles **global** per-vertex fields from goSPL's
    *partitioned* HDF5 output.

    goSPL writes one file per MPI partition per step
    (``<base>.<step>.p<rank>.h5``) holding only that rank's local nodes, with the
    partition meshes in ``topology.p<rank>.h5``. Provenance routing is global, so
    this reader maps each partition's local nodes onto the **global input mesh**
    ordering with a KDTree — the same local↔global map goSPL builds at load time
    (``tree.query(lcoords)``) — and scatters each field into a global array.
    Pass the global mesh coordinates (the ``npdata`` mesh ``v``) so the assembled
    arrays line up with your per-vertex ``source_class`` / ``basin_id``.
    """

    def __init__(self, h5dir, global_coords, file_base="gospl"):
        import glob
        import os

        import h5py
        from scipy.spatial import cKDTree

        self.h5dir = h5dir
        self.file_base = file_base
        self.npoints = len(global_coords)
        tfiles = sorted(glob.glob(os.path.join(h5dir, "topology.p*.h5")))
        if not tfiles:
            raise FileNotFoundError("no topology.p*.h5 in %s" % h5dir)
        tree = cKDTree(np.asarray(global_coords))
        self.ranks, self.maps = [], []
        for tf in tfiles:
            rank = int(os.path.basename(tf).split(".p")[1].split(".h5")[0])
            with h5py.File(tf, "r") as f:
                lc = np.asarray(f["coords"])
            _, gid = tree.query(lc)            # local node -> global vertex id
            self.ranks.append(rank)
            self.maps.append(gid.astype(np.int64))

    def field(self, step, name):
        """Assemble a global per-vertex array for ``name`` at output ``step``."""
        import os

        import h5py

        out = np.zeros(self.npoints)
        for rank, m in zip(self.ranks, self.maps):
            df = os.path.join(
                self.h5dir, "%s.%d.p%d.h5" % (self.file_base, step, rank)
            )
            with h5py.File(df, "r") as f:
                v = np.asarray(f[name])
            out[m] = v[:, 0] if v.ndim > 1 else v   # ghost overlaps agree
        return out


def _spec(s):
    """Split a ``file.npz:key`` argument into (path, key)."""
    path, _, key = s.rpartition(":")
    if not path:
        raise ValueError("expected file.npz:key, got %r" % s)
    return path, key


def main(argv=None):
    """
    CLI: attribute deposited sediment in sink basins to source rock types over a
    goSPL run, and write a per-basin CSV + a per-pixel ``.npz``.

    The global input mesh (``--mesh-npz``, the ``npdata`` file) defines the
    vertex ordering; goSPL's *partitioned* output (``--h5dir`` with
    ``<base>.<step>.p<rank>.h5`` + ``topology.p*.h5``) is reassembled onto it by
    :class:`GosplOutput`. Source classes and basins are per-vertex ``.npz``
    arrays in that same global ordering (rasterise your shapefiles with
    :func:`classes_from_shapefile`). Routing defaults to MFD.
    """
    import argparse

    p = argparse.ArgumentParser(description="goSPL sediment provenance attribution")
    p.add_argument("--mesh-npz", default=None, type=_spec,
                   help="global input mesh coords, as file.npz:key (e.g. mesh.npz:v)")
    p.add_argument("--vtu", nargs="+", default=None,
                   help="the run as merged .vtu files, one per output (glob patterns "
                        "or files), instead of --mesh-npz/--cells/--h5dir; steps are "
                        "numbered from the file names (250.vtu -> 250)")
    p.add_argument("--cells", type=_spec, default=None,
                   help="global mesh cells, as file.npz:key (e.g. mesh.npz:c)")
    p.add_argument("--h5dir", default=None,
                   help="goSPL output h5/ directory (partitioned files)")
    p.add_argument("--file-base", default="gospl", help="output file base name")
    p.add_argument("--steps", default=None,
                   help="output steps, inclusive range 'a:b' or comma list "
                        "(with --vtu: default all the files)")
    p.add_argument("--source", default=None, type=_spec,
                   help="per-vertex source-class array, file.npz:key (int); "
                        "or --maps for a map per step")
    p.add_argument("--maps", nargs="+", default=None,
                   help="source maps through time, one per output step: glob patterns "
                        "or files (.nc grid, .vtu array, or .npz), ordered by the number "
                        "in their names (geol_250.nc ... geol_1000.nc)")
    p.add_argument("--map-at", choices=["start", "end"], default="start",
                   help="map of the start (default) or the end of each output interval")
    p.add_argument("--map-var", default="rock",
                   help="NetCDF variable, or .vtu point/cell array, of the maps")
    p.add_argument("--map-key", default="rock", help="npz key of the maps")
    p.add_argument("--map-per-cell", action="store_true",
                   help="npz maps hold one code per triangle (needs --cells)")
    p.add_argument("--map-x", default="lon", help="x/longitude name of the NetCDF grids")
    p.add_argument("--map-y", default="lat", help="y/latitude name of the NetCDF grids")
    p.add_argument("--map-nodata", type=float, default=None,
                   help="code meaning 'no data' in the maps")
    p.add_argument("--grid", type=float, default=None, metavar="SPACING",
                   help="also write NetCDF grids at this spacing (degrees on a "
                        "global mesh; needs --cells from the same file as --mesh-npz)")
    p.add_argument("--vtu-out", default=None, metavar="DIR",
                   help="also write the results as one .vtu per step in DIR (+ a .pvd); "
                        "named like the input .vtu files with --vtu, else provenance_<step>.vtu")
    p.add_argument("--grid-latlim", type=float, default=None,
                   help="crop |latitude| of the grids (default 89.9)")
    p.add_argument("--n-classes", type=int, default=None)
    p.add_argument("--basins", type=_spec, default=None,
                   help="per-vertex sink-basin id array file.npz:key (-1 = none)")
    p.add_argument("--cu-weights", default=None,
                   help="comma-separated Cu fertility per class")
    p.add_argument("--routing", choices=["mfd", "sfd"], default="mfd")
    p.add_argument("--flow-exp", type=float, default=1.0)
    p.add_argument("--method", choices=["auto", "numba", "python"], default="auto",
                   help="routing-sweep backend (numba is ~50-100x faster on large meshes)")
    p.add_argument("--elev-field", default="elev",
                   help="HDF5 field used as the routing surface (e.g. waterFill)")
    p.add_argument("--out-prefix", required=True)
    args = p.parse_args(argv)

    import os as _os
    _os.makedirs(_os.path.dirname(_os.path.abspath(args.out_prefix)), exist_ok=True)
    import glob as _glob

    def _expand(pats):
        out = []
        for m in pats:
            hits = sorted(_glob.glob(m))
            out += hits if hits else [m]
        return out

    def _parse_steps(txt):
        if ":" in txt and txt.count(":") == 1 and "," not in txt:
            a, b = (int(x) for x in txt.split(":"))
            return list(range(a, b + 1))
        return [int(x) for x in txt.split(",")]

    if args.vtu is not None:
        if args.mesh_npz is not None or args.h5dir is not None:
            p.error("give either --vtu or --mesh-npz/--h5dir, not both")
        reader = VtuOutput(_expand(args.vtu), fields=(args.elev_field, "erodep"))
        coords, cells = reader.coords, reader.cells
        steps = reader.steps
        if args.steps is not None:
            keep = set(_parse_steps(args.steps))
            steps = [s for s in steps if s in keep]
        mp = mk = None
        print("%d .vtu files (steps %d to %d), %d points, %d triangles"
              % (len(steps), steps[0], steps[-1], len(coords), len(cells)))
    else:
        if args.mesh_npz is None or args.h5dir is None or args.steps is None:
            p.error("give --mesh-npz, --h5dir and --steps (or --vtu)")
        mp, mk = args.mesh_npz
        coords = np.load(mp)[mk]
        cells = None
        if args.cells is not None:
            cp, ck = args.cells
            cells = np.load(cp)[ck]
        steps = _parse_steps(args.steps)
        reader = None

    if (args.source is None) == (args.maps is None):
        p.error("give one of --source (one map) or --maps (a map per step)")
    steps = list(steps)
    maps, codes = None, None
    if args.maps is not None:
        files = _expand(args.maps)
        try:                       # 250.vtu ... 1000.vtu: by number, not alphabetically
            files = sorted(files, key=_vtu_step)
        except ValueError:
            pass
        off = 0 if args.map_at == "start" else 1
        need = max(len(steps) - 1, 1) + off
        if len(files) < need:
            p.error("%d steps need %d maps with --map-at %s, got %d"
                    % (len(steps), need, args.map_at, len(files)))
        maps, codes = read_class_maps(
            files[:need], coords, cells, var=args.map_var, key=args.map_key,
            per_cell=args.map_per_cell, xname=args.map_x, yname=args.map_y,
            nodata=args.map_nodata)
        source_class = maps[0]
        n_classes = len(codes) + 1
        with open(args.out_prefix + "_classes.txt", "w") as fh:
            fh.write("class code\n")
            for i, cde in enumerate(codes):
                fh.write("%d %g\n" % (i, cde))
            fh.write("%d other (no data)\n" % len(codes))
        print("%d maps, %d classes (+ 'other'), lookup in %s_classes.txt"
              % (len(files[:need]), len(codes), args.out_prefix))
    else:
        sp, sk = args.source
        source_class = np.load(sp)[sk].astype(np.int64)
        n_classes = args.n_classes or int(source_class.max() + 1)
    basin_id = None
    if args.basins is not None:
        bp, bk = args.basins
        basin_id = np.load(bp)[bk].astype(np.int64)
    cu_weight = None
    if args.cu_weights is not None:
        cu_weight = np.array([float(x) for x in args.cu_weights.split(",")])

    import h5py

    if reader is None:
        reader = GosplOutput(args.h5dir, coords, file_base=args.file_base)
    area = vertex_area(coords, cells) if cells is not None else None
    t = ProvenanceTracker(
        coords, source_class, n_classes, cells=cells, area=area,
        basin_id=basin_id, cu_weight=cu_weight,
        routing=args.routing, flow_exp=args.flow_exp, method=args.method,
    )

    # Per-step output: one HDF5 holding the cumulative provenance state after
    # each step (so the evolution is saved and can be viewed in ParaView), and a
    # per-basin time series CSV.
    basin_rows, class_rows = [], []
    with h5py.File(args.out_prefix + ".h5", "w") as h:
        g = h.create_group("mesh")
        g["coords"] = coords
        if cells is not None:
            g["cells"] = cells
        h["steps"] = np.asarray(steps)
        if args.vtu is not None:
            h["step_value"] = np.asarray([reader.values[s] for s in steps], dtype=np.float64)
        if codes is not None:
            h["class_code"] = np.array(["%g" % cde for cde in codes] + ["other"], dtype="S")
        for i, s in enumerate(steps):
            if maps is not None:
                t.source_class = maps[i - 1 + off] if i > 0 else maps[0]
            t.step(reader.field(s, args.elev_field), reader.field(s, "erodep"))
            grp = h.create_group("step_%d" % s)
            grp.create_dataset("rock", data=t.source_class.astype("int32"), compression="gzip")
            sdep = t.step_dep
            sfrac, shas = _shares(sdep, t.area)
            grp.create_dataset("step_fractions", data=sfrac.astype("float32"), compression="gzip")
            grp.create_dataset(
                "step_dominant",
                data=np.where(shas, sfrac.argmax(1), -1).astype("int32"),
                compression="gzip",
            )
            grp.create_dataset("deposit", data=(t.dep.sum(axis=1) / t.area).astype("float32"),
                               compression="gzip")
            if i > 0:
                stored = t.pile.sum(axis=0)
                for k in range(n_classes):
                    class_rows.append((s, k, t.step_bedrock[k], sdep[:, k].sum(),
                                       t.step_exported[k], stored[k]))
            frac, has = _shares(t.dep, t.area)
            grp.create_dataset("fractions", data=frac.astype("float32"), compression="gzip")
            grp.create_dataset(
                "dominant",
                data=np.where(has, frac.argmax(1), -1).astype("int32"),
                compression="gzip",
            )
            grp.create_dataset(
                "distance", data=t.mean_distance().astype("float32"), compression="gzip"
            )
            if cu_weight is not None:
                grp.create_dataset(
                    "cu_fraction", data=t.cu_fraction().astype("float32"),
                    compression="gzip",
                )
            if basin_id is not None:
                for b, pct in t.basin_percentages().items():
                    basin_rows.append((s, b, pct))
    print("wrote %s.h5 (%d steps)" % (args.out_prefix, len(steps)))

    with open(args.out_prefix + "_classes.csv", "w") as fh:
        fh.write("step,class,bedrock_eroded,deposited,exported,stored\n")
        for r in class_rows:
            fh.write("%d,%d,%.6e,%.6e,%.6e,%.6e\n" % r)
    print("wrote %s_classes.csv (per-step volume per class)" % args.out_prefix)

    if cells is not None:
        write_xdmf(
            args.out_prefix, len(coords), len(cells), coords.shape[1],
            n_classes, steps, cu_weight is not None, full=True,
        )
        print("wrote %s.xdmf (open in ParaView)" % args.out_prefix)

    if args.vtu_out is not None:
        if cells is None:
            p.error("--vtu-out needs the mesh triangles (--cells, or --vtu)")
        names, times = None, None
        if args.vtu is not None:
            names = {s: _os.path.basename(reader.files[s]) for s in steps}
            times = {s: reader.values[s] for s in steps}
        else:
            from gospl.analyse.gridexport import _read_time
            times = {s: _read_time(args.h5dir, args.file_base, s) for s in steps}
            times = {s: t for s, t in times.items() if t is not None}
        out = provenance_to_vtu(args.out_prefix, args.vtu_out, coords, cells, steps=steps,
                                names=names, times=times)
        print("wrote %d .vtu files and provenance.pvd in %s" % (len(out), args.vtu_out))

    if args.grid is not None:
        if args.vtu is not None:
            # the grid geometry is built from an npz of the mesh
            mp = args.out_prefix + "_mesh.npz"
            np.savez(mp, v=coords, c=cells)
            mk, ck, h5d = "v", "c", _os.path.dirname(_os.path.abspath(args.out_prefix))
        else:
            if cells is None or args.cells[0] != mp:
                p.error("--grid needs --cells from the same file as --mesh-npz")
            ck, h5d = args.cells[1], args.h5dir
        out = grid_provenance(args.out_prefix, mp, h5d, steps=steps,
                              spacing=args.grid, latlim=args.grid_latlim,
                              vkey=mk, ckey=ck, file_base=args.file_base)
        print("wrote %d NetCDF grids in %s_grids/" % (len(out), args.out_prefix))

    if basin_id is not None:
        with open(args.out_prefix + "_basins.csv", "w") as fh:
            fh.write("step,basin," + ",".join("class%d" % c for c in range(n_classes)) + "\n")
            for s, b, pct in basin_rows:
                fh.write("%d,%d,%s\n" % (s, b, ",".join("%.3f" % v for v in pct)))
        print("wrote %s_basins.csv (per-step basin %%)" % args.out_prefix)
    return 0


def write_xdmf(prefix, npoints, ncells, geom_dim, n_classes, steps, has_cu, full=False):
    """
    Write an XDMF temporal-collection wrapper for the provenance HDF5 so the
    per-step results open as a time series in ParaView (it references the
    ``<prefix>.h5`` datasets — keep the two files side by side).

    Exposes, per step: ``dominant`` source (scalar), ``distance``, optional
    ``cu_fraction``, and each source's contribution ``frac_class<c>`` (a
    HyperSlab column of the ``fractions`` array). With ``full`` (the
    ``gospl-provenance`` command), also the source map used for the step
    (``rock``), the deposit thickness (``deposit``) and the composition of the
    step's own deposit (``step_dominant``, ``step_frac_class<c>``).
    """
    import os

    base = os.path.basename(prefix) + ".h5"
    geom = "XYZ" if geom_dim == 3 else "XY"

    def _scalar(name, path, dtype="Float", prec=4):
        return (
            '       <Attribute Name="%s" AttributeType="Scalar" Center="Node">\n'
            '        <DataItem Format="HDF" NumberType="%s" Precision="%d" '
            'Dimensions="%d 1">%s:%s</DataItem>\n'
            '       </Attribute>\n' % (name, dtype, prec, npoints, base, path)
        )

    def _frac_col(c, sp, ds="fractions", nm="frac_class"):
        # HyperSlab selecting column c of the (npoints, n_classes) fractions.
        return (
            '       <Attribute Name="%s%d" AttributeType="Scalar" Center="Node">\n'
            '        <DataItem ItemType="HyperSlab" Dimensions="%d 1">\n'
            '         <DataItem Dimensions="3 2" Format="XML">0 %d 1 1 %d 1</DataItem>\n'
            '         <DataItem Format="HDF" NumberType="Float" Precision="4" '
            'Dimensions="%d %d">%s:/step_%d/%s</DataItem>\n'
            '        </DataItem>\n'
            '       </Attribute>\n'
            % (nm, c, npoints, c, npoints, npoints, n_classes, base, sp, ds)
        )

    lines = [
        '<?xml version="1.0" ?>\n<!DOCTYPE Xdmf SYSTEM "Xdmf.dtd" []>\n',
        '<Xdmf Version="2.0">\n <Domain>\n',
        '  <Grid Name="Provenance" GridType="Collection" CollectionType="Temporal">\n',
    ]
    for s in steps:
        lines.append('   <Grid Name="step_%d" GridType="Uniform">\n' % s)
        lines.append('    <Time Value="%d"/>\n' % s)
        lines.append(
            '    <Topology TopologyType="Triangle" NumberOfElements="%d">\n'
            '     <DataItem Format="HDF" DataType="Int" Dimensions="%d 3">%s:/mesh/cells</DataItem>\n'
            '    </Topology>\n' % (ncells, ncells, base)
        )
        lines.append(
            '    <Geometry GeometryType="%s">\n'
            '     <DataItem Format="HDF" NumberType="Float" Precision="8" '
            'Dimensions="%d %d">%s:/mesh/coords</DataItem>\n'
            '    </Geometry>\n' % (geom, npoints, geom_dim, base)
        )
        lines.append(_scalar("dominant", "/step_%d/dominant" % s, dtype="Int"))
        lines.append(_scalar("distance", "/step_%d/distance" % s))
        if has_cu:
            lines.append(_scalar("cu_fraction", "/step_%d/cu_fraction" % s))
        for c in range(n_classes):
            lines.append(_frac_col(c, s))
        if full:
            lines.append(_scalar("rock", "/step_%d/rock" % s, dtype="Int"))
            lines.append(_scalar("deposit", "/step_%d/deposit" % s))
            lines.append(_scalar("step_dominant", "/step_%d/step_dominant" % s, dtype="Int"))
            for c in range(n_classes):
                lines.append(_frac_col(c, s, "step_fractions", "step_frac_class"))
        lines.append('   </Grid>\n')
    lines.append('  </Grid>\n </Domain>\n</Xdmf>\n')
    with open(prefix + ".xdmf", "w") as f:
        f.writelines(lines)


if __name__ == "__main__":
    raise SystemExit(main())
