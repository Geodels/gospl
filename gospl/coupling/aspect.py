"""
ASPECT and goSPL, two-way coupling: the Python module that ASPECT's ``gospl``
mesh-deformation plugin (``contrib/aspect/gospl.cc``, a shared library built
against ASPECT, see ``contrib/aspect/README.md``) loads and calls. ASPECT
gives goSPL the velocity of its top surface at goSPL's nodes; goSPL runs its
surface processes with that velocity as uplift and horizontal motion and
returns the change of the topography, which moves ASPECT's surface.
Design: ``docs/DESIGN_ASPECT_COUPLING.md``.

The script ASPECT loads (``gospl_surface.py`` next to the parameter file)::

    from gospl.coupling.aspect import *

    configure(input="gospl.yml",          # the goSPL input file
              outer_radius=6336.0e3,      # spherical shell: ASPECT's outer radius (m)
              smoothing=None)             # optional, m (see below)

and in the ASPECT parameter file::

    set Additional shared libraries = <path>/libgospl.so

    subsection Mesh deformation
      set Mesh deformation boundary indicators = top: gospl
      subsection goSPL
        set Script path = ./
        set Script name = gospl_surface
        set MPI ranks for goSPL = 1
      end
    end

The module has the functions of ASPECT's own ``landlab`` plugin, which can
load it too (``top: landlab``, subsection ``Landlab``, ASPECT built with
``ASPECT_WITH_LANDLAB``), on one rank only.

Conventions:

- goSPL is the master of the topography: ASPECT's initial surface is goSPL's
  initial elevation minus ``datum`` (the goSPL elevation of ASPECT's
  undeformed top, default 0). With ``relative=True`` ASPECT's initial surface
  is its undeformed top instead, and only changes are exchanged: for a
  topography ASPECT's density structure does not support (today's relief
  without its crust and lithosphere), ASPECT's surface is then the change of
  goSPL's, without the horizontal motion of what ASPECT's surface does not
  hold: goSPL's surface minus ASPECT's (the initial relief, then the part of
  the erosion and deposition the load correction does not pass on, and the
  spin-up and replay corrections) is carried with the motion
  (`Model.setCarried`) and only the motion of ASPECT's own surface is
  returned (``advect_relief=True`` returns the motion of goSPL's whole
  surface).
- ``spinup`` (years of ASPECT time): until then goSPL is frozen and ASPECT's
  surface moves with ASPECT's own vertical velocity (a free surface), so that
  its dynamic topography settles before goSPL starts; goSPL's clock then
  starts (goSPL time = ASPECT time - ``spinup`` + ``time_offset``). Meant for
  ``relative=True``: otherwise ASPECT's surface leaves goSPL's elevation
  during the spin-up.
- Velocities: ASPECT's are in m/s (``YEAR`` = 365.2425 days, ASPECT's
  ``year_in_seconds``). The vertical (box) or radial (shell) component is
  goSPL's uplift ``upsub``, the rest its horizontal rate ``hdisp``; on a
  shell the horizontal rate is scaled by ``R_gospl / R_aspect`` (the same
  angular velocity on goSPL's sphere).
- Time: goSPL time = ASPECT time (in years) - ``spinup`` + ``time_offset``. Each call runs
  the whole goSPL steps that fit before ASPECT's time and leaves the rest to
  the next call (the returned change lags by less than one goSPL step);
  choose goSPL's ``dt`` a few times smaller than ASPECT's steps.
- Geometries: a 3-D box on a flat goSPL mesh (ASPECT x, y = goSPL x, y +
  ``xy_offset``), a 3-D spherical shell on a global goSPL mesh, and a 2-D box
  on a flat goSPL mesh: the ASPECT profile runs along goSPL's
  ``profile_axis`` (``x`` or ``y``); goSPL receives the profile's velocity at
  every node and returns the change averaged across the other axis (each
  node shared between its two nearest profile points by linear weights; set
  ``profile_spacing`` to the spacing of ASPECT's surface vertices, which are
  the points ASPECT's surface follows).
- ASPECT gives each of its surface nodes the change at the nearest goSPL
  node. When goSPL's mesh is much finer than ASPECT's surface, set
  ``smoothing`` (m, about ASPECT's surface spacing, or ``"aspect"``: that
  spacing, measured from ASPECT's surface nodes): the change is smoothed
  (``(I - L^2 lap) s = dh``, volume-conserving)
  before it is returned; and, on a shell or a 3-D box, ``exchange`` (m,
  about ASPECT's surface spacing): ASPECT is evaluated at points of that
  spacing instead of every goSPL node, and the change returned at each point
  is the mean over the goSPL nodes nearest to it.
- goSPL's flexure must be off (ASPECT carries the load). Horizontal motion
  needs ``advect`` in the goSPL input (``interp`` with ``interp_remap`` on a
  sphere). goSPL writes its own outputs (its ``tout``).
- Restart: at each ASPECT checkpoint goSPL writes its state
  (`Model.checkpoint`) in the folder the plugin passes
  (``gospl_checkpoints/<id>/``); when ASPECT restarts, goSPL continues from
  it (same input file; the number of goSPL ranks may change) and keeps
  writing in the same output folder, earlier outputs kept; an output due at
  the checkpoint time is written by the checkpoint. goSPL's model is created at its first use, so a restart does not
  build it twice. A checkpoint without goSPL state (an ASPECT-alone spin-up
  with a free surface) can start a coupled run: the plugin then calls
  `start_after_restart`, goSPL starts from its input and its clock from the
  restart time (``relative=True`` only).
- One-way runs (``record``, ``replay``): a run records the surface velocity
  ASPECT gives goSPL at every step (``record=<folder>``, the control of a
  study); another run (``replay=<folder>``) drives goSPL with that recorded
  velocity instead of its own ASPECT's, so goSPL does not feel ASPECT's
  response to goSPL's loads (no feedback), while ASPECT's surface still moves
  with its own velocity and carries goSPL's loads. ``load_factor`` scales
  those loads (a test of the linearity of ASPECT's response). Both need the
  exchange points of ``exchange``, the same ASPECT mesh and the same ASPECT
  steps (checked).

Every function runs on the ranks ASPECT gives to goSPL (``MPI ranks for
goSPL``), collectively.
"""

import time

import numpy as np

YEAR = 60.0 * 60.0 * 24.0 * 365.2425

__all__ = ["configure", "initialize", "set_mesh_information", "get_grid_x",
           "get_grid_y", "get_grid_z", "get_initial_topography", "update_until",
           "checkpoint_model_grid", "load_model_grid", "start_after_restart",
           "write_output", "finalize", "get_model", "YEAR"]

_DEFAULTS = dict(input=None, datum=0.0, xy_offset=(0.0, 0.0), outer_radius=None,
                 smoothing=None, exchange=None, time_offset=0.0, profile_axis="x",
                 profile_spacing=None, verbose=False, fields_hook=None, relative=False,
                 spinup=0.0, load=None, record=None, replay=None, load_factor=1.0,
                 advect_relief=False, smooth_motion=False)
_LOAD = dict(top_density=None, grain_density=2650.0, porosity=0.4, eroded_density=2650.0,
             water_density=1030.0, water=True)
_cfg = dict(_DEFAULTS)
_st = None


def configure(**options):
    """
    Set the coupling options (before ASPECT calls `initialize`).

    :arg input: goSPL input file (required)
    :arg datum: goSPL elevation of ASPECT's undeformed top surface (m)
    :arg xy_offset: box: ASPECT x, y minus goSPL x, y (m)
    :arg outer_radius: spherical shell: ASPECT's outer radius (m, required)
    :arg smoothing: length (m) over which the returned change is smoothed,
        or ``"aspect"``: at each goSPL node, the spacing of ASPECT's surface
        vertices there (measured from the surface nodes the ``gospl`` plugin
        sends, `set_mesh_information`; graded and refined meshes get their
        local spacing, updated after a mesh refinement)
    :arg exchange: spacing (m) of the points where ASPECT is evaluated, on a
        spherical shell or a 3-D box (default: every goSPL node), or
        ``"aspect"``: ASPECT's own surface nodes (the support points of its
        mesh deformation, sent by the ``gospl`` plugin), so that ASPECT
        receives the change at its nodes instead of the value of the nearest
        point (which aliases two lattices into steps between neighbouring
        surface nodes). With a goSPL
        mesh much finer than ASPECT's surface, evaluating ASPECT at every
        node costs more than ASPECT's own step (5.9 M nodes on a 10 km global
        mesh): ASPECT is evaluated at quasi-uniform points of this spacing
        (about ASPECT's surface cell size), goSPL interpolates its velocity
        and fields to its nodes (linearly, in the triangles of the points), and returns at each point the area-weighted mean change of
        the goSPL nodes nearest to it (the returned volume is goSPL's)
    :arg time_offset: goSPL time minus ASPECT time (years), after the spin-up
    :arg relative: ASPECT's initial surface is its undeformed top, not goSPL's
        elevation: only changes are exchanged (a topography ASPECT does not
        support isostatically, e.g. today's relief without its crust).
        goSPL's surface minus ASPECT's (its relief at the start, then what
        goSPL changed and ASPECT did not receive: the part of the erosion and
        deposition the load correction does not pass on, the spin-up and
        replay corrections) is carried with the horizontal motion
        (`Model.setCarried`) and its advection is not returned: ASPECT's
        surface moves with its own vertical velocity, goSPL's erosion and
        deposition (with the load correction), and the horizontal motion of
        its own (relative) surface
    :arg advect_relief: ``relative=True`` only: also return the horizontal
        motion of goSPL's whole surface (ASPECT then receives the lateral
        shift of a relief it does not hold as a surface load: 150 to 170 m
        rms on land over 1 Myr on the 10 km Earth, more than the erosion).
        For comparison with runs made without the carried field
    :arg smooth_motion: ``relative=True`` with ``smoothing`` only: goSPL's
        own surface takes the tectonic change (ASPECT's uplift and the
        horizontal motion of ASPECT's surface) smoothed as it is returned,
        so goSPL's elevation minus the carried field stays ASPECT's surface
        at goSPL's nodes, and only goSPL's relief (carried field) and its
        erosion and deposition have structure below the exchange spacing.
        Without it, the tectonic change below the exchange spacing, which
        ASPECT never sees and nothing removes when the processes are weak,
        accumulates where the surface velocity converges (a trench) into
        ridges and troughs of km amplitude
    :arg spinup: ASPECT time (years) until which goSPL is frozen and ASPECT's
        surface moves with ASPECT's vertical velocity (a free surface), to
        let its dynamic topography settle; goSPL time = ASPECT time - spinup
        + time_offset. Meant for ``relative=True``
    :arg load: ``None`` (default: ASPECT carries goSPL's change of the
        topography with the density of its own top cells) or a dict to give
        ASPECT the load of the surface processes with their real density
        (``relative=True`` only). The erosion and deposition of the interval
        (``e``) are returned as ``e * rho_load / rho_top``, so that ASPECT's
        top material carries the mass of the eroded rock or of the deposit,
        and the change of the sea's depth over each node (``w``, from the
        deposits, the erosion, ASPECT's own vertical motion and the sea
        level) adds ``water_density * w / rho_top``; the part of the change
        that is ASPECT's own motion (uplift, horizontal motion of ASPECT's
        surface) is returned unchanged, and goSPL keeps its own elevation. Keys:
        ``top_density`` (required, kg/m3: the density of ASPECT's top
        material, a number or ``f(model, fields)`` returning it on goSPL's
        local nodes from ASPECT's fields, as ``fields_hook`` receives them),
        ``grain_density`` (2650) and ``porosity`` (0.4) of the deposits, whose
        pores hold water under the sea and air on land,
        ``eroded_density`` (2650, the eroded material),
        ``water_density`` (1030), ``water`` (True: the sea's load; lakes are
        not loaded)
    :arg record: folder where goSPL's first rank saves, at every ASPECT step,
        the velocity ASPECT gives at all the exchange points
        (``v_<ASPECT step number>.npz``: ``v`` in m/s, ``t`` and ``dt`` in s;
        ``points.npy``, the points, once), for a later ``replay``. Needs
        ``exchange``
    :arg replay: folder written by ``record`` in a run with the same ASPECT
        mesh and steps (the control of a one-way study): goSPL's uplift and
        horizontal motion come from the recorded velocity of the same ASPECT
        step instead of this run's, so goSPL does not feel ASPECT's response
        to its loads; the change returned to ASPECT is goSPL's plus (this
        run's minus the recorded vertical velocity) times goSPL's interval,
        so ASPECT's surface still moves with its own velocity (the
        difference of the horizontal velocities is neglected), and with
        ``load`` the sea's depth is measured on ASPECT's surface (goSPL's
        elevation plus the accumulated difference, saved with the
        checkpoints). Needs ``exchange``; a missing step, another time or
        other points stop the run
    :arg load_factor: factor (>= 0, default 1) on the load of goSPL's erosion
        and deposition returned to ASPECT (with ``load``: their mass and the
        sea water they displace; without: the change of the topography they
        make); goSPL's own run is unchanged. 0 returns ASPECT's own motion
        only, 2 doubles the loads (linearity test)
    :arg profile_axis: 2-D box: goSPL axis along ASPECT's profile, x or y
    :arg profile_spacing: 2-D box: spacing of the profile points (m;
        default the mean goSPL node spacing). Set it to the spacing of
        ASPECT's surface vertices (not of the nodes of its quadratic
        elements): ASPECT's surface follows its vertices, linearly between
        them, and the profile's volume is goSPL's only on that grid. Or
        ``"aspect"``: the profile points are ASPECT's surface vertices
        themselves (from the surface nodes the ``gospl`` plugin sends; also
        on a graded mesh)
    :arg verbose: goSPL verbose output and a line per coupling step
    :arg fields_hook: ``f(model, fields)``, called at each ASPECT step before
        goSPL runs, with ``fields`` a dict of ASPECT's other solution fields on
        goSPL's local nodes (``pressure``, ``temperature``, each compositional
        field by name, and the ``List of additional ASPECT quantities`` of the
        parameter file, e.g. ``strain rate``): to set goSPL parameters from
        them, e.g. ``model.sedfacVal`` (the erodibility factor; the goSPL
        input then has no ``sedfactor`` block, whose maps would replace it)
    """
    bad = set(options) - set(_DEFAULTS)
    if bad:
        raise TypeError("configure: unknown option(s) %s" % ", ".join(sorted(bad)))
    ld = options.get("load")
    if ld is not None:
        bad = set(ld) - set(_LOAD)
        if bad:
            raise TypeError("configure: unknown load key(s) %s" % ", ".join(sorted(bad)))
        if ld.get("top_density") is None:
            raise ValueError("configure(load=...): top_density is required")
        if not options.get("relative", _cfg["relative"]):
            raise ValueError("configure(load=...) needs relative=True: otherwise ASPECT's "
                             "surface is goSPL's elevation")
        options = dict(options, load=dict(_LOAD, **ld))
    if options.get("record") and options.get("replay"):
        raise ValueError("configure: record and replay cannot be used together")
    if "load_factor" in options:
        f = float(options["load_factor"])
        if not np.isfinite(f) or f < 0.0:
            raise ValueError("configure(load_factor=...): a finite number >= 0")
        options = dict(options, load_factor=f)
    for key in ("smoothing", "profile_spacing"):
        v = options.get(key)
        if isinstance(v, str):
            if v != "aspect":
                raise ValueError("configure(%s=...): a length in m, None or 'aspect'" % key)
        elif v is not None and not (np.isfinite(float(v)) and float(v) > 0.0):
            raise ValueError("configure(%s=...): a length in m > 0, None or 'aspect'" % key)
    _cfg.update(options)


def get_model():
    """The goSPL `Model` of this rank (created if needed), e.g. to read
    fields in a driver or a test."""
    return _model().model


class _State(object):
    """goSPL model and the geometry of the exchange (built at the first
    `get_grid_*` call, when ASPECT's dimension is known)."""

    def __init__(self, model, comm):
        from gospl import COMM

        self.model = model
        self.comm = COMM
        self.dim = None
        self.own = model.getOwnedNodes()
        self.area = model.larea[self.own]
        self.history = []
        self._ksp = None
        self._mat = None
        self.coarse = False
        # replay with load: ASPECT's surface minus goSPL's elevation (m, local
        # nodes), the vertical motion goSPL did not take
        self.offset = None
        self._replayChecked = 0
        # relative coupling: the relief ASPECT's surface does not hold, read
        # from a checkpoint (registered with `Model.setCarried` at the first
        # step), and whether the checkpoint had none
        self.relief = None
        self.reliefMissing = False

    def setup(self, dim):
        if self.dim == dim:
            return
        if self.dim is not None:
            raise ValueError("ASPECT dimension changed from %d to %d" % (self.dim, dim))
        m = self.model
        self.dim = dim
        if not m.flatModel:
            if dim != 3:
                raise ValueError("a global goSPL mesh couples with a 3-D spherical shell only")
            if _cfg["outer_radius"] is None:
                raise ValueError("configure(outer_radius=...): ASPECT's outer radius is "
                                 "needed with a global goSPL mesh")
            self.geom = "sphere"
            xyz = m.lcoords
            self.Rg = float(np.linalg.norm(xyz[0]))
            self.unit = xyz / np.linalg.norm(xyz, axis=1)[:, None]
            self.Ra = float(_cfg["outer_radius"])
            self.points = self.unit[self.own] * self.Ra
        elif dim == 3:
            self.geom = "box"
            off = np.asarray(_cfg["xy_offset"], dtype=np.float64)
            self.points = m.lcoords[self.own, :2] + off
        else:
            self.geom = "profile"
            self._setupProfile()
        if _cfg["exchange"] and self.geom != "profile":
            self._setupCoarse(_cfg["exchange"])

    def _setupProfile(self):
        from mpi4py import MPI

        m = self.model
        ax = {"x": 0, "y": 1}[_cfg["profile_axis"]]
        self.axis = ax
        self.u = m.lcoords[:, ax] + float(np.asarray(_cfg["xy_offset"])[ax])
        uo = self.u[self.own]
        lo = self.comm.allreduce(float(uo.min()), op=MPI.MIN)
        hi = self.comm.allreduce(float(uo.max()), op=MPI.MAX)
        sp = _cfg["profile_spacing"]
        if sp == "aspect":
            # ASPECT's surface vertices (the same on every rank)
            self.centres = _aspectVertices()[0]
            nb = len(self.centres)
            # hat weights on the (possibly graded) vertices
            c = self.centres
            k = np.clip(np.searchsorted(c, uo, side="right") - 1, 0, nb - 2)
            self.hat0 = k
            self.hatT = np.clip((uo - c[k]) / (c[k + 1] - c[k]), 0.0, 1.0)
        else:
            if sp is None:
                tot = self.comm.allreduce(np.array([self.area.sum(), float(len(self.own))]),
                                          op=MPI.SUM)
                sp = float(np.sqrt(tot[0] / tot[1]))
            nb = max(2, int(round((hi - lo) / sp)) + 1)
            self.centres = np.linspace(lo, hi, nb)
            width = self.centres[1] - self.centres[0]
            # each node's change is shared between its two nearest profile
            # points by the linear (hat) weights: the volume of the returned
            # profile, linear between points, is goSPL's, and a point weighs
            # the nodes on both sides of it (a bin mean takes the nodes
            # nearest to it only: on a staggered strip mesh, one sublattice at
            # every other point)
            uw = np.clip((uo - lo) / width, 0.0, nb - 1.0)
            self.hat0 = np.minimum(np.floor(uw).astype(int), nb - 2)
            self.hatT = uw - self.hat0
        self.binArea = self.comm.allreduce(self._hatSum(self.area), op=MPI.SUM)
        # the profile points belong to goSPL's first rank
        self.points = self.centres[:, None] if self.comm.Get_rank() == 0 else np.zeros((0, 1))

    def _hatSum(self, w):
        """Sums of ``w`` (owned nodes) at the profile points, hat-weighted."""
        nb = len(self.centres)
        return (np.bincount(self.hat0, w * (1.0 - self.hatT), nb)
                + np.bincount(self.hat0 + 1, w * self.hatT, nb))

    def _setupCoarse(self, spacing):
        """Exchange points of about ``spacing`` (m), the same on every goSPL
        rank: a Fibonacci sphere on ASPECT's outer radius, or a regular grid
        on the box; or, with ``spacing == "aspect"``, ASPECT's surface nodes
        (`set_mesh_information`). Each rank evaluates a contiguous block of
        them. Built
        once: for every local node the 3 points of its triangle and their
        linear weights (velocity and fields), and for every owned node its
        nearest point (returned change). Collective."""
        from mpi4py import MPI
        from scipy.spatial import cKDTree

        m = self.model
        nodes = None
        if isinstance(spacing, str):
            if spacing != "aspect":
                raise ValueError("configure(exchange=...): a spacing in m or 'aspect'")
            if _aspectNodes is None:
                raise ValueError("configure(exchange='aspect'): ASPECT's plugin did not send its "
                                 "surface nodes (rebuild the gospl plugin, contrib/aspect)")
            nodes = _aspectNodes
        if self.geom == "sphere" and nodes is not None:
            cu = nodes / np.linalg.norm(nodes, axis=1)[:, None]
            ckey, nkey = cu, self.unit
            # ASPECT's own positions, so each node is its own nearest point
            cpts = nodes.copy()
        elif self.geom == "sphere":
            n = max(12, int(round(4.0 * np.pi * self.Ra ** 2 / (0.5 * np.sqrt(3.0) * spacing ** 2))))
            k = np.arange(n) + 0.5
            ph = np.arccos(1.0 - 2.0 * k / n)
            th = np.pi * (1.0 + 5.0 ** 0.5) * k
            cu = np.column_stack([np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)])
            ckey, nkey = cu, self.unit                    # unit vectors
            cpts = cu * self.Ra
        elif nodes is not None:
            off = np.asarray(_cfg["xy_offset"], dtype=np.float64)
            cpts = np.ascontiguousarray(nodes[:, :2])
            ckey = cpts - off
            nkey = m.lcoords[:, :2]
        else:
            off = np.asarray(_cfg["xy_offset"], dtype=np.float64)
            xy = m.lcoords[self.own, :2]
            lo = np.array([self.comm.allreduce(float(xy[:, i].min()), op=MPI.MIN) for i in (0, 1)])
            hi = np.array([self.comm.allreduce(float(xy[:, i].max()), op=MPI.MAX) for i in (0, 1)])
            nx, ny = [max(2, int(round((hi[i] - lo[i]) / spacing)) + 1) for i in (0, 1)]
            X, Y = np.meshgrid(np.linspace(lo[0], hi[0], nx), np.linspace(lo[1], hi[1], ny))
            ckey = np.column_stack([X.ravel(), Y.ravel()])
            nkey = m.lcoords[:, :2]
            cpts = ckey + off
        self.nc = len(ckey)
        self.allPoints = np.ascontiguousarray(cpts, dtype=np.float64)
        nr, r = self.comm.Get_size(), self.comm.Get_rank()
        self.cstart = np.array([(self.nc * i) // nr for i in range(nr + 1)])
        self.points = cpts[self.cstart[r]:self.cstart[r + 1]]
        tree = cKDTree(ckey)
        self.cIdx, self.cW, i0 = self._linearWeights(ckey, nkey, tree)
        self.cNear = i0[self.own]
        self.cArea = self.comm.allreduce(np.bincount(self.cNear, self.area, self.nc), op=MPI.SUM)
        # points with no goSPL node nearest to them take the value of the
        # nearest point that has some
        empty = self.cArea <= 0.0
        self.cFill = None
        if empty.any():
            have = np.flatnonzero(~empty)
            self.cFill = (np.flatnonzero(empty), have[cKDTree(ckey[have]).query(ckey[empty])[1]])
        self.coarse = True

    def _linearWeights(self, ckey, nkey, tree):
        """Linear interpolation from the points to the local nodes: the
        weights of each node in the triangle of points that contains it
        (sphere: the convex hull of the unit vectors, normalised barycentric
        weights; box: Delaunay triangles), exact for a linear field (to second
        order on the sphere). A node outside every candidate triangle takes
        inverse-distance weights of its 3 nearest points. Returns (indices,
        weights, nearest point) per node."""
        from scipy.spatial import ConvexHull, Delaunay

        nl = len(nkey)
        d, near = tree.query(nkey, k=min(3, self.nc))
        if d.ndim == 1:
            d, near = d[:, None], near[:, None]
        idx = np.zeros((nl, 3), dtype=np.int64)
        w = np.zeros((nl, 3))
        found = np.zeros(nl, dtype=bool)
        if self.nc >= 4 and self.geom == "sphere":
            tris = ConvexHull(ckey).simplices
            # triangles around each point (padded with -1)
            cnt = np.bincount(tris.ravel(), minlength=self.nc)
            inc = -np.ones((self.nc, cnt.max()), dtype=np.int64)
            fill = np.zeros(self.nc, dtype=np.int64)
            for t, tri in enumerate(tris):
                for v in tri:
                    inc[v, fill[v]] = t
                    fill[v] += 1
            for col in range(near.shape[1]):              # nearest, then 2nd, 3rd
                todo = np.flatnonzero(~found)
                if len(todo) == 0:
                    break
                cand = inc[near[todo, col]]               # (n, c) triangles
                for c in range(cand.shape[1]):
                    sel = todo[(cand[:, c] >= 0) & ~found[todo]]
                    if len(sel) == 0:
                        continue
                    t = cand[np.searchsorted(todo, sel), c]
                    M = np.transpose(ckey[tris[t]], (0, 2, 1))     # columns = vertices
                    lam = np.linalg.solve(M, nkey[sel][:, :, None])[:, :, 0]
                    ok = (lam >= -1.0e-12).all(axis=1)
                    sel, t, lam = sel[ok], t[ok], lam[ok]
                    idx[sel] = tris[t]
                    w[sel] = lam / lam.sum(axis=1)[:, None]
                    found[sel] = True
        elif self.nc >= 3:
            dl = Delaunay(ckey)
            s = dl.find_simplex(nkey)
            ok = s >= 0
            T = dl.transform[s[ok]]
            b = np.einsum("ijk,ik->ij", T[:, :2, :], nkey[ok] - T[:, 2, :])
            idx[ok] = dl.simplices[s[ok]]
            w[ok] = np.column_stack([b, 1.0 - b.sum(axis=1)])
            found = ok
        miss = ~found
        if miss.any():
            dm = np.maximum(d[miss], 1.0e-12 * (1.0 + d.max()))
            wm = 1.0 / dm ** 2
            k = d.shape[1]
            idx[miss, :k] = near[miss]
            w[miss, :k] = wm / wm.sum(axis=1)[:, None]
        return idx, w, near[:, 0]

    def _gatherCoarse(self, block):
        """This rank's block of point values -> all points, on every rank."""
        parts = self.comm.allgather(np.asarray(block, dtype=np.float64))
        return np.concatenate(parts, axis=0)

    def _interp(self, allvals):
        """Point values (all points) -> local goSPL nodes."""
        v = np.asarray(allvals)
        if v.ndim == 1:
            return np.einsum("ij,ij->i", v[self.cIdx], self.cW)
        return np.einsum("ijk,ij->ik", v[self.cIdx], self.cW)

    def toAspect(self, f_own):
        """Owned-node values to the values at this rank's evaluation points
        (profile: area- and hat-weighted mean at each profile point; coarse exchange:
        area-weighted mean of the nodes nearest to each point). Collective."""
        if self.coarse:
            from mpi4py import MPI

            s = self.comm.allreduce(np.bincount(self.cNear, self.area * f_own, self.nc), op=MPI.SUM)
            mean = s / np.where(self.cArea > 0, self.cArea, 1.0)
            if self.cFill is not None:
                mean[self.cFill[0]] = mean[self.cFill[1]]
            r = self.comm.Get_rank()
            return np.ascontiguousarray(mean[self.cstart[r]:self.cstart[r + 1]])
        if self.geom != "profile":
            return np.ascontiguousarray(f_own, dtype=np.float64)
        from mpi4py import MPI

        s = self.comm.allreduce(self._hatSum(self.area * f_own), op=MPI.SUM)
        mean = s / np.where(self.binArea > 0, self.binArea, 1.0)
        if self.binArea.min() <= 0:
            have = self.binArea > 0
            mean = np.interp(self.centres, self.centres[have], mean[have])
        return mean if self.comm.Get_rank() == 0 else np.zeros(0)

    def rates(self, solution):
        """goSPL rates (m/yr) on this rank's local nodes from ASPECT's
        solution at the evaluation points: (upsub, hdisp)."""
        m = self.model
        if self.geom == "profile":
            v = None
            if self.comm.Get_rank() == 0:
                v = np.column_stack([solution["x velocity"], solution["y velocity"]]) * YEAR
            v = self.comm.bcast(v, root=0)
            vh = np.interp(self.u, self.centres, v[:, 0])
            up = np.interp(self.u, self.centres, v[:, 1])
            hd = np.zeros((m.lpoints, 3))
            hd[:, self.axis] = vh
            return up, hd
        if self.geom == "box":
            v = np.column_stack([solution["x velocity"], solution["y velocity"],
                                 solution["z velocity"]]) * YEAR
            v = self._interp(self._gatherCoarse(v)) if self.coarse else m.localFromOwned(v)
            hd = np.zeros((m.lpoints, 3))
            hd[:, :2] = v[:, :2]
            return v[:, 2], hd
        v = np.column_stack([solution["x velocity"], solution["y velocity"],
                             solution["z velocity"]]) * YEAR
        v = self._interp(self._gatherCoarse(v)) if self.coarse else m.localFromOwned(v)
        up = np.einsum("ij,ij->i", v, self.unit)
        hd = (v - up[:, None] * self.unit) * (self.Rg / self.Ra)
        return up, hd

    def fields(self, solution):
        """ASPECT's solution fields other than the velocity, on this rank's
        local nodes (profile: interpolated along the profile). Collective."""
        skip = ("x velocity", "y velocity", "z velocity")
        names = sorted(k for k in solution if k not in skip)
        out = {}
        if self.geom == "profile":
            vals = None
            if self.comm.Get_rank() == 0:
                vals = {k: np.asarray(solution[k], dtype=np.float64) for k in names}
            vals = self.comm.bcast(vals, root=0)
            for k in names:
                out[k] = np.interp(self.u, self.centres, vals[k])
            return out
        for k in names:
            f = np.asarray(solution[k], dtype=np.float64)
            out[k] = (self._interp(self._gatherCoarse(f)) if self.coarse
                      else self.model.localFromOwned(f))
        return out

    def whole(self, f_local):
        """Whole-mesh array (input order, on every rank) from local values
        (`advect: interp` needs the whole mesh). Collective."""
        m = self.model
        ids = m.getLocalIDs()[self.own]
        parts = self.comm.allgather((ids, np.asarray(f_local)[self.own]))
        shape = (m.mpoints,) + np.asarray(f_local).shape[1:]
        out = np.zeros(shape)
        for i, v in parts:
            out[i] = v
        return out

    def smooth(self, dh):
        """``(I - L^2 lap) s = dh`` on the local nodes. Collective."""
        import petsc4py
        from gospl import PCOMM

        m = self.model
        if self._mat is None:
            if _cfg["smoothing"] == "aspect":
                L = self.aspectSpacing()
            else:
                L = np.full(m.lpoints, float(_cfg["smoothing"]))
            # the operator of the linear hillslope diffusion, without its
            # fixed outlet rows (`_buildDiffMat` holds a flat mesh's open
            # edges): the smoothing only spreads the change, so it keeps its
            # volume on every mesh (the fixed rows lost the change smoothed
            # towards a strip's open ends, 4 % of the rebound example's mean)
            from gospl._fortran import sethillslopecoeff

            self._mat = m._assembleDiffMat(sethillslopecoeff(m.lpoints, L * L))
            ksp = petsc4py.PETSc.KSP().create(PCOMM)
            ksp.setType("fgmres")
            ksp.getPC().setType("bjacobi")
            ksp.setTolerances(rtol=1.0e-12, atol=1.0e-14, max_it=2000)
            ksp.setOptionsPrefix("asmooth_")
            ksp.setFromOptions()
            ksp.setOperators(self._mat, self._mat)
            self._ksp = ksp
        m.tmpL.setArray(dh)
        m.localToGlobal(m.tmpL, m.tmp1)
        m.tmp.set(0.0)
        self._ksp.solve(m.tmp1, m.tmp)
        if self._ksp.getConvergedReason() < 0:
            raise RuntimeError("smoothing of the returned change did not converge (%d)"
                               % self._ksp.getConvergedReason())
        m.dm.globalToLocal(m.tmp, m.tmpL)
        out = m.tmpL.getArray().copy()
        m.tmp.set(0.0)
        m.tmp1.set(0.0)
        m.tmpL.set(0.0)
        return out

    def aspectSpacing(self):
        """Spacing (m) of ASPECT's surface vertices at goSPL's local nodes
        (ghost rows equal to their owners': from the coordinates only): on a
        2-D box the length of the vertex interval around each node (linear
        between interval midpoints); on a box or a shell the degree of
        ASPECT's mesh deformation elements times the distance from the
        ASPECT surface node nearest to the goSPL node to its own nearest
        neighbour (the support points of degree-p elements are 1/p of a cell
        apart)."""
        from scipy.spatial import cKDTree

        m = self.model
        if self.geom == "profile":
            v = _aspectVertices()[0]
            u = m.lcoords[:, self.axis] + float(np.asarray(_cfg["xy_offset"])[self.axis])
            return np.interp(u, 0.5 * (v[1:] + v[:-1]), np.diff(v))
        nodes, deg = _aspectNodes, _aspectDegree()
        if self.geom == "sphere":
            key = nodes / np.linalg.norm(nodes, axis=1)[:, None] * self.Ra
            nkey = self.unit * self.Ra
        else:
            off = np.asarray(_cfg["xy_offset"], dtype=np.float64)
            key = nodes[:, :2]
            nkey = m.lcoords[:, :2] + off
        tree = cKDTree(key)
        nn = tree.query(key, k=2)[0][:, 1]
        return deg * nn[tree.query(nkey)[1]]

    def volume(self, f_own):
        from mpi4py import MPI

        return self.comm.allreduce(float(np.sum(self.area * f_own)), op=MPI.SUM)

    def volumeReturned(self, ret):
        """Volume of the change returned at this rank's evaluation points:
        coarse exchange, each point's mean times the area of its nodes."""
        from mpi4py import MPI

        r = self.comm.Get_rank()
        a = self.cArea[self.cstart[r]:self.cstart[r + 1]]
        return self.comm.allreduce(float(np.sum(a * ret)), op=MPI.SUM)

    def destroy(self):
        for o in (self._ksp, self._mat):
            if o is not None:
                o.destroy()
        self._ksp = self._mat = None


def initialize(comm):
    """
    ASPECT, once: set goSPL's communicator to the ranks ASPECT gives it. The
    model is created at its first use, or from a checkpoint by
    `load_model_grid` when ASPECT restarts.

    :arg comm: ``None`` (goSPL on one rank) or the Fortran handle of the
        communicator of goSPL's ranks
    """
    global _st, _comm
    from mpi4py import MPI
    import gospl

    if _cfg["input"] is None:
        raise ValueError("call configure(input='<goSPL input file>') in the script ASPECT loads")
    c = MPI.COMM_SELF if comm is None else MPI.Comm.f2py(int(comm))
    try:
        gospl.set_comm(c)
    except RuntimeError:
        # goSPL's modules were imported before (a driver in the same
        # process): only acceptable on the same ranks
        if MPI.Comm.Compare(gospl.COMM, c) not in (MPI.IDENT, MPI.CONGRUENT):
            raise
    _comm = c
    _st = None
    _resetRestartSpinup()


_comm = None
# Spin-up in effect after ASPECT restarted from a checkpoint that holds no
# goSPL state (`start_after_restart`): the ASPECT time of the restart, or the
# configured `spinup` if later (years); None: the configured `spinup`.
_restartSpinup = None
# set by `start_after_restart`, consumed by the first `update_until`
_freshStart = False
_ADAPTER_STATE = "aspect_adapter.json"


def _resetRestartSpinup():
    global _restartSpinup, _freshStart
    _restartSpinup = None
    _freshStart = False


def _spinup():
    """The spin-up (years) in effect: goSPL time = ASPECT time - spin-up +
    ``time_offset``."""
    return float(_cfg["spinup"]) if _restartSpinup is None else _restartSpinup


def _model(restart=None):
    """The goSPL model (created on first use, or from a checkpoint)."""
    global _st
    if _st is not None and restart is None:
        return _st
    if _comm is None:
        raise RuntimeError("ASPECT did not call initialize")
    from gospl.model import Model

    if _st is not None:
        _st.destroy()
        _st.model.destroy()
        _st = None
    model = Model(_cfg["input"], verbose=bool(_cfg["verbose"]), showlog=False, restart=restart)
    if model.flexOn:
        model.destroy()
        raise ValueError("goSPL flexure must be off when coupled with ASPECT "
                         "(ASPECT carries the load of erosion and deposition)")
    _st = _State(model, _comm)
    return _st


_aspectNodes = None
# degree of ASPECT's mesh deformation elements (None: not sent by the plugin)
_aspectDeg = None
_degreeWarned = False


def set_mesh_information(info):
    """ASPECT, at set-up and after a mesh refinement: the model exists
    (goSPL's mesh is fixed). The ``gospl`` plugin passes a dict with
    ``surface points``, the undeformed positions of ASPECT's surface nodes
    (flat, ``dim`` values per node, the same on every rank), used with
    ``configure(exchange="aspect")``; ``None`` otherwise (ASPECT's
    ``landlab`` plugin, older builds of ``gospl``). If the nodes change (a
    mesh refinement), the exchange is built again."""
    global _aspectNodes, _aspectDeg
    st = _model()
    if isinstance(info, dict) and "surface points" in info:
        dim = int(info.get("dimension", 3))
        # a copy: ASPECT's array wraps a C++ vector freed after this call
        nodes = np.array(info["surface points"], dtype=np.float64, copy=True).reshape(-1, dim)
        if dim == 2:
            nodes = np.column_stack([nodes, np.zeros(len(nodes))])
        changed = _aspectNodes is None or not np.array_equal(_aspectNodes, nodes)
        _aspectNodes = nodes
        _aspectDeg = int(info["degree"]) if "degree" in info else None
        if changed and st.dim is not None:
            if _cfg["exchange"] == "aspect" and st.geom != "profile":
                st._setupCoarse("aspect")
            if _cfg["profile_spacing"] == "aspect" and st.geom == "profile":
                st._setupProfile()
            if _cfg["smoothing"] == "aspect":
                st.destroy()            # rebuilt with the new spacing
    return None


def _aspectDegree():
    """Degree of ASPECT's mesh deformation elements (the ``gospl`` plugin
    sends it; ASPECT's default Stokes velocity degree, 2, when an older
    build does not)."""
    global _degreeWarned
    if _aspectDeg is not None:
        return _aspectDeg
    if not _degreeWarned and _model().comm.Get_rank() == 0:
        print("[gospl-aspect] the gospl plugin did not send the degree of ASPECT's surface "
              "elements: taken as 2 (ASPECT's default Stokes velocity degree; rebuild the "
              "plugin, contrib/aspect, to send it)", flush=True)
    _degreeWarned = True
    return 2


def _aspectVertices():
    """2-D box: ASPECT's surface vertices along the profile (x, ASPECT's
    frame, sorted) and the degree of its elements. Each surface cell holds
    ``degree + 1`` support points, its two vertices at the ends, so the
    vertices are every ``degree``-th of the sorted nodes."""
    if _aspectNodes is None:
        raise ValueError("configure(profile_spacing='aspect' or smoothing='aspect'): ASPECT's "
                         "plugin did not send its surface nodes (use the gospl plugin, "
                         "contrib/aspect)")
    deg = _aspectDegree()
    x = np.unique(_aspectNodes[:, 0])
    if (len(x) - 1) % deg != 0:
        raise ValueError("ASPECT's %d surface nodes along the profile do not make cells of "
                         "degree %d" % (len(x), deg))
    return x[::deg], deg


def get_grid_x(dim):
    """x coordinates (m) of this rank's evaluation points: goSPL's owned
    nodes (box: + ``xy_offset``; shell: Cartesian on ASPECT's outer
    radius; 2-D box: the profile points, on goSPL's first rank)."""
    st = _model()
    st.setup(dim)
    return np.ascontiguousarray(st.points[:, 0])


def get_grid_y(dim):
    """y coordinates (m) of this rank's evaluation points (3-D)."""
    st = _model()
    st.setup(dim)
    return np.ascontiguousarray(st.points[:, 1])


def get_grid_z(dim):
    """z coordinates (m) of this rank's evaluation points (spherical shell)."""
    st = _model()
    st.setup(dim)
    return np.ascontiguousarray(st.points[:, 2])


def get_initial_topography(dim):
    """Initial topography (m) at this rank's evaluation points: goSPL's
    elevation minus ``datum``, or 0 with ``relative``."""
    st = _model()
    st.setup(dim)
    z = st.model.getField("elev")[st.own] - float(_cfg["datum"])
    if _cfg["relative"]:
        z = np.zeros_like(z)
    return st.toAspect(z)


def update_until(solution, aux):
    """
    ASPECT, each time step: run goSPL up to ASPECT's time with ASPECT's
    surface velocity and return the change of the topography (m) at this
    rank's evaluation points.

    :arg solution: ASPECT's solution at the evaluation points (``x
        velocity``, ``y velocity``, ``z velocity`` in m/s, ...)
    :arg aux: ``ASPECT model time`` (s), ``ASPECT timestep size`` (s), ...
    """
    st = _model()
    m = st.model
    clock = [time.time()]

    def phase(name):
        # verbose: each phase is announced when it starts, with the time of
        # the previous one, so a hang or a slow phase shows where it is
        if _cfg["verbose"] and st.comm.Get_rank() == 0:
            now = time.time()
            print("[gospl-aspect]   %s (previous phase %.2f s)" % (name, now - clock[0]),
                  flush=True)
            clock[0] = now

    global _restartSpinup, _freshStart
    phase("setup")
    st.setup(int(aux.get("ASPECT dimension", st.dim or 3)))
    t_aspect = float(aux["ASPECT model time"]) / YEAR
    step = float(aux.get("ASPECT timestep size", 0.0)) / YEAR
    if _freshStart:
        # first step after a restart without goSPL state: goSPL's clock
        # starts at the restart time (the start of this step), as after a
        # spin-up of that length
        _restartSpinup = max(float(_cfg["spinup"]), t_aspect - step)
        _freshStart = False
        if st.comm.Get_rank() == 0:
            print("[gospl-aspect] goSPL starts from its input at ASPECT time %.6g yr "
                  "(restart without goSPL state): spin-up %.6g yr"
                  % (t_aspect - step, _restartSpinup), flush=True)
    spinup = _spinup()
    t = t_aspect - spinup + float(_cfg["time_offset"])
    rsol = None
    if _cfg["record"] or _cfg["replay"]:
        if not st.coarse:
            raise ValueError("configure(record=/replay=) needs configure(exchange=...) "
                             "(a spherical shell or a 3-D box)")
        if "ASPECT timestep number" not in aux:
            raise ValueError("configure(record=/replay=): ASPECT did not pass its step number "
                             "(use the gospl plugin)")
        step_no = int(round(float(aux["ASPECT timestep number"])))
        if _cfg["record"]:
            phase("record ASPECT's velocity (step %d)" % step_no)
            _recordVelocity(st, solution, step_no, float(aux["ASPECT model time"]),
                            float(aux.get("ASPECT timestep size", 0.0)))
        else:
            phase("replay the recorded velocity (step %d)" % step_no)
            rsol = _replayVelocity(st, step_no, float(aux["ASPECT model time"]),
                                   float(aux.get("ASPECT timestep size", 0.0)))
    # spin-up: the part of this ASPECT step before `spinup` moves ASPECT's
    # surface with its own vertical velocity, goSPL frozen
    free = min(max(spinup - (t_aspect - step), 0.0), step)
    nstep = int(np.floor((t - m.tNow) / m.dt + 1.0e-6))
    nstep = min(nstep, int(np.floor((m.tEnd - m.tNow) / m.dt + 1.0e-6)))
    h0 = m.getField("elev")
    e0 = m.getField("erodep")
    t0 = m.tNow
    # relative coupling: goSPL's surface minus ASPECT's (the relief ASPECT's
    # surface does not hold, then what goSPL changed and ASPECT did not
    # receive), carried with the horizontal motion; its advection is not
    # returned
    r0 = None
    if _cfg["relative"] and not _cfg["advect_relief"]:
        r0 = m.getCarried(_RELIEF)
        if r0 is None:
            if st.relief is None and st.reliefMissing and st.comm.Get_rank() == 0:
                print("[gospl-aspect] the checkpoint holds no carried field (%s): goSPL's "
                      "elevation now is taken as goSPL's surface minus ASPECT's" % _RELIEF_FILE,
                      flush=True)
            r0 = h0 if st.relief is None else st.relief
            m.setCarried(_RELIEF, r0)
            st.relief = None
            r0 = m.getCarried(_RELIEF)
    sl0 = float(m.sealevel)
    ld = _cfg["load"]
    lf = float(_cfg["load_factor"])
    smo = bool(_cfg["smooth_motion"]) and r0 is not None and bool(_cfg["smoothing"])
    if ld is not None or lf != 1.0 or smo:
        m.movedErodep()                 # starts (or resets) the record
    fields = None
    # up, hd: this ASPECT's rates (the motion returned to ASPECT); upg, hdg:
    # the rates goSPL runs with (replay: the recorded run's)
    up = hd = None
    upg = hdg = None
    if free > 0.0:
        phase("spin-up: ASPECT's free surface over %.6g yr" % free)
        up, hd = st.rates(solution)
    if nstep >= 1:
        if _cfg["fields_hook"] is not None:
            phase("fields hook")
            fields = st.fields(solution)
            _cfg["fields_hook"](m, fields)
        phase("rates at goSPL's nodes")
        if up is None:
            up, hd = st.rates(solution)
        upg, hdg = (up, hd) if rsol is None else st.rates(rsol)
        target = m.tNow
        for _ in range(nstep):
            target += m.dt
        if m.advscheme == 0:
            phase("whole-mesh rates")
            upw, hdw = st.whole(upg), st.whole(hdg)
            phase("setTectonics")
            m.setTectonics(upsub=upw, hdisp=hdw, duration=target - m.tNow, whole=True)
            del upw, hdw
        else:
            phase("setTectonics")
            m.setTectonics(upsub=upg, hdisp=hdg)
        phase("goSPL to %.6g yr" % target)
        m.advance(target)
        m.flushTectonics()
    phase("change returned to ASPECT")
    # erosion/deposition moved by the horizontal motion over the interval
    # (read once: each call resets the record)
    edm = m.movedErodep() if (ld is not None or lf != 1.0 or smo) else None
    dh = m.getField("elev") - h0
    rel = None
    if r0 is not None:
        rel = m.getCarried(_RELIEF) - r0
        dh = dh - rel
    if smo and nstep >= 1:
        # goSPL's surface takes the tectonic change of ASPECT's part of it
        # (goSPL's change minus the advection of the carried field and the
        # erosion and deposition of the processes) smoothed, as ASPECT
        # receives it: its part below the exchange spacing is not resolved
        # by ASPECT's velocity and grows without bound where the surface
        # velocity converges (a trench). The returned change is unchanged
        # (smoothed below), so the carried field then gains only the
        # unsmoothed part of the erosion and deposition. Volume kept
        # (conservative smoothing).
        tec = dh - (m.getField("erodep") - e0 - edm)
        m.shiftElevation(st.smooth(tec) - tec)
    if free > 0.0:
        dh = dh + up * free
    delta = None
    if rsol is not None and nstep >= 1:
        # replay: ASPECT's own vertical motion, not the recorded one goSPL took
        delta = (up - upg) * (m.tNow - t0)
        dh = dh + delta
    vol = st.volume(dh[st.own])
    if not np.isfinite(vol):
        # vol is the same on every rank: all of them stop here
        raise RuntimeError("goSPL's change of the topography is not finite at ASPECT time "
                           "%.6g yr (goSPL %.6g -> %.6g yr): not returned to ASPECT"
                           % (t_aspect, t0, m.tNow))
    # split of the change: ASPECT's vertical velocity (goSPL steps and
    # spin-up), goSPL's erosion and deposition, and the rest (the horizontal
    # advection of the relief)
    vol_up = 0.0 if up is None else st.volume((up * (m.tNow - t0 + free))[st.own])
    vol_sed = st.volume((m.getField("erodep") - e0)[st.own])
    vol_rest = vol - vol_up - vol_sed
    vol_relief = 0.0 if rel is None else st.volume(rel[st.own])
    vol_load = 0.0
    if ld is not None and nstep >= 1:
        phase("load densities")
        if callable(ld["top_density"]):
            if fields is None:
                fields = st.fields(solution)
            rho_top = np.asarray(ld["top_density"](m, fields), dtype=np.float64)
        else:
            rho_top = np.full(m.lpoints, float(ld["top_density"]))
        from mpi4py import MPI

        bad = rho_top.shape != (m.lpoints,) or not np.all(np.isfinite(rho_top)) \
            or bool(np.any(rho_top <= 0.0))
        if st.comm.allreduce(bad, op=MPI.LOR):
            # the same decision on every rank: all of them stop here
            raise ValueError("load: top_density must be positive and finite on goSPL's "
                             "%d local nodes" % m.lpoints)
        off0 = off1 = None
        if delta is not None:
            off0 = np.zeros(m.lpoints) if st.offset is None else st.offset
            off1 = off0 + delta
        corr = _loadCorrection(m, ld, rho_top, h0, e0, sl0, factor=lf, off0=off0, off1=off1,
                               moved=rel, edm=edm)
        if off1 is not None:
            st.offset = off1
        dh = dh + corr
        vol_load = st.volume(corr[st.own])
    elif lf != 1.0 and nstep >= 1:
        # without load densities: goSPL's erosion and deposition (their
        # horizontal motion excluded) scaled by load_factor
        corr = (lf - 1.0) * (m.getField("erodep") - e0 - edm)
        dh = dh + corr
        vol_load = st.volume(corr[st.own])
    if _cfg["smoothing"]:
        dh = st.smooth(dh)
    if r0 is not None:
        # the carried field is goSPL's surface minus ASPECT's: it gains what
        # goSPL changed and ASPECT did not receive (the part of the erosion
        # and deposition the load correction does not pass on, the water
        # term, the spin-up and replay corrections), so that only the
        # horizontal motion of ASPECT's own surface is returned next time
        m.setCarried(_RELIEF, r0 + (m.getField("elev") - h0) - dh)
    out = dh[st.own]
    ret = st.toAspect(out)
    st.history.append({"aspect_time": t_aspect, "spinup": free, "gospl_from": t0, "gospl_to": m.tNow,
                       "steps": max(nstep, 0), "volume": vol, "volume_uplift": vol_up,
                       "volume_sediment": vol_sed, "volume_advection": vol_rest,
                       "volume_relief": vol_relief,
                       "volume_load": vol_load,
                       "volume_offset": 0.0 if delta is None else st.volume(delta[st.own]),
                       "volume_returned": (st.volumeReturned(ret) if st.coarse
                                           else st.volume(out))})
    phase("done")
    if _cfg["verbose"] and st.comm.Get_rank() == 0:
        print("[gospl-aspect] ASPECT t = %.6g yr: goSPL %.6g -> %.6g yr (%d steps)%s, "
              "volume change %.6g m3 (uplift %.6g, erosion/deposition %.6g, advection %.6g)"
              % (t_aspect, t0, m.tNow, max(nstep, 0),
                 ", spin-up %.6g yr" % free if free > 0.0 else "", vol, vol_up, vol_sed, vol_rest),
              flush=True)
    return ret


def _loadCorrection(m, ld, rho_top, h0, e0, sl0, factor=1.0, off0=None, off1=None, moved=None,
                    edm=None):
    """
    Change to add to goSPL's change of the topography so that ASPECT's top
    material (density ``rho_top``) carries the real load of the interval
    (``configure(load=...)``): the erosion and deposition of the surface
    processes ``e`` (``erodep`` change minus its horizontal motion) with
    their density, and the change of the sea's depth. Returns
    ``(rho_e e + rho_w dw) / rho_top - e`` on the local nodes. Rank-local.

    ``factor`` (``load_factor``) scales the load of ``e``: its mass and the
    water it displaces (the change of the sea's depth from ``e`` on the final
    surface); the rest of the water's change (ASPECT's own motion) is not
    scaled. ``off0``, ``off1`` (replay): ASPECT's surface minus goSPL's
    elevation at the start and the end of the interval, so that the sea's
    depth is measured on ASPECT's surface. ``moved`` (relative coupling):
    the horizontal motion of the carried relief over the interval (its change
    before the end-of-step update); the sea's depth at the start is measured
    on the starting surface carried with that motion, so that moving a relief
    ASPECT does not hold moves its water with it instead of loading ASPECT.
    """
    h1 = m.getField("elev")
    if moved is not None:
        h0 = h0 + moved
    sl1 = float(m.sealevel)
    e = m.getField("erodep") - e0 - (m.movedErodep() if edm is None else edm)
    if off0 is not None:
        h0 = h0 + off0
        h1 = h1 + off1
    wet = h0 < sl0
    rw = float(ld["water_density"])
    phi = float(ld["porosity"])
    # deposits: grains and their pores (water under the sea, air on land)
    rho_dep = (1.0 - phi) * float(ld["grain_density"]) + phi * rw * wet
    rho_e = np.where(e > 0.0, rho_dep, float(ld["eroded_density"]))
    load = rho_e * e
    if factor != 1.0:
        load = factor * load
    if ld["water"]:
        load += rw * (np.maximum(sl1 - h1, 0.0) - np.maximum(sl0 - h0, 0.0))
        if factor != 1.0:
            load += (factor - 1.0) * rw * (np.maximum(sl1 - h1, 0.0)
                                           - np.maximum(sl1 - (h1 - e), 0.0))
    return load / rho_top - e


_OFFSET_FILE = "aspect_adapter_offset.npy"
_RELIEF_FILE = "aspect_adapter_relief.npy"
_RELIEF = "aspect_relief"


def _recordVelocity(st, solution, n, t_s, dt_s):
    """``record``: ASPECT's velocity at all the exchange points (m/s) to
    ``<record>/v_<n>.npz`` (written by goSPL's first rank, then renamed, so a
    reader never sees half a file), and the points once. Collective."""
    import os

    v = np.column_stack([solution["x velocity"], solution["y velocity"], solution["z velocity"]])
    allv = st._gatherCoarse(v)
    if st.comm.Get_rank() == 0:
        d = _cfg["record"]
        os.makedirs(d, exist_ok=True)
        # the exchange points go with each step (ASPECT repeats step 0 after
        # each initial adaptive refinement, on more points every time: the file
        # of step 0 is the last pass, and points.npy follows it)
        pf = os.path.join(d, "points.npy")
        if not os.path.exists(pf) or np.load(pf, mmap_mode="r").shape != st.allPoints.shape:
            np.save(pf, st.allPoints)
        f = os.path.join(d, "v_%06d.npz" % n)
        tmp = os.path.join(d, "v_%06d.tmp.npz" % n)
        np.savez(tmp, v=allv, t=t_s, dt=dt_s, n=n, points=st.allPoints)
        os.replace(tmp, f)
    st.comm.Barrier()


def _replayVelocity(st, n, t_s, dt_s=0.0):
    """``replay``: the recorded velocity of ASPECT step ``n`` at this rank's
    exchange points, as ASPECT's ``solution`` gives it. Every rank reads the
    same file and takes the same decisions. Collective-safe.

    ASPECT repeats step 0 after each initial adaptive refinement, on more
    exchange points every time, and the recorded file of step 0 holds its last
    pass. A pass of step 0 (step size 0: nothing moves) on other points gets a
    zero velocity. Records written before the points were stored with each
    step keep in ``points.npy`` the points of the first pass; their points are
    then checked only where the counts agree."""
    import os

    d = _cfg["replay"]
    f = os.path.join(d, "v_%06d.npz" % n)
    if not os.path.exists(f):
        raise FileNotFoundError("replay: no recorded velocity for ASPECT step %d (%s): the "
                                "recorded run has not reached this step" % (n, f))
    with np.load(f) as r:
        v = np.array(r["v"], dtype=np.float64)
        tr = float(r["t"])
        pts = np.array(r["points"], dtype=np.float64) if "points" in r.files else None
    rank = st.comm.Get_rank()
    nloc = int(st.cstart[rank + 1] - st.cstart[rank])
    if v.shape != (st.nc, 3):
        if dt_s == 0.0 and abs(tr - t_s) <= 1.0:
            if rank == 0:
                print("[gospl-aspect] replay: ASPECT step %d on %d points, recorded on %d "
                      "(a pass before its last adaptive refinement, step size 0): zero "
                      "velocity" % (n, st.nc, len(v)), flush=True)
            z = np.zeros(nloc)
            return {"x velocity": z, "y velocity": z.copy(), "z velocity": z.copy()}
        raise ValueError("replay: %s holds %d points, this run exchanges at %d"
                         % (f, len(v), st.nc))
    if abs(tr - t_s) > 1.0:
        raise ValueError("replay: ASPECT step %d is at %.9g yr here and %.9g yr in the recorded "
                         "run (the two runs must take the same steps)" % (n, t_s / YEAR, tr / YEAR))
    if st._replayChecked != st.nc:
        if pts is None:
            pts = np.load(os.path.join(d, "points.npy"))
        scale = float(np.abs(st.allPoints).max())
        if pts.shape == st.allPoints.shape:
            if float(np.abs(pts - st.allPoints).max()) > 1.0e-9 * scale:
                raise ValueError("replay: the recorded run exchanged at other points (another "
                                 "ASPECT mesh or exchange)")
        elif rank == 0:
            print("[gospl-aspect] replay: %s/points.npy holds %d points (the first pass of an "
                  "older record), this run exchanges at %d: points not checked"
                  % (d, len(pts), st.nc), flush=True)
        st._replayChecked = st.nc
    blk = v[st.cstart[rank]:st.cstart[rank + 1]]
    return {"x velocity": blk[:, 0], "y velocity": blk[:, 1], "z velocity": blk[:, 2]}


def _ckptPath(info, key):
    import os

    return os.path.join(info["Output directory"], "%d" % int(info[key]))


def checkpoint_model_grid(info):
    """
    ASPECT checkpoint: goSPL's state at the current time, in
    ``<Output directory>/<Current checkpoint ID>/`` (the plugin passes
    ``<ASPECT output>/gospl_checkpoints/``), with `Model.checkpoint`. After a
    restart without goSPL state (`start_after_restart`) the spin-up in effect
    is saved with it (``aspect_adapter.json``), so that later restarts keep
    goSPL's clock.
    """
    import json
    import os

    st = _model()
    path = _ckptPath(info, "Current checkpoint ID")
    st.model.checkpoint(path)
    if st.comm.Get_rank() == 0:
        with open(os.path.join(path, _ADAPTER_STATE), "w") as f:
            json.dump({"spinup": _restartSpinup}, f)
    m = st.model
    # replay with load: the offset of ASPECT's surface; relative coupling:
    # the carried field (goSPL's surface minus ASPECT's). In input-mesh order (gathered on goSPL's first
    # rank), so a restart may change the number of goSPL ranks
    for arr, fname in ((st.offset, _OFFSET_FILE), (m.getCarried(_RELIEF), _RELIEF_FILE)):
        if arr is None:
            continue
        parts = st.comm.gather((m.getLocalIDs()[st.own], arr[st.own]), root=0)
        if st.comm.Get_rank() == 0:
            full = np.zeros(m.mpoints)
            for i, v in parts:
                full[i] = v
            np.save(os.path.join(path, fname), full)
            del full
    st.comm.Barrier()


def load_model_grid(info):
    """
    ASPECT restart (called after `initialize`, before the first time step):
    goSPL continues from the checkpoint ``<Output directory>/<Resume
    checkpoint ID>/`` (`Model(..., restart=...)`), with the spin-up of the run
    that wrote it.
    """
    import json
    import os

    global _restartSpinup
    path = _ckptPath(info, "Resume checkpoint ID")
    st = _model(restart=path)
    _resetRestartSpinup()
    off = os.path.join(path, _OFFSET_FILE)
    if os.path.exists(off):
        # each rank reads its own rows (memory-mapped)
        st.offset = np.array(np.load(off, mmap_mode="r")[st.model.getLocalIDs()],
                             dtype=np.float64)
    rf = os.path.join(path, _RELIEF_FILE)
    if os.path.exists(rf):
        st.relief = np.array(np.load(rf, mmap_mode="r")[st.model.getLocalIDs()],
                             dtype=np.float64)
    else:
        st.reliefMissing = True
    state = os.path.join(path, _ADAPTER_STATE)
    if os.path.exists(state):
        with open(state) as f:
            s = json.load(f).get("spinup")
        _restartSpinup = None if s is None else float(s)


def start_after_restart(info=None):
    """
    ASPECT restart from a checkpoint that holds no goSPL state (written by a
    run without goSPL, e.g. an ASPECT-alone spin-up with a free surface; the
    ``gospl`` plugin calls this instead of `load_model_grid`): goSPL starts
    from its input at the first step, and its clock from the restart time,
    as after a spin-up of that length (or the configured ``spinup`` if
    later). ASPECT's surface is the checkpoint's, so only changes can be
    exchanged: needs ``configure(relative=True)``.

    :arg info: unused (the plugin passes a dict)
    """
    global _freshStart
    if not _cfg["relative"]:
        raise ValueError("a restart from a checkpoint without goSPL state needs "
                         "configure(relative=True): ASPECT's surface is not goSPL's elevation")
    _resetRestartSpinup()
    _freshStart = True


def write_output():
    """goSPL writes its outputs itself, at its ``tout``."""
    return None


def finalize():
    """Destroy the goSPL model (PETSc objects) and write its end-of-run
    reports. Call it before MPI is finalised."""
    global _st
    if _st is None:
        return
    _st.destroy()
    _st.model.finalise()
    _st.model.destroy()
    _st = None
