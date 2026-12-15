import os
import sys
import petsc4py
import numpy as np

from mpi4py import MPI

from gospl import COMM, PCOMM
from scipy import spatial
from time import process_time

from gospl.tools.constants import INFLOW_COS, MISSING_DATA_SENTINEL, MISSING_LARGE_SENTINEL

if "READTHEDOCS" not in os.environ:
    from gospl._fortran import adveciioe
    from gospl._fortran import adveciioe2
    from gospl._fortran import advecupwind
    from gospl._fortran import fitedges
    from gospl._fortran import getrange
    from gospl._fortran import getfacevelocity

MPIrank = PCOMM.Get_rank()
MPIsize = PCOMM.Get_size()


class Tectonics(object):

    """
    This class defines how 2D and spherical mesh surfaces are changing given a set of horizontal and vertical rates.

    .. note::

        Three advection approaches are proposed, a standard upwind scheme, an Inflow-Implicit/Outflow-Explicit scheme and a semi-lagrangian approach based on nearest neighbour search based on a kdTree-search where interpolation is weighted by distance.
    """

    def __init__(self):
        """
        The initialisation of the `Tectonics` class.
        """

        self.hdisp = None
        self.tecNb = -1
        # tectonic rates set in memory by `setTectonics` (coupling): the
        # file events of the input are then ignored
        self._tecExternal = False
        # change of cumED made by horizontal motion since the last
        # `movedErodep` call (None until a driver asks for it)
        self._edMoved = None
        # fields that move with the surface (advection scheme or plate
        # interpolation) without any other change: `setCarried`/`getCarried`
        # (coupling); local arrays by name, same names on every rank
        self._carried = {}
        self._carryG = None
        self.paleoZ = None
        self.plateStep = False
        # `interp_remap` schedule (None when off): remap interval (yr), end of
        # the current event's motion, and its (file, key) to reload the
        # whole-mesh rates for a shorter last remap.
        self._remapT = None
        self._remapEnd = None
        self._remapSrc = None
        self._remapCur = None
        # Advection-scheme stratigraphy move (semi-Lagrangian, see
        # `_advectStratiScheme`): this rank's node velocities for the current
        # tectonic event and the cached departure-point tables (rebuilt per
        # event or when dt changes).
        self._stratVel = None
        self._stratAdv = None

        # Volcanic emplacement (`volcanic:` maps of the tectonic events, see
        # `_volcanicStep`): this rank's thickness map of each event that
        # overlaps the current step, loaded when the event starts and dropped
        # when it ends; and, with flexure on, the volcanic load accumulated
        # since the last flexure solve (m of equivalent `rhoc` material),
        # added to the erosion/deposition load by `applyFlexure`.
        self._volcSrc = {}
        self._volcParts = []
        self._volcKBlend = False
        self._volcEmplaced = 0.0
        self.volcLoad = None
        if getattr(self, "volcOn", False) and self.flexOn:
            self.volcLoad = np.zeros(self.lpoints)
        if getattr(self, "volcOn", False) and self.tecdata is not None:
            for nb in self.tecdata.index:
                opt = self.tecdata.at[nb, "vOpt"]
                if not isinstance(opt, str):
                    self._volcCheck(nb, opt)

        self.fiso = self.hGlobal.duplicate()

        # Cached horizontal-advection operator (FV upwind / IIOE). The matrix
        # coefficients depend only on the face velocities (refreshed when the
        # tectonic interval advances) and on `self.dt`, so within an interval at
        # fixed dt the operator is constant: build it once and reuse it, along
        # with its KSP (so the block-Jacobi PCSetUp is factorised once too).
        self._advMatLeft = None
        self._advMatRight = None
        self._advKSP = None
        self._advNbOut = None
        self._advDt = None
        self._advRebuild = True

        # Domain-edge nodes for the post-advection edge reset, INCLUDING ghost
        # copies. `advectBorders` (from `idBorders`) lists owned nodes only, so
        # at a partition seam along the domain edge an owned edge node's ghost
        # edge neighbour was not marked, kept its un-reset advected value, and
        # was averaged into the node's reset by `fitedges` -- a partition-
        # dependent edge (up to ~100 m at np=4 on flat_advect). Sync the owned
        # flag to the ghosts once (collective, flat models only: the condition
        # is mesh-global).
        self._advEdgeHalo = None
        if self.flatModel:
            flag = np.zeros(self.lpoints)
            flag[self.advectBorders] = 1.0
            self.tmpL.setArray(flag)
            self.localToGlobal(self.tmpL, self.tmp1)
            self.dm.globalToLocal(self.tmp1, self.tmpL)
            self._advEdgeHalo = np.where(self.tmpL.getArray() > 0.5)[0]
            self.tmpL.set(0.0)
            self.tmp1.set(0.0)
        # The edge nodes the post-advection reset re-extrapolates for the
        # current velocity (`_advResetNodes`, set with the face velocities)
        self._advReset = None
        # Edge rows of the advection operator: upwind along the edge
        # (`_advEdgeRows`, set with the face velocities)
        self._advEdgeUp = None

        return

    def getTectonics(self):
        """
        Finds the current tectonic regimes (horizontal and vertical) for the considered time interval.

        .. note::
            The approach here does not allow for mesh refinement in zones of convergence and thus can be limiting.

            Yet using a fixed mesh has one main advantage: the mesh and Finite Volume discretisation do not have to be rebuilt each time the mesh is advected.
        """

        if self._tecExternal:
            # rates set in memory (`setTectonics`): no file events
            if self.hdisp is not None and self.advscheme > 0:
                self._varAdvector()
            return

        if self.tecdata is None:
            return

        nb = self.tecNb
        if nb < len(self.tecdata) - 1:
            if self.tecdata.at[nb + 1, "start"] < self.tNow + self.dt:
                nb += 1

        if nb > self.tecNb or nb == -1:
            if nb == -1:
                nb = 0
            self._loadTecEvent(nb)

        # Perform advection based on the flow-Implicit/Outflow-Explicit
        # or a `first-order upwind implicitly scheme.
        if self.hdisp is not None and self.advscheme > 0:
            self._varAdvector()

        return

    def _loadTecEvent(self, nb):
        """
        Load the maps of tectonic event ``nb`` (uplift, horizontal rates,
        paleo-elevation) and set up its horizontal motion (`_horizontalRates`).
        Called by `getTectonics` when the event changes, and by a restart to
        reload the event that was active. Collective with ``advect: interp``.

        :arg nb: row of ``tecdata``
        """

        self.tecNb = nb
        # An event may carry no map at all (only start/end, e.g. to stop
        # the motion): `mdata` must exist for the `del` below.
        mdata = None
        if nb < len(self.tecdata.index) - 1:
            timer = self.tecdata.at[nb, "end"] - self.tecdata.at[nb, "start"]
        else:
            timer = self.tEnd - self.tecdata.at[nb, "start"]

        # Horizontal displacements
        # was iloc[nb, -1]; named access is safer — see AGENTS.md
        # Forcing DataFrame layout contract
        if self.tecdata.at[nb, "hMap"] != "empty":
            fname = self.tecdata.at[nb, "hMap"][0] + ".npz"
            mdata = np.load(fname)
            key = self.tecdata.at[nb, "hMap"][1]
            # Read the whole-mesh map once (each npz access re-reads it)
            # and keep only this rank's rows.
            hfull = mdata[key]
            self._horizontalRates(hfull[self.locIDs, :], hfull, timer,
                                  self.tecdata.at[nb, "start"],
                                  self.tecdata.at[nb, "end"], (fname, key))
            del hfull
        else:
            self.hdisp = None

        # Vertical displacements
        if self.tecdata.at[nb, "tMap"] != "empty":
            fname = self.tecdata.at[nb, "tMap"][0] + ".npz"
            mdata = np.load(fname)
            key = self.tecdata.at[nb, "tMap"][1]
            self.upsub = mdata[key][self.locIDs]
        else:
            self.upsub = None

        # Paleo-elevation fitting
        self.paleoZ = None
        if self.tecdata.at[nb, "zMap"] != "empty":
            fname = self.tecdata.at[nb, "zMap"][0] + ".npz"
            mdata = np.load(fname)
            key = self.tecdata.at[nb, "zMap"][1]
            if len(self.tecdata.at[nb, "zMap"]) == 3:
                self.paleoZ = mdata[key][self.locIDs]

        del mdata

        return

    def _volcanicStep(self):
        """
        Volcanic thickness emplaced on this rank's nodes during the step
        ``[tNow, tNow + dt]``: the sum over the tectonic events with a
        ``volcanic`` map of the map times the fraction of the event that falls
        in the step (the thickness is laid down uniformly in time between the
        event's ``start`` and ``end``, whatever the step, so the total is exact
        when the steps do not fall on the event times). Several events may
        overlap. Negative values of a map are ignored.

        With flexure on, the step's thickness times
        ``volcanic_density / rhoc`` is added to `volcLoad`, the volcanic load
        of the current flexure interval.

        Rank-local (no collective); whether it returns None depends only on the
        input and the time, the same on every rank. File events are ignored
        when the rates are set in memory (`setTectonics`).

        :return: thickness (m, local nodes) or None when nothing is emplaced
        """

        if not getattr(self, "volcOn", False) or self.tecdata is None or self._tecExternal:
            return None

        t0 = self.tNow
        t1 = self.tNow + self.dt
        thick = None
        self._volcParts = []
        for nb in self.tecdata.index:
            vmap = self.tecdata.at[nb, "vMap"]
            if isinstance(vmap, str):
                continue
            start = float(self.tecdata.at[nb, "start"])
            end = float(self.tecdata.at[nb, "end"])
            overlap = min(t1, end) - max(t0, start)
            if overlap <= 0.0:
                self._volcSrc.pop(nb, None)
                continue
            if nb not in self._volcSrc:
                mdata = np.load(vmap[0] + ".npz")
                vth = np.asarray(mdata[vmap[1]][self.locIDs], dtype=np.float64).reshape(-1)
                del mdata
                self._volcSrc[nb] = np.maximum(vth, 0.0)
            dz = self._volcSrc[nb] * (overlap / (end - start))
            self._volcParts.append((nb, dz))
            thick = dz if thick is None else thick + dz
            if self.volcLoad is not None:
                self.volcLoad += dz * (float(self.tecdata.at[nb, "vRho"]) / self.flex_rhos)

        return thick

    def _volcCheck(self, nb, opt):
        """
        Check the recording options of volcanic event ``nb`` against the
        strata, provenance and geochemistry blocks (all read by now) and
        resolve the lithology name to its index (``opt["lit"]``: -1 for the
        coarse clastic remainder). Raises on every rank alike.
        """
        lit = opt.get("lithology")
        if lit is not None:
            if self.stratNb == 0 or not getattr(self, "stratLith", False):
                raise ValueError(
                    "Tectonic event %d: volcanic_lithology needs the stratigraphy "
                    "with lithologies (strata: dual: True, and a lithologies list "
                    "for a volcanic lithology)." % nb)
            if lit == "coarse":
                opt["lit"] = -1
            elif lit in self.litName:
                opt["lit"] = self.litName.index(lit)
            else:
                raise ValueError(
                    "Tectonic event %d: volcanic_lithology '%s' is not a lithology "
                    "(coarse, %s)." % (nb, lit, ", ".join(self.litName)))
        if opt.get("K") is not None:
            self._volcKBlend = True
        if opt.get("class") is not None:
            if not getattr(self, "provOn", False):
                raise ValueError(
                    "Tectonic event %d: volcanic_class needs a provenance block." % nb)
            if opt["class"] >= self.provNb:
                raise ValueError(
                    "Tectonic event %d: volcanic_class %d is not a provenance class "
                    "(0 to %d)." % (nb, opt["class"], self.provNb - 1))
        if opt.get("pool") is not None:
            if not getattr(self, "gwGeochemOn", False):
                raise ValueError(
                    "Tectonic event %d: volcanic_pool needs the groundwater "
                    "geochemistry (groundwater: geochem:)." % nb)
            if len(opt["pool"]) != int(self.gwNspecies):
                raise ValueError(
                    "Tectonic event %d: volcanic_pool needs one value per "
                    "geochemistry species (%d), got %d." % (nb, int(self.gwNspecies),
                                                           len(opt["pool"])))

    def _volcanicRecord(self):
        """
        Record the volcanic material emplaced this step (`_volcParts`, set by
        `_volcanicStep`), after the surface has been raised by it:

        - ``volcanic_pool``: adds ``thickness * cell area * pool[k]`` to the
          weatherable source pool of each geochemistry species
          (``gwSourcePool``), the fresh rock its weathering draws from;
        - ``volcanic_lithology``: lays the thickness in the current
          stratigraphic layer as that lithology (`deposeStrat` with a one-hot
          composition), with the erodibility multiplier ``volcanic_K`` while
          in place and the provenance class ``volcanic_class`` (the bedrock
          ``source_class`` without it). The sediment composition carried
          between steps (``depoFineFrac``, ``litShare``, ``depoProvFrac``,
          ``_lastDepoProvFrac``) and the deposit budgets are restored: the
          emplacement is a source, like the bedrock, not a deposit of routed
          sediment (its volume is in ``_volcEmplaced``).

        Collective when a lithology is recorded (`deposeStrat` syncs the halo);
        whether it is depends only on the input and the time. Scratch Vecs:
        ``self.tmp``/``self.tmpL`` hold the last deposit on exit.
        """
        for nb, dz in self._volcParts:
            opt = self.tecdata.at[nb, "vOpt"]
            if isinstance(opt, str):
                continue
            if opt.get("pool") is not None:
                self.gwSourcePool += (dz * self.larea)[:, None] * np.asarray(opt["pool"])[None, :]
            if opt.get("lithology") is None:
                continue
            lit = opt["lit"]
            keep = {"depoFineFrac": self.depoFineFrac.copy()}
            for name in ("litShare", "depoProvFrac", "_lastDepoProvFrac"):
                v = getattr(self, name, None)
                keep[name] = None if v is None else v.copy()
            budgets = {}
            for name in ("_litDeposited", "_provDeposited", "_fineDeposited"):
                v = getattr(self, name, None)
                if v is not None:
                    budgets[name] = np.array(v, dtype=np.float64, copy=True) \
                        if not np.isscalar(v) else v
            fine = lit >= 0 and self.litFine[lit]
            self.depoFineFrac[:] = 1.0 if fine else 0.0
            if self.litShare is not None:
                self.litShare[:] = 0.0
                if lit >= 0:
                    self.litShare[lit][:] = 1.0
            if getattr(self, "provOn", False):
                self.depoProvFrac[:] = 0.0
                cls = opt.get("class")
                if cls is not None:
                    self.depoProvFrac[:, cls] = 1.0
                else:
                    self.depoProvFrac[np.arange(self.lpoints), self.source_class] = 1.0
            self.tmpL.setArray(dz)
            self.localToGlobal(self.tmpL, self.tmp)
            self.deposeStrat(kdep=opt.get("K") if opt.get("K") is not None else 1.0)
            for name, v in budgets.items():
                if isinstance(v, np.ndarray) and isinstance(getattr(self, name), list):
                    setattr(self, name, list(v))
                else:
                    setattr(self, name, v)
            for name, v in keep.items():
                if v is not None:
                    setattr(self, name, v)
            own = self.inIDs == 1
            self._volcEmplaced += float(np.sum((dz * self.larea)[own]))

    def setTectonics(self, upsub=None, hdisp=None, duration=None, whole=False):
        """
        Set the tectonic rates from memory (coupling with another code)
        instead of the ``tectonics`` events of the input file, from the next
        time step on. Call it between steps (`Model.runStep` /
        `Model.advance`), on EVERY rank (collective with ``advect: interp``).
        The rates hold until the next call; once it is called, the file events
        (and their ``zfit`` maps) are ignored for the rest of the run.

        :arg upsub: vertical rate (m/yr): an array of this rank's nodes in
            local order (``lpoints``, see `Model.getLocalIDs`), or of the
            whole input mesh with ``whole=True``; ``None``: no vertical motion
        :arg hdisp: horizontal rate (m/yr), ``(n, 3)``: ``(vx, vy, 0)`` on a
            flat mesh, the Cartesian velocity on a sphere; same layout as
            ``upsub``; ``None``: no horizontal motion. With ``advect: interp``
            it must be the whole mesh (``whole=True``, the same array on every
            rank) and ``duration`` is required: the motion is applied as one
            displacement (or in ``interp_remap`` remaps) over
            ``[tNow, tNow + duration]``
        :arg duration: length of the interval (yr), ``advect: interp`` only;
            a whole number of time steps (the displacement is applied at the
            step that starts at ``tNow + duration``). Without ``advect`` in the
            input the Eulerian ``upwind`` scheme moves the surface
        :arg whole: the arrays cover the whole input mesh (input order)
        """

        def _local(a, ncol):
            if a is None:
                return None
            a = np.asarray(a, dtype=np.float64)
            n = self.mpoints if whole else self.lpoints
            shape = (n,) if ncol == 1 else (n, ncol)
            if a.shape != shape:
                raise ValueError(
                    "setTectonics: expected an array of shape %s (%s), got %s"
                    % (shape, "whole mesh" if whole else "local nodes", a.shape))
            return a[self.locIDs] if whole else a.copy()

        # `advect: interp`: the displacement of an interval that ends now is
        # applied at the start of the next step; apply it before it is replaced
        self.flushTectonics()

        self._tecExternal = True
        self.paleoZ = None
        self.upsub = _local(upsub, 1)

        # stop the motion of a previous event (file or memory)
        self.plateStep = False
        self._remapT = None
        self.hdisp = None
        self._stratVel = None
        self._stratAdv = None
        if hdisp is None:
            return

        hloc = _local(hdisp, 3)
        if self.advscheme == 0:
            if not whole:
                raise ValueError(
                    "setTectonics: advect 'interp' needs the whole-mesh rates (whole=True)")
            if duration is None or duration <= 0:
                raise ValueError("setTectonics: advect 'interp' needs a duration > 0")
            nstep = int(round(duration / self.dt))
            if nstep < 1:
                raise ValueError("setTectonics: duration shorter than a time step")
            # the end time as the steps will reach it (tNow + dt + dt ...), so
            # the displacement triggers on exactly that step
            end = self.tNow
            for _ in range(nstep):
                end += self.dt
            hfull = np.asarray(hdisp, dtype=np.float64)
            self._horizontalRates(hloc, hfull, end - self.tNow, self.tNow, end, hfull)
        else:
            self._horizontalRates(hloc, None, duration, self.tNow, None, None)

        return

    def _horizontalRates(self, hloc, hfull, timer, start, end, src):
        """
        Set the horizontal velocity of a tectonic event (from a file event in
        `getTectonics` or from `setTectonics`).

        With `advect: interp` the interpolation tables of the event's motion
        are built here (whole-mesh rates `hfull`, collective); with the
        Eulerian schemes the face velocities of this rank's nodes (`hloc`).

        :arg hloc: (lpoints, 3) rates of this rank's nodes (m/yr)
        :arg hfull: (mpoints, 3) whole-mesh rates (`advect: interp` only)
        :arg timer: duration of the event's motion (yr)
        :arg start: start time of the event (yr)
        :arg end: time at which a single interpolation remap is applied (yr)
        :arg src: `(npz file, key)` or the whole-mesh array, to reload the
            rates for a shorter last remap (`interp_remap`)
        """

        self.hdisp = hloc
        # In case of advection based on interpolation from plate position
        if self.advscheme == 0:
            tsub = self._remapInterval(hfull, timer)
            self.plateStep = True
            if tsub is None:
                self._remapT = None
                self._readAdvectionData(hfull, timer)
                self.plateTimer = end
            else:
                # Apply the event's motion in remaps of `tsub` years
                # (tables for a v*tsub displacement, reused at each
                # remap; see updatePaleoZ / _nextRemap).
                self._remapT = tsub
                self._remapEnd = start + timer
                self._remapSrc = src
                self._readAdvectionData(hfull, tsub)
                self._remapCur = tsub
                # first remap time after now (a restart resumes the
                # schedule; a remap at tNow was done before its output)
                k = int(np.floor((self.tNow - start) / tsub + 1.0e-9)) + 1
                self.plateTimer = min(start + k * tsub, self._remapEnd)
                first = self.plateTimer - (start + (k - 1) * tsub)
                if abs(first - tsub) > 1.0e-6 * self.dt:
                    self._readAdvectionData(hfull, first)
                    self._remapCur = first
        else:
            # Get the velocity from the input file.
            nodeVel = np.zeros((self.lpoints, 3))
            if self.cyclicBC:
                # Cyclic 2D model: the mesh is a cylinder. The user keeps
                # supplying the displacement in the flat (vx, vy) frame
                # (as for a planar model); map it onto the cylinder
                # tangent so the periodic-axis component advects AROUND
                # the seam instead of pushing radially through it.
                nodeVel = self._cylinderVelocity(self.hdisp)
            elif self.flatModel:
                # Planar 2D model: the displacement lives in the (x, y)
                # plane (the z component is zero).
                nodeVel[:, :2] = self.hdisp[:, :2]
            else:
                nodeVel = self.hdisp.copy()
            # Store velocity on voronoi edges and dot product based on
            # vecocity vector and face normals. The face velocities just
            # changed, so the cached advection operator must be rebuilt.
            getfacevelocity(self.lpoints, nodeVel)
            self._advRebuild = True
            # the edge nodes the reset re-extrapolates for this velocity
            # (collective; flat models only, a mesh-global condition)
            if self.flatModel:
                self._advReset = self._advResetNodes(nodeVel)
                self._advEdgeUp = self._advEdgeRows(nodeVel)
            # The stratigraphy moves with the same node velocity.
            self._stratVel = nodeVel.copy()
            self._stratAdv = None

        return

    def _cylinderDisplace(self, coords, hdisp, t):
        """
        Move points on the cylinder of a cyclic (periodic) 2D model by a flat
        ``(vx, vy)`` displacement rate over time ``t``, EXACTLY: the periodic
        component turns the point around the cylinder axis by ``v*t/r``, the
        other one shifts it along the axis. This is the flat translation in the
        unwrapped frame, wrapped across the seam; a straight step along the
        tangent (`_cylinderVelocity` * t) would leave the surface by ~(v t)^2/2r.
        Same axis conventions as `_cylinderVelocity`.

        :arg coords: (n, 3) points on the cylinder
        :arg hdisp: (n, >=2) flat displacement rates (vx, vy)
        :arg t: time (negative for a departure point)
        :return: (n, 3) displaced points
        """

        out = np.array(coords, dtype=np.float64, copy=True)
        if self.east == 2 or self.west == 2:
            a, b, ax, va, vax = 0, 2, 1, hdisp[:, 0], hdisp[:, 1]
        else:
            a, b, ax, va, vax = 1, 2, 0, hdisp[:, 1], hdisp[:, 0]
        rad = np.sqrt(out[:, a] ** 2 + out[:, b] ** 2)
        safe = np.where(rad > 0.0, rad, 1.0)
        ang = np.arctan2(out[:, b], out[:, a]) + va * t / safe
        out[:, a] = rad * np.cos(ang)
        out[:, b] = rad * np.sin(ang)
        out[:, ax] += vax * t
        return out

    def _cylinderVelocity(self, hdisp):
        """
        Map a flat ``(vx, vy)`` horizontal displacement onto the tangent of the
        cylinder used for a cyclic (periodic) 2D model.

        A cyclic mesh is a cylinder: the periodic flat axis is wrapped into a
        circle lying in the plane that contains the synthetic ``z`` dimension,
        while the other flat axis stays the (straight) cylinder axis. A flat
        velocity in the periodic direction must therefore become a velocity
        *around* the cylinder — tangent to that circle (the local ``θ̂``) — not a
        Cartesian translation, which would push radially through the surface and
        be discarded by the face-normal dot product. The non-periodic component
        is unchanged (it is already tangent, along the cylinder axis).
        """

        coords = self.lcoords
        vel = np.zeros((self.lpoints, 3))
        if self.east == 2 or self.west == 2:
            # Periodic in x -> circle in (x, z), cylinder axis = y.
            rad = np.sqrt(coords[:, 0] ** 2 + coords[:, 2] ** 2)
            rad[rad == 0.0] = 1.0
            cos, sin = coords[:, 0] / rad, coords[:, 2] / rad
            vel[:, 0] = -hdisp[:, 0] * sin   # around-seam component (θ̂)
            vel[:, 2] = hdisp[:, 0] * cos
            vel[:, 1] = hdisp[:, 1]          # axial component (unchanged)
        else:
            # Periodic in y -> circle in (y, z), cylinder axis = x.
            rad = np.sqrt(coords[:, 1] ** 2 + coords[:, 2] ** 2)
            rad[rad == 0.0] = 1.0
            cos, sin = coords[:, 1] / rad, coords[:, 2] / rad
            vel[:, 1] = -hdisp[:, 1] * sin   # around-seam component (θ̂)
            vel[:, 2] = hdisp[:, 1] * cos
            vel[:, 0] = hdisp[:, 0]          # axial component (unchanged)
        return vel

    def _buildAdvecMat(self, iioe, lCoeffs, rCoeffs=None):
        """
        Build the advection operator(s) from the per-cell FV coefficients
        ``(lpoints, 1+maxnb)`` (col 0 = diagonal, cols ``1..maxnb`` = neighbour
        entries for ``self.FVmesh_ngbID``) in a single-pass CSR assembly
        (``_assembleDiffMatCSR``) rather than a sum of ``maxnb`` matrices
        with ``axpy``.

        :arg iioe: True for the IIOE scheme (build both left/right operators);
            False for the implicit upwind scheme (left operator only).
        :arg lCoeffs: left (implicit) coefficients.
        :arg rCoeffs: right (explicit) coefficients (IIOE only).

        :return: ``(advMat_left, advMat_right)`` if ``iioe`` else ``advMat_left``.
        """

        if self.flatModel:
            # Pin the (non-periodic) domain edges with a Dirichlet row. A cyclic
            # seam stays free so material advects across it (advectBorders
            # excludes the seam nodes).
            lCoeffs[self.advectBorders, 1:] = 0.0
            lCoeffs[self.advectBorders, 0] = 1.0
            if iioe:
                rCoeffs[self.advectBorders, 1:] = 0.0
                rCoeffs[self.advectBorders, 0] = 1.0
            # The edge rows carry the field along the edge: implicit upwind
            # from the upstream edge neighbour (`_advEdgeRows`), so the
            # relief of an edge the motion runs along moves with it
            if self._advEdgeUp is not None:
                rows, cols, rate = self._advEdgeUp
                c = rate * self.dt
                lCoeffs[rows, 0] = 1.0 + c
                lCoeffs[rows, 1 + cols] = -c

        advMat_left = self._assembleDiffMatCSR(lCoeffs)
        if iioe:
            advMat_right = self._assembleDiffMatCSR(rCoeffs)
            return advMat_left, advMat_right
        return advMat_left

    def _advSolve(self, rhs, sol):
        """
        Solve one advection system with the cached operator + KSP. ``sol`` must
        carry the warm-start guess on entry (the field's pre-advection value),
        which is close to the solution since advection moves it only slightly.
        Falls back to the fgmres/asm solver if the cached KSP diverges.
        """

        ksp = self._advKSP
        ksp.solve(rhs, sol)
        if ksp.getConvergedReason() < 0:
            sol = self._solve_KSP2(self._advMatLeft, rhs, sol)

        return sol

    def _advectorIIOE2(self, gvec, vL, newv, vmin, vmax, nbOut):
        """
        Perform the advection for the Inflow-Implicit/Outflow-Explicit Scheme 2:
        an anti-diffusion correction applied where the Scheme-1 result
        (``newv``) over/undershoots the local neighbourhood range
        ``[vmin, vmax]``. The correction operator depends on the per-field range,
        so it is built fresh each call (not cached) and writes the corrected
        result back into ``self.tmp``.

        :arg gvec: the field's pre-advection global Vec (the explicit operator
            multiplies THIS field, not ``self.hGlobal``, so the correction is
            right for cumED/flexure/soil).
        :arg vL: the field's pre-advection local array.
        :arg newv: the Scheme-1 advected local array.
        :arg vmin, vmax: local neighbourhood min/max of the pre-advection field.
        :arg nbOut: outflow-neighbour count from ``adveciioe``.
        """

        # `newv` is a view into `self.tmpL`, which is reused below: keep a copy
        # of the Scheme-1 result for the mass-neutral correction.
        newv = np.array(newv, copy=True)
        diffmax = newv - vmax
        diffmax[diffmax < 0] = 0.
        diffmin = newv - vmin
        diffmin[diffmin > 0] = 0.
        diff = np.abs(diffmax) + np.abs(diffmin)
        # Sum the overshoot into `tmp1` (NOT `tmp`): `tmp` still holds the
        # Scheme-1 advected field, which is the result to keep when there is no
        # overshoot (excess == 0). Clobbering it here would leave the field as
        # the all-zero `diff` and zero the elevation on every no-overshoot step.
        self.tmpL.setArray(diff)
        self.localToGlobal(self.tmpL, self.tmp1)
        excess = self.tmp1.sum()

        if excess > 0.:
            # Owner-synced area (self.larea, halo-exchanged at mesh build) for
            # the same reason as vmin/vmax/nbOut: see adveciioe2's header.
            lCoeffs, rCoeffs = adveciioe2(self.lpoints, self.dt, nbOut, vL, vmin,
                                          vmax, self.larea)
            advMat_left2, advMat_right2 = self._buildAdvecMat(True, lCoeffs, rCoeffs)
            advMat_right2.mult(gvec, self.tmp1)
            self._solve_KSP(True, advMat_left2, self.tmp1, self.tmp)
            advMat_left2.destroy()
            advMat_right2.destroy()
            self._iioe2MassNeutral(newv, vmin, vmax)

        return

    def _iioe2Halo(self, arr):
        """
        Replace the ghost entries of a local per-node array with their owners'
        values (local -> global -> local). COLLECTIVE.

        Scratch Vecs: ``self.tmpL`` and ``self.tmp1`` (left holding ``arr``'s
        synced copy); callers must not have live data in them.
        """
        self.tmpL.setArray(arr)
        self.localToGlobal(self.tmpL, self.tmp1)
        self.dm.globalToLocal(self.tmp1, self.tmpL)
        return self.tmpL.getArray().copy()

    def _iioe2MassNeutral(self, newv, vmin, vmax, maxit=4):
        r"""
        Make the IIOE2 correction mass-neutral with respect to Scheme 1.

        The IIOE schemes are written in difference form with the inflow side of
        each face implicit and the outflow side explicit. Summed over the mesh,
        the face terms leave a telescoping boundary flux plus
        :math:`-\sum_f (\theta^{out}_f - \tfrac12)(\Delta_f^{n+1} - \Delta_f^n)`.
        With the uniform :math:`\theta = \tfrac12` of Scheme 1 that term
        vanishes, so Scheme 1 conserves the field's volume; Scheme 2's limiter
        moves :math:`\theta^{out}_f` away from 1/2 wherever it acts, and the
        term does not (measured: 7.5e-4 of the volume lost on a 20 km
        translation, vs 1e-5 for Scheme 1).

        Scheme 2 is a limited anti-diffusive correction of Scheme 1, so, as in
        flux-corrected transport, the correction ``u2 - u1`` should only
        REDISTRIBUTE the field. This removes its net volume ``D``, spreading
        ``-D`` over the cells the correction changed in proportion to
        ``|u2 - u1|`` (local, no effect where the limiter did not act), and
        clips to the neighbourhood bounds ``[vmin, vmax]`` so no new extrema
        appear; what clipping removes is redistributed again (``maxit``
        passes).

        COLLECTIVE: the volume sums are global ``allreduce`` calls reached on every
        rank (the loop trip count depends only on those global sums).

        Scratch Vecs: reads the IIOE2 result from ``self.tmp`` and writes the
        corrected result back to it; uses ``self.tmpL`` as the local view.

        :arg newv: Scheme-1 advected local array (``u1``)
        :arg vmin, vmax: local neighbourhood bounds of the pre-advection field
        :arg maxit: redistribution passes after clipping
        """

        self.dm.globalToLocal(self.tmp, self.tmpL)
        u2 = self.tmpL.getArray().copy()
        own = self.inIDs == 1
        area = self.larea
        # Bounds the corrected field must respect: the limiter's target range,
        # widened to include the Scheme-1 value (Scheme 1 itself may lie
        # slightly outside it, and u1 is always an admissible value).
        lo = np.minimum(vmin, newv)
        hi = np.maximum(vmax, newv)
        u1mass = COMM.allreduce(float(np.sum(area[own] * newv[own])),
                                          op=MPI.SUM)
        for _ in range(maxit):
            corr = u2 - newv
            D = COMM.allreduce(float(np.sum(area[own] * u2[own])),
                                         op=MPI.SUM) - u1mass
            w = np.abs(corr)
            W = COMM.allreduce(float(np.sum(area[own] * w[own])),
                                         op=MPI.SUM)
            # Global quantities: every rank takes the same branch.
            if W <= 0.0 or abs(D) <= 1.0e-12 * max(abs(u1mass), 1.0e-300):
                break
            u2 = np.clip(u2 - D * w / W, lo, hi)

        self.tmpL.setArray(u2)
        self.localToGlobal(self.tmpL, self.tmp)

        return

    def _varAdvector(self):
        """
        Perform the advection of elevation, erosion (and flexure and soil production if defined) by solving the advection equation based on the finite volume space discretization and a semi-implicit temporal discretization. 
        
        The approach relies on an Inflow-Implicit/Outflow-Explicit scheme following the work from `Mikula & Ohlberger, 2014 <https://www.math.sk/mikula/mo-FVCA6.pdf>`_ or a `first-order upwind implicitly scheme <https://www.sciencedirect.com/science/article/pii/S0168927414001032>`_ depending on the user configuration.

        .. note::

           Here, the outflow from a cell is treated explicitly while inflow is treated implicitly.

            Since the matrix of the system is determined by the inflow fluxes it is a M-matrix yielding favourable solvability and stability properties.

        .. important::

            The method allows for large time steps without losing too much stability and precision.

            It is formally second order accurate in space and time for 1D advection problems with variable velocity. In addition, numerical experiments indicate its second order accuracy for smooth solutions in general.

        .. note::

            Velocity at the face is taken to be the linear interpolation for each vertex (in a vertex-centered discretisation the dual of the delaunay triangulation (i.e. the voronoi mesh has its edges intersecting the middle of the nodes edges)).

            Similarly, we consider that the advected variables at the face are defined by linear interpolation from each connected vertex.
        """

        t0 = process_time()
        iioe = self.advscheme != 1

        # Build (or reuse) the cached advection operator + KSP. The coefficients
        # depend only on the face velocities (refreshed on tectonic-interval
        # change, which sets `_advRebuild`) and on `self.dt`, so within an
        # interval at fixed dt the operator is constant: assemble it once and
        # reuse it (and its block-Jacobi PCSetUp) across every step.
        if self._advRebuild or self._advDt != self.dt:
            if self._advMatLeft is not None:
                self._advMatLeft.destroy()
            if self._advMatRight is not None:
                self._advMatRight.destroy()
                self._advMatRight = None
            if iioe:
                self._advNbOut, lCoeffs, rCoeffs = adveciioe(self.lpoints, self.dt)
                if self.advscheme == 3:
                    # IIOE2 reads a GHOST neighbour's outflow-face count when it
                    # builds an owned row (thetain = 1 - thetaout of the
                    # neighbour); a ghost's local count is truncated, so take
                    # the owner's. Collective; the branch is config-global.
                    self._advNbOut = np.rint(self._iioe2Halo(
                        self._advNbOut.astype(np.float64))).astype(self._advNbOut.dtype)
                self._advMatLeft, self._advMatRight = self._buildAdvecMat(
                    True, lCoeffs, rCoeffs
                )
            else:
                lCoeffs = advecupwind(self.lpoints, self.dt)
                self._advMatLeft = self._buildAdvecMat(False, lCoeffs)
            if self._advKSP is None:
                self._advKSP = self._makeDiffusionKSP("advect_")
            self._advKSP.setOperators(self._advMatLeft, self._advMatLeft)
            self._advDt = self.dt
            self._advRebuild = False

        nbOut = self._advNbOut if iioe else None

        # Each field is advected the same way; only the boundary-edge treatment
        # differs (elevation/cumED are re-extrapolated, flexure/soil are not).
        self._advectField(self.hGlobal, iioe, nbOut)
        self.dm.globalToLocal(self.hGlobal, self.hLocal)
        self._resetEdges(self.hLocal, self.hGlobal, MISSING_DATA_SENTINEL)

        # cumED uses the large-magnitude sentinel (consistent with
        # `_advectPlates`): cumulative erosion/deposition can exceed the
        # MISSING_DATA_SENTINEL magnitude, so a smaller marker could collide.
        ed0 = None if self._edMoved is None else self.cumEDLocal.getArray().copy()
        self._advectField(self.cumED, iioe, nbOut)
        self.dm.globalToLocal(self.cumED, self.cumEDLocal)
        self._resetEdges(self.cumEDLocal, self.cumED, MISSING_LARGE_SENTINEL)
        if ed0 is not None:
            self._edMoved += self.cumEDLocal.getArray() - ed0

        # Fields carried with the surface (`setCarried`): advected as the
        # elevation, without its edge reset. The names are the same on every
        # rank (`setCarried` is called on all of them): collective-safe.
        for name in sorted(self._carried):
            self._advectCarried(name, iioe, nbOut)

        # Flexural isostasy (carried in the numpy `localFlex`; no edge reset).
        if self.flexOn:
            self.tmpL.setArray(self.localFlex)
            self.localToGlobal(self.tmpL, self.fiso)
            self._advectField(self.fiso, iioe, nbOut)
            self.dm.globalToLocal(self.fiso, self.tmpL)
            self.localFlex = self.tmpL.getArray().copy()

        # Soil thickness (no edge reset; clamped to a physical range after).
        if self.cptSoil:
            self._advectField(self.Gsoil, iioe, nbOut)
            self.dm.globalToLocal(self.Gsoil, self.Lsoil)
            lsoil = self.Lsoil.getArray().copy()
            np.clip(lsoil, 0.0, self.soil_transition, out=lsoil)
            self.Lsoil.setArray(lsoil)
            self.localToGlobal(self.Lsoil, self.Gsoil)

        # Stratigraphic record (moved semi-Lagrangian, after the surface).
        # stratNb/stratStep are identical on every rank: collective-safe.
        if self.stratNb > 0 and self.stratStep > 0:
            self._advectStratiScheme()

        if MPIrank == 0 and self.verbose:
            print(
                "Compute Advection Processes (%0.02f seconds)" % (process_time() - t0),
                flush=True,
            )

        return

    def _advectField(self, gvec, iioe, nbOut):
        """
        Advect one global field Vec **in place** with the cached advection
        operator (and, for IIOE Scheme 2, the anti-diffusion correction).

        The field's current value is used as the warm-start guess (advection
        moves it only slightly, so this converges in very few iterations).

        Scratch used: ``self.tmp`` (solution), ``self.tmp1`` (RHS), ``self.tmpL``
        (local views for the Scheme-2 range/correction).

        :arg gvec: global field Vec (overwritten with the advected field).
        :arg iioe: True for the IIOE schemes, False for implicit upwind.
        :arg nbOut: outflow-neighbour count (IIOE Scheme 2 only; else None).
        """

        if iioe and self.advscheme == 3:
            # Neighbourhood min/max of the pre-advection field for Scheme 2.
            self.dm.globalToLocal(gvec, self.tmpL)
            fL = self.tmpL.getArray().copy()
            fmin, fmax = getrange(self.lpoints, fL)
            # A ghost node's neighbourhood range is computed over its truncated
            # local stencil; IIOE2 reads it for owned rows (via the ghost's
            # thetaout), so replace it with the owner's value. Collective
            # (reached by every rank: advscheme is a config scalar).
            fmin = self._iioe2Halo(fmin)
            fmax = self._iioe2Halo(fmax)

        gvec.copy(result=self.tmp)            # warm-start guess
        if iioe:
            self._advMatRight.mult(gvec, self.tmp1)
            self._advSolve(self.tmp1, self.tmp)
            if self.advscheme == 3:
                self.dm.globalToLocal(self.tmp, self.tmpL)
                self._advectorIIOE2(gvec, fL, self.tmpL.getArray(), fmin, fmax, nbOut)
        else:
            self._advSolve(gvec, self.tmp)

        self.tmp.copy(result=gvec)

        return

    def _advectCarried(self, name, iioe, nbOut):
        """
        Advect one field registered with `setCarried` with the elevation's
        cached operator, without the flat-model edge reset: the reset
        re-extrapolates the edge nodes at every step, with or without motion,
        and it is goSPL's own treatment of its surface (the elevation and
        the cumulative erosion and deposition get it together), not a motion
        of the carried field. Collective.

        Scratch used: ``self.tmpL`` (and ``self.tmp``/``self.tmp1`` through
        `_advectField`); ``self._carryG`` holds the field (allocated on first
        use, destroyed in ``destroy_DMPlex``).

        :arg name: name of the carried field
        :arg iioe: True for the IIOE schemes, False for implicit upwind.
        :arg nbOut: outflow-neighbour count (IIOE Scheme 2 only; else None).
        """

        if self._carryG is None:
            self._carryG = self.hGlobal.duplicate()
        self.tmpL.setArray(self._carried[name])
        self.localToGlobal(self.tmpL, self._carryG)
        self._advectField(self._carryG, iioe, nbOut)
        self.dm.globalToLocal(self._carryG, self.tmpL)
        self._carried[name] = self.tmpL.getArray().copy()

        return

    def _advResetNodes(self, nodeVel):
        """
        Flat-model only: the domain-edge nodes (owned AND ghost) that the
        post-advection reset re-extrapolates for the node velocity
        ``nodeVel``. The advection operator keeps the edge nodes (identity
        rows), so the reset is what updates them, but it must not lift a
        base level: an outlet edge node (open or fixed, `outletIDs`) is reset
        only where the motion brings material in (velocity within 60 degrees
        of the inward normal, `INFLOW_COS`), a wall node wherever the velocity
        is not zero (material slides along it), and no node at zero velocity.
        The outward normal of an edge node is its position minus the mean of
        its neighbours. Decided on the owned nodes (complete neighbourhoods)
        and synced to the ghosts. Collective.

        Scratch Vecs: ``self.tmpL``, ``self.tmp1`` (left zeroed).

        :arg nodeVel: (lpoints, 3) node velocity (m/yr), in the frame of
            ``self.lcoords``
        :return: local ids of the nodes to reset
        """

        flag = np.zeros(self.lpoints)
        b = np.asarray(self.advectBorders, dtype=np.int64)
        if len(b) > 0:
            ngb = np.asarray(self.FVmesh_ngbID)[b]
            ok = ngb >= 0
            cnt = np.maximum(ok.sum(axis=1), 1)
            xyz = self.lcoords
            mean = np.where(ok[:, :, None], xyz[np.where(ok, ngb, 0)], 0.0).sum(axis=1) / cnt[:, None]
            out = xyz[b] - mean
            out /= np.maximum(np.linalg.norm(out, axis=1), 1.0e-300)[:, None]
            v = nodeVel[b]
            speed = np.linalg.norm(v, axis=1)
            moving = speed > 0.0
            inflow = np.einsum("ij,ij->i", v, out) < -INFLOW_COS * speed
            outlet = np.isin(b, self.outletIDs)
            flag[b[moving & np.where(outlet, inflow, True)]] = 1.0
        self.tmpL.setArray(flag)
        self.localToGlobal(self.tmpL, self.tmp1)
        self.dm.globalToLocal(self.tmp1, self.tmpL)
        ids = np.where(self.tmpL.getArray() > 0.5)[0]
        self.tmpL.set(0.0)
        self.tmp1.set(0.0)
        return ids

    def _advEdgeRows(self, nodeVel):
        """
        Flat-model only: the edge rows of the advection operator. An edge
        node is pinned in the operator (its interior neighbours do not feed
        it: an outlet keeps its base level), but the motion along the edge
        still carries the edge's own relief: each owned edge node takes, by
        implicit first-order upwind, from its upstream edge neighbour (a
        boundary segment away: one common neighbour), the one whose direction ``e = x_i - x_j`` best follows the velocity, at
        rate ``(v . e) / |e|^2`` (1/yr; zero when no edge neighbour is
        upstream, e.g. at zero velocity or motion normal to the edge). Ties
        go to the lowest input-mesh id. Edge neighbours include ghost edge
        nodes (``_advEdgeHalo``); owned rows only (complete
        neighbourhoods). Rank-local.

        Without it the edges along a lateral motion never moved: the relief
        on the strip ends of a coupled 2-D ASPECT rift stayed where it was
        while the interior moved outwards (up to 1.3 km apart in 1 Myr).

        :arg nodeVel: (lpoints, 3) node velocity (m/yr), in the frame of
            ``self.lcoords``
        :return: ``(rows, cols, rate)``: local row ids, the neighbour column
            (index in ``FVmesh_ngbID``) and the rate, or None if no row moves
        """

        b = np.asarray(self.advectBorders, dtype=np.int64)
        if len(b) == 0:
            return None
        edge = np.zeros(self.lpoints, dtype=bool)
        edge[self._advEdgeHalo] = True
        ngb = np.asarray(self.FVmesh_ngbID)[b]
        ok = ngb >= 0
        safe = np.where(ok, ngb, 0)
        ok &= edge[safe]
        # only the boundary segments (one triangle on i-j, so one common
        # neighbour), not a chord through the interior between two edges
        allngb = np.asarray(self.FVmesh_ngbID)
        for r in range(len(b)):
            si = set(ngb[r][ngb[r] >= 0].tolist())
            for k in np.where(ok[r])[0]:
                nj = allngb[ngb[r, k]]
                if len(si.intersection(nj[nj >= 0].tolist())) != 1:
                    ok[r, k] = False
        e = self.lcoords[b][:, None, :] - self.lcoords[safe]
        el = np.linalg.norm(e, axis=2)
        el = np.where(ok & (el > 0.0), el, 1.0)
        vt = np.einsum("ijk,ik->ij", e, nodeVel[b]) / el      # v . e/|e|
        vt = np.where(ok, vt, 0.0)
        gid = np.where(ok, np.asarray(self.locIDs)[safe], np.iinfo(np.int64).max)
        best = np.zeros(len(b), dtype=np.int64)
        for k in range(1, ngb.shape[1]):
            better = (vt[:, k] > vt[np.arange(len(b)), best]) | (
                (vt[:, k] == vt[np.arange(len(b)), best])
                & (gid[:, k] < gid[np.arange(len(b)), best]))
            best = np.where(better, k, best)
        idx = np.arange(len(b))
        rate = vt[idx, best] / el[idx, best]
        up = rate > 0.0
        if not up.any():
            return None
        return b[up], best[up], rate[up]

    def _resetEdges(self, lvec, gvec, sentinel):
        """
        Flat-model only: mark the domain-edge nodes to reset for the current
        velocity (``_advReset``, see `_advResetNodes`: inflow outlet nodes and
        moving wall nodes; every non-periodic edge node, ``_advEdgeHalo``, if
        no velocity was set), owned AND ghost, with ``sentinel`` and
        re-extrapolate them from their interior neighbours with ``fitedges``,
        then sync the global Vec. No-op on a global/sphere mesh.

        Scratch Vecs: none (works on ``lvec``/``gvec``).

        :arg lvec: local Vec of the field (read + rewritten).
        :arg gvec: matching global Vec (rewritten from ``lvec``).
        :arg sentinel: edge marker (``fitedges`` treats any value ``<= -1e7`` as
            missing, so both data/large sentinels are recognised).
        """

        if not self.flatModel:
            return

        reset = self._advEdgeHalo if self._advReset is None else self._advReset
        arr = lvec.getArray().copy()
        # Mark ghost edge nodes too (see `_advEdgeHalo` in __init__), so an
        # owned edge node never averages a ghost edge neighbour's raw value.
        arr[reset] = sentinel
        arr = fitedges(arr)
        lvec.setArray(arr)
        self.localToGlobal(lvec, gvec)
        # `fitedges` also re-extrapolated the GHOST edge nodes, each from its
        # truncated local neighbourhood (partition-dependent values). The
        # global Vec took only the owned values; bring them back to the ghosts
        # so a reader of `lvec` (the open-edge reset in applyVerticalForcing,
        # which now runs right after the advection) sees the owners' values.
        self.dm.globalToLocal(gvec, lvec)

        return

    def _remapInterval(self, hfull, timer):
        """
        Remap interval (yr) for `advect: interp` with `interp_remap`: the
        nearest whole number of time steps over which the fastest node moves
        `interp_remap` mesh spacings (at least one step). Returns None when
        the option is off, the motion is zero, or one remap covers the whole
        event (then the event is applied once at its end, as without it).

        The mesh spacing is the square root of the mean owned cell area,
        reduced over the ranks (collective; reached on every rank since it
        depends only on the configuration and the event's whole-mesh rates).
        """
        if getattr(self, "interpRemap", None) is None:
            return None
        if getattr(self, "_remapSpacing", None) is None:
            loc = np.array([self.larea[self.glIDs].sum(), float(len(self.glIDs))])
            COMM.Allreduce(MPI.IN_PLACE, loc, op=MPI.SUM)
            self._remapSpacing = float(np.sqrt(loc[0] / loc[1]))
        vmax = float(np.sqrt((np.asarray(hfull, dtype=np.float64) ** 2).sum(axis=1)).max())
        if vmax <= 0.0:
            return None
        nstep = int(np.rint(self.interpRemap * self._remapSpacing / (vmax * self.dt)))
        tsub = max(1, nstep) * self.dt
        if tsub >= timer - 1.0e-6 * self.dt:
            return None
        if MPIrank == 0 and self.verbose:
            print(
                "Plate interpolation remapped every %g yr (%.2f mesh spacings)"
                % (tsub, vmax * tsub / self._remapSpacing),
                flush=True,
            )
        return tsub

    def _nextRemap(self):
        """
        After a remap: schedule the next one, with new tables for a shorter
        last remap of the event (rates reloaded from the event's file), or
        close the schedule at the end of the event's motion. Collective when
        it rebuilds the tables (same decision on every rank: it depends only
        on global times).
        """
        tol = 1.0e-6 * self.dt
        if self.plateTimer >= self._remapEnd - tol:
            self.plateStep = False
            self._remapT = None
            return
        nxt = min(self.plateTimer + self._remapT, self._remapEnd)
        if self._remapEnd - nxt < tol:
            nxt = self._remapEnd
        dur = nxt - self.plateTimer
        # tables represent a displacement over `_remapCur` years: rebuild them
        # when the next remap spans a different time (shorter last remap, or
        # back to the regular interval after a shorter first one on restart)
        if abs(dur - self._remapCur) > tol:
            if isinstance(self._remapSrc, tuple):
                fname, key = self._remapSrc
                with np.load(fname) as mdata:
                    hfull = mdata[key]
            else:
                # rates given in memory (`setTectonics`)
                hfull = self._remapSrc
            self._readAdvectionData(hfull, dur)
            self._remapCur = dur
            del hfull
        self.plateTimer = nxt

    def _readAdvectionData(self, hdisp, timer):
        """
        From a tectonic input file, this function reads the horizontal displacements information, containing the displacement rates along each axis.

        .. note::
            A cKDTree is built with the advected coordinates and used to interpolate the mesh variables on the initial local mesh position.

            The interpolation is based on a weighting distance function accounting for the 3 closest advected vertices.

        :arg hdisp: displacement rates in 3D
        :arg timer: displacement time step in years
        """

        t0 = process_time()
        # The advected positions of the WHOLE mesh are needed (a local node's
        # three nearest advected nodes can come from anywhere), but only the
        # rows of this rank's nodes are queried and kept: the `tec_*` tables
        # are LOCAL (lpoints rows, local `tec_onIDs`), and the whole-mesh
        # coordinates are released afterwards (mCoords reloads on demand).
        # Until 2026-11 every rank kept whole-mesh tables (~80 B per mesh node).
        if self.cyclicBC:
            # flat-frame rates on a cylinder: rotate around the axis, exactly
            XYZ = self._cylinderDisplace(self.mCoords, hdisp, timer)
        else:
            XYZ = self.mCoords + hdisp * timer
        self._mCoords = None

        # Build a tree with the advected nodes
        tree = spatial.cKDTree(XYZ, leafsize=10)

        # Query the distances from this rank's unstructured nodes (lcoords
        # are the input coordinates of locIDs, bit for bit).
        distances, self.tec_IDs = tree.query(self.lcoords, k=3)

        # Inverse weighting distance...
        self.tec_weights = np.divide(
            1.0, distances, out=np.zeros_like(distances), where=distances != 0
        )
        self.tec_onIDs = np.where(distances[:, 0] == 0)[0]
        self.tec_sumw = np.sum(self.tec_weights, axis=1)

        if getattr(self, "interpRemap", None) is not None:
            # `interp_remap`: barycentric weights in the displaced triangle
            # that contains each node (IDW kept where none does)
            self._barycentricTables(XYZ, tree)
        del tree, distances, XYZ

        # Fetch plan shared by `_advectPlates` and `_advectStrati`: the input
        # ids this rank's interpolation reads, each local row's position in
        # that list, and their PETSc indices (collective: every rank reaches
        # this at the same tectonic event).
        self._tecNeeded = np.unique(self.tec_IDs)
        self._tecRows = np.searchsorted(self._tecNeeded, self.tec_IDs)
        self._tecWant = self._ownerPetscIndex(self._tecNeeded)

        if MPIrank == 0 and self.verbose:
            print(
                "Read advection data (%0.02f seconds)"
                % (process_time() - t0),
                flush=True,
            )

        return

    def _barycentricTables(self, XYZ, vtree, chunk=20000, ncand=12, nvert=12):
        """
        Replace the inverse-distance tables of `_readAdvectionData` by linear
        (barycentric) weights wherever a displaced mesh triangle contains the
        node (`interp_remap` only; plain `interp` keeps the IDW tables, so its
        results are unchanged).

        Inverse-distance weighting of the three nearest displaced nodes is
        biased towards the nearest one: for a displacement of a fraction of a
        cell it mostly returns that node's own value, so a surface moves too
        slowly (a remap of a tenth of a cell carried valleys 0.7 km of 4 km).
        With a spatially varying velocity the remap interval is set by the
        fastest nodes, so slow regions always move sub-cell distances. The
        barycentric weights in the containing displaced triangle reproduce a
        linear field exactly, so every region moves at its own speed (with
        the smoothing of linear interpolation).

        The candidate triangles of each node are the `ncand` displaced cells
        with the nearest centroids; the one whose smallest barycentric
        coordinate is largest is taken, and it contains the node when that
        coordinate is >= -1e-9 (tiny negatives are clipped and the weights
        renormalised). Nodes outside every displaced cell (an inflow edge)
        keep their IDW row. In 3-D (sphere, cylinder) the node is projected on
        the triangle's plane.

        Memory scales with the partition: the candidate cells are only those
        touching one of the `nvert` displaced vertices nearest to a local node
        (the vertices of a containing cell are among them), selected from the
        cell list read once as int32 (transient, the size of the whole-mesh
        coordinates already held here) and released straight away. The
        result does not depend on the partition: every candidate set is a
        superset of the cells near the node, and the choice depends only on
        the geometry.

        :arg XYZ: displaced coordinates of the whole input mesh (mpoints x 3).
        :arg vtree: KD-tree of ``XYZ`` (built by `_readAdvectionData`).
        """
        near = np.unique(vtree.query(self.lcoords, k=min(nvert, len(XYZ)))[1])
        with np.load(self.meshFile) as data:
            cells = np.asarray(data[self.infoCells], dtype=np.int32)
        mark = np.zeros(len(XYZ), dtype=bool)
        mark[near] = True
        cells = cells[mark[cells].any(axis=1)].astype(np.int64)
        del mark, near
        ctree = spatial.cKDTree(XYZ[cells].mean(axis=1), leafsize=10)
        P = self.lcoords
        n = len(P)
        k = min(ncand, len(cells))
        found = np.zeros(n, dtype=bool)
        for s0 in range(0, n, chunk):
            s1 = min(n, s0 + chunk)
            _, cand = ctree.query(P[s0:s1], k=k)
            cand = cand.reshape(s1 - s0, k)
            tri = cells[cand]                                   # (m, k, 3)
            A = XYZ[tri[..., 0]]
            v0 = XYZ[tri[..., 1]] - A
            v1 = XYZ[tri[..., 2]] - A
            v2 = P[s0:s1, None, :] - A
            d00 = np.einsum("ijk,ijk->ij", v0, v0)
            d01 = np.einsum("ijk,ijk->ij", v0, v1)
            d11 = np.einsum("ijk,ijk->ij", v1, v1)
            d20 = np.einsum("ijk,ijk->ij", v2, v0)
            d21 = np.einsum("ijk,ijk->ij", v2, v1)
            den = d00 * d11 - d01 * d01
            ok = den > 0.0
            den = np.where(ok, den, 1.0)
            lb = (d11 * d20 - d01 * d21) / den
            lc = (d00 * d21 - d01 * d20) / den
            lam = np.stack([1.0 - lb - lc, lb, lc], axis=-1)    # (m, k, 3)
            mn = np.where(ok, lam.min(axis=-1), -np.inf)
            best = mn.argmax(axis=1)
            r = np.arange(s1 - s0)
            inside = mn[r, best] >= -1.0e-9
            w = np.clip(lam[r, best], 0.0, None)
            w /= w.sum(axis=1, keepdims=True)
            rows = np.arange(s0, s1)[inside]
            self.tec_IDs[rows] = tri[r, best][inside]
            self.tec_weights[rows] = w[inside]
            self.tec_sumw[rows] = 1.0
            found[s0:s1] = inside
        # exact-hit rows only for the IDW rows left (a barycentric row that
        # sits on a vertex already has the weights (1, 0, 0))
        self.tec_onIDs = self.tec_onIDs[~found[self.tec_onIDs]]
        self._baryFound = found
        del ctree, cells

    def _advectPlates(self):
        """
        Advects surface information based on plate evolution and performs interpolation.

        .. important::

            The interpolated values are the elevation,  cumulative erosion deposition, flexural response and soil production, then (if recorded) the stratigraphy. Each rank interpolates its own nodes from values fetched from the owners of the source nodes (`_fetchOwnerRows`, plan cached by `_readAdvectionData`); no whole-mesh field is assembled. Collective.
        """

        # Fetch, from their owners, the surface values at the nodes this
        # rank's interpolation reads (partition-scale; until 2026-11 each field
        # was a whole-mesh array Allreduced on every rank).
        t0 = process_time()
        fields = {"z": self.hLocal.getArray().copy(),
                  "ed": self.cumEDLocal.getArray().copy()}
        if self.flexOn:
            fields["fi"] = self.localFlex
        if self.cptSoil:
            fields["sl"] = self.Lsoil.getArray().copy()
        for name in self._carried:
            fields["carry:" + name] = self._carried[name]
        src = self._fetchOwnerRows(self._tecNeeded, fields, want=self._tecWant)
        gZ, gED = src["z"], src["ed"]
        if self.flexOn:
            gFI = src["fi"]
        if self.cptSoil:
            gSL = src["sl"]

        if MPIrank == 0 and self.verbose:
            print(
                "Transfer elevation, erosion deposition, soil and flexural information from owners (%0.02f seconds)"
                % (process_time() - t0),
                flush=True,
            )

        # Perform interpolation
        t0 = process_time()

        tmp = np.sum(self.tec_weights * gZ[self._tecRows], axis=1)
        nelev = np.divide(tmp, self.tec_sumw, out=np.zeros_like(self.tec_sumw), where=self.tec_sumw != 0)
        tmp = np.sum(self.tec_weights * gED[self._tecRows], axis=1)
        nerodep = np.divide(tmp, self.tec_sumw, out=np.zeros_like(self.tec_sumw), where=self.tec_sumw != 0)
        if self.flexOn:
            tmp = np.sum(self.tec_weights * gFI[self._tecRows], axis=1)
            nfi = np.divide(tmp, self.tec_sumw, out=np.zeros_like(self.tec_sumw), where=self.tec_sumw != 0)
        if self.cptSoil:
            tmp = np.sum(self.tec_weights * gSL[self._tecRows], axis=1)
            nsoil = np.divide(tmp, self.tec_sumw, out=np.zeros_like(self.tec_sumw), where=self.tec_sumw != 0)

        if len(self.tec_onIDs) > 0:
            nelev[self.tec_onIDs] = gZ[self._tecRows[self.tec_onIDs, 0]]
            nerodep[self.tec_onIDs] = gED[self._tecRows[self.tec_onIDs, 0]]
            if self.flexOn:
                nfi[self.tec_onIDs] = gFI[self._tecRows[self.tec_onIDs, 0]]
            if self.cptSoil:
                nsoil[self.tec_onIDs] = gSL[self._tecRows[self.tec_onIDs, 0]]

        if MPIrank == 0 and self.verbose:
            print(
                "Define local elevation and erosion/deposition after advection (%0.02f seconds)"
                % (process_time() - t0),
                flush=True,
            )

        # nelev/nerodep/nfi/nsoil are LOCAL (one row per local node, see
        # _readAdvectionData): owned rows feed the global vectors.
        self.hGlobal.setArray(nelev[self.glIDs])
        self.dm.globalToLocal(self.hGlobal, self.hLocal)

        ed0 = None if self._edMoved is None else self.cumEDLocal.getArray().copy()
        self.cumED.setArray(nerodep[self.glIDs])
        self.dm.globalToLocal(self.cumED, self.cumEDLocal)
        if ed0 is not None:
            self._edMoved += self.cumEDLocal.getArray() - ed0

        if self.flexOn:
            self.localFlex = nfi.copy()

        if self.cptSoil:
            nsoil[nsoil < 0.] = 0.
            nsoil[nsoil > self.soil_transition] = self.soil_transition
            self.Gsoil.setArray(nsoil[self.glIDs])
            self.dm.globalToLocal(self.Gsoil, self.Lsoil)

        # Fields carried with the surface (`setCarried`): interpolated as the
        # elevation, owned rows to the ghosts. Same names on every rank.
        for name in sorted(self._carried):
            gC = src["carry:" + name]
            tmp = np.sum(self.tec_weights * gC[self._tecRows], axis=1)
            nc = np.divide(tmp, self.tec_sumw, out=np.zeros_like(self.tec_sumw), where=self.tec_sumw != 0)
            if len(self.tec_onIDs) > 0:
                nc[self.tec_onIDs] = gC[self._tecRows[self.tec_onIDs, 0]]
            if self._carryG is None:
                self._carryG = self.hGlobal.duplicate()
            self._carryG.setArray(nc[self.glIDs])
            self.dm.globalToLocal(self._carryG, self.tmpL)
            self._carried[name] = self.tmpL.getArray().copy()

        # Update stratigraphic record
        if self.stratNb > 0 and self.stratStep > 0:
            self._advectStrati()

        return

    def _advectStrati(self):
        """
        Move the stratigraphic record with the plates: each local node takes
        the inverse-distance mix of the layers of its three nearest advected
        nodes (the same `tec_*` tables as elevation, see
        `_readAdvectionData`), for every per-layer field (`STRAMesh._stratFields`).

        Those source nodes can sit on any rank, so only the rows this rank's
        interpolation reads are fetched, from their owners, in one blocked
        PETSc scatter (input-mesh id -> PETSc index through a memory-scalable
        AO); memory scales with the partition. Then `stratalRecord` does the
        interpolation and the halo sync.

        Collective: every rank calls it (gated on `stratNb`/`stratStep`/the
        plate timer, all identical on every rank).

        Scratch used: ``self.tmp`` / ``self.tmpL`` (through `stratalRecord`).
        """

        t0 = process_time()
        source = self._fetchOwnerRows(self._tecNeeded, self._stratFields(),
                                      want=self._tecWant)
        if MPIrank == 0 and self.verbose:
            print(
                "Send stratigraphy information to local partition (%0.02f seconds)"
                % (process_time() - t0),
                flush=True,
            )

        t0 = process_time()
        self.stratalRecord(self._tecRows, self.tec_weights, self.tec_onIDs,
                           source=source)
        if MPIrank == 0 and self.verbose:
            print(
                "Define local stratigraphy variables after advection (%0.02f seconds)"
                % (process_time() - t0),
                flush=True,
            )

        return

    def _advectStratiScheme(self):
        """
        Move the stratigraphic record with the advection schemes
        (`advect: upwind|iioe1|iioe2`), semi-Lagrangian: each local node takes
        the inverse-distance mix of the layers at the three mesh nodes nearest
        to its departure point ``x - v*dt`` (same weights and copy-on-coincide
        rule as plate advection), through `stratalRecord`.

        Within a tectonic event the node velocity and `dt` are fixed, so the
        departure tables are built once (one whole-mesh KDTree, then dropped)
        and reused every step; only the owner-row fetch and the
        interpolation run per step. IDW is not mass-conservative on its own,
        exactly as for plate advection, and the surface itself is advected by
        the selected scheme.

        Collective (owner fetch, halo sync): gated on stratNb/stratStep and
        the event's hdisp, identical on every rank.

        Scratch used: ``self.tmp`` / ``self.tmpL`` (through `stratalRecord`).
        """

        t0 = process_time()
        adv = self._stratAdv
        if adv is None or adv["dt"] != self.dt:
            if self.cyclicBC:
                # exact departure point on the cylinder (hdisp: flat frame)
                dep = self._cylinderDisplace(self.lcoords, self.hdisp, -self.dt)
            else:
                dep = self.lcoords - self._stratVel * self.dt
            tree = spatial.cKDTree(self.mCoords, leafsize=10)
            self._mCoords = None
            dist, ids = tree.query(dep, k=3)
            del tree, dep
            w = np.divide(1.0, dist, out=np.zeros_like(dist), where=dist != 0)
            needed = np.unique(ids)
            adv = {
                "dt": self.dt,
                "rows": np.searchsorted(needed, ids),
                "w": w,
                "on": np.where(dist[:, 0] == 0)[0],
                "needed": needed,
                "want": self._ownerPetscIndex(needed),
            }
            self._stratAdv = adv

        source = self._fetchOwnerRows(adv["needed"], self._stratFields(), want=adv["want"])
        self.stratalRecord(adv["rows"], adv["w"], adv["on"], source=source)

        if MPIrank == 0 and self.verbose:
            print(
                "Advect stratigraphic record (%0.02f seconds)" % (process_time() - t0),
                flush=True,
            )

        return

    def _ownerPetscIndex(self, ids):
        """
        PETSc global indices of the vertices with input-mesh ids ``ids``
        (owned node i has PETSc index rstart + i because
        the global vector holds the owned nodes in local order,
        gcoords == lcoords[glIDs]). Collective.

        A distributed directory over the input-mesh ids: id ``k`` is held
        by rank ``k // ceil(mpoints / size)``; the owners register their
        nodes' PETSc indices there and every rank asks there for the ids it
        wants (three ``Alltoallv`` exchanges, the same on every rank; memory
        of order ``mpoints / size`` per rank). An id that no rank owns gives
        -1. PETSc's memory-scalable AO (``app2petsc``) is not used: it never
        returned on most of 192 goSPL ranks inside a coupled ASPECT job on
        Gadi while a few ranks went on.
        """

        PETSc = petsc4py.PETSc
        size = COMM.Get_size()
        own = self.glIDs
        rstart = self.hGlobal.getOwnershipRange()[0]
        app = self.locIDs[own].astype(np.int64)
        pidx = np.arange(rstart, rstart + len(own), dtype=np.int64)
        blk = max(1, -(-int(self.mpoints) // size))
        lo = COMM.Get_rank() * blk

        def exchange(vals, dest, width=1):
            # send rows of `vals` to rank `dest`; returns the received rows,
            # the send order and the counts (per rank) both ways
            order = np.argsort(dest, kind="stable")
            scount = np.bincount(dest, minlength=size).astype(np.int64)
            rcount = np.empty(size, dtype=np.int64)
            COMM.Alltoall(scount, rcount)
            sbuf = np.ascontiguousarray(vals[order], dtype=np.int64).ravel()
            rbuf = np.empty(int(rcount.sum()) * width, dtype=np.int64)
            COMM.Alltoallv([sbuf, scount * width], [rbuf, rcount * width])
            return rbuf.reshape(-1, width) if width > 1 else rbuf, order, scount, rcount

        # owners register (id, PETSc index) at the id's directory rank
        reg, _, _, _ = exchange(np.column_stack((app, pidx)), app // blk, width=2)
        table = np.full(blk, -1, dtype=np.int64)
        table[reg[:, 0] - lo] = reg[:, 1]

        # queries go to the directory rank, the answers come back
        ids = np.asarray(ids, dtype=np.int64).ravel()
        q, order, scount, rcount = exchange(ids, np.clip(ids // blk, 0, size - 1))
        k = q - lo
        inside = (k >= 0) & (k < blk)
        ans = np.where(inside, table[np.clip(k, 0, blk - 1)], -1).astype(np.int64)
        back = np.empty(len(ids), dtype=np.int64)
        COMM.Alltoallv([ans, rcount], [back, scount])
        want = np.empty(len(ids), dtype=np.int64)
        want[order] = back
        return want.astype(PETSc.IntType)

    def _fetchOwnerRows(self, ids, fields, want=None):
        """
        Collect, for a sorted array of input-mesh ids, the rows of local
        per-node arrays held by the ranks that OWN those nodes.

        :arg ids: sorted unique input-mesh ids wanted on this rank
        :arg fields: dict ``name -> local array`` (first axis ``lpoints``)
        :arg want: optional precomputed `_ownerPetscIndex(ids)` (reused when
            the same ids are fetched every step)
        :return: dict ``name -> array`` with first axis ``len(ids)``, rows in
            the order of ``ids``, other axes unchanged

        Collective (owner lookup and the scatter): every rank must call it.
        """

        PETSc = petsc4py.PETSc
        comm = PCOMM
        names = list(fields)
        flat = [np.asarray(fields[n]).reshape(self.lpoints, -1) for n in names]
        widths = [f.shape[1] for f in flat]
        ncols = int(sum(widths))
        own = self.glIDs
        nown = len(own)
        if want is None:
            want = self._ownerPetscIndex(ids)

        gvec = PETSc.Vec().createMPI((nown * ncols, PETSc.DECIDE), bsize=ncols, comm=comm)
        gvec.setArray(np.hstack(flat)[own].ravel())
        isf = PETSc.IS().createBlock(ncols, want, comm=PETSc.COMM_SELF)
        lvec = PETSc.Vec().createSeq(len(ids) * ncols, bsize=ncols, comm=PETSc.COMM_SELF)
        sct = PETSc.Scatter().create(gvec, isf, lvec, None)
        sct.scatter(gvec, lvec, addv=PETSc.InsertMode.INSERT,
                    mode=PETSc.ScatterMode.FORWARD)
        got = lvec.getArray().reshape(len(ids), ncols).copy()
        for obj in (sct, lvec, isf, gvec):
            obj.destroy()

        out, c0 = {}, 0
        for n, w in zip(names, widths):
            shape = (len(ids),) + np.asarray(fields[n]).shape[1:]
            out[n] = np.ascontiguousarray(got[:, c0:c0 + w]).reshape(shape)
            c0 += w
        return out

    def flushTectonics(self):
        """
        Apply the plate-interpolation displacement (``advect: interp``) due at
        the current time now, if there is one, and mark it done. A run applies
        it at the start of the step that begins at that time (`updatePaleoZ`);
        a coupled code calls this after `Model.advance` so the elevation it
        reads (`Model.getField`) includes the motion of the interval just run.
        Collective (on every rank, same decision: it depends on global times).
        """

        if not self.plateStep:
            return
        if self._remapT is None:
            if self.plateTimer == self.tNow:
                self._advectPlates()
                # one displacement per event: done
                self.plateStep = False
        elif abs(self.plateTimer - self.tNow) < 1.0e-6 * self.dt:
            self._advectPlates()
            self._nextRemap()

        return

    def movedErodep(self):
        """
        Change of the cumulative erosion/deposition (``erodep``, m, on the
        local nodes) made by the horizontal motion (advection scheme or plate
        interpolation) since the previous call; the first call starts the
        record and returns zeros. A coupled code subtracts it from the change
        of ``erodep`` over an interval to get the erosion and deposition of
        the surface processes alone (`gospl.coupling.aspect`, load
        densities). Rank-local.

        :return: local array (m)
        """

        if self._edMoved is None:
            self._edMoved = np.zeros(self.lpoints)
        out = self._edMoved.copy()
        self._edMoved[:] = 0.0
        return out

    def setCarried(self, name, values):
        """
        Register (or replace) a field that moves with the surface: at every
        horizontal motion (advection scheme or plate interpolation) it is
        moved as the elevation (same advection operator, without the
        flat-model edge reset, or the same interpolation weights), and
        nothing else changes it. A coupled code
        keeps in it the part of goSPL's elevation it does not hold (e.g. the
        relief ASPECT's relative surface does not carry,
        `gospl.coupling.aspect`): the elevation minus the field then moves
        only with the processes and with the advection of that difference.
        Call it on EVERY rank with the same names (the advection of the
        fields is collective). Not saved by `checkpoint`: the driver saves
        and restores it.

        :arg name: field name
        :arg values: local array (``lpoints``, see `Model.getLocalIDs`), in
            the units of the elevation
        """

        values = np.asarray(values, dtype=np.float64)
        if values.shape != (self.lpoints,):
            raise ValueError("setCarried: expected %d local values, got %s"
                             % (self.lpoints, values.shape))
        self._carried[name] = values.copy()

    def getCarried(self, name):
        """
        Current values of a field registered with `setCarried` (local array,
        a copy), or None if it is not registered. Rank-local.

        :arg name: field name
        """

        v = self._carried.get(name)
        return None if v is None else v.copy()

    def updatePaleoZ(self):
        """
        Update surface information based on paleo-reconstruction.

        :arg paleoZ: paleo-elevation data
        :arg minZ: elevation threshold used for fitting
        """

        self.flushTectonics()

        if self.paleoZ is None:
            return

        t0 = process_time()

        # Send local elevation globally
        hl = self.hLocal.getArray().copy()
        ids = np.where(hl <= self.sealevel)[0]
        hl[ids] = self.paleoZ[ids]

        # Fit simulated elevations to paleoelevation ones
        self.hLocal.setArray(hl)
        self.localToGlobal(self.hLocal, self.hGlobal)

        if MPIrank == 0 and self.verbose:
            print(
                "Update model based on paleo-elevations (%0.02f seconds)"
                % (process_time() - t0),
                flush=True,
            )

        return
