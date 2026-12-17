import os
import sys

import numpy as np
from mpi4py import MPI

from gospl import COMM, PCOMM
from time import process_time

if "READTHEDOCS" not in os.environ:
    from .flow import FAMesh as _FAMesh
    from .flow import IceMesh as _IceMesh
    from .flow import GWMesh as _GWMesh
    from .flow import PITFill as _PITFill
    from .eroder import SPL as _SPL
    from .eroder import nlSPL as _nlSPL
    from .eroder import soilSPL as _soilSPL
    from .sed import SEDMesh as _SEDMesh
    from .sed import hillSLP as _hillSLP
    from .sed import SEAMesh as _SEAMesh
    from .sed import CarbMesh as _CarbMesh
    from .sed import WaveMesh as _WaveMesh
    from .sed import STRAMesh as _STRAMesh
    from .tools import ReadYaml as _ReadYaml
    from .mesher import UnstMesh as _UnstMesh
    from .mesher import VoroBuild as _VoroBuild
    from .tools import GridProcess as _GridProcess
    from .mesher import Tectonics as _Tectonics
    from .tools import WriteMesh as _WriteMesh
    from .tools import Profiler as _Profiler
    from .tools import probeZ as _probeZ
    from .tools import resetZ as _resetZ
    from .tools.runsummary import RunSummary as _RunSummary

else:

    class _ReadYaml(object):
        def __init__(self, filename):
            print("Fake print statement for readthedocs", filename)

    class _VoroBuild(object):
        def __init__(self):
            pass

    class _UnstMesh(object):
        def __init__(self):
            pass

    class _Tectonics(object):
        def __init__(self):
            pass

    class _WriteMesh(object):
        def __init__(self):
            pass

    def _probeZ(obj, tag):
        pass

    def _resetZ(obj):
        pass

    class _FAMesh(object):
        def __init__(self):
            pass

    class _IceMesh(object):
        def __init__(self):
            pass

    class _GWMesh(object):
        def __init__(self):
            pass

    class _SPL(object):
        def __init__(self):
            pass

    class _nlSPL(object):
        def __init__(self):
            pass

    class _soilSPL(object):
        def __init__(self):
            pass

    class _PITFill(object):
        def __init__(self):
            pass

    class _SEDMesh(object):
        def __init__(self):
            pass

    class _hillSLP(object):
        def __init__(self):
            pass

    class _SEAMesh(object):
        def __init__(self):
            pass

    class _CarbMesh(object):
        def __init__(self):
            pass

    class _WaveMesh(object):
        def __init__(self):
            pass

    class _STRAMesh(object):
        def __init__(self):
            pass

    class _GridProcess(object):
        def __init__(self):
            pass

    class _Profiler(object):
        def __init__(self, *args, **kwargs):
            self.enabled = False

        def phase(self, name):
            from contextlib import nullcontext

            return nullcontext()

        def report(self, *args, **kwargs):
            return None

MPIrank = COMM.Get_rank()
MPIsize = COMM.Get_size()

_mpi_excepthook_installed = False


class _IndentWriter(object):
    """
    Thin stdout proxy that prepends a fixed prefix to every physical line it
    forwards. Used by ``Model._phase`` so the existing per-substep verbose
    ``print(...)`` calls scattered across the sub-modules are visually nested
    under their phase header without editing any of them. Restored to the real
    stream when the phase context exits.
    """

    def __init__(self, stream, prefix):
        self._s = stream
        self._p = prefix
        self._bol = True            # at the beginning of a line?

    def write(self, s):
        if not s:
            return
        i, n = 0, len(s)
        while i < n:
            if self._bol:
                self._s.write(self._p)
                self._bol = False
            j = s.find("\n", i)
            if j == -1:
                self._s.write(s[i:])
                break
            self._s.write(s[i : j + 1])
            self._bol = True
            i = j + 1

    def flush(self):
        self._s.flush()

    def isatty(self):
        return getattr(self._s, "isatty", lambda: False)()


def _install_mpi_abort_excepthook():
    """
    Install a ``sys.excepthook`` that ``MPI_Abort``s **every** rank on any
    uncaught exception (parallel runs only; a no-op at ``MPIsize == 1``).

    Why: without it, an exception on ONE rank — especially one raised inside a
    collective (a failed KSP solve, a PETSc collective error such as the
    PETSc-3.21 ``garbage_cleanup`` ``MPI_ERR_BUFFER`` bug, …) — leaves the OTHER
    ranks blocked in MPI forever, so the whole job **hangs** and must be killed
    by hand. ``COMM.Abort(1)`` turns that deadlock into an immediate,
    clean termination of all ranks that still surfaces the traceback. Idempotent
    and chains to the previous hook so the traceback prints as usual first.
    """
    global _mpi_excepthook_installed
    if _mpi_excepthook_installed or MPIsize == 1:
        return
    _prev_hook = sys.excepthook

    def _hook(exc_type, exc, tb):
        try:
            _prev_hook(exc_type, exc, tb)
            sys.stderr.flush()
            sys.stdout.flush()
        finally:
            # A lone rank's exception otherwise deadlocks the others waiting in
            # a collective — terminate the entire job.
            COMM.Abort(1)

    sys.excepthook = _hook
    _mpi_excepthook_installed = True


class Model(
    _ReadYaml,
    _WriteMesh,
    _UnstMesh,
    _VoroBuild,
    _GridProcess,
    _Tectonics,
    _FAMesh,
    _IceMesh,
    _GWMesh,
    _SPL,
    _nlSPL,
    _soilSPL,
    _PITFill,
    _SEDMesh,
    _hillSLP,
    _SEAMesh,
    _CarbMesh,
    _WaveMesh,
    _STRAMesh,
):
    """
    Instantiates model's objects and initialise classes.

    This object contains methods for the following operations:

     - initialisation of goSPL mesh based on input file options
     - computation of surface processes over time
     - cleaning/destruction of PETSC objects

    :arg filename: YAML input file
    :arg verbose: output flag for model main functions
    :arg showlog: output flag for PETSC logging file
    :arg profile: print the cross-rank wall-clock phase profile at the end
    :arg summary: path of a JSON-Lines file receiving one machine-readable
        record per time step (see ``gospl/tools/runsummary.py``); ``None`` = off
    :arg restart: a checkpoint folder written by `checkpoint`: the run
        continues from there (same input file; the number of ranks may differ)

    """

    def __init__(
        self, filename, verbose=True, showlog=False, profile=False, *args,
        summary=None, restart=None, **kwargs
    ):

        self.showlog = showlog

        # Restart from a checkpoint folder (`checkpoint`): read its state
        # before the input, which needs the restart time.
        self._ckptDir = restart
        self._ckptState = None
        if restart is not None:
            self._ckptState = _WriteMesh.readCheckpointState(restart)

        # Make any uncaught exception abort ALL ranks instead of deadlocking the
        # job (parallel runs only). Installed first so even an init-time failure
        # terminates cleanly. See _install_mpi_abort_excepthook.
        _install_mpi_abort_excepthook()

        self.modelRunTime = process_time()
        self.verbose = verbose

        # Announce the goSPL version first thing in a verbose run (rank 0).
        if self.verbose and MPIrank == 0:
            from gospl import __version__

            print("goSPL version %s" % __version__, flush=True)

        # Read input dataset
        _ReadYaml.__init__(self, filename)

        # Wall-clock phase profiler. Enabled by the `profile` kwarg OR the
        # YAML `output: profile: true` flag (parsed in _readOut). When off it
        # is a zero-overhead no-op. See gospl/tools/profiler.py.
        prof_on = profile or bool(getattr(self, "profileFlag", False))
        # The per-step run summary reads the phase timers, so it switches the
        # (cheap) timers on; the end-of-run profile report stays tied to
        # `profile` / `output: profile`.
        self.profiler = _Profiler(enabled=prof_on or bool(summary))
        self._profileReport = prof_on

        # Stratigraphy initialisation
        _STRAMesh.__init__(self)

        # Define voronoi mesh
        _VoroBuild.__init__(self)

        # Define unstructured mesh
        _UnstMesh.__init__(self)

        # Initialise output mesh
        _WriteMesh.__init__(self)

        # River flow initialisation
        _FAMesh.__init__(self, *args, **kwargs)

        # Ice flow initialisation
        _IceMesh.__init__(self, *args, **kwargs)

        # Groundwater (water table) + duricrust initialisation (opt-in; state
        # allocation only in Phase 0). After FAMesh (needs the DMPlex + flow
        # machinery) and before the eroders (which will read the K-armoring).
        _GWMesh.__init__(self, *args, **kwargs)

        # SPL initialisation
        _SPL.__init__(self, *args, **kwargs)

        # Non-linear SPL initialisation
        _nlSPL.__init__(self, *args, **kwargs)

        # Non-linear SPL with soil generation initialisation
        _soilSPL.__init__(self, *args, **kwargs)

        # Pit filling initialisation
        _PITFill.__init__(self, *args, **kwargs)

        # Continental sediment transfer initialisation
        _SEDMesh.__init__(self, *args, **kwargs)

        # Hillslope processes (linear and non-linear) initialisation
        _hillSLP.__init__(self, *args, **kwargs)

        # Marine sediment transport and deposition initialisation
        _SEAMesh.__init__(self, *args, **kwargs)

        # Benthic carbonate production (opt-in `carbonate:`; needs the
        # lithology table, the stratigraphy and the marine step above)
        _CarbMesh.__init__(self)

        # Wave energy and shadows (opt-in `waves:`; flat meshes)
        _WaveMesh.__init__(self)

        # Define additional grid processes (flexure, orographic rain)
        _GridProcess.__init__(self)

        # Get external forces driving landscape dynamics over time (tectonic, rainfall...)
        _UnstMesh.applyForces(self)

        # Initialise horizontal tectonics forcings (multiple advection techniques)
        _Tectonics.__init__(self)

        # Check if simulation just restarted
        if self.rStep > 0 or self._ckptDir is not None:
            if self.rStep > 0 and self._ckptDir is not None:
                raise ValueError("restart from a checkpoint or from `rstep`, not both")
            _WriteMesh.readData(self)
            # the forcing and tectonic events of the restart time
            _WriteMesh._restartForcing(self)

        if not self.fast:
            # Compute flow accumulation
            _FAMesh.flowAccumulation(self)

        # Per-step JSON-Lines run summary (opt-in). Created after the mesh and
        # the first flow accumulation so its baseline cumED is in place.
        self._summary = _RunSummary(self, summary) if summary else None

        # Step-by-step driving (`runStep`, `advance`, `finalise`); start time
        # of the last step run (a checkpoint's replay time)
        self._tPrev = None if self._ckptState is None else self._ckptState.get("tPrev")
        self._runStart = None
        self._runDoneAt = None
        self._finalised = False
        # temperature set by a coupled code (`setTemperature`), or None
        self._tempExt = None
        self._sstExt = None
        # the input file's `minotaur:` block: the MINOTAUR temperature driver,
        # updated at the start of the steps it is due (`runStep`)
        self._minoClim = None
        if getattr(self, "minoOn", False):
            from gospl.coupling.minotaur import MinotaurTemperature
            self._minoClim = MinotaurTemperature.fromInput(self)

        if MPIrank == 0:
            print(
                "--- Initialisation Phase (%0.02f seconds)"
                % (process_time() - self.modelRunTime),
                flush=True,
            )

        return

    def _phase(self, tag, detail=""):
        """
        Verbose grouping context manager: print a ``[tag]`` header (rank 0,
        ``-v`` only) and indent every ``print(...)`` emitted inside it, so the
        per-substep timings from the sub-modules read as a nested block under
        their phase. A zero-cost no-op when not verbose or off rank 0. Restores
        ``sys.stdout`` on exit (even on exception).
        """
        from contextlib import contextmanager

        @contextmanager
        def _ctx():
            if MPIrank != 0 or not getattr(self, "verbose", False):
                yield
                return
            print("  [%s]%s" % (tag, (" " + detail) if detail else ""), flush=True)
            old = sys.stdout
            sys.stdout = _IndentWriter(old, "      ")
            try:
                yield
            finally:
                sys.stdout = old

        return _ctx()

    def runProcesses(self):
        """
        Runs simulation over time.

        This function contains methods for the following operations:

         - computes flow accumulation based on imposed precipitation field
         - performs land surface evolution from river erosion, transport and deposition
         - executes creep processes and marine depostion (linear and non-linear diffusion)
         - records stratigraphic layers evolution and associated porosity variations
         - applies user-defined tectonics forcing (horizontal and vertical displacements)

        """

        runStart = MPI.Wtime()
        if self._runStart is None:
            self._runStart = runStart

        while self.tNow <= self.tEnd:
            if not self.runStep():
                break

        # (re-entrant: raising tEnd and calling it again resumes the run, and
        # reports again, as before the step API)
        self._endReports(runStart)
        self._finalised = True

        return

    def runStep(self):
        """
        Run one time step (``dt``) of the simulation: the output due at the
        current time, then every process of the step (see `runProcesses`),
        then the time advances by ``dt``. With `advance` and `finalise`, this
        lets another code drive goSPL step by step (coupling); `runProcesses`
        is a loop over it, so a run gives the same result either way.
        COLLECTIVE: call it on every rank.

        :return: ``True`` when a step was run, ``False`` when the model is at
            its end time (the last output is then written) or past it
        """

        if self._runDoneAt == self.tEnd or self.tNow > self.tEnd:
            return False
        if self._runStart is None:
            self._runStart = MPI.Wtime()

        # MINOTAUR temperature (input `minotaur:` block), before the output of
        # this time so that the output shows the temperature of the step
        if self._minoClim is not None and self._minoClim.due():
            with self.profiler.phase("minotaur"):
                self._minoClim.update()

        tstep = process_time()

        # Flexure interval counter (see GridProcess + flex_interval): the
        # load reference is snapshotted at interval starts (in the eroder)
        # and flexure applied at interval ends below.
        if self.flexOn:
            self.flexCount += 1

        # Verbose step banner (rank 0, -v): the per-phase output below is
        # grouped under tagged headers and indented (see `_phase`).
        if MPIrank == 0 and self.verbose:
            print(
                "=== %.0f yr ==================================" % self.tNow,
                flush=True,
            )

        # Output time step
        with self.profiler.phase("tectonics"):
            _Tectonics.updatePaleoZ(self)
        with self.profiler.phase("output"):
            _WriteMesh.visModel(self)
        if self.tNow == self.tEnd:
            # done for this end time (raising tEnd resumes the run)
            self._runDoneAt = self.tEnd
            return False
        if self._summary is not None:
            self._summary.step_begin(self)

        # Create new stratal layer
        newLayer = self.tNow >= self.saveStrat
        if newLayer:
            self.stratStep += 1
            self.saveStrat += self.strat

        # Perform advection and tectonics
        with self.profiler.phase("tectonics"), self._phase("tectonics"):
            _Tectonics.getTectonics(self)
            # This step's uplift/subsidence, BEFORE the surface processes
            # (see applyVerticalForcing; the open-edge reset stays at the
            # end of the step, in applyForces).
            _UnstMesh.applyVerticalForcing(self)

        if not self.fast:
            # Elevation-spike probe (verbose only, collective on every
            # rank): each stage below reports how far it moved the global
            # elevation maximum, so a runaway local deposit names the stage
            # that produced it. Scope + limits: tools/zprobe.py.
            _resetZ(self)
            _probeZ(self, "step start")
            if self.iceOn:
                # Compute ice accumulation
                with self.profiler.phase("ice"), self._phase("ice"):
                    _IceMesh.iceAccumulation(self)
            # Compute flow accumulation
            with self.profiler.phase("flow"), self._phase("flow"):
                _FAMesh.flowAccumulation(self)

            # Karst (opt-in): runoff dissolution of exposed carbonate, after
            # the discharge is known and before the groundwater step, whose
            # river routing carries the dissolved carbonate of this step.
            if getattr(self, "karstOn", False):
                with self.profiler.phase("karst"), self._phase("karst"):
                    _CarbMesh.karstDissolution(self)
                _probeZ(self, "after karst")

            # Groundwater (water table) + duricrust (opt-in). After
            # flowAccumulation (needs seaID / drainage) and before erosion
            # (which will read the duricrust K-armoring). No-op when gwOn off.
            if self.gwOn:
                with self.profiler.phase("groundwater"), self._phase("groundwater"):
                    _GWMesh.updateGroundwater(self)

            # Perform River Incision/Deposition based on Stream Power Law (different flavors)
            with self.profiler.phase("erosion"), self._phase("erosion"):
                if self.cptSoil:
                    # Non-linear coupled to soil production
                    _soilSPL.erodepSPLsoil(self)
                elif self.spl_n == 1.0:
                    # Linear slope dependencies
                    _SPL.erodepSPL(self)
                else:
                    # Non-linear slope dependencies
                    _nlSPL.erodepSPLnl(self)
            _probeZ(self, "after SPL")

            # Glacial till: abrasion-produced till transported by ice and
            # deposited (melt-out) as moraine in the ablation zone (glacial
            # till only; no-op otherwise). Done before fluvial deposition
            # so the moraine is reworked by meltwater/rivers this step.
            if self.iceOn:
                with self.profiler.phase("till"), self._phase("glacial-till"):
                    _IceMesh.glacialTill(self)

            # With `diffusion: channelQ` the hillslopes run before the
            # sediment routing, so what they deliver to channel cells
            # joins this step's routed load (no lag). Without it, or
            # without deposition, they run after the deposition below.
            hillFirst = self.hillChannelQ is not None and not self.nodep
            if hillFirst:
                with self.profiler.phase("hillslope"), self._phase("hillslope"):
                    _hillSLP.hillslopeBeforeRouting(self)
                _probeZ(self, "after hillslope")

            if not self.nodep:
                # Downstream sediment deposition over the continents. With
                # `domain: reuseflow` the sediment follows the flow of the
                # accumulation done before the incision (one per step).
                if not self.reuseFlow:
                    with self.profiler.phase("flow"), self._phase("flow"):
                        _FAMesh.flowAccumulation(self)
                with self.profiler.phase("sed"), self._phase("sediment"):
                    _SEDMesh.sedChange(self)
                _probeZ(self, "after continental sed")
                if self.seaDepo:
                    # Downstream sediment deposition in marine environments
                    if getattr(self, "coastOn", False):
                        # wave erosion of the coast and the shallow seafloor
                        with self.profiler.phase("coast"), self._phase("coastal erosion"):
                            _WaveMesh.coastalErosion(self)
                        _probeZ(self, "after coastal erosion")
                    if getattr(self, "carbSupply", None) is not None:
                        # supply-limited burial: scale of this step's carbonate
                        _CarbMesh.carbSupplyLimit(self)
                    if getattr(self, "pelOn", False) and _CarbMesh._pelResuspend(self):
                        # Pelagic rain handed to this marine step's diffusion
                        with self.profiler.phase("pelagic"), self._phase("pelagic"):
                            _CarbMesh.pelagicRain(self, resuspend=True)
                    if getattr(self, "carbOn", False):
                        # Carbonate production: framework in place, loose
                        # sediment into this marine step
                        with self.profiler.phase("carbonate"), self._phase("carbonate"):
                            _CarbMesh.carbProduction(self)
                        _probeZ(self, "after carbonate")
                    with self.profiler.phase("sea"), self._phase("marine"):
                        _SEAMesh.seaChange(self)
                        if getattr(self, "carbOn", False):
                            _CarbMesh.carbClasticRate(self)
                    _probeZ(self, "after marine sed")

            # Pelagic carbonate and hemipelagic clay settling (opt-in)
            if getattr(self, "pelOn", False):
                with self.profiler.phase("pelagic"), self._phase("pelagic"):
                    _CarbMesh.pelagicRain(self)
                _probeZ(self, "after pelagic")

            # Hillslope diffusion (linear and non-linear)
            if not hillFirst:
                with self.profiler.phase("hillslope"), self._phase("hillslope"):
                    _hillSLP.getHillslope(self)
                _probeZ(self, "after hillslope")

            # Per-step dual-lithology + provenance status lines ([dual] /
            # [prov]; verbose only, no-op when each is off). Keeps the
            # sand/mud balance and source-class mix visible throughout the
            # run, not just in the one-off init summaries.
            _STRAMesh.logDualState(self)
            _STRAMesh.logProvState(self)

        if newLayer:
            # Stratigraphic layer porosity and thicknesses under compaction
            with self.profiler.phase("strat"), self._phase("compaction"):
                _STRAMesh.getCompaction(self)

        # Apply flexural isostasy (local and global). With flex_interval > 1
        # the load accumulates and flexure is solved only at interval ends
        # (interval = 1 → every step, the default/unchanged behaviour).
        if self.flexOn and (
            self.flexCount % self.flex_interval == self.flex_interval - 1
        ):
            with self.profiler.phase("flexure"), self._phase("flexure"):
                _GridProcess.applyFlexure(self)
            _probeZ(self, "after flexure")

        # Update tectonic, sea-level & climatic conditions
        # (the uplift runs at the start of the next step: see
        # applyVerticalForcing)
        if self.tNow < self.tEnd:
            with self.profiler.phase("forcing"), self._phase("forcing"):
                _UnstMesh.applyForces(self, tectonics=False)

        # Per-step run summary (collective: every rank reaches this).
        if self._summary is not None:
            self._summary.step_end(self)

        # Advance time
        self._tPrev = self.tNow
        self.tNow += self.dt

        if MPIrank == 0:
            print(
                "--- step done in %0.02f s (now %d yr)"
                % (process_time() - tstep, self.tNow),
                flush=True,
            )

        return True

    def advance(self, t):
        """
        Run time steps until the model time reaches ``t`` (yr), or the end
        time of the input (whose last output is then written). Steps are
        whole: ``t`` is reached exactly when ``t - tNow`` is a whole number of
        ``dt``, otherwise the model stops at the first step at or after ``t``.
        COLLECTIVE.

        :arg t: model time to reach (yr)
        :return: the model time reached
        """

        tol = 1.0e-6 * self.dt
        while self._runDoneAt != self.tEnd and self.tNow < t - tol:
            if not self.runStep():
                break
        if self._runDoneAt != self.tEnd and self.tNow == self.tEnd:
            # last output at the end time, as `runProcesses` writes it
            self.runStep()

        return self.tNow

    def finalise(self):
        """
        End-of-run reports: the cross-rank wall-clock profile (``profile``)
        and the run summary (``summary``), once, for a code driving goSPL
        with `runStep`/`advance`, before `destroy` (`runProcesses` writes
        them itself). COLLECTIVE; does nothing the second time.
        """

        if self._finalised:
            return
        self._finalised = True
        self._endReports(self._runStart if self._runStart is not None else MPI.Wtime())

        return

    def _endReports(self, runStart):
        """
        Cross-rank wall-clock profile (``profile``) and run summary
        (``summary``) at the end of a run. COLLECTIVE.

        :arg runStart: wall-clock time (``MPI.Wtime``) the run started
        """

        # Cross-rank wall-clock profile + machine-readable profile.json
        # (collective; a no-op when profiling is disabled).
        if self._profileReport:
            self.profiler.report(self.outputDir, total_wall=MPI.Wtime() - runStart)
        if self._summary is not None:
            self._summary.finish(self)

        return

    def getLocalIDs(self):
        """
        Input-mesh index of every node of this rank, ghosts included, in the
        local order of the arrays of `getField` and `setTectonics`
        (``lpoints``). Rank-local.
        """
        return self.locIDs

    def getOwnedNodes(self):
        """
        Local indices of the nodes this rank owns (the others are ghost
        copies of nodes owned by another rank). Taking these rows of every
        rank gives each input-mesh node once. Rank-local.
        """
        return self.glIDs

    def getField(self, name):
        """
        Copy of a surface field of this rank's nodes, in local order (see
        `getLocalIDs`), as written to the outputs. Rank-local.

        :arg name: ``elev`` (elevation, m), ``erodep`` (cumulative erosion
            (-) and deposition (+), m), ``EDrate`` (erosion/deposition rate
            of the last step, m/yr), ``FA`` (flow accumulation, m3/yr) or
            ``fillFA`` (flow accumulation over the filled surface, m3/yr)
        :return: ``(lpoints,)`` array
        """
        vecs = {"elev": "hLocal", "erodep": "cumEDLocal", "EDrate": "EbLocal",
                "FA": "FAL", "fillFA": "fillFAL"}
        if name not in vecs:
            raise KeyError("getField: unknown field %r (one of %s)" % (name, ", ".join(vecs)))
        return getattr(self, vecs[name]).getArray().copy()

    def shiftElevation(self, dz):
        """
        Add ``dz`` (m, local array, ghost rows equal to their owners') to the
        elevation, between steps, without counting it as erosion or
        deposition: a change of the surface made by a coupled code (e.g. the
        smoothed tectonic change of `gospl.coupling.aspect`,
        ``smooth_motion``). Rank-local.

        :arg dz: ``(lpoints,)`` array
        """
        dz = np.asarray(dz, dtype=np.float64)
        if dz.shape != (self.lpoints,):
            raise ValueError("shiftElevation: expected %d local values, got %s"
                             % (self.lpoints, dz.shape))
        self.hLocal.setArray(self.hLocal.getArray() + dz)
        self.localToGlobal(self.hLocal, self.hGlobal)

    def setTemperature(self, temp, sst=False, whole=False):
        """
        Set the surface air temperature (deg C) from memory (a climate model
        coupled with goSPL, e.g. `gospl.coupling.minotaur`), from the next
        step on, until the next call. It replaces the soil ``tempMap``:

        - soil production (``soil:``) follows the temperature law of the
          ``tempMap`` (Arrhenius factor with ``activation`` and ``tempRef``,
          times the rainfall: ``maxProd`` is then the precipitation factor
          of Norton et al., 2013);
        - the Arrhenius factor of the duricrust weathering (``weather_Ea``);
        - with ``sst=True``, the sea-surface temperature of the carbonate and
          pelagic ``temperature`` responses (instead of the ``sst:`` block,
          which the input must still have).

        Written to the outputs as ``temperature``. Not saved for a restart:
        the coupled code sets it again at the restart time. Rank-local.

        :arg temp: temperature (deg C) of this rank's nodes in local order
            (``lpoints``, see `getLocalIDs`), or of the whole input mesh with
            ``whole=True``
        :arg sst: also use it as the sea-surface temperature
        :arg whole: the array covers the whole input mesh (input order)
        """
        temp = np.asarray(temp, dtype=np.float64)
        n = self.mpoints if whole else self.lpoints
        if temp.shape != (n,):
            raise ValueError("setTemperature: expected %d values (%s), got %s"
                             % (n, "whole mesh" if whole else "local nodes", temp.shape))
        temp = temp[self.locIDs] if whole else temp.copy()
        if not np.all(np.isfinite(temp)) or temp.min() <= -273.15:
            raise ValueError("setTemperature: temperatures must be finite and above -273.15 C")
        self._tempExt = temp
        self._sstExt = temp if sst else None
        tk = temp + 273.15
        if getattr(self, "cptSoil", False):
            if self.tempFile is None and not self._soilTempOn and MPIrank == 0:
                print("[soil] setTemperature: soil production now follows the temperature "
                      "law (`maxProd` is the precipitation factor, times the rainfall).",
                      flush=True)
            self._soilTempOn = True
            self.prodSoil = self.P0 * np.exp(self.energyAct * (1.0 / (self.tempRef + 273.15)
                                                               - 1.0 / tk) / 8.314)
        if hasattr(self, "_gwTempK"):
            self._gwTempK = tk.copy()

    def localFromOwned(self, values):
        """
        Local array (``lpoints`` rows, the layout of `setTectonics`) from
        values given on this rank's OWNED nodes only (`getOwnedNodes` order):
        the ghost rows take their owners' values. For a code that provides
        data at the owned nodes (ASPECT evaluates its solution once per
        node). COLLECTIVE.

        Scratch Vecs: ``tmpL`` and ``tmp1`` (left holding the last column).

        :arg values: ``(nowned,)`` or ``(nowned, k)`` array
        :return: ``(lpoints,)`` or ``(lpoints, k)`` array
        """
        values = np.asarray(values, dtype=np.float64)
        own = self.glIDs
        if values.shape[0] != len(own):
            raise ValueError("localFromOwned: expected %d owned rows, got %d"
                             % (len(own), values.shape[0]))
        cols = values.reshape(len(own), -1)
        out = np.zeros((self.lpoints, cols.shape[1]))
        for k in range(cols.shape[1]):
            arr = np.zeros(self.lpoints)
            arr[own] = cols[:, k]
            self.tmpL.setArray(arr)
            self.localToGlobal(self.tmpL, self.tmp1)
            self.dm.globalToLocal(self.tmp1, self.tmpL)
            out[:, k] = self.tmpL.getArray()
        return out[:, 0] if values.ndim == 1 else out

    @property
    def time(self):
        """Current model time (yr)."""
        return self.tNow

    def destroy(self):
        """
        Destroy PETSc DMPlex objects and associated Petsc local/global Vectors and Matrices.

        Safely quit model.
        """

        # When `showlog` is set, dump the PETSc Log summary (KSP/SNES/TS solver
        # timings, flop counts, MPI reductions) so solver-level performance is
        # captured alongside the wall-clock phase profile. Best-effort: a
        # missing viewer/log API must not break a clean shutdown.
        if getattr(self, "showlog", False) and getattr(self, "log", None) is not None:
            try:
                import petsc4py

                viewer = petsc4py.PETSc.Viewer().createASCII(
                    os.path.join(self.outputDir, "petsc_log.txt"),
                    comm=PCOMM,
                )
                petsc4py.PETSc.Log.view(viewer)
                viewer.destroy()
            except Exception:
                pass

        _UnstMesh.destroy_DMPlex(self)

        return
