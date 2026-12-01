.. _running:

==================
Running goSPL
==================

Once the :ref:`input file <inputfile>` is ready, a goSPL simulation can be
launched either from the command line or from a Python script — both run the
same forward model.

.. contents:: On this page
   :local:
   :depth: 1

Command line
------------

Installing goSPL provides a ``gospl`` console command:

.. code-block:: bash

    # serial
    gospl -i input.yml

    # parallel (recommended) — choose any number of processes
    mpirun -np 8 gospl -i input.yml -v

Options:

- ``-i`` / ``--input`` *(required)* — the YAML input file.
- ``-v`` / ``--verbose`` — print per-step model progress (phase-grouped). The
  first line reports the goSPL version. It also prints ``[zprobe]`` lines: the
  global elevation extremes after each stage, with the input-mesh node id of the
  maximum (the row of the mesh ``.npz`` file, the same on any number of
  processors), the volume and peak thickness of each deposit that has no upper
  bound, and the stage that raised the maximum. They are the first place to look
  for the origin of a spike. Two flow-routing lines may also appear: ``[flow]
  routing solve: N un-drained cell(s) made local sinks … (trapped volume
  kept)`` means a routing system was singular on a few cells (a closed flow
  loop); those cells were made local sinks and the volume reaching them was
  deposited in place. It is preceded by a ``[flow] routing repair region``
  block listing the cells (input-mesh id, lon/lat, elevation, filled surfaces,
  pit id, upstream donor cells). ``[flow] routing repair failed …`` means the
  repair did not converge and that routing pass was discarded. Either line is
  worth reporting with the block: it usually points to a topography or routing
  issue on those cells.
- ``--log`` — write the PETSc solver log summary.
- ``--profile`` — record a per-phase wall-clock profile (``profile.json``). For a
  finer split of a slow step (marine smoother, eps-fill, cascades, sediment
  routing, SPL solve), run ``mpirun -n N python scripts/stage_profile.py
  input.yml`` from the source tree on a two or three step window: it prints the
  wall time per sub-stage on rank 0 and on the slowest rank.
- ``--summary FILE`` — write one machine-readable JSON record per time step to
  ``FILE`` (JSON Lines): elevation range, NaN/inf counts, the step's eroded /
  deposited volume, per-phase wall time, flow-solver iteration counts and
  notable solver events (ponded un-drained regions, stalled cascades, SNES
  fallbacks). Read it with ``gospl-inspect --summary FILE``. The same option is
  ``Model(..., summary="run.jsonl")`` from Python.
- ``--version`` — print the goSPL version and exit.

``--i`` / ``--v`` are accepted as aliases of ``--input`` / ``--verbose``. The
equivalent ``python -m gospl -i input.yml -v`` is available without a
console-script install. Note that **fast mode** is not a flag — set
``domain: fast: true`` in the input file.

Python script
-------------

The command above is a thin wrapper around the :class:`~gospl.model.Model`
class, so a run can equally be driven from Python (handy for parameter sweeps,
notebooks or coupling):

.. code-block:: python

    from gospl.model import Model as sim

    # Read the input file  (filename, verbose, showlog)
    model = sim(args.input, args.verbose, args.log)

    # Run the forward model
    model.runProcesses()

    # Clean up the PETSc objects
    model.destroy()

Launch it under MPI the same way as any mpi4py program::

    mpirun -np 8 python run_model.py -i input.yml

The number of processes used to **run** the model is independent of the number
used later for post-processing.

.. _running_restart:

Restarting a run
----------------

A run restarts from one of its outputs with ``time: rstep: N`` in the input
file (output ``N``, at ``start + N * tout``). From Python it can also stop and
restart at **any time** through a checkpoint:

.. code-block:: python

    from gospl.model import Model

    model = Model("input.yml", verbose=False)
    model.advance(1.3e6)                  # any time
    model.checkpoint("ck_1.3Myr")         # folder: the state at 1.3 Myr
    model.destroy()

    # later, possibly in another job and on another number of processors
    model = Model("input.yml", verbose=False, restart="ck_1.3Myr")
    model.advance(model.tEnd)
    model.finalise()
    model.destroy()

A checkpoint folder holds the restart fields of the outputs (one HDF5 file per
processor and the stratigraphy, double precision, with the ``restart`` group of
the state carried between steps, see :ref:`outputs`) and ``gospl_state.json``
(time, output and layer counters, flexure interval, the event counter of each
forcing table, plate-motion state). The restarted run replays the forcing of
the time it stopped at, so the climate, sea-level, erodibility, Te and
tectonic events active then are used, and continues writing outputs in the
same folder at the same times. Use the same input file.

**Another number of processors.** A checkpoint, or the outputs of ``rstep``,
can be read on a different number of processors than wrote them: each
processor then reads every file and keeps the rows of its own nodes, each node
from the processor that owned it (the files record the input-mesh index of
each row and which rows the processor owned). The restarted state is the same
node by node (``tests/test_restart.py::test_restart_on_another_number_of_ranks``,
2 to 3 and 3 to 1 processors). Outputs written before December 2026 lack that
record and restart only on the number of processors that wrote them. Reading
every file on every processor is slower than the direct read of a restart on
the same number; it is done once, at the restart.

What a restart reproduces (``tests/test_restart.py``): the state at the
restart time exactly, for the modules tested: stratigraphy and dual
lithology, carbonates and pelagic rain, karst, provenance, soil, groundwater
and its geochemistry (river and marine solutes included), the glacial model,
flexure (also within a flexure interval), orography, horizontal motion with
every scheme, closed and cyclic boundaries. Gravity currents, waves and
coastal erosion have no restart test yet. The steps after
it agree with the run that did not stop to round-off: a few iterative solves
start from the previous step's solution, which is not saved, and on knife
edges (a lake about to overflow, a drainage capture) that round-off can grow
over many steps, as between runs on different numbers of processors.

.. _running_coupling:

Driving goSPL step by step (coupling)
-------------------------------------

Another code (a geodynamic model, a climate model, a script) can drive goSPL
step by step and give it the tectonic rates at every coupling interval,
instead of the ``tectonics`` events of the input file:

.. code-block:: python

    from gospl.model import Model

    model = Model("input.yml", verbose=False)
    ids = model.getLocalIDs()          # input-mesh index of each local node
    t = model.time
    while t < model.tEnd:
        t_next = t + 50.0e3            # coupling interval: whole time steps
        upsub, hdisp = rates_from_the_other_code(t, t_next)   # whole mesh, m/yr
        model.setTectonics(upsub=upsub[ids], hdisp=hdisp[ids])
        t = model.advance(t_next)
        elev = model.getField("elev")  # this rank's nodes, local order
    model.finalise()
    model.destroy()

- ``runStep()`` runs one time step; ``advance(t)`` runs steps until the model
  time reaches ``t`` (whole steps: choose intervals that are a whole number of
  ``dt``) or the end time, whose last output it writes; ``finalise()`` writes
  the end-of-run reports (``--profile``, ``--summary``). ``runProcesses()`` is a
  loop over ``runStep()``, so a run driven this way gives the same result as the
  input file's run, and the outputs are written at the same times.
- ``setTectonics(upsub=None, hdisp=None, duration=None, whole=False)`` sets the
  vertical rate ``upsub`` (m/yr) and the horizontal rate ``hdisp`` (m/yr, ``(n,
  3)``: ``(vx, vy, 0)`` on a flat mesh, the Cartesian velocity on a sphere) from
  the next step on, until the next call. The arrays hold this rank's nodes in
  local order (``lpoints``, ``getLocalIDs()`` gives their input-mesh indices),
  or the whole input mesh with ``whole=True``. Once it is called, the
  ``tectonics`` events of the input file are ignored. With ``advect: interp``
  the horizontal rates must cover the whole mesh (``whole=True``) and
  ``duration`` (years, whole time steps) gives the interval over which the
  displacement is applied (at its end, or in ``interp_remap`` remaps); the
  Eulerian schemes (``upwind``, ``iioe1``, ``iioe2``) move the surface at every
  step.
- ``getField(name)`` returns a copy of ``elev``, ``erodep``, ``EDrate``, ``FA``
  or ``fillFA`` on this rank's nodes; ``getOwnedNodes()`` gives the local
  indices of the nodes the rank owns (the others are ghost copies), so the
  owned rows of every rank give each input-mesh node once.

Call every method on every MPI rank (``runStep``, ``advance``, ``finalise`` and
``setTectonics`` with ``advect: interp`` are collective). Set in memory or read
from files, the same rates give bitwise the same run (``tests/test_coupling.py``).
For ASPECT, ``scripts/aspect_to_gospl.py`` converts its surface velocities into
``tectonics`` events on a goSPL mesh (one-way coupling through files); the
two-way coupling is below.

**Two-way coupling with ASPECT.** ASPECT's surface-process plugin (mesh
deformation model ``landlab``, ASPECT configured with ``ASPECT_WITH_PYTHON``
and ``ASPECT_WITH_LANDLAB``) loads a Python module and calls it at every
ASPECT step; ``gospl.coupling.aspect`` is that module for goSPL. ASPECT gives
goSPL the velocity of its top surface at goSPL's nodes, goSPL uses it as uplift
and horizontal motion, runs its processes and returns the change of the
topography, which moves ASPECT's surface (so ASPECT carries the load of
erosion and deposition). Put a two-line script next to the ASPECT parameter
file, here ``gospl_surface.py``:

.. code-block:: python

    from gospl.coupling.aspect import *
    configure(input="gospl.yml", outer_radius=6336.0e3)   # shell: ASPECT's outer radius

and select it in the ASPECT parameter file:

.. code-block:: text

    subsection Mesh deformation
      set Mesh deformation boundary indicators = top: landlab
      subsection Landlab
        set Script path = ./
        set Script name = gospl_surface
        set MPI ranks for Landlab = 1
      end
    end

- Geometries: a 3-D box on a flat goSPL mesh (``xy_offset``: ASPECT x, y minus
  goSPL x, y), a 3-D spherical shell on a global goSPL mesh (``outer_radius``
  required; the horizontal velocity is scaled to goSPL's radius, the same
  angular velocity), a 2-D box on a flat goSPL mesh (``profile_axis``: the
  goSPL axis along ASPECT's profile; the change is averaged across the other
  axis).
- goSPL is the master of the topography: ASPECT's initial surface is goSPL's
  initial elevation minus ``datum``. goSPL's flexure must be off; horizontal
  motion needs ``advect`` in the goSPL input. goSPL writes its own outputs.
- Time: see *Time steps* below.
- ASPECT gives each of its surface nodes the change at the nearest goSPL node.
  With a goSPL mesh much finer than ASPECT's surface, set ``smoothing`` (m,
  about ASPECT's surface spacing).
- ASPECT runs this module on ``MPI ranks for Landlab`` ranks, currently 1:
  ASPECT rejects more (one check in ``Landlab<dim>::parse_parameters``,
  ``source/mesh_deformation/landlab.cc``, the only ASPECT change goSPL on
  several ranks needs; goSPL is ready, ``gospl.set_comm`` below). The other
  possible ASPECT changes are listed in the design note (section 6).
- Restart: at each ASPECT checkpoint goSPL writes a checkpoint
  (:ref:`running_restart`) in ASPECT's ``landlab_checkpoints/<id>/``; when
  ASPECT restarts from it, goSPL continues from the same time (same goSPL
  input; the number of goSPL ranks may change).

**Time steps.** ASPECT and goSPL do not exchange time steps: ASPECT's step
changes with its CFL condition (often 1 to 100 kyr in lithosphere models, and
from one step to the next), goSPL keeps the fixed ``dt`` of its input. At each
ASPECT step:

1. ASPECT calls ``update_until`` with its model time (the end of the step it
   computes, in seconds) and its step size;
2. the adapter converts the time to goSPL's clock: ``t = time / year +
   time_offset`` (ASPECT's year of 365.2425 days);
3. it runs the whole goSPL steps that fit before ``t``: ``n = floor((t -
   tNow) / dt)`` (stopping at goSPL's end time), with ASPECT's surface
   velocity of this call as the uplift and horizontal motion of all of them;
4. it returns the change of the topography over these ``n`` steps (m), which
   ASPECT divides by its own step to get the velocity of its surface.

The rest of the interval is done at the next call: goSPL's clock lags ASPECT's
by less than one goSPL step, and over many steps nothing is lost (after every
ASPECT step, ASPECT's surface equals goSPL's elevation, tested with the
mock). ASPECT's step 0 has no length: goSPL runs no step. For example, with
goSPL's ``dt = 2.5`` kyr and ASPECT steps ending at 1.7, 4.8, 7.1 and 10 kyr,
goSPL runs 0, 1, 1 and 2 steps and reaches 0, 2.5, 5 and 10 kyr. Hence:

- choose goSPL's ``dt`` a few times smaller than ASPECT's typical step (the
  FastScape plugin uses 5 sub-steps by default): with ASPECT steps shorter than
  goSPL's ``dt``, some ASPECT steps get no change and a later one a whole goSPL
  step, so ASPECT's surface moves in jumps;
- cap ASPECT's steps (``Maximum time step``) when they could grow to many
  goSPL steps: within one ASPECT step goSPL uses the same velocity throughout;
- goSPL's end time should not be before ASPECT's; goSPL never changes ASPECT's
  step.

Without ASPECT, ``gospl.coupling.mock_aspect`` drives the same module through
ASPECT's calls (velocity given as a function, ASPECT's surface as a set of
nodes moved as ASPECT moves them), to check a set-up on any number of ranks:

.. code-block:: python

    import numpy as np
    from gospl.coupling import mock_aspect as ma

    def velocity(points, t):                  # m/s at the points, t in s
        v = np.zeros_like(points)
        v[:, 2] = 1.0e-3 / ma.YEAR            # 1 mm/yr of uplift
        return v

    times = np.linspace(0.0, 1.0e5, 21) * ma.YEAR
    surface = ma.box_surface(0.0, 100.0e3, 0.0, 100.0e3, 26, 26, top=660.0e3)
    res = ma.run("gospl_surface.py", velocity, times, surface, dim=3)

Design and limits: ``docs/DESIGN_ASPECT_COUPLING.md``.

**goSPL on part of the ranks.** In a coupled job goSPL can run on a subset of
the MPI ranks, the other code on the rest, whoever initialised PETSc. Give
goSPL its communicator with ``gospl.set_comm`` *before* importing any other
goSPL module; goSPL then runs all its collectives and creates all its PETSc
objects on it (``gospl.COMM`` for mpi4py, ``gospl.PCOMM`` for petsc4py):

.. code-block:: python

    from mpi4py import MPI

    world = MPI.COMM_WORLD
    color = 0 if world.rank < 8 else 1        # 8 ranks for goSPL
    comm = world.Split(color, world.rank)
    if color == 0:
        import gospl
        gospl.set_comm(comm)                  # before any other goSPL import
        from gospl.model import Model
        model = Model("input.yml", verbose=False)
        ...                                   # exchange with the other ranks on `world`
    else:
        ...                                   # the other code, on `comm`

This works when PETSc is already initialised on all the ranks by the other
code (for example ASPECT, whose deal.II initialises PETSc when it is built
with it): goSPL then shares that PETSc library, so petsc4py must be built
against it. Without ``set_comm``, goSPL uses PETSc's world communicator,
``MPI_COMM_WORLD`` unless the program called ``petsc4py.init(comm=...)``
before importing goSPL. Two goSPL models on the two halves of a 4-rank job,
or one model on one rank of it, give bitwise the results of each model run
alone (``tests/test_coupling.py::test_models_on_part_of_the_ranks``).


Environment variables
---------------------

Everything that shapes a simulation lives in the YAML input file. The handful of
variables below are **solver escape hatches**, not model parameters: they exist
so a run that trips a numerical edge case can be nursed through it, or so a
solver choice can be re-measured, without editing the code. Leave them unset
unless a run has actually failed or slowed in the way described.

.. list-table::
   :header-rows: 1
   :widths: 26 12 62

   * - Variable
     - Default
     - Effect
   * - ``GOSPL_UNDRAINED_CAP``
     - ``0.005``
     - How many cells may fail to converge in a flow solve before the failure
       stops counting as benign ponding. Below the cap the cells pond and the
       run continues; above it the main discharge solve aborts. A value below 1
       is a fraction of the mesh, a value of 1 or more an absolute node count.
       Raise it when a wide, genuinely closed basin is aborting the run (see
       :ref:`flow`).
   * - ``GOSPL_FLOW_KSP``
     - ``fgmres``
     - Krylov solver for the implicit drainage-area system. ``richardson`` is
       the stationary escape hatch kept for experiments; it is *not* a remedy
       for a non-convergent solve, since it is also what the bounded fallback
       already tried.
   * - ``GOSPL_FLOW_PC``
     - ``bjacobi``
     - Preconditioner for the same system.
   * - ``GOSPL_FLOW_IDA_EXACT``
     - unset
     - Exact-factorisation retry of a failed routing solve (long single-file
       drainage chains, see :ref:`flow`). Unset: tried after a failure and kept
       once it succeeds. ``1`` uses it from the first solve, ``0`` disables it.
   * - ``GOSPL_FLOW_DAG``
     - ``1``
     - Drainage-order solve of the routing and stream power law systems
       (an exact pass from the outlets in each processor's block, see
       :ref:`flow`). ``0`` goes back to the iterative solver and the LU
       factorisation retry.
   * - ``GOSPL_SED_SWEEP``
     - ``1``
     - Continental sediment cascade done in one pass along the drainage order
       (each depression keeps what fits and passes the rest on, see
       :ref:`dep`). ``0`` goes back to the spill-over rounds (one flow
       direction build and one routing solve per round).
   * - ``GOSPL_OCEAN_SWEEP``
     - ``1``
     - Marine clinoform cascade done in one pass along the drainage order of
       the sea floor when no provenance or lithology columns are routed (with
       columns the hop-by-hop cascade is always used). ``0`` uses the
       hop-by-hop cascade in every case.
   * - ``GOSPL_GRAV_SWEEP``
     - ``1``
     - Gravity-current routing done in one pass along the drainage order of
       the gravity network, all columns together. ``0`` goes back to one
       routing solve per column and per room-capping pass.
   * - ``GOSPL_COLUMN_BATCH``
     - ``1``
     - Marine diffusion of the provenance and lithology columns solved for
       all columns together. ``0`` solves one column at a time.
   * - ``GOSPL_CASCADE_REL_FLOOR``
     - ``1.e-3``
     - Fraction of the first pass's residual flux at which the downstream
       cascade is considered converged and stops. ``0`` disables the exit.
   * - ``GOSPL_CASCADE_PATIENCE``
     - ``3``
     - Consecutive cascade passes that may fail to shrink the residual by 0.1 %
       before the remaining water is declared un-drainable and left ponded.
   * - ``GOSPL_CASCADE_MAX_STEPS``
     - ``100``
     - Hard backstop on the number of cascade passes in one step.

Set them the same way on every rank, in front of the launcher, so the whole job
agrees:

.. code-block:: bash

    GOSPL_UNDRAINED_CAP=0.02 mpirun -np 144 gospl -i input.yml -v

.. _running_partitioner:

PETSc options: the mesh partitioner
-----------------------------------

goSPL reads PETSc's options database, so PETSc settings can be changed without
editing the code, through the ``PETSC_OPTIONS`` environment variable. The
``gospl`` command rejects PETSc options given after its own arguments
("unrecognized arguments"); a Python script that calls ``Model`` accepts them on
its command line, since goSPL hands ``sys.argv`` to PETSc.

The most useful one at scale is the **partitioner** that splits the mesh between
the MPI processes. goSPL selects ParMETIS and then reads the options, so
``-petscpartitioner_type`` overrides it:

.. code-block:: bash

    # PT-Scotch instead of ParMETIS (add -petscpartitioner_view to print the one used)
    PETSC_OPTIONS="-petscpartitioner_type ptscotch" mpirun -np 96 gospl -i input.yml

    # the same from a Python script
    mpirun -np 96 python run_model.py -petscpartitioner_type ptscotch

Accepted types are those of PETSc's ``PetscPartitioner`` that your PETSc build
includes: ``parmetis`` (the default), ``ptscotch``, ``simple`` (contiguous blocks,
for tests) and ``shell``. Things to know before changing it:

- A different partitioner gives a different partition, so a run on several
  processes matches an earlier ParMETIS run only to the solver tolerances, not
  bit for bit (a run on one process is unaffected).
- The partitioning itself is a small part of the set-up: about 2.8 of 32 s on a
  2.6M-node sphere at 8 processes, against 9 s for the serial mesh build and
  10 s for distributing it (November 2026). Another partitioner changes the
  balance of the parts more than the set-up time.
- The type must be compiled into your PETSc (``ptscotch`` is in the conda-forge
  PETSc; check a cluster's PETSc module with ``-petscpartitioner_view``, which
  prints the type actually used).

Post-processing & utility commands
----------------------------------

Installing goSPL also provides several command-line tools (each is equally
``python -m gospl.<module>`` if you haven't reinstalled to register the
console scripts). They read the model output in the ``h5`` directory; the
:ref:`output fields <outputs>` page describes what each variable means.

Stratigraphic volume for ParaView — ``gospl-strata-volume``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Stacks the recorded layers into a 3-D **wedge (triangular-prism) volume** and
writes an XDMF (per-partition HDF5 + one ``.xdmf``) for ParaView::

    gospl-strata-volume --h5dir myrun/h5                       # --field basic (default)
    gospl-strata-volume --h5dir myrun/h5 --field lithology     # or provenance
    mpirun -np 4 gospl-strata-volume --h5dir myrun/h5 --field provenance \
        --tout 100000                                          # ParaView time in yr

Key options: ``--outdir``/``--out`` (default ``strata``), ``--field
basic|lithology|provenance``, ``--tout``/``--tstart`` (label time in years),
``--steps``, ``--first-layer``. Runs serially or under ``mpirun`` (partitions
split across ranks, independent of the run's processor count).

Per-cell fields attached to every wedge: ``thickness``, ``elevation``
(wedge mid-height) and ``layer`` (the recorded stratigraphic-layer index)
always. ``--field basic`` (the **default**) adds just the per-layer
``porosity`` and needs nothing beyond a plain stratigraphy run (no dual
lithology, no provenance) — use it for a single-lithology run. ``--field
lithology`` adds coarse/fine thickness,
fine fraction and per-fraction porosity; ``--field provenance`` adds the
per-class volume fraction (``src_classN``), the ``dominant`` source class and
the per-layer ``porosity`` (plus ``phiFine`` for a dual-lithology run). An
eroded / pinched-out layer (zero thickness, hence no source) inherits the
``dominant`` source and composition of the cell directly below it in the
column, so it never renders as a no-source cell.

When the run used the :ref:`groundwater / duricrust <surfproc>` feature, every
field mode also attaches a per-layer ``induration`` (0–1) cell field — the
archived diagenetic crust degree ``stratDuri`` — so a cross-section shows buried
and exhumed duricrusts directly (no extra flag needed; absent for non-groundwater
runs).

Publication sections, wells & Wheeler — ``gospl-section``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Vector (PDF/SVG) stratigraphic figures via matplotlib::

    # vertical cross-section coloured by lithology, with surface + basement lines
    gospl-section --h5dir myrun/h5 --mesh input/mesh.npz:v:c --kind cross \
        --along x --color-by lithology --out section.pdf

    gospl-section ... --kind slice   --z -50          # map at elevation z
    gospl-section ... --kind well    --xy 4.2e5,3.1e5  # synthetic borehole
    gospl-section ... --kind wheeler --color-by thickness \
        --strat-dt 1e4                                 # chronostratigraphic chart

    # depositional facies from the deposition water depth, exaggerated x10,
    # custom figure size, an interface line every 2 layers
    gospl-section ... --kind cross --color-by facies --vexag 10 \
        --figsize 12,3 --layer-lines 2

``--color-by`` ∈ {deposition, thickness, lithology, coarse, porosity, age,
provenance, **facies**}; ``--along x|y`` or ``--path x0,y0;x1,y1;...``. The
cross-section y-axis shows **true elevation**; ``--vexag`` applies a real
vertical exaggeration (data aspect, labels stay true); ``--figsize W,H`` sets
the figure size; ``--layer-lines N`` overlays a thin interface line every N
layers. **``facies``** classifies each layer by the **water depth at
deposition** (``sea_level − stratZ``): fluvial/deltaic plain (subaerial),
shoreface (0–20 m), distal offshore (20–50 m), upper slope (50–75 m), lower
slope (>75 m) — all tunable via ``--facies-depths`` (bin edges) and
``--facies-colors``; ``--color-by facies`` works for both ``cross`` and
``wheeler`` (the Wheeler shoreline overlay is the subaerial↔marine boundary,
consistent with the facies). ``--figsize`` applies to every ``--kind``. The
**time axis** of the Wheeler / ``age`` colouring is the **real simulation
time**: the per-layer interval is derived from the step's stratal display time
(the ``.xmf`` ``Time``) so the surface layer maps to that time —
``--strat-dt YR`` overrides it. The sea-level datum (section line / Wheeler
shoreline trajectory / facies depth reference) is **read from the simulation**
for the step by default (the step's ``.xmf`` ``sea`` constant);
``--sea-level FLOAT`` overrides it. ``--legend-loc`` positions the legend
(e.g. ``'upper left'``), ``--title-fontsize`` sets the title size, and
``--xlim MIN,MAX`` / ``--ylim MIN,MAX`` clip the cross-section / Wheeler to a
distance / elevation (or time) window (pinning a limit leaves the aspect auto,
so ``--vexag`` then has no effect). ``--figsize`` is honoured in the saved file
by default (pass
``--tight`` to crop to content instead); for the cross-section, ``--vexag``
exaggerates via the data aspect *without* overriding ``--figsize``. Horizontal
**distance is labelled in km and time in ky** (the data stay in m / yr). The
synthetic **well** draws its colour bar **horizontally at the base** (few ticks,
small font, so it stays readable for a tall narrow ``figsize`` like ``1,8``);
:func:`~gospl.analyse.stratasection.well_panel` draws **several wells on one
figure** with a shared colour scale and a single colour bar (titled ``well 1``,
``well 2``, … by default, or pass ``labels``).
The same functions are importable for
notebooks (with extra keyword args — ``figsize``, ``layer_lines``,
``facies_depths``, ``facies_colors``, ``facies_labels``, ``legend_loc``,
``title_fontsize``, ``xlim``, ``ylim``, well ``cbar_orientation`` / ``vmin`` /
``vmax`` / ``colorbar`` / ``ylim``, panel ``labels`` / ``vmin`` / ``vmax`` /
``ylim``)
(:func:`~gospl.analyse.stratasection.cross_section`,
:func:`~gospl.analyse.stratasection.horizontal_slice`,
:func:`~gospl.analyse.stratasection.synthetic_well`,
:func:`~gospl.analyse.stratasection.wheeler`,
:func:`~gospl.analyse.stratasection.well_panel`).

Merged VTK files: ``gospl-vtu``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Writes the run as one ``.vtu`` file per output step on the input mesh (every
field, or a chosen list), plus a ``.pvd`` collection for ParaView, to hand a run
to another program or a colleague::

    gospl-vtu --mesh input/mesh.npz --h5dir myrun/h5 --name "{myr:g}.vtu" --outdir myrun_vtu

See :ref:`outputs_vtu` for the options.

Regular-grid NetCDF for PyGMT / ArcGIS — ``gospl-grid``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Rasterises the surface to a CF-NetCDF grid with drainage **basins**, **chi** and
drainage area; auto lon/lat for global meshes::

    gospl-grid --h5dir myrun/h5 --mesh input/mesh.npz:v:c --out surface.nc \
        --spacing 1000 --mn 0.5

Base level for catchments/chi defaults to the run's sea level (``--base-level``
overrides); ``--latlim`` crops the polar caps (default 89.9). The sea level
used is written into the NetCDF as the global attribute ``sea_level`` and a
scalar ``sea_level`` variable (and returned in the result dict as
``base_level``), so the grid is self-describing. The priority-flood-**filled**
elevation is also written (``filled``). Every NetCDF variable carries its
``units`` and a ``long_name`` definition (CF-style), so the file is
self-describing. The companion notebook API extracts /
plots per-basin river longitudinal profiles
(:func:`~gospl.analyse.gridexport.basin_rivers`,
:func:`~gospl.analyse.gridexport.plot_long_profile`,
:func:`~gospl.analyse.gridexport.plot_basin_map`). ``plot_long_profile`` plots
the **raw** elevation by default (``which='elev'`` — keeps real lakes /
depressions + interpolation roughness as small peaks); ``which='filled'`` plots
the hydrologically-conditioned elevation, which is **strictly monotonic**
upstream. ``plot_basin_map`` overlays the **sea-level coastline** (the
``elev == sea_level`` contour; defaults to the run's sea level) and takes a
``figsize``.

**Gridding a time series.** :func:`~gospl.analyse.gridexport.grid_export` grids
ONE step, and rebuilds the step-independent geometry (mesh load, KDTree, node
adjacency, point location) every call. For several steps use
:class:`~gospl.analyse.gridexport.GridBuilder`, which builds that geometry once
and exports any number of steps from it::

    from gospl.analyse.gridexport import GridBuilder, to_netcdf

    gb = GridBuilder("myrun/h5", "input/mesh.npz", spacing=0.1, latlim=90)
    for stp in range(11):
        to_netcdf(gb.export(stp), "surface%d.nc" % stp)

On a 5.9 M-node global mesh at 0.1 deg that is ~11 s of setup and ~4 s per
step, against ~42 s per step through ``grid_export`` before these changes — and
the result is identical. The ~4 s assumes ``numba`` is installed (part of the
``analysis`` extra): the sequential part of the raster hydrology runs ~6x faster
compiled, and ``method='python'`` / ``--method python`` selects the pure-Python
reference, which gives the same answer. The cache lives in the instance, so under process-based parallelism
(``joblib``, ``multiprocessing``) give each worker a **chunk of steps** rather
than one step at a time, or the setup is paid per step anyway. Memory scales
with the number of workers (the node-to-triangle adjacency alone is ~284 MB for
an 11.8 M-triangle mesh), so on a large mesh fewer workers is often faster.

Checking a run — ``gospl-inspect``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A quick health check of an output directory, without a notebook. It
reassembles the partitioned HDF5 output onto the input mesh (found through the
YAML goSPL copies into the output directory, or ``--mesh``) and prints the
fields' ranges and NaN/inf counts, the eroded / deposited / net volume between
consecutive outputs, and the largest elevation change between outputs with its
node id and coordinates (the usual first sign of a spike)::

    gospl-inspect outdir                      # overview, budget, spikes
    gospl-inspect outdir --step 12 --json     # one JSON object
    gospl-inspect outdir --compare other_dir  # field-by-field differences
    gospl-inspect --summary run.jsonl         # anomalies in a --summary file

The budget here uses float32 outputs and barycentric cell areas, so a closed
domain closes to about 1e-3; the exact per-step budget is in the ``--summary``
file. ``scripts/budget.py outdir`` prints the budget table only.

Per-basin outflow fluxes — ``gospl-catchment``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For every drainage **basin** of a gridded surface, extract the cell of maximum
water discharge and the cell of maximum sediment load — i.e. each basin's
**river-mouth (outflow) point** and its flux. It reads the ``gospl-grid``
NetCDF directly (it uses the same variable names — ``FA``, ``sedLoad``,
``basin``, ``lon``/``lat`` — falling back to the legacy ``flowDischarge`` /
``sedimentLoad`` / ``basinID`` names, so old files still work). The water flux
defaults to ``FA``; pass ``--flow-var fillFA`` to use the depression-filled
accumulation instead (routes the trunk discharge *through* lakes)::

    gospl-catchment -i index.csv -o flowsed

The index CSV has two columns ``time,netcdf`` (one row per step)::

    time,netcdf
    1,results/surface1.nc
    5,results/surface5.nc
    10,results/surface10.nc

For each step it writes ``flowsed/flow{time}.csv`` and ``flowsed/sed{time}.csv``
(columns ``basin,lon,lat,val``; ``val`` in m³/yr). Basins with ``<= --min-cells``
cells (default 10) are skipped. The per-basin maximum is a single vectorised
``lexsort`` (grouped arg-max), so a global 0.1° grid is processed in ~1 s per
step **serially** — the old MPI fan-out is no longer needed. From a notebook:
:func:`~gospl.analyse.catchment.catchment_flux` (batch → CSVs) and
:func:`~gospl.analyse.catchment.basin_outflow` (one file → two DataFrames).

When the run used the solute **geochemistry**, the gridded surface also carries
the dissolved-solute flux (``riverSolute`` — the routed river dissolved load — and
its per-species fields ``riverSolute_<name>``). ``gospl-catchment`` then also
writes ``flowsed/solute{time}.csv`` — for each basin, the **solute outlet** (cell
of maximum total solute flux) with columns ``basin,lon,lat,val`` **plus one column
per species** (e.g. ``carbonate``, ``silica``), each the species' flux at that
outlet (they sum to ``val``). The total field defaults to ``riverSolute``, falling
back to the raw seepage export ``soluteflux`` (``--solute-var`` overrides). From a
notebook, :func:`~gospl.analyse.catchment.basin_solute_flux` returns that
DataFrame directly, and :func:`~gospl.analyse.catchment.basin_outflow` adds a
``"solute"`` entry when the field is present.

Sediment provenance — ``gospl-provenance``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Source-to-sink attribution (per-basin / per-pixel source mix, transport
distance, optional Cu-fertility layer, per-class budget) → HDF5 + XDMF + CSV,
and regular NetCDF grids with ``--grid``. The source map can change through
time (one map per output step, ``--maps``, from NetCDF grids, ``.vtu`` arrays or
per-vertex or per-triangle arrays), and the run can be read from merged ``.vtu``
files (``--vtu``). See :ref:`provenance <provenance>` for the inputs,
``--cu-weights`` and the time-varying maps.

ELA maps from paleo-temperature — ``gospl-ela``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A **pre-processing** helper that derives the glacier-geometry maps
(``hela``/``hice``) for the ``ice`` block from a per-vertex temperature map by
inverting the lapse rate::

    gospl-ela --temperature t2m.npz --t-key t2m --lapse 0.0065 --t-ela -5 \
        --elevation mesh.npz --z-key z --band 800 --out glaciers_0Ma

Then list the output in the ``ice.glaciers`` time series (``hela: ['glaciers_0Ma',
'hela']`` etc.; see :ref:`surfproc`). ``--reference surface|sealevel`` selects
whether the temperature map is at the surface or reduced to sea level.

Depression-filling the input mesh (``scripts/fill_mesh_pits.py``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Another **pre-processing** helper, run from the repository rather than as a
console command. It applies the model's own priority-flood +
:math:`\mathrm{\epsilon}` to the ``npdata`` mesh, so the simulation starts from
a drainage-consistent surface::

    python scripts/fill_mesh_pits.py input/mesh.npz -o input/mesh_filled.npz \
        --sea-level 0. --check

goSPL fills depressions internally anyway, so this is an initial-condition
change and not a prerequisite. :ref:`fillpits` covers when it is worth doing,
how to declare the outlets (``--sea-level`` / ``--borders`` / ``--outlets``,
plus ``--outlet-mode``) and why a filled surface that will be written to disk
needs ``--backend python --epsilon`` rather than the default ULP increment.

.. note::

   The console commands (``gospl``, ``gospl-strata-volume``, ``gospl-section``,
   ``gospl-grid``, ``gospl-vtu``, ``gospl-catchment``, ``gospl-provenance``, ``gospl-ela``)
   appear after installing
   goSPL. Until then, use the equivalent ``python -m gospl.<module>`` form. The
   analysis tools need the optional extras: ``pip install gospl[analysis]``
   (numba, geopandas, netCDF4, matplotlib). ``scripts/fill_mesh_pits.py`` is
   deliberately not a console script: it is a one-off mesh-conditioning step
   that needs only ``numpy`` and the compiled goSPL extension.

From a Jupyter notebook (import the API)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Every tool is also importable, so it can be driven and the figures shown inline
in a notebook (no CLI needed):

.. code-block:: python

    # --- stratigraphic sections / wells / Wheeler (matplotlib, inline) ---
    from gospl.analyse.stratasection import (
        load_strata, cross_section, horizontal_slice, synthetic_well, wheeler)

    data = load_strata("myrun/h5", "input/mesh.npz", step=20)
    cross_section(data, kind="x", color_by="lithology", vexag=20, sea_level=0)
    synthetic_well(data, 4.2e5, 3.1e5, color_by="porosity")
    wheeler(data, kind="x", color_by="thickness", sea_level=0, dt=1e4)
    horizontal_slice(data, z=-50.0, color_by="age")

    # --- gridded NetCDF + per-basin river profiles (PyGMT/ArcGIS + matplotlib) ---
    from gospl.analyse.gridexport import (
        grid_export, to_netcdf, basin_rivers, plot_long_profile, plot_basin_map)

    g = grid_export("myrun/h5", "input/mesh.npz", step=20, spacing=1000.)
    to_netcdf(g, "surface.nc")                       # for PyGMT / ArcGIS
    riv = basin_rivers(g, basin_id=g["main_basin"], area_threshold=5e6)
    plot_long_profile(riv); plot_basin_map(g, riv)

    # --- ELA maps from temperature (pre-processing) ---
    import numpy as np
    from gospl.tools.ela_from_temperature import derive_ela
    hela, hice = derive_ela(np.load("t2m.npz")["t2m"], 0.0065, -5.0, 800,
                            reference="surface", elevation=np.load("mesh.npz")["z"])

Each plotting call returns the matplotlib ``Axes``/``Figure`` (or PyGMT-ready
NetCDF) so you can tune it for a paper. The wedge volume (``gospl-strata-volume``)
is written for ParaView rather than inline rendering.
