# Two-way coupling with ASPECT (design note, branch `feat/aspect-coupling`)

goSPL computes the surface processes (erosion, transport, deposition) of an
ASPECT geodynamic model: ASPECT gives goSPL the surface velocity, goSPL
returns the change of the topography, which moves ASPECT's top boundary. The
load of the eroded and deposited material then acts on the mantle and
lithosphere in ASPECT itself.

Status (2026-12-01): the adapter (A1, A2) is written and tested without
ASPECT. Done on the branch: `gospl/coupling/aspect.py` (box, 2-D profile and
spherical shell), `gospl/coupling/mock_aspect.py` (ASPECT's calls, without
ASPECT), goSPL on any communicator whoever initialised PETSc
(`gospl.set_comm`), the one-way coupling through files
(`scripts/aspect_to_gospl.py`), the step API (`Model.runStep`, `advance`,
`getField`, `getLocalIDs`, `getOwnedNodes`, `localFromOwned`) and tectonic
rates from memory (`Tectonics.setTectonics`, `flushTectonics`). Restart (A3) is
done too (`Model.checkpoint`, `Model(restart=...)`, the adapter's
`checkpoint_model_grid`/`load_model_grid`). Next: A0 (an ASPECT build). Read with ASPECT `main` at `4f97e03` (2026-11-27).

## 1. What ASPECT offers

ASPECT moves its top boundary through *mesh deformation plugins*
(`include/aspect/mesh_deformation/interface.h`): each step, a plugin returns
a mesh velocity on the boundary nodes (`compute_velocity_constraints_on_boundary`);
the velocities of several plugins on one boundary are added
(`source/mesh_deformation/interface.cc`). Two plugins couple a surface
process code.

### 1.1 FastScape (`source/mesh_deformation/fastscape.cc`, C++, 2,400 lines)

- Box geometries only (`box`, `box with lithosphere boundary indicators`),
  top boundary only. FastScape is a regular grid, built from ASPECT's surface
  resolution (`Additional fastscape refinement` levels finer), with optional
  ghost nodes on the edges.
- Each ASPECT step (from step 1): the surface velocities at the grid nodes are
  collected on rank 0 (`MPI_Ssend`), FastScape runs **serially on rank 0**
  with `Number of fastscape timesteps per aspect timestep` sub-steps (doubled
  until below `Maximum timestep length`), driven by the vertical velocity as
  uplift (`fastscape_set_u`) and the horizontal velocity as advection
  (`fastscape_set_v`).
- After the first step FastScape keeps its own elevation (finer than ASPECT's
  surface): it is the master of the topography.
- Return: `(h_new - h_old) / dt` on the grid, replicated on every rank,
  interpolated (`InterpolatedUniformGridData`) onto ASPECT's surface nodes as
  the vertical mesh velocity. Because the uplift is applied inside FastScape,
  this velocity is the total surface motion (uplift + erosion + deposition +
  advection of relief).
- `boundary_composition`: the compositional fields `sediment_age` and
  `deposition_depth` take a value at the top boundary, so material entering
  through a rising surface is tagged as sediment.
- Restart: elevation, basement and silt fraction saved in ASPECT's checkpoint.
- Marine component, sediment rain, sea level curve, orographic controls.

### 1.2 Landlab, on a generic base class (`source/mesh_deformation/landlab.cc`, 700 lines)

Recent (Sept. to Nov. 2026). It is the template for goSPL:

- `ParallelUnstructuredInterface`
  (`include/aspect/mesh_deformation/parallel_unstructured_interface.h`)
  is written for "external tools such as Fastscape, Landlab, OpenLEM" with
  their own surface mesh. The external code gives the points where it needs
  ASPECT's solution, on each rank its own (`set_evaluation_points`, in the
  undeformed reference geometry). ASPECT finds their owners
  (`RemotePointEvaluation`) and evaluates the solution there each step. It
  then maps the returned values back: each surface DoF of ASPECT takes the
  value of the **nearest** evaluation point
  (`interpolate_external_vector_field_to_surface_support_points`).
- The Landlab plugin embeds Python (`ASPECT_WITH_PYTHON`, `ASPECT_WITH_LANDLAB`;
  `Py_Initialize` in `main.cc`, a `uv` environment, `VIRTUAL_ENV` and
  `PYTHONPATH` honoured) and loads **any** Python module named in the
  parameter file (`Script path`, `Script name`). The module implements:

  | function | called | must return |
  |---|---|---|
  | `initialize(comm)` | once | `comm` is `None` on 1 rank, else the Fortran handle of the sub-communicator of the first `MPI ranks for Landlab` ranks |
  | `set_mesh_information(None)` | at set-up and after a refinement | builds the grid |
  | `get_grid_x(dim)`, `get_grid_y(dim)`, `get_grid_z(dim)` | same | coordinates of this rank's nodes (x, y on a box; x, y, z Cartesian on a sphere, `get_grid_z` only then) |
  | `get_initial_topography(dim)` | start | initial elevation (m) at those nodes: ASPECT deforms its initial mesh with it (the external code is the master from t = 0) |
  | `update_until(solution, aux)` | each step | elevation change (m) at the nodes over the step; ASPECT divides by `dt` and moves the surface along `-g` |
  | `checkpoint_model_grid(d)`, `load_model_grid(d)` | checkpoint, restart | `d`: `Current checkpoint ID` or `Resume checkpoint ID`, `Output directory` |

  `solution` maps `x velocity`, `y velocity`, `z velocity`, `pressure`,
  `temperature`, every compositional field and optionally `strain rate` to
  arrays at the nodes, in **SI units** (m/s); `aux` holds `ASPECT model time`
  (s), `ASPECT timestep size` (s), `ASPECT timestep number`,
  `ASPECT dimension`, `ASPECT output directory`.
- Box and 3-D spherical geometries (the topography moves along gravity, so
  radially on a shell); no 2-D annulus.
- `boundary_composition`: `sediment_age` only.
- **Limits:** `MPI ranks for Landlab` must be 1 (`AssertThrow` in
  `parse_parameters`; the code for more ranks is already there: the
  communicator split and the handle passed to `initialize`); the
  DoF-to-point map is computed by gathering on rank 0.

### 1.3 Consequence

goSPL does not need its own C++ plugin to start: a Python module that
implements the Landlab API with goSPL (`gospl/coupling/aspect.py`, loaded with
`Script name`) gives the two-way coupling on box and spherical geometries,
with ASPECT's own parallel point evaluation and restart hooks. The plugin's
name ("landlab") is only a label for the parameter file. What it cannot do
yet (goSPL on several ranks, lithology of the deposits as boundary
composition) needs small changes in ASPECT (section 6).

## 2. The goSPL adapter

`gospl/coupling/aspect.py`, a module with the functions of section 1.2,
reading a goSPL input file named in an environment variable or a small
`aspect_gospl.yml` next to the ASPECT parameter file (YAML path, datum,
smoothing length, options below).

### 2.1 Set-up

- `initialize(comm)`: `gospl.set_comm(MPI.Comm.f2py(comm))` (or
  `MPI.COMM_SELF` when `comm` is `None`, one rank) before importing
  `gospl.model`, whoever initialised PETSc (section 4); create the `Model`
  (its mesh, initial elevation, flow).
- `get_grid_*`: the coordinates of this rank's **owned** goSPL nodes
  (`getOwnedNodes`), so every node is evaluated once:
  - box: goSPL x, y plus an offset (`xy_offset`) in ASPECT's frame;
  - sphere: the goSPL unit directions times ASPECT's outer radius (the two
    radii differ: 6378137 m in goSPL, 6371 km in ASPECT's default shell).
- `get_initial_topography`: goSPL's elevation minus a datum (`datum`, the
  goSPL elevation of ASPECT's undeformed top, usually 0 = sea level). goSPL
  is the master of the topography, as in both ASPECT plugins.
- Checks: goSPL flexure must be off (ASPECT carries the load; on both it is
  counted twice); the goSPL mesh must cover ASPECT's surface (box) or be
  global (shell); horizontal motion needs `advect` in the goSPL input
  (`interp` with `interp_remap` on a sphere).

### 2.2 Each ASPECT step: `update_until(solution, aux)`

1. Velocities at the owned nodes, m/s to m/yr (ASPECT's `year_in_seconds`,
   365.2425 days): the vertical (box) or radial (sphere) component is the
   uplift `upsub`, the rest the horizontal rate `hdisp` (on a sphere the
   tangential part, scaled by `R_gospl / R_aspect` to keep the angular
   velocity, as in `aspect_to_gospl.py`).
2. `model.setTectonics(upsub, hdisp, ...)` on the local nodes: the owned
   values reach the ghosts with `Model.localFromOwned` (with `advect:
   interp`, the whole-mesh rates are gathered from the owners, as a file
   event reads them).
3. `h0 = model.getField("elev")`; `model.advance(t)` with `t` the last
   whole goSPL step before ASPECT's time; `model.flushTectonics()` (an
   `interp` displacement due at `t` is applied now, so ASPECT sees it after
   this interval, as goSPL's output at `t` does); `dh = getField("elev") - h0`
   on the owned nodes. Since the uplift is
   applied by goSPL, `dh` is the total surface motion, as with FastScape.
4. Return `dh`, smoothed (2.4).

### 2.3 Time steps

ASPECT's step changes with its CFL condition (`CFL number` x cell size /
velocity, capped by `Maximum time step`; often 1 to 100 kyr in lithosphere
models, and different at every step); goSPL's `dt` is fixed in its input. The
two codes do not exchange time steps: ASPECT passes its model time (the end
of the step it computes, `aux["ASPECT model time"]`, s) and its step size;
goSPL never changes ASPECT's step.

**What is implemented, (a) whole goSPL steps with the remainder carried.**
`update_until` converts ASPECT's time to goSPL's clock (`t = time / year +
time_offset`, `year` = 365.2425 days), runs the whole goSPL steps that fit
before it, `n = floor((t - tNow) / dt)` (`advance` to `tNow + n dt`, stopping
at goSPL's end time), with ASPECT's surface velocity of this call as the
uplift and horizontal rates of all `n` steps, and returns the change over
them. ASPECT divides it by its own step. The rest of the interval is done at
the next call: goSPL's clock lags ASPECT's by less than one goSPL step, and
the sum of the returned changes is goSPL's whole change (after every ASPECT
step, ASPECT's surface equals goSPL's elevation:
`test_box_coupling_equals_gospl_alone`). Example: `dt = 2.5` kyr and ASPECT
steps ending at 1.7, 4.8, 7.1, 10 kyr give 0, 1, 1, 2 goSPL steps (goSPL at
0, 2.5, 5, 10 kyr). Choose goSPL's `dt` a few times smaller than ASPECT's
typical step and cap ASPECT's step.

**What fitting goSPL's step to each interval, (b), would add.** goSPL would
run `n = ceil(dt_aspect / dt_max)` steps of `dt_aspect / n` (as the FastScape
plugin does), ending exactly at ASPECT's time at every call:

- *no lag*: the change returned for an ASPECT step is the change over that
  step, so the velocity of ASPECT's surface is the actual rate of that step.
  With (a) it is `n dt / dt_aspect` times the rate, `n` switching between
  neighbouring integers: under a uniform uplift `U`, ASPECT's surface moves at
  between 0.8 U and 1.2 U from one step to the next when ASPECT's step is
  about 5 goSPL steps (and at 0 or 2 U when the steps are comparable). The
  topography itself is right to within one goSPL step's change, and the
  long-term motion is exact: the difference is a step-to-step fluctuation of
  the surface velocity and of the load ASPECT sees, of relative size `dt /
  dt_aspect`;
- *the velocity of each ASPECT step acts over that step only* (with (a) part
  of it acts in the next call's steps);
- checkpoints and ASPECT's outputs at the same time as goSPL's state.

What it costs:

- every cached operator that contains `dt` is rebuilt at every ASPECT step
  (the advection matrix, the linear hillslope and marine diffusion operators,
  the soil and flexure set-ups ...), with their preconditioners: a real cost
  per step where (a) reuses them;
- an audit of those caches first: only the advection checks a change of `dt`
  today (`_advDt`); a cache that does not would silently use the old `dt`;
- goSPL's outputs, layers (`strat`), `flexure: interval` and
  `marineRouteEvery` are defined in time or in steps: with a varying `dt`
  outputs fall at the first step at or after each `tout`, and step counts
  change meaning;
- goSPL's accuracy then depends on ASPECT's step sequence.

So (b) matters when ASPECT's steps are not much longer than goSPL's `dt`, or
when the fluctuation of the surface velocity shows in ASPECT (stresses near
the surface); with `dt` a fifth of ASPECT's step or less the gain is small.
A cheap check before (b): run the coupled model with goSPL's `dt` halved; if
the result does not change, (a) is enough.

### 2.4 Returning the change to ASPECT

ASPECT gives each of its surface DoFs the value of the **nearest** goSPL node.
goSPL's mesh is usually much finer than ASPECT's surface, so a DoF would take
the change of one node: a channel, or the ridge beside it. The adapter
therefore smooths `dh` over about ASPECT's surface spacing before returning it
(`return_smoothing` length: a screened-Poisson smoothing with the cached
goSPL diffusion operator, conservative), so the nearest node carries the mean
change of its surroundings. The volume given to ASPECT then differs from
goSPL's by the sampling error only: it is measured (goSPL volume change vs the
integral of ASPECT's mesh velocity) and reported each step.

### 2.5 Sea level, units, outputs

- Elevations: goSPL `z = datum + ASPECT displacement`; goSPL's sea level
  stays in its own input (a curve if needed).
- goSPL writes its own outputs at its `tout` (the coupled run is a normal
  goSPL run); ASPECT's visualisation shows its deformed surface.

### 2.6 Restart

At each ASPECT checkpoint, `checkpoint_model_grid` calls `Model.checkpoint`
into `<landlab_checkpoints>/<id>/` (the restart fields of the outputs, a
`restart` group of the state carried between steps, and `gospl_state.json`
with the counters). When ASPECT restarts it calls `initialize` then
`load_model_grid`, which builds the model from that folder
(`Model(input, restart=...)`): the forcing of the restart time is replayed and
the run continues as if it had not stopped (`tests/test_restart.py`; the
state is exact, the steps after it agree to round-off). The model is created
at its first use, so a restart does not build it twice. The adapter keeps no
state of its own between ASPECT steps (the remainder is goSPL's time; a plate
displacement is applied at the end of each call).

## 3. Phases

| phase | content | needs | test |
|---|---|---|---|
| A0 spike | build ASPECT with `ASPECT_WITH_PYTHON`/`LANDLAB` (deal.II + Trilinos); run `tests/mesh_deformation/landlab_*`; load a 20-line module importing goSPL and running 2 steps of a box | a machine to build ASPECT (Gadi or local) | ASPECT's Landlab tests pass; goSPL runs inside ASPECT; clean exit |
| A1 box, 1 rank | the adapter (2.1 to 2.5), time option (a), smoothing; **done 2026-12-01** (also the 2-D profile and several goSPL ranks) | none for the adapter; A0 for the run in ASPECT | `tests/test_aspect_adapter.py` through the mock: box (np 1, and 2 of 4 ranks with PETSc on all) bitwise equal to goSPL alone, ASPECT's surface equal to goSPL's elevation at the nearest node after every step, `interp` + remaps equal to file events and without lag, 2-D profile; in ASPECT: an eroding box (the FastScape cookbook geometry) |
| A2 sphere | radial/tangential velocities, radius scaling; **done 2026-12-01** | A1 | rigid rotation + radial uplift with ASPECT's radius != goSPL's: goSPL receives `omega x x_goSPL` and the uplift to 1e-12, the run bitwise equal to goSPL alone with those rates; smoothing keeps the volume to 1e-8 |
| A3 restart | checkpoint/load (2.6); **done 2026-12-01**: goSPL restarts at any time (`Model.checkpoint`, `Model(restart=...)`), the adapter writes and reads `landlab_checkpoints/<id>/`, the model is created lazily (not twice on a restart) | A1 | `test_restart_from_aspect_checkpoint` (mock: checkpoint after ASPECT step 2, new job resumes; np 1 and 2 of 4 ranks): goSPL elevation and ASPECT surface equal to the uninterrupted coupled run (1e-9); `tests/test_restart.py` for goSPL itself |
| A4 goSPL on several ranks | lift `MPI ranks for Landlab == 1` in ASPECT (a pull request to ASPECT; the communicator split and handle are already there); goSPL's side is done (`gospl.set_comm`, section 4) | A1, ASPECT developers | goSPL at np=1 and np=4 inside a 16-rank ASPECT run, same result as np=4 alone |
| A5 coupled physics | erodibility from ASPECT fields (`strain rate`, a rock-type compositional field) with a goSPL `setErodibility`; deposit lithology as `boundary_composition` (C++: a goSPL plugin deriving from the Landlab one, or a generic hook upstream); option (b) of 2.3 | A1 | conservation of the deposit volume in ASPECT's fields |

## 4. MPI and PETSc inside ASPECT

goSPL and ASPECT run in the same processes (embedded Python), one after the
other in each ASPECT step: ASPECT's ranks wait while goSPL runs, as with
FastScape. goSPL then runs on the first `n` ASPECT ranks.

- **PETSc.** goSPL needs petsc4py. If deal.II was built with PETSc, deal.II
  initialises PETSc on `MPI_COMM_WORLD` at start-up (`MPI_InitFinalize`), so
  (1) petsc4py must be built against **that** PETSc (two PETSc libraries in
  one process do not work), and (2) PETSc's world is then ASPECT's: goSPL on a
  subset of ranks (or on 1 rank of a parallel ASPECT run) would call its
  collectives on all ranks and hang. **Done (2026-12-01):** goSPL no longer
  depends on PETSc's world: `gospl.set_comm(comm)`, called by the adapter's
  `initialize` before it imports the model, puts every goSPL collective
  (`gospl.COMM`) and PETSc object (`gospl.PCOMM`) on the communicator ASPECT
  passes (`tests/test_coupling.py::test_models_on_part_of_the_ranks`: PETSc
  initialised on all 4 ranks, goSPL on 2 + 2 or on 1, bitwise equal to the
  models alone). With a deal.II without PETSc (ASPECT's default linear
  algebra is Trilinos), goSPL's own `petsc4py.init` initialises PETSc on
  MPI_COMM_WORLD and `set_comm` works the same. What remains for A0: that
  petsc4py and deal.II load the same PETSc library.
- **mpi4py.** MPI is already initialised by ASPECT; mpi4py then neither
  initialises nor finalises it.
- **Exit order.** `main.cc` finalises Python after MPI (`Py_FinalizeEx` in a
  scope guard created before deal.II's `MPI_InitFinalize`); petsc4py's
  `PetscFinalize` at Python exit would then run after `MPI_Finalize`. The
  adapter should destroy the model and finalise PETSc itself before (a hook
  at ASPECT's end, or `atexit` ordering); A0 must check a clean exit.
- **Threads.** ASPECT may run TBB threads; goSPL must be called from the main
  thread only (it is, through the plugin).

## 5. Alternatives considered

- **A goSPL C++ plugin modelled on FastScape.** Duplicates what
  `ParallelUnstructuredInterface` provides (parallel point evaluation,
  constraints, restart hooks) and ties goSPL to ASPECT's C++ API. Kept only
  for what the Landlab plugin cannot do (deposit lithology, A5), ideally as
  generic hooks upstream.
- **goSPL on separate ranks (MPMD, `mpirun -n A aspect : -n B python`).**
  ASPECT's `main.cc` runs the simulator on `MPI_COMM_WORLD`, so it would need
  a patched ASPECT, and the coupling is sequential, so one code's ranks would
  wait while the other runs. The sub-communicator support is still what lets
  goSPL run on part of ASPECT's ranks (A4).
- **Files between two jobs** (the one-way converter, extended): no feedback
  within a run; restarts at every interval. Kept for one-way studies.

## 6. Changes to ASPECT

The coupling uses ASPECT's existing Python plugin; nothing in its Python API
changes. Changes in ASPECT's C++ (all in `source/mesh_deformation/landlab.cc`
unless stated, ASPECT `main` at `4f97e03`):

| change | where | needed for | size |
|---|---|---|---|
| **Allow more than one rank** for the surface code: remove `AssertThrow(n_landlab_ranks == 1, ...)` and the "Currently, only 1 is supported" note of `MPI ranks for Landlab`; add a check that it is at most ASPECT's number of ranks | `Landlab<dim>::parse_parameters`, `declare_parameters` | goSPL on several ranks (A4); the rest is already there: the communicator split and the Fortran handle passed to `initialize` (`Landlab<dim>::initialize`), evaluation points per rank, the calls made on those ranks only | a few lines; a pull request to ASPECT |
| **Call the module's `finalize()` before MPI is finalised** (a destructor of the plugin, or an end-of-run hook) | `Landlab` (no destructor today); `source/main.cc` finalises Python after MPI | a clean exit: goSPL's PETSc objects destroyed and PETSc finalised while MPI is alive. Needed only if A0 shows errors at exit | a few lines; to confirm in A0 |
| Scale the evaluation-point map: `set_evaluation_points` gathers all points on rank 0 to find each surface DoF's nearest point ("For now, we just gather all data on rank 0") | `source/mesh_deformation/parallel_unstructured_interface.cc` | large goSPL meshes on many ranks (memory and time of rank 0 at set-up and after each refinement) | optional; ASPECT's developers' TODO |
| **Deposit composition as boundary composition**: today `boundary_composition` returns only `sediment_age`; a hook asking the module for other fields at the top boundary (e.g. a `get_boundary_composition(name)` returning values at the evaluation points, interpolated like the velocities) | `Landlab<dim>::boundary_composition` | goSPL's deposit lithology (coarse/fine, carbonates) or provenance class as ASPECT compositional fields (A5) | moderate; optional |

Not needed: restart (ASPECT calls `checkpoint_model_grid` at each checkpoint
and, on restart, `initialize` then `load_model_grid` with the checkpoint
directory and ID, `source/simulator/checkpoint_restart.cc`), ASPECT fields
for goSPL parameters (the velocity, pressure, temperature, every
compositional field and the strain rate are already sent), 2-D boxes and
spherical shells (both supported; a 2-D annulus is not).

## 7. Open questions (for the maintainer)

1. Target machine and ASPECT build: Gadi or local; deal.II with or without
   PETSc (section 4)?
2. Box first (comparison with ASPECT-FastScape, same cookbook) or sphere first
   (what FastScape cannot do)?
3. Is goSPL on one rank acceptable for the first studies (it limits the goSPL
   mesh to what one core runs in an ASPECT step), or should A4 (an ASPECT
   pull request) come early?
4. Which ASPECT fields should drive goSPL parameters (A5): rock type, strain
   rate, temperature?
