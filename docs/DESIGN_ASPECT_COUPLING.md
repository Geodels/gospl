# Two-way coupling with ASPECT (design note, branch `feat/aspect-coupling`)

goSPL computes the surface processes (erosion, transport, deposition) of an
ASPECT geodynamic model: ASPECT gives goSPL the surface velocity, goSPL
returns the change of the topography, which moves ASPECT's top boundary. The
load of the eroded and deposited material then acts on the mantle and
lithosphere in ASPECT itself.

Status (2026-12-01): design. Done on the branch: goSPL on any communicator
whoever initialised PETSc (`gospl.set_comm`), the one-way coupling through
files (`scripts/aspect_to_gospl.py`), the step API (`Model.runStep`,
`advance`, `getField`, `getLocalIDs`, `getOwnedNodes`), tectonic rates from
memory (`Tectonics.setTectonics`) and goSPL on a sub-communicator
(`gospl.COMM`). Read with ASPECT `main` at `4f97e03` (2026-11-27).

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
composition) needs small changes in ASPECT (section 5).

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
2. `model.setTectonics(upsub, hdisp, ...)` on the local nodes. The owned
   nodes' values must reach the ghosts: one `localToGlobal` / `globalToLocal`
   of each field, or `setTectonics` accepting owned rows (a small extension).
3. `h0 = model.getField("elev")`; `model.advance(t_aspect)`;
   `dh = getField("elev") - h0` on the owned nodes. Since the uplift is
   applied by goSPL, `dh` is the total surface motion, as with FastScape.
4. Return `dh`, smoothed (2.4).

### 2.3 Time steps

ASPECT's step changes with its CFL condition; goSPL's `dt` is fixed in its
input. Two options:

- **(a) Whole goSPL steps, remainder carried (first version).** `advance`
  runs the steps that fit before `t_aspect`; the rest of the interval is
  done at the next call. The returned `dh` lags by less than one goSPL step;
  over many steps nothing is lost. Choose goSPL's `dt` a few times smaller
  than ASPECT's typical step (FastScape: 5 sub-steps by default).
- **(b) goSPL steps fitted to each interval**, `dt = dt_aspect / n`. Exact
  in time, but every cached operator that contains `dt` must notice the
  change. Only the advection checks it now (`_advDt`); the hillslope, marine,
  soil and flexure caches must be audited first. Later, if (a) shows a
  measurable lag effect.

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

`checkpoint_model_grid`: goSPL has no "save now" yet; its restart reads an
output step. First version: a goSPL output written at the checkpoint
(`visModel` at that time, in `landlab_checkpoints/<id>/`) and a restart
reading it. A goSPL restart must reproduce the continuous run
(`tests/test_restart.py`); the same test is needed for a restart at an
arbitrary step.

## 3. Phases

| phase | content | needs | test |
|---|---|---|---|
| A0 spike | build ASPECT with `ASPECT_WITH_PYTHON`/`LANDLAB` (deal.II + Trilinos); run `tests/mesh_deformation/landlab_*`; load a 20-line module importing goSPL and running 2 steps of a box | a machine to build ASPECT (Gadi or local) | ASPECT's Landlab tests pass; goSPL runs inside ASPECT; clean exit |
| A1 box, 1 rank | the adapter (2.1 to 2.5), time option (a), smoothing | A0 | pure-Python tests calling the adapter like ASPECT (no ASPECT needed); in ASPECT: an eroding box (the FastScape cookbook geometry) |
| A2 sphere | radial/tangential velocities, radius scaling | A1 | rigid rotation (zero `dh` from advection of a flat surface), uplift of a cap |
| A3 restart | checkpoint/load (2.6) | A1 | restarted coupled run = continuous run |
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

## 6. Open questions (for the maintainer)

1. Target machine and ASPECT build: Gadi or local; deal.II with or without
   PETSc (section 4)?
2. Box first (comparison with ASPECT-FastScape, same cookbook) or sphere first
   (what FastScape cannot do)?
3. Is goSPL on one rank acceptable for the first studies (it limits the goSPL
   mesh to what one core runs in an ASPECT step), or should A4 (an ASPECT
   pull request) come early?
4. Which ASPECT fields should drive goSPL parameters (A5): rock type, strain
   rate, temperature?
