# Two-way coupling with ASPECT (design note, branch `feat/aspect-coupling`)

goSPL computes the surface processes (erosion, transport, deposition) of an
ASPECT geodynamic model: ASPECT gives goSPL the surface velocity, goSPL
returns the change of the topography, which moves ASPECT's top boundary. The
load of the eroded and deposited material then acts on the mantle and
lithosphere in ASPECT itself.

Status (2026-12-01): the adapter (A1, A2) is written and tested without
ASPECT, and goSPL's own ASPECT plugin (`contrib/aspect`, not compiled
yet) replaces any change to ASPECT. Done on the branch: `gospl/coupling/aspect.py` (box, 2-D profile and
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
  | `start_after_restart(d)` | restart from a checkpoint without goSPL state (an ASPECT-alone spin-up) | `d`: unused |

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

goSPL needs no change to ASPECT. Its own plugin, `contrib/aspect/gospl.cc`
(mesh deformation model `gospl`), is ASPECT's `landlab` plugin adapted for
goSPL: the same `ParallelUnstructuredInterface` coupling and Python module
functions, compiled against an ASPECT configured with `ASPECT_WITH_PYTHON` as
a shared library (`set Additional shared libraries = libgospl.so`; the build writes `libgospl.release.so`, which ASPECT loads from that name). Compared
with `landlab` it runs goSPL on any number of ASPECT's ranks, evaluates the
additional quantities on every rank (the point evaluation is collective;
`landlab` hangs with `strain rate` on several ASPECT ranks), and calls the
module's `finalize()` while MPI runs (section 6). The Python side,
`gospl/coupling/aspect.py`, works with both plugins (`landlab` on one rank).
The lithology of the deposits as boundary composition would need more C++
(A5).

## 2. The goSPL adapter

`gospl/coupling/aspect.py`, a module with the functions of section 1.2,
reading a goSPL input file named in an environment variable or a small
`aspect_gospl.yml` next to the ASPECT parameter file (YAML path, datum,
smoothing length, options below). With a goSPL mesh much finer than
ASPECT's surface, `configure(exchange=<spacing>)` evaluates ASPECT at
quasi-uniform points of that spacing instead of every goSPL node (added
2026-12-04: on Gadi a coupled refinement-4 shell with goSPL's 5.9 M-node
10 km mesh did 4 steps in 2 h, against 6 steps in 8 min for ASPECT alone);
goSPL interpolates linearly in the points' triangles and returns the
area-weighted mean change of the nodes nearest to each point.
`configure(exchange="aspect")` (2026-12-04) uses ASPECT's own surface nodes
as the points: the `gospl` plugin gathers the undeformed support points of
the mesh deformation on the deforming boundary (one per node, the mapping
of `set_evaluation_points`) and passes them to `set_mesh_information`.
ASPECT gives each surface DoF the value of its nearest evaluation point;
with quasi-uniform points of another lattice, neighbouring nodes took the
same point or skipped one, so every returned change was a field of steps at
ASPECT's node spacing, and they added up from step to step. In the
present-day test (refinement 4, points at 100 km) the Stokes solve went from
67 to 81 iterations during the spin-up to 200, 397, 400 and more than 1000
in the first four coupled steps. With the nodes as points, each node takes
its own value and ASPECT's finite elements interpolate between them.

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
  is the master of the topography, as in both ASPECT plugins. With
  `relative=True` (2026-12) it is 0: ASPECT starts from its undeformed top
  and its surface is the change of goSPL's. This is for a relief ASPECT's density
  structure does not support (today's Earth without its crust and
  lithosphere): given to ASPECT, it relaxed at m/yr and the coupled
  present-day test went unstable after two steps (surface at -25 / +26 km).
  `spinup` (ASPECT years) freezes goSPL at the start and moves ASPECT's
  surface with ASPECT's own vertical velocity (a free surface), so its
  dynamic topography settles before goSPL takes it as uplift; goSPL's clock
  then starts (`t = time / year - spinup + time_offset`).
- `load` (2026-12, `relative=True` only): ASPECT fills a change of its
  surface with its top material, whose density is not the load's (a
  crust corrected to hold today's elevation is about 3,000 kg/m3 on land and
  3,700 at sea, where it stands for the water; a deposit under water weighs
  about 1,000). The adapter returns `dh - e + (rho_e e + rho_w dw) / rho_top`:
  goSPL's erosion and deposition `e` (the change of `erodep` minus the part
  the horizontal motion moved, `Tectonics.movedErodep`) with the density of
  a deposit (grains and porosity, pores wet under the sea) or of the eroded
  rock, plus the change `dw` of the sea's depth (deposits, erosion, ASPECT's
  own motion, sea level) times the water density; `rho_top` a number or
  `f(model, fields)` from ASPECT's fields. goSPL keeps its own elevation.
  With `relative=True` the starting depth is measured on the starting
  surface plus the carried field's advection over the interval (`moved` of
  `_loadCorrection`, 2026-12-15): measured at fixed nodes, a relief ASPECT
  does not hold loaded ASPECT with the water its moving coast displaced
  (-378 to +321 m of ASPECT surface in 1 Myr of a 10 cm/yr drift with the
  processes off, plate-over-plume mock check); guard
  `test_relative_water_not_moved_with_relief` (upwind and interp).
  Guards: `test_load_correction_analytic`, `test_load_densities_coupling`
  (goSPL bitwise unchanged; equal densities return the same change; the
  rotation's motion of `erodep` is not a load), `test_moved_erodep`
  (upwind, iioe2, interp).
- Surface difference carried with the motion (2026-12-15, `relative=True`):
  ASPECT's relative surface does not hold goSPL's initial relief, but `dh`
  included its horizontal motion, which ASPECT then took as a surface load
  (on the 10 km Earth with plate velocities 150 to 170 m rms on land over
  1 Myr, more than the erosion, and 48 m rms between a coupled run and its
  processes-off control). The adapter registers goSPL's elevation at the
  first step as a carried field (`Tectonics.setCarried`: advected with the
  same operator as the elevation in `_varAdvector`, without its edge reset
  (third fix, 2026-12-15: the reset re-extrapolates the edge nodes at every
  step, with or without motion, so it changed the carried field at the
  edges and the adapter returned that as load, 2.2 % of the erosion over
  500 kyr in the rebound example; the elevation and the cumulative erosion
  keep it, so goSPL's change and its load correction include it together), or
  interpolated with the same weights in `_advectPlates`) and returns `dh`
  minus the change of that field. After each exchange the field becomes
  `D + (h1 - h0) - returned` (second fix, the same day): it is goSPL's
  surface minus ASPECT's, so it also holds the part of the erosion and
  deposition the load correction holds back (`1 - rho_e / rho_top`), the
  water term, and the spin-up and replay corrections, whose horizontal
  motion the first version still returned (the drift of goSPL minus ASPECT
  from 0.194 to 0.136 of the erosion over 500 kyr in the GMD rebound
  example). It is saved with the checkpoints (`aspect_adapter_relief.npy`).
  `advect_relief=True` keeps the earlier behaviour. Guards:
  `test_relative_relief_not_advected` (upwind and interp: a rigid rotation
  without erosion leaves ASPECT's surface at zero; red without the fix),
  `test_relative_offset_carried` (erosion and load correction: ASPECT's
  surface = goSPL's elevation minus the carried field after every exchange;
  red with the first version), `test_relative_relief_restart`.
- `smooth_motion=True` (relative coupling with `smoothing`, 2026-12-16):
  after goSPL's steps of an exchange, the tectonic change of ASPECT's part
  of goSPL's surface, `tec = (h1 - h0) - rel - (erodep change - moved
  erodep)`, is replaced by its smoothed form (`Model.shiftElevation(S(tec) -
  tec)`, the same conservative `(I - L^2 lap)` smoothing as the returned
  change). Cause: at the trench of the coupled Andes and subduction runs
  the surface velocity converges onto a stagnation point (+4 to -3 cm/yr
  within ~5 km); the tectonic change below the exchange spacing piled up
  there into km ridges and troughs in the carried field (goSPL 2.5 km
  ridge between ~10 km troughs vs ASPECT's smooth slope; 400-600 m rms
  departure within 30 km of the trench), present with processes off, as in
  the exact fine-grid kinematics of the same velocity. Not the smoothing,
  the carried field, the profile spacing (1562.5 m the same) or goSPL's
  dt; `iioe2` worse (166 vs 81 m roughness). Mock replay of the Andes
  run's surface velocities: roughness 81 -> 11 m (ASPECT 17), departure
  478 -> 54 m rms, ASPECT's surface within 10 m, volume kept. Opt-in
  (default `False`, byte-identical). Guards: `test_relative_smooth_motion`
  (flat start, no erosion, a converging velocity: carried field 708 m
  without, 2e-13 m with), `test_relative_smooth_motion_partition` (np=2).
- `smoothing="aspect"`, `profile_spacing="aspect"` (2026-12-16): ASPECT's
  surface spacing from the nodes the plugin sends (`set_mesh_information`,
  with the mesh deformation degree p, a new key of the plugin; an older
  build is read as p = 2 with a message). 2-D box: the vertices are every
  p-th sorted node, the profile points are those vertices (hat weights on
  unequal intervals, `_setupProfile`) and the smoothing length at a goSPL
  node is the vertex interval around it, linear between interval midpoints
  (`_State.aspectSpacing`); box and shell: p times the nearest-neighbour
  distance of the ASPECT node nearest to the goSPL node. The smoothing
  operator takes one length per node (`sethillslopecoeff` averages the two
  nodes of a face, so it stays conservative); it is rebuilt, and the
  profile set up again, when a mesh refinement changes the nodes. Numbers
  set by hand keep the earlier code path (bitwise). Guards:
  `test_profile_spacing_from_aspect` (equal to the hand-set 1000 m, with
  and without the degree), `test_profile_spacing_from_aspect_graded`
  (2000/1000/500 m cells: vertices, returned volume, local length),
  `test_smoothing_from_aspect_3d` (box equal to `smoothing=4000`; shell
  length within the lattice spacing), `test_aspect_spacing_options_checked`.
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
`update_until` converts ASPECT's time to goSPL's clock (`t = time / year -
spinup + time_offset`, `year` = 365.2425 days), runs the whole goSPL steps that fit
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
(`return_smoothing` length: a screened-Poisson smoothing with goSPL's
finite-volume Laplacian, conservative: built from `sethillslopecoeff` without
the fixed outlet rows of `_buildDiffMat`, which lost the change smoothed
towards a flat mesh's open edges until 2026-12-15, guard
`test_smoothing_keeps_volume_flat`), so the nearest node carries the mean
change of its surroundings. The volume given to ASPECT then differs from
goSPL's by the sampling error only: it is measured (goSPL volume change vs the
integral of ASPECT's mesh velocity) and reported each step.

On a 2-D box the change goes back along a profile: each goSPL node is shared
between its two nearest profile points by linear (hat) weights, and each
point returns the area-weighted mean of its share (2026-12-15; before, the
mean of the nodes nearest the point, a bin). ASPECT's surface follows its
vertices, linearly between them, so the profile spacing must be ASPECT's
vertex spacing: the returned profile then has goSPL's volume. With bins of
the quadratic-node spacing, the GMD rebound example's staggered strip mesh
put one sublattice of its columns at every vertex, and ASPECT loaded that
sublattice's erosion, 12 % more than goSPL's (guard `test_profile_coupling`).

### 2.5 Sea level, units, outputs

- Elevations: goSPL `z = datum + ASPECT displacement`; goSPL's sea level
  stays in its own input (a curve if needed).
- goSPL writes its own outputs at its `tout` (the coupled run is a normal
  goSPL run); ASPECT's visualisation shows its deformed surface.

### 2.6 Restart

At each ASPECT checkpoint, `checkpoint_model_grid` calls `Model.checkpoint`
into `<ASPECT output>/gospl_checkpoints/<id>/` (the restart fields of the outputs, a
`restart` group of the state carried between steps, and `gospl_state.json`
with the counters). When ASPECT restarts it calls `initialize` then
`load_model_grid`, which builds the model from that folder
(`Model(input, restart=...)`): the forcing of the restart time is replayed and
the run continues as if it had not stopped (`tests/test_restart.py`; the
state is exact, the steps after it agree to round-off). The model is created
at its first use, so a restart does not build it twice. The adapter keeps no
state of its own between ASPECT steps (the remainder is goSPL's time; a plate
displacement is applied at the end of each call).

**Restart from a checkpoint without goSPL state** (2026-12-08). A coupled run
can start from the checkpoint of an ASPECT-alone spin-up (free surface): the
plugin's `load` finds no `goSPL Checkpoint ID` and calls `start_after_restart`
instead of `load_model_grid`. goSPL is built from its input at its first use,
and the first `update_until` takes the start of its ASPECT step (the restart
time) as the spin-up, or the configured `spinup` if later: goSPL time = ASPECT
time - that spin-up + `time_offset`, so goSPL starts at its input's start time
instead of catching up the spin-up in one call. ASPECT keeps the checkpoint's
deformed surface, so only changes can be exchanged (`relative=True`, checked).
This spin-up is the adapter's only state: `checkpoint_model_grid` writes it to
`aspect_adapter.json` in the checkpoint folder and `load_model_grid` reads it
back. Guard: `tests/test_aspect_adapter.py::test_start_from_checkpoint_without_gospl`.
The other state, of one-way runs with load densities, is the offset below
(`aspect_adapter_offset.npy`).

### 2.7 One-way runs and the load factor (2026-12-09)

A coupled run mixes two effects: ASPECT's response to goSPL's loads, and
the feedback of that response on goSPL (the loads move the surface, goSPL
takes the motion as uplift, erosion and deposition change). To separate
them, `configure(record=<folder>)` saves, at every ASPECT step, the
velocity ASPECT gives at ALL the exchange points (gathered on goSPL's first
rank, `v_<ASPECT step>.npz`, written then renamed; `points.npy` once), and
`configure(replay=<folder>)` drives goSPL with the recorded velocity of the
same step (`_replayVelocity`: the recorded block of this rank's points, so
the number of goSPL ranks may differ from the recording run's). The change
returned to ASPECT is goSPL's plus `(u_own - u_recorded) * (goSPL's
interval)`: ASPECT's surface keeps its own vertical motion (the horizontal
difference is neglected: it only moves the relief, and the load response
changes plate speeds by far less than the vertical motion). With `load`,
the sea's depth is measured on ASPECT's surface: the accumulated difference
`offset` (ASPECT minus goSPL, per goSPL node) is added to goSPL's elevation
in `_loadCorrection`, and saved with each checkpoint in input-mesh order
(gathered on goSPL's first rank; read back memory-mapped, each rank its own
rows). Both need the coarse exchange, whose points do not depend on goSPL's
ranks, and the same ASPECT steps (checked: points, step time; a missing step
stops the run). `load_factor` scales the load of erosion and deposition
returned to ASPECT (with `load`: `f rho_e e` and the water `e` displaces on
the final surface; without: `(f - 1) e` added); goSPL's run is unchanged.
Use: control with `record`, one-way run with `replay` (coupled minus one-way
= feedback), one-way with `load_factor=2` (linearity of the response).
Byte-identical when the three options are off (the factor-1 and no-offset
branches are skipped). Guards: `test_record_and_replay`,
`test_replay_offset_restart`, `test_load_factor`,
`test_load_correction_analytic`.

## 3. Phases

| phase | content | needs | test |
|---|---|---|---|
| A0 first runs | build ASPECT with `ASPECT_WITH_PYTHON`; build the plugin (`contrib/aspect`, CMake against that ASPECT); run `contrib/aspect/examples/rift_2d` on 1 and 4 ranks with 1 and 2 goSPL ranks | a machine to build ASPECT (Gadi or local) | the plugin compiles and loads; goSPL runs inside ASPECT; petsc4py and deal.II share one PETSc; clean exit; restart from an ASPECT checkpoint |
| A1 box, 1 rank | the adapter (2.1 to 2.5), time option (a), smoothing; **done 2026-12-01** (also the 2-D profile and several goSPL ranks) | none for the adapter; A0 for the run in ASPECT | `tests/test_aspect_adapter.py` through the mock: box (np 1, and 2 of 4 ranks with PETSc on all) bitwise equal to goSPL alone, ASPECT's surface equal to goSPL's elevation at the nearest node after every step, `interp` + remaps equal to file events and without lag, 2-D profile; in ASPECT: an eroding box (the FastScape cookbook geometry) |
| A2 sphere | radial/tangential velocities, radius scaling; **done 2026-12-01** | A1 | rigid rotation + radial uplift with ASPECT's radius != goSPL's: goSPL receives `omega x x_goSPL` and the uplift to 1e-12, the run bitwise equal to goSPL alone with those rates; smoothing keeps the volume to 1e-8 |
| A3 restart | checkpoint/load (2.6); **done 2026-12-01**: goSPL restarts at any time (`Model.checkpoint`, `Model(restart=...)`), the adapter writes and reads `gospl_checkpoints/<id>/`, the model is created lazily (not twice on a restart) | A1 | `test_restart_from_aspect_checkpoint` (mock: checkpoint after ASPECT step 2, new job resumes; np 1 and 2 of 4 ranks): goSPL elevation and ASPECT surface equal to the uninterrupted coupled run (1e-9); `tests/test_restart.py` for goSPL itself |
| A4 goSPL on several ranks | done in the `gospl` plugin (`MPI ranks for goSPL`, no limit) and on goSPL's side (`gospl.set_comm`, section 4) | A0 | goSPL at np=1 and np=4 inside a 16-rank ASPECT run, same result as np=4 alone |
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
  `gospl` plugin's destructor (the simulator is destroyed while MPI runs)
  calls the module's `finalize()`, which destroys goSPL's model; A0 checks a
  clean exit.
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

None needed to run: the `gospl` plugin (`contrib/aspect/gospl.h`, `gospl.cc`,
`CMakeLists.txt`, `README.md`) is built against an unchanged ASPECT
(configured with `ASPECT_WITH_PYTHON`) and loaded with `Additional shared
libraries`. It differs from ASPECT's `landlab` plugin (ASPECT `4f97e03`) in:

| change | why |
|---|---|
| `MPI ranks for goSPL` has no limit (at most the run's ranks, checked in `initialize`); `landlab` rejects more than 1 | goSPL on several ranks (the communicator split and the Fortran handle to the module were already there) |
| the additional quantities are evaluated on every rank, before the branch on the goSPL ranks | `RemotePointEvaluation::process_and_evaluate` is collective over ASPECT's communicator; `landlab` calls it on its own ranks only, so `List of additional ASPECT quantities = strain rate` hangs a run on several ASPECT ranks (also with one Landlab rank) |
| a destructor calling the module's `finalize()`, releasing the module and freeing the communicator | `main.cc` finalises Python after MPI: goSPL's PETSc objects need releasing while MPI runs |
| its own numpy C API table (`GOSPL_ARRAY_API`), imported in `initialize` | numpy's C API is initialised per shared object |
| `set_mesh_information` receives ASPECT's surface nodes (`surface points`, flat, `dimension`, and `degree`, the degree of the mesh deformation elements, whose support points the nodes are), gathered on every rank before the branch on goSPL's ranks; `landlab` passes `None` | `configure(exchange="aspect")`: goSPL evaluates ASPECT at its nodes, so the nearest-point mapping of `ParallelUnstructuredInterface` is exact; `smoothing="aspect"` and `profile_spacing="aspect"`: ASPECT's vertex spacing (support points 1/degree of a cell apart; an older plugin without `degree` is read as 2) |
| checkpoints in `gospl_checkpoints/`, subsection `goSPL`, defaults `Script path = ./`, `Script name = gospl_surface`; no paths into ASPECT's source tree | an external plugin |

One patch to ASPECT itself is recommended for long runs with the stabilized
free surface (`contrib/aspect/patches/aspect-bicgstab-fallback.patch`,
version 4, 2026-12-09): the stabilization makes the velocity block
non-symmetric, so ASPECT solves it with BiCGStab, which broke down in the
global study (5th coupled step) and stopped the run; the patch stops a
diverging BiCGStab early (residual above 1e8 times its initial value), redoes
only that solve with FGMRES (basis 100, at most 300 iterations, iterate kept
when it stops short of the tolerance) and tries BiCGStab again at the next
solve; it is a no-op when BiCGStab converges. Tested on Gadi in the global
study (2026-12-10): it caught the breakdown of the 5th coupled step (633
BiCGStab iterations, then 300 of FGMRES) and the production run went on.
Build step: `contrib/aspect/README.md`, user guide (coupling, ASPECT).

Worth reporting to ASPECT's developers (the first two affect `landlab` itself):
the strain-rate hang and the one-rank limit; the draft patch for `landlab`
is kept in `bench_feature/aspect_patch/` (not in the repository). Optional
later: `set_evaluation_points` gathers all evaluation points on rank 0
(`parallel_unstructured_interface.cc`, ASPECT's TODO), which matters for very
large goSPL meshes; deposit composition as boundary composition (a hook in
`boundary_composition`, A5).

## 7. Open questions (for the maintainer)

Answered (December 2026): Gadi, deal.II without PETSc (goSPL's petsc4py from
Gadi's `petsc/3.21.3` module); box and sphere both (`rift_2d`, `shell_3d`);
goSPL on several ranks through goSPL's own plugin (no ASPECT pull request);
ASPECT's strain rate sets goSPL's erodibility in `shell_3d` (`fields_hook`).
The original questions:

1. Target machine and ASPECT build: Gadi or local; deal.II with or without
   PETSc (section 4)?
2. Box first (comparison with ASPECT-FastScape, same cookbook) or sphere first
   (what FastScape cannot do)?
3. Is goSPL on one rank acceptable for the first studies (it limits the goSPL
   mesh to what one core runs in an ASPECT step), or should A4 (an ASPECT
   pull request) come early?
4. Which ASPECT fields should drive goSPL parameters (A5): rock type, strain
   rate, temperature?
