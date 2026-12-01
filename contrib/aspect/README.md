# goSPL plugin for ASPECT

`gospl.h` and `gospl.cc` define the ASPECT mesh-deformation model `gospl`:
goSPL computes the surface processes of an ASPECT model. ASPECT gives goSPL the
velocity of its top surface at goSPL's nodes; goSPL runs its erosion,
transport and deposition with it and returns the change of the topography,
which moves ASPECT's top boundary (ASPECT then carries the load).

The plugin is compiled against an existing ASPECT as a shared library and
loaded at run time: **nothing in ASPECT changes**. It is derived from
ASPECT's `landlab` plugin (`source/mesh_deformation/landlab.cc`, ASPECT
`4f97e0375d`, GPL-2.0-or-later) and uses the same parallel coupling
(`ParallelUnstructuredInterface`: ASPECT's solution evaluated at goSPL's
nodes, the returned change mapped back onto ASPECT's surface) and the same
Python module functions. Compared with `landlab`:

- goSPL runs on any number of ASPECT's ranks (`MPI ranks for goSPL`, the
  first ranks of the run; `landlab` accepts only 1);
- the additional ASPECT quantities (`strain rate`) are evaluated on every
  rank: the point evaluation is collective, and `landlab` called it on its
  own ranks only (a hang with ASPECT on several ranks);
- the module's `finalize()` is called when the simulator is destroyed, while
  MPI still runs (goSPL releases its PETSc objects cleanly);
- it needs `ASPECT_WITH_PYTHON` only (not `ASPECT_WITH_LANDLAB`).

Design and limits: `docs/DESIGN_ASPECT_COUPLING.md`; user guide: the page
*Coupling with ASPECT* of the section *Coupling with other models*.

## Status

Written against ASPECT `main` at `4f97e0375d` (2026-11-27), **not compiled
yet** (no ASPECT build was at hand). The goSPL side (`gospl.coupling.aspect`)
is tested through `gospl.coupling.mock_aspect`, which makes ASPECT's calls
(`tests/test_aspect_adapter.py`, including this folder's example). First
steps on a machine with ASPECT: build the plugin, run `examples/rift_2d`,
check a clean exit.

## Build

1. ASPECT configured with Python, using the Python environment goSPL is
   installed in (goSPL, numpy, mpi4py and petsc4py importable from it):

       cmake -D ASPECT_WITH_PYTHON=ON -D Python3_EXECUTABLE=$(which python3) <aspect source>
       make

   If deal.II was built with PETSc, petsc4py must use that same PETSc
   library (one PETSc per process); goSPL then runs on its ranks with
   `gospl.set_comm`, which the module does.

2. The plugin, against that ASPECT build:

       cd contrib/aspect
       cmake -D Aspect_DIR=<ASPECT build directory> -D Python3_EXECUTABLE=$(which python3) .
       make                     # libgospl.so (or .dylib)

## Use

In the ASPECT parameter file:

    set Additional shared libraries = <path>/libgospl.so

    subsection Mesh deformation
      set Mesh deformation boundary indicators = top: gospl
      subsection goSPL
        set Script path         = ./              # folder of the script below
        set Script name         = gospl_surface   # gospl_surface.py
        set MPI ranks for goSPL = 1               # the first ranks of the run
        set List of additional ASPECT quantities =   # or: strain rate
      end
    end

and next to it the two-line script that loads goSPL's coupling module,
`gospl_surface.py`:

    from gospl.coupling.aspect import *
    configure(input="gospl.yml", outer_radius=6336.0e3)   # options below

`configure` options (`gospl.coupling.aspect`): `input` (goSPL input file),
`datum` (goSPL elevation of ASPECT's undeformed top, default 0),
`xy_offset` (box: ASPECT x, y minus goSPL x, y), `outer_radius` (spherical
shell: ASPECT's outer radius, required), `profile_axis` and
`profile_spacing` (2-D box), `smoothing` (m, about ASPECT's surface spacing
when goSPL's mesh is much finer), `time_offset` (goSPL time minus ASPECT
time, years), `verbose`.

Geometries: 3-D box on a flat goSPL mesh, 3-D spherical shell (or chunk) on a
global goSPL mesh, 2-D box on a flat goSPL strip. goSPL's flexure must be
off; horizontal motion needs `advect` in the goSPL input. goSPL writes its own
outputs (its `tout`) in its output folder.

Time: ASPECT passes its model time; goSPL runs the whole steps of its own
`dt` that fit and carries the rest to the next ASPECT step. Choose goSPL's
`dt` a few times smaller than ASPECT's steps and cap them (`Maximum time
step`).

Restart: at each ASPECT checkpoint goSPL writes its state in
`<output>/gospl_checkpoints/<id>/`; an ASPECT restart continues goSPL from
it (the number of goSPL ranks may change).

Parameters of the plugin (`subsection Mesh deformation / goSPL`):

| parameter | default | meaning |
|---|---|---|
| `Script path` | `./` | folder of the Python script |
| `Script name` | `gospl_surface` | the script, without `.py` |
| `MPI ranks for goSPL` | 1 | goSPL runs on the first ranks of the run (at most all) |
| `List of additional ASPECT quantities` | none | `strain rate`: also sent to goSPL |

Sediment tagging: a compositional field named `sediment_age` takes the model
time at the top boundary (`set Fixed composition boundary indicators = top`,
model `mesh deformation`), as with the FastScape and Landlab plugins.

## Example

`examples/rift_2d`: ASPECT's 2-D FastScape/Landlab test rift (200 km x
100 km, 1 cm/yr of extension) with goSPL on a 200 km x 20 km strip along the
profile:

    cd examples/rift_2d
    python make_mesh.py               # rift_mesh.npz
    mpirun -n 4 aspect rift_2d.prm    # libgospl.so in ../../

Without ASPECT, the goSPL side of the example runs through the mock:

    from gospl.coupling import mock_aspect as ma
    ma.run("gospl_surface.py", velocity, times, ma.profile_surface(0, 200e3, 41, 100e3), dim=2)
