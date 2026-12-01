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

### ASPECT's other fields: `List of additional ASPECT quantities` and the hook

`List of additional ASPECT quantities` is set in the **ASPECT parameter
file** (subsection `Mesh deformation / goSPL`, e.g. `= strain rate`), not in
the script. Each step, ASPECT sends goSPL the velocity, pressure, temperature,
every compositional field (by its name) and these additional quantities, at
goSPL's nodes. goSPL uses the velocity; to use the other fields, give
`configure` a hook, called at each ASPECT step before goSPL runs with the
fields on goSPL's local nodes:

    import numpy as np
    from gospl.coupling.aspect import *

    def erodibility_from_strain_rate(model, fields):
        sr = fields["strain rate"]                     # 1/s
        model.sedfacVal = 1.0 + 2.0 * np.clip(sr / 1.0e-15, 0.0, 1.0)

    configure(input="gospl.yml", fields_hook=erodibility_from_strain_rate)

`model.sedfacVal` multiplies goSPL's erodibility `K` node by node (leave the
`sedfactor` block out of the goSPL input: its maps would replace it each
step). A rock-type compositional field can set it the same way.

Sediment tagging: a compositional field named `sediment_age` takes the model
time at the top boundary (`set Fixed composition boundary indicators = top`,
model `mesh deformation`), as with the FastScape and Landlab plugins.

## Examples

- `examples/rift_2d`: ASPECT's 2-D FastScape/Landlab test rift (200 km x
  100 km, 1 cm/yr of extension) with goSPL on a 200 km x 20 km strip along the
  profile (1 goSPL rank):

      cd examples/rift_2d
      python make_mesh.py               # rift_mesh.npz
      mpirun -n 4 aspect rift_2d.prm    # libgospl.so in ../../

- `examples/shell_3d`: whole-mantle convection in a 3-D spherical shell (3481
  to 6336 km, plumes and downwellings from a degree 3-4 temperature
  perturbation) with goSPL on a global mesh (40,962 nodes, ~110 km) on 4 ranks,
  and the strain-rate erodibility hook above; a cluster run (96 ranks,
  `run_gadi.pbs`):

      cd examples/shell_3d
      python make_mesh.py               # globe_mesh.npz
      mpirun -n 96 aspect shell_3d.prm

Without ASPECT, the goSPL side of both examples runs through the mock
(`tests/test_aspect_adapter.py::test_contrib_aspect_rift_example`,
`test_contrib_aspect_shell_example`):

    from gospl.coupling import mock_aspect as ma
    ma.run("gospl_surface.py", velocity, times, ma.sphere_surface(2000, 6336e3),
           dim=3, spherical=True, n_ranks=4, fields={"strain rate": strain_rate})

## Building and running on NCI Gadi

**An outline, not yet tried on Gadi**: module versions and paths may need
adjusting (`module avail`). The one constraint that matters: one PETSc per
process. goSPL's petsc4py comes from Gadi's `petsc/3.21.3` module, so build
deal.II **without PETSc** (Trilinos and p4est for ASPECT's solvers); otherwise
deal.II must use that same PETSc module.

1. **goSPL's virtual environment**, as in the Getting started HPC page
   ("Installing a development branch next to a production install"), with
   the branch that has `gospl.coupling` and the plugin
   (`feat/gravity-carbonates-karst` or later). Keep it activated for the next
   steps: ASPECT must be configured with this Python.

       module load intel-mpi/2021.13.0 hdf5/1.12.1p petsc/3.21.3 netcdf/4.9.2p intel-mkl/2023.2.0 python3/3.11.7
       export PYTHONPATH=$PETSC_BASE/lib/mpich/Intel:$PYTHONPATH PYTHONNOUSERSITE=1
       source ~/envi_gospl/bin/activate

2. **deal.II** with [candi](https://github.com/dealii/candi) (in `/g/data/PRJ`
   or `$HOME`; a few hours on a login node or a short build job). ASPECT
   (`CMakeLists.txt` at 4f97e03) requires **deal.II 9.6.0 or newer built with
   p4est, Trilinos and SUNDIALS**, and does not need PETSc: keep `p4est`,
   `trilinos` and `sundials` in the package list of `candi.cfg` and remove
   `petsc` (and `slepc`). Load a C++17 compiler and CMake first (a recent
   `gcc` and `cmake` module; `module avail gcc cmake`), and use Intel MPI's
   compiler wrappers:

       git clone https://github.com/dealii/candi.git && cd candi
       CC=mpicc CXX=mpicxx FC=mpif90 ./candi.sh -j 8 --prefix=$HOME/dealii-candi

3. **ASPECT** with Python, against that deal.II and the goSPL venv's Python:

       git clone https://github.com/geodynamics/aspect.git && mkdir aspect/build && cd aspect/build
       cmake -D DEAL_II_DIR=$HOME/dealii-candi/deal.II-<version> \
             -D ASPECT_WITH_PYTHON=ON -D Python3_EXECUTABLE=$(which python3) ..
       make -j 8                         # ./aspect

4. **The plugin**, against that ASPECT:

       cd <gospl clone>/contrib/aspect
       cmake -D Aspect_DIR=$HOME/aspect/build -D Python3_EXECUTABLE=$(which python3) .
       make                              # libgospl.so

5. **Check** on the login node with the 2-D rift (small):
   `cd examples/rift_2d && python make_mesh.py && mpirun -n 4 $HOME/aspect/build/aspect rift_2d.prm`
   (a few ASPECT steps, then stop it): goSPL prints its initialisation and
   `gospl_rift/` gets outputs.

6. **Run** the global example as a job (edit the project code in the script):

       cd examples/shell_3d
       qsub -v ASPECT=$HOME/aspect/build/aspect,GOSPL_VENV=$HOME/envi_gospl/bin/activate run_gadi.pbs

   The job loads the same modules, activates the venv (ASPECT's embedded
   Python finds goSPL through `VIRTUAL_ENV`), builds the goSPL mesh if needed
   and runs `mpirun -np $PBS_NCPUS aspect shell_3d.prm`: 96 ASPECT ranks,
   goSPL on the first 4 (`MPI ranks for goSPL`). ASPECT writes to
   `output-shell-3d/` (its checkpoints and goSPL's in
   `output-shell-3d/gospl_checkpoints/`), goSPL to `gospl_globe/`. To restart,
   set `set Resume computation = true` in `shell_3d.prm` and submit again.
