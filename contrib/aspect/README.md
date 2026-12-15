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
- it needs `ASPECT_WITH_PYTHON` only (not `ASPECT_WITH_LANDLAB`);
- it sends ASPECT's surface nodes and the degree of its mesh deformation
  elements to `set_mesh_information` (goSPL's `exchange="aspect"`,
  `smoothing="aspect"` and `profile_spacing="aspect"`).

Design and limits: `docs/DESIGN_ASPECT_COUPLING.md`; user guide: the page
*Coupling with ASPECT* of the section *Coupling with other models*.

## Status

Written against ASPECT `main` at `4f97e0375d` (2026-11-27). Compiled and
run on NCI Gadi in December 2026 with ASPECT 3.2.0-pre (`fb0a70cde`) and
deal.II 9.8.0: `examples/rift_2d` on 4 ranks (goSPL on 1) ran its 1 Myr in
43 s; `examples/shell_3d` on 96 ranks (goSPL on 4) ran its 2 Myr in 241 s
(goSPL 11 % of the wall time). A global coupled study (present-day Earth,
ASPECT on 96 ranks, goSPL on 48 with a 10 km mesh, 5 kyr steps) has run on
Gadi since December 2026 with the patch of *Build*, step 1, version 4, which
caught the BiCGStab breakdown that had stopped it twice. Each example's `plot_results.py` draws its
results (figures in the user guide, *Coupling with ASPECT*). The
goSPL side (`gospl.coupling.aspect`) is also tested through
`gospl.coupling.mock_aspect`, which makes ASPECT's calls
(`tests/test_aspect_adapter.py`, including this folder's examples).

## Build

1. ASPECT configured with Python, using the Python environment goSPL is
   installed in (goSPL, numpy, mpi4py and petsc4py importable from it):

       cmake -D ASPECT_WITH_PYTHON=ON -D Python3_EXECUTABLE=$(which python3) <aspect source>
       make

   Apply `patches/aspect-bicgstab-fallback.patch` to the ASPECT source first
   (`cd <aspect source> && git apply <this folder>/patches/aspect-bicgstab-fallback.patch`,
   then `make` in the build directory; checked against `fb0a70cde`). It
   concerns the stabilized free surface (see *Stability* below): the
   stabilization makes the velocity block non-symmetric, so ASPECT's
   expensive Stokes steps solve it with BiCGStab, which can break down on
   one right-hand side and then stops the run with `The iterative (top left)
   solver in BlockSchurPreconditioner::vmult did not converge` (the global
   coupled study, 2026-12-09: residual 3.4 to 8.3e9 at the 5th coupled step,
   while the processes-off control solved the same step in 72 iterations).
   The patch stops BiCGStab when its residual exceeds 1e8 times its initial
   value (a breakdown otherwise ran its 10,000 iterations, 51 min of a 25 min
   step; a converging solve of that study peaked near 4e4 times, so a bound
   of 1e4 stopped good solves) and redoes only that solve with FGMRES (same
   tolerance and preconditioner, Krylov basis of 100, at most 300
   iterations); the next solve tries BiCGStab again. FGMRES minimises the
   residual, so when it stops short of the tolerance its iterate is kept and
   the outer (flexible) FGMRES carries on: with this AMG it often stalls at 2
   to 6 times the tolerance, even after 2,000 iterations. It prints
   `A block: BiCGStab failed ...` and `A block: FGMRES converged|stopped
   after N iterations` to the job's standard output (not ASPECT's `log.txt`;
   `qcat -o <job id>` on Gadi while it runs).
   Results are unchanged when BiCGStab converges. To replace an earlier
   version: `git checkout include/aspect/simulator/solver/block_stokes_preconditioner.h`
   in the ASPECT source, then `git apply` and `make`.

   If deal.II was built with PETSc, petsc4py must use that same PETSc
   library (one PETSc per process); goSPL then runs on its ranks with
   `gospl.set_comm`, which the module does.

2. The plugin, against that ASPECT build:

       cd contrib/aspect
       cmake -D Aspect_DIR=<ASPECT build directory> -D Python3_EXECUTABLE=$(which python3) .
       make                     # libgospl.release.so (or .dylib)

## Use

In the ASPECT parameter file:

    set Additional shared libraries = <path>/libgospl.so   # loads libgospl.release.so

(ASPECT replaces the `.so` suffix by `.release.so` or `.debug.so`, the
variant of its own build, which is what the plugin build writes.)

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
`profile_spacing` (2-D box; the spacing of ASPECT's surface vertices), `smoothing` (m, about ASPECT's surface spacing
when goSPL's mesh is much finer), `exchange` (shell or 3-D box: spacing, m,
of the points where ASPECT is evaluated instead of every goSPL node; about
ASPECT's surface cell size with a fine goSPL mesh; or `"aspect"`: ASPECT's
own surface nodes, which this plugin sends, recommended with a fine goSPL
mesh), `time_offset` (goSPL time
minus ASPECT time, years), `relative` (ASPECT starts from its undeformed top
and only changes are exchanged: a relief ASPECT does not support), `spinup`
(ASPECT time, years, until which goSPL is frozen and ASPECT's surface moves
with its own velocity), `load` (real densities of the loads), `record` and
`replay` (one-way runs: a run records ASPECT's velocity at the exchange
points, another drives goSPL with it, so goSPL does not feel ASPECT's
response to its loads), `load_factor` (scales the loads ASPECT receives),
`verbose`. Details: the user guide, *Coupling with ASPECT*.

Geometries: 3-D box on a flat goSPL mesh, 3-D spherical shell (or chunk) on a
global goSPL mesh, 2-D box on a flat goSPL strip. goSPL's flexure must be
off; horizontal motion needs `advect` in the goSPL input. goSPL writes its own
outputs (its `tout`) in its output folder.

Time: ASPECT passes its model time; goSPL runs the whole steps of its own
`dt` that fit and carries the rest to the next ASPECT step. Choose goSPL's
`dt` a few times smaller than ASPECT's steps and cap them (`Maximum time
step`).

Stability: the plugin asks ASPECT to apply its free-surface stabilization on
goSPL's boundary (`Free surface stabilization theta` in `subsection Mesh
deformation`, default 0.5), as the FastScape plugin does; without it, ASPECT
steps longer than the relaxation time of the topography make the surface
swing from step to step. ASPECT applies it only with the matrix-based Stokes
solver (its matrix-free GMG solver, the default when supported, stabilizes only
its own `free surface` plugin): set `Stokes solver type = block AMG` in
`subsection Solver parameters / Stokes solver parameters` (the plugin warns
otherwise; `examples/shell_3d` does it). If it still oscillates, lower
`Maximum time step`.

Restart: at each ASPECT checkpoint goSPL writes its state in
`<output>/gospl_checkpoints/<id>/`; an ASPECT restart continues goSPL from
it (the number of goSPL ranks may change). A checkpoint written without
goSPL (an ASPECT-alone spin-up with `top: free surface`) can start a coupled
run: copy its `restart/` folder into the coupled run's output folder and
resume with `top: gospl`. The plugin then calls `start_after_restart`: goSPL
starts from its input and its clock from the restart time, and ASPECT keeps
the spin-up's deformed surface (needs `configure(relative=True)`; the restart
time is saved with goSPL's later checkpoints, so further restarts keep the
clock).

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
      mpirun -n 4 aspect rift_2d.prm    # libgospl.release.so in ../../
      python plot_results.py            # figures from output-rift-2d and gospl_rift

- `examples/shell_3d`: whole-mantle convection in a 3-D spherical shell (3481
  to 6336 km, plumes and downwellings from a 50 K, degree 3-4 temperature
  perturbation) with goSPL on a global mesh (40,962 nodes, ~110 km) on 4 ranks,
  and the strain-rate erodibility hook above; a cluster run (96 ranks,
  `run_gadi.pbs`):

      cd examples/shell_3d
      python make_mesh.py               # globe_mesh.npz
      mpirun -n 96 aspect shell_3d.prm
      python plot_results.py            # 3-D view, maps, history (pyvista, cartopy)

Without ASPECT, the goSPL side of both examples runs through the mock
(`tests/test_aspect_adapter.py::test_contrib_aspect_rift_example`,
`test_contrib_aspect_shell_example`):

    from gospl.coupling import mock_aspect as ma
    ma.run("gospl_surface.py", velocity, times, ma.sphere_surface(2000, 6336e3),
           dim=3, spherical=True, n_ranks=4, fields={"strain rate": strain_rate})

## Building and running on NCI Gadi

These steps follow the builds and the coupled runs made on Gadi in December
2026. Module versions and paths may need adjusting (`module avail`). The one
constraint that matters: one PETSc per process. goSPL's petsc4py comes from Gadi's `petsc/3.21.3` module, so
deal.II is built **without PETSc** (Trilinos and p4est for ASPECT's solvers).
Everything goes in `$HOME/coupling`; `<project>` is your NCI project code.

1. **An interactive job on a compute node** (the build takes a few hours; not
   on a login node), with goSPL's modules, `gcc`, and goSPL's virtual
   environment (installed as in the Getting started HPC page, "Installing a
   development branch next to a production install", with a goSPL that has
   `gospl.coupling` and the plugin). Keep it activated for all the next steps:
   ASPECT must be configured with this Python.

       qsub -I -P <project> -q normal -l ncpus=8,mem=32GB,walltime=08:00:00,storage=gdata/<project>+scratch/<project>

       module load intel-mpi/2021.13.0 hdf5/1.12.1p petsc/3.21.3 netcdf/4.9.2p intel-mkl/2023.2.0 python3/3.11.7 gcc/13.2.0
       export PYTHONPATH="${PYTHONPATH:-}:/apps/petsc/3.21.3/lib/mpich/Intel"
       export PYTHONNOUSERSITE=1
       source ~/gospl-env/bin/activate      # your goSPL environment

2. **deal.II** with [candi](https://github.com/dealii/candi). ASPECT
   (`CMakeLists.txt` at 4f97e03) requires **deal.II 9.6.0 or newer built with
   p4est, Trilinos and SUNDIALS**, and does not need PETSc.

       mkdir -p $HOME/coupling && cd $HOME/coupling
       git clone https://github.com/dealii/candi.git
       cd candi

   In `candi.cfg`, comment out the PETSc and SLEPc packages:

       #PACKAGES="${PACKAGES} once:petsc"
       #PACKAGES="${PACKAGES} once:slepc"

   and replace the MKL block with:

       # Option {ON|OFF}: Do you want to use MKL?
       MKL=OFF   # keep OFF: we pass MKL explicitly below with the GNU interface layer

       MKL_LIBS="${MKLROOT}/lib/intel64/libmkl_gf_lp64.so;${MKLROOT}/lib/intel64/libmkl_sequential.so;${MKLROOT}/lib/intel64/libmkl_core.so;-lpthread;-lm;-ldl"

       TRILINOS_CONFOPTS="\
         -D TPL_BLAS_LIBRARIES:STRING='${MKL_LIBS}' \
         -D TPL_LAPACK_LIBRARIES:STRING='${MKL_LIBS}' \
         -D Trilinos_ENABLE_FLOAT:BOOL=OFF \
         -D Tpetra_INST_FLOAT:BOOL=OFF \
         -D Tpetra_INST_COMPLEX_FLOAT:BOOL=OFF"

       DEAL_II_CONFOPTS="-D BLAS_LIBRARIES='${MKL_LIBS}' -D LAPACK_LIBRARIES='${MKL_LIBS}' -D DEAL_II_WITH_PETSC=OFF -D CMAKE_BUILD_TYPE=Release"

   and, at the end of the file, set the clean-up options to:

       # OPTION {ON|OFF}: Remove build directory after successful installation
       INSTANT_CLEAN_BUILD_AFTER_INSTALL=ON

       # OPTION {ON|OFF}: Remove downloaded packed src after successful installation
       INSTANT_CLEAN_SRC_AFTER_INSTALL=OFF

       # OPTION {ON|OFF}: Remove unpack directory after successful installation
       INSTANT_CLEAN_UNPACK_AFTER_INSTALL=ON

   Then, from `$HOME/coupling/candi`:

       CC=mpicc CXX=mpicxx FC=mpif90 ./candi.sh --platform=./deal.II-toolchain/platforms/supported/linux_cluster.platform -j 8 --prefix=$HOME/coupling/dealii-candi

3. **ASPECT** with Python, against that deal.II and the environment's Python.
   In the same job (or a new one), with the modules, `cmake`, deal.II's
   `enable.sh` (written by candi) and the goSPL environment:

       module load intel-mpi/2021.13.0 hdf5/1.12.1p petsc/3.21.3 netcdf/4.9.2p \
                   intel-mkl/2023.2.0 python3/3.11.7 gcc/13.2.0 cmake
       export PYTHONPATH=$PETSC_BASE/lib/mpich/Intel:$PYTHONPATH PYTHONNOUSERSITE=1
       source ~/coupling/dealii-candi/configuration/enable.sh   # deal.II and its libraries
       source ~/gospl-env/bin/activate                          # your goSPL environment

       cd $HOME/coupling
       git clone https://github.com/geodynamics/aspect.git && cd aspect
       git checkout fb0a70cde                                   # the tested commit (optional)
       git apply <gospl source>/contrib/aspect/patches/aspect-bicgstab-fallback.patch   # see Build, step 1
       git diff --stat                                          # block_stokes_preconditioner.h changed
       mkdir build && cd build
       rm -rf CMakeCache.txt CMakeFiles                         # when reconfiguring
       cmake -D DEAL_II_DIR=$HOME/coupling/dealii-candi/deal.II-v9.8.0 \
             -D CMAKE_BUILD_TYPE=Release -D ASPECT_WITH_PYTHON=ON \
             -D Python3_EXECUTABLE=$(which python3) ..
       make -j 8                                                # ./aspect-release

   Check that it runs, with the same modules and `enable.sh` loaded and the
   environment active. The `ldd` line must print nothing: a library listed
   there is missing from the environment (`enable.sh`).

       mpirun -np 2 ./aspect-release --version
       ldd ./aspect-release | grep -i "not found"

   `ASPECT_WITH_PYTHON=ON` links ASPECT against the Python 3.11.7 of the
   module, not the virtual environment itself: goSPL and its packages are
   found at run time only because the environment is active, so keep it
   activated in the job script (the coupling relies on it).

   **One HDF5 in the process.** candi builds HDF5 (`hdf5-<version>` in its
   installation folder) and ASPECT links it. In ASPECT's process that library
   is loaded first and every module uses it, so the `h5py` of the
   environment must be built against it: a pip wheel brings its own HDF5 and
   fails at its import inside ASPECT (`h5py is running against HDF5 1.12.2
   when it was built against 2.0.0`, then `ValueError: Not a datatype`).
   Find the library ASPECT uses and rebuild `h5py` against it (same
   modules, environment active). Gadi's compute nodes have no internet
   access: run the `pip` command on a login node (or in the `copyq`
   queue), where pip can download the source:

       ldd ./aspect-release | grep -i hdf5          # .../hdf5-1.12.2/lib/libhdf5.so.200
       H5=$HOME/coupling/dealii-candi/hdf5-1.12.2   # the folder above that lib/
       grep -i "parallel hdf5" $H5/lib/libhdf5.settings
       # HDF5_VERSION: the version of $H5 (the hdf5 module sets it to its own,
       # 1.12.1p, which the h5py build reads and rejects)
       # build against the environment's numpy and mpi4py (no isolated build,
       # which would compile a second mpi4py first, silently, for minutes)
       pip install --upgrade "Cython>=3" pkgconfig "setuptools>=77" wheel   # h5py 3.16 needs setuptools 77
       # "Parallel HDF5: yes":
       CC=mpicc HDF5_MPI=ON HDF5_DIR=$H5 HDF5_VERSION=1.12.2 pip install -v --force-reinstall --no-deps \
           --no-build-isolation --no-binary=h5py h5py
       # "Parallel HDF5: no":
       HDF5_DIR=$H5 HDF5_VERSION=1.12.2 pip install -v --force-reinstall --no-deps \
           --no-build-isolation --no-binary=h5py h5py
       python -c "import h5py; print(h5py.version.hdf5_version, h5py.get_config().mpi)"
       ldd $(python -c "import h5py, os; print(os.path.dirname(h5py.__file__))")/defs*.so | grep hdf5

   goSPL alone runs with this `h5py` as well (each processor writes its own
   files).

4. **The plugin**, against that ASPECT:

       cd <gospl clone>/contrib/aspect
       cmake -D Aspect_DIR=$HOME/coupling/aspect/build -D Python3_EXECUTABLE=$(which python3) .
       make                              # libgospl.release.so

   The plugin stays where it is built, in `contrib/aspect` of the goSPL
   source tree: it is not installed in the Python environment. ASPECT loads
   it from the path of the `.prm` file (the examples give `../../libgospl.so`,
   relative to their folder; give an absolute path for a model elsewhere). The
   Python side (`gospl.coupling.aspect`) comes from the environment, which
   must hold the goSPL of that same source (check with
   `python -c "import gospl.coupling.aspect"`, environment active).

   ASPECT's plugin set-up names the library after the build type:
   `libgospl.release.so` (`libgospl.debug.so` for a debug ASPECT). The
   parameter files still give `libgospl.so`: ASPECT replaces the suffix by
   the variant of its own build. Check that the plugin finds its libraries
   (nothing should be printed):

       ldd libgospl.release.so | grep -i "not found"

   If neither this check nor the one of `aspect-release` (step 3) prints a
   library when only the modules are loaded, deal.II's `enable.sh` is not
   needed at run time (the libraries are found through the paths CMake
   embedded); the job script sources it anyway, which is harmless.

5. **Check** in the same interactive job with the 2-D rift (small):
   `cd examples/rift_2d && python make_mesh.py && mpirun -n 4 $HOME/coupling/aspect/build/aspect-release rift_2d.prm`
   (a few ASPECT steps, then stop it): goSPL prints its initialisation and
   `gospl_rift/` gets outputs.

   If the run stops after `importing 'gospl_surface' ...`, the plugin is
   older than December 4, 2026 (it let goSPL initialise PETSc on all of
   ASPECT's ranks, a call only goSPL's ranks make): update the goSPL source
   and run `make` again in `contrib/aspect`.

6. **Run** the global example as a job (edit the project code in the script):

       cd <gospl source>/contrib/aspect/examples/shell_3d   # the plugin is two folders up
       python make_mesh.py                                   # once, on a login node
       qsub -v GOSPL_VENV=$HOME/gospl-env/bin/activate run_gadi.pbs
       # a copy of the example elsewhere: add ,GOSPL_PLUGIN=<gospl source>/contrib/aspect/libgospl.so

   The job loads the same modules, activates the environment (ASPECT's
   embedded Python finds goSPL through `VIRTUAL_ENV`), builds the goSPL mesh
   if needed and checks the plugin, writes `shell_3d.run.prm` (`shell_3d.prm` with the plugin's path) and runs `mpirun -np $PBS_NCPUS aspect shell_3d.run.prm`: 96 ASPECT
   ranks, goSPL on the first 4 (`MPI ranks for goSPL`). ASPECT writes to
   `output-shell-3d/` (its checkpoints and goSPL's in
   `output-shell-3d/gospl_checkpoints/`), goSPL to `gospl_globe/`. To restart,
   set `set Resume computation = true` in `shell_3d.prm` and submit again.
