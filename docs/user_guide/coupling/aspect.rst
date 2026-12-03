.. _coupling_aspect:

======================
Coupling with ASPECT
======================

`ASPECT <https://aspect.geodynamics.org>`_ computes mantle and lithosphere
deformation; goSPL computes the erosion, transport and deposition at the
surface. They can be coupled one way (goSPL driven by the surface motion of a
finished ASPECT run) or two ways (goSPL moves ASPECT's surface during the
run). Design, choices and limits: ``docs/DESIGN_ASPECT_COUPLING.md`` in the
goSPL repository.

.. _coupling_aspect_oneway:

One way: ASPECT's surface motion as goSPL tectonics
---------------------------------------------------

``scripts/aspect_to_gospl.py`` reads the visualisation output of an ASPECT run
(its ``solution.pvd`` and the ``.pvtu``/``.vtu`` files), takes the velocity at
the top surface at each output time, interpolates it onto the nodes of a goSPL
mesh and writes, for each interval between two ASPECT outputs, one goSPL
tectonic event: ``tec_<i>.npz`` (keys ``h``, the horizontal rate, and ``t``,
the vertical rate, m/yr) and ``tectonics.yml``, the ``tectonics:`` block to
paste into the goSPL input:

.. code-block:: bash

    python scripts/aspect_to_gospl.py --aspect output/solution.pvd \
        --mesh data/mesh.npz --outdir data/aspect_tec

    # spherical shell, goSPL times as ages, free-surface uplift, every 2nd output
    python scripts/aspect_to_gospl.py --aspect output/solution.pvd \
        --mesh data/globe.npz --outdir data/aspect_tec \
        --time-offset=-50e6 --uplift surface-rate --every 2

- **Geometries**: a 3-D box on a flat goSPL mesh (goSPL x, y = ASPECT x, y
  minus ``--xy-offset``), a 2-D box (the profile along ``--profile-axis``,
  uniform across), a 3-D spherical shell or chunk on a global goSPL mesh (the
  horizontal velocity scaled to goSPL's radius, the same angular velocity;
  ``--keep-speed`` keeps the linear speed).
- **The surface** is the highest point of each vertical (or radial) column of
  the volume output (``--surface-band``); ``--surface all`` when the files hold
  the surface only.
- **Vertical rate**: the vertical (radial) velocity (default), the rate of
  change of the surface height with a free surface (``--uplift surface-rate``),
  or of a field such as ``dynamic_topography`` (``--uplift field-rate
  --uplift-field``).
- **Interpolation** is linear in the triangles of the ASPECT surface;
  goSPL nodes outside it take the nearest value or zero (``--outside``).
- **Time**: goSPL time = ASPECT time + ``--time-offset`` (a negative value is
  written ``--time-offset=-50e6``); ``--every``, ``--tmin``, ``--tmax`` select
  outputs; the rate of an interval is the mean of its two outputs
  (``--velocity-at start`` for the first one); ``--seconds`` if ASPECT wrote
  seconds.
- With horizontal rates, goSPL needs ``advect`` in its ``domain`` block
  (``interp`` with ``interp_remap`` on a sphere).

.. _coupling_aspect_twoway:

Two way: goSPL moves ASPECT's surface
-------------------------------------

goSPL's ASPECT plugin, the mesh deformation model ``gospl``
(``contrib/aspect`` in the goSPL repository: ``gospl.h``, ``gospl.cc``,
``CMakeLists.txt``, ``README.md``), is compiled against an ASPECT configured
with ``ASPECT_WITH_PYTHON`` and loaded by ASPECT as a shared library: nothing
in ASPECT changes. At every ASPECT step it calls goSPL's Python module
``gospl.coupling.aspect``: ASPECT gives goSPL the velocity of its top surface
at goSPL's nodes (with the other solution fields), goSPL uses it as uplift and
horizontal motion, runs its processes and returns the change of the
topography, which moves ASPECT's surface, so ASPECT carries the load of
erosion and deposition.

.. note::

    The plugin is written against ASPECT ``main`` of November 2026 and the
    goSPL side is tested without ASPECT (see *Testing without ASPECT*); the
    plugin itself has not been compiled and run with ASPECT yet.

Build
^^^^^

1. ASPECT configured with Python, using the Python environment goSPL is
   installed in::

       cmake -D ASPECT_WITH_PYTHON=ON -D Python3_EXECUTABLE=$(which python3) <aspect source>
       make

   If deal.II was built with PETSc, petsc4py must use that same PETSc library
   (one PETSc per process).

2. The plugin, against that ASPECT build::

       cd contrib/aspect
       cmake -D Aspect_DIR=<ASPECT build directory> -D Python3_EXECUTABLE=$(which python3) .
       make                                  # libgospl.release.so

Set-up
^^^^^^

A two-line script next to the ASPECT parameter file, here
``gospl_surface.py``, loads goSPL's module and names the goSPL input:

.. code-block:: python

    from gospl.coupling.aspect import *
    configure(input="gospl.yml", outer_radius=6336.0e3)   # shell: ASPECT's outer radius

and the ASPECT parameter file selects the plugin:

.. code-block:: text

    set Additional shared libraries = <path>/libgospl.so   # loads libgospl.release.so

    subsection Mesh deformation
      set Mesh deformation boundary indicators = top: gospl
      subsection goSPL
        set Script path = ./
        set Script name = gospl_surface
        set MPI ranks for goSPL = 1
      end
    end

.. list-table:: Parameters of the plugin (``subsection Mesh deformation / goSPL``)
   :header-rows: 1
   :widths: 34 16 50

   * - Parameter
     - Default
     - Meaning
   * - ``Script path``
     - ``./``
     - folder of the script
   * - ``Script name``
     - ``gospl_surface``
     - the script, without ``.py``
   * - ``MPI ranks for goSPL``
     - 1
     - goSPL runs on the first ranks of the run (at most all); the other ranks
       wait while goSPL runs, as with FastScape
   * - ``List of additional ASPECT quantities``
     - none
     - ``strain rate``: also sent to goSPL (the velocity, pressure, temperature
       and every compositional field are always sent)

.. list-table:: Options of ``configure`` (``gospl.coupling.aspect``)
   :header-rows: 1
   :widths: 22 78

   * - Option
     - Meaning
   * - ``input``
     - the goSPL input file (required)
   * - ``datum``
     - goSPL elevation of ASPECT's undeformed top (m, default 0)
   * - ``xy_offset``
     - 3-D box: ASPECT x, y minus goSPL x, y (m)
   * - ``outer_radius``
     - spherical shell: ASPECT's outer radius (m, required)
   * - ``profile_axis``, ``profile_spacing``
     - 2-D box: the goSPL axis along ASPECT's profile (``x`` or ``y``) and the
       spacing of the profile points (default the goSPL node spacing)
   * - ``smoothing``
     - length (m) over which the returned change is smoothed, about ASPECT's
       surface spacing when goSPL's mesh is much finer (ASPECT gives each of
       its surface nodes the change at the nearest goSPL node)
   * - ``time_offset``
     - goSPL time minus ASPECT time (years)
   * - ``verbose``
     - goSPL's verbose output and a line per coupling step
   * - ``fields_hook``
     - ``f(model, fields)``, called at each ASPECT step before goSPL runs with
       ASPECT's other fields on goSPL's nodes (see *ASPECT's other fields*)

- **Geometries**: a 3-D box on a flat goSPL mesh, a 3-D spherical shell (or
  chunk) on a global goSPL mesh (the horizontal velocity scaled to goSPL's
  radius, the same angular velocity), a 2-D box on a flat goSPL strip along
  ASPECT's profile (the profile's velocity at every node; the change averaged
  across the strip).
- **Topography**: goSPL is the master: ASPECT's initial surface is goSPL's
  initial elevation minus ``datum``.
- **Load**: goSPL's flexure must be off; ASPECT carries the load.
- **Horizontal motion** needs ``advect`` in the goSPL input (``interp`` with
  ``interp_remap`` on a sphere).
- **Sediment tagging**: a compositional field ``sediment_age`` takes the model
  time at the top boundary (``set Fixed composition boundary indicators =
  top``, model ``mesh deformation``), as with the FastScape plugin.
- **Outputs**: goSPL writes its own outputs (its ``tout``) in its output
  folder; ASPECT's visualisation shows its deformed surface.

ASPECT's other fields
^^^^^^^^^^^^^^^^^^^^^

``List of additional ASPECT quantities`` is set in the **ASPECT parameter
file** (subsection ``Mesh deformation / goSPL``, e.g. ``= strain rate``), not
in the script. Each step, ASPECT sends goSPL the velocity, pressure,
temperature, every compositional field (by its name) and these additional
quantities at goSPL's nodes. goSPL uses the velocity; to use the other fields,
give ``configure`` a hook, called at each ASPECT step before goSPL runs, with
the fields on goSPL's local nodes:

.. code-block:: python

    import numpy as np
    from gospl.coupling.aspect import *

    def erodibility_from_strain_rate(model, fields):
        sr = fields["strain rate"]                       # 1/s
        model.sedfacVal = 1.0 + 2.0 * np.clip(sr / 1.0e-15, 0.0, 1.0)

    configure(input="gospl.yml", fields_hook=erodibility_from_strain_rate)

``model.sedfacVal`` multiplies goSPL's erodibility ``K`` node by node (leave
the ``sedfactor`` block out of the goSPL input: its maps would replace it at
every step). A rock-type compositional field can set it the same way.

Time steps
^^^^^^^^^^

ASPECT and goSPL do not exchange time steps: ASPECT's step changes with its
CFL condition (often 1 to 100 kyr in lithosphere models, and from one step to
the next), goSPL keeps the fixed ``dt`` of its input. At each ASPECT step:

1. ASPECT calls ``update_until`` with its model time (the end of the step it
   computes, in seconds) and its step size;
2. the module converts the time to goSPL's clock: ``t = time / year +
   time_offset`` (ASPECT's year of 365.2425 days);
3. it runs the whole goSPL steps that fit before ``t``: ``n = floor((t -
   tNow) / dt)`` (stopping at goSPL's end time), with ASPECT's surface
   velocity of this call as the uplift and horizontal motion of all of them;
4. it returns the change of the topography over these ``n`` steps (m), which
   ASPECT divides by its own step to get the velocity of its surface.

The rest of the interval is done at the next call: goSPL's clock lags ASPECT's
by less than one goSPL step, and over many steps nothing is lost (after every
ASPECT step, ASPECT's surface equals goSPL's elevation). ASPECT's step 0 has
no length: goSPL runs no step. For example, with goSPL's ``dt = 2.5`` kyr and
ASPECT steps ending at 1.7, 4.8, 7.1 and 10 kyr, goSPL runs 0, 1, 1 and 2
steps and reaches 0, 2.5, 5 and 10 kyr. Hence:

- choose goSPL's ``dt`` a few times smaller than ASPECT's typical step (the
  FastScape plugin uses 5 sub-steps by default): with ASPECT steps shorter than
  goSPL's ``dt``, some ASPECT steps get no change and a later one a whole goSPL
  step, so ASPECT's surface moves in jumps;
- cap ASPECT's steps (``Maximum time step``) when they could grow to many
  goSPL steps: within one ASPECT step goSPL uses the same velocity throughout;
- goSPL's end time should not be before ASPECT's; goSPL never changes ASPECT's
  step.

Fitting goSPL's step to each ASPECT step instead (as the FastScape plugin
does) would remove the lag and the step-to-step fluctuation of the surface
velocity, of relative size ``dt / dt_ASPECT``, at the cost of rebuilding
goSPL's cached operators at every step; with ``dt`` a fifth of ASPECT's step
or less the gain is small (design note, section 2.3).

Restart
^^^^^^^

At each ASPECT checkpoint goSPL writes a checkpoint (:ref:`running_restart`)
in ``<ASPECT output>/gospl_checkpoints/<id>/``; when ASPECT restarts from it,
goSPL continues from the same time (same goSPL input; the number of goSPL
ranks may change).

Examples
^^^^^^^^

Both are in ``contrib/aspect/examples`` in the goSPL repository:

- ``rift_2d``: ASPECT's 2-D rift test (a 200 km x 100 km lithosphere
  extending at 1 cm/yr) with goSPL on a 200 km x 20 km strip along the
  profile, on 1 rank:

  .. code-block:: bash

      cd contrib/aspect/examples/rift_2d
      python make_mesh.py               # rift_mesh.npz, goSPL's strip
      mpirun -n 4 aspect rift_2d.prm    # libgospl.release.so built in contrib/aspect

- ``shell_3d``: whole-mantle convection in a 3-D spherical shell (3481 to
  6336 km; plumes and downwellings from a degree 3-4 temperature
  perturbation) with goSPL on a global mesh (40,962 nodes, about 110 km) on 4
  ranks, and the strain-rate erodibility hook above. A cluster run, 96 ranks
  (``run_gadi.pbs``, below):

  .. code-block:: bash

      cd contrib/aspect/examples/shell_3d
      python make_mesh.py               # globe_mesh.npz
      mpirun -n 96 aspect shell_3d.prm

Running on NCI Gadi
^^^^^^^^^^^^^^^^^^^

.. warning::

    The deal.II and ASPECT builds (steps 1 to 3) follow builds made on Gadi;
    the plugin and the runs (steps 4 to 6) are an outline, not yet tried
    there: module versions and paths may need adjusting (``module avail``).

The one constraint that matters is **one PETSc per process**. goSPL's
petsc4py comes from Gadi's ``petsc/3.21.3`` module, so deal.II is built
**without PETSc** (Trilinos and p4est for ASPECT's solvers). Everything below
goes in ``$HOME/coupling``; ``<project>`` is your NCI project code.

1. **An interactive job on a compute node** (the build takes a few hours; do
   not run it on a login node), with the modules goSPL was installed with,
   ``gcc`` for deal.II and ASPECT, and goSPL's virtual environment, installed
   as in :ref:`installHPC.branch` with a goSPL that has ``gospl.coupling`` and
   the plugin. Keep it activated for all the next steps: ASPECT is configured
   with this Python.

   .. code-block:: bash

       qsub -I -P <project> -q normal -l ncpus=8,mem=32GB,walltime=08:00:00,storage=gdata/<project>+scratch/<project>

       module load intel-mpi/2021.13.0 hdf5/1.12.1p petsc/3.21.3 netcdf/4.9.2p \
                   intel-mkl/2023.2.0 python3/3.11.7 gcc/13.2.0
       export PYTHONPATH="${PYTHONPATH:-}:/apps/petsc/3.21.3/lib/mpich/Intel"
       export PYTHONNOUSERSITE=1
       source ~/gospl-env/bin/activate      # your goSPL environment

2. **deal.II** with `candi <https://github.com/dealii/candi>`_. ASPECT requires
   **deal.II 9.6.0 or newer built with p4est, Trilinos and SUNDIALS** (its
   ``CMakeLists.txt``) and does not need PETSc.

   .. code-block:: bash

       mkdir -p $HOME/coupling && cd $HOME/coupling
       git clone https://github.com/dealii/candi.git
       cd candi

   In ``candi.cfg``, comment out the PETSc and SLEPc packages:

   .. code-block:: bash

       #PACKAGES="${PACKAGES} once:petsc"
       #PACKAGES="${PACKAGES} once:slepc"

   and replace the MKL block with the following (MKL is given explicitly,
   with its GNU interface layer, to Trilinos and deal.II; deal.II without
   PETSc, in Release mode):

   .. code-block:: bash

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

   .. code-block:: bash

       # OPTION {ON|OFF}: Remove build directory after successful installation
       INSTANT_CLEAN_BUILD_AFTER_INSTALL=ON

       # OPTION {ON|OFF}: Remove downloaded packed src after successful installation
       INSTANT_CLEAN_SRC_AFTER_INSTALL=OFF

       # OPTION {ON|OFF}: Remove unpack directory after successful installation
       INSTANT_CLEAN_UNPACK_AFTER_INSTALL=ON

   Then, from ``$HOME/coupling/candi``, build with Intel MPI's compiler
   wrappers and the cluster platform file:

   .. code-block:: bash

       CC=mpicc CXX=mpicxx FC=mpif90 ./candi.sh \
           --platform=./deal.II-toolchain/platforms/supported/linux_cluster.platform \
           -j 8 --prefix=$HOME/coupling/dealii-candi

3. **ASPECT** with Python, against that deal.II and the environment's Python.
   In the same job (or a new one), with the modules, ``cmake``, deal.II's
   ``enable.sh`` (written by candi) and the goSPL environment:

   .. code-block:: bash

       module load intel-mpi/2021.13.0 hdf5/1.12.1p petsc/3.21.3 netcdf/4.9.2p \
                   intel-mkl/2023.2.0 python3/3.11.7 gcc/13.2.0 cmake
       export PYTHONPATH=$PETSC_BASE/lib/mpich/Intel:$PYTHONPATH PYTHONNOUSERSITE=1
       source ~/coupling/dealii-candi/configuration/enable.sh   # deal.II and its libraries
       source ~/gospl-env/bin/activate                          # your goSPL environment

       cd $HOME/coupling
       git clone https://github.com/geodynamics/aspect.git && cd aspect
       mkdir build && cd build
       rm -rf CMakeCache.txt CMakeFiles                         # when reconfiguring
       cmake -D DEAL_II_DIR=$HOME/coupling/dealii-candi/deal.II-v9.8.0 \
             -D CMAKE_BUILD_TYPE=Release -D ASPECT_WITH_PYTHON=ON \
             -D Python3_EXECUTABLE=$(which python3) ..
       make -j 8                                                # ./aspect-release

   Check that it runs, with the same modules and ``enable.sh`` loaded and the
   environment active. The ``ldd`` line must print nothing: a library listed
   there is missing from the environment (``enable.sh``).

   .. code-block:: bash

       mpirun -np 2 ./aspect-release --version
       ldd ./aspect-release | grep -i "not found"

   ``ASPECT_WITH_PYTHON=ON`` links ASPECT against the Python 3.11.7 of the
   module, not the virtual environment itself: goSPL and its packages are
   found at run time only because the environment is active, so keep it
   activated in the job script (the coupling relies on it).

4. **The plugin**, against that ASPECT:

   .. code-block:: bash

       cd <gospl clone>/contrib/aspect
       cmake -D Aspect_DIR=$HOME/coupling/aspect/build -D Python3_EXECUTABLE=$(which python3) .
       make                              # libgospl.release.so

   The plugin stays where it is built, in ``contrib/aspect`` of the goSPL
   source tree: it is not installed in the Python environment. ASPECT loads
   it from the path of the ``.prm`` file (the examples give ``../../libgospl.so``,
   relative to their folder; give an absolute path for a model elsewhere). The
   Python side (``gospl.coupling.aspect``) comes from the environment, which
   must hold the goSPL of that same source (check with
   ``python -c "import gospl.coupling.aspect"``, environment active).

   ASPECT's plugin set-up names the library after the build type:
   ``libgospl.release.so`` (``libgospl.debug.so`` for a debug ASPECT). The
   parameter files still give ``libgospl.so``: ASPECT replaces the suffix by
   the variant of its own build. Check that the plugin finds its libraries
   (nothing should be printed):

   .. code-block:: bash

       ldd libgospl.release.so | grep -i "not found"

   If neither this check nor the one of ``aspect-release`` (step 3) prints a
   library when only the modules are loaded, deal.II's ``enable.sh`` is not
   needed at run time (the libraries are found through the paths CMake
   embedded); the job script sources it anyway, which is harmless.

5. **Check** in the same interactive job with the 2-D rift (small): ``cd
   examples/rift_2d && python make_mesh.py && mpirun -n 4
   $HOME/coupling/aspect/build/aspect-release rift_2d.prm``, a few ASPECT steps then
   stop it: goSPL prints its initialisation and ``gospl_rift/`` gets outputs.

   If the run stops after ``importing 'gospl_surface' ...``, the plugin is
   older than December 4, 2026 (it let goSPL initialise PETSc on all of
   ASPECT's ranks, a call only goSPL's ranks make): update the goSPL source
   and run ``make`` again in ``contrib/aspect``.

6. **Run** the global example as a job (edit the project code in the
   script):

   .. code-block:: bash

       cd examples/shell_3d
       qsub -v ASPECT=$HOME/coupling/aspect/build/aspect-release,GOSPL_VENV=$HOME/gospl-env/bin/activate run_gadi.pbs

   The job loads the same modules, activates the environment (ASPECT's
   embedded Python finds goSPL through ``VIRTUAL_ENV``), builds the goSPL
   mesh if needed and runs ``mpirun -np $PBS_NCPUS aspect shell_3d.prm``: 96
   ASPECT ranks, goSPL on the first 4 (``MPI ranks for goSPL``). ASPECT
   writes to ``output-shell-3d/`` (its checkpoints, and goSPL's in
   ``output-shell-3d/gospl_checkpoints/``), goSPL to ``gospl_globe/``. To
   restart, set ``set Resume computation = true`` in ``shell_3d.prm`` and
   submit again.

Testing without ASPECT
^^^^^^^^^^^^^^^^^^^^^^

``gospl.coupling.mock_aspect`` drives the same module through ASPECT's calls
(the velocity given as a function, ASPECT's surface as a set of nodes moved
as ASPECT moves them, checkpoints and restarts), to check a set-up on any
number of ranks:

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

``fields={"strain rate": f}`` sends other fields (``f(points, t)``), for a
hook; ``n_ranks`` runs the module on several ranks of the job (``mpirun``).

ASPECT's ``landlab`` plugin, which the ``gospl`` plugin is adapted from, can
load the same script too (``top: landlab``, ASPECT built with
``ASPECT_WITH_LANDLAB``), on one rank only.
