.. _installHPC:


=========================
Installation on HPC
=========================

The following guidelines describe how goSPL can be deployed on High Performance
Computers. Two approaches are covered:

1. **Native virtual-environment install**: load system MPI/PETSc modules and
   install goSPL Python dependencies into a per-user ``venv``.
2. **Singularity/Apptainer container**: a portable container built from the
   goSPL HPC Docker image, run in hybrid-MPI mode so the container uses the
   cluster's native high-performance fabric at runtime.

The examples below target two Australian HPC systems:

- **NCI Gadi** (*"to search for"* in the language of the Ngunnawal people), an
  `Intel-MPI / PBS <https://nci.org.au>`__ CPU-based research supercomputer.
- **Pawsey Setonix**, a Cray/Slurm AMD EPYC system.

The commands will need to be adapted for other HPC systems.

.. include:: branch_install.inc

.. contents:: On this page
   :local:
   :depth: 1


.. _installHPC.native:

Native virtual-environment install (Gadi)
------------------------------------------

.. code-block:: bash

    # Load system modules
    module load intel-mpi/2021.13.0 hdf5/1.12.1p petsc/3.21.3 \
                netcdf/4.9.2p intel-mkl/2023.2.0 python3/3.11.7

    # Expose the system petsc4py built against Intel MPI (mpi4py is installed
    # with pip below: this folder does not provide it)
    export PYTHONPATH=$PETSC_BASE/lib/mpich/Intel:$PYTHONPATH

    # Hide ~/.local: the venv would also see it, pip would skip a package
    # already there, and jobs (which set PYTHONNOUSERSITE=1) could not import it
    export PYTHONNOUSERSITE=1

    # Create a virtual environment (system-site-packages inherits numpy, scipy etc.)
    python3 -m venv --system-site-packages ~/envi_gospl
    source ~/envi_gospl/bin/activate

    # Install goSPL Python dependencies. "numpy<2": the system petsc4py 3.21 is
    # built against numpy 1.x; astropy 8 (pulled in by pyshtools) needs numpy 2
    # and would upgrade numpy, scipy, pandas and matplotlib inside the venv.
    # meson_python 0.16+, mpi4py 4.0+, netCDF4 1.7+, h5py 3.11+, vtk 9.3+.
    python3 -m pip cache purge
    python3 -m pip install "numpy<2" "astropy<8" "packaging>=25" \
        ninja meson meson_python mpi4py netCDF4 h5py vtk xarray ruamel.yaml \
        numpy-indexed pyshtools
    python3 -m pip check        # should report no broken requirements

    # Install goSPL from the goSPL repository (cd into your clone)
    python3 -m pip install --no-deps --no-build-isolation .

.. note::

    ``--no-deps`` is correct here because the virtual environment already
    supplies all runtime dependencies via the system modules and the ``pip
    install`` steps above. ``--no-build-isolation`` ensures the build uses the
    MPI and PETSc libraries from the loaded modules. Prefer this regular install
    to an editable one (``-e``): an editable install breaks as soon as the
    clone's ``build/`` directory is removed.


Testing the installation (Gadi)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

First check that Python imports goSPL from the virtual environment (not from
``~/.local`` or from your clone)::

    export PYTHONNOUSERSITE=1
    python3 -c "import gospl; print(gospl.__version__, gospl.__file__)"

The printed path must be under ``~/envi_gospl/lib/python3.11/site-packages/``.

.. important::

    A venv created with ``--system-site-packages`` also sees your user
    site-packages (``~/.local/lib/python3.11/site-packages``). An old goSPL
    install there, in particular an editable one whose ``build/`` directory has
    since been deleted, shadows the venv copy and fails with
    ``FileNotFoundError: ... build/cp311``. Remove it with
    ``python3 -m pip uninstall gospl`` (run outside the venv), and keep
    ``export PYTHONNOUSERSITE=1`` in your shell and job scripts.

Then run the job script ``hpc_setup/nciRun.pbs`` from the goSPL repository.
It runs the regression-suite fixture ``tests/fixtures/minimal.yml`` (a small
global mesh of 3,766 nodes, 10 steps, a few seconds) on 4 MPI ranks in a
scratch directory and checks that every rank wrote its output. Edit the ``#PBS
-P`` project code and ``-l storage`` line (or pass ``-P`` and ``-l storage`` to
``qsub``), then submit from your goSPL clone::

    qsub -v GOSPL_SRC=$HOME/codes/gospl,GOSPL_VENV=$HOME/envi_gospl/bin/activate \
         hpc_setup/nciRun.pbs

``hpc_setup/install_info.yml`` repeats the installation commands above.

The job log ends with ``goSPL install OK (4 ranks)``. A production run uses the
same modules and environment:

.. code-block:: bash

    #!/bin/bash
    #PBS -l ncpus=48
    #PBS -l mem=190GB
    #PBS -q normal
    #PBS -P PRJ
    #PBS -l walltime=10:00:00
    #PBS -l storage=gdata/PRJ+scratch/PRJ
    #PBS -l wd

    export OMP_NUM_THREADS=1
    export OPENBLAS_NUM_THREADS=1
    export MKL_NUM_THREADS=1
    export PYTHONNOUSERSITE=1

    module load intel-mpi/2021.13.0 hdf5/1.12.1p petsc/3.21.3 \
                netcdf/4.9.2p intel-mkl/2023.2.0 python3/3.11.7
    export PYTHONPATH=$PETSC_BASE/lib/mpich/Intel:$PYTHONPATH

    source ~/envi_gospl/bin/activate

    mpirun -np $PBS_NCPUS python3 -m gospl -i input-file-name.yml

    deactivate

Submit with ``qsub <script>.pbs``.

.. note::

    **Choosing the memory request.** On Gadi's ``normal`` queue a node has 48
    cores and about 190 GB, and ``mem`` is the total over all nodes of the job.
    Requesting a node's full memory with all its cores costs no extra service
    units, so for full nodes ask for ``mem = 190GB x nodes`` (e.g.
    ``ncpus=192, mem=760GB``). If a job is still killed for exceeding its
    memory, the per-rank footprint is too large for 48 ranks per node: either
    run fewer ranks per node (e.g. ``mpirun -np 96`` on ``ncpus=192``) or use
    the ``hugemem`` queue. Rank 0 needs more than the others (it builds the
    serial mesh structure), roughly 1.8 kB per mesh node on top of its share.

.. note::

    For an interactive session on Gadi::

        qsub -I -P PRJ -q express -l ncpus=4,mem=16GB,walltime=1:00:00,storage=scratch/PRJ


.. _installHPC.branch:

Installing a development branch next to a production install (Gadi)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

To test a branch of goSPL (a feature branch, ``dev``) without touching the
environment your production runs use, build it in a virtual environment of
its own. The example below installs the ``feat/gravity-carbonates-karst``
branch in ``~/gospl-nov26``; change the branch and the names as needed.

.. code-block:: bash

    # 1. Modules and the system mpi4py
    module load intel-mpi/2021.13.0 hdf5/1.12.1p petsc/3.21.3 \
                netcdf/4.9.2p intel-mkl/2023.2.0 python3/3.11.7
    export PYTHONPATH="${PYTHONPATH:-}:/apps/petsc/3.21.3/lib/mpich/Intel"

    # 2. A virtual environment of its own. PYTHONNOUSERSITE=1 first: the venv
    #    also sees ~/.local, and pip would skip a package already there, which
    #    the jobs (run with PYTHONNOUSERSITE=1) then cannot import.
    export PYTHONNOUSERSITE=1
    python3 -m venv --system-site-packages ~/gospl-nov26
    source ~/gospl-nov26/bin/activate
    # "numpy<2": Gadi's petsc4py 3.21 is built against numpy 1.x; without the
    # pin, pyshtools (through astropy 8, which needs numpy 2) upgrades numpy,
    # scipy, pandas and matplotlib to numpy-2 versions inside the venv.
    python3 -m pip install --no-cache-dir "numpy<2" "astropy<8" "packaging>=25" \
        ninja meson meson_python mpi4py netCDF4 h5py vtk xarray ruamel.yaml \
        numpy-indexed pyshtools
    python3 -m pip check

    # 3. Clone the branch and build it (this compiles the Fortran kernels)
    cd ~
    git clone -b feat/gravity-carbonates-karst https://github.com/Geodels/gospl.git gospl-nov26-src
    cd gospl-nov26-src
    python3 -m pip install --no-deps --no-build-isolation .

    # 4. Check that the venv imports the new build and everything a job needs
    cd ~
    python3 -c "import gospl; print(gospl.__version__, gospl.__file__)"
    python3 -c "import mpi4py, petsc4py, h5py, netCDF4, vtk, ruamel.yaml, numpy_indexed, pyshtools; print(mpi4py.__file__)"

The paths printed in step 4 must be under ``~/gospl-nov26/lib/`` (or the
system Python's site-packages), never in the clone or in ``~/.local`` (see the
note on user site-packages above): a package that only ``~/.local`` provides
fails in the jobs with ``ModuleNotFoundError`` (``No module named 'mpi4py'``).
To repair such a venv, run step 2's ``pip install`` again with
``PYTHONNOUSERSITE=1`` exported. If numpy 2 got into the venv (``petsc4py
3.21.3 requires numpy<2`` from ``pip``, or an import error mentioning numpy 2),
remove the venv's copies so the system ones are used again:
``python3 -m pip uninstall -y numpy scipy pandas matplotlib contourpy``, then
``python3 -m pip install "numpy<2" "astropy<8" "packaging>=25"`` and
``python3 -m pip check`` (it should report no broken requirements). With an
existing clone, ``git fetch && git checkout <branch> && git pull`` followed by
the same ``pip install`` line does the same. Rebuild (step 3) after every
``git pull`` that changes the Fortran kernels (``fortran/``).

In a job script, load the same modules, set ``PYTHONPATH`` and
``PYTHONNOUSERSITE=1``, and activate this environment
(``source ~/gospl-nov26/bin/activate``) instead of the production one. The
scaling harness of the repository takes it as ``GOSPL_VENV`` (see
:ref:`hpc_scaling_reproduce`).


.. _installHPC.container:

Singularity / Apptainer container
-----------------------------------

Containers provide a self-contained, reproducible goSPL environment that can be
moved between systems without rebuilding. The HPC container uses **hybrid MPI**:
MPICH is compiled into the container as a placeholder, and at runtime the cluster's
native high-performance MPI (Cray on Setonix, Intel MPI on Gadi) is bind-mounted
over it by the ``singularity/...-mpi`` module. This gives full fabric performance
(Slingshot on Setonix, InfiniBand on Gadi) with a single portable image.

.. important::

    **You cannot build Singularity images on Gadi or Setonix**: building
    requires root. Build the image on your local Linux machine, then upload the
    ``.sif`` file to the cluster.

.. important::

    **Ubuntu 24.04 base is mandatory for Setonix.** After Setonix's CPE 25.03
    upgrade, containers based on older Ubuntu versions no longer run correctly.
    The ``geodels/gospl-hpc`` Docker image uses ``ubuntu:24.04``.


Building the container (local Linux machine)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The goSPL HPC container source lives in ``docker/`` in the goSPL repository.
A helper script handles the full build and conversion to ``.sif``:

.. code-block:: bash

    git clone https://github.com/Geodels/gospl.git
    cd gospl/docker/

    # Build from the latest release tag and convert to .sif
    ./build.sh v2026.7.14

    # Build + push to Docker Hub + convert (needed for singularity pull on cluster)
    ./build.sh v2026.7.14 --push

The script runs ``docker build --platform linux/amd64``, smoke-tests the image,
and converts it to ``.sif`` via ``apptainer build`` (or ``singularity build``).
It requires Docker and either ``apptainer`` or ``singularity`` on the build machine.

After the build completes, upload the ``.sif`` to the cluster::

    scp gospl-hpc-v2026.7.14.sif <user>@gadi.nci.org.au:/scratch/<PRJ>/<user>/containers/
    scp gospl-hpc-v2026.7.14.sif <user>@setonix.pawsey.org.au:/scratch/<PRJ>/<user>/containers/

Alternatively, since the image is published on Docker Hub
(`geodels/gospl-hpc <https://hub.docker.com/r/geodels/gospl-hpc>`_), pull it
directly on the cluster: this is a conversion, not a root build, so it works on
a login node::

    # On Setonix
    module load singularity/4.1.0-mpi
    singularity pull gospl-hpc-v2026.7.14.sif docker://geodels/gospl-hpc:v2026.7.14


Running on Gadi with Singularity
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Example PBS job script:

.. code-block:: bash

    #!/bin/bash
    #PBS -N gospl_run
    #PBS -P PRJ
    #PBS -q normal
    #PBS -l ncpus=48
    #PBS -l mem=190GB
    #PBS -l walltime=10:00:00
    #PBS -l storage=scratch/PRJ+gdata/PRJ
    #PBS -l wd
    #PBS -j oe

    CONTAINER=/scratch/${PBS_PROJECT}/${USER}/containers/gospl-hpc-v2026.7.14.sif
    INPUT_YML=/scratch/${PBS_PROJECT}/${USER}/runs/my_gospl_input.yml

    module purge
    module load singularity
    module load intel-mpi/2021.13.0

    export OMP_NUM_THREADS=1
    export OPENBLAS_NUM_THREADS=1
    export MKL_NUM_THREADS=1

    mpirun -np ${PBS_NCPUS} \
        singularity exec \
            --bind /scratch/${PBS_PROJECT},/g/data/${PBS_PROJECT} \
            "${CONTAINER}" \
            python3 -m gospl -i "${INPUT_YML}"


Running on Setonix with Singularity
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Setonix uses Slurm and the ``singularity/4.1.0-mpi`` module, which automatically
bind-mounts Cray MPI paths (``SINGULARITY_BINDPATH``) so no manual ``--bind``
for MPI libraries is needed.

Example Slurm job script:

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=gospl_run
    #SBATCH --account=PRJ
    #SBATCH --partition=work
    #SBATCH --nodes=2
    #SBATCH --ntasks-per-node=128
    #SBATCH --cpus-per-task=1
    #SBATCH --mem=220G
    #SBATCH --time=10:00:00
    #SBATCH --output=gospl_%j.log

    CONTAINER=/scratch/${PAWSEY_PROJECT}/${USER}/containers/gospl-hpc-v2026.7.14.sif
    INPUT_YML=/scratch/${PAWSEY_PROJECT}/${USER}/runs/my_gospl_input.yml

    module purge
    module load singularity/4.1.0-mpi   # sets SINGULARITY_BINDPATH for Cray MPI

    export OMP_NUM_THREADS=1
    export OPENBLAS_NUM_THREADS=1
    export MKL_NUM_THREADS=1

    srun --export=ALL \
        singularity exec \
            --bind /scratch/${PAWSEY_PROJECT} \
            "${CONTAINER}" \
            python3 -m gospl -i "${INPUT_YML}"

.. note::

    ``srun`` is preferred over ``mpirun`` on Setonix because it integrates with
    Cray PMI for process management and network fabric setup.

.. warning::

    **Known Setonix issue: parallel HDF5 I/O inside Singularity.** Pawsey has a
    known issue with MPI-parallel collective HDF5 writes inside Singularity
    containers. goSPL does no collective HDF5 I/O (each rank writes its own
    file), so it should not be affected; if you see HDF5 errors on Setonix,
    check `Pawsey Known Issues <https://support.pawsey.org.au>`__.

    Do **not** kill the job with ``SIGKILL`` before goSPL finishes: let it end
    (``gospl`` destroys the model) so that PETSc finalises cleanly.
