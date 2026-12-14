.. _hpc_scaling:

==============================
HPC scaling & performance
==============================

This page reports **honest** strong-scaling measurements for goSPL on
production, global-scale meshes. "Strong scaling" means the *same* problem is
solved on an increasing number of MPI ranks (cores): ideally the wall-clock time
halves when the core count doubles. We report both the **speedup** and the
**parallel efficiency**, and we are explicit about where — and why — efficiency
falls away.

.. contents:: On this page
   :local:
   :depth: 1

All runs exercise the full model (flow accumulation, river incision/deposition,
continental and marine sediment routing, hillslope diffusion, flexural isostasy,
tectonic forcing) so the numbers reflect a realistic workload, not a single
kernel.

Global mesh resolutions
-----------------------

The benchmarks use three icosahedral-derived global meshes (variable resolution;
the edge lengths below are in km):

.. list-table::
   :header-rows: 1
   :widths: 14 18 18 14 14 14

   * - Cell width (km)
     - Nodes
     - Faces
     - Edge min (km)
     - Edge max (km)
     - Edge mean (km)
   * - 5
     - 23,655,606
     - 47,311,208
     - 3.73
     - 6.78
     - 4.99
   * - 8
     - 9,246,354
     - 18,492,704
     - 6.11
     - 10.96
     - 7.98
   * - 10
     - 5,916,934
     - 11,833,864
     - 7.59
     - 13.61
     - 9.98


How the benchmark is run
------------------------

* **Hardware**: NCI *Gadi* (48-core nodes; counts above 48 span whole nodes).
  The harness lives in ``scripts/scaling/`` (see its ``README.md``); each rank
  count is a separate, optionally chained job (``submit_sweep.sh`` → ``gadi.pbs``).
* **What is timed**: a fixed number of model steps with the wall-clock phase
  profiler enabled and **I/O disabled** (``--io off``), so the numbers reflect
  *compute + communication*, not HDF5 bandwidth.
* **Baseline**: a global mesh is **memory-infeasible at very low core counts**
  (the 10 km mesh needs ~6.4 GB on the heaviest rank and cannot start below
  ~16 ranks; finer meshes need more). There is therefore **no 1-CPU run** to
  normalise against. We follow the standard convention and **baseline to the
  smallest feasible rank count** :math:`p_0` in each sweep:

  .. math::

     S(p) = \frac{T(p_0)}{T(p)}, \qquad E(p) = S(p)\,\frac{p_0}{p}, \qquad
     \text{ideal: } S = p/p_0,\ E = 1.

  When reading the figure, the dashed line is the *ideal* :math:`p/p_0`, and
  efficiency ``1.0`` is perfect scaling relative to :math:`p_0` — **not** to a
  single core.


Results
-------

.. figure:: ../images/scaling_hpc_nov2026.png
   :width: 60%
   :align: center
   :alt: goSPL strong-scaling speedup vs MPI ranks.

   Strong-scaling **speedup** versus MPI rank count, for the three global
   meshes above (median step time; the table of
   :ref:`hpc_scaling_nov2026` gives the parallel efficiency).
   Markers are measured points; dashed lines are the ideal (each sweep is
   baselined to its own smallest feasible rank count, 16, 24 and 96 for the
   10, 8 and 5 km meshes, so the three curves have different ideal
   references).

At the largest rank counts the speed-up is 10.3 at 288 ranks for the 10 km
mesh (efficiency 0.57), 12.7 at 384 for the 8 km mesh (0.79) and 4.8 at 528
against 96 for the 5 km mesh (0.87). The measured values are in
:ref:`hpc_scaling_nov2026`.


Reading the results
-------------------

* **Good scaling to about 100 ranks.** The efficiency is 0.88 at 48 ranks and
  0.84 at 96 on the 10 km mesh, 0.99 at 96 ranks on the 8 km mesh. The
  compute-heavy phases (sediment routing ``sed``, marine deposition ``sea``,
  flow accumulation, erosion) all parallelise well.
* **Decline beyond that, by Amdahl's law.** On the 10 km mesh the efficiency
  falls to 0.68 at 192 ranks and 0.57 at 288. This is the growing weight of
  the parts that do not decompose as the parallel work shrinks: the
  depression filling of the flow routing (its rank-0 spill-over graph solve
  grows with the partition perimeter) and the global flexure
  (spherical-harmonic solve, ``pyshtools``, a flat cost at every rank count).
  See *Where the time goes* below.
* **Each mesh has a useful core ceiling that rises with size.** The 10 km
  mesh gains little past about 200 ranks (6.9 s a step at 192 ranks, 5.4 s at
  288). The 8 km mesh still gives a speed-up of 12.7 at 384 ranks (efficiency
  0.79). The 5 km mesh, with far more parallel work, keeps paying off further:
  efficiency 0.97 at 288 ranks and 0.87 at 528. The larger the mesh, the more
  cores it can use before the fixed costs (depression filling, flexure)
  dominate.
* **Memory sets the smallest rank count.** Rank 0 builds the serial mesh
  structure (about 1.8 kB per mesh node) and holds the pit spill-over graph:
  it needs 6.4, 9.7 and 23.3 GB for the 10, 8 and 5 km meshes at every rank
  count. The other ranks shrink with the rank count (10 km: 2.6 GB at 16
  ranks, 0.64 GB at 288; 5 km: 2.2 GB at 96 ranks, 0.91 GB at 528), since no
  whole-mesh array is kept on every rank. The smallest feasible rank count
  rises with mesh size: 16 ranks at 10 km, 24 at 8 km, **96 at 5 km**.
* **The 8 km and 5 km meshes scale superlinearly** at intermediate rank counts
  (8 km: efficiency 0.99 to 1.14 between 48 and 240 ranks; 5 km: 1.12 at 192,
  *above* the ideal line). This is genuine, not a measurement artefact: at the
  baseline the per-rank working set is large and spills cache / saturates
  memory bandwidth, so the baseline is *slow*; adding ranks shrinks each
  rank's slice until it fits, and per-core throughput rises. The effect fades
  once the slices are cache-resident, after which the usual Amdahl decline
  takes over (the 10 km mesh, with its small per-rank slice already
  cache-resident at the 16-rank baseline, shows no super-linearity and
  declines from the start). We report efficiency **uncapped**: super-linear
  points are shown as measured, not clipped to 1.0.

.. note::

   Efficiency is reported relative to each mesh's smallest feasible run
   (:math:`p_0` = 16 ranks at 10 km, 24 at 8 km, 96 at 5 km), **not** a single
   core. We
   deliberately do not extrapolate a virtual 1-core time to inflate the speedup.
   One consequence: because the baseline itself is memory-bandwidth bound,
   efficiency can legitimately exceed 1.0 at intermediate rank counts (see the
   8 km mesh), a real super-linear effect we leave un-clipped rather than hide.


Where the time goes
-------------------

Splitting the wall-clock by phase shows *why* the curves bend, and it's the
honest way to see what scales and what doesn't.

.. figure:: ../images/scaling_phases_nov2026.png
   :width: 100%
   :align: center
   :alt: Per-phase wall time per step vs MPI ranks for each global mesh.

   Wall time per step of the main model phases versus rank count, one panel
   per mesh (log–log; the dashed line is the ideal :math:`\propto 1/p`): each
   phase's total over the 6-step run, mean over the ranks, divided by the
   number of steps (set-up step included). Only top-level phases are shown
   (the ``flow_*`` sub-phases nest inside *flow accumulation*), with *flexure*
   and *pit filling* broken out.

* **The compute phases scale well.** Marine deposition, sediment routing, flow
  accumulation, river incision (SPL) and hillslope diffusion track the
  :math:`1/p` ideal: the marine stage takes 27.7 s a step at 16 ranks and
  1.9 s at 288 on the 10 km mesh, and 31.7 s at 96 ranks and 5.4 s at 528 on
  the 5 km mesh (its depression fill of the marine routing surface runs in
  parallel). The main reasons are the routing systems solved in drainage
  order, the one-pass marine cascade and continental sediment routing, the
  matrix-free Picard marine diffusion and the owned-copy ``localToGlobal``
  (:ref:`solvers`).
* **Pit filling is the largest fixed cost.** The depression filling of
  the flow routing hardly decreases with the rank count (10 km: 1.9 s a step
  at 16 ranks, 1.5 s at 288; 5 km: 5.1 s at 96 and at 528): the local
  priority-flood fill is parallel, but its rank-0 spill-over graph solve
  grows with the partition perimeter (5 km: 0.5 s at 96 ranks, 1.0 s at 528).
* **Flexure is the other floor.** The global spherical-harmonic load solve
  does not decompose: 1.1 to 1.2 s a step on the 10 km mesh, 1.5 to 1.7 s on
  the 8 km mesh and 3.5 to 4.4 s on the 5 km mesh, at every rank count.
* **Together they take about half of a step at the largest counts** (5 km at
  528 ranks: 5.1 and 3.5 s of a 14.9 s median step; 10 km at 288: 1.5 and
  1.2 s of 5.4 s). This is why the efficiency falls at the largest counts,
  and it makes these two phases the next optimisation targets. Per step on
  the slowest rank, at 288 ranks on the 10 km mesh, the marine stage takes
  1.9 s, the depression filling of the flow routing 1.5 s, the continental
  sediment routing 1.4 s and the global flexure 1.2 s; on the 5 km mesh at
  528 ranks, 5.4, 5.1 (of which 1.0 s for the rank-0 spill-over graph), 3.3
  and 3.6 s (averaged over the 6 steps, set-up step included).

.. _hpc_scaling_nov2026:

Measured values
---------------

The three sweeps were run on Gadi with the campaign of
:ref:`hpc_scaling_reproduce`. Each run does 6 steps; the table gives the
**median step** (the first step, which sets up the solvers, is left out), the
wall time of the first 3 steps (set-up step included) and the memory of the
largest non-root rank.

.. list-table:: Median step (s), speed-up and efficiency on it, first 3 steps,
   and memory of the largest non-root rank
   :header-rows: 1
   :widths: 10 8 13 10 10 14 14

   * - Mesh
     - Ranks
     - Median step (s)
     - Speed-up
     - Efficiency
     - First 3 steps (s)
     - Other ranks' memory (GB)
   * - 10 km
     - 16
     - 55.65
     - 1.00
     - 1.00
     - 161.4
     - 2.63
   * - 10 km
     - 48
     - 21.06
     - 2.64
     - 0.88
     - 65.9
     - 1.33
   * - 10 km
     - 96
     - 11.01
     - 5.06
     - 0.84
     - 35.1
     - 0.98
   * - 10 km
     - 192
     - 6.86
     - 8.11
     - 0.68
     - 22.1
     - 0.76
   * - 10 km
     - 288
     - 5.41
     - 10.29
     - 0.57
     - 17.8
     - 0.64
   * - 8 km
     - 24
     - 87.95
     - 1.00
     - 1.00
     - 265.9
     - 2.71
   * - 8 km
     - 96
     - 22.10
     - 3.98
     - 0.99
     - 68.5
     - 1.20
   * - 8 km
     - 192
     - 10.47
     - 8.40
     - 1.05
     - 34.3
     - 0.90
   * - 8 km
     - 384
     - 6.94
     - 12.66
     - 0.79
     - 23.1
     - 0.69
   * - 5 km
     - 96
     - 70.84
     - 1.00
     - 1.00
     - 215.5
     - 2.19
   * - 5 km
     - 192
     - 31.60
     - 2.24
     - 1.12
     - 96.6
     - 1.40
   * - 5 km
     - 288
     - 24.25
     - 2.92
     - 0.97
     - 74.7
     - 1.11
   * - 5 km
     - 528
     - 14.85
     - 4.77
     - 0.87
     - 47.4
     - 0.91

All rank counts are in ``docs/user_guide/scaling/nov2026/compare_published.csv``
and the full summaries (with the phase times) in ``scaling_<N>km.csv`` there.

* **Set-up** (model initialisation, not in the step times) takes about 150,
  240 and 680 s for the 10, 8 and 5 km meshes at every rank count: it is the
  serial mesh build and partition on rank 0. The partitioner (ParMETIS by
  default) can be changed with ``PETSC_OPTIONS="-petscpartitioner_type
  ptscotch"`` (:ref:`running_partitioner`); the partitioning itself is only a
  small part of the set-up.

**Cost of the processes and options** (10 km mesh, median step against the
same model without them, 48, 96 and 192 ranks):

.. figure:: ../images/scaling_features_nov2026.png
   :width: 100%
   :align: center
   :alt: Step time of each feature relative to the model without it.

   Step time of each feature variant divided by the step time of the model
   without it, at 48, 96 and 192 ranks (10 km mesh). ``fast`` is
   ``domain: reuseflow`` with ``marineSolver: linear``.

.. list-table::
   :header-rows: 1
   :widths: 16 14 14 14 42

   * - Variant
     - 48 ranks
     - 96 ranks
     - 192 ranks
     - Phases that grow most (s a step at 192 ranks)
   * - default
     - 21.06 s
     - 11.01 s
     - 6.86 s
     -
   * - dual lithology
     - 1.25x
     - 1.08x
     - 1.00x
     - sediment routing +0.16
   * - provenance (4 classes)
     - 2.08x
     - 1.91x
     - 1.57x
     - marine +3.33, sediment routing +0.72
   * - gravity currents
     - 1.19x
     - 1.13x
     - 1.12x
     - marine +0.43, sediment routing +0.19
   * - carbonates
     - 3.10x
     - 2.82x
     - 2.18x
     - marine +4.90, carbonate production +2.23, sediment routing +0.72
   * - carbonates + waves
     - 3.32x
     - 2.91x
     - 2.31x
     - marine +5.08, carbonate production +2.25, sediment routing +0.75
   * - groundwater
     - 1.44x
     - 1.36x
     - 1.25x
     - groundwater +2.11
   * - soil
     - 5.11x
     - 4.44x
     - 3.45x
     - soil-aware incision +16.23, marine +0.52
   * - reuseflow
     - 0.97x
     - 0.96x
     - 0.91x
     -
   * - fast (reuseflow + linear marine)
     - 0.70x
     - 0.64x
     - 0.66x
     -

The features that route lithology or provenance columns (provenance,
carbonates, waves) cost most and their marine stage carries most of it; their
relative cost falls with the rank count because those column solves scale
better than the default model's fixed parts. The soil model's cost is its
soil-aware incision (a Newton solve of about 18 iterations a step, each a
coupled elevation/sediment-flux solve); its creep takes 0.2 s a step
(:ref:`solvers`).


.. _hpc_scaling_reproduce:

Reproducing
-----------

**Running the campaign on Gadi.** The harness is in ``scripts/scaling/``
(details in its ``README.md``). Install the goSPL version to measure in a
virtual environment of its own (:ref:`installHPC.branch`), put the inputs of
the sweeps (``scripts/scaling/inputs/input_10km.yml``, ``input_8km.yml``,
``input_5km.yml``, whose paths are relative to their folder) and the mesh folders ``vars_10/``, ``vars_8/``,
``vars_5/`` in one folder, then:

.. code-block:: bash

    cd /scratch/do20/$USER/new_scaling
    cp ~/gospl-src/scripts/scaling/inputs/input_*km.yml .
    python3 ~/gospl-src/scripts/scaling/make_feature_maps.py vars_*/mesh.npz

    export GOSPL_VENV=$HOME/gospl-venv/bin/activate
    C=~/gospl-src/scripts/scaling/campaign.sh
    DRYRUN=1 $C                                       # print the qsub lines
    RESOLUTIONS=10km PARTS=scaling RANKS_10KM=48 $C   # one test job first
    $C                                                # submit the campaign

Run the single 48-rank job first and check that it wrote
``scaling_10km_default/scaling_p0048.json`` and that its log ends with
``[gadi_scaling] done``: an environment problem (a package the job cannot
import, see :ref:`installHPC.branch`) then costs one job, not the 54 of the
campaign.

``make_feature_maps.py`` writes ``features.npz`` next to each mesh (provenance
classes, sea-surface temperature and pelagic carbonate rain from the node
coordinates) for the feature variants. The dry run prints every ``qsub``
command: check the project (``-P do20``; ``SCALING_PROJECT`` changes it, not ``PROJECT``, which Gadi sets to your default project), the path of
``run_scaling.py`` (``DRIVER=``) and the inputs. ``campaign.sh`` submits two
parts, each a set of jobs that can run at the same time (every job writes to
its own folder and asks for the whole memory of its nodes):

- ``PARTS=scaling``: the three meshes at the rank counts of the tables above
  (``RESOLUTIONS`` selects meshes, ``VARIANTS`` adds options such as
  ``reuseflow`` or ``fast``);
- ``PARTS=features``: the 10 km mesh at 48, 96 and 192 ranks with dual
  lithology, provenance, gravity currents, carbonates, waves, groundwater,
  soil, ``reuseflow`` and ``fast`` (``FEATURES``, ``FEATURE_RANKS``).

Each run does 6 steps; the first sets up the solvers and is left out of the
median step time. When the jobs have finished:

.. code-block:: bash

    S=~/gospl-src/scripts/scaling
    for d in scaling_10km_default scaling_8km_default scaling_5km_default; do
        python $S/analyze_scaling.py $d -o $d/summary
    done
    python $S/compare_published.py scaling_10km_default --res 10 --old-steps 3 --png compare_10km.png
    python $S/feature_cost.py . --res 10km --md feature_cost.md --png feature_cost.png

``analyze_scaling.py`` gives the speedup and efficiency on the median step
(``--metric run`` for the whole timed run), with the memory of rank 0 and of
the other ranks; ``compare_published.py`` compares the first steps of a sweep
with a reference sweep (``docs/user_guide/scaling/scaling_<N>km.csv``);
``feature_cost.py`` gives the cost of each feature against the same model
without it.

**Updating this page.** The sweep summaries of this page and their figure
scripts live in ``docs/user_guide/scaling/nov2026/``. The speed-up figure
comes from::

    python docs/user_guide/scaling/make_scaling_figure.py \
        --csv-dir docs/user_guide/scaling/nov2026 \
        --out docs/images/scaling_hpc_nov2026.png --no-phases --speedup-only

and the per-phase figure (``scaling_phases_nov2026.png``) from
``python docs/user_guide/scaling/nov2026/make_figures.py``. The scripts read
every ``scaling_<N>km.csv`` in the folder, so a new resolution is picked up
by dropping its CSV in and re-running. To run a sweep
and produce a CSV, see ``scripts/scaling/README.md`` (the ``submit_sweep.sh`` →
``analyze_scaling.py`` → ``plot_scaling.py`` workflow).
