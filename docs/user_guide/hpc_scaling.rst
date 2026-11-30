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

.. figure:: ../_static/run_view10km.jpg
   :width: 100%
   :align: center
   :alt: goSPL model output on the 10 km global mesh used for the scaling tests.

   Example goSPL output on the 10 km global mesh (5.9 M nodes) used for the
   scaling benchmarks below — the full landscape-evolution workload (drainage,
   erosion/deposition, sediment routing) that each timed step solves.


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
  (the 10 km mesh needs ~6.6 GB on the heaviest rank and cannot start below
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
   meshes above, with the code of November 2026 (median step time; sweeps of
   :ref:`hpc_scaling_nov2026`, whose table gives the parallel efficiency).
   Markers are measured points; dashed lines are the ideal (each sweep is
   baselined to its own smallest feasible rank count, 16, 24 and 96 for the
   10, 8 and 5 km meshes, so the three curves have different ideal
   references). The figure for the published sweeps, with their efficiency,
   is ``docs/images/scaling_hpc.png``.

At the largest rank counts the speed-up is 10.3 at 288 ranks for the 10 km
mesh (efficiency 0.57), 12.7 at 384 for the 8 km mesh (0.79) and 4.8 at 528
against 96 for the 5 km mesh (0.87). The efficiency is lower than in the
published sweeps at the largest counts because every phase got faster except
two fixed costs, the depression filling and the global flexure (see *Where the
time goes*); the time per step is 2.5 to 3.7 times shorter at every rank count.

The tables below are the **published sweeps** (before November 2026, wall time
of a 3-step run with the set-up step); the re-measured values are in
:ref:`hpc_scaling_nov2026`.

**10 km mesh (5.9 M nodes), baseline = 16 ranks:**

.. list-table::
   :header-rows: 1
   :widths: 12 16 14 16 20

   * - Ranks
     - Wall (s)
     - Speedup
     - Efficiency
     - RSS / rank (GB)
   * - 16
     - 521.3
     - 1.00
     - 1.00
     - 6.6
   * - 24
     - 385.6
     - 1.35
     - 0.90
     - 6.6
   * - 48
     - 187.9
     - 2.77
     - 0.92
     - 6.6
   * - 96
     - 98.6
     - 5.29
     - 0.88
     - 6.6
   * - 144
     - 69.9
     - 7.46
     - 0.83
     - 6.7
   * - 192
     - 54.9
     - 9.49
     - 0.79
     - 6.6
   * - 240
     - 46.9
     - 11.11
     - 0.74
     - 6.6
   * - 288
     - 44.4
     - 11.73
     - 0.65
     - 6.6

**8 km mesh (9.2 M nodes), baseline = 24 ranks:**

.. list-table::
   :header-rows: 1
   :widths: 12 16 14 16 20

   * - Ranks
     - Wall (s)
     - Speedup
     - Efficiency
     - RSS / rank (GB)
   * - 24
     - 800.7
     - 1.00
     - 1.00
     - 9.9
   * - 48
     - 366.4
     - 2.19
     - 1.09
     - 9.7
   * - 96
     - 194.7
     - 4.11
     - 1.03
     - 9.8
   * - 144
     - 150.0
     - 5.34
     - 0.89
     - 9.8
   * - 192
     - 116.3
     - 6.89
     - 0.86
     - 9.8
   * - 240
     - 96.0
     - 8.34
     - 0.83
     - 9.8
   * - 288
     - 71.4
     - 11.22
     - 0.93
     - 9.8
   * - 336
     - 69.4
     - 11.54
     - 0.82
     - 10.0
   * - 384
     - 67.7
     - 11.82
     - 0.74
     - 10.0

**5 km mesh (23.7 M nodes), baseline = 96 ranks:**

.. list-table::
   :header-rows: 1
   :widths: 12 16 14 16 20

   * - Ranks
     - Wall (s)
     - Speedup
     - Efficiency
     - RSS / rank (GB)
   * - 96
     - 766.6
     - 1.00
     - 1.00
     - 24.2
   * - 144
     - 432.5
     - 1.77
     - 1.18
     - 24.3
   * - 192
     - 336.0
     - 2.28
     - 1.14
     - 24.4
   * - 240
     - 292.2
     - 2.62
     - 1.05
     - 24.4
   * - 288
     - 241.9
     - 3.17
     - 1.06
     - 24.3
   * - 336
     - 213.6
     - 3.59
     - 1.03
     - 24.3
   * - 384
     - 192.3
     - 3.99
     - 1.00
     - 24.3
   * - 432
     - 184.0
     - 4.17
     - 0.93
     - 24.3
   * - 480
     - 173.8
     - 4.41
     - 0.88
     - 24.3
   * - 528
     - 157.3
     - 4.87
     - 0.89
     - 24.2


Reading the results
-------------------

These remarks are on the published sweeps (the tables above); what changed with
the November 2026 code is in *Where the time goes* and
:ref:`hpc_scaling_nov2026`.

* **Near-ideal to ~100 ranks.** Efficiency holds around 0.88–0.92 out to 96
  ranks (a 5.3× speedup), i.e. the compute-heavy phases — sediment routing
  (``sed``), marine deposition (``sea``), flow accumulation, erosion — all
  parallelise well and are perfectly load-balanced (per-phase imbalance ≈ 1.00).
* **Gentle decline beyond that, by Amdahl's law.** Efficiency eases to 0.74 at
  240 ranks and 0.65 at 288. This is **not** a load-balance problem; it is the
  growing weight of the small *serial* sections as the parallel work shrinks:

  - **flexure** (global spherical-harmonic solve, ``pyshtools``) is a flat
    ~4 s floor at every rank count — genuinely serial;
  - **pit filling** parallelises *partway* (the local priority-flood fill scales
    — 10 km: ~16 → ~8 s) then flattens toward the floor set by its serial,
    rank-0 spillover-graph master solve (whose cost tracks the partition
    *perimeter* and so creeps up slightly with rank count).

  Together these set the practical ceiling (see *Where the time goes* below).
* **Each mesh has a useful core ceiling that rises with size.** For 10 km the
  practical sweet spot is ≈ 240 ranks (11.1× at 74 %); past 288 it's just serial
  floors. The 8 km mesh **plateaus by ~288–384**: 288 → 336 → 384 gains only
  ~5 % wall-clock in total (71.4 → 69.4 → 67.7 s) while efficiency falls
  0.93 → 0.82 → 0.74, so ~288 cores is its practical limit. The 5 km mesh, with
  far more parallel work, keeps paying off much further — **still improving at
  528 ranks** (4.87× speedup), though efficiency eases from ~1.0 (≤ 384) to
  ~0.89 (528). The larger the mesh, the more cores it can use before the serial
  floors (flexure, pit-graph) dominate.
* **Memory is the lower bound, not a per-rank growth.** Peak RSS on the heaviest
  rank stays flat with rank count — ~6.6 GB (10 km) / ~9.9 GB (8 km) /
  ~24 GB (5 km) — because the dominant arrays are replicated, mesh-sized
  (``mpoints``) globals that do not decompose. That flat floor is what sets the
  *smallest* feasible rank count, which rises with mesh size: 16 ranks at 10 km,
  24 at 8 km, **96 at 5 km**. At 5 km the peak is concentrated on **rank 0**
  (which holds the serial pit-spillover graph): the *max*-rank RSS is ~24 GB
  while the per-rank *average* (``rss_sum`` / ranks) is only ~3 GB, so the run
  still fits on standard nodes even though the headline number looks large.
  (A 48-rank 5 km run — everything on a single 192 GB node — is **OOM-killed**
  on rank 0 (``SIGKILL``); PBS recorded ~180 GB, which undercounts the transient
  peak that tripped the node limit — the sampled figure lags the actual peak, and
  a "192 GB" node leaves only ~185 GB to the job after OS overhead. Spread over
  two nodes, 96 ranks fits — which is why 96 is the smallest feasible 5 km count.)

  *Update (November 2026, after these measurements):* several of those
  replicated arrays are gone. Only rank 0 now reads the input mesh; every rank
  receives its own vertices through the mesh distribution instead of loading
  the whole file and building a whole-mesh search tree; the forcing maps
  (rain, evaporation, erodibility factor, ice geometry) and the
  plate-interpolation tables are kept for the local partition only. This
  removes roughly 100 B per **mesh** node from every rank's setup peak and
  ~30 B per mesh node held for the whole run, which matters most at high rank
  counts where each rank's own share is small (measured on a 2M-node mesh at
  16 ranks: non-root setup peak 1331 → 1120 MB). Rank 0 still builds the
  serial mesh structure (about 1.8 kB per mesh node) and the pit-spillover
  graph, so it remains the heaviest rank. The sweeps were re-measured with the
  November 2026 code: :ref:`hpc_scaling_nov2026`.
* **The 8 km and 5 km meshes scale superlinearly** at intermediate rank counts
  (8 km: efficiency 1.09 at 48, 1.03 at 96; 5 km: 1.18 at 144, 1.14 at 192 —
  *above* the ideal line). This is genuine, not a measurement artefact: at the
  baseline the per-rank working set is large and spills cache / saturates memory
  bandwidth, so the baseline is *slow*; adding ranks shrinks each rank's slice
  until it fits, and per-core throughput rises. The effect fades once the slices
  are cache-resident, after which the usual Amdahl decline takes over (8 km:
  0.89 → 0.83 to 240; 10 km, with its small per-rank slice already cache-resident
  at the 16-rank baseline, shows no super-linearity and declines from the start).
  We report efficiency **uncapped** — super-linear points are shown as measured,
  not clipped to 1.0.

.. note::

   Efficiency is reported relative to each mesh's smallest feasible run
   (:math:`p_0` = 16 ranks at 10 km, 24 at 8 km, 96 at 5 km), **not** a single
   core. We
   deliberately do not extrapolate a virtual 1-core time to inflate the speedup.
   One consequence: because the baseline itself is memory-bandwidth bound,
   efficiency can legitimately exceed 1.0 at intermediate rank counts (see the
   8 km mesh) — a real super-linear effect we leave un-clipped rather than hide.


Where the time goes
-------------------

Splitting the wall-clock by phase shows *why* the curves bend, and it's the
honest way to see what scales and what doesn't. The figure is for the code of
November 2026 (the sweeps of :ref:`hpc_scaling_nov2026`).

.. figure:: ../images/scaling_phases_nov2026.png
   :width: 100%
   :align: center
   :alt: Per-phase wall time per step vs MPI ranks for each global mesh.

   Wall time per step of the main model phases versus rank count, one panel
   per mesh (log–log; the dashed line is the ideal :math:`\propto 1/p`), for
   the November 2026 code: each phase's total over the 6-step run, mean over
   the ranks, divided by the number of steps (set-up step included). Only
   top-level phases are shown (the ``flow_*`` sub-phases nest inside *flow
   accumulation*), with *flexure* and *pit filling* broken out. The same
   figure for the published sweeps is ``docs/images/scaling_phases.png``
   (``docs/user_guide/scaling/make_scaling_figure.py``).

* **The compute phases scale well and are much cheaper than in the published
  sweeps.** Marine deposition, sediment routing, flow accumulation, river
  incision (SPL) and hillslope diffusion track the :math:`1/p` ideal: the
  marine stage takes 27.7 s a step at 16 ranks and 1.9 s at 288 on the 10 km
  mesh, and 31.7 s at 96 ranks and 5.4 s at 528 on the 5 km mesh (in the
  published sweeps it flattened at high rank counts: its depression fill ran
  on one processor until November 2026). Sediment routing, flow
  accumulation and incision are five to ten times cheaper than in the
  published sweeps at every rank count.
* **Pit filling is now the largest fixed cost.** The depression filling of
  the flow routing hardly decreases with the rank count (10 km: 1.9 s a step
  at 16 ranks, 1.5 s at 288; 5 km: 5.1 s at 96 and at 528): the local
  priority-flood fill is parallel, but its rank-0 spill-over graph solve
  grows with the partition perimeter (5 km: 0.5 s at 96 ranks, 1.0 s at 528).
* **Flexure is the other floor.** The global spherical-harmonic load solve
  does not decompose: 1.1 to 1.2 s a step on the 10 km mesh, 1.5 to 1.7 s on
  the 8 km mesh and 3.5 to 4.4 s on the 5 km mesh, at every rank count.
* **Together they take about half of a step at the largest counts** (5 km at
  528 ranks: 5.1 and 3.5 s of a 14.9 s median step; 10 km at 288: 1.5 and
  1.2 s of 5.4 s). This is why the efficiency at the largest counts is lower
  than in the published sweeps although every phase is faster, and it makes
  these two phases the next optimisation targets.

.. _hpc_scaling_nov2026:

Re-measured with the November 2026 code
---------------------------------------

The three sweeps were run again on Gadi on 30 November 2026 (branch
``feat/gravity-carbonates-karst``, the same inputs, meshes, node type and rank
counts as above), with the campaign of :ref:`hpc_scaling_reproduce`. Each run
does 6 steps; the tables below give the **median step** (the first step, which
sets up the solvers, is left out) and, to compare with the published sweeps,
which timed their first 3 steps with the set-up step included, the wall time
of the new code's first 3 steps.

.. figure:: ../images/scaling_nov2026.png
   :width: 100%
   :align: center
   :alt: Wall time against MPI ranks, published sweeps and November 2026 code.

   Wall time against the number of MPI ranks for the three global meshes:
   first 3 steps of the published sweep (grey, dashed) and of the November
   2026 code (blue), and the median step of the new code (orange) with the
   ideal :math:`1/p` line from its smallest run (dotted). Data and script:
   ``docs/user_guide/scaling/nov2026/``.

.. list-table:: Median step (s), speed-up and efficiency on it, first 3 steps
   against the published sweep, and memory of the largest non-root rank
   :header-rows: 1
   :widths: 10 8 13 10 10 17 14 14

   * - Mesh
     - Ranks
     - Median step (s)
     - Speed-up
     - Efficiency
     - First 3 steps: published / new (s)
     - Faster than published
     - Other ranks' memory (GB)
   * - 10 km
     - 16
     - 55.65
     - 1.00
     - 1.00
     - 521.3 / 161.4
     - 3.2x
     - 2.63
   * - 10 km
     - 48
     - 21.06
     - 2.64
     - 0.88
     - 187.9 / 65.9
     - 2.9x
     - 1.33
   * - 10 km
     - 96
     - 11.01
     - 5.06
     - 0.84
     - 98.6 / 35.1
     - 2.8x
     - 0.98
   * - 10 km
     - 192
     - 6.86
     - 8.11
     - 0.68
     - 54.9 / 22.1
     - 2.5x
     - 0.76
   * - 10 km
     - 288
     - 5.41
     - 10.29
     - 0.57
     - 44.4 / 17.8
     - 2.5x
     - 0.64
   * - 8 km
     - 24
     - 87.95
     - 1.00
     - 1.00
     - 800.7 / 265.9
     - 3.0x
     - 2.71
   * - 8 km
     - 96
     - 22.10
     - 3.98
     - 0.99
     - 194.7 / 68.5
     - 2.8x
     - 1.20
   * - 8 km
     - 192
     - 10.47
     - 8.40
     - 1.05
     - 116.3 / 34.3
     - 3.4x
     - 0.90
   * - 8 km
     - 384
     - 6.94
     - 12.66
     - 0.79
     - 67.7 / 23.1
     - 2.9x
     - 0.69
   * - 5 km
     - 96
     - 70.84
     - 1.00
     - 1.00
     - 766.6 / 215.5
     - 3.6x
     - 2.19
   * - 5 km
     - 192
     - 31.60
     - 2.24
     - 1.12
     - 336.0 / 96.6
     - 3.5x
     - 1.40
   * - 5 km
     - 288
     - 24.25
     - 2.92
     - 0.97
     - 241.9 / 74.7
     - 3.2x
     - 1.11
   * - 5 km
     - 528
     - 14.85
     - 4.77
     - 0.87
     - 157.3 / 47.4
     - 3.3x
     - 0.91

All rank counts are in ``docs/user_guide/scaling/nov2026/compare_published.csv``
and the full summaries (with the phase times) in ``scaling_<N>km.csv`` there.

* **Every run is 2.5 to 3.7 times faster than the published one**, at every
  rank count. The gains come from the solvers rewritten in November 2026:
  routing systems solved in drainage order, the one-pass marine cascade and
  continental sediment routing, the matrix-free Picard marine diffusion, the
  owned-copy ``localToGlobal`` and, at high rank counts, the depression fill of
  the marine routing surface done in parallel instead of on rank 0 (on the
  5 km mesh it took 10 s a step at any rank count: removing it alone brought
  the step at 528 ranks from 25.4 to 14.9 s, :ref:`solvers`).
* **The efficiency is lower at the largest counts** (10 km: 0.57 at 288 ranks
  against 0.65 published) because the parallel work has shrunk more than the
  parts that do not decompose: per step on the slowest rank, at 288 ranks on
  the 10 km mesh, the marine stage takes 1.9 s, the depression filling of the
  flow routing 1.5 s, the continental sediment routing 1.4 s and the global
  flexure 1.2 s; on the 5 km mesh at 528 ranks, 5.4, 5.1 (of which 1.0 s for
  the rank-0 spill-over graph), 3.3 and 3.6 s (averaged over the 6 steps, set-up
  step included). The depression filling and the flexure are the next floors.
  The 8 km mesh keeps the superlinear range seen before (efficiency 0.99 to
  1.14 between 48 and 240 ranks), and the 5 km mesh reaches a speed-up of 4.8
  at 528 ranks against 96 (efficiency 0.87; 4.9 in the published sweep).
* **Memory.** Rank 0 is unchanged (6.4, 9.7 and 23.3 GB for the 10, 8 and
  5 km meshes, the serial mesh build); the other ranks now shrink with the rank
  count (10 km: 2.6 GB at 16 ranks, 0.64 GB at 288; 5 km: 2.2 GB at 96 ranks,
  0.91 GB at 528), since no whole-mesh array is kept on every rank.
* **Set-up** (model initialisation, not in the step times) takes about 150,
  240 and 680 s for the 10, 8 and 5 km meshes at every rank count: it is the
  serial mesh build and partition on rank 0.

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
coupled elevation/sediment-flux solve); its creep, which took most of the step
before November 2026 and failed from the third step at 48 to 192 ranks, now
takes 0.2 s a step (:ref:`solvers`).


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
    cp ~/gospl-nov26-src/scripts/scaling/inputs/input_*km.yml .
    python3 ~/gospl-nov26-src/scripts/scaling/make_feature_maps.py vars_*/mesh.npz

    export GOSPL_VENV=$HOME/gospl-nov26/bin/activate
    C=~/gospl-nov26-src/scripts/scaling/campaign.sh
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

    S=~/gospl-nov26-src/scripts/scaling
    for d in scaling_10km_default scaling_8km_default scaling_5km_default; do
        python $S/analyze_scaling.py $d -o $d/summary
    done
    python $S/compare_published.py scaling_10km_default --res 10 --old-steps 3 --png compare_10km.png
    python $S/feature_cost.py . --res 10km --md feature_cost.md --png feature_cost.png

``analyze_scaling.py`` gives the speedup and efficiency on the median step
(``--metric run`` for the whole timed run, the metric of the tables above),
with the memory of rank 0 and of the other ranks; ``compare_published.py``
compares a sweep with the one published here; ``feature_cost.py`` gives the
cost of each feature against the same model without it.

**Updating this page.** The summary CSVs and the figure script live in ``docs/user_guide/scaling/``.
To regenerate both figures (``scaling_hpc.png`` and ``scaling_phases.png``)
after adding or updating a sweep CSV (``scaling_<N>km.csv``)::

    python docs/user_guide/scaling/make_scaling_figure.py

The script auto-discovers every ``scaling_<N>km.csv`` in that folder, so a new
resolution is picked up by dropping its CSV in and re-running. To run a sweep
and produce a CSV, see ``scripts/scaling/README.md`` (the ``submit_sweep.sh`` →
``analyze_scaling.py`` → ``plot_scaling.py`` workflow).
