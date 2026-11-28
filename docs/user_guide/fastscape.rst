.. _fastscape_compare:

==========================================
Speed compared with FastScape
==========================================

FastScape (`fastscapelib-fortran <https://github.com/fastscape-lem/fastscapelib-fortran>`_)
is a widely used landscape evolution model built for speed. This page compares
the time goSPL and FastScape take per step on the same problems, so that you
can judge what goSPL costs and what it buys. It compares cost only, not the
landscapes the two codes produce.

.. contents:: On this page
   :local:
   :depth: 1


How it was measured
-------------------

- **Problems**: a 100 x 100 km domain of 100,489 and 501,264 nodes (a regular
  grid for FastScape, a mesh with the same nodes for goSPL), a dissected
  landscape for the continental scenarios and a margin with a shelf for the
  marine ones; uplift 1 mm/yr, stream power law ``K`` 2e-5, ``m`` 0.5,
  ``n`` 1, linear hillslope diffusion.
- **Scenarios**, the same options switched on in both codes: single flow
  direction (``base``), multiple flow directions (``MFD``), erosion with
  deposition (``G`` = 1), flexure, marine deposition, all of these together,
  and two lithologies (``dual``).
- **Time**: the median wall time of a step over 21 steps of 1 kyr, the first
  step not counted. Set-up, input reading and output writing are not included,
  for either code: read the values as time per computed step.
- **Codes and machine**: goSPL of November 2026 (with the one-pass cascades and
  the drainage-order solver), default settings; fastscapelib-fortran 2.8.4
  called directly with the options of each scenario, on one core (it is
  serial); goSPL on 4 MPI ranks. Apple M4 Max laptop. Repeated runs agree
  within 1 to 3 %.


Results
-------

.. figure:: ../_static/cost/fastscape_comparison.png
   :width: 100 %
   :align: center

   Time per step of FastScape (one core) and goSPL (4 MPI ranks), top, and
   goSPL's time as a multiple of FastScape's, bottom.

.. list-table:: Time per step (s) of FastScape (one core) and goSPL (4 ranks), and their ratio
   :header-rows: 1
   :widths: 28 12 12 12 12 12 12

   * - Scenario
     - 100k FastScape
     - 100k goSPL
     - ratio
     - 500k FastScape
     - 500k goSPL
     - ratio
   * - single flow direction
     - 0.028
     - 0.030
     - 1.1
     - 0.152
     - 0.227
     - 1.5
   * - multiple flow directions
     - 0.029
     - 0.055
     - 1.9
     - 0.156
     - 0.424
     - 2.7
   * - erosion with deposition
     - 0.053
     - 0.123
     - 2.3
     - 0.314
     - 0.870
     - 2.8
   * - flexure
     - 0.039
     - 0.039
     - 1.0
     - 0.199
     - 0.264
     - 1.3
   * - marine deposition
     - 0.052
     - 0.204
     - 3.9
     - 0.275
     - 1.278
     - 4.7
   * - all of these
     - 0.088
     - 0.350
     - 4.0
     - 0.476
     - 2.189
     - 4.6
   * - two lithologies
     - 0.052
     - 0.238
     - 4.6
     - 0.295
     - 1.601
     - 5.4

On 4 ranks goSPL takes 1.0 to 5.4 times FastScape's time on one core: close
to it for single flow direction and flexure, 2 to 3 times for multiple flow
directions and erosion with deposition, 3.9 to 5.4 times for marine
deposition and two lithologies. With ``marineSolver: linear`` and ``domain: reuseflow``
(see :ref:`option_cost`) the range is 1.0 to 3.6 times. goSPL is not faster
than FastScape per core in any scenario. Memory: FastScape needs about 0.1 to
0.9 GB, goSPL on 4 ranks 0.8 to 0.9 GB per rank at 100,000 nodes and 1.4 to
3.4 GB at 500,000, of which about 0.55 GB per rank is the fixed cost of loading
PETSc, MPI and the Python libraries.


Why the codes differ
--------------------

The two codes solve related problems with different methods, and the
FastScape timings are not those of a poorly configured run: for the problems
it solves, its algorithms are close to optimal.

- **FastScape** works on a regular grid, on one core. Its flow routing and
  stream power law are single passes along the drainage order (Braun and
  Willett, 2013), closed depressions are linked through their sills
  (Cordonnier et al., 2019), hillslope and marine diffusion are solved with
  alternating-direction tridiagonal solves and flexure with fast Fourier
  transforms. These methods have very little overhead per node.
- **goSPL** works on an unstructured mesh (variable resolution, flat or
  spherical) distributed over MPI ranks with PETSc. It reads neighbours through
  index tables and exchanges values between ranks, solves sparse linear systems
  where a regular grid allows a direct sweep, keeps the volume, spill point and
  filling of every depression, routes marine sediment on a smoothed seafloor
  before a non-linear diffusion, and records the stratigraphy with porosity
  and compaction.
- **The marine and two-lithology scenarios are not a like-for-like speed
  comparison**: FastScape's marine and lake models are simpler by
  construction (shelf filling and a linear two-fraction diffusion; lakes
  filled in proportion to their depth within the routing pass), so the 9 to
  13.5 times on one core compare a simpler model with a more detailed one. The
  single-flow, multiple-flow and flexure scenarios are the closest to
  like-for-like.

goSPL is built for what a regular serial grid cannot do: global spherical and
variable-resolution meshes, millions of nodes on many ranks, and processes that
FastScape does not include (lake volumes and deltas, stratigraphy with
compaction, groundwater, ice, carbonates, gravity currents). FastScape is the
faster tool for regional problems on a regular grid that fit its processes.

The full analysis (1, 4 and 8 ranks, memory, run-to-run variance, the options
``reuseflow`` and ``marineRouteEvery`` with their accuracy, the scripts and raw
logs) is kept with the source in ``docs/dev/FASTSCAPE_COMPARISON.md`` and
``docs/dev/fastscape/``.
