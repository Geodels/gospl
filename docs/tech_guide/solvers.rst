.. _solvers:

==================================
Solvers: defaults and alternatives
==================================

Each process of goSPL is solved with a PETSc solver chosen for robustness and
speed on the meshes goSPL is used with. This page lists, for every process,
the default solver, the alternatives that have been **tested**, and how to
select them for a run. The cost of the processes is on
:ref:`the cost page <option_cost>`.

.. contents:: On this page
   :local:
   :depth: 1


How to change a solver
----------------------

Two routes, depending on the process:

- **Input keys** for the solvers that have a choice in the YAML input (the
  soil, the non-linear stream power law, the marine diffusion): set them in
  the block of the process, for example ``diffusion: marineSolver: ts``.
- **PETSc options** for everything else. Every solver has its own options
  *prefix* (listed below); any PETSc option given with that prefix replaces
  the default for that solver only. Pass them in the ``PETSC_OPTIONS``
  environment variable (it reaches every MPI rank):

  .. code:: bash

      export PETSC_OPTIONS="-gw_solute_ksp_type preonly -gw_solute_pc_type lu \
          -gw_solute_pc_factor_mat_solver_type mumps"
      mpirun -np 8 gospl -i input.yml

  To check what a solver actually uses, add ``-<prefix>ksp_view`` (or
  ``-<prefix>snes_view``, ``-<prefix>ts_view``); ``-<prefix>ksp_converged_reason``
  prints the outcome of every solve. Some solvers (MUMPS, hypre) are external
  PETSc packages: goSPL uses them when PETSc was built with them (the conda,
  pip and Docker builds are) and falls back as noted below otherwise.

Unless stated otherwise, the timings below come from the 200 x 100 km
margin of the goSPL-examples ``mixed_carbonate_clastic`` example (47,672 and
189,497 nodes) on a laptop (Apple M4 Max), November 2026.


Flow accumulation and sediment routing
--------------------------------------

The implicit flow accumulation ``(I - W^T) q = b`` (water, sediment, solutes).

.. list-table::
   :header-rows: 1
   :widths: 22 30 48

   * - Solver
     - Default
     - Alternatives and settings
   * - drainage-order solve (``flowdag_``)
     - ``fgmres`` + a shell preconditioner that inverts each rank's block
       exactly by one pass in drainage order (no factorisation); used first
       for every routing solve and the SPL matrix when no block has a cycle
     - ``GOSPL_FLOW_DAG=0`` switches it off. 500k-node square, one rank,
       s/step: dissected 0.954 (LU rescue) -> 0.823, noisy flat 4.08 -> 1.35;
       routing solves equal to the iterative ones within ``rtol``; 1
       iteration serially, ~1 per partition crossing in parallel.
   * - main routing (``flowacc_``)
     - ``fgmres`` + ``bjacobi`` (ILU), for blocks with a cycle
     - ``GOSPL_FLOW_KSP=richardson`` and ``GOSPL_FLOW_PC`` (environment
       variables) select the Krylov method and preconditioner; ``fgmres`` is
       the default because Richardson diverged partition-dependently on long
       drainage chains.
   * - exact rescue (``flowaccx_``)
     - block-Jacobi with exact LU blocks, used when the main solve fails
       (sticky). Since November 2026 a routing solve whose residual has
       fallen by less than 10 % over 120 iterations is stopped and handed to
       the rescue at once, instead of after the main solve's 5000-iteration
       budget: on long single-file drainage chains (a nearly flat, pre-filled
       surface) ``fgmres`` with ILU stalls, and on a 500,000-node square the
       first discharge solve took 63 s to hours before the rescue, against
       about 1.5 s now.
     - ``GOSPL_FLOW_IDA_EXACT=1`` uses it from the start.
   * - bounded fallback (``flowaccfb_``)
     - ``richardson``, no preconditioner
     - none (last resort).

See :ref:`flow` for the pond and repair rules that surround these solves.


River incision (stream power law)
---------------------------------

.. list-table::
   :header-rows: 1
   :widths: 22 30 48

   * - Process
     - Default
     - Alternatives and settings
   * - linear SPL, no deposition
     - direct accumulation solve (flow solver above)
     -
   * - linear SPL with deposition (``spl: G > 0``, ``spl_ed_``)
     - ``tfqmr`` with a Schur fieldsplit (``gasm`` blocks)
     - the fieldsplit and its blocks through ``spl_ed_`` options
       (``-spl_ed_pc_fieldsplit_type additive``,
       ``-spl_ed_fieldsplit_h_pc_type hypre``).
   * - non-linear SPL (``spl: n != 1``), no deposition
     - SNES ``nrichardson`` with the analytic Jacobian
     -
   * - non-linear SPL with deposition (``spl: n != 1, G > 0``)
     - Newton with the analytic Jacobian (since 2026-11-29,
       ``spl: solver: newton``, `SPL._newtonSPL` as for the soil law): each
       iteration the coupled elevation/sediment-flux fieldsplit solve
       (``nlsplnewton_``, as ``spl_ed_``), backtracking line search,
       converged on the residual (``rtol``, ``atol``), at most
       ``newtonMaxIter`` (50); on failure the SNES pair below
     - ``spl: solver: qn`` (SNES L-BFGS, ``nlspled_``, the default until
       2026-11-29) with ``ngmres`` fallback (``nlspledfb_``), or ``ngmres``.
       On a 370,830-node sphere (``G = 2``, dt 50 kyr, 4 ranks), ``n = 1.5``:
       ``qn`` took 297 to 350 iterations (each with a routing solve) and the
       erosion 15 to 20 s a step, Newton 2 iterations and 0.53 s (step 22 s
       -> 2.8 s), the solutions 1.6 mm apart (the ``qn`` tolerance);
       ``n = 0.8``: Newton 5 to 8 iterations, ``qn`` 463 iterations or no
       convergence in 500. ``GOSPL_NEWTON_COMPARE=1`` solves both every step
       and prints the difference.
   * - soil-aware SPL (``soil:``)
     - Newton with the analytic Jacobian (since 2026-11-29,
       ``soil: solver: newton``): each step one drainage-order solve, or with
       ``G > 0`` the coupled elevation/sediment-flux fieldsplit solve
       (``soilnewton_``, as ``spl_ed_`` but with the lower Schur
       factorisation and a relative tolerance of 1e-7 since 2026-11-30: a
       Newton direction needs no more; 473k-node sphere, G = 2: soil erosion
       -9 % on 4 ranks and -22 % on 12, outer iterations 19-21 -> 17, one
       step from the same state within 1.3 cm, the Newton tolerance; 1e-6 was
       as fast but left 1e-5 m differences between processor counts in the
       Newton result, against 2e-7 m with 1e-7; BiCGStab,
       GMRES, a multiplicative split, ILU on the flux block, inner GMRES on
       the Schur complement and drainage-order block solves were tried and
       gave nothing or less; relative tolerances of 1e-4 and 1e-3 moved the
       result by metres); backtracking line search, and when
       it fails the same iteration with the erodibility frozen (a Picard
       step: bare-bedrock cells start on the clip of the soil thickness,
       where the Newton derivative is one-sided); converged
       on the residual 2-norm (``rtol``, ``atol``), or a stagnated iterate
       within the fallback's ``max(100 rtol, 1e-4)``; at most
       ``newtonMaxIter`` (50) iterations. On failure Newton is repeated in
       2, then 4, 8, 16 sub-steps of the step (since 2026-11-29: the SNES
       pair below, tried first until then, never rescued a step in the
       10 km global runs and took up to 200 iterations before the
       sub-steps; 3 of 10 steps at 96 ranks), and the SNES pair over the
       full step is the last resort before the step is discarded
     - ``soil: solver: ngmres`` (SNES ``ngmres`` over ``nrichardson`` steps,
       ``soilspl_``, the default from 2026-11-25 to 11-29) with ``qn``
       fallback (``soilsplfb_``, rtol x 100), or ``qn`` (the default until
       2026-11-25). Without a Jacobian neither handles the soil/bedrock
       erodibility switch: on a 370,830-node sphere (``G = 2``, dt 50 kyr,
       4 ranks) ``ngmres`` stalled at 500 iterations every step, each with a
       routing solve, and ``qn`` finished with sub-steps: up to 350 s a step
       against 6 s for Newton (about 15 iterations); on the 228,573-node
       ``soil_generation`` margin Newton takes 4 to 5 iterations (the same
       wall time as ``ngmres``). Both solve the same residual: from the same
       state the solutions differ by 1 mm, the ``ngmres`` tolerance
       (``GOSPL_NEWTON_COMPARE=1`` checks it at every step;
       ``GOSPL_NEWTON_TRACE=1`` prints the Newton iterations).


Hillslope and soil diffusion
----------------------------

.. list-table::
   :header-rows: 1
   :widths: 22 30 48

   * - Process
     - Default
     - Alternatives and settings
   * - linear hillslope (``hilllin_``)
     - KSP Richardson + ``bjacobi``, operator cached and rebuilt when the
       coastline moves
     - ``hilllin_`` options.
   * - non-linear hillslope (``hillnl_``)
     - SNES ``qn``
     - bare ``ngmres`` aborted on fine meshes; ``hillnl_`` options.
   * - soil diffusion (creep)
     - ``soil: creepSolver: picard`` (since 2026-11-29): lagged-diffusivity
       backward Euler, sub-steps so that each moves the surface by at most
       ``creepDz`` (0.2) times ``decayDepth`` (from the explicit creep
       change at the start of the step) and has a diffusion number of at
       most ``creepDiff`` (0.25), at most ``creepSub`` (200), one linear
       solve each (``creepIts``), matrix-free Jacobi sweeps with an error
       bound when diagonally dominant enough, else Richardson + ``bjacobi``
       (``soilpicard_``); a failed solve keeps the step-start surface and
       is reported in the run summary
     - ``creepSolver: ts``: TS ``rosw`` (Rosenbrock), each stage solved
       with GMRES + hypre BoomerAMG (``gasm`` without hypre), atol 1e-3 m
       (the default until 2026-11-29); it switches to ``picard`` for the
       rest of the run if it gives up. soil_generation example (228,573
       nodes, 4 ranks, 5 steps): ``picard`` 0.75 to 1.1 % rms of the creep
       off a tight reference (``rosw`` at atol 1e-6) in 0.4 to 0.7 s a
       step, ``rosw`` 0.86 to 1.24 % in 1.2 to 1.4 s; ``picard`` with the
       diffusion-number bound alone (one sub-step) 32 to 39 %; more Picard
       iterations do not help (first-order time error). 10 km sphere
       (5.9M nodes, 6 ranks, 50 kyr steps, first three steps): ``picard``
       13 to 29 sub-steps, 1.9 to 2.6 % rms (largest cell error 0.4 to
       1.4 m) in 3.0 to 6.4 s a step; ``rosw`` 4.6 and 6.0 % (1.3 and 2.0 m)
       in 16 and 42 s for the first two steps, and it gave up in the third
       after 1289 s, as on Gadi; a 1 % change of the diffusivity moves the
       creep by 1.0 to 1.1 %. ``rosw`` failed
       every step from the third on in the 10 km global soil runs at 48 to
       192 ranks with GASM and with BoomerAMG (stage solves at 1000
       iterations), and so did a backward-Euler Newton fallback (line
       search), most of the step being spent in those failed solves. Do not
       set the ``rosw`` stage solve to ``preonly``: a Rosenbrock scheme
       needs each stage solved. BoomerAMG was also tried
       for the Picard marine diffusion and was slower there (marine
       diffusion 20.8 s against 15.3 s a step, 10 km mesh, 6 ranks).


Marine and lake deposition
--------------------------

.. list-table::
   :header-rows: 1
   :widths: 22 30 48

   * - Process
     - Default
     - Alternatives and settings
   * - marine and lake diffusion (``marpicard_``)
     - ``marineSolver: picard``: lagged-diffusivity backward Euler, at most
       ``picardSub: 20`` sub-steps (``ceil(D / picardDiff)``, ``picardDiff``
       0.1, ``D`` the step's largest diffusion number), ``picardIts: 2``
       Picard iterations, each linear system solved matrix-free by Jacobi
       sweeps when diagonally dominant enough (contraction ``q < 0.5``; stop
       when the error bound ``q/(1-q) max|dx|`` is below 1e-7 m), else
       Richardson + ``bjacobi`` on the assembled matrix
     - ``marineSolver: linear``: one sub-step and one iteration (a single
       linear solve a step), about 3 % rms deposit error from one step on a
       500k margin against 0.25 % with the default. ``marineSolver: ts``:
       adaptive non-linear TS ``rosw`` (the default until
       November 2026). Tested on 189,497 nodes: ``picard`` with 20 sub-steps
       took 68 % of the ``ts`` step and its deposits were within 1.4 % rms of
       ``ts``; with 10 sub-steps 51 % and 9 %; 30 sub-steps and 3 iterations
       114 % and 1.4 %. The error of ``picard`` grows as the cells shrink: on
       finer meshes scale ``picardSub`` by about ``(dx_old/dx_new)^2``. If
       ``ts`` gives up during a run, goSPL switches to ``picard``. ``picard``
       also limits each cell's export to its deposit, which ``ts`` does not.
       Adaptive sub-steps (November 2026), 100k-node margin, one step against
       40 sub-steps: ``picardDiff`` 0.05 (8 sub-steps) 0.08 % rms, 0.1 (4)
       0.15 %, 0.2 (2) 0.25 %, 0.5 (1) 0.71 %; 20 fixed sub-steps 0.02 % at
       about 2.7x the cost of the marine stage; 500k margin (D = 2): 0.1
       0.07 % (20 sub-steps), 0.25 0.25 % (8, the default since 2026-11-28),
       0.5 0.52 % (4), 1 0.91 % (2). ``picardDiff: 0`` restores the fixed
       count. Jacobi vs the assembled KSP (November 2026, same
       margin): Picard solver 0.34 -> 0.18 s a step, deposits within 4e-5 m
       (the KSP's own tolerance), same partition differences.
   * - marine flow-direction smoothing (``marsmooth_``)
     - KSP Richardson + ``bjacobi``, cached
     - ``marsmooth_`` options.
   * - lithology and provenance columns in the marine diffusion,
       Picard solver (default, since 2026-12-10)
     - carried by the face fluxes of each Picard sub-step
       (``_carryColumns``): per column, the implicit upwind system
       :math:`(D_i + O_i) g_i - \sum_n I_{ni} g_n = V_i` (deposit, outflow,
       inflows) solved in drainage order like the flow routing
       (``_solve_KSP`` with ``dag``; the fluxes go downhill, so the system is
       acyclic)
     - ``GOSPL_MARINE_COLFLUX=0`` restores the separate column diffusion
       below. Cost (December 2026, 10 km Earth mesh, 6.1 M nodes, 4 ranks,
       one step with 4 lithologies and coarse clastic, 20 sub-steps): 33 s
       a step against 30 s for the separate diffusion; the whole marine
       diffusion 67 s against 66 s (the system assembled in one CSR pass on
       the owned rows and ordered once per sub-step for all columns; with a
       generic sparse assembly and one ordering per column it was 74 s)
   * - lithology and provenance columns in the marine diffusion, ``ts``
       solver or ``GOSPL_MARINE_COLFLUX=0`` (``provdiff_``)
     - the operator of the bulk diffusion, the same number of backward-Euler
       sub-steps, Richardson + ``bjacobi`` (ILU(0)); since November 2026 all
       columns are iterated together (the same iteration and stopping test,
       the matrix and its factors read once for every column), equal to the
       per-column solves to their tolerance
     - follows ``picardSub``; ``GOSPL_COLUMN_BATCH=0`` solves one column at a
       time with the ``provdiff_`` KSP. A direct solve (MUMPS) was tested and
       was slower (0.5 to 1.4 s a step on a 47,672-node margin).
   * - depression fill of the marine and gravity routing surfaces
     - priority flood + epsilon in parallel (since 2026-11-29): each
       processor floods its own nodes from its sea cells and from the
       current values of its ghost nodes (Fortran ``epsfillpass``), owned
       values are copied to the ghosts, and the passes are repeated from
       the ghosts that changed until no value changes (about one pass per
       partition boundary a filled path crosses)
     - ``GOSPL_MARINE_FILL=serial``: the surface is gathered on one
       processor, filled by ``epsfill`` and scattered back (the method
       until 2026-11-29). Both give the same surface bit for bit (the fill
       rule has one solution whatever the visiting order). The serial fill
       took 10 s a step at any processor count on the 23.7M-node 5 km
       sphere (61 % of the marine stage at 528 processors). Measured on Gadi
       (5 km sphere, 23.7M nodes, 2026-11-29): fill 10.2 -> 0.50 s a step at
       96 processors and 9.8 -> 0.13 s at 528; marine stage 37.2 -> 26.7 s
       and 16.0 -> 5.4 s; step (median) 69.0 -> 58.1 s and 25.4 -> 15.0 s,
       so the 96 -> 528 speed-up of a step went from 2.7 to 3.9 (5.5x the
       processors). On the 5.9M-node 10 km sphere with 6 processors the
       parallel fill takes 0.74 s against 1.45 s.
   * - coupled marine deposition with ``Gmar > 0`` on a sphere
       (``marine_dep_``)
     - fieldsplit (rebuilt each call)
     - ``marine_dep_`` options.


Flexure and orography
---------------------

.. list-table::
   :header-rows: 1
   :widths: 22 30 48

   * - Process
     - Default
     - Alternatives and settings
   * - flat flexure (``flexure: method: fem``, ``flexfem_``)
     - direct LU (serial) / MUMPS (parallel), factorised once
     - an iterative solver for meshes too large to factorise:
       ``-flexfem_ksp_type gmres -flexfem_pc_type gamg``. MUMPS's parallel
       factorisation is not reproducible from one run to the next (about
       4e-9 m of deflection on 3 ranks, November 2026; a run with deposition
       and thresholds can amplify that to metres within a few steps, as it
       amplifies any round-off). For run-to-run reproducibility use
       ``-flexfem_pc_factor_mat_solver_type superlu_dist`` (2e-13 m between
       runs), at about 3x the flexure time and 1.3 GB more per rank on a
       500k-node mesh on 4 ranks: ``flexure: solver: superlu_dist`` selects
       it.
   * - global flexure (``method: global``)
     - spherical-harmonic solution on a regular grid (rank 0)
     -
   * - orographic rain (``oro_``)
     - KSP ``gmres`` + ``bjacobi``, rtol 1e-8, cached operators
     - ``oro_`` options.


Groundwater and geochemistry
----------------------------

.. list-table::
   :header-rows: 1
   :widths: 22 30 48

   * - Process
     - Default
     - Alternatives and settings
   * - water-table head (``gw_``)
     - ``fgmres`` + hypre BoomerAMG
     - AMG is required (block-Jacobi stalls on the head operator).
   * - solute transport (``gw_solute_``)
     - ``fgmres`` + hypre BoomerAMG, rtol 1e-10, warm start; direct
       factorisation (``gw_solutelu_``, MUMPS) as automatic fallback of a
       failed solve, and as the default when PETSc has no hypre
     - the direct solve as primary:
       ``-gw_solute_ksp_type preonly -gw_solute_pc_type lu
       -gw_solute_pc_factor_mat_solver_type mumps`` (the default until
       November 2026). Tested on 189,497 nodes: the iterative solve took
       2.06 / 0.83 / 0.67 s per step at 1 / 4 / 8 ranks against 2.99 / 2.24 /
       2.41 s for MUMPS, with less memory with several ranks and the same
       mass budget (closure ~1e-6). In serial, ask MUMPS rather than PETSc's
       own LU (ten times slower on this operator).


Gravity currents, carbonates, waves and karst
---------------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 22 30 48

   * - Process
     - Default
     - Alternatives and settings
   * - gravity-current routing
     - one pass along the drainage order of the gravity network with all
       columns together (since November 2026): each cell keeps its fraction
       of what arrives, capped at its room, and passes the rest; equal to the
       converged iteration of routing solves
     - ``GOSPL_GRAV_SWEEP=0`` returns to the routing solver of the flow
       accumulation (``flowacc_``, with its exact rescue), one solve per
       column and per room-capping pass (up to 20); used anyway when the
       network has a cycle and for the slope erosion. Routing went from
       0.54 s to a few milliseconds a step on a 47,672-node margin.
   * - carbonate open-water index (``carbsmooth_``)
     - ``fgmres`` + ``bjacobi``, screened Poisson ``(I - L^2 lap)``, cached
     - ``carbsmooth_`` options.
   * - hemipelagic clay decay (``claydecay_``)
     - ``fgmres`` + hypre BoomerAMG, rtol 1e-8 (``bjacobi`` without hypre);
       operator kept until the decay length or the coastline changes
     - ``bjacobi`` at rtol 1e-10 was the default until November 2026: hundreds
       of iterations for a decay length of tens of cells (0.40 s a step on
       47,672 nodes against 0.17 s with AMG). The benchmark checks the exact
       discrete solution to 1e-8.
   * - solute plume of the carbonate factories (``plume_``)
     - ``fgmres`` + hypre BoomerAMG (``bjacobi`` without hypre, the default
       until November 2026), rtol 1e-10; operator kept until the plume length
       or the coastline changes
     - ``plume_`` options (the same screened-Poisson operator as the clay
       decay).
   * - wave energy (``wavedag_``, ``wave_``)
     - one upwind solve per wave direction, rebuilt each step: ``fgmres``
       with the drainage-order block preconditioner (exact in one pass on one
       processor, about one iteration per partition crossing otherwise;
       rtol 1e-14, since November 2026)
     - ``gmres`` + ``bjacobi`` (``wave_``, the former default) when a
       direction's operator has a cycle (strong refraction).
   * - wave refraction depth smoothing (``wavesm_``)
     - ``fgmres`` + ``bjacobi``
     - ``wavesm_`` options.
   * - karst dissolution
     - explicit (no solve)
     -
