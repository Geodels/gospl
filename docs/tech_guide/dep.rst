.. _dep:

==================================
Inland depressions & deposition
==================================

.. contents:: On this page
   :local:
   :depth: 1


Priority-flood
---------------------------------

In most landscape evolution models, internally-draining regions (*e.g.*, depressions and pits) are usually filled before the calculation of flow discharge and erosion-deposition rates. This ensures that all flows conveniently reach the coast or the boundary of the simulated domain. In models intended to simulate purely erosional features, such depressions are usually treated as transient features and often ignored.

.. note::

  However, goSPL is designed to not only address erosion problems but also to simulate source-to-sink transfer and sedimentary basins formation and evolution in potentially complex tectonic settings. In such cases, depressions may be formed at different periods during runtime and may be filled or remain internally drained (*e.g.*, endorheic basins) depending on the volume of sediment transported by upstream catchments.

Depression filling approaches have received some attention in recent years with the development of new and more efficient algorithms such as the work from `Barnes et al. (2016) <https://arxiv.org/pdf/1606.06204.pdf>`_. These methods based on **priority-flood**  offer a time complexity of the order of :math:`\mathrm{O(Nlog(N))}`.

Priority-flood algorithms consist in finding the minimum elevation a cell needs to be raised to (*e.g.*, spill elevation of a cell) to prevent downstream ascending path to occur. They rely on priority queue data structure used to efficiently find the lowest spill elevation in a grid.

.. figure:: ../images/flood.png
  :scale: 60 %
  :align: center

  The Priority-Flood begins by adding all of the edge cells to the priority queue. Queued cells are represented by a black circle. Each edge cell is the mouth of its own watershed, represented with different colours here. The queue's lowest cell c is dequeued and its neighbours added to the queue; the neighbours inherit c's watershed label. Depressions are filled in. When two different watersheds meet, the maximum elevation of the two meeting cells is noted: here there are five distinct elevation levels and the two watersheds meet at an elevation of 5. If this noted elevation is the lowest of any meeting of the two watersheds, it is retained as the watersheds' spillover elevation (from Barnes et al. (2014)).


In goSPL, the priority-flood algorithm proposed in `Barnes et al. (2016) <https://arxiv.org/pdf/1606.06204.pdf>`_ is implemented. It provides a solution to remove automatically flat surfaces.

The approach proposed in goSPL is more general than the one in the initial paper. First, it handles both regular and irregular meshes, allowing for complex distributed meshes to be used as long as a clear definition of inter-mesh connectivities is available. Secondly, to prevent iteration over unnecessary vertices (such as marine regions), it is possible to define a minimal elevation (i.e. sea-level position) above which the algorithm is performed. Finally, it creates directions over flat regions allowing for downstream flows in cases where the entire volume of a depression is filled.

.. important::

  The priority-flood algorithm returns the **flooded elevation** and for each depression its **volume**, its **spill over node**  and a **basin unique identifier** assigned to each of the nodes belonging to the depression.

.. note::

  All of this happens **at runtime, on a working copy**: the depressions are filled to route the flow, and the elevation goSPL evolves and writes out remains the unfilled one, so lakes and endorheic basins are simulated rather than removed. If you do want the *initial* mesh itself to be depression-free, fill it beforehand with ``scripts/fill_mesh_pits.py`` (see :ref:`fillpits`), which applies the same priority-flood + :math:`\mathrm{\epsilon}` to the ``npdata`` file.

Parallel implementation
---------------------------------

On a distributed (MPI) mesh goSPL follows the three-phase structure of `Barnes et al. (2016) <https://arxiv.org/pdf/1606.06204.pdf>`_:

1. **Per-tile flood (parallel).** Each processor priority-floods its own partition and emits a small *spillover graph* whose nodes are the local depression labels and whose edges record the minimum elevation at which one basin spills into another (including a special "ocean"/edge label).
2. **Global graph solve (serial, on rank 0).** The per-tile graphs are gathered, the labels that describe the same basin across a partition boundary are unified, and a single priority-flood **on the graph** computes the final water level of every depression. Because the graph scales with the *boundary* length (:math:`\mathrm{O(\sqrt{N})}` per tile) rather than the domain area, this master solve is intentionally serial — it is cheap even for very large meshes.
3. **Apply (parallel).** Each processor raises its cells to the per-label water levels.

.. note::

  The cross-partition label unification (step 2) uses a **union-find** (disjoint-set) pass: every connected component of the equivalence graph is collapsed to its minimum label in a single deterministic sweep. This makes the depression identifiers **independent of how the domain is partitioned** — the filled surface is identical regardless of the number of processors. The serial graph solve itself uses a binary-heap priority queue and a compact (densely re-indexed) label space so its cost tracks the number of distinct spillover basins, not the (rank-dependent, globally-offset) raw label range.

  The rest of the depression *graph* built on the filled surface is made partition-invariant for the same reason — every tie is broken by the node's input-mesh index rather than the (partition-dependent) local ordering. Pit **membership** (the connected set of equal-fill cells reaching a depression bottom), each pit's **spill point** (the lowest-index qualifying rim cell), and the **flat-region routing** toward that spill (a relaxed shortest-path distance) are therefore essentially independent of the number of processors. The assembled flow operator — and the set of genuinely un-drainable isolated pockets that fall back to local sinks — is reproducible across decompositions to within a negligible residual (order :math:`\mathrm{10^{-6}}` of nodes on very large meshes at high processor counts, where a handful of boundary cells may still pick an equally valid alternative); those few cells only ever pond locally and conserve mass.

Depression filling
---------------------------------

Once the volumes of these depressions have been obtained, their subsequent filling is dependent of the sediment fluxes calculation defined in the :ref:`previous section <ero>` (Fig. 4a).

.. figure:: ../images/filldep.png
  :align: center

  Illustration of the two cases that may arise depending on the volume of sediment entering an internally drained depression (panel **a**). The red line shows the limit of the depression at the minimal spillover elevation. **b)** The volume of sediment (:math:`\mathrm{V_s^{in}}`) is lower than the depression volume :math:`\mathrm{V_{pit}}`. In this case all sediments are deposited and no additional calculation is required. **c)** If :math:`\mathrm{V_s^{in}\ge V_{pit}}`, the depression is filled up to depression filling elevation (priority-flood + :math:`\mathrm{\epsilon}`), the flow calculation needs to be recalculated and the excess sediment flux (:math:`\mathrm{Q_s^{ex}}`) is transported to downstream nodes.

In cases where the incoming sediment volume is lower than the depression volume (Fig. 4b), all sediments are deposited and the elevation at node :math:`i` in the depression is increased by a thickness :math:`\mathrm{\delta_i}` such that:

.. math::

    \mathrm{\delta_{i}} = \mathrm{\Upsilon (\eta^{f}_{i}-\eta_{i})}


where :math:`\mathrm{\eta^{f}_{i}}` is the filling elevation of node :math:`\mathrm{i}` obtained with the priority-flood algorithm and  the ratio :math:`\mathrm{\Upsilon}` is set to :math:`\mathrm{V_s^{in}/V_{pit}}`.

If the cumulative sediment volume  transported by the rivers draining in a specific depression is above the volume of the depression (:math:`\mathrm{V_s^{in} \ge V_{pit}}` - Fig. 4c) the elevation of each node :math:`\mathrm{i}` is increased to its filling elevation (:math:`\mathrm{\eta^{f}_{i}}`) and the excess sediment volume is allocated to the spillover node (Fig. 4c).

The updated elevation field is then used to compute the flow accumulation following the approach presented in section :ref:`1 <flow>` and :ref:`2 <ero>`. The sediment fluxes are initially set to zero except on the spillover nodes and the excess sediments are transported downstream.

During a specific time step, the processed described above is iteratively repeated until all sediments are deposited in inlands depressions or have entered the marine environment.

.. note::

  **One pass instead of rounds.** By default the rounds above (one flow-direction build and one routing solve per spill-over round, up to ten or more on margins with chains of lakes) are replaced by a single pass along the drainage order. Each depression above sea level becomes one node of the drainage network, fed by its sink cells, that keeps :math:`\mathrm{\min(V_s^{in}, V_{pit})}` and sends the rest on from its spill node. What a depression keeps depends only on its total inflow, not on the order in which the sediment arrives, so one pass in drainage order gives what the rounds converge to. The routing reproduces the rounds: cells outside the depressions use the surface on which the depressions that overflow with their own catchment's load are filled (the surface of the second round), cells inside a depression its unfilled surface down to its bottom, and a spill node the surface with its depression filled. With dual lithology the coarse sediment settles first, first within the depression's own catchment load, then within what reaches it from upstream, as in the rounds. In parallel each processor sweeps its own nodes, with what reaches them from the other processors in the previous pass, and the passes are repeated until that stops changing (about one per partition boundary a sediment path crosses).

  On the test margins (100,000 and 500,000 nodes, single and multiple flow directions, :math:`\mathrm{G}` > 0, dual lithology, 1 to 4 processors) every depression keeps the same volume as with the rounds and the same load reaches the sea and the domain edges, to round-off, except that the rounds drop a spill-over smaller than half a cell area that the pass delivers (a relative difference of about :math:`\mathrm{10^{-4}}` of the volume kept on a surface with 3,000 small depressions). The cascade takes 0.109 s a step with the rounds and 0.064 s with the pass on 500,000 nodes and 4 processors (0.07 to 0.15 s and 0.02 to 0.05 s on 100,000 nodes and 1 processor). Two small differences remain: in a depression that fills, the ``sedLoad`` output shows the load on its way to the bottom rather than across the flat filled surface to the spill node, and with dual lithology a depression that receives spill-over in several rounds settles all of it at once. Provenance classes and lithologies are carried through the same pass, each kept by a depression in the same two stages as the total sediment (a lithology as its size group, fine or coarse), so their kept volumes equal those of the rounds. The rounds remain available as a fallback (environment variable ``GOSPL_SED_SWEEP=0``).

  **Routing once per step** (``domain: reuseflow``, optional). By default the sediment is routed with a second flow accumulation on the surface eroded during the step. With ``reuseflow: True`` it uses the flow directions, depressions and discharge of the accumulation done at the start of the step, as FastScape does, and the depression volumes of the eroded surface. A cell eroded below sea level during the step still passes that load on to the next sea cell, so the marine input takes it where it stops (``seaplex._marineInput``) instead of counting it twice.

Partial-fill geometry in large/deep depressions
-----------------------------------------------

For depressions that receive *less* sediment than their volume in a given time step (:math:`\mathrm{V_s^{in} < V_{pit}}`), goSPL chooses between two deposition geometries depending on the depression size and depth. Both are mass-conservative; they differ only in *how* the deposit is distributed within the basin.

**Path 1 — bottom-up fill (small or shallow pits).**

When a depression is small or shallow (volume below ``nlPitVolume`` *or* depth below ``nlPitDepth`` in the YAML ``diffusion`` block), the deposit is added as a horizontal layer that fills the bowl from the bottom up, up to a target level :math:`\mathrm{\eta^t}`:

.. math::

   \mathrm{\delta_i = \max(0,\; \min(\eta^t,\; \eta^f_i) - \eta_i)}

The level is the one at which the deposit holds the volume routed into the depression, :math:`\mathrm{\sum_i A_i \delta_i = V_s^{in}}`. The volume is piecewise linear in :math:`\mathrm{\eta^t}` (its slope is the flooded area), so a safeguarded Newton iteration solves it to :math:`\mathrm{10^{-10}}` relative, starting from the level interpolated in the 5-level volume table built when the depression was labelled (``_pitLevelExact``, one reduction over the ranks per iteration).

A barely-perceptible (~:math:`\mathrm{10^{-6}}` m/m) tilt toward the spill point is then added so the next flow-routing step does not face a perfectly flat lake surface. The tilt is bounded by half of each node's deposit and balanced over the depression by area, so it moves no volume in or out of the depression.

**Path 2 — bathymetric pile + inlet bias (large and deep pits).**

When a depression is *both* large in volume (``volume >= nlPitVolume``) and deep (``depth >= nlPitDepth``), a horizontal fill looks artificial because real lakes accumulate sediment both at the inlet (delta progradation) and across the basin floor (suspended settling). goSPL therefore builds the deposit as the sum of two contributions:

1. A **bathymetric baseline** that distributes a fraction :math:`\mathrm{(1 - b)}` of the deposited volume proportionally to local water depth below the target level:

   .. math::

      \mathrm{\delta_i^{bath}} = \mathrm{(1 - b)\; \frac{V_s^{in}\; w_i}{\sum_j w_j \Omega_j},\quad w_i = \max(0,\; \eta^t - \eta_i)}

2. An **inlet bias** that concentrates the remaining fraction :math:`\mathrm{b}` of the volume at the inlets, the cells where the rivers reach the water (the natural delta-formation cells). When the lake reaches the spill level, these are the depression's cells that receive flow from outside it. When the water stands below the spill level (a lake closed by evaporation, or one that has not filled yet), they are the lake cells that receive flow from a dry cell: the shoreline, not the rim of the depression, which can lie far above the water. A depression with no water at all fills bottom-up only (:math:`\mathrm{b = 0}`):

   .. math::

      \mathrm{\delta_c^{inlet}} = \mathrm{\frac{b\; V_s^{in}}{n_{\text{inlets}}\; \Omega_c}}

The combined initial pile is then passed through the marine-style non-linear diffusion solver (with coefficient ``nlPitK``), restricted to the in-pit cells, so neither contribution can spill out of the basin. A per-pit mass rescale absorbs any boundary drift introduced by the diffusion. Finally the deposit is capped at the lake surface (:math:`\mathrm{\eta_i + \delta_i \le \eta^w_i}`, with :math:`\mathrm{\eta^w}` the depression-filled surface :math:`\mathrm{\eta^f}`, or the water surface of the step's flow accumulation when the water stands below the spill level, in which case the dry cells of the depression receive nothing): what the inlet pile and the diffusion put above the water is laid down bottom-up on the deposited surface, at the level that holds that volume, so each depression keeps its volume. That level rises above the water only once the sediment has filled the lake.

With ``pitSlope`` (:math:`\mathrm{S_c}`, m/m) the surface :math:`\mathrm{z = \eta + \delta}` of the deposit is then limited to that slope inside each depression. A node :math:`\mathrm{i}` whose drop to a neighbour :math:`\mathrm{j}` of the same depression exceeds :math:`\mathrm{S_c d_{ij}}` (excess :math:`\mathrm{e_{ij} = z_i - z_j - S_c d_{ij} > 0}`) passes

.. math::

   \mathrm{t_i = \min\left(\delta_i,\; \tfrac{1}{2} \max_j e_{ij}\right)}

(a thickness) to those neighbours, in proportion to :math:`\mathrm{e_{ij}}`, the volume :math:`\mathrm{t_i \Omega_i}` conserved. All nodes move at once (Jacobi passes), until no node moves more than 1 mm (at most 5000 passes). Only the step's deposit moves, never more than a node holds and never upward, so each depression keeps its volume to round-off and nothing rises above the water. Material that reaches the foot of a steep front stays there, so the front builds forward at :math:`\mathrm{S_c}`, as a delta foreset does. With ``pitSlopeDepth`` (:math:`\mathrm{D}`, m) the limit of each edge decreases with its depth below the water surface,

.. math::

   \mathrm{S_{ij} = S_c \max\left(e^{-\bar d_{ij}/D},\; f\right)}

with :math:`\mathrm{\bar d_{ij}}` the mean depth of the two nodes below the water surface :math:`\mathrm{\eta^w}`, on the deposit surface at the start of the passes (fixed during them, and the same for :math:`\mathrm{ij}` and :math:`\mathrm{ji}`, so the volume stays exact), and :math:`\mathrm{f = 0.05}` (``PIT_SLOPE_REL_FLOOR``); the excess is then :math:`\mathrm{e_{ij} = z_i - z_j - S_{ij} d_{ij}}`. A front is then steep near the shore and flattens towards its toe: it curves into a bottomset instead of forming a plane. The passes are Fortran kernels; on several ranks each pass exchanges the moves with the neighbouring partitions, so the result does not depend on the partition.

The target level :math:`\mathrm{\eta^t}` of the baseline is solved like the level of path 1 (``_pitLevelExact``).

.. important::

   The inlet bias fraction :math:`\mathrm{b}` is set in the YAML ``diffusion`` block via the ``pitInletBias`` key (default ``0.10``, clamped to ``[0, 1]``). Lower values (0.0–0.2) produce mostly bowl-fill geometry; mid-range values (0.3–0.6) produce visible delta progradation while still filling the basin interior; high values (>0.7) produce an "inlet spike" geometry that tends to look blocky at the rim. Tune in conjunction with ``nlPitK``, which controls how far the delta wedge progrades under diffusion (length :math:`\sim \sqrt{K \Delta t}`).
