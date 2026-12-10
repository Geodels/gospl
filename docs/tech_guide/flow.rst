.. _flow:

=========================
River Discharge
=========================

.. contents:: On this page
   :local:
   :depth: 1


Flow accumulation
------------------------------------

Flow accumulation (FA) calculations are core component of landscape evolution models as they are often used as proxy to estimate flow discharge, sediment load, river width, bedrock erosion as well as sediment deposition.

.. note::

  Until recently conventional FA algorithms were **serial** and limited to small spatial problems. With ever growing high resolution digital elevation dataset, new methods based on **parallel** approaches have been proposed over the last decade.

In addition, nearly all of these parallel approaches assume a **single flow direction** (SFD).  This assumption makes the emergent flow network highly sensitive to the underlying mesh geometry and most dendritic shape of obtained stream networks is often an artefact of the surface triangulation. To reduce this effect, authors have proposed to consider not only the steepest downhill direction but also to represent other directions appropriately weighted by slope (**multiple flow direction** - MFD).  Using MFD algorithms prevent locking of erosion pathways along a single direction and help to route flow over flat regions into multiple branches.


.. figure:: ../images/flowpath.png
   :align: center

   Schematic diagram showing flow paths when considering a triangular irregular network composed of 10 vertices (node IDs are given for each case). Cells (*i.e.* voronoi area defining the region of influence of each vertex) are coloured by elevation. Two cases are presented considering single flow direction (left -- SFD) and multiple flow direction (right -- MFD). White arrows indicate flow direction and their sizes vary in proportion to slope (not at scale). Nodes numbers correspond to the subscripts in equations defined below.

Single and multiple flow directions
------------------------------------

goSPL allows for both SFD and MFD routing by using an adapted version of the parallel implicit drainage area (IDA) method from `Richardson et al. (2014) <https://agupubs.onlinelibrary.wiley.com/doi/full/10.1002/2013WR014326>`_  to unstructured meshes. It consists in writing the FA calculation as a *sparse matrix system of linear equations* and takes full advantage of purpose-built, efficient linear algebra routines available in `PETSc <https://www.mcs.anl.gov/petsc/>`_.

The river discharge is computed from the calculated FA and the net precipitation rate :math:`\mathrm{P}`.
At node :math:`\mathrm{i}`, the river discharge (:math:`\mathrm{q_i}`) is determined as follows:

.. math::

  \mathrm{q_i} = \mathrm{b_i} + \mathrm{\sum_{d=1}^{N_d} q_d}


where :math:`\mathrm{b_i}` is the local volume of water :math:`\mathrm{\Omega_i P_i}` where :math:`\mathrm{\Omega_i}` is the voronoi area and :math:`\mathrm{P_i}` the local precipitation value available for runoff during a given time step. :math:`\mathrm{N_d}` is the number of donors with a donor defined as a node that drains into :math:`\mathrm{i}` (as an example the donor of vertex 5 in the SFD sketch in the above figure is 1). To find the donors of each node, the method consists in finding their receivers first. Then, the receivers of each donor is saved into a receiver matrix, noting that the nodes, which are local minima, are their own receivers.

The transpose of the matrix is then used to get the donor matrix. When the previous equation is applied to all nodes and considering the MFD case illustrated above, the following relations are obtained:

.. math::

  \mathrm{q_1} &= \mathrm{b_1} \\
  \mathrm{q_2} &= \mathrm{b_2 + q_1 w_{1,2}}  \\
  \mathrm{q_3} &= \mathrm{b_3 + q_2 w_{2,3} + q_4 w_{4,3} } \\
  \mathrm{q_4} &= \mathrm{b_4 +  q_1 w_{1,4} + q_2 w_{2,4}}  \\
  \mathrm{q_5} &= \mathrm{b_5 + q_1 w_{1,5} + q_4 w_{4,5}} \\
  \mathrm{q_6} &= \mathrm{b_6 + q_4 w_{4,6} + q_5 w_{5,6} + q_7 w_{7,6}}  \\
  \mathrm{q_7} &= \mathrm{b_7 + q_{10} w_{10,7}} \\
  \mathrm{q_8} &= \mathrm{b_8 + q_3 w_{3,8} + q_4 w_{4,8} + q_6 w_{6,8} + q_7 w_{7,8} + q_{10} w_{10,8}}\\
  \mathrm{q_9} &= \mathrm{b_9 + q_3 w_{3,9} + q_8 w_{8,9} + q_{10} w_{10,9}}


The choice of weights :math:`\mathrm{w_{m,n}}` depends on the number of flow directions that is used. The weights range between zero and one and sum to one for each node:

.. math::

  \mathrm{\sum_n w_{m,n}} = 1

The number of flow direction paths is user-defined and can vary from 1 (*i.e.* SFD) up to 6 (*i.e.* MFD) depending of the grid neighbourhood complexity. The weights are calculated based on the number of downslope neighbours and are proportional to the slope.


Linear solver
---------------


In matrix form the system defined above  is equivalent to **W q** = **b** or:

.. math::
  \begin{align}
  \begin{bmatrix}
      1 & & & & & & & & & \\
       \mathrm{-w_{1,2}} & 1 & & & & & & & & \\
       &  \mathrm{-w_{2,3}} & 1 & \mathrm{-w_{4,3}} & & & & & & \\
       \mathrm{-w_{1,4}} &  \mathrm{-w_{2,4}} & & 1 & & & & & & \\
       \mathrm{-w_{1,5}} &  & & \mathrm{-w_{4,5}} & 1 & & & & & \\
       & & & \mathrm{-w_{4,6}} & \mathrm{-w_{5,6}} & 1 & \mathrm{-w_{7,6}} & & & \\
       & & & & & & 1 & & & \mathrm{-w_{10,7}}\\
       & & \mathrm{-w_{3,8}} & \mathrm{-w_{4,8}} & & \mathrm{-w_{6,8}} & \mathrm{-w_{7,8}} & 1 & & \mathrm{-w_{10,8}} \\
       & & \mathrm{-w_{3,9}} & & & & & \mathrm{-w_{8,9}} & 1 & \mathrm{-w_{10,9}} \\
       & & & & & & & & & 1
  \end{bmatrix}
   \begin{bmatrix}
      \mathrm{q_1} \\
      \mathrm{q_2} \\
      \mathrm{q_3} \\
      \mathrm{q_4} \\
      \mathrm{q_5} \\
      \mathrm{q_6} \\
      \mathrm{q_7} \\
      \mathrm{q_8} \\
      \mathrm{q_9} \\
      \mathrm{q_{10}}
  \end{bmatrix}
  =  \begin{bmatrix}
      \mathrm{b_1} \\
      \mathrm{b_2} \\
      \mathrm{b_3} \\
      \mathrm{b_4} \\
      \mathrm{b_5} \\
      \mathrm{b_6} \\
      \mathrm{b_7} \\
      \mathrm{b_8} \\
      \mathrm{b_9} \\
      \mathrm{b_{10}}
  \end{bmatrix}
  \end{align}


The vector **q** corresponds to the unknown river discharge (volume of water flowing on a given node per year) and the elements of **W** left blank are zeros.

.. note::

  As explained in `Richardson et al. (2014) <https://agupubs.onlinelibrary.wiley.com/doi/full/10.1002/2013WR014326>`_, the above system is implicit as the river discharge for a given vertex depends on its neighbours unknown flow discharge. The matrix **W** is sparse and is composed of diagonal terms set to unity (identity matrix) and off-diagonal terms corresponding to at most the immediate neighbours of each vertex (typically lower than 6 in constrained Delaunay triangulation).

In goSPL, this matrix is built in parallel using compressed sparse row matrix functionality available from `SciPy <https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.csr_matrix.html>`_.

Once the matrix has been constructed, `PETSc <https://www.mcs.anl.gov/petsc/>`_ library is used to solve matrices and vectors across the decomposed domain. The performance of the **IDA** algorithm is strongly dependent on the choice of solver and preconditioner. In goSPL, the solution for **q** is obtained using a *flexible GMRES* Krylov solver (``fgmres``) with block Jacobi preconditioning (``bjacobi``). An earlier stationary *Richardson* iteration was found to destabilise at some domain decompositions on the ill-conditioned drainage operator (its per-rank Jacobi blocks differ with the partition), producing erratic, processor-count-dependent run times; the GMRES accelerator converges robustly and consistently across processor counts. The solver and preconditioner can still be overridden at run time through the ``GOSPL_FLOW_KSP`` and ``GOSPL_FLOW_PC`` environment variables if better combinations are found.

**Drainage-order solve (default since November 2026).** When the drainage network has no cycle, the matrix is a reordered triangular matrix: sorted so that every donor comes before its receivers, :math:`\mathrm{q}` follows from a single pass, :math:`\mathrm{q_r = b_r + \sum_{i} w_{ir} q_i}` over the donors :math:`\mathrm{i}` of :math:`\mathrm{r}`, the stack of `Braun and Willett (2013) <https://doi.org/10.1016/j.geomorph.2012.10.008>`_. goSPL orders each processor's block of the matrix this way (a topological sort of the non-zero entries) and uses the pass as the preconditioner of the Krylov solver: the solve is exact in one iteration on one processor, and in parallel needs about one iteration per partition boundary a flow path crosses. The same solve is used for the stream power law matrix, whose rows depend on their receivers. A block with a cycle (two flat cells draining into each other) cannot be ordered; it is detected when the order is built and solved with the iterative method above. On a 500,000-node landscape this made a time step 1.5 to 5 times faster on one processor (the depression overflow passes, each a routing solve, gained the most), with results equal to the iterative ones within its tolerance. ``GOSPL_FLOW_DAG=0`` switches it off.

Iterative methods allow for an initial guess to be provided. When this initial guess is close to the solution, the number of iterations required for convergence dramatically decreases. This option is used in goSPL by allocation the river discharge solution from previous time step as an initial guess. It allows to decrease the number of iterations of the IDA solver as discharge often exhibits small change between successive time intervals.

.. important::

  The approach presented here is run iteratively during a single time step based on identified depressions until all water *either flows to the ocean or is block within a pit* (*e.g.*, a lake). 
  
  Water is able to spill-over a depression based on depression's volume and the incoming upstream water volume. By default **no infiltration or evaporation is considered** in the routing — unless the optional evaporation forcing (see :ref:`flow_evaporation` below) or the :ref:`groundwater module <groundwater>` is enabled, in which case part of the runoff infiltrates and returns downstream as baseflow (see *Coupling with the water table* below).
  
.. note::

  The flow routing approach and corresponding flow CSR matrix (**W**) is also used in the sediment routing algorithm.

.. _flow_evaporation:

Evaporation, lakes and endorheic basins
---------------------------------------

With an evaporation forcing (``evap_uniform`` or ``evap_map`` in the ``climate`` events, see
:ref:`evaporation`), every cell :math:`\mathrm{i}` of area :math:`\mathrm{A_i}` can evaporate at most
:math:`\mathrm{E_i A_i}` (m³/yr) in total, first from its own rain, then, if it lies in a lake, from the
water reaching the lake.

**On the rivers.** The rain of a cell, :math:`\mathrm{P_i A_i}`, first loses

.. math::

   \mathrm{s_i = \min(P_i A_i,\ E_i A_i)},

and the rest, :math:`\mathrm{P_i A_i - s_i}`, is the runoff routed by the IDA system above. A cell where
evaporation exceeds rain produces no runoff. In the *losing-stream* mode (``evap_stream``) the evaporation
is taken from the water passing through each cell instead (:math:`\mathrm{s_i = \min(E_i A_i,\ arriving_i)}`),
so a river can dry out downstream. The water lakes spill (below) is routed the same way, each cell
evaporating at most what it has left, :math:`\mathrm{E_i A_i - s_i}` (cells of a depression evaporate through
the lake budget instead). Both fixed points are solved by Picard iteration over the drainage system,
with the arriving water computed from the non-negative discharge of the previous pass,
:math:`\mathrm{arriving = W^T q^+ + b}` (one matrix-vector product per pass). Before 2026-12-04 the
spilled water was routed without evaporation, the ``evap_stream`` key was ignored (runs used the
source-side mode), and the arriving water was estimated as :math:`\mathrm{q + s}`, which kept the sink of a
cell the river no longer reached: that evaporation was counted (``evapLoss``) without water, and the
capacity it used was missing for the water lakes spill (the Nile kept 3,860 m\ :sup:`3`/s from Aswan to
the delta on a 10 km global mesh).

**On a lake.** A depression receives over the step the volume :math:`\mathrm{V_{in}}`: the runoff of its
catchment, what upstream lakes spill into it in the cascade, and, with the groundwater module's
``lake_exchange``, the gain or loss through its bed. Its cells evaporate what they have not already lost
on the river step,

.. math::

   \mathrm{e_i = \max(E_i A_i - s_i,\ 0) = \max(E_i - P_i,\ 0)\,A_i}

(for the default mode), so a lake in a wet region (:math:`\mathrm{P > E}`) loses nothing more than its
cells' rain does. At its sill the lake covers its whole depression, of volume :math:`\mathrm{V_{pit}}`,
and evaporates :math:`\mathrm{E_{sill}\,\Delta t = \sum_{pit} e_i\,\Delta t}`.

* If :math:`\mathrm{V_{in} > E_{sill}\Delta t + V_{pit}}` the lake fills to its sill and spills the
  excess, :math:`\mathrm{V_{in} - E_{sill}\Delta t - V_{pit}}`, from its spill point downstream, where it
  is routed again (next pass of the overspill iteration). The sill-level surface is the right one for this
  test: a lake that spills is full and covers its sill area.
* If :math:`\mathrm{E_{sill}\Delta t \ge V_{in}}` the lake is **closed** (endorheic): all its inflow
  evaporates and nothing leaves. Its surface stands at the level :math:`\mathrm{h^*}` where the evaporation
  of the flooded cells balances the inflow,

  .. math::

     \mathrm{\sum_{i\ :\ z_i < h^*} e_i\,\Delta t = V_{in}},

  that is an area of about :math:`\mathrm{V_{in} / ((E - P)\,\Delta t)}`, but not higher than the level
  :math:`\mathrm{V_{in}}` fills in the depression in one step (goSPL keeps no lake volume between
  steps). Both levels are interpolated on the depression's depth-volume table (5 levels between its
  bottom and its sill). The level is written in ``waterFill``.
* Otherwise the lake fills part of its depression and passes nothing downstream during the step.

**Outputs.** ``FA`` is the discharge of the rivers (zero on lakes, where there is no channel flow and so no
fluvial erosion). ``fillFA`` is the same on the rivers and, on lake cells, the water flowing into the lake
over the step (:math:`\mathrm{V_{in}/\Delta t}`): the through-flow for a lake that spills, the evaporated
inflow for a closed one. ``waterFill`` is the lake depth, and the run summary records the evaporated volume.

.. note::

   Until November 2026 a lake cell lost its rain to the river step and then the full
   :math:`\mathrm{E_i A_i}` again from the lake inflow, up to twice the evaporation rate, so wet basins could
   stay closed; closed lakes were shown dry; and ``fillFA`` held 10 % of the maximum discharge on every lake
   cell. Runs with evaporation made before then send less water to the sea than they should.

.. note::

   Until December 2026 the lake budget :math:`\mathrm{E_{sill}\Delta t}` was taken only from the
   water reaching the lake on the first pass of the overspill iteration (its catchment's runoff); what
   upstream lakes spilled into it on the later passes was not evaporated, and the rest of the budget was
   dropped. Each pass now takes from what is left of the budget, as the test above states. Where a river
   reaches a closed lake through a chain of depressions, the lake used to pass that water on: on the
   10 km global mesh, Lake Turkana spilled the Omo into the Nile through the Sobat once the Omo delta
   had split its basin (Sobat 1,013 instead of about 430 m\ :sup:`3`/s, Nile at Aswan 4,270 instead of
   3,610 m\ :sup:`3`/s after 20 kyr). Runs with evaporation made before then send too much water out
   of endorheic basins.

Landlocked basins below sea level
---------------------------------

By default every cell below sea level is sea: the depression fill starts from the cells below
``sea level + oFill`` (``diffusion: oFill``), and the depth-volume tables of the depressions start at sea
level, the cells below it being raised to it. A basin whose floor lies below sea level but which is closed
by a sill above it (the Caspian Sea, the Dead Sea, the Qattara Depression) is then a lake whose surface
cannot fall below sea level, and its cells below sea level are treated as sea by the hillslope and marine
steps.

With ``sea: connected: True`` (December 2026) the sea is the water connected to the open ocean:

* the depression fill starts only from the open ocean of a global mesh, every cell deeper than
  ``sea: seed_depth`` (default -3000 m) below sea level (the deepest cell when none is), or from the
  open boundary cells of a flat mesh, whatever ``oFill``; a basin below sea level closed by land above
  it is then a depression like any other. Until 2026-12-10 the deepest cell was the only seed of a
  global mesh, so a single hole deeper than the deepest trench (a glacial-till spike that collapsed to
  -13.7 km on a continent's edge) seeded the fill from land and the whole ocean, behind a sill above sea
  level, became a lake; runs without such a hole are unchanged on land, and the deep-sea depressions
  below ``seed_depth`` are no longer filled in this (river) fill;
* its depth is measured from its true bottom, so its closed lake level, set by the evaporation balance
  above, can lie below sea level (the volume between the bottom and sea level is counted as already full,
  as before, so the spill test is unchanged, and the level the step's inflow fills is at least sea level);
* the level :math:`\mathrm{h^*}` of a closed lake is solved on the cells (the lowest level whose flooded
  cells evaporate the inflow, by bisection, ``FAMesh._lakeLevelExact``) instead of interpolated in the
  5-level table, whose levels now span the whole depth of the basin: for the Caspian they are 214 m apart,
  and the interpolation put the lake at -107 m over 167,000 km\ :sup:`2` in a one-step test on the 10 km
  present-day Earth mesh, the North Caspian shelf lying between two levels;
* a cell below sea level whose filled level is above sea level (by more than 1 nm) is **landlocked**
  (``PITFill._landlocked``): the hillslope step treats it as land (aerial diffusivity), the distance to
  the coast and the clinoform cap ignore its shore, the marine deposition coefficient is zero there, and
  the carbonate plume and clay decay, the wave field and the coastal erosion treat it as land.

A basin linked to the sea by a channel below sea level stays sea. The option changes nothing for models
without landlocked basins below sea level.

Long drainage chains
--------------------

A failed routing solve does not always mean the cells cannot drain. On a wide, gently sloping surface routed with a single flow direction, water can travel through single-file chains of several hundred cells to reach an outlet. The system is then perfectly well posed, but the default iterative solver moves information only a few cells per iteration and runs out of iterations first. Because such a drainage network has no cycle, its matrix on each processor is a reordered triangular matrix, which an exact factorisation solves directly.

goSPL therefore retries a failed routing solve with exact factorisations of each processor's block before treating any cell as un-drained (since November 2026 the drainage-order solve described above does this directly; the retry remains for the iterative path). A solve whose residual has stopped decreasing (less than 10 % over 120 iterations) is retried at once rather than after the full iteration budget. If that retry succeeds, later routing solves in the run go straight to it, since the terrain that needed it does not change quickly. The retry is accepted only when the actual residual of the solution is small, so a genuinely singular region still fails it and is handled as described in the next section. On terrain routed in many directions with short paths the retry never triggers and nothing changes. The ``GOSPL_FLOW_IDA_EXACT`` environment variable forces the exact solve on (``1``) or disables the retry (``0``), see :ref:`running`.

When cells cannot be drained at all
------------------------------------

The operator :math:`\mathrm{(I - W^T)}` is singular over any set of cells that has no path out: a near-flat region whose flow-direction tie-break closes a cycle is the usual example, and no solver (Krylov or stationary) can converge there. goSPL localises that region from the residual and decides what to do from its **size**:

* a region **at or below** the un-drained cap is treated as benign. Those cells are **ponded**, that is each keeps its own runoff and passes nothing downstream, the converged discharge everywhere else is kept, and the run continues. On the main discharge solve this prints ``[flow] main discharge solve: N un-drained cell(s) ponded …``.
* a region **above** the cap, or a non-finite right-hand side or matrix, is a genuine failure (a NaN source, a broken partition) and the main discharge solve aborts rather than feed a no-river state into erosion and sediment transport.

The cap defaults to ``max(256, 0.5 % of the mesh)``, which is sized so a knife-edge micro-cycle ponds while a real breakdown still stops the run. It can be raised with the ``GOSPL_UNDRAINED_CAP`` environment variable, either as a **fraction** of the mesh (a value below 1, e.g. ``0.02`` for 2 %) or as an **absolute node count** (``100000``):

.. code-block:: bash

    GOSPL_UNDRAINED_CAP=0.02 mpirun -np 144 gospl -i input.yml -v

(the full list of solver escape hatches is in :ref:`running`). Raise it deliberately, when you know the region concerned is a wide, genuinely closed basin that should pond: at fine resolution a large endorheic interior can make the operator singular over far more cells than the default cap allows, and ponding it is the physically correct outcome. It cannot mask a corrupt state, because a non-finite right-hand side or matrix aborts at any cap. Note that the node index quoted in the failure message is PETSc's global numbering, which depends on the partition, so it cannot be looked up directly in the input mesh file.

Before raising the cap it is worth knowing whether the region is real physiography or a defect in the input topography, such as a large flat patch left by a NODATA fill or by quantised elevations. Cells with no strictly lower neighbour are what seed the flat routing that closes these cycles, and ``scripts/fill_mesh_pits.py --check`` counts them on the input mesh in a single pass (see :ref:`fillpits`). A count in the tens of thousands points at the topography; a handful points at the solver edge case the cap is there to absorb. If it is the topography, that tool can fill the artefacts while leaving the genuine basins alone (``--max-depth`` / ``--max-volume`` / ``--max-cells``), which addresses the cause rather than widening the tolerance. Note that a filled flat drains in geometric bands unless the fill gradient is reshaped, which is what its ``--flat-resolve`` option does; see :ref:`fillpits`.

When the overspill iteration stops
----------------------------------

Each pass of that iteration rebuilds the flow matrix on the updated water surface and re-solves the system, so the number of passes drives the cost of the flow phase. goSPL therefore watches the residual downstream flux (the water still waiting to be routed) and stops on whichever of these comes first:

* **Converged**: the residual has fallen below a small fraction of its value on the first pass (``GOSPL_CASCADE_REL_FLOOR``, default :math:`\mathrm{10^{-3}}`; set it to ``0`` to disable). What remains is a trickle whose routing would cost a full matrix rebuild and solve per pass, so it is left ponded. This is the normal outcome and is reported only in verbose mode as ``[flow] downstream cascade complete after N passes …``.
* **Un-drainable**: the residual has stopped shrinking altogether for several consecutive passes (``GOSPL_CASCADE_PATIENCE``, default 3). The remaining water sits in a depression that has no path out on this decomposition, which is physically a closed basin, so it is left ponded and a ``[flow] downstream cascade stalled after N passes …`` warning is printed. A hard cap (``GOSPL_CASCADE_MAX_STEPS``, default 100) is a final backstop.

.. warning::

  A *stalled* message is worth investigating when the depression involved should physically drain, because the water it ponds never reaches the downstream network. The usual cause is a wide, nearly flat pocket only a metre or two above its outlet: the depression-filling step then produces a flat water surface on which the spill point's flow directions can point back into the pocket itself. Such a feature is a property of the **input topography** rather than of the solver (the residual is identical whichever Krylov solver is used), and it is best removed by conditioning the DEM, carving a gently descending channel from the pocket to its outlet, rather than by loosening the thresholds above. The ``scripts/fill_mesh_pits.py`` helper does this over the whole input mesh in one pass (see :ref:`fillpits`); note that it raises the pocket to its spill level instead of carving a channel, so it changes the initial elevation. A deep interior basin, by contrast, is genuinely endorheic and *should* pond.

Coupling with glacial meltwater
-------------------------------

When the ice module is enabled, the source term :math:`\mathrm{b_i}` is *not* simply the local precipitation. Cells above the equilibrium-line altitude (ELA) divert a fraction of their precipitation into the ice accumulator (see :ref:`ice`), and cells below the ELA that hold ice receive the corresponding ablation rate back as liquid water. Concretely, before solving for **q** goSPL replaces:

.. math::

  \mathrm{b_i} \rightarrow \mathrm{b_i \cdot (1 - r_i^{ice}/P_i) + m_i}

Coupling with the water table (baseflow)
----------------------------------------

When the optional :ref:`groundwater module <groundwater>` is enabled, part of the
runoff **infiltrates** instead of flowing overland and re-emerges downstream as
**baseflow**. With ``conserve_baseflow`` on, before solving for **q** goSPL
replaces the runoff source with

.. math::

  \mathrm{b_i} \rightarrow \mathrm{b_i} - \mathrm{R_i A_i} + \mathrm{Q_i^{seep}}

where :math:`\mathrm{R_i}` is the net groundwater recharge (m/yr), :math:`\mathrm{A_i}`
the cell area, and :math:`\mathrm{Q_i^{seep}}` the seepage discharge returned by the
water-table solve at the seepage nodes. The exchange is **net-neutral globally**
(:math:`\sum \mathrm{Q^{seep}} \approx \sum \mathrm{R\,A}`), so total river discharge
stays :math:`\approx` rain − evap, but it is spatially redistributed — discharge
moves from the recharge uplands to the springs and valleys where the water table
meets the surface, making rivers **baseflow-fed**. See :ref:`groundwater` for the
Dupuit–Boussinesq head solve that produces :math:`\mathrm{Q^{seep}}`.

where :math:`\mathrm{r_i^{ice}}` is the ice-accumulation rate and :math:`\mathrm{m_i}` is the meltwater rate produced where ice exists below the ELA. This keeps glacier-fed rivers from under-predicting discharge downstream of melt zones.