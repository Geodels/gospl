.. _hill:

==============================================
Hillslope and marine deposition
==============================================

.. contents:: On this page
   :local:
   :depth: 1


Hillslope: soil creep
-----------------------

Linear creep law
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Hillslope processes are known to strongly influence catchment morphology and drainage density and several formulations of hillslope transport laws have been proposed. Most of these formulations are based on a mass conservation equation and assume that a layer of soil available for transport is always present (*i.e.* precluding  case of bare exposed bedrock) and that dissolution and mass transport in solution can be neglected.

Under such assumptions, the mass conservation equation widely applied in landscape modelling is of the form:

.. math::

  \mathrm{\frac{\partial \eta}{\partial t}} = -\mathrm{\nabla \cdot {q_{ds}}}

where :math:`\mathrm{q_{ds}}` is the volumetric soil flux of transportable sediment per unit width of the land surface. In its simplest form, :math:`\mathrm{q_{ds}}` obeys the Culling model and hypothesises a proportional relationship to local hillslope gradient (*i.e.* :math:`\mathrm{q_{ds}=-D\nabla \eta}`, also referred to as the **creep diffusion equation**):

.. math::

  \mathrm{\frac{\partial \eta}{\partial t}} = \mathrm{D \nabla^2 \eta}


in which :math:`\mathrm{D}` is the diffusion coefficient that encapsulates a variety of processes operating on the superficial soil layer. As an example, :math:`\mathrm{D}` may vary as a function of substrate, lithology, soil depth, climate and biological activity.

In goSPL, hillslope processes rely on this approximation even though field evidence suggest that the creep approximation is only rarely appropriate.

For a discrete element, considering a node :math:`\mathrm{i}` the implicit finite volume representation of the above equation is:

.. math::

  \mathrm{\frac{\partial \eta_i}{\partial t}} = \mathrm{\frac{\eta_i^{t+\Delta t}-\eta_i^t}{\Delta t} = D \sum_{j=1}^N \frac{  \chi_{i,j}(\eta_j^{t+\Delta t} - \eta_i^{t+\Delta t}) }{\Omega_i \lambda_{i,j}} }


:math:`\mathrm{N}` is the number of neighbours surrounding node :math:`\mathrm{i}`, :math:`\mathrm{\Omega_i}` is the voronoi area,  :math:`\mathrm{\lambda_{i,j}}` is the length of the edge connecting the considered nodes and :math:`\mathrm{\chi_{i,j}}` is the length of voronoi face shared by nodes :math:`\mathrm{i}` and :math:`\mathrm{j}`.

Applied to the entire domain, the equation above can be rewritten as a matrix system:

.. math::

  \mathrm{\mathbf Q \boldsymbol\eta^{t+\Delta t}} = \mathrm{\boldsymbol\eta^{t}}

where :math:`\mathrm{\mathbf Q}` is sparse. The matrix terms  only depend on the diffusion coefficient :math:`\mathrm{D}`, the grid parameters and voronoi variables (:math:`\mathrm{\chi_{i,j}}`,  :math:`\mathrm{\lambda_{i,j}}`, :math:`\mathrm{\Omega_i}`).

In goSPL, these parameters remain fixed  during a model run and therefore :math:`\mathrm{\mathbf Q}` needs to be created only once at initialisation. At each iteration, hillslope induced changes in elevation :math:`\mathrm{\boldsymbol \eta}` are then obtained in a similar way as for the solution of the other systems using `PETSc <https://www.mcs.anl.gov/petsc/>`_ *Richardson solver* and *block Jacobi* preconditioning.


Non-linear creep laws
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A more complex version of the creep law involves a non-linear relationship between soil flux and topographic gradient. Several nonlinear creep-transport laws have been suggested in the literature. 

.. math::

  \frac{\partial \eta}{\partial t}= -\nabla \cdot \left( D(\eta) \nabla \eta \right)


and in goSPL, the user might choose between three laws: the truncated Taylor series below, the full critical-slope law it approximates (``hillslopeNb: 0``), and a power law. 


The first one follows is derived by Ganti et al. (2012) for the Andrews-Bucknam (see `Barnhart et al. (2019) <https://gmd.copernicus.org/articles/12/1267/2019/gmd-12-1267-2019.pdf>`_). Where the non-linear formulation captures accelerated creep and shallow landsliding as the gradient approaches an effective angle of repose for loose granular material. It uses a truncated Taylor series formulation for soil flux and takes the following form:

.. math::

  \mathrm{q_h} = \mathrm{-D S \left[  1 + \left(\frac{S}{S_c}\right)^2 + \left(\frac{S}{S_c}\right)^4 + ... + + \left(\frac{S}{S_c}\right)^{2(N-1)}  \right] }

where :math:`\mathrm{S = −\nabla \eta}` is topographic gradient (positive downhill), :math:`\mathrm{D}` is the transport efficiency factor, and :math:`\mathrm{S_c}` is a critical gradient. The user specifies the number of terms :math:`\mathrm{N}` to be used in the approximation. Setting :math:`\mathrm{N = 0}` uses the full critical-slope law instead, :math:`\mathrm{q_h = -D S / (1 - (S/S_c)^2)}` (Roering et al., 1999), with :math:`\mathrm{S/S_c}` capped at 0.8 so the flux stays finite. The nonlinear flux rule results in convex-up topography for shallow slopes and transitions to linear hillslopes for steeper slopes (see `Barnhart et al. (2019) <https://gmd.copernicus.org/articles/12/1267/2019/gmd-12-1267-2019.pdf>`_).


The second approach uses a non-critical hillslope model following the work of `Wang et al. (2024) <https://www.sciencedirect.com/science/article/pii/S0169555X24001053>`_. This hillslope model is compatible with the existing linear and non-linear hillslope models and is capable of emulating topographic evolution under arbitrary hillslope gradients. It takes the following form:

.. math::

  \mathrm{q_h} = \mathrm{-D S^n}

:math:`\mathrm{n}` is a positive constant of the hillslope gradient exponent. When :math:`\mathrm{n=1}`, the equation simplifies to a linear hillslope model; when :math:`\mathrm{n>1}`, it becomes a non-linear hillslope model. 

**Coupling with rivers and resolution.** Fluvial incision and sediment routing act first in each step, then the diffusion acts on every land cell, channel cells included: what diffusion brings into a valley is deposited in the channel cells and removed by the next fluvial step (as eroded surface in the detachment-limited mode, as part of the routed load with ``G > 0``). A river is a line of single cells, so the diffusive flux delivered into it grows as the cells shrink and the balance between the two processes depends on the mesh resolution (Hergarten and Pietrek, 2023): with ``hillslopeKa: 0.2`` the steady channel steepness of an uplifted block rose from 30.5 to 66.4 (instead of 25) between 200 and 50 m spacing, while without diffusion it stayed at 25. Setting ``channelQ`` (m³/yr) removes this dependence: cells whose discharge reaches it are rivers and are held at their elevation during the diffusion solve (identity rows, like the outlets), so hillslopes grade to them and their slope is set by the fluvial law alone. The volume the hillslopes deliver to each channel cell, :math:`\mathrm{d = h_{old} - (A h)}` with the unmasked operator row :math:`\mathrm{A}` (or :math:`\mathrm{\Delta t}` times the flux divergence for the non-linear laws), is added to the routed sediment source of the same step: with ``channelQ`` and deposition on, the hillslope step runs between the fluvial incision and the sediment routing, so the rivers carry the hillslope supply in the step it is produced. With stratigraphy the routed source is the deposit-equivalent thickness of the eroded material: the supply is converted with the ratio of deposit-equivalent to in-situ thickness of what its upslope neighbours eroded, and split by their fine fraction and source classes (flux-weighted by their creep into the channel cell); a channel cell that would lose material keeps that loss, so the volume budget is exact up to the solver tolerance. With the soil model, whose creep is integrated by an adaptive TS, the channel rows are held fixed in its residual and Jacobian; the volume the non-channel cells lose is exactly what reached the channels, and it is shared among them in proportion to their inflow at the end of the step. With ``channelQ: 1.e6`` the channel steepness of the same test is 25.1, 25.2 and 25.4. Without ``channelQ``, choose the land diffusivity for the mesh resolution (see the user guide, *Changing the mesh resolution*).

**Discretisation.** On each Voronoi face the flux is the linear finite-volume flux :math:`\mathrm{D\,\Delta\eta/L}` multiplied by the law's factor :math:`\mathrm{q_h/(D S)}`, evaluated on the face average of the gradient magnitude :math:`\mathrm{|\nabla\eta|}` of the two cells (a Green-Gauss gradient on the Voronoi cell). Using the slope along the face's own edge instead would under-estimate :math:`\mathrm{S}` on every edge not aligned with the gradient and leave a steady ridge a few percent too high at any resolution. The implicit step is solved with a PETSc SNES (quasi-Newton L-BFGS, options prefix ``hillnl_``). All three laws are validated against their exact steady ridge profiles in ``benchmarks/test_hillslope_nonlinear.py``.

.. note::
  
  Since they share a common mathematical form, this last formulation can vary smoothly between linear and non-linear behaviors. Depending on the specific transport mechanisms involved, n is suggested to vary approximately between 1. and 3. (`Wang et al. (2024) <https://www.sciencedirect.com/science/article/pii/S0169555X24001053>`_).


Marine deposition
--------------------

In the marine realm, sediment transport is modelled through nonlinear diffusion equation. The rate of elevation change in the marine environment is governed by:


.. math::

  \mathrm{\frac{\partial \eta}{\partial t}} = \mathrm{\nabla \cdot \left( K_m(\eta) \nabla \eta \right)} + Q_{sr}

where :math:`\mathrm{K_m}` is the marine sediment transport coefficient (m2/yr), and :math:`\mathrm{Q_{sr}}` is the sediment flux coming at the river mouth. As the model progresses over time so does the shoreline position due to both offshore sedimentation and prescribed eustatic sea-level variations.

During a single time step, marine sediment transport is performed until all available sediment transported by rivers to the ocean have been diffused and the accumulations on these specific nodes remains below water depth or below a prescribed slope (i.e., clinoform slope) computed based on local water depth and distance to the nearest coastline.

The routed part of this step (river sediment carried down the marine flow directions, each cell keeping up to its clinoform capacity and passing the rest on) is computed in a single pass along the drainage order of each processor's part of the mesh: what a cell keeps depends only on the total it receives, not on the order the flux arrives in, so one pass gives the converged result of a cell-by-cell iteration to round-off (that iteration takes about 200 iterations a step on a 500,000-node margin, against one pass in serial and a few in parallel, one per partition boundary a sediment path crosses). When provenance tracers or several lithologies are routed the iteration is used (see below).

The transport coefficient depends on the thickness :math:`\mathrm{h_d}` of the fresh deposit, :math:`\mathrm{K_m(h_d) = K_{min} + K_m (1 - e^{-0.05 h_d})}` (with :math:`\mathrm{K_m}` = ``nonlinKm``, :math:`\mathrm{K_{min}} = 10^{-4}` m²/yr, and :math:`\mathrm{h_d}` set to zero below 0.1 m), and the equation is solved for the absolute surface (bed plus deposit) with an implicit finite-volume scheme. Across each cell face the coefficient is taken from the **higher** of the two cells, the one sediment moves out of. A cell carrying no fresh deposit therefore keeps only :math:`\mathrm{K_{min}}` and cannot shed its pre-existing bed into a neighbouring deposit. The ``picard`` integrator also limits supply: over a sub-step a cell cannot export more than the deposit it holds (its outgoing fluxes are scaled down when needed), so a thin deposit on a steep slope cannot cut into its bed on fine meshes. Every face flux is computed once, so the scheme conserves volume; the remaining small negative values are clipped, a final volume rescale corrects the difference (it should be close to 1), and the result does not depend on the number of processors.

Two time integrators are available (``marineSolver``). The default ``picard`` takes up to ``picardSub`` backward-Euler sub-steps (20 by default; their number is :math:`\mathrm{\lceil D / picardDiff \rceil}` with :math:`\mathrm{D = (K_m + K_{min})\,\Delta t\, \max_i \sum_j w_{ij}}` the largest diffusion number of the step, ``picardDiff`` 0.25 by default) with the coefficient lagged over ``picardIts`` iterations (2 by default), each a linear solve (done without assembling the matrix, by Jacobi sweeps, whenever the system is diagonally dominant enough: with the default ``picardDiff`` it always is). The ``ts`` option is an adaptive linearly-implicit Rosenbrock-W scheme (PETSc ``TS rosw``) whose stage systems are solved by GMRES with a GASM preconditioner; its error is controlled on the deposit thickness, not the absolute elevation. If the adaptive ``ts`` integrator fails (too many rejected steps), goSPL switches to ``picard`` for the rest of the run.

Before the diffusion, river sediment is routed across the sea floor along flow directions computed on a smoothed bathymetry whose depressions are filled by a priority flood. The fill starts at ``sea level + oFill``; on a global model it starts no lower than the deepest point of the smoothed surface plus 0.1 m, so the whole ocean floor drains to a few terminal sinks instead of hundreds of closed pockets. The fill runs in parallel: each processor floods its own part of the mesh and the passes are repeated across the partition boundaries until nothing changes, which gives bit for bit the surface of a serial fill on one processor (``GOSPL_MARINE_FILL=serial`` selects that one). Each cell keeps up to the volume below the clinoform surface and passes the rest downstream; this cascade is done in one pass along the drainage order instead of one matrix product per hop when no provenance or lithology columns are routed; with columns the hop-by-hop cascade is used, because it fills a cell pass by pass (material that arrives in fewer hops first) and that order sets the deposited composition. The environment variable ``GOSPL_OCEAN_SWEEP=0`` uses the hop-by-hop cascade in every case. The flow directions and the distance to the coast can be reused for several steps (``diffusion: marineRouteEvery``, 1 by default): the volumes are conserved, but the routing ignores the deposits laid since it was built, and on a 500,000-node margin one reused step moves the marine deposits by 3.3 m rms (27 % of the deposit), four reused steps by 7.3 m (36 %). A terminal sink keeps what reaches it. What it receives beyond its own room below the clinoform surface fills, flat from the bottom, the closed depression it lies in, on the surface after the rest of the routed deposit and up to the depression's sill (the bottom-up rule of the lake infill, volume conserved, the provenance and lithology columns moved with it); only what exceeds the sill volume stays on the sink. These depressions are those of a priority flood seeded at the true outlets only (the open edges of a flat model, the lowest point of a closed or global mesh), so an enclosed sea is one depression together with the land around it, and the deepest cell of an open ocean, a seed, keeps its deposit for the diffusion to spread. Without this an enclosed sea fed more than it holds (a rift floor just below sea level with a shallow ``oFill``, taking the load of its flanks) stacked the whole excess on its few sink cells.

No seafloor peaks from the routed deposits (optional)
----------------------------------------------------

The routed deposit can stand a single cell above all its neighbours: a terminal sink of the marine or
gravity-current network keeps everything it receives, so a narrow pit (a trench node) fills past its
rim, and a river-mouth cell filled up to sea level among much deeper neighbours keeps a step of tens of
metres that the marine diffusion is far too weak to remove at a coarse resolution (it would take a
diffusivity of about :math:`\mathrm{\Delta x^2 / T}`, 1,000 m\ :sup:`2`/yr for 10 km cells over 100 kyr).
Without a correction, on the 10 km present-day Earth mesh 165 such peaks grow in 100 kyr, up to 50 m
high (77 from gravity currents, among them 432 m of deposit in a Banda trench pit, 21 m above its
neighbours; 59 from the marine routing).

With ``diffusion: capPeaks: True`` the deposits are corrected before they are laid down
(``SEAMesh._capPeaks``): the marine deposit after the routing, again after the marine diffusion (which
spreads the deposit thickness, not along the seafloor slope, and lifts 5 cells a step above their
neighbours, up to 1 m, on the 10 km Earth mesh), and the gravity deposit on top of the diffused marine one. Let :math:`\mathrm{z_i = h_i + b_i + v_i / a_i}`
be the surface with the deposit :math:`\mathrm{v_i}` (m\ :sup:`3`) on the elevation :math:`\mathrm{h_i}`
and what is already laid this step :math:`\mathrm{b_i}`. With
:math:`\mathrm{p_i = \max(0, (h_i + b_i) - \max_{j \in N(i)} (h_j + b_j))}` the height of a cell above
its highest neighbour before the deposit (zero for a cell that was not a peak), a sea cell with an excess

.. math::

  \mathrm{e_i = \min\Big(\max\big(z_i - \max_{j \in N(i)} z_j - p_i, 0\big), \; v_i / a_i\Big) > 1\ mm}

gives the volume :math:`\mathrm{e_i a_i}` to its sea neighbours in proportion to their drop below it,
:math:`\mathrm{(z_i - z_j)^+ / \sum_k (z_i - z_k)^+}`. The passes are synchronous (every cell uses its
neighbours' values of the previous pass) and repeated until no cell has an excess (at most 1,000 passes).
A pit therefore fills up to its rim and spills over it, and a mouth cell passes its step to its
neighbours. A cell that was already a peak (a seamount, or a cell whose neighbours were eroded) keeps
its height above them but does not grow: its deposit goes to its flanks. The
volume is conserved exactly, only the deposit moves (never more than a cell holds), and every
composition column (provenance
classes, lithologies, the coarse and fine gravity routes) moves with the same fractions, so the fine and
class volumes stay conserved. On the gravity deposit, cells shallower than the bypass depth, open
outlets and eroding cells do not receive.

On the dual-lithology test sphere with gravity currents of 20 km run-out and 5 kyr steps, the marine
step built peaks of 22 to 51 m without the option and none above 1 mm with it. On the 10 km Earth mesh
(1 kyr steps, ``oFill: -1000``, ``sea: connected``) one step restarted from 10 kyr leaves no new peak
above 1 mm; the correction takes 1 or 2 passes per call and 4 s of a 95 s step on 8 processes (4 %),
and moves about 1 km\ :sup:`3` a step of the roughly 5,000 km\ :sup:`3` laid at sea. A seafloor cell can
still end above its neighbours by other processes, for instance when an island next to a cell filled
to sea level is eroded below sea level.

Gravity currents (optional)
---------------------------

With a ``gravity`` block, part of the river load reaching the sea travels as a gravity current. The equations are on :ref:`the gravity-current page <tech_gravity>`.
