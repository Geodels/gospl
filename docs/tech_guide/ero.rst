.. _ero:

==============================
Erosion and sediment flux
==============================

.. contents:: On this page
   :local:
   :depth: 1


Stream power law
------------------------------------

River incision, associated sediment transport and subsequent deposition are critical elements of landscape evolution models.

In goSPL, both **detachment** and **transport-limited** approaches are implemented. 

The detachment-limited hypothesis supposes that erosion is not limited by a transport capacity but instead by the ability of rivers to remove material from the bed. In the transport-limited case, the concentration of sediment in the flow hinders the erosive ability of the flow.

In both cases, the sediment erosion rate is expressed using a **stream power** formulation function of river discharge, precipitation, slope and upstream sediment flux (`Howard et al., 1994 <https://agupubs.onlinelibrary.wiley.com/doi/abs/10.1029/94JB00744%4010.1002/%28ISSN%292169-9356.TECTOP1>`_).


.. note::

  The proposed formulation differs from traditional ones in that it relates explicitly incision to precipitation following the approach described in `Murphy et al. (2016) <https://www.nature.com/articles/nature17449>`_. This modification allows to account for local climatic control of bedrock river incision induced by chemical weathering. Weathering is known to strongly contribute to erosion and to largely influence sediment load distributed to downstream catchments. Studies have shown that the physical strength of bedrock which varies with the degree of chemical weathering, increases systematically with local rainfall rate. The proposed formulation expresses in a simple mathematical form the following two feedbacks between chemical weathering and erosion:

  1. weathering tends to weaken bedrocks, increasing their erodibility.
  2. enhanced erosion rates exposes fresh rocks at the surface therefore contributing to increased weathering.


Detachment-limited
^^^^^^^^^^^^^^^^^^^^

Here we illustrate the approach implemented in goSPL based on the detachment-limited case with linear dependency on slope.

In this case, the volumetric entrainment flux of sediment per unit bed area :math:`\mathrm{E}` is of the following form:

.. math::

  \mathrm{E} =  \mathrm{\kappa P^d Q^m S^n}


where :math:`\mathrm{\kappa}` is the precipitation-independent sediment erodibility parameter, :math:`\mathrm{P}` the annual precipitation rate, :math:`\mathrm{d}` is a positive exponent, :math:`\mathrm{Q}=\bar{P}A` is the water discharge (computed in the :ref:`River Discharge <flow>` section with :math:`\mathrm{A}` the flow accumulation) and :math:`\mathrm{S}` is the river local slope. :math:`\mathrm{m}` and :math:`\mathrm{n}` are scaling exponents.  

In goSPL, :math:`\mathrm{\kappa}` is user defined and the coefficients :math:`\mathrm{m}` and :math:`\mathrm{n}` are set by default to 0.5 and 1 respectively (but could also be tuned).

.. note::

  **Duricrust armoring.** When the optional :ref:`groundwater / duricrust <groundwater>`
  module is active, the erodibility :math:`\mathrm{\kappa}` is **reduced at indurated
  cells** through the shared surface-erodibility hook: it is multiplied by
  :math:`(1 - \mathrm{armor\_max}\cdot duriF)`, where :math:`duriF \in [0,1]` is the
  induration degree of the capillary-fringe crust. A fully indurated cell therefore
  erodes up to ``armor_max`` (e.g. 10×) more slowly than bare rock, so a chemically
  hardened crust protects the surface beneath it — driving **relief inversion**
  (crusted highs persist while the surrounding bare terrain is lowered) and, when
  stratigraphy is on, resisting incision as buried crusts are exhumed. The same
  factor optionally armors the hillslope diffusivity. See :ref:`groundwater`.

In the detachment-limited case with default values of :math:`\mathrm{m}` and :math:`\mathrm{n}`, the elevation (:math:`\mathrm{\eta_i}`) will change due to local river erosion rate and is defined implicitly by:

.. math::

	\mathrm{\frac{\eta_i^{t+\Delta t}-\eta_i^t}{\Delta t}} =  \mathrm{-\kappa P^d_i \sqrt{Q_i} \frac{\eta_i^{t+\Delta t} - \eta_{rcv}^{t+\Delta t}}{\lambda_{i,rcv}}}

where :math:`\mathrm{\lambda_{i,rcv}}` is the length of the edges connecting the considered vertex to its receiver. Rearranging the above equation gives:

.. math::

  \mathrm{(1+K_{f,i|rcv}) \eta_i^{t+\Delta t} - K_{f,i|rcv} \eta_{i,rcv}^{t+\Delta t}} = \mathrm{\eta_i^t}

with the coefficient :math:`\mathrm{K_{f,i|rcv} = \kappa P^d_i \sqrt{Q_i} \Delta t / \lambda_{i,rcv}}`.


Matrix formalism
^^^^^^^^^^^^^^^^^^^^

In matrix form the system defined above  is equivalent to:

.. math::

  \mathrm{\boldsymbol\Gamma \boldsymbol\eta} \mathrm{^{t+\Delta t}} = \mathrm{\boldsymbol\eta} \mathrm{^{t}}


Using the example presented in the figure 1 in section :ref:`River Discharge <flow>` and considering the **multiple flow direction** scenario, the matrix system based on the receivers distribution is defined as:

.. math::
  \begin{align}
  \begin{bmatrix}
     \mathrm{\gamma_{1,1}} & - \mathrm{\gamma_{1,2}} & & - \mathrm{\gamma_{1,4}} & - \mathrm{\gamma_{1,5}} & & & & & \\
        &  \mathrm{\gamma_{2,2}} & - \mathrm{\gamma_{2,3}}  & - \mathrm{\gamma_{2,4}} & & & & & & \\
       &   &  \mathrm{\gamma_{3,3}} & & & & & -\mathrm{\gamma_{3,8}} & -\mathrm{\gamma_{3,9}} & \\
        &   & - \mathrm{\gamma_{4,3}}  &  \mathrm{\gamma_{4,4}} &  - \mathrm{\gamma_{4,5}} & - \mathrm{\gamma_{4,6}}& & -\mathrm{\gamma_{4,8}} & & \\
       &  & &&  \mathrm{\gamma_{5,5}} &  - \mathrm{\gamma_{5,6}} & & & & \\
       & & &  &&  \mathrm{\gamma_{6,6}} & & -\mathrm{\gamma_{6,8}} & & \\
       & & & & & - \mathrm{\gamma_{7,6}} &  \mathrm{\gamma_{7,7}} & -\mathrm{\gamma_{7,8}} & & \\
       & &  &  & &   &  &\mathrm{\gamma_{8,8}} & -\mathrm{\gamma_{8,9}} & \\
       & & & & & & &  & 1 &  \\
       & & & & & & - \mathrm{\gamma_{10,7}} & -\mathrm{\gamma_{10,8}} & -\mathrm{\gamma_{10,9}} &  \mathrm{\gamma_{10,10}}
  \end{bmatrix}
   \begin{bmatrix}
      \mathrm{\eta_1^{t+\Delta t}} \\
      \mathrm{\eta_2^{t+\Delta t}} \\
      \mathrm{\eta_3^{t+\Delta t}} \\
      \mathrm{\eta_4^{t+\Delta t}} \\
      \mathrm{\eta_5^{t+\Delta t}} \\
      \mathrm{\eta_6^{t+\Delta t}} \\
      \mathrm{\eta_7^{t+\Delta t}} \\
      \mathrm{\eta_8^{t+\Delta t}} \\
      \mathrm{\eta_9^{t+\Delta t}} \\
      \mathrm{\eta_{10}^{t+\Delta t}}
  \end{bmatrix}
  =  \begin{bmatrix}
      \mathrm{\eta_1^{t}} \\
      \mathrm{\eta_2^{t}} \\
      \mathrm{\eta_3^{t}} \\
      \mathrm{\eta_4^{t}} \\
      \mathrm{\eta_5^{t}} \\
      \mathrm{\eta_6^{t}} \\
      \mathrm{\eta_7^{t}} \\
      \mathrm{\eta_8^{t}} \\
      \mathrm{\eta_9^{t}} \\
      \mathrm{\eta_{10}^{t}}
  \end{bmatrix}\label{eq:SPACE8}
  \end{align}


with

.. math::
  \begin{array}{ccl}
    \mathrm{\gamma_{i,j}} & = &  \mathrm{w_{i,j}K_{f,i|j}} \qquad i \ne j \\
    \mathrm{\gamma_{1,1}} & = &  1 + \mathrm{\sum\limits_{j=2,4,5} w_{1,j}K_{f,1|j} } \\
    \mathrm{\gamma_{2,2}}  & = &1 +  \mathrm{\sum\limits_{j=3,4} w_{2,j}K_{f,2|j} } \\
    \mathrm{\gamma_{3,3}} & = &  1 + \mathrm{\sum\limits_{j=8,9} w_{3,j}K_{f,3|j} } \\
    \mathrm{\gamma_{4,4}} & = & 1 +  \mathrm{\sum\limits_{j=3,5,6,8} w_{4,j}K_{f,4|j} }\\
    \mathrm{\gamma_{5,5}}  & = & 1 +  \mathrm{ w_{5,6}K_{f,5|6} }  \\
    \mathrm{\gamma_{6,6}}  & = &  1 + \mathrm{ w_{6,8}K_{f,6|8}}  \\
    \mathrm{\gamma_{7,7}}  & = & 1 +  \mathrm{ \sum\limits_{j=6,8} w_{7,j}K_{f,7|j}} \\
    \mathrm{\gamma_{8,8}}  & = & 1 +  \mathrm{w_{8,9}K_{f,8|9}} \\
    \mathrm{\gamma_{10,10}}  & = &  1 + \mathrm{\sum\limits_{j=7,8,9} w_{10,j}K_{f,10|j}}
  \end{array}


The above system is **implicit** and the matrix is **sparse**. The `SciPy <https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.csr_matrix.html>`_ compressed sparse row matrix functionality is used here again to build  :math:`\mathrm{\boldsymbol\Gamma}` on each local domain. The SciPy matrix format (*e.g.* csr_matrix) is efficiently loaded as a `PETSc <https://www.mcs.anl.gov/petsc/>`_ Python matrix and the system is then solved in drainage order: each row depends only on the rows of its receivers, so one pass from the outlets upstream solves each processor's block exactly, used as the preconditioner of a ``fgmres`` solver (one iteration on one processor; see the drainage-order solve in :ref:`flow`). A block with a cycle falls back to ``fgmres`` with block Jacobi (ILU) preconditioning, with the vertices' elevation as initial guess.

**Sea level as a floor.** A cell under the sea (its depression-filled elevation at or below sea level) has no river incision. A cell above sea level at the start of a step that drains to the sea (its receivers are sea cells, or cells of this kind up the drainage) is not incised below sea level in that step: its elevation change stops 1 cm below sea level, for the linear, non-linear and soil stream power laws, with and without deposition (:math:`G`), and the eroded volume routed downstream follows the capped change. The capped cells are then set exactly to the floor: their elevation, rebuilt from the step-start elevation and the rate, would otherwise differ from cell to cell and between partitions by round-off, and the marine routing, which sends sediment to every lower neighbour however small the drop, would follow that round-off. The cap is 1 cm below sea level rather than at it, so the cell is clearly marine at the next step (at sea level, or at the 1 mm clinoform limit of the marine deposition, the next step would depend on round-off and on the partition). The implicit solve measures the slope to the receivers, and a cell that drains to the sea has sea-floor receivers that can be kilometres deeper. Without the floor, a reef top exposed by a lowstand as a one-cell island next to a deep slope would be cut 100 m below sea level in one 5 kyr step (:math:`n=2.5`, :math:`\kappa=7.7\times10^{-5}`), and cells of the 10 km global runs would lose up to 470 m in one lowstand. A cell that drains to a depression below sea level that is not the sea (a landlocked basin with ``sea: connected``) keeps its incision.

.. figure:: ../images/ero.png
   :scale: 50 %
   :align: center

   Flow accumulation patterns and associated erosion based on a radially symmetric surface defined with a central, high region and a series of distal low-lying valleys. Resulting topography after 100,000 years of evolution under uniform precipitation for the multiple flow direction algorithms. Patterns of flow accumulation after 20,000 and 50,000 years are presented as well as estimated landscape erosion at the end of the simulation time.

Transport-limited 
^^^^^^^^^^^^^^^^^^^^

An alternative method to the detachment-limited approach proposed above consists in accounting for the role played by sediment in modulating erosion and deposition rates. It follows the model of `Yuan et al, 2019 <https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2018JF004867>`_, whereby the deposition flux depends on a deposition coefficient :math:`G` and is proportional to the ratio between cell area :math:`\mathrm{\Omega}` and water discharge :math:`\mathrm{Q}=\bar{P}A`. 

The approach considers the local balance between erosion and deposition and is based on sediment flux resulting from net upstream erosion.  Here we illustrate the corresponding system of equation assuming a linear dependency on slope (:math:`\mathrm{m}` and :math:`\mathrm{n}` are set by default to 0.5 and 1 respectively).

.. math::

	\mathrm{\frac{\eta_i^{t+\Delta t}-\eta_i^t}{\Delta t}} =  \mathrm{-\kappa P^d_i \sqrt{Q_i} \frac{\eta_i^{t+\Delta t} - \eta_{rcv}^{t+\Delta t}}{\lambda_{i,rcv}}} + \mathrm{G' Q_{s_i} / \Omega_i}

where :math:`\mathrm{\lambda_{i,rcv}}` is the length of the edges connecting the considered vertex to its receiver and :math:`\mathrm{\Omega_i}` is the area (voronoi) of the node :math:`i`. 

:math:`\mathrm{Q_{s_i}}` is the upstream incoming sediment flux in m3/yr and :math:`\mathrm{G'}` is equal to :math:`\mathrm{G \Omega_i / \bar{P}A}`. :math:`\mathrm{G'}` is dimensionless, so the deposition coefficient :math:`\mathrm{G}` has the units of a precipitation rate (m/yr): with :math:`\mathrm{\bar{P}A}` in m3/yr and :math:`\mathrm{\Omega_i}` in m2, :math:`\mathrm{G' = G/\bar{P}}` where :math:`\mathrm{\bar{P}}` is the rain rate.

The upstream incoming sediment flux is obtained from the total sediment flux :math:`\mathrm{Q_{t_i}}` where:

.. math::

	\mathrm{Q_{t_i}^{t+\Delta t} - \sum_{ups} w_{i,j} Q_{t_u}^{t+\Delta t}}= \mathrm{(\eta_i^{t} - \eta_i^{t+\Delta t}) \frac{\Omega_i}{\Delta t}}

which gives:

.. math::

	\mathrm{Q_{s_i}} = \mathrm{Q_{t_i}} - \mathrm{(\eta_i^{t} - \eta_i^{t+\Delta t}) \frac{\Omega_i}{\Delta t}}

This system of coupled equations is solved implicitly using PETSc by assembling the matrix and vectors using the nested submatrix and subvectors and by using the ``fieldsplit`` preconditioner combining two separate preconditioners for the collections of variables. 

The ``TFQMR`` (transpose-free QMR (quasi minimal residual)) KSP solver is used to solve the coupled system with sub KSPs set to ``preonly`` and preconditioner set to ``hypre``. (See PETSC documentation for more details about the solver and preconditoner options and settings).

.. note::

   **The deposition coefficient is discharge-dependent**, so it couples directly
   to the water budget. The dimensionless coefficient that controls how much of
   the through-going sediment is dropped at a cell is
   :math:`\mathrm{G' = G\,\Omega_i / \bar{P}A}` — it grows as the discharge
   :math:`\mathrm{\bar{P}A}` (the flow-accumulation field) **decreases**. When
   :ref:`evaporation <evaporation>` is enabled the discharge is reduced (and, in
   the *losing-stream* mode, can fall to zero downstream), so a transport-limited
   river that is drying out simultaneously **erodes less**
   (:math:`\mathrm{\propto (\bar{P}A)^m}`) and **deposits more**
   (:math:`\mathrm{\propto 1/\bar{P}A}`). This reproduces the expected
   source-to-sink signature of arid / endorheic systems — aggradation, alluvial
   and terminal fans where the stream loses its transport capacity — with the
   remaining load routed on to the terminal depression or the sea. The same
   discharge-dependent deposition law is used in all three eroders (the linear
   ``spl``, the non-linear-slope ``nlSPL``, and the soil-aware ``soilSPL``), so
   the behaviour is consistent whether or not ``n`` differs from 1 or soil is
   tracked.

   :math:`\mathrm{G'}` is **capped just below 1** (at 0.99) — this is a purely
   numerical safeguard that keeps the :math:`\mathrm{(1-G')}` elevation block of
   the coupled system non-singular; it is *not* a deposition limiter. The
   implicit solve and the bounded incoming sediment flux
   :math:`\mathrm{Q_{s_i}}` keep deposits mass-conserving as long as the cap
   is rarely reached. When :math:`\mathrm{G}` is large compared with the
   rainfall, the cap is reached over a large part of the land: the coupled
   block then approaches singularity, the solve slows down from step to step
   and a single-cell elevation spike can form. Keep
   :math:`\mathrm{G \lesssim \bar{P}/2}` (rain in m/yr), a rule that does not
   depend on the mesh resolution.

   The coupled system is solved with a Schur-complement field split whose
   blocks are both direct: an exact per-rank LU on the routing block (a
   permuted triangular matrix) and a single GASM preconditioner pass on the
   elevation block. The block settings go through the PETSc options database
   (prefix ``spl_ed_``), so they can be overridden from the command line.

   With a non-linear slope law (:math:`\mathrm{n \neq 1}`) the same equation
   is non-linear in the elevation. It is solved by Newton's method: the Jacobian of the slope term,
   :math:`\mathrm{n\,\kappa P^d (\bar{P}A)^m S^{n-1}}` times the slope
   coefficients of each receiver, has the structure of the linear erosion
   matrix, so each Newton iteration is one solve of the coupled system above
   with that Jacobian in place of the erosion matrix, followed by a
   backtracking line search. It takes 2 iterations for
   :math:`\mathrm{n = 1.5}` and 5 to 8 for :math:`\mathrm{n = 0.8}` on a
   370,830-node global mesh with a 50 kyr step, where the quasi-Newton SNES
   (``spl: solver: qn``) takes 300 to 500 (the erosion step takes 0.5 s
   instead of 15 to 20 s on 4 processors, for the same solution). That
   solver is also Newton's fallback (:ref:`solvers`).


Dynamic soil
^^^^^^^^^^^^^

goSPL could also simulate **dynamic soil production and transport**. In this case, the implementation tracks a layer of regolith (defined as unconsolidated and potentially mobile sediment, such as soil or alluvium) in combination with sediment entrainment–deposition erosion law. 

.. note::
  
  In this case, the **SPACE** model of `Shobe et al. (2017) <https://gmd.copernicus.org/articles/10/4577/2017/>`_ is used in place of entrainment–deposition law. As described in the **BasicHySa** governing equations from Terrainbento (Appendix B20 from `Barnhart et al. (2019) <https://gmd.copernicus.org/articles/12/1267/2019/gmd-12-1267-2019.pdf>`_).


Following `Barnhart et al. (2019) <https://gmd.copernicus.org/articles/12/1267/2019/gmd-12-1267-2019.pdf>`_), the governing equations can be summarized as:


.. math::

	\mathrm{\eta} = \mathrm{H + \eta_b} 

	\mathrm{\frac{\partial H}{ \partial t}} = \mathrm{P_0 e^{- H/H_s} - \kappa_s Q^m S^n (1-e^{-H/H_\star}) - \nabla \cdot {q_{h}} + G' Q_{s_i} / \Omega_i} 

	\mathrm{\frac{\partial \eta_b}{ \partial t}} = -\mathrm{P_0 e^{- H/H_s} - \kappa_b Q^m S^n e^{-H/H_\star}}

with :math:`H` the soil thickness and :math:`\eta_b` the bedrock elevation. :math:`\mathrm{P_0}` is the soil production maximum rate, :math:`\mathrm{H_s}` the soil production decay depth, and :math:`\mathrm{H_\star}` the roughness length scale. In addition we differentiate erodibility coefficients :math:`\kappa_b` and :math:`\kappa_s` for bedrock and soil respectively.

**Temperature-dependent production.** With a surface temperature, given as a map (``soil: tempMap``) or computed by the MINOTAUR climate emulator (``minotaur:``, :ref:`coupling_minotaur`), the production rate follows Norton et al. (2013, Eq. 8):

.. math::

	\mathrm{P_0} \rightarrow \mathrm{a_0\, P\, \exp\left[ \frac{E_a}{R_g} \left( \frac{1}{T_{ref}} - \frac{1}{T} \right) \right]}

with :math:`\mathrm{a_0}` the input ``maxProd`` (then a production per metre of rain), :math:`\mathrm{P}` the local rainfall (m/yr), :math:`\mathrm{E_a}` the activation energy (``activation``, J/mol), :math:`\mathrm{R_g} = 8.314` J/mol/K, :math:`\mathrm{T_{ref}}` the reference temperature (``tempRef``) and :math:`\mathrm{T}` the annual-mean surface temperature, both in kelvin. The same factor :math:`\mathrm{\exp[E_a/R_g (1/T_{ref} - 1/T)]}` scales the duricrust weathering supply (``weather_Ea``). With MINOTAUR, :math:`\mathrm{T}` is recomputed from the evolving surface every ``interval``: the emulator reads the geography (elevation above sea level, land-sea mask, ice fraction) on a regular 2 degree grid, encodes it into a latent state under the CO2 and solar constant of the time, and its point-wise decoder answers at every node with that node's own elevation, mask and ice fraction, so the temperature follows the mesh's relief (83 % of the WorldClim temperature variance below 2 degrees on the 10 km present-day Earth).

The top soil layer is subject to diffusion :math:`\mathrm{q_{h}}` and follows:

.. math::

	\mathrm{q_{h}} = \mathrm{-D \left(1 -  e^{-H/H_0} \right) \nabla \cdot {\eta}}

with :math:`\mathrm{H_0}` the soil transport decay depth for non-linear diffusion and :math:`\mathrm{D}` the coefficient of diffusion. This creep is integrated over the step by lagged-diffusivity (Picard) backward Euler: the step is split into sub-steps, and in each the diffusivity :math:`\mathrm{D(1-e^{-H/H_0})}` is frozen and the linear system :math:`\mathrm{(I + \Delta t_{sub} L) \eta^{k+1} = \eta^k}` solved (:math:`\mathrm{L}` the finite-volume operator of the creep, the one of the ``ts`` scheme's residual). The error is the first-order time error of the sub-steps and is set by how much the surface, hence the soil thickness and the diffusivity, changes in one sub-step: the number of sub-steps is the explicit creep change over the step divided by ``creepDz`` times :math:`\mathrm{H_0}` (0.2 by default), and at least the diffusion number over ``creepDiff`` (0.25). On the soil_generation example (228,573 nodes, 5 kyr steps, up to 9 m of creep a step with 0.5 m of soil) this gives 56 to 77 sub-steps, and the creep is within 0.75 to 1.1 % rms of a tight reference (an adaptive scheme with an absolute tolerance of 1 µm), like the adaptive ``ts`` scheme (0.86 to 1.24 %), in 0.4 to 0.7 s a step instead of 1.2 to 1.4 s on 4 processors; a 1 % change of D moves the creep by 1.1 %. With one sub-step (the diffusion number alone) it is 32 to 39 % off. On the 10 km global mesh (5.9M nodes, 50 kyr steps, 6 processors) the first three steps take 13 to 29 sub-steps, 3 to 6 s, and are within 1.9 to 2.6 % of the reference, against 4.6 to 6.0 % and 16 to 42 s for the adaptive scheme, which gave up in the third step after 1289 s. The adaptive Rosenbrock scheme (PETSc ``TS rosw``, ``soil: creepSolver: ts``) failed every step from the third on in the 10 km global runs at 48 to 192 processors (its stage solves did not converge, and neither did a backward-Euler Newton fallback), and spent most of the step in those failed solves; it switches to the Picard creep when it gives up (:ref:`solvers`).

**Solving the soil-aware incision.** Each step solves the implicit residual

.. math::

   \mathrm{F_i(\eta) = (1-f_i)(\eta_i - \eta_i^t) + \Delta t\, c_i(H_i)\, Q_i^m S_i^n - f_i \Delta t\, Q_{t,i} / \Omega_i = 0}, \qquad \mathrm{c_i = \kappa_b e^{-H_i/H_\star} + \kappa_s (1 - e^{-H_i/H_\star})}

where :math:`\mathrm{H_i}` is the soil thickness at the end of the step (the start thickness plus the elevation change, then the production) and :math:`\mathrm{Q_{t,i}}` the sediment flux from upstream (with deposition, :math:`\mathrm{G > 0}`). It is solved by Newton's method with its analytic Jacobian: the slope derivatives on the receiver stencil and the derivative of the erodibility as the soil thins, :math:`\mathrm{c_i' = (\kappa_s - \kappa_b)\, e^{-H_i/H_\star} (\partial H_i/\partial \eta_i) / H_\star}`. The Jacobian has the structure of the linear stream power law matrix, so each Newton step is one drainage-order solve, or, with deposition, one solve of the coupled elevation and sediment-flux system used for the linear law (the flux carries the dependence on the upstream elevations); a backtracking line search keeps the residual decreasing. At the start of a step bare-bedrock cells sit exactly on the clip of the soil thickness (:math:`\mathrm{H = 0}`), where the derivative is one-sided (1 if the cell will receive a deposit, 0 if it erodes); when the Newton direction does not reduce the residual there, the iteration is retried with the erodibility frozen at the current state (a Picard step), which does not depend on that derivative. Where the erodibility switches from the soil to the bedrock value within a step (rivers cutting tens of metres through a 1 m soil in a 50 kyr step) the residual is sharply non-linear: Newton converges in 4 to 5 iterations on a regional margin and in about 15 on a global mesh. The alternatives ``soil: solver: ngmres`` (PETSc's ``ngmres`` over Richardson steps) and ``qn`` solve the residual without a Jacobian: on a 370,830-node global mesh ``ngmres`` stalls at 500 iterations every step, each with a sediment-routing solve, and takes up to 350 s a step (2.4 s for the same model without soil); Newton takes about 6 s and agrees with it to the SNES tolerance (1 mm) where it converges. These solvers are also Newton's fallback (:ref:`solvers`).


Sediment entrainment
------------------------

Once the erosion rates have been obtained, the sediment flux moving out at every node :math:`\mathrm{Q_s^{out}}`  equals the flux of sediment flowing in plus the local erosion rate. :math:`\mathrm{Q_s^{out}}` takes the following form:

.. math::

   \mathrm{Q_s^{out}} = \mathrm{Q_s^{in} + E \Omega}

:math:`\mathrm{\Omega}` is the voronoi area of the considered vertex.

The solution of the above equation requires the calculation of the incoming sediment volume from upstream nodes :math:`\mathrm{Q_s^{in}}`.  At node :math:`\mathrm{i}`, this equation is equivalent to:

.. math::

   \mathrm{q_{s,i}} = \mathrm{e_{i} + \sum_{d=1}^{N_d}q_{s,d}}


where :math:`\mathrm{e_{i} = E_{i} \Omega_i}` and :math:`\mathrm{N_d}` is the number of donors. Assuming that river sediment concentration is distributed in a similar way as the water discharge we write the following set of equalities for our example:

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
      \mathrm{q_{s,1}} \\
      \mathrm{q_{s,2}} \\
      \mathrm{q_{s,3}} \\
      \mathrm{q_{s,4}} \\
      \mathrm{q_{s,5}} \\
      \mathrm{q_{s,6}} \\
      \mathrm{q_{s,7}} \\
      \mathrm{q_{s,8}} \\
      \mathrm{q_{s,9}} \\
      \mathrm{q_{s,10}}
  \end{bmatrix}
  =  \begin{bmatrix}
      \mathrm{e_1} \\
      \mathrm{e_2} \\
      \mathrm{e_3} \\
      \mathrm{e_4} \\
      \mathrm{e_5} \\
      \mathrm{e_6} \\
      \mathrm{e_7} \\
      \mathrm{e_8} \\
      \mathrm{e_9} \\
      \mathrm{e_{10}}
  \end{bmatrix}
  \end{align}

It is worth noting that in this system, the matrix **W** is the same as the one proposed for the :ref:`River Discharge <flow>` and therefore does not have to be built.  As for the previous system, this one is solved using the `PETSc <https://www.mcs.anl.gov/petsc/>`_ solver previously defined to find the :math:`\mathrm{q_{s,i}}` values implicitly.

