.. _surfproc:

=================================
Surface processes  parameters
=================================

.. contents:: On this page
   :local:
   :depth: 1


Stream Power Law parameters
---------------------------

.. grid:: 1
    :padding: 3

    .. grid-item-card::  
                
        **Declaration example**:

        .. code:: yaml

            spl:
                K: 3.e-8
                d: 0.42
                m: 0.4
                n: 1.0
                G: 1.

        This part of the input file define the parameters for the fluvial surface processes based on the *Stream Power Law* (SPL) and is composed of:

        a. ``K`` representing the erodibility coefficient which is scale-dependent and its value depend on lithology and mean precipitation rate, channel width, flood frequency, channel hydraulics. It is used in the SPL law: :math:`E = K (\bar{P}A)^m S^n`

        The following parameters are **optional**:

        b. Studies have shown that the physical strength of bedrock which varies with the degree of chemical weathering, increases systematically with local rainfall rate. Following `Murphy et al. (2016) <https://doi.org/10.1038/nature17449>`_, the stream power equation could be adapted to explicitly incorporate the effect of local mean annual precipitation rate, P, on erodibility: :math:`E = (K_i P^d) (\bar{P}A)^m S^n`. ``d`` (:math:`d` in the equation) is a positive exponent that has been estimated from field-based relationships to 0.42. Its default value is set to 0.0
        c. ``m`` is the flow accumulation coefficient from the SPL law: :math:`E = K (\bar{P}A)^m S^n` and takes the default value of 0.5.
        d. ``n`` is the slope coefficient from the SPL law: :math:`E = K (\bar{P}A)^m S^n` and takes the default value of 1.0.
        e. ``G`` deposition coefficient (m/yr, the units of a precipitation rate) for continental domain when accounting for sedimentation rate in the SPL following the model of `Yuan et al, 2019 <https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2018JF004867>`_. The fraction of the incoming sediment load deposited in a cell is the dimensionless ``G' = G·Ω/(P̄A)`` = ``G/P̄``, with ``P̄A`` the discharge (m³/yr), ``Ω`` the cell area (m²) and ``P̄`` the rain rate (m/yr), so ``G`` is compared with the rainfall. The default value is 0.0 (purely detachment-limited model).

        .. tip::

            Choose ``G`` from the rainfall: keep ``G`` at or below about **half the typical rain rate in m/yr** over land (``G ≲ rain/2``; for example ``G: 0.1`` for rain mostly above 0.2 m/yr). The rule does not depend on the mesh resolution. The deposition term grows as ``G/rain``, and where it reaches the 0.99 cap (see :ref:`ero`) the coupled erosion-deposition system becomes nearly singular: the solve slows down step after step and can produce a single-cell elevation spike. With ``-v``, a growing "Solve SPL accounting for sediment deposition" time and ``zprobe`` lines reporting many cells at the cap are the warning signs.

        .. tip::

            **Changing the mesh resolution.** Keep ``K``, ``G`` and the diffusion coefficients (``nonlinKm``, ``hillslopeKa``/``Km``) when you refine or coarsen a mesh. ``K`` is not rescaled: drainage area is in m², so along channels, where flow converges, the erosion rate at a given area and slope is the same on any mesh. On hillslopes and ridges, where the multiple-flow-direction routing spreads flow across cells, a cell's flow accumulation scales with the cell size, so the same ``K`` erodes them less on a finer mesh (by about ``0.5^m`` per halving of the cell size). The total sediment yield can therefore change, also because a channel is one cell wide and the resolved slopes differ. To match yields between two meshes, compare the first-step marine supply (``Marine excess`` with ``-v``) and the lake infill on both, then scale ``K`` by their ratio. ``G`` does not depend on the cell size (the deposited thickness ``G·Q·dt/(P·A)`` has no area left in it), and ``nonlinKm`` is a physical diffusivity in m²/yr. The ``picard`` marine sub-steps should grow with resolution, as below.

            **The land hillslope diffusivity (``hillslopeKa``) is the exception.** Hillslope diffusion also acts on the channel cells, which are one cell wide, so the flux the neighbouring cells deliver into a river grows as the cells shrink and steepens the channels more on finer meshes. In a test (20 x 20 km block uplifted at 1 mm/yr, ``K: 4.e-5``, ``m: 0.5``, steady state), the channel steepness was 25 (= U/K) at 200, 100 and 50 m spacing without diffusion, but 30.5, 41.6 and 66.4 with ``hillslopeKa: 0.2`` (mean elevation 77, 121 and 203 m). Set ``channelQ`` to remove this effect: with ``channelQ: 1.e6`` the channel steepness of the same test was 25.1, 25.2 and 25.4 at the three spacings (mean elevation 70, 87 and 116 m). Without it, choose ``hillslopeKa`` for the resolution of the mesh you use and check that the channel steepness is not inflated; values measured at the hillslope scale (about 0.01 m²/yr) are a reasonable start on fine meshes.

        When ``n`` is **not** equal to 1.0 the SPL is non-linear (the linear ``n == 1`` case uses a direct Krylov solve and needs none of the controls below). With deposition (``G > 0``) it is solved by Newton's method (the default), with a PETSc ``SNES`` as its fallback; its behaviour can be tuned (all optional):

        f. ``solver`` selects the solver: ``'newton'`` (default: Newton with the analytic Jacobian, each iteration one coupled erosion-deposition solve), ``'qn'`` (limited-memory quasi-Newton / L-BFGS) or ``'ngmres'``; with ``'newton'`` the SNES pair is the fallback, with ``'qn'`` or ``'ngmres'`` the other one is,
        g. ``newtonMaxIter`` is the maximum number of Newton iterations (default ``50``),
        h. ``rtol`` / ``atol`` are the relative / absolute convergence tolerances on the residual (default ``1.e-6``),
        i. ``maxIter`` is the maximum number of SNES iterations (default ``500``) and ``pcType`` the preconditioner of the ``ngmres`` solver (default ``'hypre'``).

        .. tip::

            Newton converges in 2 iterations for ``n = 1.5`` and 5 to 8 for ``n = 0.8`` on a 370,830-node global mesh with a 50 kyr step, where ``'qn'`` needed 300 to 500 iterations (each with a sediment-routing solve): the erosion step went from 15 to 20 s to about 0.5 s on 4 processors, for the same solution (within 2 mm, the SNES tolerance). If the Newton solve does not converge, goSPL retries the step with the SNES solvers before continuing.


Hillslope and marine deposition parameters
-------------------------------------------

.. grid:: 1
    :padding: 3

    .. grid-item-card::  
                
        **Declaration example**:

        .. code:: yaml

            diffusion:
                hillslopeKa: 0.02
                hillslopeKm: 0.2
                nonlinKm: 500.0
                Gmar: 1.0
                clinSlp: 5.e-5

        Hillslope processes in goSPL is defined using a classical *diffusion law* in which sediment deposition and erosion depend on slopes (*simple creep*). The marine deposition of freshly deposited sediments by rivers is obtained using a non-linear diffusion and the following parameters can be tuned based on your model resolution:

        a. ``hillslopeKa`` is the diffusion coefficient for the aerial domain,
        b. ``hillslopeKm`` is the diffusion coefficient for the marine domain,
        c. ``nonlinKm`` is the transport coefficient of freshly deposited sediments entering the ocean from rivers (non-linear diffusion),
        d. ``Gmar`` is a dimensionless deposition coefficient for marine domain,
        e. ``clinSlp`` is the maximum slope of clinoforms (needs to be positive), this slope is then used to estimate the top of the marine deposition based on distance to shore.
        f. ``channelQ`` (optional, m³/yr) is the discharge above which a land cell is a river: such cells are held fixed by the hillslope diffusion, and the material the hillslopes deliver to them joins the river load of the same step instead of filling the channel (with this option the hillslope step runs between the river incision and the sediment routing). With a rainfall ``P`` (m/yr), ``channelQ / P`` is a drainage area (for example ``channelQ: 1.e6`` with 1 m/yr of rain marks cells draining more than 1 km² as rivers). Recommended whenever ``hillslopeKa`` is not negligible, because it makes the channels independent of the mesh resolution (see below). Works with stratigraphy, dual lithology, provenance (the supply carries the fine fraction and source classes of the eroded hillslope material) and the soil model.

            **Choosing** ``channelQ``. It is the discharge (the ``FA`` output, m³/yr) at a channel head, i.e. a channel-head drainage area times the rainfall: ``channelQ = A_c × P``. (1) Start from a channel-head area: natural channel heads drain about 10⁴ to 10⁶ m² depending on climate, lithology and vegetation; 1 km² with 1 m/yr of rain gives ``channelQ: 1.e6``. (2) Keep ``A_c`` at least about ten cell areas on the coarsest mesh you will use (``A_c ≥ 10 Δx²``; 0.4 km² at 200 m spacing), so every valley side keeps several hillslope cells; the same value then gives the same channels on every mesh. (3) Because the threshold is a discharge, channels start at smaller areas where it is wetter (and groundwater baseflow counts). (4) Check the mask on a first output: the cells with ``FA ≥ channelQ`` should outline the valley network you expect. Too small (close to one cell area) and nearly every cell is a river, leaving diffusion only on the ridges; too large and the smaller valleys are still filled by the hillslopes, so their steepness depends on the resolution again. (5) On a regular mesh with uniform rain the discharge only takes multiples of the cell area times the rain (2500 m³/yr for 50 m cells and 1 m/yr): do not set ``channelQ`` exactly on such a multiple, or round-off decides which cells are rivers and runs on different numbers of processors diverge (a value such as ``1.0133e5`` instead of ``1.e5`` avoids it). The :examples:`hillslope_channels <Local-examples/hillslope_channels>` example of goSPL-examples runs the uplifted-block test at 200, 100 and 50 m with and without ``channelQ`` (channel steepness 30.5, 40.7 and 65.7 m without it, 25.1, 25.2 and 25.4 m with it, for U/K = 25 m).

        The following parameters tune the **marine** non-linear diffusion solver:

        f. ``tsSteps`` is the maximum number of internal time-steps the adaptive controller may take per goSPL step (default: 2000). Increase if the verbose log shows many rejected steps,
        g. ``offshore`` is the distance offshore (m) beyond which the clinoform-distance cap is no longer applied (default: 1.0e7),
        h. ``oFill`` is a depth (m, negative) **relative to sea level** below which the priority-flood algorithm is not applied — used to skip deep ocean cells (default: -6000.0). The cut-off elevation is ``sea level + oFill``, so with a sea level of 0 the value reads directly as an elevation, but on a model with a deep datum (e.g. ``sea: position: -2200``) an ``oFill`` of ``-1500`` means ``-3700`` m, not ``-1500`` m. Keep it well **below** sea level: the depression fill and the marine flow-direction surface are only smoothed at or above this cut-off, so a value above sea level leaves every bathymetric pocket on the shelf in place and sediment gets trapped at the coast. On a **global** (spherical) model the marine flow-direction fill also starts no lower than the deepest point of the smoothed seafloor (plus 0.1 m), so an ``oFill`` deeper than the deepest ocean has no further effect and the whole ocean floor is filled; lowering ``oFill`` is not needed to route river sediment into the deep basins. **On a global model you do not need to set** ``oFill`` **at all**: the default works. It matters on flat (regional) models, and on any model whose sea level is far from the mesh's deepest point. With **gravity currents** (``gravity:``), however, the default fills the deep basins of a global model (Mediterranean, Gulf of Mexico, Tasman Sea) up to their spill, and the currents cross the filled surface in straight lines: on the 10 km present-day Earth mesh ``oFill: -1000`` let them follow the bathymetry into the basins (with ``-200`` nearly the same result, and the same cost). Without ``sea: connected``, ``oFill`` also sets where the depression fill of the rivers starts, so a landlocked basin deeper than ``sea level + oFill`` (the Caspian floor is about 1,000 m below sea level) becomes sea: set ``sea: connected: True`` with a shallow ``oFill``.

        *Optional: marine/lake diffusion solver*

        .. code:: yaml

            diffusion:
                # ... above keys ...
                marineSolver: picard   # 'picard' (default) | 'linear' | 'ts'
                picardSub: 20          # maximum number of sub-steps
                picardDiff: 0.25       # target diffusion number per sub-step (0: always picardSub)
                picardIts: 2

        By default the marine and lake non-linear diffusion uses a **lagged-diffusivity** backward-Euler scheme (``marineSolver: picard``): it takes ``picardSub`` sub-steps over the goSPL step (default 20), freezing the diffusivity within each and solving the resulting *linear* system with ``picardIts`` Picard updates (default 2). Each solve is linear (no non-linear stalls or step rejections). The alternative ``marineSolver: ts`` integrates the non-linear diffusion with an adaptive PETSc time-stepper (``rosw``). On a 190,000-node regional margin, ``picard`` with 20 sub-steps took 68 % of the ``ts`` step and its deposits were within 1.4 % (rms) of ``ts``; with 10 sub-steps it was faster (51 %) but 9 % off, and the ``ts`` time grows faster with the mesh size. The diffusion number of a sub-step grows as ``1/dx²``, so when you refine the mesh scale ``picardSub`` by about ``(dx_old/dx_new)²`` to keep the same accuracy (about 4× per halving of the cell size); use ``ts`` when you need the error-controlled solution. All solver choices and their settings are on the :ref:`solvers page <solvers>`.

        The number of sub-steps follows the diffusion number of the step: ``D = (nonlinKm + 1e-4) * dt * max_i sum_j w_ij``, with ``w_ij`` the finite-volume face weights of the marine cells (about ``4 / dx^2``), sets ``ceil(D / picardDiff)`` sub-steps, at least 1 and at most ``picardSub``. Coarse meshes or short time steps therefore take a few sub-steps, fine meshes or long steps up to ``picardSub``. With the default ``picardDiff: 0.25`` the deposit of one step differs from a 40-sub-step solution by about 0.25 % rms and at most 1 m on deposits up to 100 m (500,000-node margin, 141 m cells, ``D = 2``: 8 sub-steps instead of 20). Measured on that margin: ``picardDiff`` 0.1 gives 0.07 % (20 sub-steps), 0.5 gives 0.5 % (4), 1 gives 0.9 % (2). ``picardDiff: 0`` always takes ``picardSub`` sub-steps.

        ``marineSolver: linear`` takes a single backward-Euler step per goSPL step with the diffusivity frozen at the routed deposit (the Picard solver with one sub-step and one iteration): the cost of one linear solve, as in FastScape's marine diffusion, but about 3 % rms deposit error from one step on the same margin, with local errors of tens of metres where thick deposits build. Use it for quick exploratory runs.

        *Optional: reuse of the marine routing*

        .. code:: yaml

            diffusion:
                # ... above keys ...
                marineRouteEvery: 1    # rebuild the marine routing every N steps (default 1)

        The river sediment that reaches the sea is routed across the shelf and slope along flow directions computed on a smoothed, depression-filled copy of the seafloor, which takes about a sixth of the step on a regional margin (0.2 s of 1.25 s on 500,000 nodes and 4 ranks). With ``marineRouteEvery: N`` (a whole number >= 1) these directions and the distance to the coast are computed every ``N`` steps and reused in between (not with ``Gmar > 0`` on a global mesh, where they are rebuilt every step). The volumes are conserved, but the routing then ignores the deposits of the steps since it was built, and river-mouth deposits that fill to sea level change where the next sediment goes: on the 500,000-node margin the marine deposits after the first step with a one-step-old routing differed by 3.3 m rms from the default (27 % of the deposit, four times the effect of a 1 % change of the erodibility ``K``), growing to 7.3 m (36 %) after four reused steps with ``N = 5``. The saving is 7 % of the step with ``N = 2`` and 13 % with ``N = 5``. Keep the default unless the marine deposits of a step are thin compared with the water depth.

        *Optional: no seafloor peaks from the routed deposits*

        .. code:: yaml

            diffusion:
                # ... above keys ...
                capPeaks: True    # default False

        A routed marine or gravity-current deposit can stand one cell above all its neighbours: a closed seafloor pit (a trench node) that receives the end of a sediment path keeps everything and fills past its rim, and a river-mouth cell filled to sea level among much deeper neighbours keeps a step the marine diffusion cannot remove on a coarse mesh. On the 10 km present-day Earth mesh such single-cell peaks reached 50 m after 100 kyr. With ``capPeaks: True`` the part of a deposit that would lift a sea cell above all its neighbours goes to its lower sea neighbours instead (the pit fills up to its rim and spills), with its composition; the volume is conserved exactly, and a cell that is already a peak (a seamount) keeps its height above its neighbours but does not grow. Recommended on global and regional meshes with gravity currents or deep closed basins (with a shallow ``oFill`` there are many). See :ref:`the technical guide <hill>` (No seafloor peaks from the routed deposits).

        If the adaptive ``ts`` solver gives up during a run (too many rejected internal steps, typically with km-thick river-mouth deposits over steep slopes on a global mesh), goSPL prints a warning and switches to the ``picard`` solver for the rest of the run instead of stopping (it uses ``picardSub``/``picardIts``, or their defaults).

        Both solvers move only freshly deposited sediment: across each cell face the diffusivity is taken from the higher of the two cells, so a cell without new deposit cannot lose its pre-existing bed. The ``picard`` solver also limits each cell's export over a sub-step to the deposit it holds, which matters on fine meshes (cells of ~10 km or less) where a thin deposit on a steep slope could otherwise cut into its bed; **use** ``picard`` **on fine global meshes** (``ts`` has no such limit). With ``-v`` the log prints ``Marine diffusion mass rescale``, a final volume correction that should read close to 1. A value far from 1 indicates a problem worth reporting.

        .. note::

           The ``picard`` solver has been **validated on a production earth model**: its marine deposit distribution matches the adaptive ``ts`` time-stepper closely (a few percent on the deposit geometry) while running roughly 5–8× faster on the marine diffusion. Use ``ts`` when you need the error-controlled solution.

        The following parameters control how partial-fill deposition in **inland depressions** is distributed (see :ref:`dep`):

        .. code:: yaml

            diffusion:
                # ... above keys ...
                nlPitVolume: 1.0e9
                nlPitDepth: 100.0
                nlPitK: 10.0
                pitInletBias: 0.10
                pitSlope: 0.1
                pitSlopeDepth: 200.0

        i. ``nlPitVolume`` is the volume threshold (m³) above which a partially-filled depression uses the bathymetric-pile + inlet-bias geometry instead of bottom-up fill (default: 1.0e9),
        j. ``nlPitDepth`` is the depth threshold (m) — both ``nlPitVolume`` AND ``nlPitDepth`` must be exceeded to trigger the diffusion path (default: 100.0),
        k. ``nlPitK`` is the non-linear diffusion coefficient (m²/yr) used inside selected pits (default: same as ``nonlinKm``). Higher values let the delta wedge prograde further per step,
        l. ``pitInletBias`` is the fraction (0–1) of each pit's deposit concentrated at the inlets to seed delta progradation; the remainder is distributed as a bathymetric bottom-up baseline. ``0.0`` = pure bowl fill, ``1.0`` = original inlet-only spike. Default: ``0.10``. The inlets are where the rivers reach the water: the depression's rim when the lake spills, its shoreline when the lake stands lower (evaporation, or a lake still filling); nothing is deposited above the water until the lake is full of sediment, and a depression without water fills bottom-up. See :ref:`dep` for the underlying algorithm.
        m. ``pitSlope`` (m/m, default ``0``: off) is the steepest slope the deposit surface of these depressions may take: where a deposit stands above a neighbour of the same depression by more than ``pitSlope`` times their distance, part of it moves down to that neighbour, so the delta fronts built by the inlet pile become slopes of at most ``pitSlope`` that build forward into the lake. Each depression keeps its volume exactly and nothing is moved above the water. Values of 0.05 to 0.2 give lake fronts of 3 to 11 degrees; smaller values spread the deltas further. The cost grows as the slope falls (more passes); on a 46,000-node lake it is about 1 s a step at 0.1.
        n. ``pitSlopeDepth`` (m, default ``0``: the same slope at every depth) makes that slope decrease with depth below the water surface, as ``pitSlope`` × exp(−depth / ``pitSlopeDepth``), never below 5 % of ``pitSlope``: the fronts are steep near the shore and flatten towards their toe, so on a section they curve into the lake floor instead of forming straight lines. With a single slope the fronts are planes. A value of a fraction of the lake depth (e.g. 100 to 500 m in a lake 1 to 2 km deep) gives a curved foreset and a flat bottomset; much larger values give back the plane fronts. Only used with ``pitSlope``.
                
        *Optional additions for non-linear diffusion model*

        A more complex version of the creep law involves a non-linear relationship between soil flux and topographic gradient. 
        
        .. note::
    
            Several non-linear creep-transport laws have been suggested in the literature and 2 non-linear formulations are available in goSPL. 

        **Either** by adding the following to the above parameters:

        .. code:: yaml

                hillslopenl: 2.5
                
        e. ``hillslopenl`` is the slope exponent in the non-critical hillslope model defined in the work of `Wang et al. (2024) <https://www.sciencedirect.com/science/article/pii/S0169555X24001053>`_. Here the coefficient of diffusion is set to the values of ``hillslopeKa`` and ``hillslopeKm``.

        **Or** by defining the following two parameters:

        .. code:: yaml

                hillslopeSc: 0.8
                hillslopeNb: 4

        f. ``hillslopeSc`` is the critical slope,
        g. ``hillslopeNb`` is the number of terms used in the truncated Taylor series formulation.

        In this last model, the non-linear creep formulation is described in `Barnhart et al. (2019) <https://gmd.copernicus.org/articles/12/1267/2019/gmd-12-1267-2019.pdf>`_ (section 3.4.3 **EQ. 14**). With ``hillslopeNb: 0`` the full critical-slope law of Roering et al. (1999), :math:`q = D S / (1 - (S/S_c)^2)`, is used instead of the series; :math:`S/S_c` is capped at 0.8 so the flux stays finite.


Ice sheets and glacial erosion
-----------------------------------------------------

.. grid:: 1
    :padding: 3

    .. grid-item-card::

        Adding an ``ice`` section turns on goSPL's glacial model, driving glacial
        abrasion, till transport and ice loading. It is a cheap, robust
        **diagnostic glacial-erosion model**: the ELA net mass balance is routed
        downhill into an ice discharge, from which a Bahr ice thickness and a
        bounded Glen-sliding velocity are derived (one linear solve, no
        ice-dynamics time integration), then abrasion, till/moraine deposition,
        meltwater and an ice load follow. It is fast and physical at any
        resolution and over goSPL's long timesteps, suited to the **morphology of
        glacial erosion**. The full algorithm is in the technical guide
        (:ref:`ice`).

        **Declaration example**:

        .. code:: yaml

            ice:
                # melt_conserve: True       # discharge-conserving river meltwater (default)
                # Either constant glacial parameters
                hterm: 1700.0
                hela: 1850.0
                hice: 2100.0
                # Or using a file to characterise glacial evolution
                # evol: 'data/ice_evol.csv'
                # Diagnostic controls (all optional):
                icedir: 1                 # MFD flow directions for ice routing
                eheight: 0.25             # Bahr thickness factor
                fwidth: 1.5               # Bahr width factor
                melt: 1.0                 # ablation in the net mass balance (0 = accumulation-only; 1 = true net)
                slide: 1.0e-3             # basal sliding coefficient (Glen sliding law)
                glen: 3.0                 # Glen sliding exponent n
                # accum_factor: 1.0       # precip->ice accumulation fraction (optional)
                # accum_max: 2.0          # cap accumulation rate, m ice/yr (optional)
                abrasion:
                    Kg: 1.0e-4
                    l: 1.0
                    # Kl: 0.0          # lateral (valley-wall) erosion coeff -> U-shaping
                    # lat_l: 1.0        # lateral velocity exponent (defaults to l)
                till:
                    on: True          # default True (set False -> abrasion goes straight to rivers);
                                      # a cell keeps at most min(ice thickness, room below its highest
                                      # neighbour) of moraine a step, the rest goes to the rivers
                    route: True       # default True (catchment-routed; False = global melt-spread)

        Each goSPL step the model routes the ELA **net mass balance**
        (accumulation minus the ``melt``-scaled ablation) downhill on a
        **terminus-anchored, drainage-conditioned bed** — filled in parallel so
        that every cell above the glacier terminus strictly drains (no closed
        depression, no flat), which is required for the single ice-discharge
        solve to be well-posed — into an ice discharge :math:`Q`, derives a Bahr
        ice thickness :math:`H = \mathrm{eheight}\cdot\mathrm{fwidth}\cdot Q^{0.3}`
        and a bounded basal sliding velocity from Glen's sliding law, and then
        drives the abrasion / till / loading machinery below — all in a single
        linear solve, with no ice-thickness PDE time integration. The fill is
        partition-invariant, so results are identical at any processor count.

        ``melt_conserve`` (default ``True``) sets how glacial meltwater is
        delivered to the rivers. ``True`` is **discharge-conserving**: the
        precipitation that fell as ice above the ELA is routed down-glacier and
        released as liquid meltwater where the ice melts out, so the total
        meltwater equals the total accumulation — the right assumption over
        goSPL's long (steady-state) timesteps, and it closes the glacial water
        budget so downstream basins don't under-predict discharge. ``False``
        reverts to the local precipitation-scaled ablation rate (cheaper, but it
        generally returns less water than fell as ice).

        The equilibrium-line / ice-cap geometry controls where ice accumulates
        and melts:

        a. ``hterm`` is the glacier terminus elevation (m) — no ice is kept below it. The effective floor is ``max(hterm, sea level)``: ice never persists below the (possibly time-varying) sea surface, and a ``hterm`` below sea level is raised to it. When omitted, the terminus defaults to the **sea-level position**,
        b. ``hela`` is the equilibrium-line altitude (m) — ablation below, accumulation above,
        c. ``hice`` is the ice-cap altitude (m) — full precipitation is captured as ice above it.

        The diagnostic flow controls are all optional, with the defaults shown
        above:

        d. ``icedir`` is the number of MFD flow directions used to route the ice accumulation into the discharge :math:`Q`,
        e. ``eheight`` and ``fwidth`` are the Bahr thickness and width scaling factors in :math:`H = \mathrm{eheight}\cdot\mathrm{fwidth}\cdot Q^{0.3}`. Only their **product** sets the thickness, so tune ``eheight * fwidth`` (the split between them has no separate effect),
        f. ``melt`` controls how much the below-ELA **ablation** is subtracted from the accumulation when forming the discharge — i.e. how far/thick glacier tongues reach. ``0`` (default) ignores ablation (accumulation-only, the legacy behaviour); ``1`` is the true net balance; ``> 1`` amplifies ablation so tongues are shorter and thinner. It changes only the ice extent — the raw ablation still drives the till melt-out and meltwater,
        g. ``slide`` is the basal-sliding coefficient (Glen sliding law) and ``glen`` the Glen sliding exponent :math:`n` (usually 3), setting the bounded basal velocity :math:`u_b \propto H^{n-1}|\nabla s|^{n-1}\nabla s` that drives abrasion,
        h. ``accum_factor`` (default ``1.0``) and ``accum_max`` (default unset) control the **accumulation** part of the surface mass balance only (ablation is untouched). Full precipitation is rarely all snow/ice, so ``accum_factor`` is a precipitation→ice conversion fraction and ``accum_max`` caps the accumulation rate (m ice/yr) at a realistic ceiling (real ice sheets accumulate ~0.1–2 m/yr). **Set these for high-precipitation runs** — converting several m/yr of rainfall directly to ice produces unphysically thick ice.

        The ``abrasion`` sub-block enables velocity-based glacial erosion
        :math:`E_g = K_g\,|u_b|^{l}` (off by default, ``Kg: 0``):

        i. ``Kg`` is the (vertical) abrasion coefficient (default ``0.0``, set it to enable glacial erosion). It is a number or a per-vertex map ``['file', 'key']`` (npz, values >= 0; e.g. a lower ``Kg`` where the ice is frozen to its bed, as under the cold interiors of the ice sheets, and the temperate value elsewhere); abrasion is on when the map is positive somewhere,
        j. ``l`` is the basal-sliding-velocity exponent (default ``1.0``),
        k. ``Kl`` is the **lateral** (valley-wall) erosion coefficient (default ``0.0`` = off). Vertical abrasion only deepens the trough; ``Kl > 0`` adds erosion of the *walls* flanking fast ice — each wall cell (little ice of its own) is abraded at ``Kl·u_b,neighbour^{lat\_l}``, tapered by how much of the wall is in contact with the neighbouring ice column — which **widens glaciated valleys toward a U-profile**. The eroded wall rock joins the same conserved till → moraine budget. ``lat_l`` (default = ``l``) is its velocity exponent.

        The ``till`` sub-block controls glacial sediment (on by default, but
        inert until abrasion is enabled with ``Kg > 0``):

        l. ``on`` (default ``True``) — abraded rock is carried as **till** and
           deposited as a moraine where the ice melts out (the ablation zone),
           conserving the abraded volume. With stratigraphy on, the till is
           layered into the stratigraphic record and split into the coarse/fine
           lithology fractions when dual lithology is enabled. Set ``False`` to
           instead send abrasion straight into the fluvial sediment system.
        m. ``route`` (default ``True``) — controls how the till is distributed.
           ``True`` **routes the till down the ice-surface flow network** and
           melts it out toward each catchment's terminus, so deposition stays
           connected to the upstream erosion (correct on multi-glacier / global
           domains). ``False`` instead spreads the **global** abraded volume
           across the whole ablation zone weighted by the meltwater rate — cheaper
           (no extra solve) but it decouples erosion and deposition across
           separate ice masses, so prefer it only on a single-ice-mass domain.
           Both conserve mass.

        The glacier geometry can instead be read from a file:

        n. ``evol`` is the glacier characteristics over time (`csv` file). When
           used, ``hterm``, ``hela`` and ``hice`` are not required because they
           are defined in this file.

        When flexural isostasy is enabled, the diagnostic ice thickness is
        automatically used as the ice load contribution to the isostatic
        computation, with no extra parameters. Each flexure solve loads the
        change of ice since the previous solve (over the whole ``interval``
        when the flexure is solved every few steps), so melting ice unloads
        the plate; the ice present at the start of the run is taken as already
        compensated (not loaded), and the loaded ice is kept across a restart.

        .. tip::

            **Tuning the glacial model.** A few relationships are worth knowing
            before turning the knobs:

            - **Ice thickness is one knob, not two.** :math:`H` depends only on
              the *product* ``eheight * fwidth`` (in
              :math:`H = \mathrm{eheight}\cdot\mathrm{fwidth}\cdot Q^{0.3}`), so
              raise/lower that product until the ``iceH`` output matches the
              thickness you expect (~10\ :sup:`2`–10\ :sup:`3` m); splitting it
              between the two factors has no separate effect.
            - **Accumulation.** ``accum_factor`` is a *fraction* of precipitation
              that becomes ice — keep it **≤ 1** (it is not an amplifier; values
              > 1 are unphysical). Use ``accum_max`` (m ice/yr, ~0.1–2 for real
              ice) as the realistic ceiling, and raise the *precipitation forcing*
              or the Bahr product — not ``accum_factor`` — if you need thicker
              ice.
            - **Glacier extent / melt.** ``melt`` sets how much ablation eats the
              ice discharge: ``0`` ignores it (accumulation-only), ``1`` is the
              true net balance, ``> 1`` gives shorter/thinner tongues. Use it to
              control how far ice reaches below the ELA; it does not change the
              accumulation-zone thickness.
            - **Erosion: deepen vs widen.** ``Kg`` (vertical abrasion)
              **deepens** the trough; ``Kl`` (lateral wall erosion) **widens** it
              toward a U-profile. Keep ``Kl`` the *same order of magnitude* as
              ``Kg`` (e.g. both ~``1e-3``): an ``Kl`` orders of magnitude larger
              than ``Kg`` makes the walls retreat far faster than the floor
              incises (runaway widening). Increasing ``Kg`` alone deepens — it
              does not widen.

        .. important::

            The glacial evolution file is defined as a 4 columns **csv** file containing in the first column the time in years (it doesn't need to be regularly temporally spaced) and in the second the glacier characteristics for the given time. When goSPL interprets this file, it will interpolate linearly between the defined times to find the values of ``hterm``, ``hela`` and ``hice`` for every time step.

    .. grid-item-card::

        **Spatially-varying ELA (global models)**

        In a **global** run a single ``hela`` cannot be right everywhere — the
        equilibrium-line altitude is ~5000–6000 m in the tropics but near sea
        level at the poles. Each of ``hela``, ``hice`` and ``hterm`` can
        therefore be given as a **per-vertex map** (``[file, key]``) instead of a
        scalar — the same convention as the precipitation maps:

        .. code:: yaml

            ice:
                hela:  ['input/ela', 'ela']    # per-vertex ELA (e.g. latitude-varying)
                hice:  ['input/ela', 'hice']   # ice-cap altitude must track hela
                hterm: 0.                       # a global scalar floor is usually fine
                slide: 1.0e-3
                glen: 3.0

        Only ``hela`` really needs a map; ``hice`` should follow it (it is the
        top of the accumulation band, so ``hice > hela`` everywhere), while
        ``hterm`` is a backstop floor that can stay a global scalar.

        The geometry can also vary **in time** through a ``glaciers`` time series
        (mirroring the precipitation ``climate`` block) — each entry has a
        ``start`` time and uniform-or-map ``hela``/``hice``/``hterm``, stepped as
        the simulation advances. This gives a latitude-**and**-time varying ELA,
        e.g. for glacial–interglacial cycles:

        .. code:: yaml

            ice:
                slide: 1.0e-3
                glen: 3.0
                glaciers:
                  - start: -120000.
                    hela:  ['input/ela_lgm', 'ela']
                    hice:  ['input/ela_lgm', 'hice']
                    hterm: 0.
                  - start: -20000.
                    hela:  ['input/ela_holocene', 'ela']
                    hice:  ['input/ela_holocene', 'hice']
                    hterm: 500.

        .. note::

            The map files follow the standard goSPL ``.npz`` convention: the
            ``key`` field is a per-vertex array over the mesh. A uniform scalar
            and the ``evol`` CSV can be used instead; ``evol`` takes
            precedence over maps if both are given.

        **Deriving the ELA from paleo-climate temperature.** The ``gospl-ela``
        command (see :ref:`Running goSPL <running>`) turns a per-vertex
        temperature map into the ``hela``/``hice`` ``.npz`` maps above by
        lapse-rate inversion (``ELA = z + (T - T_ELA)/Gamma``). It derives the
        ELA *position* only; the ablation magnitude stays precipitation-scaled
        (it is not a degree-day melt model).

        From a **terminal** (run once per climate snapshot; ``--start`` prints a
        ready-to-paste ``glaciers`` entry):

        .. code:: bash

            gospl-ela \
                --temperature climate/t2m_21ka.npz --t-key t2m \
                --reference surface --elevation input/mesh.npz --z-key z \
                --lapse 0.0065 --t-ela -2.0 --band 400 \
                --out input/ela_21ka.npz --start -21000

        ``--help`` lists every option; loop over snapshots with a shell ``for``.
        (``python -m gospl.tools.ela_from_temperature ...`` works without the
        console-script install.)

        From a **Jupyter notebook**, either shell out with the ``!`` magic:

        .. code:: bash

            !gospl-ela \
                --temperature climate/t2m_21ka.npz --t-key t2m \
                --reference surface --elevation input/mesh.npz --z-key z \
                --lapse 0.0065 --t-ela -2.0 --band 400 --out input/ela_21ka.npz

        or import the conversion and build the ``glaciers`` list directly:

        .. code:: python

            import numpy as np
            from gospl.tools.ela_from_temperature import derive_ela

            z = np.load("input/mesh.npz")["z"]
            glaciers = []
            for t, f in [(-21000, "climate/t2m_21ka.npz"),
                         (-18000, "climate/t2m_18ka.npz")]:
                T = np.load(f)["t2m"]
                hela, hice = derive_ela(T, lapse=0.0065, t_ela=-2.0, band=400.0,
                                        reference="surface", elevation=z)
                out = f"input/ela_{int(-t/1000)}ka.npz"
                np.savez(out, hela=hela, hice=hice)
                glaciers.append({"start": float(t),
                                 "hela": [out[:-4], "hela"],
                                 "hice": [out[:-4], "hice"]})


Soil production, erosion, transport and deposition
-----------------------------------------------------

.. grid:: 1
    :padding: 3

    .. grid-item-card::  
        
        **Declaration example**:

        .. code:: yaml

            soil:
                mode: 'lumped'
                soilK: 4.e-6
                maxProd: 50.e-6
                depthProd: 0.5
                roughnessL: 1.0
                decayDepth: 0.7
                bedrockConv: 0.0001
                uniform: 0.5
                soilMap: ['test_mesh8/hsoil', 'soil']
                tempMap: ['test_mesh8/temperature', 'temp']
                activation: 40.e3
                tempRef: 15.0

        a. ``soilK`` is the erodibility coefficient for soil,
        b. ``maxProd`` is the soil production maximum rate (m/yr),
        c. ``depthProd`` is the soil production decay depth (m, required, typically 0.3 to 0.7),
        d. ``roughnessL`` is the roughness length scale,
        e. ``decayDepth`` is the soil transport decay depth for non-linear diffusion where the coefficient of diffusion is set to the values of ``hillslopeKa`` and ``hillslopeKm``,
        f. ``bedrockConv`` is the soil to bedrock conversion fraction, bedrock begins where soil production is a very small fraction of the maximum soil production (optional, default ``0.0001``). It also sets the **maximum soil thickness** to ``-ln(bedrockConv) * depthProd`` (the depth at which production has decayed to that fraction; e.g. ~4.6 m for the default with ``depthProd = 0.5``). Setting ``bedrockConv: 0`` means *no* bedrock-conversion depth and therefore **no maximum-soil cap** (soil thickness is unbounded).
        g. ``mode`` selects how ``soil`` (the near-surface layer) is accounted (optional, default ``'lumped'``):

           - ``'lumped'`` — the soil layer is a soft surface cover that absorbs **both** weathering-produced regolith **and** deposited sediment (fluvial, lake/pit, marine). This is the default.
           - ``'regolith'`` — the soil layer is the **weathering-produced regolith only**; deposited sediment is instead kept in the stratigraphy, where freshly deposited layers are given a soft erodibility (``stratK = soilK/K``, i.e. fresh sediment erodes like soil). Underwater (marine or ponded lake) there is no soil, and under ice the regolith is frozen (preserved).

        .. important::

            ``mode: 'regolith'`` needs **stratigraphic recording turned on** so the deposited
            sediment has somewhere to live — i.e. a stratal time step ``strat`` in the
            ``time`` block (which sets the number of stratigraphic layers). No ``strata:``
            block is required (that is only for *initial* layers). Without a ``strat`` time
            step goSPL prints a warning and freshly deposited sediment erodes at bedrock
            erodibility.

        Then the user can specify the initial soil thickness if any by setting **either**:

        h. ``uniform`` a uniform soil thickness on the entire surface (m),

        **or**:

        i. ``soilMap`` a soil thickness map given as ``[file, key]``.

        .. important::

            When defining a soil thickness grid, one needs to use the **npz** format and needs to specify the key corresponding to the soil thickness value in the file. In the ``soilMap`` example above the file is ``test_mesh8/hsoil.npz`` and this key is ``'soil'``. The soil grid needs to define values for all vertices in the mesh in metres.

        Soil production can optionally be made **temperature-dependent** via an
        Arrhenius scaling of ``maxProd`` (warmer ⇒ faster weathering). This is
        activated by supplying an annual-mean surface-temperature map:

        j. ``tempMap`` a temperature map given as ``[file, key]`` — an **npz** file whose ``key`` holds the annual-mean surface temperature (in **degrees Celsius**) at every mesh vertex. When present, the production rate becomes ``maxProd * P * exp( Ea/Rg * (1/T_ref - 1/T) )``, with ``P`` the local rainfall (m/yr), after Norton et al. (2013, Eq. 8): ``maxProd`` is then a production per metre of rain (m of soil per m of rain, about ``P0 / P`` for a reference site), not a rate in m/yr (temperatures internally converted to Kelvin; ``Rg = 8.314`` J/mol/K). When omitted, production uses the constant ``maxProd`` everywhere. A ``minotaur:`` block (:ref:`coupling_minotaur`) replaces the map with the temperature of the MINOTAUR climate emulator, recomputed from the evolving surface.
        k. ``activation`` the Arrhenius activation energy ``Ea`` (J/mol, optional, default ``40.e3``); only used when ``tempMap`` is set.
        l. ``tempRef`` the reference temperature (degrees Celsius, optional, default ``15.0``) at which the production rate equals ``maxProd``; only used when ``tempMap`` is set.

        The soil-aware non-linear SPL is solved by Newton's method (the
        default), with a PETSc ``SNES`` as its fallback.
        Its behaviour can be tuned (all optional) with:

        m. ``solver`` selects the solver: ``'newton'`` (default: Newton with the analytic Jacobian, each iteration one linear solve in drainage order, or the coupled erosion-deposition solve when ``G > 0``), ``'ngmres'`` (SNES accelerator over Richardson steps) or ``'qn'`` (limited-memory quasi-Newton / L-BFGS); with ``'newton'`` the SNES pair is the fallback, with ``'ngmres'`` or ``'qn'`` the other one is,
        n. ``newtonMaxIter`` is the maximum number of Newton iterations (default ``50``),
        o. ``rtol`` / ``atol`` are the relative / absolute convergence tolerances on the residual (default ``1.e-6``),
        p. ``maxIter`` is the maximum number of SNES iterations (default ``500``) and ``pcType`` the preconditioner of the SNES fallback (default ``'hypre'``).

        The soil creep (the diffusion of the soil with the decay depth ``decayDepth``) is integrated over each step by lagged-diffusivity backward Euler (the default: in each sub-step the diffusivity is frozen and one linear system is solved). Its options (all optional):

        q. ``creepSolver``: ``'picard'`` (default) or ``'ts'``, the adaptive Rosenbrock scheme (it switches to ``'picard'`` for the rest of the run if it gives up),
        r. ``creepDz``: the step is split into enough sub-steps that each moves the surface by at most ``creepDz`` times ``decayDepth`` (default ``0.2``; estimated from the creep rate at the start of the step). This sets the accuracy: the diffusivity depends on the soil thickness, which the creep changes,
        s. ``creepDiff``: and enough that each has a diffusion number (diffusivity times sub-step over the cell area) of at most ``creepDiff`` (default ``0.25``); ``0`` switches either bound off,
        t. ``creepSub``: the maximum number of sub-steps (default ``200``),
        u. ``creepIts``: the number of linear solves per sub-step, each with the diffusivity of the previous one (default ``1``; more do not improve the accuracy, which is limited by the sub-step length).

        .. tip::

            The SNES solvers, which have no Jacobian, stall where the erodibility switches from the soil to the bedrock value within a step (rivers cutting through the soil): on a 370,830-node global mesh ``'ngmres'`` hit 500 iterations every step and a step took up to 350 s (2.4 s without soil). Newton takes about 15 iterations and 6 s there, 4 to 5 iterations on a regional margin, and finds the same solution (1 mm, the SNES tolerance). Keep ``rtol`` at its default: a loose tolerance can leave the elevation field under-resolved (an isolated elevation spike at ``1.e-4``) and **destabilise the downstream sediment-routing solver**.

        .. note::

            If the Newton solve does not converge — which happens when a node whose duricrust/armour has just eroded off suddenly captures a large drainage, or where rivers cut through the soil to the bedrock within a step, so the demanded single-step incision becomes very large and the slope term overshoots — the fluvial solve is retried with **adaptive sub-stepping**: the step is split into ``N = 2 → 4 → 8 → 16`` increments of :math:`\Delta t/N`, each solved by Newton (each cuts the demanded per-solve incision by ``N`` until the residual is smooth enough to converge), and the increments sum to the full step's erosion. Erosion is therefore *retained*, not skipped. If ``N = 16`` still fails, the SNES solvers (``ngmres``, then quasi-Newton) are tried over the full step; only a step that still diverges is reverted to its prior elevation (no fluvial erosion that step) as a last resort. With ``solver: ngmres`` or ``qn`` the SNES pair comes first and the sub-steps are ``4 → 8 → 16``. This makes the solve robust to drainage-capture / de-armouring transients that would otherwise spike the topography.


Sediment surface erodibility factor
-------------------------------------


.. grid:: 1
    :padding: 3

    .. grid-item-card::  
        
        **Declaration example**:

        .. code:: yaml

            sedfactor:
                - start: 200000.
                  uniform: 3
                - start: 400000.
                  map: ['facEro','fsed']

        One could choose to impose variable erodibility factors through space and time to reflect different surficial rock composition. For example, those maps could be set to represent different rock erodibility index as proposed in `Mossdorf et al. (2018) <https://www.sciencedirect.com/science/article/abs/pii/S0143622817306859>`_. The factor are then used in front of the erodibility coefficient (``K`` in the SPL).

        .. important::

            When defining your variable erodibility factors grid, you needs to use the **npz** format and your factors would be specified by a key corresponding to the factor values for each vertice of the mesh. In the above example this key is ``'fsed'``. 


Compaction & porosity variables definition
------------------------------------------

.. grid:: 1
    :padding: 3

    .. grid-item-card::  
        
        **Declaration example**:

        .. code:: yaml

            compaction:
                phis: 0.49
                z0s: 3700.0

        We assume  a depth-porosity relationship for the sediment compaction based on the following parameters:

        a. porosity at the surface ``phis``, default value is set to 0.49,       
        b. e-folding depth ``z0s`` (in metres), default value is set to 3700.       

        .. note::

            See the technical `documentation <../tech_guide/strat.html>`_ for more information.


Dual-lithology (coarse/fine) variables definition
--------------------------------------------------

.. grid:: 1
    :padding: 3

    .. grid-item-card::

        **Declaration example**:

        .. code:: yaml

            strata:
                dual: True
                coarse: {phi0: 0.49, z0: 3700.}
                fine:   {phi0: 0.63, z0: 1960., k_factor: 1.5}
                bedrock_coarse_frac: 0.6
                fine_diff_factor: 2.0
                pitInletBias: {coarse: 0.5, fine: 0.0}

        Optional. When stratigraphy is enabled (a positive ``strat`` interval in
        the ``time`` block), set ``dual: True`` to track coarse (sand) and fine
        (silt/clay) sediment separately. **Omitting the block — or ``dual:
        False`` — reproduces the single-fraction behaviour exactly.** The keys:

        a. ``coarse`` / ``fine`` — per-lithology depth-porosity curves
           (``phi0`` surface porosity, ``z0`` e-folding depth in metres). The
           coarse curve defaults to the ``compaction`` ``phis``/``z0s`` values.
        b. ``fine.k_factor`` — fine erodibility relative to coarse
           (``K_fine = K_coarse * k_factor``); ``1.0`` (default) = no contrast.
        c. ``fine_diff_factor`` — fine hillslope/soil diffusivity relative to
           coarse; a **multiplier** on the existing ``hillslopeKa`` /
           ``hillslopeKm`` / ``nonlinKm`` coefficients (it does not replace
           them). ``> 1`` makes fines diffuse (and so travel) farther.
        d. ``bedrock_coarse_frac`` — coarse fraction of the underlying bedrock
           (default 0.5), i.e. the composition of material eroded from bedrock.
        e. ``bedrock_sentinel`` — ``True`` inserts a dedicated infinite-bedrock
           reservoir *beneath* the initial layers supplied by an ``npstrata``
           file, with the ``bedrock_coarse_frac`` composition (default
           ``False``). Without it the deepest file layer is itself the
           un-erodable floor; with it those layers are finite and erosion that
           cuts through them exposes the bedrock reservoir below. Only relevant
           when an ``npstrata`` file is given — the no-file path always builds a
           sentinel.
        f. ``pitInletBias`` — per-fraction lake/depression deposition bias
           (coarse builds inlet deltas, fine settles in the depocenter). It is
           the **contrast** ``coarse − fine`` that sets how strongly the
           pit-deposit composition segregates with bathymetric depth: equal
           values give a uniform composition (no segregation), ``coarse > fine``
           (e.g. ``{coarse: 0.5, fine: 0.0}``) concentrates fine in the deep
           depocenter, and ``coarse − fine == 1`` is the maximum (fully
           depth-proportional) split. Conserves each pit's fine volume at any
           strength.

        Fines preferentially reach the **distal** parts of the system: the
        depocenter of lakes/depressions and the deeper/distal marine shelf,
        while coarse stays proximal.

        .. note::

            See the technical `documentation <../tech_guide/strat.html>`_ (Dual lithology section) for the physics and current limitations.


Sediment provenance tracers
-----------------------------------------------------

.. grid:: 1
    :padding: 3

    .. grid-item-card::

        **Declaration example**:

        .. code:: yaml

            provenance:
                classes: 3
                source: ['input/source', 'rock']    # per-vertex source class
                # uniform: 0                          #   ... or one class everywhere

        When stratigraphy is enabled (a positive ``strat`` interval in the
        ``time`` block), adding a ``provenance`` block carries **N source-rock
        classes** through erosion, transport, deposition and the stratigraphic
        record, so the composition of each layer (and hence per-pixel /
        per-basin provenance) is tracked conservatively. Provenance is a passive
        label — it has no effect on erodibility, diffusivity or deposition, so a
        model without the block is unchanged.

        The recorded composition is **conservation-exact for any number of
        classes** (the per-class thicknesses always sum to the layer thickness),
        and both depositional sinks carry the exact delivered source mix: marine
        deposits take the basin-delivered composition and intracontinental
        pit/lake deposits take each lake's cascade-retained mix (overspill
        between chained lakes is mixed exactly).

        a. ``classes`` — number of source classes,
        b. ``source`` — a per-vertex integer class map ``[file, key]`` (values
           in ``[0, classes)``), **or**
        c. ``uniform`` — a single source class everywhere.

        With carbonate production or pelagic rain, one more class is added
        after yours (index ``classes``) for the sediment made in the sea
        (reef, carbonate sand and mud, pelagic carbonate and clay), which has
        no source region; ``stratP`` then has ``classes + 1`` columns.

        The per-layer composition is written to the stratal output (``stratP``).
        The optional **copper-fertility weighting** is *not* a model input: it
        is supplied at post-processing to the standalone
        :mod:`gospl.analyse.provenance` tool (its ``--cu-weights`` argument),
        which reads the recorded ``stratP`` and blends a Cu-sourced fraction —
        a what-if weighting best varied without re-running the model.

        .. note::

            See the technical `documentation <../tech_guide/provenance.html>`_ (provenance section) for the algorithm, the standalone post-processing tool, and the copper-prospectivity scope.


Marine gravity currents
-----------------------------------------------------

A ``gravity`` block sends part of the river load reaching the sea down the
slope as gravity currents (coarse belts and fine lobes beyond the
clinoforms, slope failure and erosion). Parameters, set-up by resolution and
cautions: :ref:`gravity`.


Carbonate platforms, reefs and pelagic rain
-----------------------------------------------------

A ``carbonate`` block produces carbonate on the seafloor (reef framework in
place, loose carbonate sand and mud spread by the marine transport), and a
``pelagic`` block settles pelagic carbonate (preserved above the CCD) and
hemipelagic clay. Parameters, set-up by resolution and examples:
:ref:`carbonates`.


Groundwater, duricrust and geochemistry
-----------------------------------------------------

A ``groundwater`` block adds a water table, a generic duricrust that hardens
the surface, and optionally a solute geochemistry whose dissolved load is
routed down the rivers to the ocean. Parameters, set-up and outputs:
:ref:`gw_user`.
