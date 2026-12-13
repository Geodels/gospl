.. _carb:

==============================
Carbonate platforms and reefs
==============================

This page gives the equations behind the carbonate options: the lithology
list they rely on, benthic production (``carbonate:``), the open-water index,
and the pelagic rain (``pelagic:``). The user keys and the set-up by
resolution are in :ref:`the user guide <carbonates>`. Design notes and the
history of the choices: ``docs/DESIGN_CARBONATES.md``.

.. contents:: On this page
   :local:
   :depth: 1


Lithologies
-----------

With dual lithology a layer holds coarse and fine sediment. The lithology
list generalises it: a layer's bulk thickness :math:`H` is shared between
lithologies :math:`l = 1 \dots n` with piles :math:`H_l` (the dual-lithology
fine fraction is the first one), and coarse clastic sediment takes the rest,
:math:`H_c = H - \sum_l H_l`. Each lithology has

- a porosity-depth curve :math:`\phi_l(z) = \phi_{0,l}\, e^{-z/z_{0,l}}`, so
  each pile compacts on its own: the solid volume
  :math:`H_l (1 - \phi_l)` is kept and the pile recomputed with the porosity
  at its new depth (porosity never increases on unloading);
- factors on the river erodibility and the hillslope diffusivity, applied in
  proportion to its share of the surface layer,
  :math:`K = K_0 \left(f_c + \sum_l f_l k_l\right)`;
- a **size**, fine-like or coarse-like, which decides how it is sorted.

**Sorting by group.** The sorting rules of dual lithology (a filled pit keeps
coarse sediment first and lets fine overspill; the marine fine fraction
increases with water depth; coarse and fine gravity currents have their own
run-out) act on two groups: the fine group (the fine-like lithologies) and
the coarse group (coarse clastic and the coarse-like lithologies). Each
deposit has a fine-group fraction :math:`F`, and lithology :math:`l` takes the
share :math:`s_l` of its group:

.. math::

    \Delta H_l = \Delta H \times \begin{cases} F\, s_l & l \ \text{fine-like}
    \\ (1 - F)\, s_l & l \ \text{coarse-like} \end{cases},
    \qquad \sum_{l\ \text{fine}} s_l = 1, \quad \sum_{l\ \text{coarse}} s_l \le 1 .

The shares are the composition of what arrived, inside its group:

- *rivers*: each lithology's eroded volume is routed with the same implicit
  operator as the total, :math:`s_l = q_l / \sum_{\text{group}} q`;
- *pits*: a pit retains the same fraction of each lithology as of its group,
  so its deposit has the mix of its retained volumes;
- *marine*: each lithology is carried through the marine cascade and
  diffusion with the total (the same machinery as the provenance classes), so
  carbonate from a platform stays on its margin instead of being averaged with
  a delta's mud across the ocean. Coarse clastic sediment is carried as a
  column of its own, and a cell's mix is each column over the sum of all
  columns, applied to the cell's deposit: the columns diffuse with the linear
  operator of the converged diffusivity and the deposit with the non-linear
  solve, so the columns are a composition, not volumes of the deposit. (Until
  2026-12-10 coarse clastic was the deposit minus the lithology columns; where
  the diffused columns exceeded the deposit, at the thick nodes of the 10 km
  Earth mesh, it was zero and the coarse group was all carbonate sand. Earlier
  marine stratigraphy of multi-lithology runs overstates the carbonate sand
  there; the deposited volumes and the budgets per lithology were right.)
  Since 2026-12-10 the columns are moved by the face fluxes of the marine
  diffusion itself, each face carrying the composition of the cell it leaves
  (implicit upwind, one drainage-order solve per column and sub-step), so they
  add up to the deposit and follow it down the seafloor slope. Before, they
  were diffused by their own thickness gradients: material sliding into a
  trench left them behind, and the balance below gave the trench the surplus
  carbonate mud (103 m of ``carb_mud``, 99.8 %, in one step of the Middle
  America trench on the 10 km Earth mesh, where the river mud should be).
  The depth-biased fine fraction then fixes
  each cell's fine and coarse volumes, and the routed mix is balanced by
  iterative proportional fitting so that each cell keeps its group volume and
  each lithology deposits its share of the group input (what leaves through
  open edges carries the same mix).

  *Known limitation (December 2026).* The fine volume of each cell follows
  the water depth over the whole domain (``_marineFineFraction``), not the
  fine sediment the cell receives. Shallow platforms therefore keep little of
  the carbonate mud they make, and the balancing places the rest wherever the
  depth rule leaves fine room, which is mostly in deep basins fed by rivers:
  on the 10 km Earth mesh about 90 % of the carbonate mud goes away from where
  it was carried, and deep sinks far from any platform hold 5 to 30 %
  ``carb_mud`` (Hokitika 7 %, Middle America trench 34 %, Sepik 18 % in one
  step). The volumes per lithology are right; their places are not. Spreading
  the excess over the surrounding sea before the balancing (50 to 400 km)
  was tried and changed these shares by a few percent at a third of the step
  cost: there is little fine room near platforms to fill. The opt-in
  ``strata: fine_fraction: carried`` (December 2026,
  ``docs/DESIGN_MARINE_FINE_FRACTION.md``) gives each fine lithology
  :math:`l` its own room at each cell :math:`i`,

  .. math::

     r_{l,i} = s_l \, C_{l,i} \, (d_i / \bar d)^{\beta_l},

  with :math:`C_{l,i}` the volume of :math:`l` carried to the cell (plus a
  millionth of the domain mix, so every depositing cell can take some of each),
  :math:`d_i` the water depth, :math:`\bar d` its deposit-weighted mean and
  :math:`\beta_l` the lithology's ``depth_bias`` (default 1). The cell's fine
  volume is :math:`\min(\sum_l r_{l,i}, V_i)`, and the factors :math:`s_l` are
  balanced (iterative proportional fitting, at most ``FINE_ROOM_MAXIT`` rounds)
  so each fine lithology deposits its share of the fine input; the fine total
  is then made exact by the same bisection as the depth rule, and the rooms are
  the starting mix of the balancing above, whose factors stay close to 1. On
  one step of the 10 km Earth mesh with ``depth_bias: {carb_mud: 0.2}`` the
  ``carb_mud`` share of the fine deposit falls from 34 to 1.7 % in the Middle
  America trench, 7 to 0.6 % at Hokitika and 18 to 1.4 % at Sepik (they
  received 5, 0.7 and 2 %), for 3.9 s a step instead of 0.4 s on 4 ranks. The
  default (``depth``) is unchanged;
- *gravity currents*: each lithology rides its group's route;
- *hillslope creep and channel supply*: the donors' eroded lithologies,
  weighted by their creep flux into the cell and their group volume.

Every lithology is conserved. A fraction split into two identical lithologies
reproduces the dual-lithology run to round-off, which is how this is tested.


Benthic production
------------------

Below sea level, factory :math:`f` produces (Bosscher and Schlager, 1992)

.. math::

    P_f(w) = g_f \tanh\left(\frac{I_0\, e^{-k_f w}}{I_{k,f}}\right)
             M_f \prod_j R_{fj}

where :math:`w` is the water depth, :math:`g_f` the maximum growth rate,
:math:`I_0` the surface light, :math:`k_f` the extinction coefficient,
:math:`I_{k,f}` the saturating light, :math:`M_f` an optional habitat map and
:math:`R_{fj}` piecewise-linear response factors on the depth, the seafloor
slope, the clastic deposition rate of the previous step, the turbid plume of
the river fine load, the open-water index and the sea-surface temperature.

*Colonisation* (``colonisation``, 2026-12-13). A factory with a colonisation
time :math:`\tau` is also multiplied by its colonised fraction
:math:`1 - e^{-a/\tau}`, :math:`a` the time since the node was flooded (``lFill``
at or below sea level), averaged over the step of length :math:`\Delta t`
from the age :math:`a_0` at its start:

.. math::

    \bar C = 1 - \frac{\tau}{\Delta t}\, e^{-a_0/\tau}
              \left(1 - e^{-\Delta t/\tau}\right)

so a 5 kyr step and five 1 kyr steps give the same colonised production. The
age grows by :math:`\Delta t` on the nodes that were under the sea during the
step and is reset to 0 on the others; nodes under the sea at the first
production of a run (or of a restart from an output without the ages) are
colonised (:math:`a = \infty`). The age is part of the restart state.

*Turbid plume* (``turbidity`` response). The plume is
:math:`(I - L^2 \nabla^2)\, c = q` in the sea with no flux across the coast
(the faces between sea and land cells are removed from the sea rows; the land
cells are identity rows with :math:`c = 0`), shared with the solute plume, and
the response factor is read at :math:`c`. The plume keeps the volume of its
source, :math:`\sum c A = \sum q A` (except what reaches the open edges of a
flat mesh). Until 2026-12-10 the land held :math:`c = 0` as a boundary value,
as in the clay decay: a source next to the coast (every river mouth) lost most
of its volume to the land (98.6 % of the river mud of the 10 km Earth mesh,
plume values 1e-9 to 1e-7 m/yr next to the largest mouths), so the response
hardly acted near rivers; thresholds calibrated on earlier runs are too low
for the corrected plume. Its source :math:`q` (m/yr) is either

- ``source: transport`` (default): the river mud carried through each marine
  cell by the clinoform routing of the previous step, per unit area and
  year. The routing moves the marine load downslope in passes
  (:math:`q^{k+1} = W\, q^k` minus what each cell keeps); the river mud
  column (lithology 0 of the lockstep) arriving at a cell is summed over the
  passes, the river input counting at the cell it enters, so a cell's
  throughflow is at least the mud it receives and at least the mud deposited
  there. The production runs before the marine routing of its step, hence
  the one-step lag (as for ``sedrate``), and the first step has no source;
- ``source: mouths``: the mud the rivers deliver to the sea during the step
  (at the marine cells the river routing reaches), per unit area.

The finite-volume operator is conservative: away from land
:math:`\sum c\, a = \sum q\, a` (checked to :math:`10^{-5}`, the tail that
reaches land being absorbed), and :math:`c` decays as :math:`e^{-d/L}` from
its source.

**Integration over a step.** Each cell grows with the depth it creates,

.. math::

    \frac{dh}{dt} = \sum_f P_f(\eta - h), \qquad h \le \eta - w_{min},

with :math:`\eta` the sea level. The step is split into second-order (Heun)
sub-steps of about 0.25 m of growth at the largest possible rate (the same
number on every processor, from the inputs only), so the result does not
depend on the model time step: at 1 and 10 kyr steps it matches the exact
solution of this equation to :math:`10^{-4}`.

**Keep-up and give-up.** Under a relative sea-level rise :math:`\sigma` the
depth evolves as :math:`dw/dt = \sigma - P(w)`. Production grows as the water
shallows, so the depth where :math:`P(w^*) = \sigma`,

.. math::

    w^* = \frac{1}{k} \ln\left(\frac{I_0}{I_k\, \mathrm{atanh}(\sigma/g)}\right),

is unstable: a platform shallower than :math:`w^*` reaches sea level and keeps
up with it (its growth then limited to :math:`\sigma` by the accommodation); a
deeper one drowns, and its depth eventually increases at the rate
:math:`\sigma`.

**Framework and loose sediment.** A fraction :math:`\phi_f` of each factory's
production is built in place (lithology ``reef``); the rest is split into
carbonate sand (coarse-like, fraction :math:`\sigma_f`) and mud (fine-like)
and added to the marine cascade of the same step, after the gravity supply is
taken from the river load. With ``shed`` :math:`s` (2026-12), a share
:math:`s` of the loose volume (sand and mud alike) is added to the gravity
supply instead: the sand to the coarse route, the mud to the fine one, each
lithology as a column of its route (in the marine provenance class when
provenance is on), so the gravity run-out law and bypass depth place it and
each lithology stays conserved; the cascade gets :math:`1 - s`. With
``shed_runout`` :math:`L_s` the shed volume (sand and mud) has a route of its
own on the coarse gravity network, :math:`\Lambda = 1 - e^{-\ell/L_s}` times the
depth taper with ``shed_bypass_depth`` (or ``bypass_depth``), in the room the
river routes leave below that depth; its deposit joins the coarse and fine
gravity deposits by lithology (``carb_mud`` fine). The shed
volume of each step is the ``shed`` entry of the ``carbonate`` summary record.
Framework thinner than the stratigraphic floor
(0.1 mm) joins the loose sand, so elevation, stratigraphy and budget stay
consistent.


Sea-surface temperature
-----------------------

The ``sst`` block gives :math:`T(\mathbf{x}, t)`: event maps (or uniform
values) as a step function in time, plus a curve interpolated linearly in time
(an anomaly when both are given). The ``temperature`` response is a
piecewise-linear factor :math:`R(T)` on a factory's production, and on the
pelagic carbonate rain. It is evaluated once per step, node by node.


Open-water index
----------------

Reefs grow best at the platform margin, facing open water, and less in
lagoons and behind barriers (the distance-to-open-water penalty of Pastier et
al., 2019, the wave-energy control of pyBadlands). goSPL measures this with
the elevation minus its smoothing over a length :math:`L`
(``exposure_length``):

.. math::

    E = h - s, \qquad (I - L^2 \nabla^2)\, s = h .

:math:`E` is positive on margins, rims and highs and negative in lagoons. It
is solved for :math:`E` directly, :math:`(I - L^2 \nabla^2) E = -L^2 \nabla^2 h`,
so the solver tolerance applies to the relief rather than to the elevation.
For a parabolic ridge :math:`h = -b x^2` the index is exactly :math:`2 b L^2`.
Because :math:`L` is a length, the index does not change with the mesh
resolution (a smoothing set in numbers of cells would).


Wave energy and shadows
-----------------------

For each direction of the wave climate a relative energy :math:`E` travels
along the local wave direction :math:`\hat{\mathbf{d}}`,

.. math::

    \left(\hat{\mathbf{d}} \cdot \nabla + \frac{1}{L_f} + \kappa\right) E
    = \frac{1}{L_f}, \qquad
    \kappa = \frac{1}{L_d} + \frac{1}{L_s}\max\left(0, 1 - \frac{w}{w_s}\right),

with :math:`E = 0` on land (the shadow), :math:`L_f` the fetch over which the
waves grow to full energy (no growth term without it), :math:`L_d` the
attenuation length in deep water, :math:`w_s` the depth below which the waves
feel the bottom and :math:`L_s` the attenuation length at the shoreline (the
shoreward dissipation of Pastier et al., 2019). On a flat mesh the domain edges
facing the waves impose :math:`E = 1`; a global mesh has none and relies on the
fetch. Far from land the energy tends to
:math:`E_\infty = (1/L_f) / (1/L_f + 1/L_d)`; behind an island it grows again
from zero over the fetch.

The direction is a bearing turned into a tangent vector with the local east
and north (on the sphere) or :math:`x, y` (flat): one bearing, a map, or the
zonal belts. The scheme is the first-order upwind finite-volume operator of the
orographic rain and of the tectonic advection, with a velocity per node; the
coefficients of each direction are computed once, the matrix every step (the
coastline moves). The climate is :math:`E = \sum_k w_k E_k`. Along a mesh axis
the scheme is the recurrence
:math:`E_i = (E_{i-1} + \Delta x / L_f) / (1 + (1/L_f + \kappa)\Delta x)`;
the benchmark recovers it to :math:`10^{-14}` from the inflow edge and behind
an island (away from the half cells of the walls and outflow edge), and
:math:`(1 + \kappa\Delta x)^{-i}` without fetch.


*Refraction* (``refraction``). In water shallower than :math:`w_s` the local
direction turns towards the normal :math:`\hat{\mathbf{n}}` of the depth
contours (pointing to shallower water), by Snell's law with the shallow-water
celerity :math:`c = \sqrt{g w}`:

.. math::

    \sin\theta = \sqrt{\frac{w}{w_s}}\, \sin\theta_0,

with :math:`\theta_0` the angle of the offshore direction to
:math:`\hat{\mathbf{n}}`; waves travelling away from the shore are not turned.
:math:`\hat{\mathbf{n}}` comes from a least-squares plane fit of the
(optionally smoothed) depth in the local tangent plane, synchronised from the
owners to the ghost nodes; the upwind coefficients are then recomputed every
step. On a planar beach with straight contours the direction follows Snell's
angle to round-off (benchmark). Caustics are smoothed by the upwind scheme and
diffraction is not represented.


Coastal erosion
---------------

With the wave energy :math:`E` and the erodibility :math:`K` of the exposed
layer (stratigraphic multiplier times the lithology and duricrust factor), a
marine cell at depth :math:`w` erodes over a step

.. math::

    \Delta z = r\, E\, e^{-w/z_0}\, K\, \Delta t ,

and a cliff cell (land no higher than :math:`h_c` above sea level, next to the
sea) erodes :math:`r\, E_{sea}\, K\, \Delta t`, with :math:`E_{sea}` the largest
energy of its sea neighbours, at most down to sea level; both are capped per
step (``max_erosion``). This is the depth-decaying wave erosion of Pastier et
al. (2019) on a 2-D mesh, with the shoreward dissipation carried by the wave
energy itself. The eroded material is removed with the stratigraphic erosion
and added to the marine cascade of the step with its composition. With
``rubble`` the eroded reef volume :math:`V_r` joins the rubble lithology at the
same solid volume, :math:`V_r (1 - \phi_{0,reef}) / (1 - \phi_{0,rubble})`. Benchmarks:
the abrasion of a seafloor at three depths in uniform wave energy is exact to
:math:`10^{-15}` m; a low cliff retreats by :math:`r E \Delta t` and stops at
sea level; nothing erodes in the lee of an island.


Pelagic rain
------------

A carbonate rain :math:`R_c` (export production, uniform or a map) and a clay
rain :math:`R_k` settle on the marine cells each step. The fraction of the
carbonate preserved at water depth :math:`w` is

.. math::

    f(w) = \begin{cases} 1 & w \le z_{lys} \\
                         \dfrac{z_{ccd} - w}{z_{ccd} - z_{lys}} & z_{lys} < w < z_{ccd} \\
                         0 & w \ge z_{ccd} \end{cases}

with :math:`z_{lys}` the lysocline and :math:`z_{ccd}` the carbonate
compensation depth, both given per event. The settled thickness over a step
is :math:`(R_c f(w) + R_k)\, \Delta t`, capped at the water depth; the dissolved
volume :math:`R_c (1 - f)\, \Delta t` is kept in the budget. A deposit thinner
than the stratigraphic floor (0.1 mm) is carried over to the next steps.

**Clay decreasing away from the coast** (``clay_decay``: :math:`L`). The clay
rate is the coastal rate times :math:`c`, the solution of

.. math::

    (I - L^2 \nabla^2)\, c = 0 \ \text{in the sea}, \qquad c = 1 \ \text{on land},

which is :math:`e^{-x/L}` at a distance :math:`x` from a straight coast and
follows the coastline around headlands and islands. On a lattice of spacing
:math:`\Delta x` the discrete solution is exactly :math:`\lambda^i` with
:math:`\cosh(\Delta x / L') = 1 + \Delta x^2 / (2 L^2)`. The operator is rebuilt
each step, as the coastline moves.

**Resuspension** (``resuspend``). The settled thickness is added to the input
of the marine diffusion of the same step instead of being laid in place; the
carbonate mud and the clay keep their lithology through the diffusion (their
own columns of the lithology transport) and are counted in the inputs of the
marine composition, so both are conserved with the rest of the marine
deposit.


Link to the geochemistry
------------------------

*Coastal plume* (``solute`` response). With :math:`q_k` the river dissolved
load of species :math:`k` delivered at the coastal exits per unit area, the
plume is :math:`(I - L^2 \nabla^2)\, c_k = q_k` with no flux across the coast,
as the turbid plume (land as identity rows, no boundary value; until
2026-12-10 the land held :math:`c_k = 0` and absorbed most of the plume); the
response factor is read at :math:`c_k`.

*Supply-limited burial* (``carbonate_supply``). With :math:`R_k` the marine
reservoir of the species (accumulated from the rivers by the geochemistry) and
:math:`y` the yield, the potential burial of a step :math:`B` (benthic
production plus settled pelagic carbonate) is scaled by

.. math::

    s = \min\left(1, \frac{y R_k}{B}\right),

and the reservoir loses what is buried, :math:`R_k \leftarrow R_k - s B / y`.
Over many steps the burial is bounded by the supply from weathering; when the
supply exceeds the potential production, the reservoir accumulates.


Karst dissolution
-----------------

Dissolution of carbonate rock is limited by the water that reaches
equilibrium with it (White, 1984; Kaufmann and Braun, 2001). goSPL uses the
runoff form

.. math::

    D = \alpha\, R\, \max\left(\frac{Q}{R A_0}, 1\right)^p,

with :math:`\alpha = C_{eq}/\rho_r` the volume of rock dissolved per volume
of water, :math:`R = \max(P - E, 0)` the runoff, :math:`Q` the discharge of
the step's flow accumulation (so :math:`Q/R` is the contributing area under
uniform rain) and :math:`A_0` the reference area. :math:`D` is applied on
subaerial land only, capped at ``max_dissolution`` per step, after the flow
accumulation and before the groundwater step (whose river routing carries
the same step's dissolved load).

The demand :math:`d = D \Delta t` (bulk thickness) is taken from the soluble
lithology piles layer by layer from the top. In layer :math:`k` with soluble
bulk :math:`C_k`, :math:`x_k = \min(C_k, d)` is removed, split among the
soluble piles in proportion; the insoluble remainder stays in the layer, and
the dissolution stops once the remainders met from the surface exceed the
residue ``cover``. The provenance piles of a layer are scaled with its bulk.
The surface and the cumulative erosion drop by :math:`\sum_k x_k`; the
dissolved solid volume is :math:`\sum_k x_k (1 - \phi_k)` per lithology.
With ``species`` it is added, times ``solute_per_m3``, to the source of the
river routing of that species, :math:`(I - W^T) L = s + s_{karst}`.

Tests (``tests/test_karst.py``): uniform lowering :math:`\alpha R t` to
round-off for :math:`p = 0` on a pure carbonate bedrock, lakes and the sea
untouched; selective removal and the residue cover on constructed columns;
a half-carbonate bedrock keeps its clastic pile; the focused rate against
its formula; the routed karst load between 0 and the dissolved amount; the
same surface at np=1 and np=3; a restart that reproduces the continuous run.

Numerics and parallel consistency
---------------------------------

Production and the pelagic rain are computed node by node, so they do not
depend on the number of processors. The open-water index and the clay decay
are linear solves on the mesh (``fgmres`` with block Jacobi), assembled on
owned rows; the index operator is built once, the clay operator every step.
The per-lithology routing adds one solve per lithology to each river and
cascade routing solve. With one lithology (dual lithology) none of this runs
and the results are unchanged bit for bit.


Benchmarks
----------

``benchmarks/test_carbonate.py``:

.. list-table::
   :header-rows: 1
   :widths: 26 44 30

   * - Test
     - Exact solution
     - Result
   * - Keep-up / give-up
     - half a metre above :math:`w^*` the platform reaches sea level and keeps
       up; half a metre below it drowns
     - both sides as predicted
   * - Drowning
     - depth increases at :math:`\sigma` once production has stopped
     - rate within 2 %
   * - Time-step independence
     - ODE :math:`dw/dt = -P(w)` (tight-tolerance reference)
     - :math:`10^{-4}` at 1 and 10 kyr
   * - Open-water index
     - parabolic ridge, :math:`E = 2 b L^2`
     - :math:`2 \times 10^{-6}` at two spacings and lengths
   * - Clay decay
     - 1-D strip, :math:`\lambda^i` and :math:`e^{-x/L}`
     - :math:`10^{-10}`; second order in :math:`\Delta x/L`
   * - Coastal erosion
     - abrasion at three depths, cliff retreat, island lee
     - :math:`10^{-15}` m; nothing in the lee
   * - Wave refraction
     - planar beach, Snell's angle at every depth
     - :math:`10^{-16}`
   * - Wave energy
     - strip :math:`(1 + \kappa\Delta x)^{-i}`; island shadow; two directions
     - :math:`10^{-14}`; nothing in the lee (``benchmarks/test_waves.py``)

``tests/test_lithologies.py`` and ``tests/test_carbonate.py`` check the
lithology split against dual lithology, the conservation of every lithology,
the carbonate and pelagic budgets, and the agreement of 1 and 3 processors.
