.. _ice:

==============================================
Ice sheets, glacial erosion and meltwater
==============================================

goSPL represents glaciers with a cheap, robust **diagnostic glacial-erosion
model**. Each step the ELA surface mass balance is routed downhill into an ice
discharge, from which an ice thickness, a basal sliding velocity, glacial
abrasion, till/moraine deposition, meltwater and an ice load are derived — one
linear solve, no time integration. The model is enabled by adding an ``ice``
section to the input file.

.. contents:: On this page
   :local:
   :depth: 1

.. note::

   **Why a diagnostic, not full ice dynamics.** A true Shallow-Ice-Approximation
   (SIA) thickness solve was implemented and then removed. The ice margin
   :math:`H \ge 0` is a *free-boundary (obstacle) problem*, on which an implicit
   ``F(H)=0`` thickness solve diverged on real continental runs; and an
   ice-dynamics solve is stiff and **over-thickens km-scale continental ice at
   coarse resolution** over goSPL's long (:math:`10^2`–:math:`10^4` yr)
   timesteps. The diagnostic below is physical and robust at any resolution and
   over those long steps, which is why it is the only model goSPL ships.

Surface mass balance
--------------------

The accumulation/ablation source :math:`\dot{m}` (m ice/yr) at each cell is a
fraction of the local precipitation set by the surface elevation relative to two
time-varying altitudes — the equilibrium-line altitude (``hela``) and the
ice-cap altitude (``hice``):

.. math::

   \mathrm{\dot{m}_i} = \mathrm{P_i} \cdot \min\!\left(1, \frac{\eta_i - h_{ela}}{h_{ice} - h_{ela}}\right)

Above the ice-cap altitude the cell accumulates the full local precipitation as
ice; between the ELA and the ice cap the fraction ramps linearly from 0 to 1;
below the ELA the ramp goes negative and the source becomes ablation (melt). The
accumulation part is scaled by ``accum_factor`` (a precipitation→ice conversion
fraction) and optionally capped at ``accum_max`` (m ice/yr); ablation is
amplified by ``melt``.

A degenerate-configuration guard zeroes the ice and returns immediately when
``hice <= hela`` or when the maximum surface elevation lies below the ELA.

.. note::

   For **global** models a single ELA is unphysical — it ranges from ~5000–6000 m
   in the tropics to near sea level at the poles. ``hela``, ``hice`` and
   ``hterm`` may therefore each be a **per-vertex map** rather than a scalar, and
   may vary **in time** through a ``glaciers`` time series (mirroring the
   precipitation ``climate`` block). The mass-balance ramp is then evaluated
   per node with its local ELA / ice-cap altitude, so the same run can grow
   tropical summit glaciers and polar ice sheets simultaneously. With a
   per-vertex terminus the depression fill of the ice routing is anchored at
   the lowest terminus of the map, and every cell at or below its own
   terminus is an ice-free outlet. (Before 2026-12-10 a run with any of
   these maps stopped at its first step.) See the
   :ref:`user guide <surfproc>` for the input syntax.

Ice routing and discharge
-------------------------

The **net mass balance** — accumulation above the ELA minus the ``melt``-scaled
ablation below it — is **routed downhill** on a *drainage-conditioned* bed using
a multiple-flow-direction (MFD) algorithm — the same flow-matrix / KSP machinery
that builds the river flow accumulation, with the number of directions set by
``icedir``. A single linear solve turns the per-cell net balance into an **ice
discharge** :math:`Q` (m\ :sup:`3`/yr) at each cell: the volume of ice passing
through it per year. Where downstream ablation has consumed all the upstream
accumulation the flux falls to zero — that is the toe of the glacier, emerging from
the mass balance rather than a hard cut-off. The ``melt`` factor sets how much
ablation is subtracted (``0`` = accumulation-only, ``1`` = true net balance,
``> 1`` = shorter/thinner tongues). There is no time integration of an
ice-thickness PDE.

Because the discharge is a single :math:`(\mathbf{I}-\mathbf{W}^{\!\top})`
solve, the routing surface must let **every cell above the glacier terminus
strictly drain** — no closed depressions and no flats — or the operator is
singular and the solve collapses to zero discharge (no ice). This conditioning
is built **in parallel**, anchored at the terminus (the physical ice outlet,
where ice melts out): a parallel priority-flood removes depressions and a
parallel flat-router gives every filled-flat cell a spill-ward direction, while
cells at or below the terminus and the domain edges act as absorbing outlets.
The result is partition-invariant (identical at any processor count) and
avoids gathering the whole mesh to one rank, so it scales to large meshes.

Ice thickness (Bahr scaling)
----------------------------

The **ice thickness** :math:`H` follows from a Bahr-type width–area (here
discharge) scaling of the discharge:

.. math::

   H = \mathrm{eheight}\,\cdot\,\mathrm{fwidth}\,\cdot\,Q^{\,0.3}

with the Bahr thickness factor ``eheight`` and width factor ``fwidth``. Thicker
ice forms where the routed discharge is larger (the trunk of the ice stream),
tapering to zero where there is no ice.

Basal sliding velocity (Glen sliding law)
-----------------------------------------

From that thickness and the bed-surface slope, goSPL derives the **basal sliding
velocity** :math:`u_b` from Glen's sliding law (the ``ice_velocity`` Fortran
kernel):

.. math::

   u_b \;=\; -A_s\,H^{\,n-1}\,|\nabla s|^{\,n-1}\,\nabla s,
   \qquad s = z_\mathrm{bed} + H

with sliding coefficient :math:`A_s` = ``slide`` and Glen exponent :math:`n` = ``glen``
(usually 3). The minus sign means that the ice slides down the surface gradient. This is a
Budd-type sliding law, :math:`|u_b| \propto \tau_b^{\,n}/N`, with the basal shear stress
:math:`\tau_b = \rho_i g H |\nabla s|` and the effective pressure :math:`N` taken as the
ice overburden :math:`\rho_i g H`, so ``slide`` absorbs :math:`(\rho_i g)^{n-1}`. Choose
it so that the sliding velocity (output ``iceUb``) matches observations, typically tens
of m/yr for temperate valley glaciers (see *Tuning the glacial model* below). Within a
step the velocity is bounded by the ice thickness and the surface slope, unlike a
balance velocity :math:`Q/(HW)` that grows with the catchment size; across steps it can
still grow if the abrasion steepens the bed (see *Numerical stability* below). It is
written to the output as ``iceUb`` and drives glacial abrasion.

On the mesh, :math:`u_b` of a cell is the largest sliding speed along its **downhill**
edges, those to a neighbour with a lower ice surface :math:`s`; a cell with no
downhill edge (the bottom of a hole in the ice surface) does not slide. Until
2026-12 the largest speed over all edges was taken, uphill ones included, so a cell
at the bottom of a hole slid at the speed of the steep slope up to its neighbours'
ice, abraded fastest where it was already deepest, and dug itself down without
bound (in a 10 km global run, 28 km/yr of sliding and a hole 22 km deep on the
Tibetan Plateau within 100 kyr). Runs with abrasion made before that change differ
wherever the steepest edge of an icy cell was an uphill one.

Glacial abrasion (vertical and lateral)
---------------------------------------

When ``abrasion.Kg > 0``, sliding ice abrades the bed (deepening valleys) at the
rate

.. math::

   E_g = K_g\,|u_b|^{\,l}

(``Kg`` and ``l`` in the ``abrasion`` block; since 2026-12-10 ``Kg`` may be a
per-vertex map, so cold-based ice, frozen to its bed, can abrade less than
temperate ice at the same sliding speed). The abrasion is masked to
subaerial, ice-covered cells (no marine abrasion; :math:`u_b` is already zero
where there is no ice).

An optional **lateral (valley-wall) erosion** term widens glaciated valleys
toward a U-profile. With ``abrasion.Kl > 0``, each wall cell flanking fast ice is
eroded at :math:`K_l\,|u_{b,\mathrm{neighbour}}|^{\,\mathrm{lat\_l}}`, tapered by
how much of the wall is in contact with the neighbouring ice column. The eroded
wall rock joins the same conserved till → moraine budget as the vertical
abrasion. ``lat_l`` (default = ``l``) is its velocity exponent. Both ``Kg`` and
``Kl`` default to ``0`` (abrasion off).

When **till handling is off**, the abraded material is added directly to the
erosion–deposition rate as an incision and flows into the fluvial sediment system
through the standard erosion path in all SPL flavours (``SPL``, ``nlSPL``,
``soilSPL``).

Glacial till and moraine deposition
-----------------------------------

When ``till.on`` is set (the default), the abraded rock is not released straight
into the rivers but carried as **till** by the ice and deposited as **moraine**
where the ice melts out — the ablation zone / terminus. Rock volume is conserved
(rock is moved, not created or destroyed). Two modes are used depending on
whether stratigraphy is active:

- **Bulk bed** (no stratigraphy): the abraded volume is redistributed as a
  bed-to-bed transport, so the net bed-volume change is exactly zero.
- **Stratigraphic**: the till is removed from the stratigraphic layers it was
  abraded from and re-deposited as a fresh moraine layer in the ablation zone.
  Under **dual lithology** the moraine is split into coarse and fine fractions
  carrying the abraded (ice-mixed) fine fraction, so the per-fraction solid
  budget stays balanced. The bed bulks up by the porosity contrast between the
  uncompacted till and the compacted source rock.

Independently of the bulk/stratigraphic split, the **deposition distribution**
has two options. With ``till.route: True`` (the default) the till is **routed
down the ice-surface flow network**: it is transported along steepest descent of
the surface :math:`s = z_\mathrm{bed} + H` and melts out progressively toward
each catchment's terminus, building moraine at the actual ice margins. This is a
transport-with-loss solved with the same MPI-correct flow-matrix / KSP machinery
as the river accumulation,

.. math::
   L_i = A_i + \sum_{u \to i} w_{ui}\,(1-f_u)\,L_u, \qquad D_i = f_i\,L_i,

where :math:`A_i` is the local abraded volume, :math:`L_i` the till load passing
through cell :math:`i`, and :math:`f_i = \min(1, \dot a_i \Delta t / H_i)` the
melt-out fraction (forced to 1 at the ice margin so no till leaks onto bare
ground). With ``till.route: False`` the **global** abraded volume is instead
spread across the whole ablation zone weighted by the local meltwater rate —
cheaper (no extra solve) but it decouples erosion and deposition across separate
ice masses. Both options conserve mass and are protected by dedicated tests.

**Moraine cap and outwash.** A cell keeps at most

.. math::
   c_i = \min\left(H_i,\ \max\left(0,\ \max_{j \in N(i)} z_j - z_i\right)\right)

of moraine in a step (on the bed after the step's abrasion): the till cannot
stand above the ice that carries it, and a moraine does not rise above the
highest neighbour, so no tower grows step after step. What the routing (or the
melt spreading) brings beyond :math:`c_i` is **outwash**: it joins the river
sediment load of that cell in the same step (the source of the sediment
routing, with the abraded composition under dual lithology, several
lithologies and provenance), so abraded rock = moraine + outwash. Since
2026-12-10; before, the whole till of a catchment was laid on its margin cell
(4 km in one 5 kyr step at the St Elias coast of a 10 km Earth mesh, a spike
that later made the whole ocean a lake through the depression fill). Earlier
runs with till have moraine towers at the margins of large glaciers; runs whose
moraines stay below the cap are unchanged.

Meltwater re-injection into the river network
---------------------------------------------

By default (``melt_conserve: True``) the glacial meltwater delivered to the
rivers is **discharge-conserving**. The precipitation that fell as ice above the
ELA is routed down-glacier and released as liquid meltwater where the ice melts
out, so the **total meltwater equals the total accumulation** — closing the
glacial water budget so downstream basins do not under-predict discharge. The
river accumulation step in ``flowAccumulation`` removes the precipitation that
was captured as ice from the river source and adds this meltwater back, so cells
downstream of glacier termini see the corresponding meltwater discharge instead
of losing it.

With ``melt_conserve: False`` goSPL reverts to the local precipitation-scaled
ablation rate,

.. math::

   \mathrm{m_i} = \max(-\dot{m}_i, 0)\;\Omega_i\;[H_i > 0]

which is cheaper but generally returns less water than fell as ice.

Ice loading and flexure
-----------------------

When ``flexure`` is enabled, the diagnostic ice thickness is used as the ice load
in the flexural-isostasy computation: the change in ice thickness since the last
flexure solve is converted to an equivalent load (scaled by :math:`\rho_i / \rho_c`)
and applied through the existing flexure path, so a growing ice sheet drives
isostatic subsidence and deglaciation drives rebound.

goSPL keeps the ice already loaded on the plate (``iceFlex``) and updates it only
when the flexure is solved, so with ``flexure: interval`` > 1 the load is the change
over the whole interval, and ice that disappears is unloaded (rebound). The ice
present at the start of a run is taken as already compensated (not loaded): the
initial topography is assumed in isostatic balance with it. The loaded ice is part of
the restart state. Before 2026-12-10 the reference was reset every step, so with an
interval > 1 only the last step's change of the interval was loaded, and a cell
whose ice vanished kept its depression: runs with ice, flexure and an interval of 1
are unchanged.

Coupling to the river system (flow and sediment)
------------------------------------------------

The glacial model is **fully diagnostic** and feeds the fluvial machinery rather
than running in isolation: it never modifies the river equations directly, but
each step it edits the same fields the rivers act on. There are two coupling
channels, water and sediment, both resolved **within a single timestep**.

**Water — redistributed runoff.** The ice discharge and the river discharge are
solved with the *same* MFD flow-accumulation operator. The glacier acts as a
spatial redistributor of runoff in the river source vector:

- precipitation that falls above the ELA becomes ice and is **removed** from the
  river runoff (the high catchment is starved of that water);
- the same water is routed down-glacier and **re-injected** as liquid meltwater
  where the ice melts out (``iceMelt``), so by default (``melt_conserve: True``)
  the water removed above the ELA returns to the river network at the terminus
  rather than being lost.

**Sediment — abrasion to fluvially-reworkable moraine.** Glacial abrasion lowers
the bed under fast-sliding ice; with ``till.on`` that material is carried by the
ice and laid down as moraine where the ice melts out (a conserved bed-to-bed
transport). The coupling to rivers is *indirect but deliberate* — the abrasion
and moraine reshape the topography, and the fresh moraine becomes erodible
material that the rivers entrain and transport the **same** step. (With
``till.on`` off, the abraded material instead enters the fluvial sediment flux
directly through the SPL erosion path.)

**Within-step ordering** (see the time loop in ``model.py``):

#. diagnose the glacial state — discharge, thickness, sliding velocity,
   abrasion, meltwater;
#. river flow accumulation — now with the meltwater re-injected and the
   above-ELA precipitation removed;
#. fluvial incision/deposition (stream-power law);
#. glacial till — abrade the bed and deposit moraine, run **before** fluvial
   deposition so the moraine is reworked this step;
#. flow accumulation + fluvial sediment transport — reworks the fresh moraine;
#. marine deposition and hillslope diffusion.

So in one step the ice first redistributes the *water* (stronger rivers at the
toe, weaker above the ELA), then redistributes *sediment* into moraines, and
the rivers immediately act on both the new discharge field and the new moraine.

Tuning the glacial model
------------------------

The parameters act on separate parts of the model, so they are best tuned in this
order, each checked on the first outputs of a short run:

1. **Ice extent**: ``hela``, ``hice`` and ``hterm`` (or their ``evol`` file), with
   ``accum_factor``/``accum_max`` and ``melt``. Compare the ice-covered area
   (``iceH`` > 0) with mapped or reconstructed glaciers. Raising ``melt`` shortens and
   thins the tongues; ``accum_max`` prevents unrealistically thick ice under heavy
   precipitation.
2. **Ice thickness**: ``eheight`` and ``fwidth`` scale :math:`H` linearly. Compare
   ``iceH`` with typical thicknesses (a few tens to a few hundred metres for valley
   glaciers).
3. **Sliding velocity**: ``slide`` scales :math:`u_b` linearly (for a given
   thickness and slope), so a run whose ``iceUb`` is too low or too high by a factor
   :math:`f` is corrected by multiplying ``slide`` by :math:`1/f`. Temperate valley
   glaciers slide at tens of m/yr; compare with velocity maps where they exist.
   Because the thickness and the slope are set by steps 1 and 2 and by the
   topography, tune ``slide`` last of the three.
4. **Erosion**: ``Kg`` and ``l`` (vertical abrasion) and ``Kl``/``lat_l`` (valley
   walls). Field studies find the abrasion rate growing roughly linearly
   (Humphrey and Raymond, 1994) to quadratically (Herman et al., 2015; Koppes et
   al., 2015) with the sliding velocity. With the velocities fixed in step 3, choose
   ``Kg`` from the target abrasion rate (output ``iceAbr``, m/yr) at the fastest
   cells, and keep the stability condition below in mind.

The ``glacial_erosion`` example of goSPL-examples uses ``slide: 0.3`` and
``Kg = Kl = 3e-5`` with ``l = 1`` and ``dt = 5`` kyr: after 100 kyr the ice slides at
about 1 m/yr over most of the glaciers (median 0.8 m/yr, 99 % below 15 m/yr) and up to
about 80 m/yr in the steep outlet valleys, with abrasion of up to about 2 mm/yr
(with the downhill-edge velocity of 2026-12; the median was 1.7 m/yr before).

Numerical stability
-------------------

The glacial state is diagnosed at each step, so it does not need short steps itself.
The **abrasion**, however, is applied explicitly, as :math:`E_g\,\Delta t` per step,
and the sliding velocity grows with the cube of the surface slope (for ``glen = 3``).
A step that erodes a lot compared with the local relief therefore steepens the bed,
which accelerates the ice, which erodes more at the next step: a **runaway**.

Until 2026-12 the sliding speed also counted uphill edges (see *Basal sliding
velocity* above), and that was the main source of runaways: a cell deepened by the
abrasion took its speed from the slope up to its neighbours and deepened faster. In
the ``glacial_erosion`` example with ``dt = 5`` kyr, ``Kg = 1e-4`` then ran away
within 50 kyr (maximum ``iceUb`` 110 m/yr at 10 kyr, 550 m/yr at 30 kyr, 77 km/yr at
50 kyr); with downhill edges only it is stable over 100 kyr (maximum ``iceUb`` 63 m/yr
at 10 kyr, 120 to 132 m/yr from 40 kyr on; peak abrasion about 65 m per step), and so
is ``Kg = 3e-5``. A runaway is still possible when one step removes more than the
local relief.

**How to recognise it.** The maximum of ``iceUb`` and ``iceAbr`` grows from one
output to the next by large factors instead of settling (e.g. hundreds of m/yr, then
km/yr), followed in the log by
``Non-linear hillslope SNES failed to converge``, a switch of the marine diffusion to
the Picard solver, and finally an abort of the flow solve with
``DIVERGED_NANORINF`` (the elevation has become non-finite).

**What to do.** Keep the peak abrasion per step, ``max(iceAbr) * dt``, small compared
with the relief of the glaciated valleys (in the example, up to about 65 m per step
was stable). In practice:

- reduce ``Kg`` (and ``Kl``), to which the abrasion is proportional;
- or reduce ``dt``, to which the per-step erosion is proportional, at the cost of
  more steps;
- check the first one or two outputs of a new configuration: if ``max(iceAbr) * dt``
  is already tens of metres, reduce one of the two before running further;
- do **not** reduce ``slide`` to fix a runaway if the velocities are realistic: it
  trades a numerical problem for unrealistic ice dynamics. Lower ``Kg`` instead, so
  that the realistic velocities give realistic abrasion rates.

Output
------

Four ice fields are written to the HDF5 / XDMF output whenever the ice model is
on:

- ``iceH`` — ice thickness (m); restored on restart;
- ``iceUb`` — basal sliding speed (m/yr);
- ``iceMelt`` — ablation meltwater (m\ :sup:`3`/yr) re-injected into the rivers
  (the glacial contribution to downstream discharge);
- ``iceAbr`` — glacial abrasion rate :math:`E_g = K_g|u_b|^{l}` (m/yr); zero
  where abrasion is off (``Kg = 0``).
