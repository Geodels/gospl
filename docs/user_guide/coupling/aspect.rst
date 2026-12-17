.. _coupling_aspect:

======================
Coupling with ASPECT
======================

`ASPECT <https://aspect.geodynamics.org>`_ computes mantle and lithosphere
deformation; goSPL computes the erosion, transport and deposition at the
surface. They can be coupled one way (goSPL driven by the surface motion of a
finished ASPECT run) or two ways (goSPL moves ASPECT's surface during the
run). Design, choices and limits: ``docs/DESIGN_ASPECT_COUPLING.md`` in the
goSPL repository.

.. _coupling_aspect_oneway:

One way: ASPECT's surface motion as goSPL tectonics
---------------------------------------------------

``scripts/aspect_to_gospl.py`` reads the visualisation output of an ASPECT run
(its ``solution.pvd`` and the ``.pvtu``/``.vtu`` files), takes the velocity at
the top surface at each output time, interpolates it onto the nodes of a goSPL
mesh and writes, for each interval between two ASPECT outputs, one goSPL
tectonic event: ``tec_<i>.npz`` (keys ``h``, the horizontal rate, and ``t``,
the vertical rate, m/yr) and ``tectonics.yml``, the ``tectonics:`` block to
paste into the goSPL input:

.. code-block:: bash

    python scripts/aspect_to_gospl.py --aspect output/solution.pvd \
        --mesh data/mesh.npz --outdir data/aspect_tec

    # spherical shell, goSPL times as ages, free-surface uplift, every 2nd output
    python scripts/aspect_to_gospl.py --aspect output/solution.pvd \
        --mesh data/globe.npz --outdir data/aspect_tec \
        --time-offset=-50e6 --uplift surface-rate --every 2

- **Geometries**: a 3-D box on a flat goSPL mesh (goSPL x, y = ASPECT x, y
  minus ``--xy-offset``), a 2-D box (the profile along ``--profile-axis``,
  uniform across), a 3-D spherical shell or chunk on a global goSPL mesh (the
  horizontal velocity scaled to goSPL's radius, the same angular velocity;
  ``--keep-speed`` keeps the linear speed).
- **The surface** is the highest point of each vertical (or radial) column of
  the volume output (``--surface-band``); ``--surface all`` when the files hold
  the surface only.
- **Vertical rate**: the vertical (radial) velocity (default), the rate of
  change of the surface height with a free surface (``--uplift surface-rate``),
  or of a field such as ``dynamic_topography`` (``--uplift field-rate
  --uplift-field``).
- **Interpolation** is linear in the triangles of the ASPECT surface;
  goSPL nodes outside it take the nearest value or zero (``--outside``).
- **Time**: goSPL time = ASPECT time + ``--time-offset`` (a negative value is
  written ``--time-offset=-50e6``); ``--every``, ``--tmin``, ``--tmax`` select
  outputs; the rate of an interval is the mean of its two outputs
  (``--velocity-at start`` for the first one); ``--seconds`` if ASPECT wrote
  seconds.
- With horizontal rates, goSPL needs ``advect`` in its ``domain`` block
  (``interp`` with ``interp_remap`` on a sphere).

.. _coupling_aspect_twoway:

Two way: goSPL moves ASPECT's surface
-------------------------------------

goSPL's ASPECT plugin, the mesh deformation model ``gospl``
(``contrib/aspect`` in the goSPL repository: ``gospl.h``, ``gospl.cc``,
``CMakeLists.txt``, ``README.md``), is compiled against an ASPECT configured
with ``ASPECT_WITH_PYTHON`` and loaded by ASPECT as a shared library: it
needs no change to ASPECT (one small patch to ASPECT's Stokes solver is
recommended for long runs, see *Build*). At every ASPECT step it calls goSPL's Python module
``gospl.coupling.aspect``: ASPECT gives goSPL the velocity of its top surface
at goSPL's nodes (with the other solution fields), goSPL uses it as uplift and
horizontal motion, runs its processes and returns the change of the
topography, which moves ASPECT's surface, so ASPECT carries the load of
erosion and deposition.

.. note::

    The plugin is written against ASPECT ``main`` of November 2026. It is
    compiled and run on NCI Gadi with ASPECT 3.2.0-pre and
    deal.II 9.8.0: both examples, the 2-D rift and the 3-D spherical shell
    (:ref:`results <aspect_rift_gadi>`). The goSPL side is also tested without
    ASPECT (see *Testing without ASPECT*). A global coupled study (present-day
    Earth, ASPECT on 96 ranks with goSPL on 48 of them and a 10 km goSPL mesh,
    5 kyr steps) runs on Gadi with the patch of
    *Build*, step 1.

Build
^^^^^

1. ASPECT configured with Python, using the Python environment goSPL is
   installed in::

       cmake -D ASPECT_WITH_PYTHON=ON -D Python3_EXECUTABLE=$(which python3) <aspect source>
       make

   For long runs, apply goSPL's patch to the ASPECT source first (checked
   against ASPECT ``fb0a70cde``)::

       cd <aspect source>
       git apply <gospl source>/contrib/aspect/patches/aspect-bicgstab-fallback.patch

   then ``make`` in the build directory. The surface stabilization the plugin
   asks for (see *Surface stabilization* below) makes ASPECT's velocity block
   non-symmetric, so its expensive Stokes steps solve that block with
   BiCGStab, which can break down on one right-hand side and stop the run
   (``The iterative (top left) solver in BlockSchurPreconditioner::vmult did
   not converge``). The patch stops a diverging BiCGStab (residual above 1e8
   times its initial value) and redoes only that solve with FGMRES (basis
   100, at most 300 iterations, its iterate kept: the outer solver checks the
   true residual); the next solve tries BiCGStab again, and results are
   unchanged when BiCGStab converges. It prints ``A block: BiCGStab failed
   ...`` and ``A block: FGMRES converged|stopped after N iterations`` to the
   job's standard output. In the global coupled study it caught a breakdown
   at the 5th coupled step, which had stopped the run twice without it (633
   BiCGStab iterations, then 300 of FGMRES; that Stokes solve took 85 outer
   iterations, the processes-off control 72), and none occurred from 205 to
   290 kyr. Details and the history of its tolerances: ``contrib/aspect/README.md``.
   To replace an earlier version of the patch: ``git checkout
   include/aspect/simulator/solver/block_stokes_preconditioner.h``, then
   ``git apply`` and ``make``.

   If deal.II was built with PETSc, petsc4py must use that same PETSc library
   (one PETSc per process).

2. The plugin, against that ASPECT build::

       cd contrib/aspect
       cmake -D Aspect_DIR=<ASPECT build directory> -D Python3_EXECUTABLE=$(which python3) .
       make                                  # libgospl.release.so

Set-up
^^^^^^

A two-line script next to the ASPECT parameter file, here
``gospl_surface.py``, loads goSPL's module and names the goSPL input:

.. code-block:: python

    from gospl.coupling.aspect import *
    configure(input="gospl.yml", outer_radius=6336.0e3)   # shell: ASPECT's outer radius

and the ASPECT parameter file selects the plugin:

.. code-block:: text

    set Additional shared libraries = <path>/libgospl.so   # loads libgospl.release.so

    subsection Mesh deformation
      set Mesh deformation boundary indicators = top: gospl
      subsection goSPL
        set Script path = ./
        set Script name = gospl_surface
        set MPI ranks for goSPL = 1
      end
    end

.. list-table:: Parameters of the plugin (``subsection Mesh deformation / goSPL``)
   :header-rows: 1
   :widths: 34 16 50

   * - Parameter
     - Default
     - Meaning
   * - ``Script path``
     - ``./``
     - folder of the script
   * - ``Script name``
     - ``gospl_surface``
     - the script, without ``.py``
   * - ``MPI ranks for goSPL``
     - 1
     - goSPL runs on the first ranks of the run (at most all); the other ranks
       wait while goSPL runs, as with FastScape
   * - ``List of additional ASPECT quantities``
     - none
     - ``strain rate``: also sent to goSPL (the velocity, pressure, temperature
       and every compositional field are always sent)

.. list-table:: Options of ``configure`` (``gospl.coupling.aspect``)
   :header-rows: 1
   :widths: 22 78

   * - Option
     - Meaning
   * - ``input``
     - the goSPL input file (required)
   * - ``datum``
     - goSPL elevation of ASPECT's undeformed top (m, default 0)
   * - ``xy_offset``
     - 3-D box: ASPECT x, y minus goSPL x, y (m)
   * - ``outer_radius``
     - spherical shell: ASPECT's outer radius (m, required)
   * - ``profile_axis``, ``profile_spacing``
     - 2-D box: the goSPL axis along ASPECT's profile (``x`` or ``y``) and the
       spacing of the profile points (default the goSPL node spacing). Each
       goSPL node's change is shared between its two nearest profile points
       by linear weights. Set the spacing to that of ASPECT's surface
       vertices (not of the nodes of its quadratic elements): ASPECT's
       surface follows its vertices, linearly between them, and only on that
       grid does the returned profile hold goSPL's volume. ``"aspect"``: the
       profile points are ASPECT's surface vertices themselves, also on a
       graded mesh (recommended; see *ASPECT's surface spacing* below)
   * - ``smoothing``
     - length (m) over which the returned change is smoothed, about ASPECT's
       surface spacing when goSPL's mesh is much finer (ASPECT gives each of
       its surface nodes the change at the nearest goSPL node), or to keep
       out of ASPECT's load the wavelengths its elements cannot resolve; the
       smoothing keeps the volume of the change, open edges included.
       ``"aspect"``: at each goSPL node, the spacing of ASPECT's surface
       vertices there (recommended; see *ASPECT's surface spacing* below)
   * - ``exchange``
     - spherical shell or 3-D box: spacing (m) of the points where ASPECT is
       evaluated, instead of every goSPL node (default). Set it to about
       ASPECT's surface cell size when goSPL's mesh is much finer: evaluating
       ASPECT at the 5.9 M nodes of a 10 km global mesh costs more than
       ASPECT's own step. goSPL interpolates the velocity and the fields
       linearly in the triangles of the points, and returns at each point the
       area-weighted mean change of the goSPL nodes nearest to it (the
       returned volume is goSPL's). Checked through the mock ASPECT: 0.35 %
       from the full exchange (589 points for 3,000 nodes, a rigid rotation
       and radial uplift, erosion off). ``"aspect"``: ASPECT's own surface nodes, which
       the ``gospl`` plugin sends (recommended with a fine goSPL mesh): each
       ASPECT node then receives its own change. With quasi-uniform points,
       ASPECT gives each node the value of the nearest point, so
       neighbouring nodes share or skip points and the surface takes steps
       at its node spacing, which made ASPECT's Stokes solve slower at every
       coupled step (200 to more than 1000 iterations against 80 in a
       present-day test). Checked through the mock ASPECT:
       0.25 % from the full exchange on the sphere (800 nodes), round-off
       on the box
   * - ``time_offset``
     - goSPL time minus ASPECT time (years), after the spin-up
   * - ``relative``
     - ``True``: ASPECT's initial surface is its undeformed top, not goSPL's
       elevation, and only changes are exchanged (default ``False``); see
       *Relief that ASPECT does not support*
   * - ``advect_relief``
     - ``relative=True`` only: also return the horizontal motion of goSPL's
       whole relief (default ``False``). See *Relief that ASPECT does not
       support*
   * - ``smooth_motion``
     - ``relative=True`` with ``smoothing`` only: goSPL's own surface takes
       the tectonic change (ASPECT's uplift and the horizontal motion of
       ASPECT's surface) smoothed as it is returned to ASPECT (default
       ``False``). Recommended where the surface velocity converges (a
       trench); see *Relief that ASPECT does not support*
   * - ``spinup``
     - ASPECT time (years, default 0) until which goSPL is frozen and
       ASPECT's surface moves with ASPECT's own vertical velocity (a free
       surface); goSPL time = ASPECT time - ``spinup`` + ``time_offset``.
       Meant for ``relative=True``
   * - ``load``
     - ``None`` (default) or a dict: ASPECT carries the erosion, the
       deposits and the sea's water with their real density instead of the
       density of its top material (``relative=True`` only); see *Density of
       the load*
   * - ``record``
     - folder where goSPL's first rank saves ASPECT's velocity at all the
       exchange points at every ASPECT step, for a later ``replay``; needs
       ``exchange``. See *One-way runs*
   * - ``replay``
     - folder written by ``record``: goSPL runs with the recorded velocity of
       the same ASPECT step instead of this run's (no feedback of ASPECT's
       response on goSPL), ASPECT's surface still moves with its own
       velocity; needs ``exchange``, the same ASPECT mesh and steps. See
       *One-way runs*
   * - ``load_factor``
     - factor (>= 0, default 1) on the load of goSPL's erosion and deposition
       returned to ASPECT; goSPL's run is unchanged. See *One-way runs*
   * - ``verbose``
     - goSPL's verbose output and a line per coupling step: ASPECT's time,
       goSPL's steps and the volume of the change returned to ASPECT (m³),
       split into ASPECT's vertical velocity (``uplift``), goSPL's
       erosion and deposition (``erosion/deposition``, zero on a closed
       sphere up to the solver tolerance) and the rest (``advection``: the
       horizontal motion of the relief, which keeps the volume only where
       the surface velocity has no divergence). The same numbers are kept in
       the adapter's history (``volume_uplift``, ``volume_sediment``,
       ``volume_advection``)
   * - ``fields_hook``
     - ``f(model, fields)``, called at each ASPECT step before goSPL runs with
       ASPECT's other fields on goSPL's nodes (see *ASPECT's other fields*)

- **Geometries**: a 3-D box on a flat goSPL mesh, a 3-D spherical shell (or
  chunk) on a global goSPL mesh (the horizontal velocity scaled to goSPL's
  radius, the same angular velocity), a 2-D box on a flat goSPL strip along
  ASPECT's profile (the profile's velocity at every node; the change averaged
  across the strip).
- **Topography**: goSPL is the master: ASPECT's initial surface is goSPL's
  initial elevation minus ``datum`` (with ``relative=True``, ASPECT's
  undeformed top).
- **Load**: goSPL's flexure must be off; ASPECT carries the load.
- **Horizontal motion** needs ``advect`` in the goSPL input (``interp`` with
  ``interp_remap`` on a sphere).
- **Sediment tagging**: a compositional field ``sediment_age`` takes the model
  time at the top boundary (``set Fixed composition boundary indicators =
  top``, model ``mesh deformation``), as with the FastScape plugin.
- **Outputs**: goSPL writes its own outputs (its ``tout``) in its output
  folder; ASPECT's visualisation shows its deformed surface.

ASPECT's other fields
^^^^^^^^^^^^^^^^^^^^^

``List of additional ASPECT quantities`` is set in the **ASPECT parameter
file** (subsection ``Mesh deformation / goSPL``, e.g. ``= strain rate``), not
in the script. Each step, ASPECT sends goSPL the velocity, pressure,
temperature, every compositional field (by its name) and these additional
quantities at goSPL's nodes. goSPL uses the velocity; to use the other fields,
give ``configure`` a hook, called at each ASPECT step before goSPL runs, with
the fields on goSPL's local nodes:

.. code-block:: python

    import numpy as np
    from gospl.coupling.aspect import *

    def erodibility_from_strain_rate(model, fields):
        sr = fields["strain rate"]                       # 1/s
        model.sedfacVal = 1.0 + 2.0 * np.clip(sr / 1.0e-15, 0.0, 1.0)

    configure(input="gospl.yml", fields_hook=erodibility_from_strain_rate)

``model.sedfacVal`` multiplies goSPL's erodibility ``K`` node by node (leave
the ``sedfactor`` block out of the goSPL input: its maps would replace it at
every step). A rock-type compositional field can set it the same way.

ASPECT's surface spacing
^^^^^^^^^^^^^^^^^^^^^^^^

``smoothing`` and, on a 2-D box, ``profile_spacing`` should match the spacing
:math:`\Delta` of ASPECT's surface vertices. The smoothing solves
:math:`(I - L^2\nabla^2)\,s = \Delta h`, which keeps a fraction
:math:`1/(1 + (2\pi L/\lambda)^2)` of a wavelength :math:`\lambda`. With
:math:`L = \Delta` the wavelengths ASPECT's surface cannot carry are removed
(9 % of :math:`2\Delta` kept, 29 % of :math:`4\Delta`) and the resolved ones
kept (72 % of :math:`10\Delta`, 91 % of :math:`20\Delta`). A much larger
length also blurs real loads (22 % of :math:`10\Delta` kept at
:math:`L = 3\Delta`). Without smoothing, when goSPL's mesh is much finer
than ASPECT's surface, each ASPECT node takes the change at its nearest goSPL
node, a noisy load. When goSPL's mesh is not finer than ASPECT's surface,
leave ``smoothing`` unset.

ASPECT has no parameter for :math:`\Delta`: it follows from the geometry
and the refinement. On a box, :math:`\Delta` = ``X extent`` / (``X
repetitions`` :math:`\times 2^n`), with :math:`n` the refinement level
reached at the top (``Initial global refinement`` plus the adaptive levels
of the top cells): the Andean margin example has 800 km in 8 repetitions and
level 5 at the top, :math:`\Delta` = 3,125 m. On a shell or a mesh refined
during the run it is easier to let goSPL measure it:
``smoothing="aspect"`` and ``profile_spacing="aspect"`` read ASPECT's
surface nodes, which the ``gospl`` plugin sends at set-up and after each
mesh refinement, with the degree :math:`p` of ASPECT's mesh deformation
elements (ASPECT's ``Stokes velocity polynomial degree``, 2 by default):
these nodes are the support points of the elements, :math:`1/p` of a cell
apart. On a 2-D box the profile points are then the vertices (every
:math:`p`-th node along the surface, graded meshes included) and the
smoothing length at a goSPL node the length of the vertex interval around
it; on a box or a shell it is :math:`p` times the distance between the
ASPECT surface nodes nearest to the node. A refined region (a trench, a rift
axis) gets its own shorter length. A plugin built before it sent the degree
is read as degree 2, with a message in the log.

Relief that ASPECT does not support
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

goSPL's elevation becomes ASPECT's surface. If ASPECT's density structure
does not hold that relief up (today's topography in a mantle model without
the crust and the lithosphere that support it), ASPECT relaxes it at metres
per year, goSPL takes that motion as uplift and subsidence, and the coupled
surface soon swings out of control (a present-day global test reached
-25 / +26 km after two goSPL steps). Either build the support
into ASPECT (crustal thickness and density, a lithosphere from seafloor ages)
or exchange only changes:

.. code-block:: python

    configure(input="gospl.yml", outer_radius=6371.0e3,
              relative=True,      # ASPECT starts from its undeformed top
              spinup=1.0e5)       # ASPECT alone for 100 kyr, goSPL frozen

- With ``relative=True`` ASPECT's surface starts undeformed and is, at every
  step, the change of goSPL's elevation since the start, while goSPL keeps
  the real relief for its surface processes. ASPECT sees the load of the
  erosion and deposition and returns the motion it causes, but not the
  stresses of the relief itself.
- The horizontal motion moves goSPL's whole surface, and ASPECT's surface
  does not hold all of it: goSPL carries the difference, its surface minus
  ASPECT's, with the motion (the same advection or plate interpolation as
  its elevation, without the re-extrapolation of a flat mesh's edge nodes,
  `setCarried`) and returns its change minus the change of
  that carried field. The difference starts as the initial relief and gains,
  at every exchange, what goSPL changed and ASPECT did not receive: the
  part of the erosion and deposition the load correction does not pass on
  (``1 - rho_e / rho_top`` of it, and the water term), and the spin-up and
  replay corrections. ASPECT's surface then moves with its own vertical
  velocity, the erosion and deposition (and their load) and the horizontal
  motion of its own surface only. ``advect_relief=True`` also returns the
  horizontal motion of goSPL's whole relief: ASPECT then receives the
  lateral shift of a relief it does not hold as a surface load, 150 to
  170 m rms on land over 1 Myr on the 10 km Earth with plate velocities
  (400 m in Tibet), more than the erosion (94 m). The carried field is saved
  with the checkpoints (``aspect_adapter_relief.npy``); a run restarted from
  a checkpoint without it takes goSPL's elevation at the restart as that
  field.
- goSPL moves its surface with ASPECT's surface velocity, which ASPECT only
  resolves at its own surface spacing. Where that velocity converges onto a
  point where it stops (a trench, where the plate's horizontal velocity
  changes sign within a few km), the part of the tectonic change below the
  exchange spacing piles up there: ASPECT never receives it (the returned
  change is smoothed), its load cannot relax it, and weak surface processes
  do not remove it. It grows into ridges and troughs of km amplitude in
  goSPL's surface, held in the carried field, while ASPECT's surface stays
  a smooth slope. An exact fine-grid solution of the same surface motion
  builds the same ridges: they come from the velocity field, not from the
  advection scheme (``iioe2``, less diffusive than ``upwind``, makes them
  larger), and a finer exchange profile does not remove them, since the
  velocity is still ASPECT's. ``smooth_motion=True`` lets goSPL's surface
  take the tectonic change smoothed as it is returned (goSPL's change minus
  the advection of the carried field and minus its erosion and deposition),
  so goSPL's surface minus the carried field stays ASPECT's surface at
  goSPL's nodes and only goSPL's relief, erosion and deposition hold
  detail below the exchange spacing. The returned change and the volume
  are unchanged. On the 625 m strip of the Andean margin example (exchange
  every 3,125 m, processes off, 1 Myr) it brings the second-difference
  roughness of goSPL's surface near the trench from 81 m to 11 m (ASPECT's
  17 m) and goSPL's departure from ASPECT's surface from 478 m to 54 m rms.
- A flat surface is not in balance with the mantle below either: the dynamic
  topography grows on it over the relaxation time of the surface (about
  10 kyr per 10\ :sup:`21` Pa s over 1,000 km). goSPL would take that
  growth as uplift, although today's relief already contains the dynamic
  topography. ``spinup`` runs ASPECT alone first: until that ASPECT time
  goSPL is frozen and ASPECT's surface moves with ASPECT's own vertical
  velocity (an explicit free surface, stabilized like goSPL's); goSPL's
  clock then starts at its ``start`` time. Choose it a few relaxation times
  long, and check in ASPECT's ``Topography`` statistics that the surface has
  stopped changing quickly by then.

Density of the load
^^^^^^^^^^^^^^^^^^^

ASPECT fills a change of its surface with the material of its top cells. In
a model whose top material is mantle, or a crust whose density is corrected
to hold today's elevation (about 3,000 kg/m³ on land; about 3,700 kg/m³ at sea,
where it also stands for the water ASPECT does not have), a deposit under the
sea then weighs three to four times its real load, (1 - φ)(ρ\ :sub:`g` -
ρ\ :sub:`w`) ≈ 1,000 kg/m³. With ``load`` (``relative=True`` only) the
adapter returns, at every node,

.. math::

    \Delta h_{ASPECT} = \Delta h - e + \frac{\rho_e\, e + \rho_w\, \Delta w}{\rho_{top}}

where Δh is goSPL's change of elevation, e goSPL's erosion and deposition
over the interval (the change of ``erodep`` minus what the horizontal motion
moved, `movedErodep`), ρ\ :sub:`e` the density of a deposit ((1 - φ)
ρ\ :sub:`g` plus water in the pores under the sea, at the start of the
interval) or of the eroded rock, and Δw the change of the sea's depth over
the node (deposits, erosion, ASPECT's own vertical motion and the sea level;
lakes are not loaded). With ``relative=True`` the depth at the start of the
interval is measured on the starting surface carried with the horizontal
motion of goSPL's relief: that relief is not a load in ASPECT, so a moving
coast carries its water with it instead of loading ASPECT. The part of the change that is ASPECT's own motion
(its uplift, the horizontal motion of its own surface; Δh is taken without
the motion of goSPL's initial relief, see above) is returned unchanged, and
goSPL keeps its own elevation. The water term carries the water that fills a
subsiding seafloor: the isostatic response at sea grows by about
ρ\ :sub:`m` / (ρ\ :sub:`m` - ρ\ :sub:`w`), one ASPECT step behind.

.. code-block:: python

    def top_density(model, fields):
        # ASPECT's density at its surface, from its fields (as fields_hook
        # receives them): here a mantle of 3300 kg/m3 at 1600 K and two
        # correction fields of +-1000 kg/m3
        T = fields["temperature"]
        return 3300.0 * (1.0 - 3.0e-5 * (T - 1600.0)) \
            + 1000.0 * (fields["dense"] - fields["light"])

    configure(input="gospl.yml", outer_radius=6371.0e3, relative=True,
              load=dict(top_density=top_density,  # or a number (kg/m3)
                        grain_density=2650.0,     # deposits: grains (kg/m3)
                        porosity=0.4,             # and their porosity
                        eroded_density=2650.0,    # eroded material (kg/m3)
                        water_density=1030.0,
                        water=True))              # the sea's water load

The adapter's history keeps the volume of the correction (``volume_load``).
The density of ASPECT's top material must be positive on every node.

One-way runs
^^^^^^^^^^^^

In a coupled run goSPL's loads move ASPECT's surface, and goSPL takes that
motion as uplift: the response feeds back on erosion and deposition. To
separate the response from the feedback:

- the **control** (goSPL's processes off, or any reference run) records the
  velocity ASPECT gives goSPL at every step, ``record="<folder>"``
  (``v_<ASPECT step>.npz`` and ``points.npy``, a few hundred kB a step at
  ASPECT's surface nodes);
- the **one-way run** starts from the same ASPECT state with
  ``replay="<folder>"``: goSPL runs with the control's velocity of the same
  step, so its erosion and deposition are those of a surface that does not
  feel its own loads, while ASPECT carries them and its surface moves with
  its own velocity. The adapter returns goSPL's change plus
  (u\ :sub:`ASPECT` - u\ :sub:`recorded`) times goSPL's interval, the
  vertical motion goSPL did not take (the difference of the horizontal
  velocities is neglected); with ``load`` the sea's depth is measured on
  ASPECT's surface, goSPL's elevation plus that accumulated difference,
  which is saved with the checkpoints (``aspect_adapter_offset.npy``).

Coupled minus one-way is then the feedback, one-way minus control the
response to the loads without it. Both runs need the coarse exchange
(``exchange``: its points do not depend on the number of goSPL ranks, which
may differ), the same ASPECT mesh and the same ASPECT steps (a fixed
``Maximum time step``); the adapter checks the points and the time of every
step and stops if a step was not recorded (start the one-way run once the
control is ahead of it). With ``Initial adaptive refinement``, ASPECT repeats
step 0 after each refinement, on more surface nodes each time; the record
keeps the last pass, and the one-way run gives the earlier passes, whose step
size is zero, a zero velocity.

``load_factor=f`` multiplies the load of goSPL's erosion and deposition
that ASPECT receives (with ``load``: their mass and the sea water they
displace; without: the change of the topography they make), goSPL's own
run unchanged: with ``replay`` and f = 2, one-way minus control is twice
that of f = 1 if ASPECT's response is linear in the load. ``f = 0`` returns
ASPECT's own motion only.

.. code-block:: python

    # control
    configure(input="gospl_off.yml", outer_radius=6371.0e3, exchange="aspect",
              relative=True, load=load, record="control/gospl_velocities")
    # one-way run (and with load_factor=2.0, the linearity test)
    configure(input="gospl.yml", outer_radius=6371.0e3, exchange="aspect",
              relative=True, load=load, replay="control/gospl_velocities")

The adapter's history keeps the volume of the returned vertical motion
goSPL did not take (``volume_offset``).

Time steps
^^^^^^^^^^

ASPECT and goSPL do not exchange time steps: ASPECT's step changes with its
CFL condition (often 1 to 100 kyr in lithosphere models, and from one step to
the next), goSPL keeps the fixed ``dt`` of its input. At each ASPECT step:

1. ASPECT calls ``update_until`` with its model time (the end of the step it
   computes, in seconds) and its step size;
2. the module converts the time to goSPL's clock: ``t = time / year +
   time_offset`` (ASPECT's year of 365.2425 days);
3. it runs the whole goSPL steps that fit before ``t``: ``n = floor((t -
   tNow) / dt)`` (stopping at goSPL's end time), with ASPECT's surface
   velocity of this call as the uplift and horizontal motion of all of them;
4. it returns the change of the topography over these ``n`` steps (m), which
   ASPECT divides by its own step to get the velocity of its surface.

The rest of the interval is done at the next call: goSPL's clock lags ASPECT's
by less than one goSPL step, and over many steps nothing is lost (after every
ASPECT step, ASPECT's surface equals goSPL's elevation). ASPECT's step 0 has
no length: goSPL runs no step. For example, with goSPL's ``dt = 2.5`` kyr and
ASPECT steps ending at 1.7, 4.8, 7.1 and 10 kyr, goSPL runs 0, 1, 1 and 2
steps and reaches 0, 2.5, 5 and 10 kyr. Hence:

- choose goSPL's ``dt`` a few times smaller than ASPECT's typical step (the
  FastScape plugin uses 5 sub-steps by default): with ASPECT steps shorter than
  goSPL's ``dt``, some ASPECT steps get no change and a later one a whole goSPL
  step, so ASPECT's surface moves in jumps;
- cap ASPECT's steps (``Maximum time step``) when they could grow to many
  goSPL steps: within one ASPECT step goSPL uses the same velocity throughout;
- goSPL's end time should not be before ASPECT's; goSPL never changes ASPECT's
  step.

Fitting goSPL's step to each ASPECT step instead (as the FastScape plugin
does) would remove the lag and the step-to-step fluctuation of the surface
velocity, of relative size ``dt / dt_ASPECT``, at the cost of rebuilding
goSPL's cached operators at every step; with ``dt`` a fifth of ASPECT's step
or less the gain is small (design note, section 2.3).

**Surface stabilization.** goSPL moves ASPECT's surface by the uplift of ASPECT's
velocity over a whole step: an explicit free surface. When ASPECT's step is
longer than the time the topography takes to relax (the viscosity divided by
the density, gravity and wavelength: about 10 kyr for 10\ :sup:`22` Pa s over
1,000 km), the surface overshoots and swings from step to step (the "drunken
sailor" instability). The plugin asks ASPECT to apply its free-surface
stabilization on goSPL's boundary (Kaus et al., 2010), as the FastScape plugin
does: ``set Free surface stabilization theta`` in ``subsection Mesh
deformation`` (default 0.5). Without it, ``shell_3d`` on Gadi swung between
about +/-20 and +/-80 km. **ASPECT applies it only with the matrix-based Stokes
solver**: its matrix-free geometric multigrid solver (the ``default solver``
when the model supports it) stabilizes only the boundaries of ASPECT's own
``free surface`` plugin. Select the matrix-based one in the parameter file (the
plugin prints a warning otherwise):

.. code-block:: text

    subsection Solver parameters
      subsection Stokes solver parameters
        set Stokes solver type = block AMG
      end
    end

or keep ``Maximum time step`` below the relaxation time of the topography. If
the surface still oscillates, lower ``Maximum time step``. With the
stabilization the velocity block is solved by BiCGStab, which can break down;
build ASPECT with goSPL's patch for long runs (*Build*, step 1).

Restart
^^^^^^^

At each ASPECT checkpoint goSPL writes a checkpoint (:ref:`running_restart`)
in ``<ASPECT output>/gospl_checkpoints/<id>/``; when ASPECT restarts from it,
goSPL continues from the same time (same goSPL input; the number of goSPL
ranks may change).

**Starting a coupled run from an ASPECT-alone spin-up**. A
checkpoint written by a run without goSPL (``top: free surface``, to let the
dynamic topography settle) can start a coupled run: copy its ``restart/``
folder into the output folder of the coupled run and resume it
(``set Resume computation = true``) with ``top: gospl``. The checkpoint holds
no goSPL state, so the plugin calls ``start_after_restart`` instead of
``load_model_grid``: goSPL starts from its input, and its clock from the
restart time, as after a ``spinup`` of that length (or the configured
``spinup`` if it is later). ASPECT keeps the spin-up's deformed surface, so
only changes are exchanged: ``configure(relative=True)`` is required. The
coupled run's own checkpoints save that spin-up with goSPL's state
(``aspect_adapter.json``), so later restarts keep goSPL's clock. A plugin
built from an older goSPL source stops with "no data seems to have been
written": rebuild it from the current source.

A resumed run reads ``End time`` from the parameter file it is given, not from
the checkpoint: a coupled run started from a spin-up's parameter file stops at
the spin-up's ``End time`` (the global study's production run stopped at
200 kyr this way, exit status 0, so its job chain went on with nothing to
do). Set ``End time`` to the end of the coupled run before resuming.

Examples
^^^^^^^^

Both are in ``contrib/aspect/examples`` in the goSPL repository:

- ``rift_2d``: ASPECT's 2-D rift test (a 200 km x 100 km lithosphere
  extending at 1 cm/yr) with goSPL on a 200 km x 20 km strip along the
  profile, on 1 rank. The side walls' mesh slides vertically with the
  surface (``Additional tangential mesh velocity boundary indicators = left,
  right``, as in ASPECT's ``continental_extension`` cookbook); without it the
  two top corners stay at 0 m while the flanks rise:

  .. code-block:: bash

      cd contrib/aspect/examples/rift_2d
      python make_mesh.py               # rift_mesh.npz, goSPL's strip
      mpirun -n 4 aspect rift_2d.prm    # libgospl.release.so built in contrib/aspect

- ``shell_3d``: whole-mantle convection in a 3-D spherical shell (3481 to
  6336 km; plumes and downwellings from a 50 K, degree 3-4 temperature
  perturbation) with goSPL on a global mesh (40,962 nodes, about 110 km) on 4
  ranks, and the strain-rate erodibility hook above. A cluster run, 96 ranks
  (``run_gadi.pbs``, below):

  .. code-block:: bash

      cd contrib/aspect/examples/shell_3d
      python make_mesh.py               # globe_mesh.npz
      mpirun -n 96 aspect shell_3d.prm

Running on NCI Gadi
^^^^^^^^^^^^^^^^^^^

.. warning::

    These steps follow the builds and the coupled runs made on Gadi
    (:ref:`results below <aspect_rift_gadi>`). Module versions
    and paths may need adjusting (``module avail``).

The one constraint that matters is **one PETSc per process**. goSPL's
petsc4py comes from Gadi's ``petsc/3.21.3`` module, so deal.II is built
**without PETSc** (Trilinos and p4est for ASPECT's solvers). Everything below
goes in ``$HOME/coupling``; ``<project>`` is your NCI project code.

1. **An interactive job on a compute node** (the build takes a few hours; do
   not run it on a login node), with the modules goSPL was installed with,
   ``gcc`` for deal.II and ASPECT, and goSPL's virtual environment, installed
   as in :ref:`installHPC.branch` with a goSPL that has ``gospl.coupling`` and
   the plugin. Keep it activated for all the next steps: ASPECT is configured
   with this Python.

   .. code-block:: bash

       qsub -I -P <project> -q normal -l ncpus=8,mem=32GB,walltime=08:00:00,storage=gdata/<project>+scratch/<project>

       module load intel-mpi/2021.13.0 hdf5/1.12.1p petsc/3.21.3 netcdf/4.9.2p \
                   intel-mkl/2023.2.0 python3/3.11.7 gcc/13.2.0
       export PYTHONPATH="${PYTHONPATH:-}:/apps/petsc/3.21.3/lib/mpich/Intel"
       export PYTHONNOUSERSITE=1
       source ~/gospl-env/bin/activate      # your goSPL environment

2. **deal.II** with `candi <https://github.com/dealii/candi>`_. ASPECT requires
   **deal.II 9.6.0 or newer built with p4est, Trilinos and SUNDIALS** (its
   ``CMakeLists.txt``) and does not need PETSc.

   .. code-block:: bash

       mkdir -p $HOME/coupling && cd $HOME/coupling
       git clone https://github.com/dealii/candi.git
       cd candi

   In ``candi.cfg``, comment out the PETSc and SLEPc packages:

   .. code-block:: bash

       #PACKAGES="${PACKAGES} once:petsc"
       #PACKAGES="${PACKAGES} once:slepc"

   and replace the MKL block with the following (MKL is given explicitly,
   with its GNU interface layer, to Trilinos and deal.II; deal.II without
   PETSc, in Release mode):

   .. code-block:: bash

       # Option {ON|OFF}: Do you want to use MKL?
       MKL=OFF   # keep OFF: we pass MKL explicitly below with the GNU interface layer

       MKL_LIBS="${MKLROOT}/lib/intel64/libmkl_gf_lp64.so;${MKLROOT}/lib/intel64/libmkl_sequential.so;${MKLROOT}/lib/intel64/libmkl_core.so;-lpthread;-lm;-ldl"

       TRILINOS_CONFOPTS="\
         -D TPL_BLAS_LIBRARIES:STRING='${MKL_LIBS}' \
         -D TPL_LAPACK_LIBRARIES:STRING='${MKL_LIBS}' \
         -D Trilinos_ENABLE_FLOAT:BOOL=OFF \
         -D Tpetra_INST_FLOAT:BOOL=OFF \
         -D Tpetra_INST_COMPLEX_FLOAT:BOOL=OFF"

       DEAL_II_CONFOPTS="-D BLAS_LIBRARIES='${MKL_LIBS}' -D LAPACK_LIBRARIES='${MKL_LIBS}' -D DEAL_II_WITH_PETSC=OFF -D CMAKE_BUILD_TYPE=Release"

   and, at the end of the file, set the clean-up options to:

   .. code-block:: bash

       # OPTION {ON|OFF}: Remove build directory after successful installation
       INSTANT_CLEAN_BUILD_AFTER_INSTALL=ON

       # OPTION {ON|OFF}: Remove downloaded packed src after successful installation
       INSTANT_CLEAN_SRC_AFTER_INSTALL=OFF

       # OPTION {ON|OFF}: Remove unpack directory after successful installation
       INSTANT_CLEAN_UNPACK_AFTER_INSTALL=ON

   Then, from ``$HOME/coupling/candi``, build with Intel MPI's compiler
   wrappers and the cluster platform file:

   .. code-block:: bash

       CC=mpicc CXX=mpicxx FC=mpif90 ./candi.sh \
           --platform=./deal.II-toolchain/platforms/supported/linux_cluster.platform \
           -j 8 --prefix=$HOME/coupling/dealii-candi

3. **ASPECT** with Python, against that deal.II and the environment's Python.
   In the same job (or a new one), with the modules, ``cmake``, deal.II's
   ``enable.sh`` (written by candi) and the goSPL environment:

   .. code-block:: bash

       module load intel-mpi/2021.13.0 hdf5/1.12.1p petsc/3.21.3 netcdf/4.9.2p \
                   intel-mkl/2023.2.0 python3/3.11.7 gcc/13.2.0 cmake
       export PYTHONPATH=$PETSC_BASE/lib/mpich/Intel:$PYTHONPATH PYTHONNOUSERSITE=1
       source ~/coupling/dealii-candi/configuration/enable.sh   # deal.II and its libraries
       source ~/gospl-env/bin/activate                          # your goSPL environment

       cd $HOME/coupling
       git clone https://github.com/geodynamics/aspect.git && cd aspect
       git checkout fb0a70cde                                   # the tested commit (optional)
       git apply <gospl source>/contrib/aspect/patches/aspect-bicgstab-fallback.patch
       git diff --stat                                          # block_stokes_preconditioner.h changed
       mkdir build && cd build
       rm -rf CMakeCache.txt CMakeFiles                         # when reconfiguring
       cmake -D DEAL_II_DIR=$HOME/coupling/dealii-candi/deal.II-v9.8.0 \
             -D CMAKE_BUILD_TYPE=Release -D ASPECT_WITH_PYTHON=ON \
             -D Python3_EXECUTABLE=$(which python3) ..
       make -j 8                                                # ./aspect-release

   Check that it runs, with the same modules and ``enable.sh`` loaded and the
   environment active. The ``ldd`` line must print nothing: a library listed
   there is missing from the environment (``enable.sh``).

   .. code-block:: bash

       mpirun -np 2 ./aspect-release --version
       ldd ./aspect-release | grep -i "not found"

   ``ASPECT_WITH_PYTHON=ON`` links ASPECT against the Python 3.11.7 of the
   module, not the virtual environment itself: goSPL and its packages are
   found at run time only because the environment is active, so keep it
   activated in the job script (the coupling relies on it).

   **One HDF5 in the process.** candi builds HDF5 (``hdf5-<version>`` in its
   installation folder) and ASPECT links it. In ASPECT's process that library
   is loaded first and every module uses it, so the ``h5py`` of the
   environment must be built against it: a pip wheel brings its own HDF5 and
   fails at its import inside ASPECT (``h5py is running against HDF5 1.12.2
   when it was built against 2.0.0``, then ``ValueError: Not a datatype``).
   Find the library ASPECT uses and rebuild ``h5py`` against it (same
   modules, environment active). Gadi's compute nodes have no internet
   access: run the ``pip`` command on a login node (or in the ``copyq``
   queue), where pip can download the source:

   .. code-block:: bash

       ldd ./aspect-release | grep -i hdf5          # .../hdf5-1.12.2/lib/libhdf5.so.200
       H5=$HOME/coupling/dealii-candi/hdf5-1.12.2   # the folder above that lib/
       grep -i "parallel hdf5" $H5/lib/libhdf5.settings
       # HDF5_VERSION: the version of $H5 (the hdf5 module sets it to its own,
       # 1.12.1p, which the h5py build reads and rejects)
       # build against the environment's numpy and mpi4py (no isolated build,
       # which would compile a second mpi4py first, silently, for minutes)
       pip install --upgrade "Cython>=3" pkgconfig "setuptools>=77" wheel   # h5py 3.16 needs setuptools 77
       # "Parallel HDF5: yes":
       CC=mpicc HDF5_MPI=ON HDF5_DIR=$H5 HDF5_VERSION=1.12.2 pip install -v --force-reinstall --no-deps \
           --no-build-isolation --no-binary=h5py h5py
       # "Parallel HDF5: no":
       HDF5_DIR=$H5 HDF5_VERSION=1.12.2 pip install -v --force-reinstall --no-deps \
           --no-build-isolation --no-binary=h5py h5py
       python -c "import h5py; print(h5py.version.hdf5_version, h5py.get_config().mpi)"
       ldd $(python -c "import h5py, os; print(os.path.dirname(h5py.__file__))")/defs*.so | grep hdf5

   goSPL alone runs with this ``h5py`` as well (each processor writes its own
   files).

4. **The plugin**, against that ASPECT:

   .. code-block:: bash

       cd <gospl clone>/contrib/aspect
       cmake -D Aspect_DIR=$HOME/coupling/aspect/build -D Python3_EXECUTABLE=$(which python3) .
       make                              # libgospl.release.so

   The plugin stays where it is built, in ``contrib/aspect`` of the goSPL
   source tree: it is not installed in the Python environment. ASPECT loads
   it from the path of the ``.prm`` file (the examples give ``../../libgospl.so``,
   relative to their folder; give an absolute path for a model elsewhere). The
   Python side (``gospl.coupling.aspect``) comes from the environment, which
   must hold the goSPL of that same source (check with
   ``python -c "import gospl.coupling.aspect"``, environment active).

   ASPECT's plugin set-up names the library after the build type:
   ``libgospl.release.so`` (``libgospl.debug.so`` for a debug ASPECT). The
   parameter files still give ``libgospl.so``: ASPECT replaces the suffix by
   the variant of its own build. Check that the plugin finds its libraries
   (nothing should be printed):

   .. code-block:: bash

       ldd libgospl.release.so | grep -i "not found"

   If neither this check nor the one of ``aspect-release`` (step 3) prints a
   library when only the modules are loaded, deal.II's ``enable.sh`` is not
   needed at run time (the libraries are found through the paths CMake
   embedded); the job script sources it anyway, which is harmless.

5. **Check** in the same interactive job with the 2-D rift (small): ``cd
   examples/rift_2d && python make_mesh.py && mpirun -n 4
   $HOME/coupling/aspect/build/aspect-release rift_2d.prm``, a few ASPECT steps then
   stop it: goSPL prints its initialisation and ``gospl_rift/`` gets outputs.

   If the run stops after ``importing 'gospl_surface' ...``, the plugin was
   built from an older goSPL source (one that let goSPL initialise PETSc on
   all of ASPECT's ranks, a call only goSPL's ranks make): update the goSPL
   source and run ``make`` again in ``contrib/aspect``.

6. **Run** the global example as a job (edit the project code in the
   script):

   .. code-block:: bash

       cd <gospl source>/contrib/aspect/examples/shell_3d   # the plugin is two folders up
       python make_mesh.py                                   # once, on a login node
       qsub -v GOSPL_VENV=$HOME/gospl-env/bin/activate run_gadi.pbs
       # a copy of the example elsewhere: add ,GOSPL_PLUGIN=<gospl source>/contrib/aspect/libgospl.so

   The job loads the same modules, activates the environment (ASPECT's
   embedded Python finds goSPL through ``VIRTUAL_ENV``), builds the goSPL
   mesh if needed and checks the plugin, writes ``shell_3d.run.prm`` (``shell_3d.prm`` with the plugin's path) and runs ``mpirun -np $PBS_NCPUS aspect shell_3d.run.prm``: 96
   ASPECT ranks, goSPL on the first 4 (``MPI ranks for goSPL``). ASPECT
   writes to ``output-shell-3d/`` (its checkpoints, and goSPL's in
   ``output-shell-3d/gospl_checkpoints/``), goSPL to ``gospl_globe/``. To
   restart, set ``set Resume computation = true`` in ``shell_3d.prm`` and
   submit again.

.. _aspect_rift_gadi:

The rift example on Gadi
^^^^^^^^^^^^^^^^^^^^^^^^

A coupled run of ``contrib/aspect/examples/rift_2d`` with the two top
corners of ASPECT's box held at 0 m (no tangential mesh velocity on the side
walls): ASPECT 3.2.0-pre (``fb0a70cde``) with deal.II
9.8.0, Trilinos 16.2.2 and p4est 2.8.7, optimized build, on 4 ranks of a
Gadi node, goSPL on the first of them. ASPECT's 200 x 100 km box extends at
1 cm/yr for 1 Myr (50 steps of 20 kyr); goSPL runs its 5 kyr steps on a 200 x
20 km strip along the profile (4,221 nodes), with its sea level at -200 m.
The run took 43 s, 30 % of it in goSPL (12.9 s of updates, plus 15 s building
the evaluation grid at the start and after the two initial mesh refinements).

.. figure:: ../../images/aspect_rift_profiles.png
   :width: 100 %
   :align: center

   Top: ASPECT's top surface (dots, at ASPECT's surface points) and goSPL's
   elevation averaged across the strip (lines), every 200 kyr. The two codes
   carry the same surface: ASPECT moves its top boundary with the changes
   goSPL returns, and goSPL follows ASPECT's velocity. The rift floor sinks
   to -2,390 m and the shoulders rise to +1,370 m. Bottom: goSPL's
   cumulative erosion and deposition (averaged across the strip): the
   shoulders are eroded by up to 190 m, and sediment fills narrow belts in
   the rift.

.. figure:: ../../images/aspect_rift_budget.png
   :width: 100 %
   :align: center

   Left: volumes goSPL eroded and deposited, per km of strip width: 9.8 and
   2.4 km\ :sup:`3` at 1 Myr; the rest leaves through the ends of the strip.
   Right: lowest and highest points of ASPECT's top surface.

To draw these figures from a run, with ASPECT's output folder and goSPL's in
the example folder:

.. code-block:: bash

    python plot_results.py --aspect output-rift-2d --gospl gospl_rift --out figures

.. _aspect_shell_gadi:

The spherical-shell example on Gadi
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``contrib/aspect/examples/shell_3d`` as it is in the repository:
whole-mantle convection in ASPECT's 3-D spherical shell (3,481 to
6,336 km, 49,152 cells, 1.67 million unknowns), driven by a 50 K, degree 3-4
temperature anomaly, with goSPL on a global mesh (40,962 nodes, about 110 km)
on its surface; ASPECT's strain rate is sent to goSPL and sets its
erodibility (``fields_hook``). Same ASPECT and deal.II as above, matrix-based
Stokes solver (``block AMG``, for the surface stabilization).

**Run time.** 2 Myr in 27 ASPECT steps (the first of 1 kyr, then up to
100 kyr; goSPL runs 100 steps of 20 kyr) took 241 s of wall time on 96 ranks
of two Gadi nodes, goSPL on the first 4, and 32 GB of memory. From ASPECT's
timers:

.. list-table::
   :header-rows: 1
   :widths: 60 20 20

   * - Part of the run
     - Wall time (s)
     - Share
   * - ASPECT: Stokes system (assembly, preconditioner, solve)
     - 99
     - 41 %
   * - ASPECT: mesh deformation (without goSPL)
     - 72
     - 30 %
   * - ASPECT: other (temperature, output, set-up)
     - 23
     - 10 %
   * - Exchange between the codes (ASPECT's solution at goSPL's nodes)
     - 20
     - 8 %
   * - goSPL (its grid, then 100 steps of about 0.16 s each)
     - 27
     - 11 %

goSPL runs on 4 of the 96 ranks while ASPECT's other ranks wait, so its share
of the wall time is set by the length of its steps: here 11 %. ASPECT's
summary at the end of the run gives the same table (``log.txt``).

.. figure:: ../../images/aspect_shell_3d_view.png
   :width: 90 %
   :align: center

   The coupled model at 2 Myr, cut open: ASPECT's mantle temperature anomaly
   (temperature minus its mean at the same depth) inside, with hot plumes
   (red) and cold downwellings (blue), and goSPL's surface outside (elevation
   exaggerated 40 times; ASPECT's top 250 km are left out so that goSPL's
   surface is not hidden). The surface rises above the plumes and sinks above
   the downwellings, and goSPL erodes and deposits on it.

.. figure:: ../../images/aspect_shell_maps.png
   :width: 100 %
   :align: center

   Global maps at 2 Myr. Top: goSPL's elevation (black: the coastline) and
   its cumulative erosion and deposition: the uplifted regions are cut by
   radial valleys (up to about 6 km of erosion) and ringed by deposition, the
   sediment filling the margins of the sinking regions. Bottom: ASPECT's
   surface topography, the same surface (ASPECT's surface points are
   coarser), and its temperature anomaly at 1,000 km depth: the highs lie over
   the plumes, the lows over the downwellings.

.. figure:: ../../images/aspect_shell_history.png
   :width: 100 %
   :align: center

   Left: lowest and highest points of the surface in ASPECT (lines, every
   step) and goSPL (dots, every 200 kyr), and ASPECT's root-mean-square
   velocity (dotted). In the first 20 kyr the initial topography of goSPL's
   mesh, which nothing supports in this mantle-only model, relaxes (the
   velocity drops tenfold); the dynamic topography of the convection then
   grows to -6.4/+5.3 km. Right: volumes goSPL eroded and deposited; on a
   closed sphere they balance.

These figures are drawn from a run, with ASPECT's output folder and goSPL's
in the example folder, by:

.. code-block:: bash

    python plot_results.py --aspect output-shell-3d --gospl gospl_globe --out figures

which also prints the run time and the share of each code (it needs pyvista
and cartopy). The example is a demonstration of the coupling: its mantle has
no lithosphere and its initial topography is not compensated, so its
amplitudes are not those of the Earth.

Testing without ASPECT
^^^^^^^^^^^^^^^^^^^^^^

``gospl.coupling.mock_aspect`` drives the same module through ASPECT's calls
(the velocity given as a function, ASPECT's surface as a set of nodes moved
as ASPECT moves them, checkpoints and restarts), to check a set-up on any
number of ranks:

.. code-block:: python

    import numpy as np
    from gospl.coupling import mock_aspect as ma

    def velocity(points, t):                  # m/s at the points, t in s
        v = np.zeros_like(points)
        v[:, 2] = 1.0e-3 / ma.YEAR            # 1 mm/yr of uplift
        return v

    times = np.linspace(0.0, 1.0e5, 21) * ma.YEAR
    surface = ma.box_surface(0.0, 100.0e3, 0.0, 100.0e3, 26, 26, top=660.0e3)
    res = ma.run("gospl_surface.py", velocity, times, surface, dim=3)

``fields={"strain rate": f}`` sends other fields (``f(points, t)``), for a
hook; ``n_ranks`` runs the module on several ranks of the job (``mpirun``).

ASPECT's ``landlab`` plugin, which the ``gospl`` plugin is adapted from, can
load the same script too (``top: landlab``, ASPECT built with
``ASPECT_WITH_LANDLAB``), on one rank only.
