.. _outputs:

====================================
Output variables & visualisation
====================================

goSPL writes its results to the directory given by the ``output: dir`` key of
the input file. Each output interval (``time: tout``) produces, per MPI rank, an
**HDF5** data file plus a small **XDMF** descriptor; a top-level ``.xmf`` /
``.xdmf`` file ties the per-step, per-rank pieces together. **Open the top-level
``gospl.xdmf`` in ParaView** (or any XDMF reader) — it exposes every surface
field below as a node-centred scalar that can be coloured, warped and filtered.

This page lists the fields goSPL can write and what they mean, then shows how to
turn the flat-mesh or global-sphere output into a 3-D surface in ParaView.

.. contents:: On this page
   :local:
   :depth: 1

Output fields
-------------

Many fields are only written when the corresponding process is enabled (noted in
the *When written* column). Unless stated otherwise, lengths are in **metres**
and rates are **per year**; discharges/fluxes are **volumetric (m³/yr)**.

Core surface
^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 18 52 30

   * - Field
     - Meaning
     - When written
   * - ``elev``
     - Surface elevation of the bed.
     - always
   * - ``erodep``
     - **Cumulative** erosion (negative) and deposition (positive) since the start of the run.
     - always
   * - ``EDrate``
     - Erosion–deposition **rate** over the current step (m/yr; negative = incision).
     - always

Water & drainage
^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 18 52 30

   * - Field
     - Meaning
     - When written
   * - ``FA``
     - Water **flow accumulation** (drainage discharge, m³/yr) on the actual surface.
     - always
   * - ``fillFA``
     - Flow accumulation through the lakes (m³/yr): ``FA`` on rivers, and on lake cells the water flowing into the lake (through-flow for a lake that spills, evaporated for a closed one). Not used by the erosion (``FA`` is zero on lakes). Until November 2026 lake cells held 10 % of the maximum discharge, which drew every lake as a major river.
     - always
   * - ``waterFill``
     - Lake water depth: depth of water in filled depressions (m), 0 outside lakes.
     - always, except with ``domain: fast``
   * - ``sedLoad``
     - River **sediment load** carried downstream (m³/yr).
     - always
   * - ``sedLoadF``
     - Fine-fraction sediment **load**/flux (dual-lithology runs only); coarse flux = ``sedLoad − sedLoadF``.
     - dual lithology
   * - ``surfFineFrac``
     - Surface exposed **fine fraction** (mud share, 0–1, of the topmost stratigraphic layer) — the in-place composition, complementing the ``sedLoadF`` flux.
     - dual lithology
   * - ``rain``
     - Precipitation rate forcing the run (m/yr).
     - when rainfall is set
   * - ``evap``
     - Evaporation rate (m/yr).
     - when evaporation is set

Groundwater & duricrust
^^^^^^^^^^^^^^^^^^^^^^^^^

Written only when the opt-in ``groundwater:`` block is set (see
:ref:`surfproc`). ``recharge``/``wtable``/``wtdepth`` come with the water table;
``baseflow`` with ``conserve_baseflow``; ``duricrust``/``induration``/``Karmor``
with the nested ``duricrust:`` block.

.. list-table::
   :header-rows: 1
   :widths: 18 52 30

   * - Field
     - Meaning
     - When written
   * - ``recharge``
     - Net groundwater **recharge** ``f_infil·max(0, rain − evap)`` (m/yr) — the water-table source, zeroed under standing water and ice.
     - groundwater on
   * - ``wtable``
     - Water-table **head** ``h`` (elevation of the saturated surface, m).
     - groundwater on
   * - ``wtdepth``
     - Water-table **depth below the surface** ``z − h`` (m) — the driver of duricrust formation.
     - groundwater on
   * - ``baseflow``
     - Seepage-return **baseflow** discharge to the rivers (m³/yr); ``Σ ≈ Σ recharge`` at steady state.
     - ``conserve_baseflow``
   * - ``duricrust``
     - Duricrust **thickness** ``duriH`` (m).
     - ``duricrust:`` on
   * - ``induration``
     - Duricrust **induration degree** ``duriF = duriH/max_thickness`` (0–1).
     - ``duricrust:`` on
   * - ``Karmor``
     - Erodibility **armoring multiplier** ``1 − armor_max·duriF`` (≤ 1) applied to ``K``.
     - ``duricrust:`` on
   * - ``solute``
     - Dissolved **solute concentration** in the groundwater (summed over tracers).
     - ``geochem:`` on
   * - ``soluteflux``
     - **Dissolved export** discharged to the surface (baseflow-carried, m³/yr).
     - ``geochem:`` on
   * - ``crust_type``
     - Dominant **crust-forming tracer** per node (−1 = no crust).
     - ``geochem:`` multi-tracer
   * - ``crust_source``
     - Dominant **source-rock class** of the crust (solute-source provenance; −1 = no crust).
     - ``geochem:`` + ``provenance:``
   * - ``riverSolute``
     - **River dissolved load** — exported solute routed (per species) down the surface network, accumulating downstream to the coast (m³/yr).
     - ``geochem: river_load``
   * - ``marineSoluteInput``
     - Per-node solute **entering the ocean** at coast/outlet exits (marine coupling; m³/yr).
     - ``geochem: marine_coupling``

With **several tracers** the aggregated fields above (``solute``,
``soluteflux``, ``riverSolute``) are additionally written **per species**, named
by tracer: ``solute_<name>`` (concentration), ``crust_<name>`` (crust
contribution), ``soluteflux_<name>`` (groundwater seepage export) and — with
``river_load`` — ``riverSolute_<name>`` (routed river load). Each set sums to its
total. (``crust_type`` remains the dominant-tracer label.)

The **domain-integrated solute budget** — the per-tracer *scalars* that are not
mesh fields (so cannot be gridded) — is written as a CSV time series
``<output-dir>/gw_solute_budget.csv``, one row per output step: ``time`` plus,
per species, ``dissolved_<name>`` / ``precipitated_<name>`` / ``oceanflux_<name>``
(cumulative dissolved, crust-precipitated and ocean-exported mass), and — with
``river_load`` / ``marine_coupling`` — ``riverToOcean_<name>`` (the river flux
delivered to the coast, m³/yr) and ``marine_<name>`` (the cumulative marine
reservoir). This is where the ocean solute flux (``gwOceanFlux``) is reported. A run
restarted from an output (``rstep``) first removes the rows from its restart
time on, so the file is that of a run that did not stop (since 2026-12-13;
before, the restarted rows followed those of the run it restarted from, and the
times went back).

The per-layer diagenetic induration is additionally archived in the
stratigraphy (``stratDuri``) and exposed as a per-layer ``induration`` field by
``gospl-strata-volume`` (see :ref:`running`). With the geochemistry on, each
layer additionally records its crust's **dominant solute species**
(``stratCrustType``) and — with in-model provenance — its **dominant source
region** (``stratCrustSource``), exposed per layer as ``crust_type`` /
``crust_source`` cell fields so a stratigraphic section shows *what* each buried
crust is and *where* its chemistry came from.

Soil, tectonics & flexure
^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. list-table::
   :header-rows: 1
   :widths: 18 52 30

   * - Field
     - Meaning
     - When written
   * - ``soilH``
     - Soil / regolith thickness.
     - ``soil`` enabled
   * - ``uplift``
     - Vertical tectonic displacement rate applied this step (m/yr; positive = uplift).
     - vertical tectonics
   * - ``flexIso``
     - Flexural isostatic vertical deflection (m; positive = up).
     - ``flexure`` enabled

Glacial (ice) fields
^^^^^^^^^^^^^^^^^^^^^

Written only when an ``ice`` section is present (see :ref:`surfproc`). The
diagnostic glacial model derives these each step from the routed ELA
accumulation — there is no ice-thickness time integration.

.. list-table::
   :header-rows: 1
   :widths: 18 62 20

   * - Field
     - Meaning
     - Units
   * - ``iceH``
     - **Ice thickness** from the Bahr discharge scaling :math:`H=\mathrm{eheight}\cdot\mathrm{fwidth}\cdot Q^{0.3}`. Zero below the terminus.
     - m
   * - ``iceFA``
     - **Ice discharge** :math:`Q` — the volume of ice routed through each cell (the glacial analogue of river ``FA``).
     - m³/yr
   * - ``iceUb``
     - **Basal sliding velocity** magnitude from Glen's sliding law on the ice thickness and bed slope (:math:`u_b\propto H^{n-1}|\nabla s|^{n-1}\nabla s`). This is the driver of abrasion.
     - m/yr
   * - ``iceAbr``
     - **Glacial (vertical) abrasion rate** :math:`E_g = K_g\,|u_b|^{l}` — bed lowering by sliding ice. (Lateral valley-wall erosion, ``Kl``, contributes to bed change via the till budget but is *not* added into this field.)
     - m/yr
   * - ``iceMelt``
     - **Glacial meltwater delivered to the rivers** — the ice accumulation released as liquid water where the ice melts out (ablation zone / terminus). With ``melt_conserve: True`` it is discharge-conserving (total melt = total accumulation), so it shows where glaciers feed streamflow. *Not* the same as the internal till-deposition weight.
     - m³/yr

.. note::

   To see **glacial valley deepening**, colour by ``erodep`` / ``EDrate`` (the
   bed change) — ``iceAbr`` reports only the *vertical* abrasion rate. To see
   **valley widening** (U-shaping), enable lateral wall erosion with
   ``abrasion: Kl > 0`` (see :ref:`surfproc`) and inspect ``erodep`` across the
   valley: vertical ``Kg`` deepens the trough, lateral ``Kl`` lowers the flanking
   walls. Increasing ``Kg`` deepens *more* but does **not** widen — widening is
   controlled by ``Kl``.

Marine gravity currents, carbonates, waves and karst
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Written only when the corresponding block is set (see :ref:`gravity` and
:ref:`carbonates`).

.. list-table::
   :header-rows: 1
   :widths: 18 52 30

   * - Field
     - Meaning
     - When written
   * - ``gravDep``
     - Cumulative deposit (positive) or slope erosion (negative) of the marine gravity currents since the start of the run (m).
     - ``gravity:``
   * - ``carbProd``
     - Benthic **carbonate production** rate of the step, all factories (m/yr).
     - ``carbonate:``
   * - ``pelDep``
     - Settled (or resuspended) **pelagic** thickness rate: carbonate preserved above the CCD plus hemipelagic clay (m/yr).
     - ``pelagic:``
   * - ``sst``
     - **Sea-surface temperature** of the step (degC).
     - ``sst:``
   * - ``waveE``
     - Relative **wave energy** (0 to 1), weighted over the wave climate; 0 on land and in wave shadows.
     - ``waves:`` (when a factory or the coastal erosion uses it)
   * - ``coastEro``
     - Cumulative **coastal (wave) erosion** (m).
     - ``coastal_erosion:``
   * - ``karstDiss``
     - Cumulative **karst dissolution** of the exposed carbonate (m).
     - ``karst:``

Some datasets are written to the HDF5 files for a **restart** only and have no
XDMF entry: ``marineSolute`` (the marine reservoir of the geochemistry),
``carbSedRate`` and ``turbRate`` (the previous step's clastic deposition rate
and turbid plume read by the carbonate controls) and ``pelCarry`` (pelagic rain
carried over below the deposit floor). The fields a restart reads (``elev``,
``erodep``, ``EDrate``, ``sedLoad``, ``sedLoadF``, ``FA``, ``fillFA``,
``iceH``, ``flexIso``, ``gravDep``, ``soilH``, ``wtable``, ``duricrust``,
``coastEro``, ``karstDiss``) are stored in double precision.

Since December 2026 a ``restart`` group in each HDF5 file holds the state the
models carry from one step to the next that the fields above do not hold
exactly (double precision, integer types kept): the composition of the last
routed sediment, which the next step's transport-limited river deposit
(``G > 0``) is recorded with (``fineFrac`` and ``depoFineFrac`` with dual
lithology, ``litShare`` with several lithologies, ``provFrac``,
``depoProvFrac`` and ``_lastDepoProvFrac`` with provenance); ``iceHL`` (the ice thickness
as computed; ``iceH`` is floored and set to 1 m on the sea for viewing);
``iceFlex`` (with ice and flexure: the ice thickness already loaded on the
plate, updated at each flexure solve);
``volcLoad`` (with flexure and ``volcanic`` tectonic events: the volcanic load
emplaced since the last flexure solve, m of ``rhoc`` material);
``_carbAge`` (with a carbonate factory that has a ``colonisation`` time: the
time since each node was flooded, yr, ``inf`` for the colonised nodes);
with groundwater ``gwZlast`` (surface at the last groundwater update),
``wtDepth`` (water-table depth of that update), ``gwLakeFlux`` and
``gwLakeInflow`` (lake exchange), ``rechargeL`` and ``baseflowL`` (the next
step's runoff source with ``conserve_baseflow``); with the geochemistry
``gwSolute`` (concentration per species), ``gwSourcePool`` (dissolvable
pool), ``gwCrustBySpecies`` and ``gwCrustType`` (crust per tracer and its
type), ``gwCrustProv`` and ``gwCrustSource`` (with provenance), the budgets
``gwDissolved``, ``gwPrecip`` and ``gwOceanFlux``, and with the river load
``riverSoluteToOcean``, ``riverSoluteToOceanSp``, ``riverSoluteLost`` and
``riverSoluteTrapped``.
The group also records ``locIDs`` (the input-mesh index of each row of the
file) and ``owned`` (1 for the rows the processor owns), with which a restart
reads the files on another number of processors. Outputs written before have
no such group: a restart from them rebuilds that state from the viewing
fields, approximately, and needs the number of processors that wrote them. The same files, without the XMF
entries, make a **checkpoint** (:ref:`running_restart`).

Stratigraphy
^^^^^^^^^^^^

Written when stratigraphic recording is on (``strat`` interval set), in the
separate ``h5/stratal.<step>.p<rank>.h5`` files. These are **per-layer** arrays
(one column per recorded layer): ``stratZ`` (layer elevation), ``stratH`` (layer
thickness), ``phiS`` (porosity), ``stratK`` (erodibility multiplier), ``stratP``
(per-layer provenance), and, under dual lithology, ``stratHf`` (fine-fraction
thickness) and ``phiF`` (fine porosity). The per-layer fine fraction is
``stratHf / stratH``. With several lithologies (``strata: lithologies:``, or the
carbonate lithologies ``reef``, ``carb_sand`` and ``carb_mud``) each one has its
own pile, ``stratH_<name>`` and ``phi_<name>``; coarse clastic is the rest of
``stratH``. ``gospl-strata-volume --field lithologies`` colours the volume by
the dominant lithology.

The stratal HDF5 files have no XDMF wrapper of their own. Several
post-processing tools turn them into figures (all documented, with the exact
commands, in :ref:`Running goSPL <running>`):

* **3-D volume for ParaView** — ``gospl-strata-volume`` stacks the layers into a
  wedge (triangular-prism) volume coloured by lithology or provenance.
* **Publication sections / wells / Wheeler diagrams** — ``gospl-section`` draws
  vector cross-sections (along x/y/a path), horizontal depth slices, synthetic
  wells (one, or several side by side via ``well_panel``) and
  chronostratigraphic (Wheeler) charts, coloured by deposition elevation,
  thickness, lithology, porosity, age, provenance or **depositional facies**
  (water depth at deposition). Distance is shown in km, time in ky; see
  :ref:`Running goSPL <running>` for the full option list.
* **Surface composition over time** — instead of the pile, colour the main
  ``gospl.xdmf`` by ``surfFineFrac`` (in-place mud share) or ``sedLoadF`` (fine
  transport flux).

Visualising in ParaView
-----------------------

The mesh is stored flat — node coordinates plus the ``elev`` (``Z``) scalar — so
by default ParaView shows a flat sheet (planar model) or a smooth sphere (global
model) coloured by whatever field you pick. Apply one of the filters below to
turn elevation into relief.

Flat / planar model — *Warp By Scalar*
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

1. Load the ``.xdmf`` and colour by a field (e.g. ``elev``).
2. Apply **Filters → Alphabetical → Warp By Scalar**.
3. Set **Scalars = Z** (the elevation), choose a **Scale Factor** (1 for true
   scale, larger for vertical exaggeration), and **Apply**.

The sheet now stands up as topography; re-colour by ``erodep``, ``FA``,
``iceH``, … as needed.

Global / spherical model — *Calculator* radial warp
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For a global run the nodes already lie on a sphere of radius ~6 378 137 m, so a
*Warp By Scalar* would displace them incorrectly. Instead push each node
**radially** by its (exaggerated) elevation with a **Calculator** filter:

1. Apply **Filters → Alphabetical → Calculator**.
2. Tick **Coordinate Results** and **Result Normals**.
3. Set the expression to::

       (iHat*coordsX + jHat*coordsY + kHat*coordsZ) * (1 + Z*50/6378137)

   Here ``coordsX/Y/Z`` are the node coordinates, ``Z`` is the elevation scalar,
   and ``50`` is the vertical-exaggeration factor (raise/lower to taste; ``1``
   gives true scale). The term ``1 + Z·50/6378137`` scales the radius by the
   (exaggerated) elevation as a fraction of the planet radius.
4. **Apply**, then in the **Properties** set the **Interpolation** to **Flat**
   (rather than *Gouraud*) so faceted relief reads clearly.

.. note::

   ``6378137`` is **Earth's radius in metres** — goSPL's default. If you are
   modelling **another planet**, set the planet radius (and surface gravity, used
   by the flexural-isostasy solver) in the ``domain`` block of the input file and
   substitute that radius into the formula above. For example, a Mars run
   (radius ≈ 3 389 500 m, gravity ≈ 3.71 m/s²)::

       domain:
           npdata: ['input/mesh', 'v', 'c', 'z']   # spherical mesh: vertices, cells, elevation
           radius: 3389500.0                       # planet radius (m); default 6378137 (Earth)
           gravity: 3.71                           # surface gravity (m/s^2); default 9.81 (Earth)
           flowdir: 6                              # MFD flow directions

   would use ``... * (1 + Z*50/3389500)`` in the Calculator. (The ``bc`` edge
   key is for flat/planar meshes only — a spherical planet mesh has no edges.)

Re-colour the warped surface by any output field to inspect topography,
drainage, ice or sediment in 3-D.

.. _outputs_vtu:

Merged VTK files for other software (``gospl-vtu``)
---------------------------------------------------

goSPL writes each output as one HDF5 file per MPI process plus an XDMF wrapper,
which ParaView reads but other programs often do not. ``gospl-vtu`` reassembles
the partitioned outputs on the input mesh and writes **one self-contained
``.vtu`` file per output step**: the vertices of the ``npdata`` mesh in their
order, its triangles, every surface field as point data (multi-column fields as
multi-component arrays), and the model time (``TimeValue`` field data). It also
writes a ``.pvd`` collection that ParaView opens as a time series. The files are
read by ParaView, VTK, meshio and PyVista, and by
``gospl-provenance --vtu`` (:ref:`provenance <provenance>`), which makes them a
convenient way to hand a run to a colleague or to another program::

    # every field of every output, named gospl_0000.vtu, gospl_0001.vtu, ...
    gospl-vtu --mesh input/mesh.npz --h5dir myrun/h5 --outdir myrun_vtu

    # two fields, files named by the model time in Myr (250.vtu, 250.1.vtu, ...)
    gospl-vtu --mesh input/mesh.npz --h5dir myrun/h5 --fields elev erodep \
        --name "{myr:g}.vtu" --outdir myrun_vtu

Options:

- ``--mesh``: the run's input mesh ``.npz`` (``--vkey``/``--ckey`` if its arrays
  are not ``v``/``c``); ``--h5dir``: the run's ``h5/`` folder (any number of
  MPI processes); ``--file-base`` if the outputs are not named ``gospl``.
- ``--steps``: output steps, ``a:b`` or a comma list (default all).
- ``--fields``: the fields to write (default every per-node field).
- ``--name``: the file-name pattern, with ``{step}`` (output number),
  ``{time}`` (model time, years) and ``{myr}`` (model time, Myr), e.g.
  ``"{myr:g}.vtu"`` or ``"run_{step:04d}.vtu"``; the time comes from the run's
  ``xmf/`` folder, next to ``h5/``.
- ``--float32``: single-precision fields, half the size (double by default).
- ``--pvd``: the name of the collection (default ``gospl.pvd``).

Each file holds the whole mesh: on a 473,582-node global mesh with 34 fields, a
file is about 90 MB in double precision (half with ``--float32``) and takes a
few seconds to write.

Gridded export for PyGMT / ArcGIS (basins, χ, river profiles)
-------------------------------------------------------------

goSPL's native output is an unstructured triangular mesh, which PyGMT and ArcGIS
do not read directly. The ``gospl-grid`` tool reassembles the global mesh,
interpolates every surface field of a step onto a **regular CF-NetCDF grid**
(lon/lat for global meshes), and runs a raster D8 hydrology pass to add
``drainage_area``, ``basin`` and ``chi`` (:math:`\chi`); a companion notebook
API extracts per-basin **river longitudinal profiles**. The base level for
catchments/χ defaults to the run's sea level. See :ref:`Running goSPL <running>`
for the command, options and the river-profile API.
