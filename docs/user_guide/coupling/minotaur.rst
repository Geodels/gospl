.. _coupling_minotaur:

==================================
Surface temperature from MINOTAUR
==================================

MINOTAUR is a climate emulator: an attention network trained on about a
thousand general circulation model runs (mostly HadCM3BL) that predicts the
annual-mean near-surface air temperature and precipitation of a geography
(elevation, land-sea mask, ice fraction) under a CO2 level and a solar
constant, in seconds. ``gospl.coupling.minotaur`` recomputes the temperature
of every goSPL node from goSPL's evolving surface at a chosen interval and
gives it to goSPL (``Model.setTemperature``, :ref:`coupling_api`).

What the temperature drives in goSPL
------------------------------------

- **Soil production** (``soil:``): the temperature law of the soil
  ``tempMap``, ``P0 exp(Ea/R (1/T_ref - 1/T))`` times the rainfall
  (``maxProd`` is then the precipitation factor of Norton et al., 2013;
  ``activation`` and ``tempRef`` in the ``soil`` block).
- **Duricrust weathering** (``groundwater: duricrust``): the Arrhenius factor
  of ``weather_Ea``.
- With ``sst=True``, the **sea-surface temperature** of the carbonate and
  pelagic ``temperature`` responses (the input keeps its ``sst:`` block).
- The ``temperature`` output field.

Only the temperature is coupled. MINOTAUR's precipitation is a smooth field
at about 2 degrees (see below): use goSPL's own rainfall inputs or its
orographic rain for the fine structure.

Resolution: the fine query
--------------------------

MINOTAUR reads the geography on a regular 2 degree grid, but its decoder
answers at any point independently. The driver asks for every goSPL node
with that node's own elevation, mask and ice fraction. On the present-day
10 km goSPL Earth, against the WorldClim 2.1 climatology (land, 60 S to
84 N without Greenland, area weighted), the part of the temperature below
2 degrees (the field minus its 2 degree mean) is reproduced as follows:

.. list-table::
   :header-rows: 1
   :widths: 46 18 18 18

   * - Temperature
     - rms error (K)
     - fine-scale variance explained
     - fine-scale correlation
   * - MINOTAUR's own output (2 degrees, interpolated)
     - 1.87
     - 19 %
     - 0.45
   * - Fine query (the driver)
     - 1.34
     - 83 %
     - 0.91
   * - 2 degree output plus a 6.5 K/km lapse rate
     - 1.52
     - 65 %
     - 0.91

The fine query beats a uniform lapse rate because the network has learnt a
lapse rate that varies with the setting. The precipitation has no skill
below 2 degrees, whichever way it is queried (3 % of the fine-scale variance at most):
MINOTAUR was trained on smoothed model rainfall and has no winds, so it
cannot place rain shadows. Points finer than 1.5 degrees were not in its
training: the fine query is an extrapolation, checked on the present day only.

Installing
----------

MINOTAUR is a Python package with its trained networks (the
``checkpoints`` folder, about 250 MB). It is not distributed with goSPL:
contact the MINOTAUR authors for a copy. It needs PyTorch and xarray, which
goSPL's environment does not install. In goSPL's environment::

    conda install -c conda-forge pytorch xarray       # or: pip install torch xarray
    pip install --no-deps -e <MINOTAUR folder>

On a cluster without conda (the Gadi branch install, a container), the CPU
build of PyTorch is enough: ``pip install torch --index-url
https://download.pytorch.org/whl/cpu`` and ``pip install xarray``.

goSPL finds the networks in MINOTAUR's own ``checkpoints`` folder, or in the
folder of the ``MINOTAUR_CHECKPOINTS`` environment variable, or in the
``checkpoints`` key of the ``minotaur:`` block. Check the installation with
``python -c "from minotaur.predict import find_checkpoints;
print(find_checkpoints('deterministic'))"``: it lists four networks.

The pip PyTorch wheel brings its own OpenMP runtime; next to the one goSPL's
environment already loads it crashes with more than one PyTorch thread
(macOS). goSPL uses one thread per rank by default (``threads``), which is
also the right choice with one MPI rank per core. conda-forge's PyTorch
shares the environment's runtime.

Running
-------

Add a ``minotaur:`` block to the input file and run goSPL as usual
(``gospl -i input.yml``, or ``mpirun -n N gospl -i input.yml``):

.. code:: yaml

    minotaur:
      interval: 5.e4          # yr between updates (default: the time step)
      co2: 'co2.csv'          # ppm: a number, a curve file or [[t, ppm], ...]
      sun: age                # W/m2: a number, a curve, a table, or age
      age: 0.                 # Ma at model time 0 (with sun: age)
      ice: model              # model, present, none or [file, key]
      sst: False              # also the carbonate and pelagic SST
      checkpoints: '/path/to/MINOTAUR/checkpoints'   # optional

- ``interval`` (years, a whole number of time steps): the temperature is
  computed before the first step and then every ``interval``, and held in
  between. CO2 and the solar constant are sampled at the updates, so choose
  an interval shorter than the time over which they change.
- ``co2`` (ppm, default 280) and ``sun`` (W/m2, default 1361) change through
  a long run: a number is constant, a curve file has two columns (time in yr,
  increasing; value; comma separated for a ``.csv``, else spaces) and an
  inline table lists ``[time, value]`` pairs. Both are interpolated linearly
  in time and constant beyond their ends. MINOTAUR was trained for CO2 from
  40 to 10,630 ppm and a solar constant from 1282 to 1400 W/m2.
- ``sun: age`` computes the solar constant from the age (Gough, 1981):
  ``S0 / (1 + 0.4 age / 4570)`` with ``age = age - t / 1e6`` Ma. With model
  times in years before present written as negative numbers (``start:
  -1.e8``) keep ``age: 0.``; for a model whose time 0 is 100 Ma, ``age: 100.``.
- ``ice``: ``model`` the land cells of goSPL's glacial model thicker than
  1 cm (no ice without an ``ice:`` block), ``present`` land south of 60 S and
  over Greenland, ``none``, or a map ``[file, key]`` of the ice fraction.
- ``device`` (``cpu``, ``cuda``, ``mps``) and ``threads`` (PyTorch threads
  per rank, default 1) are optional.

For example, a CO2 curve over the last 10 Myr (``co2.csv``)::

    -1.0e7,600.
    -5.0e6,450.
    0.,280.

Elevations are taken relative to goSPL's sea level; land is what lies above
it. Global (spherical) meshes only. A restart does not save the temperature:
it is computed again at the restart time. The verbose log (``-v``) prints
each update with its CO2 and solar constant.

From Python
^^^^^^^^^^^

The same driver can be built in a script, with the forcing as functions of
goSPL's time (yr); with the same forcing, the run is bitwise the run of the
``minotaur:`` block::

    from gospl.model import Model
    from gospl.coupling.minotaur import MinotaurTemperature

    model = Model("input.yml", False, False)          # no minotaur: block
    clim = MinotaurTemperature(model, co2=lambda t: 280.0, age_Ma=lambda t: -t / 1.0e6,
                               interval=5.0e4, ice="present")
    clim.run()          # or: while clim.step(): ...  then model.finalise()
    model.destroy()

``ice`` also takes a local array or a function ``ice(lat, lon, elev)``.

The read grid samples the nearest owned node at each 2 degree point,
decided across ranks, so it is the same on every rank; each rank queries its
own nodes and the ghost copies take their owners' values.

Cost
----

Each update computes, per network (four are averaged), a latent state from
the read grid on every rank (0.35 s on one CPU core of a laptop) and decodes
the rank's nodes (0.71 s per 100,000 nodes on one core). On the 10 km Earth
(5.9 million nodes) over 48 ranks that is about 5 s per update; on an
80,000-node Earth on one rank, 4 s per update.
