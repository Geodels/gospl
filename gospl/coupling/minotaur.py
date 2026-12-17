"""
MINOTAUR and goSPL: the surface air temperature of goSPL's nodes from the
MINOTAUR climate emulator (an attention network trained on general
circulation model runs; it needs PyTorch and MINOTAUR, installed with
``pip install --no-deps -e <MINOTAUR folder>``), recomputed from goSPL's evolving surface at a chosen interval.

MINOTAUR reads the geography (elevation, land-sea mask, ice fraction) on a
regular 2 degree grid and answers at any point. Its decoder treats each point
on its own, so every goSPL node is queried with its own elevation, mask and
ice fraction (the "fine query"): on the present-day 10 km goSPL Earth this
explains 83 % of the WorldClim temperature variance below 2 degrees (fine
scale correlation 0.91, rms error 1.3 K over land), against 19 % for
MINOTAUR's own output interpolated from 2 degrees and 65 % for a 6.5 K/km
lapse rate. Its rainfall has no skill below 2 degrees, so only the
temperature is coupled. Points finer than 1.5 degrees were never in its
training: this is an extrapolation that works on the present day.

In the input file (``gospl -i input.yml``), a ``minotaur:`` block (keys
``interval``, ``co2``, ``sun``, ``age``, ``ice``, ``sst``, ``checkpoints``,
``device``, ``threads``; CO2 and the solar constant as curves through time)
builds the driver (`MinotaurTemperature.fromInput`) and `Model.runStep`
updates it. From Python, a coupling loop (every rank)::

    from gospl.model import Model
    from gospl.coupling.minotaur import MinotaurTemperature

    model = Model("input.yml")
    clim = MinotaurTemperature(model, co2=280.0, interval=50.0e3)
    clim.run()              # or: while clim.step(): ...
    model.destroy()

The temperature goes to goSPL through `Model.setTemperature`: soil
production (temperature law of the soil ``tempMap``), the duricrust
weathering Arrhenius factor and, with ``sst=True``, the sea-surface
temperature of the carbonate and pelagic responses; it is written to the
outputs as ``temperature``.

Conventions:

- global (spherical) goSPL meshes only; elevations are taken relative to
  goSPL's sea level, the land-sea mask is ``elevation > sea level``;
- ``co2`` (ppm), ``sun`` (solar constant, W/m2) and ``age_Ma`` (sets the
  solar constant, Gough 1981, when ``sun`` is not given) are numbers or
  functions of goSPL's time (yr);
- ``ice``: ``"model"`` (default) the land cells of goSPL's glacial model
  thicker than 1 cm (none without ``ice:``), ``"present"`` land south of
  60 S and over Greenland, ``None`` no ice, an array of the local nodes or a
  function ``ice(lat, lon, elev)`` (degrees, m) returning the fraction;
- the read grid samples the nearest owned node at each 2 degree point (as
  MINOTAUR's ``predict`` samples a fine map), the same on every rank;
- the four deterministic networks are averaged, as in MINOTAUR's
  deterministic mode.
"""
import time

import numpy as np
from mpi4py import MPI
from scipy.spatial import cKDTree

from gospl import COMM
from gospl.tools.constants import ICE_COVER_MIN

MPIrank = COMM.Get_rank()

__all__ = ["MinotaurTemperature"]


def _value(v, t):
    return float(v(t)) if callable(v) else float(v)


class MinotaurTemperature(object):
    """
    Drive goSPL's surface temperature with MINOTAUR (see the module notes).

    :arg model: the goSPL `Model` (a global mesh)
    :arg co2: atmospheric CO2 (ppm), a number or a function of time (yr)
    :arg sun: solar constant (W/m2), a number or a function of time; ``None``:
        from ``age_Ma``, else 1361
    :arg age_Ma: age (Myr before present) for the solar constant, a number or
        a function of time
    :arg interval: years between two temperature updates (a whole number of
        goSPL steps; default every step)
    :arg ice: ice fraction given to MINOTAUR (see the module notes)
    :arg sst: also use the temperature as the sea-surface temperature
    :arg checkpoints: MINOTAUR checkpoint folder (default: MINOTAUR's own)
    :arg device: PyTorch device (``"cpu"``, ``"cuda"``, ``"mps"``)
    :arg threads: PyTorch threads per rank (default 1). More than one can
        crash when two OpenMP runtimes are loaded: the pip PyTorch wheel
        brings its own ``libomp`` and goSPL's environment already loaded one
        (macOS, conda); conda-forge's PyTorch shares the environment's
    :arg chunk: query points per batch
    :arg read_spacing: spacing of the read grid (degrees; MINOTAUR's mixed
        grid is 2)
    """

    def __init__(self, model, co2=280.0, sun=None, age_Ma=None, interval=None,
                 ice="model", sst=False, checkpoints=None, device="cpu",
                 threads=None, chunk=100000, read_spacing=2.0):
        try:
            import torch
            from minotaur.predict import find_checkpoints
            from minotaur.model import load
        except ImportError as e:
            raise ImportError("gospl.coupling.minotaur needs PyTorch and MINOTAUR "
                              "(pip install --no-deps -e <MINOTAUR folder>): %s" % e)
        if model.flatModel:
            raise ValueError("MinotaurTemperature: MINOTAUR needs a global (spherical) goSPL mesh")
        self._torch = torch
        self.model = model
        self.co2, self.sun, self.age_Ma = co2, sun, age_Ma
        self.ice, self.sst, self.chunk = ice, sst, int(chunk)
        self.device = device
        torch.set_num_threads(1 if threads is None else int(threads))
        nstep = 1 if interval is None else max(1, int(round(interval / model.dt)))
        if interval is not None and abs(nstep * model.dt - interval) > 1.0e-6 * model.dt:
            raise ValueError("MinotaurTemperature: interval %g yr is not a whole number of "
                             "steps (dt %g yr)" % (interval, model.dt))
        self.interval = nstep * model.dt
        self._next = None
        self.nets = [load(f, device) for f in find_checkpoints("deterministic", checkpoints)]
        self._checked = False
        self.wall = 0.0
        self.updates = 0
        self.temp = None

        # node positions (degrees) and the owned nodes
        xyz = np.asarray(model.lcoords, dtype=np.float64)
        u = xyz / np.linalg.norm(xyz, axis=1)[:, None]
        self.lat = np.degrees(np.arcsin(np.clip(u[:, 2], -1.0, 1.0)))
        self.lon = np.degrees(np.arctan2(u[:, 1], u[:, 0]))
        self.own = np.asarray(model.glIDs)

        # read grid: nearest owned node of each point, decided across ranks
        rl = np.arange(-90.0 + read_spacing / 2, 90.0, read_spacing)
        ro = np.arange(-180.0 + read_spacing / 2, 180.0, read_spacing)
        self.RLA, self.RLO = np.meshgrid(rl, ro, indexing="ij")
        la, lo = np.radians(self.RLA.ravel()), np.radians(self.RLO.ravel())
        g = np.c_[np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]
        if len(self.own) > 0:
            d, k = cKDTree(u[self.own]).query(g)
            self._readNode = self.own[k]
        else:
            d = np.full(len(g), np.inf)
            self._readNode = np.zeros(len(g), dtype=int)
        dmin = np.empty_like(d)
        COMM.Allreduce(d, dmin, op=MPI.MIN)
        cand = np.where(d == dmin, MPIrank, np.iinfo(np.int32).max).astype(np.int32)
        win = np.empty_like(cand)
        COMM.Allreduce(cand, win, op=MPI.MIN)
        self._readMine = win == MPIrank

    # -- geography ---------------------------------------------------------
    def _iceFrac(self, elev):
        """Ice fraction of the local nodes."""
        land = elev > 0.0
        ice = self.ice
        m = self.model
        if ice is None:
            return np.zeros(len(elev))
        if isinstance(ice, str):
            if ice == "model":
                if getattr(m, "iceOn", False):
                    return ((m.iceHL.getArray() > ICE_COVER_MIN) & land).astype(np.float64)
                return np.zeros(len(elev))
            if ice == "present":
                grl = (self.lat > 59.0) & (self.lon > -75.0) & (self.lon < -10.0)
                return (land & ((self.lat < -60.0) | grl)).astype(np.float64)
            raise ValueError("MinotaurTemperature: unknown ice %r" % ice)
        if callable(ice):
            return np.clip(np.asarray(ice(self.lat, self.lon, elev), dtype=np.float64), 0, 1)
        return np.clip(np.asarray(ice, dtype=np.float64), 0, 1)

    def geography(self):
        """
        Local geography given to MINOTAUR: ``(lpoints, 3)`` array of
        elevation above sea level (m), land-sea mask and ice fraction, and the
        same on the read grid ``(nlat, nlon, 3)`` (identical on every rank).
        COLLECTIVE.
        """
        m = self.model
        elev = m.hLocal.getArray() - m.sealevel
        geo = np.c_[elev, (elev > 0.0).astype(np.float64), self._iceFrac(elev)]
        part = np.zeros((len(self._readMine), 3))
        part[self._readMine] = geo[self._readNode[self._readMine]]
        read = np.empty_like(part)
        COMM.Allreduce(part, read, op=MPI.SUM)
        return geo, read.reshape(self.RLA.shape + (3,))

    # -- network -------------------------------------------------------------
    def _points(self, la, lo, geo, norm):
        """MINOTAUR's point rows [lat, lon, normalised geography] for one network."""
        from minotaur.predict import _points
        return _points(la, lo, geo, norm)

    def _latent(self, net, read, forcing):
        """MINOTAUR's latent state (its `forward` up to the decoder)."""
        import minotaur.model as mm
        torch = self._torch
        B = 1
        t = torch.ones(B, device=read.device)
        state = torch.zeros(B, read.shape[1], net.n_out, device=read.device, dtype=read.dtype)
        feats, xyz = net._encode_points(read)
        tokens = net.input_embed(torch.cat([state, read[..., 2:], feats], dim=-1))
        dist = torch.cdist(net.node_xyz[None].expand(B, -1, -1), xyz)
        blocked = dist > net.radius
        blocked.scatter_(2, dist.argmin(2, keepdim=True), False)
        mask = blocked.repeat_interleave(net.n_heads, 0)
        node_pos = mm.fourier_features(net.node_xyz, net.fourier_bands)
        cond = forcing + net.time_mlp(mm.timestep_embedding(t, net.time_embed_dim))
        latent = net.supernodes.expand(B, -1, -1) + net.node_embed(node_pos)[None]
        latent = net.encoder(latent, tokens, mask)
        for i, (block, film) in enumerate(zip(net.processor, net.film)):
            if i in net.read_at:
                latent = net.rereads[net.read_at.index(i)](latent, tokens, mask)
            latent = block(film(latent, cond))
        return latent + net.dec_pos(node_pos)[None]

    def _decode(self, net, latent, query):
        """MINOTAUR's decoder: the answer at the query points from the latent state."""
        return net.head(net.decoder(net.query_embed(net._encode_points(query)[0]), latent))

    def _sun(self, t):
        """Solar constant (W/m2) at time t."""
        if self.sun is not None:
            return _value(self.sun, t)
        if self.age_Ma is not None:
            from minotaur.predict import solar_constant
            return solar_constant(_value(self.age_Ma, t))
        return 1361.0

    def temperature(self, t=None):
        """
        MINOTAUR's surface air temperature (deg C) at this rank's nodes (local
        order, ghost rows equal to their owners') for goSPL's current surface,
        at time ``t`` (default goSPL's time) for the forcing. COLLECTIVE.
        """
        torch = self._torch
        m = self.model
        t = m.tNow if t is None else t
        t0 = time.time()
        co2 = _value(self.co2, t)
        sun = self._sun(t)
        forcing = torch.tensor([[np.log2(co2 / 280.0), 100.0 * (sun - 1361.0) / 1361.0]],
                               dtype=torch.float32, device=self.device)
        geo, read_geo = self.geography()
        own = self.own
        acc = np.zeros(len(own))
        with torch.no_grad():
            for net, cfg in self.nets:
                norm = cfg["normalisation"]
                read = self._points(self.RLA, self.RLO, read_geo, norm)[None].to(self.device)
                q_all = self._points(self.lat[own], self.lon[own], geo[own], norm)
                latent = self._latent(net, read, forcing)
                if not self._checked and len(own) > 0:
                    # the split forward must give MINOTAUR's own answer
                    q = q_all[:256][None].to(self.device)
                    ref = net(read, q, forcing)
                    if not torch.allclose(ref, self._decode(net, latent, q), atol=1.0e-5):
                        raise RuntimeError("MinotaurTemperature: the cached latent state does "
                                           "not reproduce MINOTAUR's forward (version change?)")
                for s in range(0, len(own), self.chunk):
                    q = q_all[s:s + self.chunk][None].to(self.device)
                    f = self._decode(net, latent, q)[0, :, 0].cpu().numpy().astype(np.float64)
                    acc[s:s + self.chunk] += f * norm["tas"]["std"] + norm["tas"]["mean"]
        self._checked = True
        temp = m.localFromOwned(acc / len(self.nets))
        self.wall += time.time() - t0
        self.updates += 1
        return temp

    @classmethod
    def fromInput(cls, model):
        """The driver of the input file's ``minotaur:`` block (`model.minoOpts`,
        parsed by `ReadYaml._readMinotaur`): its curves become functions of
        time (linear, constant beyond the ends); ``sun: age`` the solar
        constant of Gough (1981) at ``age - t / 1e6`` Ma; an ice map
        ``[file, key]`` the local slice of the whole-mesh array."""
        o = model.minoOpts

        def curve(tv):
            t, v = tv
            return lambda tm: float(np.interp(tm, t, v))

        if o["sun"] == "age":
            from minotaur.predict import solar_constant
            age0 = o["age"]
            sun = lambda tm: solar_constant(age0 - tm / 1.0e6)
        else:
            sun = curve(o["sun"])
        ice = o["ice"]
        if isinstance(ice, tuple):
            arr = np.load(ice[0] + ".npz")[ice[1]]
            if arr.shape[0] != model.mpoints:
                raise ValueError("minotaur: ice map %s has %d values, the mesh %d."
                                 % (list(ice), arr.shape[0], model.mpoints))
            ice = np.asarray(arr, dtype=np.float64)[model.locIDs]
        return cls(model, co2=curve(o["co2"]), sun=sun, interval=o["interval"], ice=ice,
                   sst=o["sst"], checkpoints=o["checkpoints"], device=o["device"],
                   threads=o["threads"])

    # -- coupling loop -------------------------------------------------------
    def due(self):
        """True when the temperature must be computed before the next step
        (first step, then every ``interval``). Same on every rank."""
        m = self.model
        return self._next is None or m.tNow >= self._next - 1.0e-6 * m.dt

    def update(self):
        """Compute the temperature of the current surface and give it to goSPL
        (`Model.setTemperature`). COLLECTIVE."""
        m = self.model
        self.temp = self.temperature()
        m.setTemperature(self.temp, sst=self.sst)
        self._next = m.tNow + self.interval
        if MPIrank == 0 and m.verbose:
            t = m.tNow
            print("[minotaur] temperature at %.0f yr (CO2 %.1f ppm, sun %.1f W/m2), %.1f s so far"
                  % (t, _value(self.co2, t), self._sun(t), self.wall), flush=True)

    def step(self):
        """Update the temperature when due (first call, then every
        ``interval``), then run one goSPL step. COLLECTIVE.

        :return: `Model.runStep`'s result (``False`` at the end of the run)
        """
        m = self.model
        if getattr(m, "_minoClim", None) is self:
            return m.runStep()          # the model updates its own driver
        if self.due():
            self.update()
        return m.runStep()

    def run(self):
        """Run the goSPL model to its end time with the coupled temperature,
        then `Model.finalise`. COLLECTIVE."""
        while self.step():
            pass
        self.model.finalise()
        if MPIrank == 0 and self.model.verbose:
            print("[minotaur] %d temperature updates, %.1f s" % (self.updates, self.wall),
                  flush=True)
