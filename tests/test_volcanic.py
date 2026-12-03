"""
Volcanic emplacement (`volcanic:` map of a tectonic event) and its flexural
load.

Protects: AGENTS.md > Opt-in features (volcanic emplacement); the flexure
load leaves out imposed vertical motion at every step of a flexure interval
(`UnstMesh.applyTectonics` moves `hOldFlex` with it), adds the volcanic load
`thickness * volcanic_density / rhoc` (`Tectonics._volcanicStep`,
`GridProcess.applyFlexure`) and carries it across a restart.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip(
    "gospl.tools.inputparser",
    reason="goSPL runtime deps (petsc4py / ruamel.yaml / scipy) not installed",
)

pytestmark = [pytest.mark.flexure]

FIXTURES_DIR = Path(__file__).parent / "fixtures"


def _setup(tmp_path, monkeypatch, event, flexure=True, interval=1, dt=None):
    """flat_advect fixture without horizontal motion or erosion, a volcano
    (Gaussian, 500 m high) and a uniform 1 mm/yr uplift map in volc.npz, the
    tectonic event `event` (YAML lines) and optionally flat flexure."""
    monkeypatch.chdir(tmp_path)
    shutil.copy(FIXTURES_DIR / "flat_advect.npz", tmp_path / "flat_advect.npz")
    v = np.load(tmp_path / "flat_advect.npz")["v"]
    c = v[:, :2].mean(0)
    r = np.hypot(v[:, 0] - c[0], v[:, 1] - c[1])
    th = 500.0 * np.exp(-(r / 1600.0) ** 2)
    np.savez(tmp_path / "volc.npz", th=th, up=np.full(len(v), 1.0e-3))
    text = (FIXTURES_DIR / "flat_advect.yml").read_text()
    text = text.replace("    advect: 'iioe2'\n", "")
    text = text.replace("tectonics:\n    - start: 0.\n      end: 1.e4\n"
                        "      hdisp: ['flat_advect','uv']\n", "tectonics:\n" + event)
    if dt is not None:
        text = text.replace("    dt: 2.5e3\n", "    dt: %g\n" % dt)
    if flexure:
        text = text.replace(
            "output:", "flexure:\n    method: 'fem'\n    thick: 5000.\n"
            "    rhoc: 2300.\n    rhoa: 3300.\n    interval: %d\n\noutput:" % interval, 1)
    (tmp_path / "v.yml").write_text(text)
    return th


VOLC = "    - start: 0.\n      end: 1.e4\n      volcanic: ['volc','th']\n"


def test_volcanic_parse(tmp_path, monkeypatch):
    """The event keeps its map and density (default 2800 kg/m3); a
    non-positive density is refused."""
    from gospl.model import Model

    _setup(tmp_path, monkeypatch, VOLC + "      volcanic_density: 2500.\n"
           "    - start: 1.e4\n      end: 2.e4\n      volcanic: ['volc','th']\n")
    m = Model("v.yml", verbose=False, showlog=False)
    try:
        assert m.volcOn and m.volcLoad is not None
        assert list(m.tecdata["vRho"]) == [2500.0, 2800.0]
        assert list(m.tecdata.at[0, "vMap"]) == ["volc", "th"]
    finally:
        m.destroy()

    _setup(tmp_path, monkeypatch, VOLC + "      volcanic_density: 0.\n")
    with pytest.raises(ValueError, match="volcanic_density"):
        Model("v.yml", verbose=False, showlog=False)


def test_volcanic_thickness_is_emplaced_over_the_event(tmp_path, monkeypatch):
    """The map's thickness is laid down uniformly over the event: with steps
    that do not fall on the event's end (dt 3 kyr, event 0-5 kyr, run to
    12 kyr) the surface rises by exactly the map; no flexure, no volcLoad."""
    from gospl.model import Model

    th = _setup(tmp_path, monkeypatch,
                "    - start: 0.\n      end: 5.e3\n      volcanic: ['volc','th']\n"
                "    - start: 5.e3\n      end: 1.2e4\n",
                flexure=False, dt=3.0e3)
    text = (tmp_path / "v.yml").read_text().replace("end: 1.e4\n    tout", "end: 1.2e4\n    tout")
    (tmp_path / "v.yml").write_text(text.replace("tout: 1.e4", "tout: 1.2e4"))
    m = Model("v.yml", verbose=False, showlog=False)
    try:
        assert m.volcLoad is None
        h0 = m.hLocal.getArray().copy()
        m.runProcesses()
        inner = np.ones(m.lpoints, dtype=bool)
        inner[m.idBorders] = False       # open edges are reset each step
        inner[m.ghostIDs] = False
        dh = m.hLocal.getArray() - h0
        np.testing.assert_allclose(dh[inner], th[m.locIDs][inner], rtol=0.0, atol=1.0e-9)
    finally:
        m.destroy()


@pytest.mark.parametrize("interval", [1, 2])
def test_volcanic_loads_the_flexure(tmp_path, monkeypatch, interval):
    """Without erosion the deflection after the event is the flexural response
    to the whole volcanic load `th * rho_v / rhoc` (the operator is linear and
    constant), whatever the flexure interval; the plate sinks most under the
    summit."""
    from gospl.model import Model

    th = _setup(tmp_path, monkeypatch, VOLC, interval=interval)
    m = Model("v.yml", verbose=False, showlog=False)
    try:
        m.runProcesses()
        ref = m._cmptFlexFEM(th[m.locIDs] * 2800.0 / 2300.0)
        assert ref.min() < -1.0
        np.testing.assert_allclose(m.localFlex, ref, rtol=0.0, atol=1.0e-8 * np.abs(ref).max())
        assert np.argmin(m.localFlex) == np.argmax(th[m.locIDs])
        assert np.all(m.volcLoad == 0.0)
    finally:
        m.destroy()


def test_uplift_is_not_a_flexural_load(tmp_path, monkeypatch):
    """Imposed uplift (`upsub`) does not load the plate at any step of a
    flexure interval (until 2026-12 the uplift of all but the first step of an
    interval did, here 7.5 of the 10 m)."""
    from gospl.model import Model

    _setup(tmp_path, monkeypatch,
           "    - start: 0.\n      end: 1.e4\n      upsub: ['volc','up']\n", interval=2)
    m = Model("v.yml", verbose=False, showlog=False)
    try:
        m.runProcesses()
        assert np.abs(m.localFlex).max() < 1.0e-9
    finally:
        m.destroy()


@pytest.mark.slow
def test_volcanic_load_restart(tmp_path, monkeypatch):
    """A checkpoint in the middle of a flexure interval keeps the volcanic load
    accumulated so far: the restarted run ends the interval with the same
    deflection as the continuous one."""
    from gospl.model import Model

    _setup(tmp_path, monkeypatch, VOLC, interval=2)
    a = Model("v.yml", verbose=False, showlog=False)
    b = None
    try:
        a.advance(2500.0)                   # one step: middle of the interval
        assert np.abs(a.volcLoad).max() > 1.0
        a.checkpoint("ck")
        b = Model("v.yml", verbose=False, showlog=False, restart="ck")
        np.testing.assert_array_equal(b.volcLoad, a.volcLoad)
        a.runStep()
        b.runStep()
        assert np.abs(a.localFlex).max() > 1.0
        np.testing.assert_allclose(b.localFlex, a.localFlex, rtol=0.0, atol=1.0e-9)
        np.testing.assert_allclose(b.hLocal.getArray(), a.hLocal.getArray(), rtol=0.0, atol=1.0e-9)
    finally:
        if b is not None:
            b.destroy()
        a.destroy()


# --- Recording in the stratigraphy (lithology, in-place K, provenance class)
# --- and the geochemistry source pool (minimal_dual sphere, mesh.npz).

BASALT = ("    lithologies:\n      - {name: basalt, size: coarse, phi0: 0.0, z0: 1000.0, "
          "k_factor: 0.5, diff_factor: 0.5, bedrock_frac: 0.0}\n")
GEOCHEM = """groundwater:
    Ksat: 3.65e4
    specific_yield: 0.1
    aquifer_base: 50.0
    infiltration: 0.02
    geochem:
        weatherability_from: surface_class
        species:
          - {name: carbonate, weatherability_by_class: [1.0, 0.0, 0.0], c_sat: 1.0, precip_rate: 1.0, solid_volume: 1.0}
          - {name: silica, weatherability_by_class: [0.0, 0.0, 1.0], c_sat: 2.0, precip_rate: 1.0, solid_volume: 1.0}

"""


def _dual(tmp_path, monkeypatch, event_extra, geochem=False, name="volc"):
    """minimal_dual with a `basalt` lithology (no porosity), three provenance
    classes, a 50 m volcanic disc (radius 2000 km) emplaced over the whole run
    with `event_extra`, optionally the groundwater geochemistry."""
    import re

    src = FIXTURES_DIR / "minimal_dual.yml"
    if not (FIXTURES_DIR / "mesh.npz").exists():
        pytest.skip("mesh.npz not present")
    monkeypatch.chdir(tmp_path)
    shutil.copy(FIXTURES_DIR / "mesh.npz", tmp_path / "mesh.npz")
    v = np.load(tmp_path / "mesh.npz")["v"]
    x = v / np.linalg.norm(v, axis=1)[:, None]
    ang = np.arccos(np.clip(np.einsum("ij,j->i", x, x[0]), -1.0, 1.0))
    th = np.where(ang * 6.371e6 < 2.0e6, 50.0, 0.0)
    np.savez(tmp_path / "vm.npz", th=th)
    t = src.read_text().replace("    dual: True\n", "    dual: True\n" + BASALT)
    t = t.replace("output:", (GEOCHEM if geochem else "") +
                  "provenance:\n    classes: 3\n    uniform: 0\n\n"
                  "tectonics:\n  - start: 0.\n    end: 100.\n    volcanic: ['vm','th']\n"
                  + event_extra + "\noutput:", 1)
    t = re.sub(r"dir: '[^']*'", "dir: '%s_out'" % name, t)
    (tmp_path / ("%s.yml" % name)).write_text(t)
    return th, "%s.yml" % name


@pytest.mark.strata
def test_volcanic_recorded_as_lithology(tmp_path, monkeypatch):
    """With volcanic_lithology the emplaced thickness is laid in the
    stratigraphy as that lithology, with its provenance class and its in-place
    erodibility multiplier (surface K = volcanic_K on the volcanics, 1
    elsewhere); no porosity, so no compaction; the sediment composition carried
    between steps and the deposit budgets are untouched by the emplacement."""
    from gospl.model import Model

    th, yml = _dual(tmp_path, monkeypatch,
                    "    volcanic_lithology: basalt\n    volcanic_K: 0.2\n    volcanic_class: 2\n")
    m = Model(yml, verbose=False, showlog=False)
    try:
        th = th[m.locIDs]
        on = th > 0.0
        h0 = m.hLocal.getArray().copy()
        ff = m.depoFineFrac.copy()
        # the vertical forcing of the first step alone (what runStep does first)
        m.applyVerticalForcing()
        b = m.litName.index("basalt")
        top = m.stratStep + 1
        pile = m.stratHL[b][:, :top].sum(axis=1)
        dz = th * m.dt / 100.0
        np.testing.assert_allclose(m.hLocal.getArray() - h0, dz, rtol=0.0, atol=1.0e-9)
        np.testing.assert_allclose(pile, dz, rtol=0.0, atol=1.0e-12)
        np.testing.assert_allclose(m.stratP[:, :top, 2].sum(axis=1), dz, rtol=0.0, atol=1.0e-12)
        sk = m._surfaceK()
        np.testing.assert_allclose(sk[on], 0.2, rtol=1.0e-12)
        np.testing.assert_allclose(sk[~on], 1.0)
        assert np.all(m._litDeposited == 0.0) and np.all(m._provDeposited == 0.0)
        np.testing.assert_array_equal(m.depoFineFrac, ff)
        assert m._volcEmplaced > 0.0
    finally:
        m.destroy()
    # the whole event: compaction leaves the basalt (phi0 = 0) intact
    m = Model(yml, verbose=False, showlog=False)
    try:
        m.runProcesses()
        dh = m.hLocal.getArray() - h0
        assert dh[on].min() > 49.0
    finally:
        m.destroy()


@pytest.mark.strata
def test_volcanic_k_blends_with_sediment_of_the_layer(tmp_path, monkeypatch):
    """A sediment deposit on volcanic rock of the same layer averages the
    layer's in-place multiplier by thickness."""
    from gospl.model import Model

    th, yml = _dual(tmp_path, monkeypatch, "    volcanic_lithology: basalt\n    volcanic_K: 0.2\n")
    m = Model(yml, verbose=False, showlog=False)
    try:
        m.runStep()
        on = th[m.locIDs] > 0.0
        node = np.where(on)[0][0]
        s = m.stratStep
        h = m.stratH[node, s]
        dep = np.zeros(m.lpoints)
        dep[node] = h                        # as much sediment as rock
        m.tmpL.setArray(dep)
        m.localToGlobal(m.tmpL, m.tmp)
        m.deposeStrat()
        assert m.stratK[node, s] == pytest.approx(0.6)
    finally:
        m.destroy()


def test_volcanic_option_checks(tmp_path, monkeypatch):
    """Recording options are checked against the other blocks."""
    from gospl.model import Model

    _, yml = _dual(tmp_path, monkeypatch, "    volcanic_lithology: granite\n")
    with pytest.raises(ValueError, match="not a lithology"):
        Model(yml, verbose=False, showlog=False)
    _, yml = _dual(tmp_path, monkeypatch, "    volcanic_K: 0.5\n")
    with pytest.raises(ValueError, match="needs volcanic_lithology"):
        Model(yml, verbose=False, showlog=False)
    _, yml = _dual(tmp_path, monkeypatch, "    volcanic_lithology: basalt\n    volcanic_class: 3\n")
    with pytest.raises(ValueError, match="not a provenance class"):
        Model(yml, verbose=False, showlog=False)
    _, yml = _dual(tmp_path, monkeypatch, "    volcanic_pool: [0.1]\n")
    with pytest.raises(ValueError, match="geochemistry"):
        Model(yml, verbose=False, showlog=False)


@pytest.mark.slow
@pytest.mark.groundwater
def test_volcanic_geochemistry(tmp_path, monkeypatch):
    """The volcanic class sets the weatherability of the volcanic surface
    (weatherability_from: surface_class), and volcanic_pool adds the fresh rock
    to the weatherable pool: with a pool large enough not to limit the
    weathering, the pool differs from the run without volcanic_pool by exactly
    thickness * area * pool."""
    from gospl.model import Model

    ev = "    volcanic_lithology: basalt\n    volcanic_class: 2\n"
    pools = []
    for name, extra in (("nopool", ""), ("pool", "    volcanic_pool: [0.0, 0.3]\n")):
        th, yml = _dual(tmp_path, monkeypatch, ev + extra, geochem=True, name=name)
        m = Model(yml, verbose=False, showlog=False)
        try:
            m.runProcesses()
            on = th[m.locIDs] > 0.0
            w = m._resolveGeoWeather()
            assert np.all(np.asarray(w[1])[on] == 1.0) and np.all(np.asarray(w[0])[on] == 0.0)
            pools.append((m.gwSourcePool.copy(), m.larea.copy(), th[m.locIDs]))
        finally:
            m.destroy()
    (p0, area, thl), (p1, _, _) = pools
    np.testing.assert_allclose(p1[:, 1] - p0[:, 1], 0.3 * thl * area, rtol=1.0e-9,
                               atol=1.0e-6 * np.abs(p0[:, 1]).max())
    np.testing.assert_array_equal(p1[:, 0], p0[:, 0])


def test_tectonic_event_stops_at_its_end(tmp_path, monkeypatch):
    """An event's uplift stops at its `end`: a gap before the next event, and
    the time after the last one, have no displacement (until 2026-12 the event
    went on until the next one started, here to the end of the run: 10 m
    instead of 5 m)."""
    from gospl.model import Model

    _setup(tmp_path, monkeypatch,
           "    - start: 0.\n      end: 5.e3\n      upsub: ['volc','up']\n", flexure=False)
    m = Model("v.yml", verbose=False, showlog=False)
    try:
        assert list(m.tecdata["start"]) == [0.0, 5.0e3]
        assert isinstance(m.tecdata.at[1, "tMap"], str)
        h0 = m.hLocal.getArray().copy()
        m.runProcesses()
        inner = np.ones(m.lpoints, dtype=bool)
        inner[m.idBorders] = False
        inner[m.ghostIDs] = False
        dh = m.hLocal.getArray() - h0
        np.testing.assert_allclose(dh[inner], 5.0, rtol=0.0, atol=1.0e-6)
    finally:
        m.destroy()
