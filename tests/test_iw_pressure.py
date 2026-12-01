"""Tests for `src/calliope/iw_pressure.py`: the `sastre27` IW buffer above 100 GPa.

Invariants and contract clauses:

- `hirschmann` is unchanged at every pressure: bit-for-bit equal to the values of CALLIOPE main
  cc8b6e9 (`tests/data/hirschmann_main_cc8b6e9.json`), and the `sastre27` 1 bar dispatcher is the
  `hirschmann` one.
- `sastre27` equals `hirschmann` bit for bit at P <= 66.509 GPa (all T) and at P <= 100 GPa for
  T <= 3000 K, and departs from it above.
- Continuity of value and slope across each blend (anchor slope, T-blend of the anchors, melting
  curve), with a canary per blend: the same check without the blend fails.
- Monotonicity: log10 fO2 rises with P at every T of the domain.
- Reference pins: Komabayashi (2014) Table 3 FeO volumes; Anzellini et al. (2013) iron melting at
  330 GPa; the packaged PALEOS melting curve equal to the re-typed one; the Hirschmann (2021)
  pressure slope equal to the Komabayashi (2014) solid slope at T <= 3000 K; PALEOS hcp Fe against
  Komabayashi (2014) hcp Fe to 350 GPa; PALEOS hcp Fe against the Smith et al. (2018) isentrope.
- Error contract and flags: non-finite, T <= 0, P < 0, P above the table, T outside the table
  above the anchor raise ValueError; the flag bits; one warning per process.

Commands: `docs/How-to/build_tests.md`.
"""

from __future__ import annotations

import json
import logging
from importlib.resources import files
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq

import calliope.iw_pressure as iw
from calliope.oxygen_fugacity import OxygenFugacity

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

HCP_K14 = (6.753, 163.4, 5.38, 5.8e-5, 5.1, 1.4)  # Komabayashi (2014) Table 2, hcp Fe
LIQ_FE_K14 = (6.88, 148.0, 5.8, 9.0e-5, 5.1, 0.56)  # Komabayashi (2014) Table 2, liquid Fe
M_FE, M_FEO = 55.845, 71.844  # g/mol
FROZEN = Path(__file__).parent / 'data' / 'hirschmann_main_cc8b6e9.json'


def _slopes(f, x, h):
    """One-sided slopes of f below and above x."""
    return (f(x) - f(x - h)) / h, (f(x + h) - f(x)) / h


@pytest.mark.physics_invariant
def test_hirschmann_and_its_dispatcher_unchanged_against_main():
    """`hirschmann` keeps every value of CALLIOPE main cc8b6e9, bit for bit, from 1 bar to
    2000 GPa and 500 to 10000 K (the frozen array), so adding `sastre27` changed no caller."""
    ref = json.loads(FROZEN.read_text())
    of = OxygenFugacity('hirschmann')
    got = [[float(of.hirschmann(t, p)) for p in ref['P_bar']] for t in ref['T_K']]
    assert got == ref['hirschmann']
    assert [float(of(t)) for t in ref['T_K']] == ref['dispatcher_1bar']
    # Scale guard: the frozen array is the polynomial outside its range too (-14455 near 1230 GPa).
    assert min(min(r) for r in ref['hirschmann']) < -1000


@pytest.mark.physics_invariant
def test_sastre27_dispatcher_is_the_hirschmann_dispatcher_at_1_bar():
    """`OxygenFugacity('sastre27')` keeps Delta-IW at the 1 bar reference of `hirschmann`:
    bit-for-bit equal for every T and shift, so a solve with either buffer is identical."""
    h, s = OxygenFugacity('hirschmann'), OxygenFugacity('sastre27')
    for T in (700.0, 1473.0, 3000.0, 8149.0, 12000.0):
        for shift in (-4.0, 0.0, 2.5):
            assert s(T, shift) == h(T, shift)
    assert s(2000.0, 1.0) - s(2000.0, 0.0) == pytest.approx(1.0, abs=1e-12)


@pytest.mark.physics_invariant
def test_sastre27_equals_hirschmann_below_the_anchor_and_departs_above():
    """Below the anchor the new buffer is `hirschmann` itself (bit for bit): P <= 66.509 GPa at
    any T, P <= 100 GPa at T <= 3000 K. Above, it departs; at 1230 GPa the polynomial gives
    about -14455 and the new buffer a positive log10 fO2 (scale window)."""
    of = OxygenFugacity('hirschmann')
    for T in (1000.0, 2500.0, 3000.0, 3100.0, 5000.0, 8428.0):
        top = 100.0 if T <= 3000.0 else iw.P_ANCHOR_HOT
        P = np.linspace(1e-4, top, 9)
        np.testing.assert_array_equal(iw.sastre27(T, P), of.hirschmann(T, P * 1e4))
    assert of.sastre27(5000.0, 1.0e6) != of.hirschmann(5000.0, 1.0e6)  # 100 GPa, above 66.509
    deep = float(of.sastre27(8428.0, 1.23e7))
    assert 20.0 < deep < 60.0
    assert float(of.hirschmann(8428.0, 1.23e7)) < -1.0e4


@pytest.mark.physics_invariant
@pytest.mark.parametrize('T, Pa', [(2500.0, 100.0), (5000.0, iw.P_ANCHOR_HOT), (8428.0, iw.P_ANCHOR_HOT)], ids=['cold-anchor', 'hot-anchor', 'super-earth-base-T'])
def test_slope_continuous_across_the_anchor_blend_and_kinked_without_it(T, Pa):
    """The slope is continuous at the anchor and at the top of the anchor blend: one-sided
    slopes (step 1e-3 GPa) agree within 1e-5 per GPa, the finite-difference error; without the
    blend (dp_anchor = 0) the anchor kink is above 1e-3 per GPa (canary)."""
    f = lambda p, **kw: float(iw.sastre27(T, p, **kw))  # noqa: E731
    for P in (Pa, Pa + iw.DP_ANCHOR):
        lo, hi = _slopes(f, P, 1e-3)
        assert abs(hi - lo) < 1e-5
        assert lo > 0
    lo, hi = _slopes(lambda p: f(p, dp_anchor=0.0), Pa, 1e-3)
    assert abs(hi - lo) > 1e-3


@pytest.mark.physics_invariant
@pytest.mark.parametrize('P', [80.0, 136.0])
def test_value_and_temperature_slope_continuous_across_the_anchor_t_blend(P):
    """Across 3000 K and 3200 K (the ends of the anchor blend) the value is continuous and the
    T-slopes agree within 1e-5 per K; without the blend the value steps at 3000 K (canary)."""
    f = lambda t, **kw: float(iw.sastre27(t, P, **kw))  # noqa: E731
    for Tb in iw.T_ANCHOR_BLEND:
        assert abs(f(Tb + 1e-6) - f(Tb - 1e-6)) < 1e-6
        lo, hi = _slopes(f, Tb, 1e-2)
        assert abs(hi - lo) < 1e-5
    step = f(3000.0 + 1e-6, t_blend=(3000.0, 3000.0)) - f(3000.0 - 1e-6, t_blend=(3000.0, 3000.0))
    assert abs(step) > 1e-3


@pytest.mark.physics_invariant
def test_slope_continuous_across_the_melting_curve_blend():
    """At 5000 K the isotherm crosses the Anzellini (2013) melting curve near 206 GPa; with the
    melting blend the slope has no kink there (within 1e-4 per GPa at a 0.01 GPa step); with
    dt_melt = 0 it has one of about 3e-3 per GPa (canary)."""
    T = 5000.0
    Pm = brentq(lambda p: float(iw.t_melt_fe(p)) - T, 100.0, 1000.0)
    f = lambda p, **kw: float(iw.sastre27(T, p, **kw))  # noqa: E731
    lo, hi = _slopes(f, Pm, 1e-2)
    assert abs(hi - lo) < 1e-4
    lo, hi = _slopes(lambda p: f(p, dt_melt=0.0), Pm, 1e-2)
    assert abs(hi - lo) > 1e-3
    assert 150.0 < Pm < 260.0


@pytest.mark.physics_invariant
def test_sastre27_rises_with_pressure_over_the_whole_table():
    """log10 fO2 rises with P from the anchor to 10 TPa at every T from 1000 to 30000 K
    (V_FeO > V_Fe everywhere), where the polynomial turns over above ~150 GPa."""
    P = np.geomspace(iw.P_ANCHOR_HOT, iw.P_MAX, 60)
    for T in (1000.0, 2000.0, 3000.0, 3100.0, 5000.0, 8428.0, 15000.0, 30000.0):
        y = iw.sastre27(T, P)
        assert np.all(np.diff(y) > 0)
        assert np.all(np.isfinite(y))
    poly = OxygenFugacity('hirschmann').hirschmann(5000.0, P * 1e4)
    assert np.any(np.diff(poly) < 0)  # discrimination: the polynomial is not monotonic


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_feo_volumes_match_komabayashi_2014_table_3():
    """Komabayashi (2014) Table 3 (p.4174): liquid FeO 8.63 cm3/mol at 136 GPa and 4000 K, 6.59
    at 330 GPa and 5000 K; p.4173: solid FeO 11.11 g/cm3 at 330 GPa and 5000 K. Tolerance 0.005
    cm3/mol (half the printed digit). Guards: the solid differs from the liquid, and a volume
    without thermal expansion is outside the tolerance."""
    assert iw.feo_volume(136.0, 4000.0, 'liquid') == pytest.approx(8.63, abs=0.005)
    assert iw.feo_volume(330.0, 5000.0, 'liquid') == pytest.approx(6.59, abs=0.005)
    assert M_FEO / iw.feo_volume(330.0, 5000.0, 'solid') == pytest.approx(11.11, abs=0.006)
    assert abs(iw.feo_volume(136.0, 4000.0, 'solid') - 8.63) > 0.1
    assert abs(iw.feo_volume(136.0, 298.0, 'liquid') - 8.63) > 0.1


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_iron_melting_curve_matches_anzellini_2013_and_the_paleos_table():
    """Anzellini et al. (2013, p.3) extrapolate their Eq. 3 to 6230 K at 330 GPa (tolerance 5 K:
    the paper rounds to 10 K). The re-typed curve equals the PALEOS `T_melt_Fe` stored with the
    table on 200 pressures (rel 1e-12). Guard: the low-pressure branch (Eq. 2) at 330 GPa
    differs by more than 100 K."""
    assert float(iw.t_melt_fe(330.0)) == pytest.approx(6230.0, abs=5.0)
    eq2 = iw.ANZ_LOW[1] * ((330.0 - iw.ANZ_LOW[0]) / iw.ANZ_LOW[2] + 1.0) ** (1 / iw.ANZ_LOW[3])
    assert abs(eq2 - 6230.0) > 100.0
    with np.load(files('calliope') / 'data' / 'paleos_fe_volumes.npz') as d:
        np.testing.assert_allclose(iw.t_melt_fe(d['tmelt_P']), d['tmelt_T'], rtol=1e-12)
        assert 'PALEOS' in str(d['provenance'])


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_hirschmann_slope_equals_the_komabayashi_solid_volume_term_below_3000_k():
    """Hirschmann (2021, p.78) builds the fit on the Komabayashi (2014) Fe and FeO volumes, so at
    70-100 GPa and 1000-3000 K its pressure slope equals 2 (V_FeO - V_hcp) / (R T ln10) within
    1 %; the same with liquid volumes misses by more than 3 % (the frame guard)."""
    of = OxygenFugacity('hirschmann')
    for T in (1500.0, 2000.0, 3000.0):
        for P in (75.0, 90.0, 100.0):
            fit = (float(of.hirschmann(T, (P + 0.01) * 1e4)) - float(of.hirschmann(T, (P - 0.01) * 1e4))) / 0.02
            k = 2.0e3 / (iw.R_gas * T * np.log(10.0))
            solid = k * (iw.feo_volume(P, T, 'solid') - iw.k14_volume(P, T, HCP_K14))
            liquid = k * (iw.feo_volume(P, T, 'liquid') - iw.k14_volume(P, T, LIQ_FE_K14))
            assert fit == pytest.approx(float(solid), rel=0.01)
            if T == 3000.0:
                assert abs(liquid / fit - 1.0) > 0.03


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_paleos_iron_against_komabayashi_and_smith_2018():
    """Cross-code check of the Fe volume: the packaged PALEOS hcp volume is within 3 % of the
    Komabayashi (2014) hcp volume from 70 to 350 GPa at 1500-3000 K (the two EOS the anchor
    joins), and within 4 % of the Smith et al. (2018, p.453) ramp-compression isentrope
    (Vinet, rho0 8.43 g/cm3, K0 177.7 GPa, K' 5.64) at 2000 K from 300 to 1400 GPa."""
    for T in (1500.0, 3000.0):
        P = np.linspace(70.0, 350.0, 8)
        np.testing.assert_allclose(iw.fe_volume(P, T, 'solid'), iw.k14_volume(P, T, HCP_K14), rtol=0.03)
    rho = np.linspace(11.0, 21.0, 200)
    X = (8.43 / rho) ** (1 / 3)
    P_s = 3 * 177.7 * X**-2 * (1 - X) * np.exp((1.5 * 5.64 - 1.5) * (1 - X))
    m = (P_s > 300.0) & (P_s < 1400.0)
    np.testing.assert_allclose(iw.fe_volume(P_s[m], 2000.0, 'solid'), M_FE / rho[m], rtol=0.04)
    assert np.all(iw.fe_volume(P_s[m], 2000.0, 'liquid') > iw.fe_volume(P_s[m], 2000.0, 'solid'))


@pytest.mark.parametrize(
    'T, P',
    [(np.nan, 100.0), (3000.0, np.inf), (0.0, 1.0), (-5.0, 1.0), (3000.0, -1.0), (3000.0, 2.0e4), (200.0, 100.0), (4.0e4, 100.0)],
    ids=['nan-T', 'inf-P', 'zero-T', 'negative-T', 'negative-P', 'above-table', 'cold-deep', 'hot-deep'],
)
def test_sastre27_rejects_inputs_outside_its_domain(T, P):
    """Non-finite input, T <= 0, P < 0, P above 10 TPa and, above 66.509 GPa, T outside
    300-30000 K raise ValueError; a cold or hot point below the anchor stays valid."""
    with pytest.raises(ValueError, match='sastre27'):
        iw.sastre27(T, P)
    assert np.isfinite(iw.sastre27(200.0, 50.0))


def test_flags_mark_each_limit():
    """Flag bits: T > 3000 K (1), P > 136 GPa (2), P > 288 GPa (4), K14 FeO above 350 GPa or
    7000 K where the volume term is used (8), P > 255 GPa (16); none in the calibrated range."""
    f = iw.sastre27_flags
    assert int(f(2000.0, 50.0)) == 0
    assert int(f(3500.0, 50.0)) == iw.FLAG_T_EXTRAPOLATED
    assert int(f(2500.0, 200.0)) == iw.FLAG_MELT_SIDE
    assert int(f(2500.0, 300.0)) == iw.FLAG_MELT_SIDE | iw.FLAG_FE2O | iw.FLAG_FEO_B1
    assert int(f(8000.0, 50.0)) == iw.FLAG_T_EXTRAPOLATED  # K14 not used below the anchor
    assert int(f(8000.0, 70.0)) == iw.FLAG_T_EXTRAPOLATED | iw.FLAG_K14_RANGE
    assert int(f(2500.0, 400.0)) == 2 | 4 | 8 | 16
    np.testing.assert_array_equal(f(np.array([2000.0, 3500.0]), 50.0), [0, 1])


def test_one_warning_per_process_for_flagged_values(monkeypatch, caplog):
    """The first flagged value logs one warning naming the bits; later calls log nothing."""
    monkeypatch.setattr(iw, '_WARNED', False)
    with caplog.at_level(logging.WARNING, logger='fwl.calliope.iw_pressure'):
        iw.sastre27(2000.0, 50.0)
        assert not caplog.records
        iw.sastre27(5000.0, 300.0)
        iw.sastre27(5000.0, 400.0)
    assert len(caplog.records) == 1
    assert '[1, 2, 4, 16]' in caplog.records[0].getMessage()
