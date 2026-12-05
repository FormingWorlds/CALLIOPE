"""Tests for `src/calliope/iw_pressure.py`: the `sastre27` IW buffer above 100 GPa.

Invariants and contract clauses:

- `hirschmann` is unchanged at every pressure: bit-for-bit equal to a stored array of its values
  (`tests/data/hirschmann_reference_values.json`), and the `sastre27` 1 bar dispatcher is the
  `hirschmann` one.
- `sastre27` equals `hirschmann` bit for bit at P <= 66.509 GPa (all T) and at P <= 100 GPa for
  T <= 3000 K, except within 2 GPa of its fcc/hcp boundary from 1000 K, and departs from it
  above; below 1000 K it keeps the fcc/hcp step of `hirschmann`.
- Continuity of value and slope across each blend (anchor slope, T-blend of the anchors, melting
  curve, fcc/hcp window), scanned on dense grids in P and T, with a canary per blend: the same
  check without the blend fails.
- Monotonicity: log10 fO2 rises with P from the anchor to 4 TPa.
- Reference pins: Komabayashi (2014) Table 3 FeO volumes; K14 B1 FeO against the Coppari et al.
  (2021) B2 FeO data above 300 GPa; Anzellini et al. (2013) iron melting at 330 GPa; the
  packaged PALEOS melting curve equal to the re-typed one; the Hirschmann (2021) pressure slope
  equal to the Komabayashi (2014) solid slope at T <= 3000 K; PALEOS hcp Fe against Komabayashi
  (2014) hcp Fe to 350 GPa; PALEOS hcp Fe against the Smith et al. (2018) isentrope; PALEOS
  liquid Fe against Xie et al. (2025).
- Error contract and flags: non-finite, T <= 0 and P < 0 raise ValueError; outside the iron
  table the volume of the nearest edge is used and flagged; the flag bits; one warning per
  process.

Commands: `docs/How-to/build_tests.md`.
"""

from __future__ import annotations

import json
import logging
import os
import subprocess
import sys
from importlib.resources import files
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad, trapezoid
from scipy.optimize import brentq

import calliope.iw_pressure as iw
from calliope.oxygen_fugacity import (
    _H21_FCC_BCC,
    _H21_FCC_HCP,
    _H21_FCC_HCP_T_RANGE,
    _H21_HCP,
    OxygenFugacity,
)

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

HCP_K14 = (6.753, 163.4, 5.38, 5.8e-5, 5.1, 1.4)  # Komabayashi (2014) Table 2, hcp Fe
LIQ_FE_K14 = (6.88, 148.0, 5.8, 9.0e-5, 5.1, 0.56)  # Komabayashi (2014) Table 2, liquid Fe
M_FE, M_FEO = 55.845, 71.844  # g/mol
FROZEN = Path(__file__).parent / 'data' / 'hirschmann_reference_values.json'


def _pb(T):
    """Eq. 18 fcc/hcp boundary of `hirschmann` [GPa], with T held to 1000-4300 K as it does."""
    Tb = np.clip(T, *_H21_FCC_HCP_T_RANGE)
    return _H21_FCC_HCP[0] + _H21_FCC_HCP[1] * Tb + _H21_FCC_HCP[2] * Tb * Tb


def _outside_window(T, P):
    """True where `sastre27` leaves the fcc/hcp step of `hirschmann` alone: below 1000 K, or
    2 GPa or more from Pb(T)."""
    return (np.asarray(T) < 1000.0) | (np.abs(P - _pb(T)) >= 2.0)


def _slopes(f, x, h):
    """One-sided slopes of f below and above x."""
    return (f(x) - f(x - h)) / h, (f(x + h) - f(x)) / h


@pytest.mark.physics_invariant
def test_hirschmann_and_its_dispatcher_equal_the_stored_values():
    """`hirschmann` keeps every stored value, bit for bit, from 1 bar to
    2000 GPa and 500 to 10000 K, so any change to `hirschmann` or its dispatcher fails here."""
    ref = json.loads(FROZEN.read_text())
    of = OxygenFugacity('hirschmann')
    got = [[float(of.hirschmann(t, p)) for p in ref['P_bar']] for t in ref['T_K']]
    assert got == ref['hirschmann']
    assert [float(of(t)) for t in ref['T_K']] == ref['dispatcher_1bar']
    # Scale guard: the array also holds the polynomial outside its range (-14455 at 1230 GPa).
    assert min(min(r) for r in ref['hirschmann']) < -1000


@pytest.mark.physics_invariant
def test_sastre27_dispatcher_is_the_hirschmann_dispatcher_at_1_bar():
    """`OxygenFugacity('sastre27')` keeps Delta-IW at the 1 bar reference of `hirschmann`:
    bit-for-bit equal for every T and shift, so a solve with either buffer is identical."""
    h, s = OxygenFugacity('hirschmann'), OxygenFugacity('sastre27')
    for T in (700.0, 1473.0, 3000.0, 8149.0, 12000.0):
        for shift in (-4.0, 0.0, 2.5):
            assert s(T, shift) == h(T, shift)
    assert s.callmodel.__func__ is OxygenFugacity._hirschmann_1bar  # not the P-dependent method
    assert h.callmodel.__func__ is OxygenFugacity._hirschmann_1bar
    assert s(2000.0, 1.0) - s(2000.0, 0.0) == pytest.approx(1.0, abs=1e-12)


@pytest.mark.physics_invariant
def test_sastre27_equals_hirschmann_below_the_anchor_and_departs_above():
    """Below the anchor the new buffer is `hirschmann` itself (bit for bit): P <= 66.509 GPa at
    any T, P <= 100 GPa at T <= 3000 K, except within 2 GPa of the fcc/hcp boundary at T >= 1000
    K. Above, it departs; at 1230 GPa the polynomial gives about -14455 and the new buffer a
    positive log10 fO2 (scale window)."""
    of = OxygenFugacity('hirschmann')
    for T in (1000.0, 2500.0, 3000.0, 3100.0, 5000.0, 8428.0):
        top = 100.0 if T <= 3000.0 else iw.P_ANCHOR_HOT
        P = np.linspace(1e-4, top, 9)
        P = P[_outside_window(T, P)]
        np.testing.assert_array_equal(iw.sastre27(T, P), of.hirschmann(T, P * 1e4))
    assert of.sastre27(5000.0, 1.0e6) != of.hirschmann(5000.0, 1.0e6)  # 100 GPa, above 66.509
    deep = float(of.sastre27(8428.0, 1.23e7))
    assert 20.0 < deep < 60.0
    assert float(of.hirschmann(8428.0, 1.23e7)) < -1.0e4


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'T, Pa',
    [(2500.0, 100.0), (5000.0, iw.P_ANCHOR_HOT), (8428.0, iw.P_ANCHOR_HOT)],
    ids=['cold-anchor', 'hot-anchor', 'super-earth-base-T'],
)
def test_slope_continuous_across_the_anchor_blend_and_kinked_without_it(T, Pa):
    """The slope is continuous at the anchor and at the top of the anchor blend: one-sided
    slopes (step 1e-3 GPa) agree within 1e-5 per GPa; without the blend (dp_anchor = 0) the
    anchor kink is above 1e-3 per GPa (canary)."""
    f = lambda p, **kw: float(iw._evaluate(T, p, **kw))  # noqa: E731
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
    T-slopes agree within 1e-5 per K; without the blend the value steps at 3000 K by more than
    1e-3 (canary)."""
    f = lambda t, **kw: float(iw._evaluate(t, P, **kw))  # noqa: E731
    for Tb in iw.T_ANCHOR_BLEND:
        assert abs(f(Tb + 1e-6) - f(Tb - 1e-6)) < 1e-6
        lo, hi = _slopes(f, Tb, 1e-2)
        assert abs(hi - lo) < 1e-5
    step = f(3000.0 + 1e-6, t_blend=(3000.0, 3000.0)) - f(
        3000.0 - 1e-6, t_blend=(3000.0, 3000.0)
    )
    assert abs(step) > 1e-3


@pytest.mark.physics_invariant
def test_slope_continuous_across_the_melting_curve_blend():
    """At 5000 K the isotherm crosses the Anzellini (2013) melting curve near 206 GPa; with the
    melting blend the slope has no kink there (within 1e-4 per GPa at a 0.01 GPa step); with
    dt_melt = 0 it has one (canary)."""
    T = 5000.0
    Pm = brentq(lambda p: float(iw.t_melt_fe(p)) - T, 100.0, 1000.0)
    f = lambda p, **kw: float(iw._evaluate(T, p, **kw))  # noqa: E731
    lo, hi = _slopes(f, Pm, 1e-2)
    assert abs(hi - lo) < 1e-4
    lo, hi = _slopes(lambda p: f(p, dt_melt=0.0), Pm, 1e-2)
    assert abs(hi - lo) > 1e-3
    assert 150.0 < Pm < 260.0


@pytest.mark.physics_invariant
def test_sastre27_rises_with_pressure_to_4_tpa_and_is_flagged_above():
    """log10 fO2 rises with P from the anchor to 4 TPa at every T from 1000 to 30000 K (V_FeO >
    V_Fe there), where the polynomial turns over.
    Above 4 TPa the extrapolated K14 FeO becomes denser than Fe: at 1000 K the buffer peaks near
    7.8 TPa and falls toward 10 TPa, which FLAG_NOT_MONOTONIC marks."""
    P = np.geomspace(iw.P_ANCHOR_HOT, iw.P_MONOTONIC, 60)
    for T in (1000.0, 2000.0, 3000.0, 3100.0, 5000.0, 8428.0, 15000.0, 30000.0):
        y = iw.sastre27(T, P)
        assert np.all(np.diff(y) > 0)
        assert np.all(np.isfinite(y))
    poly = OxygenFugacity('hirschmann').hirschmann(5000.0, P * 1e4)
    assert np.any(np.diff(poly) < 0)  # discrimination: the polynomial is not monotonic
    top = iw.sastre27(1000.0, np.array([8.0e3, 1.0e4]))
    assert top[1] < top[0]
    assert np.all(
        iw.sastre27_flags(1000.0, np.array([3.9e3, 4.1e3])) & iw.FLAG_NOT_MONOTONIC
        == [0, iw.FLAG_NOT_MONOTONIC]
    )


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_feo_volumes_match_komabayashi_2014_table_3(validation_plot):
    """Komabayashi (2014) Table 3 (p.4174): liquid FeO 8.63 cm3/mol at 136 GPa and 4000 K, 6.59
    at 330 GPa and 5000 K; p.4173: solid FeO 11.11 g/cm3 at 330 GPa and 5000 K. Tolerance 0.005
    cm3/mol (half the printed digit). Guards: the solid differs from the liquid, and a volume
    without thermal expansion is outside the tolerance."""
    assert iw.feo_volume(136.0, 4000.0, 'liquid') == pytest.approx(8.63, abs=0.005)
    assert iw.feo_volume(330.0, 5000.0, 'liquid') == pytest.approx(6.59, abs=0.005)
    assert M_FEO / iw.feo_volume(330.0, 5000.0, 'solid') == pytest.approx(11.11, abs=0.006)
    assert abs(iw.feo_volume(136.0, 4000.0, 'solid') - 8.63) > 0.1
    assert abs(iw.feo_volume(136.0, 298.0, 'liquid') - 8.63) > 0.1

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.0))
        P = np.linspace(100.0, 350.0, 30)
        for T in (4000.0, 5000.0):
            (line,) = ax.plot(P, iw.feo_volume(P, T, 'liquid'), label=f'liquid FeO, {T:.0f} K')
            ax.plot(
                P,
                iw.feo_volume(P, T, 'solid'),
                ls='--',
                color=line.get_color(),
                label=f'B1 FeO, {T:.0f} K',
            )
        pts = (
            (136.0, 8.63, 'K14 Table 3, liquid'),
            (330.0, 6.59, 'K14 Table 3, liquid'),
            (330.0, M_FEO / 11.11, 'K14 p.4173, solid'),
        )
        for i, (p, v, lab) in enumerate(pts):
            ax.plot(
                p,
                v,
                'x' if i < 2 else '+',
                color=plt.rcParams['text.color'],
                ms=9,
                label=lab if i != 1 else None,
            )
        ax.set(xlabel='P [GPa]', ylabel='V [cm3/mol]')
        ax.legend(fontsize='small', loc='upper right')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'iw_pressure_feo_volumes_k14')


COPPARI = Path(__file__).parent / 'validation' / 'data' / 'coppari2021_b2_feo.csv'


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_komabayashi_b1_feo_against_coppari_b2_data_above_300_gpa(validation_plot):
    """Coppari et al. (2021) Supplementary Table 3 (SI p. 16): B2 FeO densities at 357 to 664
    GPa with no measured temperature, bounded to 2000 to 6000 K (SI p. 3). The K14 B1 volume
    that `sastre27` uses lies within -8 % to +2 % of every point at 2000, 4000 and 6000 K, and
    at 664 GPa it is smaller than the data by more than twice the stated density error at each
    T, the bias that FLAG_FEO_B1 marks. Guard: a volume 5 % larger leaves the band. The band
    cannot tell B1 from liquid FeO or detect a missing thermal expansion (both stay inside)."""
    P, ep, em, rho, erho = np.loadtxt(COPPARI, delimiter=',', skiprows=4).T
    V = M_FEO / rho  # the measured cell volume: the densities assume 71.844 g/mol (SI p. 4)
    r = {T: iw.feo_volume(P, T, 'solid') / V - 1 for T in (2000.0, 4000.0, 6000.0)}
    for x in r.values():
        assert np.all((x > -0.08) & (x < 0.02))
        assert x[-1] < -2 * erho[-1] / rho[-1]
    assert np.any(1.05 * iw.feo_volume(P, 6000.0, 'solid') / V - 1 > 0.02)

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.0))
        q = np.linspace(300.0, 720.0, 30)
        for T, ls in ((2000.0, ':'), (4000.0, '-'), (6000.0, '--')):
            ax.plot(q, iw.feo_volume(q, T, 'solid'), ls=ls, label=f'K14 B1 FeO, {T:.0f} K')
        ax.errorbar(
            P,
            V,
            xerr=(em, ep),
            yerr=V * erho / rho,
            fmt='o',
            ms=4,
            color=plt.rcParams['text.color'],
            label='B2 FeO, Coppari et al. 2021',
        )
        ax.set(xlabel='P [GPa]', ylabel='V [cm3/mol]')
        ax.legend(fontsize='small', loc='upper right')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'iw_pressure_feo_b2_coppari')


OZAWA = Path(__file__).parent / 'validation' / 'data' / 'ozawa2010_feo_b1_b8.csv'


def test_top_of_the_b1_feo_field_is_the_lower_of_the_ozawa_lines():
    """`p_feo_b1_top`: the B1/B8 line of Ozawa et al. (2010, p. 161), 65 GPa at 1000 K with 63
    MPa/K, held at 65 GPa below 1000 K, and the B1/B2 line of Ozawa et al. (2011, p. 792), 230
    GPa at 3690 K with -6.2 MPa/K, whichever is lower; they cross at 3625.4 K and 230.4 GPa. The
    abstract of the 2010 paper puts the boundary at 200 GPa and 3200 K."""
    top = iw.p_feo_b1_top
    T = np.array([300.0, 1000.0, 2000.0, 3000.0, 3690.0, 4000.0, 5000.0])
    np.testing.assert_allclose(
        top(T), [65.0, 65.0, 128.0, 191.0, 230.0, 228.078, 221.878], rtol=0, atol=1e-9
    )
    Tx = 250.878 / 0.0692
    assert float(top(Tx)) == pytest.approx(230.4, abs=0.01)
    assert float(top(Tx - 1.0)) < float(top(Tx)) > float(top(Tx + 1.0))
    assert abs(float(top(3200.0)) - 200.0) < 5.0
    np.testing.assert_array_equal(top([1000.0, 5000.0]), top(np.array([1000.0, 5000.0])))


def test_bit_16_marks_b1_feo_outside_its_field_where_the_volume_term_uses_it():
    """Bit 16 is set above `p_feo_b1_top` only above the anchor in use and on the solid side
    (T < iron melting + DT_MELT / 2), where the volume term has a B1 FeO part."""
    f = iw.sastre27_flags
    b = iw.FLAG_FEO_B1
    assert int(f(1500.0, 101.0)) & b  # B8 from 96.5 GPa at 1500 K
    assert int(f(700.0, 101.0)) & b  # line held at 65 GPa below 1000 K
    assert not int(f(1200.0, 90.0)) & b  # B8 at 77.6 GPa, but hirschmann below the anchor
    assert not int(f(2000.0, 127.0)) & b and int(f(2000.0, 129.0)) & b
    assert not int(f(4000.0, 227.0)) & b and int(f(4000.0, 229.0)) & b
    assert not int(f(7000.0, 300.0)) & b  # liquid: the volume term has no B1 part
    assert int(f(7000.0, 600.0)) & b  # solid again at 600 GPa
    Tm = float(iw.t_melt_fe(250.0))
    assert (Tm + 100.0) - Tm == pytest.approx(100.0, rel=0, abs=0)  # the limit itself, exactly
    assert int(f(Tm + 95.0, 250.0)) & b and not int(f(Tm + 100.0, 250.0)) & b


@pytest.mark.reference_pinned
def test_bit_16_against_the_ozawa_2010_b1_and_b8_observations(validation_plot, legend_clear):
    """Ozawa et al. (2010) Table 1: 18 heated points at 183 to 208 GPa and 2130 to 3800 K, each
    B1 or B8. Bit 16 is set at every B8 point and clear at every B1 point, except one B8 point
    (206.1 GPa, 3270 K), 1.9 GPa below the line and inside its 3.8 GPa pressure error. Guard:
    the rule P > 255 GPa misses all 9 B8 points."""
    P, err, T = np.loadtxt(OZAWA, delimiter=',', skiprows=4, usecols=(0, 1, 2)).T
    b8 = np.loadtxt(OZAWA, delimiter=',', skiprows=4, usecols=3, dtype=str) == 'B8'
    flagged = (iw.sastre27_flags(T, P) & iw.FLAG_FEO_B1) > 0
    wrong = flagged != b8
    assert len(P) == 18 and np.sum(b8) == 9
    assert np.sum(wrong) == 1
    assert np.all(np.abs(P - iw.p_feo_b1_top(T))[wrong] < err[wrong])
    assert not np.any((P > 255.0) & b8)

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7.6, 4.4))
        ink = plt.rcParams['text.color']
        t = np.array([2000.0, 250.878 / 0.0692, 6000.0])  # straight lines and their crossing
        q = np.linspace(150.0, 300.0, 41)
        top = iw.p_feo_b1_top(t)
        ax.plot(t, top, color=ink, lw=1.6, label='top of the B1 field (bit 16)')
        ax.plot(
            [2000.0, 1000.0 + 235.0 / 0.063],
            [128.0, 300.0],
            ls='--',
            lw=1.0,
            label='B1/B8, Ozawa 2010',
        )
        ax.plot(t, 230.0 - 0.0062 * (t - 3690.0), ls=':', lw=1.2, label='B1/B2, Ozawa 2011')
        ax.plot(iw.t_melt_fe(q), q, ls='-.', lw=1.0, label='iron melting, Anzellini 2013')
        for sel, name, face in ((b8, 'B8', ink), (~b8, 'B1', 'none')):
            ax.errorbar(
                T[sel],
                P[sel],
                yerr=err[sel],
                fmt='o',
                ms=4,
                mfc=face,
                mec=ink,
                ecolor=ink,
                label=f'{name}, Ozawa 2010 Table 1',
            )
        ax.plot([3690.0], [230.0], 'x', ms=7, color=ink, label='triple point, Ozawa 2011')
        ax.set(xlabel='T [K]', ylabel='P [GPa]', xlim=(2000.0, 6000.0), ylim=(150.0, 300.0))
        ax.legend(fontsize='small', loc='upper left', bbox_to_anchor=(1.02, 1.0))
        fig.tight_layout()
        return fig

    legend_clear(figure())
    validation_plot(figure, 'iw_pressure_feo_b1_field')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_iron_melting_curve_matches_anzellini_2013_and_the_paleos_table(validation_plot):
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
        P_tab, T_tab = d['tmelt_P'], d['tmelt_T']

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.0))
        P = np.geomspace(60.0, 1.0e4, 60)
        ax.plot(P, iw.t_melt_fe(P), label='Anzellini et al. 2013, Eq. 2 and 3')
        ax.plot(P_tab[::10], T_tab[::10], 'o', mfc='none', label='PALEOS T_melt_Fe (packaged)')
        ax.plot(
            330.0,
            6230.0,
            'x',
            color=plt.rcParams['text.color'],
            ms=10,
            label='6230 K at 330 GPa (paper)',
        )
        ax.axvspan(50.0, 205.0, alpha=0.12, label='range of the experiments')
        ax.set(xscale='log', yscale='log', xlabel='P [GPa]', ylabel='T_melt [K]')
        ax.legend(fontsize='small', loc='upper left')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'iw_pressure_iron_melting')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_hirschmann_slope_equals_the_komabayashi_solid_volume_term_below_3000_k(
    validation_plot,
):
    """Hirschmann (2021, p.78) builds the fit on the Komabayashi (2014) Fe and FeO volumes, so
    at 75-100 GPa and 1500-3000 K its pressure slope equals 2 (V_FeO - V_hcp) / (R T ln10)
    within 1 %; the same with liquid volumes misses by more than 3 % (the frame guard)."""
    of = OxygenFugacity('hirschmann')
    ratios = {}
    for T, guard in ((1500.0, False), (2000.0, False), (3000.0, True)):
        for P in (75.0, 90.0, 100.0):
            fit = (
                float(of.hirschmann(T, (P + 0.01) * 1e4))
                - float(of.hirschmann(T, (P - 0.01) * 1e4))
            ) / 0.02
            k = 2.0e3 / (iw.R_gas * T * np.log(10.0))
            solid = k * (iw.feo_volume(P, T, 'solid') - iw.k14_volume(P, T, HCP_K14))
            liquid = k * (iw.feo_volume(P, T, 'liquid') - iw.k14_volume(P, T, LIQ_FE_K14))
            assert fit == pytest.approx(float(solid), rel=0.01)
            ratios.setdefault(T, []).append((P, fit / float(solid), fit / float(liquid)))
            if guard:  # 3000 K: liquids and solids differ most in the fit range
                assert abs(liquid / fit - 1.0) > 0.03

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.0))
        ax.axhspan(0.99, 1.01, alpha=0.15, label='tolerance, 1 %')
        for T, rows in ratios.items():
            P, r_s, r_l = np.array(rows).T
            (line,) = ax.plot(P, r_s, 'o-', label=f'solid volumes, {T:.0f} K')
            ax.plot(
                P,
                r_l,
                's:',
                color=line.get_color(),
                mfc='none',
                label=f'liquid volumes, {T:.0f} K',
            )
        ax.set(xlabel='P [GPa]', ylabel='H21 slope / volume term', ylim=(0.9, 1.04))
        ax.legend(fontsize='small', loc='upper left', bbox_to_anchor=(1.02, 1.0))
        fig.tight_layout()
        return fig

    validation_plot(figure, 'iw_pressure_h21_slope_vs_k14')


def _v_liquid_fe_xie2025(P, T):
    """Liquid Fe volume [cm3/mol] of Xie et al. (2025, Geosci. Front. 16, 101847) Eq. 1-5 with
    their Table 1 at 0 wt% O: Murnaghan at T0 = 6000 K plus the Mie-Grueneisen thermal
    pressure."""
    K0, Kp, e0, g, gam0, b, T0 = 119.63, 3.50, 4.63e-5, 1.24, 1.83, 0.35, 6000.0
    V0 = 13.94e-24 * 6.02214076e23  # 13.94 A^3/atom in cm3/mol

    def pressure(V):
        x = V / V0
        eth = lambda t: 3 * iw.R_gas * (t + e0 * x**g * t * t)  # noqa: E731
        return K0 / Kp * (x**-Kp - 1.0) + gam0 * x**b / (V * 1e-6) * (eth(T) - eth(T0)) * 1e-9

    return brentq(lambda V: pressure(V) - P, 0.3 * V0, 1.2 * V0)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_paleos_iron_against_komabayashi_smith_and_xie(validation_plot):
    """Cross-code check of the Fe volume: the packaged PALEOS hcp volume is within 3 % of the
    Komabayashi (2014) hcp volume from 70 to 350 GPa at 1500-3000 K (the two EOS the anchor
    joins), and within 4 % of the Smith et al. (2018, p.453) ramp-compression isentrope
    (Vinet, rho0 8.43 g/cm3, K0 177.7 GPa, K' 5.64) at 2000 K from 300 to 1400 GPa. The PALEOS
    liquid is within 4 % of Xie et al. (2025) liquid Fe at 136-330 GPa and 4000-6000 K (their
    largest stated deviation from experiment is 3.67 %, p.3)."""
    for T in (1500.0, 3000.0):
        P = np.linspace(70.0, 350.0, 8)
        np.testing.assert_allclose(
            iw.fe_volume(P, T, 'solid'), iw.k14_volume(P, T, HCP_K14), rtol=0.03
        )
    rho = np.linspace(11.0, 21.0, 200)
    X = (8.43 / rho) ** (1 / 3)
    P_s = 3 * 177.7 * X**-2 * (1 - X) * np.exp((1.5 * 5.64 - 1.5) * (1 - X))
    m = (P_s > 300.0) & (P_s < 1400.0)
    np.testing.assert_allclose(iw.fe_volume(P_s[m], 2000.0, 'solid'), M_FE / rho[m], rtol=0.04)
    assert np.all(
        iw.fe_volume(P_s[m], 2000.0, 'liquid') > iw.fe_volume(P_s[m], 2000.0, 'solid')
    )
    P_x = np.array([136.0, 200.0, 260.0, 330.0])
    xie = {T: np.array([_v_liquid_fe_xie2025(p, T) for p in P_x]) for T in (4000.0, 6000.0)}
    for T, v in xie.items():
        np.testing.assert_allclose(iw.fe_volume(P_x, T, 'liquid'), v, rtol=0.04)
    assert np.all(abs(iw.fe_volume(P_x, 4000.0, 'solid') / xie[4000.0] - 1) < 0.1)

    def figure():
        import matplotlib.pyplot as plt

        fig, (a1, a2) = plt.subplots(1, 2, figsize=(9, 3.6))
        P = np.geomspace(70.0, 1400.0, 30)
        a1.plot(P, iw.fe_volume(P, 2000.0, 'solid'), label='PALEOS')
        k14 = P <= 350.0
        a1.plot(P[k14], iw.k14_volume(P[k14], 2000.0, HCP_K14), ls='--', label='K14')
        a1.plot(P_s[m][::6], M_FE / rho[m][::6], ls=':', label='Smith 2018')
        a1.set(xscale='log', xlabel='P [GPa]', ylabel='V [cm3/mol]', title='hcp Fe, 2000 K')
        for T, v in xie.items():
            (line,) = a2.plot(P_x, iw.fe_volume(P_x, T, 'liquid'), label=f'PALEOS {T:.0f} K')
            a2.plot(P_x, v, 'o', color=line.get_color(), label=f'Xie 2025 {T:.0f} K')
        a2.set(xlabel='P [GPa]', ylabel='V [cm3/mol]', title='liquid Fe')
        for ax in (a1, a2):
            ax.legend(fontsize='small', loc='upper right')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'iw_pressure_fe_volumes')


@pytest.mark.parametrize(
    'T, P',
    [(np.nan, 100.0), (3000.0, np.inf), (0.0, 1.0), (-5.0, 1.0), (3000.0, -1.0)],
    ids=['nan-T', 'inf-P', 'zero-T', 'negative-T', 'negative-P'],
)
def test_sastre27_rejects_invalid_inputs(T, P):
    """Non-finite input, T <= 0 and P < 0 raise ValueError; a cold point below the anchor
    stays valid."""
    with pytest.raises(ValueError, match='sastre27'):
        iw.sastre27(T, P)
    assert np.isfinite(iw.sastre27(200.0, 50.0))


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'T, P',
    [(3000.0, 2.0e4), (200.0, 150.0), (4.0e4, 100.0)],
    ids=['above-table', 'cold-deep', 'hot-deep'],
)
def test_sastre27_computes_and_flags_outside_the_fe_table(T, P):
    """Outside the Fe table (P > 10 TPa, or T outside 300-30000 K above the anchor) the buffer
    is still computed, finite, with the Fe volume of the nearest table edge, and carries
    FLAG_OUTSIDE_TABLE; inside the table the bit is clear."""
    assert np.isfinite(iw.sastre27(T, P))
    assert int(iw.sastre27_flags(T, P)) & iw.FLAG_OUTSIDE_TABLE
    assert not int(iw.sastre27_flags(3000.0, 1.0e3)) & iw.FLAG_OUTSIDE_TABLE
    assert iw.fe_volume(2.0e4, 3000.0, 'solid') == pytest.approx(
        float(iw.fe_volume(iw.P_MAX, 3000.0, 'solid')), rel=1e-12
    )


def test_flags_mark_each_limit():
    """Flag bits: T outside 1000-3000 K (1), P > 136 GPa (2), P > 288 GPa (4), K14 FeO above 350
    GPa or 7000 K where the volume term is used (8), B1 FeO outside its field where the volume
    term uses it (16), P > 4 TPa (32), outside the Fe table (64); none in the calibrated
    range."""
    f = iw.sastre27_flags
    assert int(f(2000.0, 50.0)) == 0
    assert int(f(700.0, 50.0)) == iw.FLAG_T_EXTRAPOLATED  # below the H21 calibration too
    assert int(f(3500.0, 50.0)) == iw.FLAG_T_EXTRAPOLATED
    assert int(f(2500.0, 200.0)) == iw.FLAG_MELT_SIDE | iw.FLAG_FEO_B1  # B8 above 159.5 GPa
    assert int(f(2500.0, 140.0)) == iw.FLAG_MELT_SIDE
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


@pytest.mark.physics_invariant
def test_blends_move_sastre27_little_and_the_held_boundary_step_grows_with_t(validation_plot):
    """The blends are a smoothing choice: at the reference points (4000-10000 K, 136-1230 GPa)
    they change log10 fO2 by less than 0.3 but not by zero. The step of `hirschmann` at its held
    fcc/hcp boundary (75.07 GPa above 4300 K), which the hot anchor at 66.509 GPa avoids, is a
    drop that grows with T (bound: below -0.1 at 5000 K, below -2 at 8000 K)."""
    pts = [
        (4000.0, 136.0),
        (5000.0, 136.0),
        (6500.0, 500.0),
        (8428.0, 1230.0),
        (10000.0, 1230.0),
    ]
    raw = dict(dp_anchor=0.0, dt_melt=0.0, t_blend=(3000.0, 3000.0), dp_fcc_hcp=0.0)
    change = np.array(
        [float(iw.sastre27(t, p)) - float(iw._evaluate(t, p, **raw)) for t, p in pts]
    )
    assert np.all(abs(change) < 0.3)
    assert np.all(abs(change) > 1e-4)
    of = OxygenFugacity('hirschmann')
    steps = [
        float(of.hirschmann(t, 75.08e4)) - float(of.hirschmann(t, 75.06e4))
        for t in (5000.0, 6500.0, 8000.0)
    ]
    assert steps[0] < -0.1 and steps[2] < -2.0
    assert steps[0] > steps[1] > steps[2]

    def profiles():
        import matplotlib.pyplot as plt
        from matplotlib.lines import Line2D

        fig, (ax, dx) = plt.subplots(1, 2, figsize=(10, 4.2))
        ink = plt.rcParams['text.color']
        P = np.geomspace(50.0, 1500.0, 28)
        for T in (3000.0, 5000.0, 8428.0):
            y, y0 = iw.sastre27(T, P), iw._evaluate(T, P, **raw)
            (line,) = ax.plot(P, y, label=f'{T:.0f} K')
            c = line.get_color()
            ax.plot(P, y0, ls='--', color=c, alpha=0.7)
            h = of.hirschmann(T, P * 1e4)
            ax.plot(P[h > -10.0], h[h > -10.0], ls=':', color=c, alpha=0.5)
            Pd = np.linspace(50.0, 400.0, 40)
            dx.plot(Pd, iw.sastre27(T, Pd) - iw._evaluate(T, Pd, **raw), color=c)
        kinds = (('-', 'sastre27'), ('--', 'no blends'), (':', 'hirschmann'))
        styles = [Line2D([], [], color=ink, alpha=0.6, ls=k, label=t) for k, t in kinds]
        handles = ax.get_legend_handles_labels()[0] + styles
        fig.legend(handles=handles, fontsize='small', loc='upper center', ncol=6, frameon=False)
        ax.set(xscale='log', xlabel='P [GPa]', ylabel='log10 fO2 [bar]', ylim=(-10.0, 50.0))
        dx.set(xlabel='P [GPa]', ylabel='blend effect [dex]')
        fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.9))
        return fig

    def step():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7, 4.2))
        P = np.linspace(50.0, 150.0, 401)
        for T in (3000.0, 4500.0, 5000.0, 6500.0, 8000.0):  # the last 3 are asserted
            ax.plot(P, of.hirschmann(T, P * 1e4), label=f'{T:.0f} K')
        ink = plt.rcParams['text.color']
        ax.axvline(
            iw.P_ANCHOR_HOT, ls=':', color=ink, alpha=0.6, label='hot anchor, 66.509 GPa'
        )
        ax.axvline(
            iw.P_ANCHOR_COLD, ls='--', color=ink, alpha=0.6, label='cold anchor, 100 GPa'
        )
        ax.set(xlabel='P [GPa]', ylabel='hirschmann log10 fO2 [bar]')
        ax.legend(fontsize='small', loc='upper left', bbox_to_anchor=(1.02, 1.0))
        fig.tight_layout()
        return fig

    validation_plot(profiles, 'iw_pressure_sastre27_profiles')
    validation_plot(step, 'iw_pressure_hirschmann_held_boundary_step')


@pytest.mark.parametrize(
    'bit, T, P, axis, sign',
    [
        (1, 3000.0, 50.0, 'T', 1),
        (1, 1000.0, 50.0, 'T', -1),
        (2, 2500.0, 136.0, 'P', 1),
        (4, 2500.0, 288.0, 'P', 1),
        (16, 2000.0, 128.0, 'P', 1),
        (16, 5000.0, 221.878, 'P', 1),
        (16, 1200.0, 100.0, 'P', 1),
        (16, 5556.4722, 250.0, 'T', -1),
        (8, 2500.0, 350.0, 'P', 1),
        (8, 7000.0, 100.0, 'T', 1),
        (8, 8000.0, iw.P_ANCHOR_HOT, 'P', 1),
        (32, 2500.0, 4000.0, 'P', 1),
        (64, 2500.0, 1.0e4, 'P', 1),
        (64, 30000.0, 100.0, 'T', 1),
        (64, 300.0, 150.0, 'T', -1),
    ],
    ids=[
        'T3000',
        'T1000',
        'P136',
        'P288',
        'B1-B8',
        'B1-B2',
        'B1-anchor',
        'B1-melt',
        'K14-P350',
        'K14-T7000',
        'K14-anchor',
        'P4000',
        'table-P',
        'table-Thi',
        'table-Tlo',
    ],
)
def test_each_flag_switches_at_its_documented_limit(bit, T, P, axis, sign):
    """Each bit is clear at its documented limit and 1e-6 relative on the inner side, and set
    1e-6 relative on the outer side (the limits are typed here, not read from the module, except
    the hot anchor, which test_anchor_and_blend_widths_are_the_documented_values pins).
    K14-anchor: bit 8 is clear at the hot anchor pressure itself, where the volume term is not
    used. B1-B8 and B1-B2: the Ozawa et al. (2010, 2011) lines at 2000 and 5000 K; B1-anchor: at
    1200 K the B1/B8 line (77.6 GPa) is below the cold anchor, so bit 16 starts there; B1-melt:
    at 250 GPa the B1 volume has no weight above the iron melting curve plus DT_MELT / 2
    (5556.472 K)."""

    def flag(scale):
        t, p = (T * scale, P) if axis == 'T' else (T, P * scale)
        return int(iw.sastre27_flags(t, p)) & bit

    assert flag(1.0) == 0
    assert flag(1.0 - 1e-6 * sign) == 0
    assert flag(1.0 + 1e-6 * sign) == bit


def test_anchor_and_blend_widths_are_the_documented_values():
    """The hot anchor is Hirschmann (2021) Eq. 18 at 3000 K (66.509 GPa), and the blend widths
    give the sensitivity table of the validation page: at 8428 K and 1230 GPa DP_ANCHOR 5 or 20
    GPa changes log10 fO2 by -0.078 or +0.175, no blends at all by -0.151; at 3100 K and 300 GPa
    a T blend 100 or 400 K wide changes it by +0.0894 or -0.0615; an fcc/hcp blend 2 or 8 GPa
    wide instead of 4 changes it by up to 0.0056 or 0.0081 dex at 1000-3000 K and by up to
    0.0127 or 0.0226 dex at 3000-3400 K (maxima over a T x P grid with points above the anchor
    blend, where the slope match follows the window; the 8 GPa window acts up to 3350 K)."""
    assert iw.P_ANCHOR_HOT == pytest.approx(66.509, abs=5e-4)
    assert iw.P_ANCHOR_COLD == pytest.approx(100.0, abs=1e-12)
    assert (iw.DP_ANCHOR, iw.DT_MELT) == pytest.approx((10.0, 200.0), abs=1e-12)
    assert iw.T_ANCHOR_BLEND == pytest.approx((3000.0, 3200.0), abs=1e-12)
    assert iw.DP_FCC_HCP == pytest.approx(4.0, abs=1e-12)
    base = float(iw.sastre27(8428.0, 1230.0))
    change = [
        float(iw._evaluate(8428.0, 1230.0, **kw)) - base
        for kw in (
            {'dp_anchor': 5.0},
            {'dp_anchor': 20.0},
            {'dp_anchor': 0.0, 'dt_melt': 0.0, 't_blend': (3000.0, 3000.0), 'dp_fcc_hcp': 0.0},
        )
    ]
    assert change == pytest.approx([-0.078, 0.175, -0.151], abs=5e-4)
    base = float(iw.sastre27(3100.0, 300.0))  # the T blend acts only inside 3000-3200 K
    tb = [
        float(iw._evaluate(3100.0, 300.0, t_blend=b)) - base
        for b in ((3000.0, 3100.0), (3000.0, 3400.0))
    ]
    assert tb == pytest.approx([0.0894, -0.0615], abs=5e-5)
    T1 = np.arange(1000.0, 3001.0, 10.0)[:, None]
    P1 = _pb(T1) + np.linspace(-5.0, 5.0, 201)
    T2 = np.arange(3000.0, 3401.0, 5.0)[:, None]
    deep = np.broadcast_to(
        [80.0, 300.0], (T2.size, 2)
    )  # above the anchor blend: 1 offset per T
    P2 = np.concatenate([_pb(T2) + np.linspace(-5.0, 5.0, 101), deep], axis=1)
    for w, top1, top2 in ((2.0, 0.0056, 0.0127), (8.0, 0.0081, 0.0226)):
        d1 = np.abs(iw._evaluate(T1, P1, dp_fcc_hcp=w) - iw.sastre27(T1, P1))
        d2 = np.abs(iw._evaluate(T2, P2, dp_fcc_hcp=w) - iw.sastre27(T2, P2))
        assert (np.max(d1), np.max(d2)) == pytest.approx((top1, top2), abs=1e-4)
    beyond = T2[:, 0] > 3355.0  # the 8 GPa window acts up to 3350 K
    assert not np.any(d2[beyond]) and np.any(d2[(T2[:, 0] > 3340.0) & ~beyond])


def test_melt_blend_is_centred_on_the_iron_melting_curve():
    """The solid-to-liquid blend spans T_m - 100 K to T_m + 100 K: pure solid volumes at the
    lower end, pure liquid at the upper end, and the mean of the two at T_m itself."""
    P = 330.0
    Tm = float(iw.t_melt_fe(P))
    step = lambda T: float(iw.volume_slope(P, T, dt_melt=0.0))  # noqa: E731
    assert float(iw.volume_slope(P, Tm - 100.0)) == pytest.approx(step(Tm - 100.0), rel=1e-9)
    assert float(iw.volume_slope(P, Tm + 100.0)) == pytest.approx(step(Tm + 100.0), rel=1e-9)
    solid, liquid = step(Tm), step(Tm * (1 + 1e-12))
    assert float(iw.volume_slope(P, Tm)) == pytest.approx(0.5 * (solid + liquid), rel=1e-6)
    assert abs(liquid / solid - 1) > 0.01  # the two phases differ, so the checks discriminate


@pytest.mark.parametrize('phase, key', [('solid', 'log10_V_hcp'), ('liquid', 'log10_V_liq')])
def test_fe_volume_reproduces_the_stored_nodes_and_holds_the_edge_outside(phase, key):
    """At the corner and an inner node of the packaged PALEOS table, `fe_volume` returns the
    stored value; outside the table it returns the value of the nearest edge."""
    with np.load(files('calliope') / 'data' / 'paleos_fe_volumes.npz') as d:
        lp, lt, lv = d['log10_P'], d['log10_T'], d[key].astype(float)
    for i, j in ((0, 0), (-1, -1), (-1, 0), (0, -1), (20, 15)):
        got = float(iw.fe_volume(10 ** lp[i], 10 ** lt[j], phase))
        assert got == pytest.approx(10 ** lv[i, j], rel=1e-9)
    edge = float(iw.fe_volume(10 ** lp[-1], 3000.0, phase))
    assert float(iw.fe_volume(2.0e4, 3000.0, phase)) == pytest.approx(edge, rel=1e-12)
    for t_out, t_edge in ((200.0, 10 ** lt[0]), (4.0e4, 10 ** lt[-1])):
        got = float(iw.fe_volume(500.0, t_out, phase))
        assert got == pytest.approx(float(iw.fe_volume(500.0, t_edge, phase)), rel=1e-12)


@pytest.mark.physics_invariant
def test_method_path_is_hirschmann_bit_for_bit_below_the_anchor():
    """`OxygenFugacity.sastre27(T, P_bar)` returns `hirschmann(T, P_bar)` bit for bit below the
    anchor outside the window of the fcc/hcp blend, and the module value inside it. At the 2
    points where a bar to GPa to bar round trip crosses the Eq. 18 boundary the value is
    continuous."""
    h, s = OxygenFugacity('hirschmann'), OxygenFugacity('sastre27')
    rng = np.random.default_rng(7)
    for T, top in ((1500.0, 1.0e6), (2500.0, 1.0e6), (3500.0, iw.P_ANCHOR_HOT * 1e4)):
        Pb = rng.uniform(1.0, top, 4000)
        out = _outside_window(T, Pb * 1e-4)
        assert T > 3000.0 or 0 < np.sum(~out) < len(Pb)  # at 3500 K the window is above
        np.testing.assert_array_equal(s.sastre27(T, Pb)[out], h.hirschmann(T, Pb)[out])
        np.testing.assert_array_equal(s.sastre27(T, Pb)[~out], iw.sastre27(T, Pb * 1e-4)[~out])
    for T, Pb in ((1944.72, 469597.98), (2979.90, 662421.08)):
        y = s.sastre27(T, np.array([Pb * (1 - 1e-12), Pb, Pb * (1 + 1e-12)]))
        assert np.ptp(y) < 1e-9


@pytest.mark.physics_invariant
def test_flags_use_the_anchor_in_use():
    """At T <= 3000 K the anchor is 100 GPa, so a point between 66.509 and 100 GPa is
    `hirschmann` and carries no table, K14 or B1 bit; above 100 GPa it does."""
    cold = iw.FLAG_T_EXTRAPOLATED  # below 1000 K
    assert int(iw.sastre27_flags(200.0, 80.0)) == cold
    assert int(iw.sastre27_flags(250.0, 100.0)) == cold
    assert (
        int(iw.sastre27_flags(200.0, 150.0))
        == cold | iw.FLAG_OUTSIDE_TABLE | iw.FLAG_MELT_SIDE | iw.FLAG_FEO_B1
    )
    assert int(iw.sastre27_flags(3100.0, 80.0)) & iw.FLAG_T_EXTRAPOLATED


def test_class_path_flags_in_bar_and_input_checks():
    """`OxygenFugacity.sastre27_flags(T, P_bar)` is the flag mask in bar; the class path refuses
    a bool, and the module refuses complex input and a `t_blend` that is not 2 values."""
    of = OxygenFugacity('sastre27')
    P_bar = np.array([5.0e5, 1.35e6, 1.5e6, 1.23e7])  # 135 GPa: just below the 136 GPa limit
    np.testing.assert_array_equal(
        of.sastre27_flags(5000.0, P_bar), iw.sastre27_flags(5000.0, P_bar * 1e-4)
    )
    with pytest.raises(TypeError, match='bool'):
        of.sastre27(5000.0, True)
    with pytest.raises(TypeError, match='complex'):
        iw.sastre27(3000.0 + 0j, 100.0)
    for bad in ((3000.0,), (3000.0, 3100.0, 3200.0)):
        with pytest.raises(ValueError, match='t_blend'):
            iw._evaluate(5000.0, 300.0, t_blend=bad)
    with pytest.raises(TypeError, match='bool'):
        of.sastre27_flags(5000.0, True)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('phase', ['solid', 'liquid'])
def test_volume_slope_is_the_closed_form_of_the_code_volumes(phase):
    """volume_slope = 2 (V_FeO - V_Fe) / (R T ln 10) [1/GPa] with the volumes of the code, at an
    off-grid point on each side of the iron melting curve; a factor of 1.1 or 0.5 misses."""
    P = 287.3
    T = float(iw.t_melt_fe(P)) + (-731.0 if phase == 'solid' else 913.0)
    dv = iw.feo_volume(P, T, phase) - iw.fe_volume(P, T, phase)
    ref = float(2.0e3 * dv / (iw.R_gas * T * np.log(10.0)))
    got = float(iw.volume_slope(P, T))
    assert got == pytest.approx(ref, rel=1e-12)
    assert abs(1.1 * ref / got - 1) > 0.05 and abs(0.5 * ref / got - 1) > 0.05


@pytest.mark.physics_invariant
def test_sastre27_values_at_the_documented_points_and_against_adaptive_quadrature():
    """The values that the docs quote (4200 K/100 GPa 11.44, 5000/136 13.78, 6500/330 22.15,
    8428/1230 37.85) are pinned to 1e-9; the segmented Gauss-Legendre integral equals an
    adaptive scipy quad of the same blended slope within 1e-6."""
    pins = {
        (4200.0, 100.0): 11.435801341440717,
        (5000.0, 136.0): 13.776118712192476,
        (6500.0, 330.0): 22.149173127988025,
        (8428.0, 1230.0): 37.846944216090755,
    }
    for (T, P), v in pins.items():
        assert float(iw.sastre27(T, P)) == pytest.approx(v, rel=1e-9)
    h = OxygenFugacity('hirschmann').hirschmann
    for T, P, Pa, coeffs in (
        (5000.0, 136.0, iw.P_ANCHOR_HOT, _H21_FCC_BCC),
        (8428.0, 1230.0, iw.P_ANCHOR_HOT, _H21_FCC_BCC),
        (2500.0, 500.0, 100.0, _H21_HCP),
    ):

        def g(p):
            s = float(iw.smoothstep((p - Pa) / iw.DP_ANCHOR))
            return (1 - s) * float(iw._h21_slope(T, p, coeffs)) + s * float(
                iw.volume_slope(p, T)
            )

        Pm = brentq(lambda p: float(iw.t_melt_fe(p)) - T, 1.0, 1.0e4)
        pts = [x for x in (Pa + iw.DP_ANCHOR, Pm) if Pa < x < P]
        ref = float(h(T, Pa * 1e4)) + quad(g, Pa, P, points=pts, limit=400, epsrel=1e-12)[0]
        assert float(iw.sastre27(T, P)) == pytest.approx(ref, abs=1e-6)


@pytest.mark.physics_invariant
def test_sastre27_keeps_the_fcc_hcp_step_below_1000_k_and_removes_it_above():
    """`hirschmann` steps at its Eq. 18 boundary Pb(T) (above 0.005 dex at each tested T; below
    1000 K the boundary is held at 19.88 GPa and the step grows, 0.19 dex at 800 K). Below 1000
    K `sastre27` keeps that step bit for bit; from 1000 K it blends the 2 sets over
    DP_FCC_HCP = 4 GPa around Pb, so the step is gone, also at 3000-3200 K, where Pb lies above
    the hot anchor."""
    h = OxygenFugacity('hirschmann').hirschmann
    for T in (450.0, 800.0, 999.0, 1000.0, 1500.0, 2500.0, 3000.0, 3050.0, 3100.0, 3150.0):
        Pb = float(_pb(T))
        jump_h = float(h(T, (Pb + 1e-6) * 1e4) - h(T, (Pb - 1e-6) * 1e4))
        jump_s = float(iw.sastre27(T, Pb + 1e-6) - iw.sastre27(T, Pb - 1e-6))
        assert abs(jump_h) > 5e-3
        if T < 1000.0:
            assert jump_s == jump_h
        else:
            assert abs(jump_s) < 1e-5


def _slope_jump(f, x0, d):
    """Slope of f just above x0 minus the slope just below (one-sided, second order, step d)."""
    y = f(np.asarray(x0)[..., None] + d * np.array([-2.0, -1.0, 0.0, 1.0, 2.0]))
    up = (-3 * y[..., 2] + 4 * y[..., 3] - y[..., 4]) / (2 * d)
    down = (3 * y[..., 2] - 4 * y[..., 1] + y[..., 0]) / (2 * d)
    return up - down


def _melt_edge_p(T, side):
    """Pressure [GPa] above the hot anchor where T = T_m(P) + side * DT_MELT / 2."""
    return brentq(lambda p: float(iw.t_melt_fe(p)) + side * iw.DT_MELT / 2 - T, 66.6, 1.0e4)


SASTRE27_REF = Path(__file__).parent / 'data' / 'sastre27_reference_values.json'


@pytest.mark.physics_invariant
def test_the_hot_slope_match_leaves_values_outside_3000_to_3162_k_unchanged():
    """The slope match of the part above the hot anchor acts only where the fcc/hcp window
    covers the anchor (3000 to about 3162 K), and the window shape only within 2 GPa of Pb. At
    19 temperatures outside that band and 17 pressures from 1 GPa to 10 TPa, every value
    outside the window equals the stored value to 1e-11 relative: the Hirschmann slope is a
    central difference with a step of 1e-4 GPa, which turns a 1 ulp change of a set (a numpy
    version, a platform) into about 2e-12, while the blend changes values in the band by up to
    0.0127 dex against no blend."""
    ref = json.loads(SASTRE27_REF.read_text())
    T, P = np.broadcast_arrays(np.array(ref['T_K'])[:, None], np.array(ref['P_GPa'])[None, :])
    out = _outside_window(T, P)
    assert np.sum(out) > 0.9 * out.size
    ref_v = np.array(ref['log10_fO2'])[out]
    np.testing.assert_allclose(iw.sastre27(T, P)[out], ref_v, rtol=1e-11, atol=0)


@pytest.mark.physics_invariant
def test_no_slope_jump_in_p_at_any_blend_edge():
    """At every edge of a blend in P the one-sided P-slopes agree to 1e-6 per GPa, on dense T
    grids: the hot anchor and the top of its blend (3001 to 30000 K), the cold anchor and the
    top of its blend (1000 to 3195 K), both edges of the fcc/hcp window (1000 to 3195 K), and
    both edges of the melting blend (3500 to 20000 K). Instrument check: without the anchor
    blend the same scan sees a kink above 1e-3 per GPa at the hot anchor. Steps: 3e-3 GPa at the
    anchors, 1e-3 GPa at the window edges, 1e-2 GPa at the melting edges; a smaller step
    resolves the about 1e-9 dex quadrature noise of the value, not a slope."""
    Th = np.concatenate([np.arange(3001.0, 3200.0, 2.0), np.geomspace(3200.0, 3.0e4, 20)])
    Tc = np.arange(1000.0, 3200.0, 5.0)
    Tm = np.geomspace(3500.0, 2.0e4, 30)
    cases = [
        (Th, np.full_like(Th, iw.P_ANCHOR_HOT), 3e-3),
        (Th, np.full_like(Th, iw.P_ANCHOR_HOT + iw.DP_ANCHOR), 3e-3),
        (Tc, np.full_like(Tc, iw.P_ANCHOR_COLD), 3e-3),
        (Tc, np.full_like(Tc, iw.P_ANCHOR_COLD + iw.DP_ANCHOR), 3e-3),
        (Tc, _pb(Tc) - 2.0, 1e-3),
        (Tc, _pb(Tc) + 2.0, 1e-3),
        (Tm, np.array([_melt_edge_p(t, -1.0) for t in Tm]), 1e-2),
        (Tm, np.array([_melt_edge_p(t, 1.0) for t in Tm]), 1e-2),
    ]
    no_blend = lambda q: iw._evaluate(Th[:, None], q, dp_anchor=0.0)  # noqa: E731
    bare = _slope_jump(no_blend, cases[0][1], 3e-3)
    assert np.max(np.abs(bare)) > 1e-3
    for T, P, d in cases:
        jump = _slope_jump(lambda q: iw.sastre27(T[:, None], q), P, d)
        assert np.max(np.abs(jump)) < 1e-6, (T[np.argmax(np.abs(jump))], np.max(np.abs(jump)))


@pytest.mark.physics_invariant
def test_no_slope_jump_in_t_at_any_blend_edge():
    """At every edge of a blend in T the one-sided T-slopes agree to 1e-6 per K, on a dense P
    grid above the hot anchor: both edges of the anchor blend (3000 and 3200 K), the temperature
    where the fcc/hcp window leaves the hot anchor (Pb - 2 GPa = 66.509 GPa, near 3162 K, where
    the slope match of the hot part ends), and both edges of the melting blend. Step 0.03 K (a
    smaller step resolves the 1e-9 dex quadrature noise of the value, not a slope). The switch
    of the fcc/hcp blend at 1000 K is a documented step and is left out."""
    x0, x1, x2 = _H21_FCC_HCP
    t_leave = brentq(lambda t: x0 + x1 * t + x2 * t * t - 2.0 - iw.P_ANCHOR_HOT, 3000.0, 3300.0)
    P = np.geomspace(66.6, 2000.0, 40)
    for t in (3000.0, 3200.0, t_leave):
        jump = _slope_jump(lambda q: iw.sastre27(q, P[:, None]), np.full_like(P, t), 0.03)
        assert np.max(np.abs(jump)) < 1e-6, (
            t,
            P[np.argmax(np.abs(jump))],
            np.max(np.abs(jump)),
        )
    Pm = np.geomspace(70.0, 2000.0, 30)
    for side in (-1.0, 1.0):
        T = iw.t_melt_fe(Pm) + side * iw.DT_MELT / 2
        jump = _slope_jump(lambda q: iw.sastre27(q, Pm[:, None]), T, 0.03)
        assert np.max(np.abs(jump)) < 1e-6, (
            side,
            Pm[np.argmax(np.abs(jump))],
            np.max(np.abs(jump)),
        )


@pytest.mark.physics_invariant
def test_the_fcc_hcp_blend_follows_the_held_boundary_and_ends_at_its_window():
    """Above 4300 K the boundary of `hirschmann` is held at 75 GPa, so the blend is too: near
    5600 K, where the unheld Eq. 18 would fall to the hot anchor, values at and below 66.509 GPa
    stay `hirschmann` and the anchor value is unchanged. Just outside the window (2 to 2.3 GPa
    from Pb) the values are `hirschmann` bit for bit."""
    h = OxygenFugacity('hirschmann').hirschmann
    for T in (4300.0, 5600.0, 8000.0):
        P = np.linspace(1e-4, iw.P_ANCHOR_HOT, 400)
        np.testing.assert_array_equal(iw.sastre27(T, P), h(T, P * 1e4))
        assert iw.sastre27(T, 300.0) == iw._evaluate(T, 300.0, dp_fcc_hcp=0.0)
    for T in (1500.0, 2500.0):
        P = _pb(T) + np.concatenate(
            [np.linspace(-2.3, -2.0 - 1e-9, 300), np.linspace(2.0 + 1e-9, 2.3, 300)]
        )
        np.testing.assert_array_equal(iw.sastre27(T, P), h(T, P * 1e4))


@pytest.mark.physics_invariant
def test_the_fcc_hcp_blend_changes_sastre27_by_the_documented_amounts():
    """Against `dp_fcc_hcp=0` (no blend) the blend changes `sastre27` by at most 0.0090 dex at
    1000-2000 K, 0.0093 at 2000-3000 K and 0.0115 at 3000-3200 K (grids of 10 K and 0.01 GPa),
    and only within 2 GPa of Pb(T), except at 3000-3200 K: there the anchor value and the slope
    of the hot part follow the blend, which shifts every value above the anchor blend (76.509
    GPa) by one amount per T, at most 0.0127 dex. At 1000 K the switch is a step in T of at
    most 0.0090 dex, inside the window only."""
    for (lo, hi), top in (
        ((1000, 2000), 0.0090),
        ((2000, 3000), 0.0093),
        ((3000, 3200), 0.0115),
    ):
        T = np.arange(lo, hi + 1, 10.0)[:, None]
        P = _pb(T) + np.linspace(-2.5, 2.5, 501)
        d = np.abs(iw.sastre27(T, P) - iw._evaluate(T, P, dp_fcc_hcp=0.0))
        assert np.max(d) == pytest.approx(top, abs=2e-4)
        if hi <= 3000:
            assert np.max(d[np.abs(P - _pb(T)) >= 2.0]) < 1e-12  # the edge to round-off
    T = np.arange(3000.0, 3201.0, 10.0)[:, None]
    P = np.array([80.0, 100.0, 300.0, 1230.0])
    shift = iw.sastre27(T, P) - iw._evaluate(T, P, dp_fcc_hcp=0.0)
    assert np.max(np.abs(shift - shift[:, :1])) < 1e-12  # one offset per T
    assert np.max(np.abs(shift)) == pytest.approx(0.0127, abs=1e-4)
    P = _pb(1000.0) + np.linspace(-3.0, 3.0, 601)
    step = np.abs(iw.sastre27(1000.0, P) - iw.sastre27(np.nextafter(1000.0, 0.0), P))
    assert np.max(step) == pytest.approx(0.0090, abs=2e-4)
    assert np.max(step[np.abs(P - _pb(1000.0)) >= 2.0]) < 1e-9


def test_iron_melting_curve_at_the_triple_point():
    """At the gamma-epsilon-liquid triple point (98.5 GPa) the curve is its measured 3712 K
    (Anzellini et al. 2013 Eq. 3), not the Eq. 2 value there (about 3713 K)."""
    assert float(iw.t_melt_fe(98.5)) == pytest.approx(3712.0, abs=1e-9)
    assert float(iw.t_melt_fe(98.5 - 1e-9)) == pytest.approx(3713.0, abs=1.0)


def test_packaged_fe_table_is_complete_and_matches_its_provenance():
    """The PALEOS table is finite and positive, spans P_MAX and T_RANGE, and its provenance
    names the grid it holds."""
    with np.load(files('calliope') / 'data' / 'paleos_fe_volumes.npz') as d:
        lp, lt, prov = d['log10_P'], d['log10_T'], str(d['provenance'])
        vols = [10 ** d[k].astype(float) for k in ('log10_V_hcp', 'log10_V_liq')]
    assert all(np.all(np.isfinite(v) & (v > 0)) for v in vols)
    assert 10 ** lp[-1] == pytest.approx(iw.P_MAX, rel=1e-12)
    assert (10 ** lt[0], 10 ** lt[-1]) == pytest.approx(iw.T_RANGE, rel=1e-12)
    assert f'--n-p {lp.size} --n-t {lt.size}' in prov
    assert 'PALEOS' in prov and 'commit' in prov


PALEOS_OFFGRID = Path(__file__).parent / 'data' / 'paleos_fe_offgrid.csv'


def test_packaged_fe_table_matches_paleos_off_its_grid():
    """At 11 points between the grid nodes, where `sastre27` uses the phase (6 hcp below and 5
    liquid above the melting curve, 100 GPa to 8 TPa, 1500 to 29000 K), the spline of the table
    equals PALEOS evaluated directly at the pinned commit within 1e-4 relative."""
    lines = [ln for ln in PALEOS_OFFGRID.read_text().splitlines() if not ln.startswith('#')]
    rows = np.array([ln.split(',') for ln in lines[1:]])
    phase, (P, T, V) = rows[:, 0], rows[:, 1:].astype(float).T
    with np.load(files('calliope') / 'data' / 'paleos_fe_volumes.npz') as d:
        lp, lt = d['log10_P'], d['log10_T']
    assert np.min(np.abs(np.log10(P)[:, None] - lp)) > 1e-3  # off the grid in P and T
    assert np.min(np.abs(np.log10(T)[:, None] - lt)) > 1e-3
    melt = iw.t_melt_fe(P)
    solid = phase == 'solid'
    assert np.all(T[solid] < melt[solid]) and np.all(T[~solid] > melt[~solid])
    for ph in ('solid', 'liquid'):
        m = phase == ph
        np.testing.assert_allclose(iw.fe_volume(P[m], T[m], ph), V[m], rtol=1e-4, atol=0)


def test_a_new_process_warns_once_on_its_first_flagged_value():
    """A fresh import has logged no warning yet, so the first flagged value of a process logs
    one and a second flagged value logs none (the other tests reset the module flag)."""
    code = (
        'import logging, calliope.iw_pressure as iw; '
        "logging.basicConfig(level=logging.WARNING, format='%(message)s'); "
        'assert iw._WARNED is False; iw.sastre27(2500.0, 300.0); iw.sastre27(2500.0, 400.0)'
    )
    env = {**os.environ, 'PYTHONPATH': str(Path(iw.__file__).parents[1])}
    run = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, env=env)
    assert run.returncode == 0, run.stderr
    assert run.stderr.count('sastre27 IW buffer used outside') == 1


def test_smootherstep_is_flat_outside_its_unit_interval():
    """The C2 smoothstep is 0 below 0, 1 above 1 and 0.5 at the middle, with zero slope at
    both ends."""
    x = np.array([-0.5, 0.0, 0.5, 1.0, 1.5])
    np.testing.assert_array_equal(iw.smootherstep(x), [0.0, 0.0, 0.5, 1.0, 1.0])
    d = 1e-6
    assert iw.smootherstep(d) < 1e-15 and 1.0 - iw.smootherstep(1.0 - d) < 1e-15


def test_the_method_path_defaults_to_1_bar():
    """`OxygenFugacity.sastre27(T)` without a pressure is `hirschmann` at 1 bar."""
    of = OxygenFugacity('sastre27')
    assert of.sastre27(2000.0) == of.hirschmann(2000.0, 1.0)
    assert of.sastre27(2000.0) != of.hirschmann(2000.0, 1.1)


@pytest.mark.physics_invariant
def test_solid_feo_would_lower_the_slope_where_the_2_melting_curves_differ():
    """FeO changes to liquid at the iron melting curve. With liquid iron at that temperature,
    solid FeO in place of liquid FeO gives a lower slope: by 7.5 % at 100 GPa, 6.8 % at 136 GPa
    and 4.9 % at 330 GPa (the numbers that the docs quote, to 0.05 %)."""
    lower = []
    for P in (100.0, 136.0, 330.0):
        T = float(iw.t_melt_fe(P))
        v_fe = float(iw.fe_volume(P, T, 'liquid'))
        dv_l, dv_s = (float(iw.feo_volume(P, T, ph)) - v_fe for ph in ('liquid', 'solid'))
        assert dv_s > 0 and dv_l > dv_s
        lower.append(100.0 * (1.0 - dv_s / dv_l))
    assert lower == pytest.approx([7.5, 6.8, 4.9], abs=0.05)


def test_volume_slope_takes_lists_and_scalars_like_arrays():
    """`volume_slope` takes lists and scalars as `t_melt_fe`, `fe_volume` and `feo_volume`
    do."""
    P, T = [300.0, 400.0], [5000.0, 6000.0]
    ref = iw.volume_slope(np.array(P), np.array(T))
    np.testing.assert_array_equal(iw.volume_slope(P, T), ref)
    np.testing.assert_array_equal(
        iw.volume_slope(300.0, T), iw.volume_slope(np.array(300.0), np.array(T))
    )


@pytest.mark.physics_invariant
def test_a_value_does_not_depend_on_the_other_points_of_the_call():
    """The value at one point is the same alone and in an array with deeper points, bit for bit,
    so a profile evaluated whole or in parts gives the same numbers."""
    for T in (5000.0, 2500.0, 3100.0):  # hot anchor, cold anchor, both in the T blend
        alone = float(iw.sastre27(T, 300.0))
        assert float(iw.sastre27(T, np.array([300.0, 9000.0]))[0]) == alone
    lo = iw.P_ANCHOR_HOT + iw.DP_ANCHOR  # 1 ulp around each 0.05 dex edge of the segment ladder
    for e in lo * 10 ** (0.05 * np.arange(1, 40)):
        for p in (np.nextafter(e, 0.0), e, np.nextafter(e, np.inf)):
            if p < 9000.0:
                assert iw.sastre27(5000.0, np.array([p, 9500.0]))[0] == iw.sastre27(5000.0, p)


def test_flags_follow_the_blend_of_the_value():
    """With a custom anchor blend the table bit follows the anchor that the value uses: at 250 K
    and 80 GPa the default blend uses the 100 GPa anchor (no bit 64), a blend over 100-200 K the
    66.509 GPa anchor (bit 64, below the table)."""
    assert not int(iw._flags(250.0, 80.0)) & iw.FLAG_OUTSIDE_TABLE
    assert int(iw._flags(250.0, 80.0, t_blend=(100.0, 200.0))) & iw.FLAG_OUTSIDE_TABLE
    assert int(iw._flags(250.0, 80.0)) == int(iw.sastre27_flags(250.0, 80.0))


def test_sastre27_stays_finite_at_absurd_pressure():
    """At 1e103 GPa `hirschmann` overflows to NaN; the part that a temperature gives zero weight
    must not turn the value into NaN (2500 K: hot anchor unused; 5000 K: cold anchor unused)."""
    with np.errstate(over='ignore', invalid='ignore'):  # hirschmann overflows there
        for T in (2500.0, 5000.0, 3100.0):
            assert np.isfinite(iw.sastre27(T, 1.0e103))
        assert not np.isfinite(OxygenFugacity('hirschmann').hirschmann(2500.0, 1.0e107))


def test_the_warning_uses_the_blend_of_the_value(monkeypatch, caplog):
    """The one warning lists the flags of the anchor the value uses: with a T blend over
    100-200 K a point at 250 K and 80 GPa is above the hot anchor and below the iron table (bit
    64); with the default blend the same point is below the 100 GPa anchor (no bit 64)."""
    for t_blend, has_64 in (((100.0, 200.0), True), (iw.T_ANCHOR_BLEND, False)):
        monkeypatch.setattr(iw, '_WARNED', False)
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger='fwl.calliope.iw_pressure'):
            iw._evaluate(250.0, 80.0, t_blend=t_blend)
        assert len(caplog.records) == 1
        assert ('64' in caplog.records[0].getMessage()) == has_64


@pytest.mark.physics_invariant
def test_the_b1_feo_bias_and_the_rise_that_the_docs_quote():
    """The docs give the B1 FeO bias against the Coppari et al. (2021) data in log10 fO2: a
    linear fit of V_data - V_B1 integrated from 300 to 664 GPa gives 3.537, 1.125 and 0.315 dex
    at 2000, 4000 and 6000 K (quoted as 0.3 to 3.5 dex), against a rise of `sastre27` over the
    same range of 36.3, 18.4 and 12.4 dex at 2000, 4000 and 6000 K."""
    P, _, _, rho, _ = np.loadtxt(COPPARI, delimiter=',', skiprows=4).T
    V, q = M_FEO / rho, np.linspace(300.0, 664.0, 400)
    est = []
    for T in (2000.0, 4000.0, 6000.0):
        dv = np.polyval(np.polyfit(P, V - iw.feo_volume(P, T, 'solid'), 1), q)
        est.append(trapezoid(2e3 * dv / (iw.R_gas * T * np.log(10.0)), q))
    assert est == pytest.approx([3.537, 1.125, 0.315], abs=1e-3)
    rise = [
        float(iw.sastre27(T, 664.0) - iw.sastre27(T, 300.0)) for T in (2000.0, 4000.0, 6000.0)
    ]
    assert rise == pytest.approx([36.3, 18.4, 12.4], abs=0.05)


@pytest.mark.physics_invariant
def test_the_anchor_blend_leaves_values_below_the_hot_anchor_alone():
    """In the 3000-3200 K blend, values at or below the hot anchor and outside the fcc/hcp
    window are `hirschmann` bit for bit (the blend (1 - w) h + w h of 2 equal parts can differ
    from h by 1 ulp), and the method path
    above the anchor equals the GPa function to round-off."""
    T = np.linspace(3001.0, 3199.0, 60)[:, None]
    P = np.linspace(1.0, iw.P_ANCHOR_HOT, 40)[None, :]
    T, P = np.broadcast_arrays(T, P)
    out = _outside_window(T, P)
    hirsch = OxygenFugacity('hirschmann').hirschmann(T, P * 1e4)
    np.testing.assert_array_equal(iw.sastre27(T, P)[out], hirsch[out])
    of = OxygenFugacity('sastre27')
    for t, p in ((3100.0, 300.0), (5000.0, 136.0), (8428.0, 1230.0)):
        assert of.sastre27(t, p * 1e4) == pytest.approx(float(iw.sastre27(t, p)), rel=1e-12)
