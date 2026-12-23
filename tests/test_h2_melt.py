"""Tests for `src/calliope/h2_melt.py`: the H2 content of silicate melt under a gas with H2.

- Derivation: the activities are the derivatives of the published Gibbs energy, and the
  largest activity below the critical temperature is that of 2 phases on a common tangent.
- Reference pins: 15 basalt measurements, 4 simulated phase pairs, 2 critical temperatures.
- Limits: Henry's law at low pressure, continuity at 2 GPa and at the critical temperature.
- Bounds and monotonicity over the whole input space, and the error contract.
- The root against a separate search with scipy, to 1e-6.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq, fsolve, minimize_scalar

from calliope import h2_melt as h2
from calliope.constants import R_gas

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

BASALT = Path(__file__).parent / 'validation' / 'data' / 'h2_basalt_melt.csv'
# Ratio of the extinction coefficients of H2 [L/mol/cm], Chaudhari et al. (2025) p. 7 over
# Hirschmann et al. (2012): the older contents are too high by it
EXTINCTION = {'hirschmann2012': 0.26 / 2.12, 'chaudhari2025': 1.0}
# Gilmore & Stixrude (2026), Extended Data Table 1: P [bar], T [K], x of the H2-poor phase
SIMULATED = (
    (20500, 3000, 0.209),
    (16500, 3500, 0.458),
    (51400, 3000, 0.587),
    (95800, 2500, 0.316),
)


def _gibbs(x, lam):
    """Gibbs energy of mixing over R T per mole, Eq. 8 of Gilmore & Stixrude (2026)."""
    excess = lam * (h2.A * (1.0 - x) + h2.B * x) * x * (1.0 - x)
    return excess + x * math.log(x) + (1.0 - x) * math.log1p(-x)


def _common_tangent(lam):
    """H2 fractions of the 2 phases that share 1 tangent of ``_gibbs``, by scipy."""
    x = np.concatenate([np.geomspace(1e-9, 0.01, 400), np.linspace(0.011, 0.999, 3000)])
    x = np.concatenate([x, 1.0 - np.geomspace(1e-3, 1e-9, 400)])
    g = np.array([_gibbs(v, lam) for v in x])
    hull = [0]
    for i in range(1, x.size):  # lower convex hull; its longest edge spans the gap
        while len(hull) > 1:
            a, b = hull[-2:]
            if (g[b] - g[a]) * (x[i] - x[a]) < (g[i] - g[a]) * (x[b] - x[a]):
                break
            hull.pop()
        hull.append(i)
    k = np.argmax(np.diff(x[hull]))

    def slope(v):
        return math.log(v / (1.0 - v)) + lam * (
            h2.A * (1.0 - v) * (1.0 - 3.0 * v) + h2.B * v * (2.0 - 3.0 * v)
        )

    def tangent(state):
        a, b = 1.0 / (1.0 + np.exp(-state))
        return slope(a) - slope(b), _gibbs(b, lam) - _gibbs(a, lam) - slope(a) * (b - a)

    ends = x[hull][k : k + 2]
    return 1.0 / (1.0 + np.exp(-fsolve(tangent, np.log(ends / (1.0 - ends)), xtol=1e-10)))


def _ln_activity(x, lam):
    """ln activity of H2 in the melt: ln x plus the derivative of the excess energy."""
    return math.log(x) + lam * (1.0 - x) ** 2 * (h2.A + 2.0 * (h2.B - h2.A) * x)


def _activity_slope(x, lam):
    """d ln(activity) / dx = (1 - x) d2G/dx2 (Gibbs-Duhem)."""
    curvature = lam * (h2.A * (6.0 * x - 4.0) + h2.B * (2.0 - 6.0 * x))
    return 1.0 / x + (1.0 - x) * curvature


def _reference_fraction(p_h2, p_total, temp):
    """The mole fraction from the equations of the docs page with scipy root searches."""
    lam = h2.interaction(p_total, temp)
    ln_max, top = 0.0, 1.0
    if lam > h2.LAM_CRIT:
        x_melt = _common_tangent(lam)[0]
        ln_max = _ln_activity(x_melt, lam)
        top = brentq(_activity_slope, x_melt, h2.X_CRIT, args=(lam,), xtol=1e-14)
    elif lam > 0:
        least = minimize_scalar(
            _activity_slope,
            bounds=(0.3, 1.0),
            args=(lam,),
            method='bounded',
            options={'xatol': 1e-10},
        )
        ln_max = _ln_activity(least.x, lam)
    ratio = p_h2 / p_total
    if p_total < h2.P_JOIN:
        volume = h2.V_H2_MELT * (h2.P_JOIN - p_total) * 1e5 / (R_gas * temp)
        ln_phi = h2._ln_phi(p_total, temp) - h2._ln_phi(h2.P_JOIN, temp)
        ratio = p_h2 / h2.P_JOIN * math.exp(ln_phi + volume)
    target = math.log(ratio / (1.0 + ratio * (math.exp(-ln_max) - 1.0)))
    if target >= _ln_activity(top, lam):
        return top
    return math.exp(
        brentq(
            lambda u: _ln_activity(math.exp(u), lam) - target, -200.0, math.log(top), xtol=1e-13
        )
    )


def _basalt_points():
    """Paper, P [bar], T [K], p_H2 [bar] and H2 content [ppmw] of the 15 basalt runs."""
    with BASALT.open() as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith('#')))
    points = []
    for r in rows:
        p, t = float(r['P_GPa']) * 1e4, float(r['T_C']) + 273.15
        if r['f_H2_bar']:
            p_h2 = float(r['f_H2_bar']) / math.exp(h2._ln_phi(p, t))
        else:
            p_h2 = float(r['x_H2_fluid']) * p
        points.append((r['source'], p, t, p_h2, float(r['H2_ppmw']) * EXTINCTION[r['source']]))
    return points


@pytest.mark.physics_invariant
@pytest.mark.parametrize('ratio', [0.2, 0.9, 1.3, 3.0, 8.0], ids='lam_{}_critical'.format)
def test_activities_are_derivatives_of_the_published_gibbs_energy(ratio):
    """Eq. 8 of the paper, derived by n_H2 and by n_silicate, gives both activities."""
    lam, dn = ratio * h2.LAM_CRIT, 1e-6

    def total(n_h2, n_silicate):
        n = n_h2 + n_silicate
        return n * _gibbs(n_h2 / n, lam)

    for x in (0.03, 0.4, 0.93):
        d_h2 = (total(x + dn, 1.0 - x) - total(x - dn, 1.0 - x)) / (2.0 * dn)
        d_silicate = (total(x, 1.0 - x + dn) - total(x, 1.0 - x - dn)) / (2.0 * dn)
        assert math.log(x) + h2._excess(x, lam) == pytest.approx(d_h2, abs=1e-8)
        code = math.log1p(-x) + h2._excess_silicate(x, lam)
        assert code == pytest.approx(d_silicate, abs=1e-8)
        # A and B exchanged moves the H2 activity far outside the tolerance
        exchanged = lam * (1.0 - x) ** 2 * (h2.B + 2.0 * (h2.A - h2.B) * x)
        assert abs(math.log(x) + exchanged - d_h2) > 1e-4


@pytest.mark.physics_invariant
def test_critical_point_is_an_inflection_of_the_activity():
    """At LAM_CRIT and X_CRIT the slope of the activity and its derivative vanish."""
    scale = 1.0 / h2.X_CRIT
    assert abs(_activity_slope(h2.X_CRIT, h2.LAM_CRIT)) < 1e-12 * scale
    around = [_activity_slope(h2.X_CRIT + dx, h2.LAM_CRIT) for dx in (-1e-3, 1e-3)]
    assert 0 < min(around) and max(around) < 1e-4 * scale
    # a larger lam has a gap, a smaller one has none
    assert _activity_slope(h2.X_CRIT, 1.01 * h2.LAM_CRIT) < 0
    assert min(_activity_slope(x, 0.99 * h2.LAM_CRIT) for x in np.linspace(0.01, 1, 500)) > 0


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'ratio', [1.0005, 1.02, 1.3, 2.5, 6.0, 9.5], ids='lam_{}_critical'.format
)
def test_largest_activity_is_that_of_the_common_tangent(ratio):
    """Below the critical temperature the table holds the activity of 2 coexisting phases."""
    lam = ratio * h2.LAM_CRIT
    x_melt, x_fluid = _common_tangent(lam)
    table = h2.ln_activity_max(lam)
    assert table == pytest.approx(_ln_activity(x_melt, lam), abs=1e-7)
    assert table == pytest.approx(_ln_activity(x_fluid, lam), abs=1e-7)
    assert x_melt < h2.X_CRIT < x_fluid


@pytest.mark.physics_invariant
def test_largest_activity_joins_at_the_critical_point_and_ends_at_one():
    """The table is continuous with 1 slope at LAM_CRIT, stays in (0, 1], and is 1 at its ends."""
    step = 1e-4 * h2.LAM_CRIT
    low, mid, high = (h2.ln_activity_max(h2.LAM_CRIT + k * step) for k in (-1, 0, 1))
    assert mid == pytest.approx(_ln_activity(h2.X_CRIT, h2.LAM_CRIT), abs=1e-8)
    assert high - mid == pytest.approx(mid - low, rel=5e-3)
    values = [h2.ln_activity_max(v * h2.LAM_CRIT) for v in np.linspace(-3, 12, 700)]
    assert max(values) <= 0 and min(values) > -0.2
    assert [h2.ln_activity_max(v * h2.LAM_CRIT) for v in (-1, 0, 0.1, 10, 1e3)] == [0.0] * 5


@pytest.mark.physics_invariant
def test_fraction_equals_a_separate_root_search():
    """200 random gases, 1 bar to 20 GPa and 1500-5000 K, against scipy on the equations."""
    rng = np.random.default_rng(5)
    for _ in range(200):
        p_total, temp = 10 ** rng.uniform(0, 5.3), rng.uniform(1500, 5000)
        p_h2 = p_total * rng.uniform(1e-3, 1) ** 2
        code = h2.h2_mole_fraction(p_h2, p_total, temp)
        reference = _reference_fraction(p_h2, p_total, temp)
        assert code == pytest.approx(reference, rel=1e-6, abs=0), (p_h2, p_total, temp)
    # the critical region, where the root is steepest
    code = h2.h2_mole_fraction(2.1e4, 2.1e4, h2.critical_temperature(2.1e4) - 5.0)
    assert code == pytest.approx(
        _reference_fraction(2.1e4, 2.1e4, h2.critical_temperature(2.1e4) - 5.0), rel=1e-6
    )


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_basalt_measurements_scatter_around_the_law(validation_plot):
    """15 basalt runs of Hirschmann et al. (2012) and Chaudhari et al. (2025), 0.5-3 GPa.

    A is fitted to them, so the mean factor is 1 and the scatter is that of the data. The
    older contents carry the extinction coefficient that Chaudhari et al. (2025) measured.
    """
    points = _basalt_points()
    law = np.array([h2.h2_ppmw(p_h2, p, t) for _, p, t, p_h2, _ in points])
    ratio = np.array([c for *_, c in points]) / law
    assert len(points) == 15
    assert np.exp(np.log(ratio).mean()) == pytest.approx(1.0, abs=0.02)
    assert np.log(ratio).std() == pytest.approx(0.294, abs=0.02)
    assert 1 / 1.7 < ratio.min() and ratio.max() < 1.7
    # contents as printed in 2012 are 8 times higher and leave the band
    printed = [c / EXTINCTION[source] for source, *_, c in points]
    assert max(printed / law) > 8.0

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        for source, marker, label in (
            ('hirschmann2012', 'o', 'Hirschmann et al. (2012), corrected'),
            ('chaudhari2025', 's', 'Chaudhari et al. (2025)'),
        ):
            at = [i for i, point in enumerate(points) if point[0] == source]
            ax.plot([points[i][1] / 1e4 for i in at], ratio[at], marker, label=label)
        ax.axhline(1.0, ls='-', color='C2', label='code')
        ax.axhline(1.7, ls=':', color='C3', label='limits of the test')
        ax.axhline(1 / 1.7, ls=':', color='C3')
        ax.set(yscale='log', ylim=(0.4, 2.5), xlabel='pressure [GPa]')
        ax.set_ylabel('measured / code H$_2$ content')
        ax.set_yticks([0.5, 1.0, 2.0], ['0.5', '1', '2'])
        ax.minorticks_off()
        ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncols=2, fontsize='small')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'h2_melt_basalt')


# H2 content over its pressure [ppmw/bar] below 10 bar, T [K]: constant
LOW_PRESSURE = {1673.15: 0.0523, 3000.0: 0.837, 4000.0: 2.018}


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_low_pressure_is_henrys_law(validation_plot):
    """Dilute H2 dissolves in proportion to its pressure, 0.0523 ppmw/bar at 1673 K.

    The constant at 1673 K follows from the basalt runs. At 4000 K a fugacity that counts the
    dissociation of H2 in the reference gas gives 0.47 ppmw/bar.
    """
    for temp in (1400.0, 1673.15, 2500.0, 4000.0, 5000.0):
        constants = [h2.h2_ppmw(p, p, temp) / p for p in np.geomspace(1e-6, 10, 8)]
        assert max(constants) / min(constants) < 1.01
    for temp, constant in LOW_PRESSURE.items():
        assert h2.h2_ppmw(1.0, 1.0, temp) == pytest.approx(constant, rel=0.02)
    assert h2.h2_ppmw(1.0, 1.0, 4000.0) > 4.0 * 0.47

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        temps = np.linspace(1400.0, 5000.0, 37)
        for p, style in ((1.0, '-'), (1e3, '--')):
            constant = [h2.h2_ppmw(p, p, t) / p for t in temps]
            ax.plot(temps, constant, ls=style, label=f'code, {p:g} bar of H$_2$')
        ax.plot(*zip(*LOW_PRESSURE.items()), 's', mfc='none', ms=9, label='pinned values')
        ax.plot([4000.0], [0.47], 'x', ms=8, label='with dissociation')
        ax.set(yscale='log', xlabel='temperature [K]')
        ax.set_ylabel('dissolved H$_2$ / pressure [ppmw/bar]')
        ax.legend()
        fig.tight_layout()
        return fig

    validation_plot(figure, 'h2_melt_low_pressure')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_simulated_phases_lie_on_the_coexistence_curve(validation_plot):
    """4 phase pairs and 2 critical temperatures of Gilmore & Stixrude (2026).

    Extended Data Table 1 and p. 61. The curve is flat near its top, so the first test is on
    temperature: the melt under pure H2 reaches the simulated x within 150 K.
    """
    shifts = []
    for p, temp, x in SIMULATED:

        def miss(t, p=p, x=x):
            return h2.h2_mole_fraction(p, p, t) - x

        shifts.append(brentq(miss, temp - 400.0, temp + 400.0) - temp)
    assert max(abs(s) for s in shifts) < 150.0
    for p, temp, x in (SIMULATED[0], SIMULATED[3]):
        assert h2.h2_mole_fraction(p, p, temp) == pytest.approx(x, abs=0.05)
    published = {2.0e4: 3500.0, 1.0e5: 2600.0}
    for p, temp in published.items():
        assert h2.critical_temperature(p) == pytest.approx(temp, abs=50.0)
        assert h2.is_miscible(p, temp + 100.0) and not h2.is_miscible(p, temp - 100.0)
    # P/PI with the wrong sign raises the critical temperature with pressure
    assert h2.critical_temperature(1.0e5) < h2.critical_temperature(2.0e4) - 500.0

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 5.2))
        for k, (p, marker) in enumerate(((2.0e4, 'o'), (5.0e4, 's'), (1.0e5, '^'))):
            top = h2.critical_temperature(p)
            temps = np.append(np.linspace(1500.0, top - 5.0, 40), top)
            melt = [h2.h2_mole_fraction(p, p, t) for t in temps[:-1]] + [h2.X_CRIT]
            ax.plot(melt, temps, color=f'C{k}', label=f'code, {p / 1e4:g} GPa')
            ax.plot(h2.X_CRIT, top, marker, mfc='none', color=f'C{k}', ms=9)
            near = [q for q in SIMULATED if abs(q[0] / p - 1.0) < 0.2]
            ax.errorbar(
                [q[2] for q in near],
                [q[1] for q in near],
                xerr=0.05,
                fmt=marker,
                color=f'C{k}',
                capsize=3,
                label=None if k else 'simulated pairs',
            )
        for k, (p, temp) in enumerate(published.items()):
            ax.plot(
                [0.78, 0.98],
                [temp] * 2,
                ls=':',
                color=f'C{2 * k}',
                label=None if k else 'published critical T',
            )
        ax.set(xlim=(0, 1), ylim=(1400, 3800), ylabel='temperature [K]')
        ax.set_yticks([1500, 2000, 2500, 3000, 3500])
        ax.set_xlabel('H$_2$ mole fraction of the melt')
        ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncols=2, fontsize='small')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'h2_melt_phases')


@pytest.mark.physics_invariant
def test_no_jump_at_the_critical_temperature_or_at_2_gpa():
    """A relative step of 1e-9 in T or P moves x by less than 1e-5 at every joint of the law.

    Under pure H2 the curve x(T) has a vertical tangent at the critical temperature, as every
    coexistence curve has, so the step there is larger; it goes to 0 with the step in T.
    """

    def moved(y, p, t, step_p=0.0, step_t=0.0):
        ends = [(p * (1 + k * step_p), t * (1 + k * step_t)) for k in (-1, 1)]
        low, high = (h2.h2_mole_fraction(y * p, p, t) for p, t in ends)
        return abs(high - low)

    for p in (2.0e4, 3.0e4, 5.0e4):
        t = h2.critical_temperature(p)
        assert max(moved(y, p, t, step_t=1e-9) for y in (0.1, 0.5, 0.9, 0.999)) < 1e-5
        cusp = [moved(1.0, p, t, step_t=10.0**-k) for k in (5, 7, 9, 11)]
        assert cusp == sorted(cusp, reverse=True) and cusp[-1] < 5e-5
    for t in (1673.15, 3000.0, 3400.0, 3480.0, 3500.0, 3600.0, 4000.0):
        for joint in (h2.P_JOIN, h2.P_END):
            assert max(moved(y, joint, t, step_p=1e-9) for y in (0.1, 0.5, 0.9, 1.0)) < 1e-5
    # The smallest root under pure H2 with no largest activity would jump to 1 near 3360 K.
    x = [h2.h2_mole_fraction(2.0e4, 2.0e4, t) for t in np.arange(3300.0, 3700.0, 1.0)]
    assert np.abs(np.diff(x)).max() < 0.06 and max(x) < 0.8


@pytest.mark.parametrize(
    'state',
    [
        (-1.0, 10.0, 2000.0),
        (1.0, -10.0, 2000.0),
        (1.0, 10.0, 0.0),
        (1.0, 10.0, -5.0),
        (math.nan, 10.0, 2000.0),
        (1.0, math.nan, 2000.0),
        (1.0, 10.0, math.nan),
        (1.0, 10.0, math.inf),
    ],
    ids=['p_neg', 'P_neg', 'T_zero', 'T_neg', 'p_nan', 'P_nan', 'T_nan', 'T_inf'],
)
def test_refuses_a_state_that_is_not_physical(state):
    """A negative pressure, a temperature of 0 K or less, and a NaN raise ValueError."""
    with pytest.raises(ValueError, match='H2 in melt'):
        h2.h2_mole_fraction(*state)
    with pytest.raises(ValueError, match='H2 in melt'):
        h2.h2_ppmw(*state)


@pytest.mark.physics_invariant
def test_limits_of_the_gas():
    """No H2 dissolves nothing; an H2 pressure above the total counts as pure H2."""
    assert h2.h2_ppmw(0.0, 0.0, 2000.0) == 0.0
    assert h2.h2_ppmw(0.0, 1e4, 2000.0) == 0.0
    assert h2.h2_ppmw(1.0, math.inf, 2000.0) == 0.0
    assert h2.h2_ppmw(2e4, 1e4, 2000.0) == h2.h2_ppmw(1e4, 1e4, 2000.0) > 0
    # H2 replaces the melt far above the critical temperature; the mass stays finite
    assert 1e9 < h2.h2_ppmw(1e6, 1e6, 9000.0) < 1e18
