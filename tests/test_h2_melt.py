"""Tests for `src/calliope/h2_melt.py`: the H2 content of silicate melt under a gas with H2.

- Derivation: the activities are the derivatives of the published Gibbs energy, and the
  largest activity below the critical temperature is that of 2 phases on a common tangent.
- Reference pins: 15 basalt measurements, 4 simulated phase pairs, 2 critical temperatures.
- Limits: Henry's law at low pressure, continuity at 2 GPa and at the critical temperature.
- Where gas and melt are 1 fluid: against 14 simulations, and once true it stays true as the
  pressure rises.
- Bounds and monotonicity over the whole input space, and the error contract.
- The root against a separate search with scipy, to 1e-6 in the fraction and in the mass, also
  beside the critical point and beside the end of the continuation, where x reaches 1.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq, fsolve

from calliope import h2_melt as h2
from calliope.constants import R_gas

hypothesis = pytest.importorskip('hypothesis')
from hypothesis import example, given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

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
# The same table, all 14 runs: P [GPa], its error, T [K], fluids at the end of the run
RUNS = (
    (2.05, 0.04, 3000, 2),
    (1.65, 0.24, 3500, 2),
    (1.89, 0.22, 4000, 1),
    (1.79, 0.12, 5000, 1),
    (1.48, 0.07, 6000, 1),
    (1.41, 0.03, 8000, 1),
    (5.14, 0.10, 3000, 2),
    (4.71, 0.05, 3500, 1),
    (4.06, 0.05, 4000, 1),
    (3.95, 0.05, 5000, 1),
    (9.58, 0.10, 2500, 2),
    (10.42, 0.06, 3000, 1),
    (9.29, 0.14, 4000, 1),
    (7.85, 0.28, 6000, 1),
)


def _gibbs(x, lam, w=None):
    """Gibbs energy of mixing over R T per mole, Eq. 8 of Gilmore & Stixrude (2026).

    ``w`` is 1 - x, given where the difference would lose digits.
    """
    w = 1.0 - x if w is None else w
    return lam * (h2.A * w + h2.B * x) * x * w + x * math.log(x) + w * math.log(w)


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

    def phase(logit):
        """x, 1 - x, Gibbs energy and its slope."""
        v, w = 1.0 / (1.0 + math.exp(-logit)), 1.0 / (1.0 + math.exp(logit))
        slope = logit + lam * (h2.A * w * (w - 2.0 * v) + h2.B * v * (2.0 * w - v))
        return v, w, _gibbs(v, lam, w), slope

    def tangent(state):
        (_, w_a, g_a, slope_a), (_, w_b, g_b, slope_b) = map(phase, state)
        return slope_a - slope_b, g_b - g_a - slope_a * (w_a - w_b)

    ends = x[hull][k : k + 2]
    state, info, *_ = fsolve(tangent, np.log(ends / (1.0 - ends)), xtol=1e-13, full_output=True)
    assert np.abs(info['fvec']).max() < 1e-11, (lam, info['fvec'])
    x_melt, x_fluid = (phase(logit)[0] for logit in state)
    assert x_melt < h2.X_CRIT < x_fluid
    return x_melt, x_fluid


def _ln_activity(x, lam):
    """ln activity of H2 in the melt: ln x plus the derivative of the excess energy."""
    return math.log(x) + lam * (1.0 - x) ** 2 * (h2.A + 2.0 * (h2.B - h2.A) * x)


def _activity_slope(x, lam):
    """d ln(activity) / dx = (1 - x) d2G/dx2 (Gibbs-Duhem)."""
    curvature = lam * (h2.A * (6.0 * x - 4.0) + h2.B * (2.0 - 6.0 * x))
    return 1.0 / x + (1.0 - x) * curvature


def _least_slope(lam):
    """x of the smallest ``_activity_slope``, the root of its derivative or the end x = 1."""

    def bend(x):
        curvature = lam * (h2.A * (6.0 * x - 4.0) + h2.B * (2.0 - 6.0 * x))
        return -1.0 / x**2 - curvature - (1.0 - x) * 6.0 * lam * (h2.B - h2.A)

    return 1.0 if bend(1.0) <= 0.0 else brentq(bend, 0.3, 1.0, xtol=1e-15)


def _reference_fraction(p_h2, p_total, temp):
    """The mole fraction from the equations of the docs page with scipy root searches."""
    lam = h2.interaction(p_total, temp)
    ln_max, top = 0.0, 1.0
    if lam > h2.LAM_CRIT:
        x_melt = _common_tangent(lam)[0]
        ln_max = _ln_activity(x_melt, lam)
        top = brentq(_activity_slope, x_melt, h2.X_CRIT, args=(lam,), xtol=1e-14)
    elif lam > 0:
        ln_max = _ln_activity(_least_slope(lam), lam)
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
    """Paper, P [bar], T [K], p_H2 [bar] and H2 content of the 15 basalt runs.

    The papers give the content per mass of glass with its H2O and H2, the law per mass of dry
    melt [ppmw]; the conversion raises it by 0.6 to 3.3 %.
    """
    with BASALT.open() as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith('#')))
    points = []
    for r in rows:
        p, t = float(r['P_GPa']) * 1e4, float(r['T_C']) + 273.15
        if r['f_H2_bar']:
            p_h2 = float(r['f_H2_bar']) / math.exp(h2._ln_phi(p, t))
        else:
            p_h2 = float(r['x_H2_fluid']) * p
        h2_wet = float(r['H2_ppmw']) * EXTINCTION[r['source']]
        dry_share = 1.0 - float(r['H2O_wt']) / 100.0 - 1e-6 * h2_wet
        points.append((r['source'], p, t, p_h2, h2_wet / dry_share))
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
    'ratio', [1.0001234, 1.00075, 1.02, 1.3, 2.5, 6.0, 9.5], ids='lam_{}_critical'.format
)
def test_largest_activity_is_that_of_the_common_tangent(ratio):
    """Below the critical temperature the largest activity is that of 2 coexisting phases."""
    lam = ratio * h2.LAM_CRIT
    x_melt, x_fluid = _common_tangent(lam)
    code = h2.ln_activity_max(lam)
    assert code == pytest.approx(_ln_activity(x_melt, lam), abs=1e-9)
    assert code == pytest.approx(_ln_activity(x_fluid, lam), abs=1e-9)


@pytest.mark.physics_invariant
def test_largest_activity_reaches_one_where_the_least_slope_is_at_pure_h2():
    """The continuation ends at lam = 1 / (2 (2 B - A)): exactly 1 below it, less above it."""
    end = 0.5 / (2.0 * h2.B - h2.A)
    assert end / h2.LAM_CRIT == pytest.approx(0.1266, abs=1e-3)
    assert [h2.ln_activity_max(k * end) for k in (1e-6, 0.5, 1.0 - 1e-9)] == [0.0] * 3
    for k in (1.0 + 1e-3, 1.01, 2.0, 7.0):
        reference = _ln_activity(_least_slope(k * end), k * end)
        assert h2.ln_activity_max(k * end) == pytest.approx(reference, rel=1e-6)
        assert reference < 0.0


@pytest.mark.parametrize(
    'failure', ['stops_at_its_start', 'equal_phases', 'last_pair_collapsed', 'last_pair_off']
)
def test_a_coexistence_line_that_did_not_converge_is_refused(failure, monkeypatch, request):
    """A root search that stops early, or finds 2 equal phases, raises and is not kept.

    The collapsed pair lies 1e-11 to each side of the critical fraction: it solves the 2
    equations to rounding, but both fluids are unstable there. The pair that is off has both
    fractions 9e-6 too high: it is stable and solves the equations to 9e-10.
    """
    equal = np.log([0.6, 0.4])  # the same fluid twice solves the 2 equations
    collapsed = np.log([h2.X_CRIT - 1e-11, 1.0 - h2.X_CRIT - 1e-11])

    def failed(equations, start, args, **options):
        if failure.startswith('last_pair'):
            pair = fsolve(equations, start, args=args, **options)
            if args[0] > 1.0005 * h2.LAM_CRIT:
                return pair
            off = pair + [9.22e-6 / math.exp(pair[0]), -8.82e-6 / math.exp(pair[1])]
            return collapsed if failure == 'last_pair_collapsed' else off
        return start if failure == 'stops_at_its_start' else equal

    lam = 2.0 * h2.LAM_CRIT
    good = h2.ln_activity_max(lam)
    h2._coexistence_line.cache_clear()
    request.addfinalizer(h2._coexistence_line.cache_clear)
    with monkeypatch.context() as patch:
        patch.setattr(h2, 'fsolve', failed)
        with pytest.raises(RuntimeError, match='coexistence'):
            h2.ln_activity_max(lam)
    assert h2.ln_activity_max(lam) == good < 0.0


@pytest.mark.physics_invariant
def test_largest_activity_joins_at_the_critical_point_and_ends_at_one():
    """It is continuous with 1 slope at LAM_CRIT, stays in (0, 1], and is 1 at both ends."""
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
    rng, one_fluid = np.random.default_rng(5), 0
    for _ in range(200):
        p_total, temp = 10 ** rng.uniform(0, 5.3), rng.uniform(1500, 5000)
        p_h2 = p_total * rng.uniform(1e-3, 1) ** 2
        one_fluid += temp > h2.critical_temperature(p_total)
        code = h2.h2_mole_fraction(p_h2, p_total, temp)
        reference = _reference_fraction(p_h2, p_total, temp)
        assert code == pytest.approx(reference, rel=1e-6, abs=0), (p_h2, p_total, temp)
    assert 50 < one_fluid < 150  # the draws cover both sides of the critical temperature


@pytest.mark.physics_invariant
@pytest.mark.parametrize('p', [2.0e4, 2.1e4, 1.0e5], ids='{:.3g}_bar'.format)
def test_mass_beside_the_critical_point_and_beside_the_end_of_the_continuation(p):
    """The dissolved mass, x/(1 - x), equals the separate search where x is steepest.

    The temperatures lie just below the critical one and on both sides of the one where the
    largest activity reaches 1, about 0.127 LAM_CRIT.
    """
    end = 0.5 / (2.0 * h2.B - h2.A)
    at_end = (1.0 + p / h2.PI) / (1.0 / h2.TAU + end * R_gas)
    critical = h2.critical_temperature(p)
    for temp in (critical - 5.0, critical - 0.41, at_end - 1.0, at_end - 0.01, at_end + 0.01):
        for share in (0.9, 0.999, 0.9999):
            x = _reference_fraction(share * p, p, temp)
            assert h2.h2_mole_fraction(share * p, p, temp) == pytest.approx(x, rel=1e-8)
            ppmw = 1e6 * h2.MASS_RATIO * x / (1.0 - x)
            assert h2.h2_ppmw(share * p, p, temp) == pytest.approx(ppmw, rel=1e-6)
        pure = _reference_fraction(p, p, temp)
        assert h2.h2_mole_fraction(p, p, temp) == pytest.approx(pure, rel=1e-6)
    # 99.9 % H2 at the end of the continuation: an activity 1e-4 too low loses 12 % of the mass
    assert h2.h2_ppmw(0.999 * p, p, at_end + 0.01) == pytest.approx(4.0102e7, rel=1e-3)


@pytest.mark.physics_invariant
def test_miscible_starts_above_the_critical_temperature_for_any_h2_from_2_gpa_up():
    """At T_C the flag is still False, 1 rounding step above it True; without H2 it is False."""
    for p in (2.0e4, 2.1e4, 3.0e4, 4.0e4, 5.0e4, 7.0e4, 1.0e5, 3.0e5):
        t = h2.critical_temperature(p)
        for x in (1e-6, 0.5, 1.0):
            assert not h2.is_miscible(p, math.nextafter(t, 0.0), x)
            assert not h2.is_miscible(p, t, x)
            assert h2.is_miscible(p, math.nextafter(t, math.inf), x)
        assert not h2.is_miscible(p, t + 500.0, 0.0)


@pytest.mark.physics_invariant
def test_below_2_gpa_miscible_needs_more_h2_than_the_critical_fraction():
    """Below 2 GPa the melt must hold more H2 than ``X_CRIT``, and be above T_C.

    A magma ocean at 4000 K under 1 bar of H2 has a surface, although the law has no gap there.
    """
    below, t = math.nextafter(2.0e4, 0.0), h2.critical_temperature(2.0e4)
    for p in (1.0, 1.5e4, below):
        assert not h2.is_miscible(p, 4000.0, h2.X_CRIT)
        assert h2.is_miscible(p, 4000.0, math.nextafter(h2.X_CRIT, 1.0))
        assert not h2.is_miscible(p, t, 1.0)
    for p in (1.0, 1948.0):
        assert not h2.is_miscible(p, 4000.0, h2.h2_mole_fraction(p, p, 4000.0))


@pytest.mark.physics_invariant
@settings(max_examples=300, deadline=None, derandomize=True)
@given(
    log_p=st.floats(0.0, 6.0),
    rise=st.floats(0.0, 2.0),
    share=st.floats(0.0, 1.0),
    temp=st.floats(1000.0, 8000.0),
)
@example(log_p=math.log10(1.6e4), rise=0.1, share=1.0, temp=4000.0)
@example(log_p=math.log10(1.99e4), rise=0.01, share=1.0, temp=3486.0)
def test_gas_and_melt_stay_1_fluid_as_the_pressure_rises(log_p, rise, share, temp):
    """At a fixed H2 share and temperature, 1 fluid stays 1 fluid at a higher pressure.

    1 fluid also needs a melt above T_C, and below 2 GPa the H2 content of the critical point
    under pure H2 or more. The examples start 1.6 GPa above T_C and 1.99 GPa just below it.
    """
    states = []
    for p in (10.0**log_p, 10.0 ** (log_p + rise)):
        x = h2.h2_mole_fraction(share * p, p, temp)
        states.append(h2.is_miscible(p, temp, x))
        if states[-1]:
            assert temp > h2.critical_temperature(p) and share > 0.0
            assert p >= 2.0e4 or h2.h2_ppmw(share * p, p, temp) > 101577.0
    assert states[0] <= states[1]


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
    # contents left per mass of wet glass would give 0.983
    assert np.exp(np.log(ratio).mean()) == pytest.approx(1.0, abs=0.005)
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


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'p_h2, p_total, temp, ppmw',
    [
        (1.0, 1.0, 1673.15, 0.05328975793),
        (1.0e4, 1.0e4, 1900.0, 883.6303308),
        (5.0e3, 1.5e4, 2400.0, 1378.348892),
        (2.0e4, 5.0e4, 2300.0, 2438.717632),
        (3.0e4, 1.5e5, 1800.0, 1098.012603),
    ],
)
def test_content_equals_a_40_digit_solution_of_the_equations(p_h2, p_total, temp, ppmw):
    """The content is that of the equations of the docs page with the constants of the papers.

    The values come from an mpmath solution that shares no code or constant with CALLIOPE. A
    change of 2 % in any constant moves a value by far more than the tolerance; the last state
    lies above 10 GPa, where the interaction keeps its value at 10 GPa.
    """
    content = h2.h2_ppmw(p_h2, p_total, temp)
    assert content == pytest.approx(ppmw, rel=1e-6)
    assert h2.h2_ppmw(0.98 * p_h2, p_total, temp) < content


# H2 content over its pressure [ppmw/bar] below 10 bar, T [K]: constant
LOW_PRESSURE = {1673.15: 0.0533, 3000.0: 0.841, 4000.0: 2.019}


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_low_pressure_is_henrys_law(validation_plot):
    """Dilute H2 dissolves in proportion to its pressure, 0.0533 ppmw/bar at 1673 K.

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
    temperature: at the pressure of each pair the melt under pure H2 reaches the simulated x
    within 150 K. The pair at 1.65 GPa tests the extension below 2 GPa, above T_C.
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
        assert h2.is_miscible(p, temp + 100.0, 0.5) and not h2.is_miscible(p, temp - 100.0, 0.5)
    # P/PI with the wrong sign raises the critical temperature with pressure
    assert h2.critical_temperature(1.0e5) < h2.critical_temperature(2.0e4) - 500.0

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 5.2))
        for k, (p, temp, x) in enumerate(SIMULATED):
            # from 2 GPa up the curve ends at the critical point; below, the law goes on
            top = h2.critical_temperature(p) if p >= h2.P_JOIN else 3750.0
            temps = np.append(np.linspace(1500.0, top - 40.0, 24), top - np.arange(30, -1, -10))
            melt = [h2.h2_mole_fraction(p, p, t) for t in temps]
            ax.plot(melt, temps, color=f'C{k}', label=f'{p / 1e4:.2f} GPa')
            ax.errorbar(
                x,
                temp,
                xerr=0.05 if k in (0, 3) else None,
                yerr=150.0,
                fmt='o',
                color=f'C{k}',
                capsize=3,
                label=None if k else 'simulated, test limits',
            )
        for k, (p, temp) in enumerate(published.items()):
            color, first = f'C{3 * k}', None if k else 'critical T, published'
            ax.plot([0.78, 0.98], [temp] * 2, ls=':', color=color, label=first)
        ax.set(xlim=(0, 1), ylim=(1400, 3850), ylabel='temperature [K]')
        ax.set_yticks([1500, 2500, 3500])
        ax.set_xlabel('H$_2$ mole fraction of the melt')
        ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncols=3, fontsize='small')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'h2_melt_phases')


def _one_fluid_under_pure_h2(p, temp):
    """The flag of a melt under pure H2 at ``p`` [bar] and ``temp`` [K]."""
    return h2.is_miscible(p, temp, h2.h2_mole_fraction(p, p, temp))


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_1_fluid_where_the_simulations_end_with_1(validation_plot):
    """Under pure H2 the flag is that of the 14 runs of Gilmore & Stixrude (2026).

    Extended Data Table 1, also with the pressure moved by its error. 4 runs with 1 fluid lie
    below 2 GPa, so a limit at 2 GPa alone misses them. The pair at 1.65 GPa is hotter than
    T_C at 2 GPa, so the temperature alone would wrongly call it 1 fluid.
    """
    for p, error, temp, fluids in RUNS:
        for pressure in (p - error, p, p + error):
            one = _one_fluid_under_pure_h2(1e4 * pressure, temp)
            assert one == (fluids == 1), (pressure, temp)
    assert sum(p < 2.0 and fluids == 1 for p, _, _, fluids in RUNS) == 4
    assert RUNS[1][2] > h2.critical_temperature(1e4 * RUNS[1][0])

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 4.8))

        def start(p):
            """Temperature [K] at which pure H2 at ``p`` [GPa] and the melt become 1 fluid."""
            low, high = 2000.0, 8500.0
            for _ in range(40):
                mid = 0.5 * (low + high)
                low, high = (
                    (low, mid) if _one_fluid_under_pure_h2(1e4 * p, mid) else (mid, high)
                )
            return high

        for low, high, style, label in (
            (1.0, 1.99999, '--', 'code, extension below 2 GPa'),
            (2.0, 12.0, '-', 'code, critical temperature'),
        ):
            pressures = np.geomspace(low, high, 60)
            ax.plot(pressures, [start(p) for p in pressures], style, label=label)
        for fluids, marker, face in ((1, 'o', None), (2, 's', 'none')):
            p, error, temp = zip(*(run[:3] for run in RUNS if run[3] == fluids))
            label = f'simulation ends with {fluids} fluid' + 's' * (fluids - 1)
            ax.errorbar(p, temp, xerr=error, fmt=marker, mfc=face, capsize=3, label=label)
        ax.set(xscale='log', xlim=(0.95, 12.5), ylim=(2000, 8500))
        ax.set_xticks([1, 2, 5, 10], ['1', '2', '5', '10'])
        ax.minorticks_off()
        ax.set(xlabel='pressure of pure H$_2$ [GPa]', ylabel='temperature [K]')
        ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncols=2, fontsize='small')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'h2_melt_one_fluid')


@pytest.mark.physics_invariant
@pytest.mark.parametrize('p', [2.0e4, 5.0e4, 8.1e4, 1.0e5, 3.0e5])
def test_pure_h2_at_the_critical_point_gives_the_critical_fraction(p):
    """Under pure H2 at T_C(P) the melt has the critical fraction, 0.716648302 (55 digits).

    ln(a) has no slope there, so a search on ln(a) stops up to 1e-5 beside it. The content is
    that of the fraction, and it rises through T_C.
    """
    t = h2.critical_temperature(p)
    assert h2.h2_mole_fraction(p, p, t) == pytest.approx(0.716648302, abs=1e-9)
    assert h2.h2_ppmw(p, p, t) == pytest.approx(101577.4845, rel=1e-8)
    below, at, above = (h2.h2_ppmw(p, p, t + step) for step in (-1e-3, 0.0, 1e-3))
    assert below < at < above


@pytest.mark.physics_invariant
def test_critical_fraction_holds_only_for_pure_h2_and_only_at_the_critical_point():
    """Dilute H2 at T_C has less than the critical fraction, and so has pure H2 just below T_C.

    The dilute values are roots of the activity model from Brent's method. Below T_C the
    distance to the critical fraction grows as the square root of T_C - T, so a step 100 times
    larger gives 10 times the distance.
    """
    p = 5.0e4
    t = h2.critical_temperature(p)

    def ln_activity(x):
        return math.log(x) + h2._excess(x, h2.LAM_CRIT)

    a_max = math.exp(ln_activity(h2.X_CRIT))
    for y in (0.01, 0.5, 0.99):
        ln_a = math.log(y / (1.0 + y * (1.0 / a_max - 1.0)))
        root = brentq(lambda x: ln_activity(x) - ln_a, 1e-9, h2.X_CRIT, xtol=1e-15)
        assert root < 0.6
        assert h2.h2_mole_fraction(y * p, p, t) == pytest.approx(root, rel=1e-9)

    near, far = (h2.X_CRIT - h2.h2_mole_fraction(p, p, t - step) for step in (1e-4, 1e-2))
    assert near > 1e-4
    assert far / near == pytest.approx(10.0, rel=0.01)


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
    # H2 replaces the melt far above T_C: x stops 1e-12 below 1, and the mass stays finite
    ratio = 2.0 * 2.016 / (24.305 + 28.086 + 3.0 * 15.999)  # H2 over (MgO + SiO2) / 2
    for state in ((1e5, 1e5, 3500.0), (1e6, 1e6, 9000.0)):
        assert h2.h2_ppmw(*state) == pytest.approx(1e18 * ratio, rel=1e-3)
