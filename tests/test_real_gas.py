"""Tests for `src/calliope/real_gas.py`: fugacity coefficients and total pressure of a real gas.

- Reference pins: ln phi of 15 gases against their reference equations of state, the water
  volumes of Zhang & Duan (2009), and the H2 fugacity fit of `calliope.h2_melt`.
- Limits: the ideal gas at low pressure, 1 constant volume above the table, H2 molecules only.
- Invariants over the whole input space: d ln f / d ln P = Z > 0, and partial pressures that
  sum to the total pressure and give back their fugacities.
- Error contract: a temperature outside the range, and an isotherm that is not 1 gas phase.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import csv
import math
import warnings
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip('hypothesis')
from hypothesis import given, settings
from hypothesis import strategies as st

from calliope import h2_melt, real_gas
from calliope.constants import R_gas, molar_mass
from calliope.real_gas import GASES, PAIR, fugacity_coefficients, partial_pressures

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

DATA = Path(__file__).parent / 'validation' / 'data'
TEMPS = st.floats(real_gas.T_MIN, real_gas.T_MAX)
PRESSURES = st.floats(-3.0, 6.0).map(lambda x: 10.0**x)  # bar


def _rows(name):
    """Rows of a data file as dictionaries, without its comment lines."""
    with (DATA / name).open() as f:
        return list(csv.DictReader(line for line in f if not line.startswith('#')))


def _reference(gas, temp):
    """P [bar] and ln(f / P) of ``gas`` at ``temp`` [K] from its reference equation."""
    rows = [r for r in _rows('gas_reference_fugacity.csv') if r['gas'] == gas]
    points = [(float(r['P_bar']), float(r['ln_phi'])) for r in rows if float(r['T_K']) == temp]
    assert len(points) > 5, (gas, temp)
    return np.array(points).T


def _model(gas, temp, pressure):
    """ln phi of the code at pressures [bar]."""
    return np.array([math.log(fugacity_coefficients(temp, p)[gas]) for p in pressure])


def _pair(eps, sigma):
    """ln phi of a gas with other pair constants, as a function like ``_model``."""

    def ln_phi(gas, temp, pressure):
        p, y, z, _ = real_gas.zhang_duan(temp, eps, sigma, n=3000)
        return np.interp(np.log(pressure), np.log(p), y)

    return ln_phi


def _ideal(gas, temp, pressure):
    """ln phi of an ideal gas."""
    return 0.0 * pressure


def _no_dissociation(gas, temp, pressure):
    """ln(f / P) of hydrogen when the integral starts at 1 bar of H2, as if no H were there."""
    with np.load(real_gas._DATA) as data:
        i = int(np.argmin(abs(data['ln_T'] - math.log(temp))))
        ln_p, rho = data['ln_P'], np.exp(data['ln_rho_H2'][i])
        t = math.exp(data['ln_T'][i])
    z = np.exp(ln_p) * 2.01588 / (10.0 * R_gas * t * rho)
    ln_phi = np.concatenate([[0.0], np.cumsum(0.5 * (z[1:] + z[:-1] - 2.0) * np.diff(ln_p))])
    return np.interp(np.log(pressure), ln_p, ln_phi)


def _cork_co2(gas, temp, pressure):
    """ln phi of CO2 from the CORK equation of Holland & Powell (1998), 1 kJ/mol units.

    Its a(T) is the one that gives Table 2 of the paper, as the first assertion of
    ``test_the_1998_table_of_co2_gives_this_equation`` shows.
    """
    r, b, a = 8.3144e-3, 3.057, 659.8 + 0.21078 * temp - 6.3976e-4 * temp**2
    out = []
    for p in np.asarray(pressure) / 1e3:  # kbar
        cubic = [1.0, -r * temp / p, a / (p * temp**0.5) - b * b - b * r * temp / p]
        roots = np.roots([*cubic, -a * b / (p * temp**0.5)])
        v = roots[abs(roots.imag) < 1e-9 * abs(roots)].real.max()
        z = p * v / (r * temp)
        ln_phi = z - 1.0 - math.log(z - b * p / (r * temp))
        ln_phi -= a / (b * r * temp**1.5) * math.log(1.0 + b / v)
        x = max(p - 5.0, 0.0)
        virial = (5.40776e-3 - 1.59046e-6 * temp) / 2.0 * x**2
        virial += (-1.78198e-1 + 2.45317e-5 * temp) * 2.0 / 3.0 * x**1.5
        out.append(ln_phi + virial / (r * temp))
    return np.array(out)


# gas, temperatures [K], largest pressure [bar], tolerance in ln f, choice that must miss it
CASES = {
    'co2_h2o': [
        ('CO2', (1200.0, 1600.0, 2000.0), 8.0e3, 0.10, _cork_co2),
        ('H2O', (1200.0, 1600.0, 2000.0), 1.0e4, 0.07, _ideal),
    ],
    'h2_he': [
        ('H2', (1500.0, 2000.0), 2.0e4, 0.15, _ideal),
        ('H2', (3000.0, 4000.0), 2.0e4, 0.15, _no_dissociation),
        ('He', (1500.0, 2000.0), 1.0e4, 0.15, _ideal),
    ],
    'n2_co_ch4': [
        ('N2', (1000.0, 1500.0, 2000.0), 1.0e4, 0.06, _pair(71.4, 3.798)),
        ('N2', (1000.0, 1500.0, 2000.0), 2.0e4, 0.25, _pair(71.4, 3.798)),
        ('CO', (1500.0, 2000.0), 1.0e4, 0.12, _ideal),
        ('CH4', (1500.0, 2000.0), 1.0e4, 0.12, _ideal),
    ],
    'nh3_ne': [
        ('NH3', (1200.0, 1500.0, 2000.0), 1.0e4, 0.20, _pair(558.3, 2.900)),
        ('Ne', (1200.0, 1500.0, 2000.0), 1.0e4, 0.10, _pair(32.8, 2.820)),
    ],
    'ar_kr_xe': [
        ('Ar', (1200.0, 1500.0, 2000.0), 1.0e4, 0.10, _pair(93.3, 3.542)),
        ('Kr', (1200.0, 1500.0, 2000.0), 1.0e4, 0.10, _ideal),
        ('Xe', (1200.0, 1500.0, 2000.0), 1.0e4, 0.10, _ideal),
    ],
    'o2_so2_h2s': [
        ('O2', (1000.0, 1500.0, 2000.0), 8.0e2, 0.08, _ideal),
        ('SO2', (1000.0, 1500.0, 2000.0), 1.0e3, 0.08, _ideal),
        ('H2S', (1000.0, 1500.0, 2000.0), 1.7e3, 0.08, _ideal),
    ],
}


def _largest_miss(gas, temps, top, ln_phi):
    """Largest |ln f - ln f_reference| up to ``top`` [bar]."""
    miss = []
    for temp in temps:
        p, reference = _reference(gas, temp)
        assert p.max() >= top
        miss.append(np.abs(ln_phi(gas, temp, p) - reference)[p <= top].max())
    return max(miss)


def _plot_misses(validation_plot, name, group):
    """Plot ln f - ln f_reference of a group: 1 panel per gas, its tolerance as dashed lines."""
    gases = list(dict.fromkeys(case[0] for case in CASES[group]))

    def figure():
        import matplotlib.pyplot as plt

        height = math.ceil(len(gases) / 2)
        fig, axes = plt.subplots(
            height, 2, figsize=(8.0, 0.6 + 2.6 * height), layout='constrained'
        )
        for ax in axes.flat[len(gases) :]:
            ax.set_axis_off()
        rows = [r for r in _rows('gas_reference_fugacity.csv') if r['gas'] in gases]
        temps = sorted({float(r['T_K']) for r in rows} - {1273.15, 1473.15})
        lines, edge = {}, plt.rcParams['axes.edgecolor']
        for ax, gas in zip(axes.flat, gases):
            cases = [case for case in CASES[group] if case[0] == gas]
            for _, _, top, tolerance, _ in cases:
                for sign in (-1.0, 1.0):
                    ax.plot([10.0, top], [sign * tolerance] * 2, '--', color=edge, lw=1.0)
            for i, temp in enumerate(temps):
                if not any(r['gas'] == gas and float(r['T_K']) == temp for r in rows):
                    continue
                p, reference = _reference(gas, temp)
                miss = _model(gas, temp, p) - reference
                (lines[temp],) = ax.plot(p, miss, color=f'C{i}', label=f'{temp:.0f} K')
            limit = 1.25 * max(np.abs(line.get_ydata()).max() for line in ax.get_lines())
            ax.set(xscale='log', title=gas, ylim=(-limit, limit))
            ax.minorticks_off()
        fig.supxlabel('Pressure [bar]')
        fig.supylabel('ln(f / f of the reference)')
        handles = [lines[t] for t in sorted(lines)]
        fig.legend(handles=handles, loc='outside right upper')
        return fig

    validation_plot(figure, name)


def _plot_difference(validation_plot, name, lines, tolerance, ylabel):
    """Plot ``lines``, a dict of (P [bar], difference, format) by label, between +-tolerance."""

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7.0, 3.8), layout='constrained')
        for label, (pressure, difference, style) in lines.items():
            ax.plot(pressure, difference, style, label=label)
        for sign in (-1.0, 1.0):
            ax.axhline(sign * tolerance, ls='--', lw=1.0, color=plt.rcParams['axes.edgecolor'])
        limit = 1.25 * tolerance
        ax.set(xscale='log', xlabel='Pressure [bar]', ylabel=ylabel, ylim=(-limit, limit))
        ax.minorticks_off()
        fig.legend(loc='outside right upper')
        return fig

    validation_plot(figure, name)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
@pytest.mark.parametrize('group', CASES)
def test_fugacity_matches_the_reference_equation(group, validation_plot):
    """ln f of each gas lies within the tolerance of its case, and a wrong choice does not.

    References: Span & Wagner (1996), Wagner & Pruss (2002), Leachman et al. (2009),
    Ortiz-Vega et al. (2023), Span et al. (2000), Lemmon & Span (2006), Setzmann & Wagner
    (1991), Gao et al. (2016, 2023), Tegeler et al. (1999), Schmidt & Wagner (1985) and, for
    Ne, the equation in CoolProp 8.1.0.
    """
    for gas, temps, top, tolerance, wrong in CASES[group]:
        miss = _largest_miss(gas, temps, top, _model)
        assert miss < tolerance, (gas, temps, top)
        for temp in temps:
            if (wrong, temp) != (_cork_co2, 1200.0):
                assert _largest_miss(gas, (temp,), top, wrong) > tolerance, (gas, temp)
    _plot_misses(validation_plot, f'real_gas_{group}', group)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_co2_matches_the_model_of_dixon_1995(validation_plot):
    """ln f of CO2 at 1473 K lies within 0.10 of Table 5 of Dixon et al. (1995), 0.1-5 kbar.

    Reference: https://doi.org/10.1093/oxfordjournals.petrology.a037267, a modified
    Redlich-Kwong equation. An ideal gas misses its 5 kbar value by 1.15.
    """
    table = {100: 102, 500: 557, 1000: 1240, 2000: 3130, 3000: 5920, 4000: 10000, 5000: 15850}
    p = np.array(list(table), dtype=float)
    reference = np.log(np.array(list(table.values())) / p)
    difference = _model('CO2', 1473.15, p) - reference
    assert np.abs(difference).max() < 0.10
    assert reference[-1] > 1.1
    # f in place of phi, or phi at the pressure in kbar, misses the lowest row by far
    assert abs(_model('CO2', 1473.15, p / 1e3)[-1] - reference[-1]) > 1.0
    lines = {'CO$_2$, 1473 K': (p, difference, 'o')}
    _plot_difference(validation_plot, 'real_gas_co2_dixon', lines, 0.10, 'ln(f / f of Dixon)')


def test_the_1998_table_of_co2_gives_this_equation():
    """``_cork_co2`` gives RT ln f [kJ/mol] of Table 2 of Holland & Powell (1998) at 1000 C.

    Reference: https://doi.org/10.1111/j.1525-1314.1998.00140.x.
    """
    p = np.array([1.0e3, 2.0e3, 4.0e3, 8.0e3])
    ln_f = np.log(p) + _cork_co2('CO2', 1273.15, p)
    np.testing.assert_allclose(
        8.3144e-3 * 1273.15 * ln_f, [76.37, 86.87, 100.44, 119.61], atol=0.02
    )
    # below 1 kbar both equations agree, so the miss at 8 kbar is that of the high pressures
    assert abs(_cork_co2('CO2', 2000.0, [100.0]) - _model('CO2', 2000.0, [100.0]))[0] < 0.02


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_water_volumes_match_the_table_of_the_equation(validation_plot):
    """The code gives the 31 molar volumes of Table 6 of Zhang & Duan (2009) to the printed digit.

    Their equation lies within 1.5 % of the experiments on average, up to 40 kbar.
    """
    rows = _rows('h2o_volumes_zhang2009.csv')
    temp, p, measured, printed = (np.array([float(r[k]) for r in rows]) for k in rows[0])
    volume = []
    for t, bar in zip(temp, 10.0 * p):
        curve_p, _, _, v = real_gas.zhang_duan(t, *PAIR['H2O'], n=4000)
        volume.append(np.interp(math.log(bar), np.log(curve_p), v))
    volume = np.array(volume)
    assert len(rows) == 31
    np.testing.assert_allclose(volume, printed, atol=0.011)
    miss = np.abs(volume / measured - 1.0)
    assert miss.mean() == pytest.approx(0.015, abs=0.002)
    # sigma of CO2 in place of that of H2O changes every volume by a factor of about 2
    assert (PAIR['CO2'][1] / PAIR['H2O'][1]) ** 3 > 2.0

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        ends = [15.0, 26.5]
        ax.plot(ends, ends, color='C1', lw=1.0, label='equal volumes')
        ax.plot(measured, volume, 'o', color='C0', label='31 experiments')
        ax.set(
            xlabel='Measured volume of H2O [cm$^3$/mol]',
            ylabel='Volume in CALLIOPE [cm$^3$/mol]',
        )
        ax.legend(loc='upper left')
        return fig

    validation_plot(figure, 'real_gas_h2o_volume')


# eps/k [K] and sigma [1e-10 m] of S2 with a wrong size or a wrong energy
S2_OTHER = {'Svehla (1962)': (847.0, 4.519), 'boiling point': (847.0, 3.9)}
S2_CRITICAL = 1313.0, 158.0, 182.1  # T [K], V [cm3/mol], P [bar] (179.7 atm)


def _critical_point(eps, sigma):
    """T [K], V [cm3/mol] and P [bar] where the isotherm first rises without a maximum."""
    low, high = 1.0 * eps, 1.6 * eps
    while high - low > 1.0e-3:
        temp = 0.5 * (low + high)
        gas_only = real_gas.zhang_duan(temp, eps, sigma, n=8000)[0][-1] > 1.0e4
        low, high = (low, temp) if gas_only else (temp, high)
    pressure, _, _, volume = real_gas.zhang_duan(high, eps, sigma, n=8000)
    flat = int(np.argmin(np.diff(np.log(pressure[volume > 0.3 * sigma**3]))))
    return high, volume[flat], pressure[flat]


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_the_constants_of_s2_give_the_critical_point_of_sulfur(validation_plot):
    """The equation has the critical point of S2 within 3 % in T, 1 % in V and 5 % in P.

    Reference: Rau et al. (1973a), https://doi.org/10.1016/s0021-9614(73)80089-8. T and V fix
    the 2 constants, so the pressure is the check: other constants miss it by more than 10 %.
    """
    miss = np.array(_critical_point(*PAIR['S2'])) / S2_CRITICAL - 1.0
    assert np.all(np.abs(miss) < [0.03, 0.01, 0.05]), miss
    for constants in S2_OTHER.values():
        wrong = np.array(_critical_point(*constants)) / S2_CRITICAL - 1.0
        assert abs(wrong[0]) > 0.1 and abs(wrong[2]) > 0.1

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7.0, 3.8), layout='constrained')
        for name, constants in {'CALLIOPE': PAIR['S2'], **S2_OTHER}.items():
            temp = _critical_point(*constants)[0]
            pressure, _, _, volume = real_gas.zhang_duan(temp, *constants, n=3000)
            shown = (volume > 60.0) & (volume < 1.0e3) & (pressure < 330.0)
            ax.plot(volume[shown], pressure[shown], label=f'{name}, {temp:.0f} K')
        ax.plot(*S2_CRITICAL[1:], 'o', color='C3', label='measured, 1313 K')
        ax.set(
            xscale='log',
            xlabel='Molar volume [cm$^3$/mol]',
            ylabel='Pressure [bar]',
            ylim=(0, 340),
        )
        ax.set_xticks([100, 200, 500, 1000], ['100', '200', '500', '1000'])
        ax.minorticks_off()
        fig.legend(loc='outside right upper')
        return fig

    validation_plot(figure, 'real_gas_s2_critical_point')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_h2_agrees_with_the_fit_of_the_h2_solubility_law(validation_plot):
    """The polynomial of `calliope.h2_melt` and this module agree in ln phi of H2 to 0.05.

    Both come from the density table of Chabrier et al. (2019) by separate integrations; the
    polynomial covers 1400-5000 K and 50 bar to 32 kbar.
    """
    p, lines = np.geomspace(50.0, 3.2e4, 30), {}
    for temp in (1500.0, 2000.0, 3000.0, 4000.0):
        fit = np.array([h2_melt._ln_phi(v, temp) for v in p])
        difference = _model('H2', temp, p) - fit
        assert np.abs(difference).max() < 0.05, temp
        assert np.abs(fit).max() > 0.4  # the ideal gas is far outside
        lines[f'{temp:.0f} K'] = (p, difference, '-')
    _plot_difference(validation_plot, 'real_gas_h2_fit', lines, 0.05, 'Difference in ln phi')


# ln phi of H2O, CO2, CH4, S2, H2 and He at (T [K], P [bar]), from a derivation and a script
# that share no code with the module: a root search in the density and Gauss-Legendre sums
SECOND_DERIVATION = {
    (1500.0, 1.0e3): (-0.00468821, 0.215730, 0.224453, -0.925075, 0.105463, 0.0854123),
    (1500.0, 2.0e4): (1.63138, 4.74535, 4.47452, 2.76725, 1.87053, 1.38006),
    (2500.0, 1.0e5): (6.05231, 12.6336, 11.7725, 13.7071, 4.09191, 2.82762),
    (4000.0, 1.0): (3.57474e-05, 9.30700e-05, 8.75811e-05, 4.14940e-05, 0.0, 0.0),
    (4000.0, 1.0e5): (3.99117, 8.43312, 7.87213, 9.06481, 2.33676, 1.60860),
    (3000.0, 3.9e5): (17.2992, 33.0613, 30.7669, 39.2167, 8.95562, 6.44875),
    (3000.0, 8.0e5): (33.0101, 60.7935, 56.4836, 74.5360, 15.6107, 11.6845),
}


@pytest.mark.physics_invariant
@pytest.mark.parametrize('state', SECOND_DERIVATION, ids='{0[0]:.0f}K-{0[1]:.0e}bar'.format)
def test_a_second_derivation_gives_the_same_coefficients(state):
    """ln phi of 6 gases agrees with an independent derivation to 1e-3, relative above 1.

    The rest is the rounded 3.0636 of Zhang & Duan (2009), Eq. 9, for 154 / 3.691**3.
    """
    phi = fugacity_coefficients(*state)
    for gas, expected in zip(('H2O', 'CO2', 'CH4', 'S2', 'H2', 'He'), SECOND_DERIVATION[state]):
        assert math.log(phi[gas]) == pytest.approx(expected, rel=1e-3, abs=1e-3), gas
        # the constants of the next gas in the list give another value
    assert abs(math.log(phi['CO2']) - math.log(phi['CH4'])) > 5e-6


# ln phi of H2O and CO2 at (T [K], P [bar]) from the same script, with 154 / 3.691**3 for 3.0636
COOL_DENSE_GAS = {
    (700.0, 300.0): (-0.4020981, 0.0058306),
    (700.0, 1.0e3): (-1.1545400, 0.1793827),
    (700.0, 3.0e3): (-1.4362383, 1.0911699),
    (1000.0, 1.0e3): (-0.2513780, 0.2481235),
}


@pytest.mark.physics_invariant
@pytest.mark.parametrize('state', COOL_DENSE_GAS, ids='{0[0]:.0f}K-{0[1]:.0e}bar'.format)
def test_a_root_search_gives_the_same_coefficients_in_cool_dense_gas(state):
    """Here the term exp(-a15 / V**2) of the equation counts, and both codes agree to 2e-5.

    A wrong sign in its integral changes ln phi of H2O by 0.04 at 700 K and 300 bar.
    """
    phi = fugacity_coefficients(*state)
    found = [math.log(phi[gas]) for gas in ('H2O', 'CO2')]
    assert found == pytest.approx(COOL_DENSE_GAS[state], abs=2e-5)
    assert found[0] < -0.2 < 0.0 < found[1]  # attraction in H2O, size in CO2


def test_docs_list_the_pair_constants_of_the_code():
    """The table of the docs page 'Real gas' holds eps/k and sigma of each gas of ``PAIR``."""
    page = Path(__file__).parents[1] / 'docs' / 'Explanations' / 'real_gas.md'
    listed = {}
    for line in page.read_text().splitlines():
        cells = [c.strip() for c in line.strip('|').split('|')]
        gases = cells[0].replace('$', '').replace('_', '').split(', ')
        if len(cells) == 4 and gases[0] in PAIR:
            pairs = zip(*([float(v) for v in c.split(', ')] for c in cells[1:3]))
            listed.update(zip(gases, pairs))
    assert listed == PAIR
    assert set(GASES) - set(PAIR) == {'H2', 'He'}


@pytest.mark.physics_invariant
def test_hydrogen_is_the_molecule():
    """phi of H2 is 1 at 1 bar at each temperature, and near it at 100 bar and 6000 K.

    Counted as H2, the H of the table would give 0.24 at 1 bar and 4000 K. A gas of H2 with
    the H2 = 2 H constant of the table has half of its molecules split at 1 bar and 3800 K.
    """
    for temp in (700.0, 2000.0, 4000.0, 6000.0):
        assert fugacity_coefficients(temp, 1.0)['H2'] == pytest.approx(1.0, abs=1e-6)
        assert fugacity_coefficients(temp, 100.0)['H2'] == pytest.approx(1.0, abs=0.05)
    share = real_gas._molecule_share(0.5, 1.0)  # p_H^2 / p_H2 = 0.5 bar at 1 bar
    assert (1.0 - share) ** 2 / share == pytest.approx(0.5, rel=1e-12)
    assert real_gas._molecule_share(0.5, 1.0e6) > 0.999 > 0.6 > share


@pytest.mark.physics_invariant
def test_h2_and_he_are_computed_in_double_precision():
    """The densities are stored in single precision; ln phi has no rounding of that size.

    A single-precision step rounds differently on each processor, by about 1e-7 in ln phi.
    """
    with np.load(real_gas._DATA) as data:
        ln_t, ln_p = data['ln_T'], data['ln_P']
        for gas in ('H2', 'He'):
            rho = np.exp(data['ln_rho_' + gas].astype(float))
            for i in (0, 10, 20):
                rt = R_gas * math.exp(ln_t[i])
                z = 100.0 * molar_mass[gas] * np.exp(ln_p) / (rt * rho[i])
                expected = real_gas._light_ln_phi(z, ln_p, gas == 'H2')
                found = real_gas._light_splines()[gas](ln_t[i])
                assert np.abs(found - expected).max() < 1e-11, (gas, i)
                assert np.abs(expected).max() > 0.1  # the comparison has a signal


@pytest.mark.physics_invariant
@pytest.mark.parametrize('temp', [1000.0, 1100.0])
def test_an_isotherm_ends_at_its_first_maximum(temp):
    """Below the critical temperature the gas ends where its pressure is highest."""
    pressure, _, _, volume = real_gas.zhang_duan(temp, *PAIR['S2'])
    fine_pressure, _, _, fine_volume = real_gas.zhang_duan(temp, *PAIR['S2'], n=70_000)
    assert np.all(np.diff(pressure) > 0.0)
    assert pressure[-1] == pytest.approx(fine_pressure[-1], rel=1.0e-3)
    # an end that is 1 or 2 points early is 1.5 or 2.5 steps away at 1100 K
    step = math.log(volume[0] / volume[1])
    assert abs(math.log(volume[-1] / fine_volume[-1])) < 0.6 * step


@pytest.mark.physics_invariant
def test_table_equals_the_isotherm_between_its_points():
    """The cubics in ln P give ln phi of the equation to 1e-5, from 1 bar to 400 kbar."""
    p = np.geomspace(1.0, real_gas.P_TOP, 173)
    for temp in (real_gas.T_MIN, 1500.0, real_gas.T_MAX):
        for gas in ('H2O', 'CO2', 'SO2', 'Ne'):
            curve_p, y, _, _ = real_gas.zhang_duan(temp, *PAIR[gas], n=20000)
            direct = np.interp(np.log(p), np.log(curve_p), y)
            np.testing.assert_allclose(_model(gas, temp, p), direct, rtol=1e-5, atol=1e-5)
    assert direct.max() > 1.0


@pytest.mark.physics_invariant
@settings(derandomize=True, deadline=None, max_examples=80)
@given(temp=TEMPS, pressure=PRESSURES)
def test_fugacity_rises_with_pressure(temp, pressure):
    """d ln f / d ln P = Z > 0 for every gas, and it is the slope of ln phi plus 1."""
    x, h = math.log(pressure), 1e-5
    ln_phi, slope = real_gas._ln_phi_slope(temp, x)
    assert np.all(np.isfinite(ln_phi)) and np.all(slope + 1.0 > 0.0)
    # the slope steps at the ends of the table and at the limit
    if min(abs(x - end) for end in (0.0, real_gas._X_TOP, real_gas._X_LIMIT)) > h:
        low, high = (real_gas._ln_phi_slope(temp, x + d)[0] for d in (-h, h))
        np.testing.assert_allclose((high - low) / (2 * h), slope, rtol=1e-4, atol=1e-4)


BAD_NUMBERS = [
    math.nan,
    math.inf,
    -1.0,
    True,
    np.True_,
    '10',
    None,
    1.0 + 0.0j,
    np.complex128(1j),
    np.float32(np.inf),
    10**400,
]


@pytest.mark.parametrize('bad', BAD_NUMBERS, ids=repr)
def test_a_value_that_is_no_pressure_is_refused(bad):
    """Pressures and fugacities must be finite real numbers >= 0, and the message names them."""
    with pytest.raises(ValueError, match='total pressure must be a finite number >= 0 bar'):
        fugacity_coefficients(1500.0, bad)
    for others in ({}, {'H2O': 10.0}):
        with pytest.raises(ValueError, match='fugacity of N2 must be a finite number >= 0 bar'):
            partial_pressures({**others, 'N2': bad}, 1500.0)


def test_a_single_precision_pressure_is_a_pressure():
    """A numpy float32 gives the result of the float, without a warning of numpy."""
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        phi = fugacity_coefficients(1500.0, np.float32(5000.0))
        found = partial_pressures({'N2': np.float32(5000.0)}, np.float32(1500.0))
    assert phi == fugacity_coefficients(1500.0, 5000.0)
    assert found == partial_pressures({'N2': 5000.0}, 1500.0) and 0.0 < found['N2'] < 5000.0


@pytest.mark.physics_invariant
def test_phi_keeps_its_value_above_the_limit():
    """Above 1 Mbar, where no state is accepted, f stays finite and rises with P as in a thin gas."""
    for temp in (700.0, 2000.0, 6000.0):
        edge, far = (list(fugacity_coefficients(temp, p).values()) for p in (1.0e6, 1.0e12))
        assert far == edge and max(edge) < 1e300
        below = list(fugacity_coefficients(temp, 0.99e6).values())
        assert all(low < 0.9 * high for low, high in zip(below, edge) if high > 1e6)
        p = partial_pressures(dict(zip(GASES, [1e200] * 16)), temp)
        assert sum(p.values()) > real_gas.P_LIMIT


@pytest.mark.physics_invariant
def test_fugacity_is_continuous_at_the_ends_of_the_table():
    """ln phi has no step at 1 bar and at 400 kbar; above it the volume stays constant."""
    for temp in (700.0, 1800.0, 6000.0):
        for x in (0.0, real_gas._X_TOP):
            low, high = (real_gas._ln_phi_slope(temp, x + d)[0] for d in (-1e-9, 1e-9))
            np.testing.assert_allclose(low, high, atol=1e-6)
        z = [real_gas._ln_phi_slope(temp, math.log(p))[1] + 1.0 for p in (4.0e5, 8.0e5)]
        np.testing.assert_allclose(z[1], 2.0 * z[0], rtol=1e-9)  # Z = P V / (R T)
        low = [real_gas._ln_phi_slope(temp, math.log(p))[0] for p in (0.01, 0.1)]
        np.testing.assert_allclose(low[1], 10.0 * low[0], rtol=1e-9)
        thin = np.log(list(fugacity_coefficients(temp, 0.01).values()))
        np.testing.assert_allclose(thin, low[0], rtol=1e-6)
        assert np.abs(low[1]).max() < 1e-3


@pytest.mark.physics_invariant
@settings(derandomize=True, deadline=None, max_examples=150)
@given(
    temp=TEMPS,
    exponents=st.lists(st.floats(-30.0, 9.0) | st.none(), min_size=16, max_size=16),
)
def test_pressures_sum_to_the_total_and_give_back_the_fugacities(temp, exponents):
    """p_i phi_i(T, sum p) = f_i for any fugacities; a gas without a fugacity has none."""
    f = {g: 0.0 if x is None else 10.0**x for g, x in zip(GASES, exponents)}
    p = partial_pressures(f, temp)
    phi = fugacity_coefficients(temp, sum(p.values()))
    assert list(p) == list(f)
    for gas in GASES:
        assert p[gas] * phi[gas] == pytest.approx(f[gas], rel=1e-10, abs=0.0)
        assert (p[gas] > 0.0) == (f[gas] > 0.0)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'ln_f',
    [
        {'He': 10.604, 'S2': 43.592, 'Xe': 57.755, 'SO2': 18.142},
        {'Xe': -0.206, 'S2': 15.823, 'He': 1.097, 'CH4': 36.742},
    ],
    ids=['xenon', 'methane'],
)
def test_pressure_search_leaves_a_cycle_of_newton_steps(ln_f, monkeypatch):
    """Newton steps alone jump between 2 pressures here; the bracket ends the search.

    The 2 gases are those of 24000 random ones for which steps without the bracket fail.
    """
    steps = []
    slope = real_gas._ln_phi_slope
    monkeypatch.setattr(
        real_gas, '_ln_phi_slope', lambda *state: steps.append(state) or slope(*state)
    )
    monkeypatch.setattr(real_gas, '_pressures', real_gas._pressures.__wrapped__)
    f = {gas: math.exp(x) for gas, x in ln_f.items()}
    p = partial_pressures(f, 1500.0)
    assert 3 < len(steps) < 15
    phi = fugacity_coefficients(1500.0, sum(p.values()))
    for gas in f:
        assert p[gas] * phi[gas] == pytest.approx(f[gas], rel=1e-10)


@pytest.mark.physics_invariant
def test_partial_pressures_at_the_limits():
    """No gas gives no pressure, a thin gas is ideal, and more gas raises the total pressure."""
    assert partial_pressures(dict.fromkeys(GASES, 0.0), 1500.0) == dict.fromkeys(GASES, 0.0)
    assert set(fugacity_coefficients(1500.0, 0.0).values()) == {1.0}
    thin = {'H2O': 3.0e-3, 'CO2': 1.0e-3, 'S2': 1.0e-7}
    assert partial_pressures(thin, 1500.0) == pytest.approx(thin, rel=1e-5)
    totals = [
        sum(partial_pressures({'H2O': f, 'CO2': 2.0 * f}, 1500.0).values())
        for f in np.geomspace(1.0, 1e12, 40)
    ]
    assert np.all(np.diff(totals) > 0.0)
    # at high pressure f grows faster than P: 1e12 bar of fugacity are less than 1 Mbar
    assert 1.0e5 < totals[-1] < 1.0e6


def test_pressure_search_without_an_end_stops(monkeypatch):
    """A gas whose fugacity does not depend on the pressure has no root and gives an error."""
    flat = np.full(len(GASES), -0.999)
    monkeypatch.setattr(real_gas, '_ln_phi_slope', lambda temp, ln_p: (0.0 * flat - ln_p, flat))
    with pytest.raises(ArithmeticError, match='no total pressure .* at 1500.0 K'):
        real_gas._ln_total_pressure(1500.0, np.ones(len(GASES)))


@pytest.mark.parametrize('temp', [*BAD_NUMBERS, 699.9, 6000.1, 0.0], ids=repr)
def test_a_temperature_outside_the_range_is_refused(temp):
    """The message names the range, also for a gas without any fugacity; its ends are accepted."""
    for call in (
        lambda: fugacity_coefficients(temp, 10.0),
        lambda: partial_pressures({'N2': 1.0}, temp),
        lambda: partial_pressures({'N2': 0.0}, temp),
        lambda: partial_pressures({}, temp),
    ):
        with pytest.raises(ValueError, match='T_magma from 700 to 6000 K, got'):
            call()
    for end in (real_gas.T_MIN, real_gas.T_MAX):
        assert fugacity_coefficients(end, 1.0e4)['H2O'] > 0.0


@pytest.mark.physics_invariant
def test_sulfur_keeps_its_value_below_1300_k(monkeypatch):
    """phi of S2 is that at 1300 K at lower temperatures, where its isotherm has a liquid."""
    cold, edge = (fugacity_coefficients(t, 2.0e3) for t in (800.0, 1300.0))
    assert cold['S2'] == pytest.approx(edge['S2'], rel=1e-12)
    assert abs(fugacity_coefficients(1310.0, 2.0e3)['S2'] / edge['S2'] - 1.0) > 1e-3
    assert cold['H2O'] < 0.9 * edge['H2O']
    monkeypatch.setattr(real_gas, 'T_MIN_S2', 0.0)
    real_gas._table.cache_clear()
    with pytest.raises(ValueError, match='S2 has no single gas phase'):
        fugacity_coefficients(1280.0, 10.0)
    real_gas._table.cache_clear()


def test_marks_start_above_their_pressures():
    """0 up to 50 kbar, 1 up to 400 kbar, 2 above."""
    marks = [real_gas.pressure_mark(p) for p in (0.0, 5.0e4, 5.1e4, 4.0e5, 4.1e5, 1.0e6)]
    assert marks == [0, 0, 1, 1, 2, 2]
    assert real_gas.P_DATA < real_gas.P_TOP < real_gas.P_LIMIT
