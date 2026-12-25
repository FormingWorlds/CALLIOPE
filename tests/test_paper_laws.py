"""Tests for `src/calliope/paper_laws.py`.

- Reference pins: the laws of H2O, CO2, CH4, CO and N2 and the volume of S against the
  glasses and tables of their papers, each with a wrong rule that the same limit refuses.
- H2O: 32 values of a second calculation, and the OH equation over all contents.
- Low pressure: each law but that of H2O tends to the law of the partial pressure.
- Monotonicity: no content falls when the total pressure of a fixed composition rises.
- Limits: the pressure of each maximum is that of a scan, and an empty gas dissolves nothing.
- Error contract: names, pressures, temperatures and volumes outside their domain raise.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip('hypothesis')
from hypothesis import example, given, settings
from hypothesis import strategies as st

from calliope import paper_laws, real_gas
from calliope.constants import molar_mass
from calliope.solubility import (
    SolubilityCH4,
    SolubilityCO,
    SolubilityCO2,
    SolubilityH2O,
    SolubilityN2,
    SolubilityS2,
)

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

DATA = Path(__file__).parent / 'validation' / 'data'
R = 83.14462618  # bar cm3 / (mol K)
GASES = ('H2O', 'CO2', 'CO', 'CH4', 'S2', 'N2')


def _rows(name):
    """Rows of a data file as dictionaries, with numbers where a value is one."""
    with (DATA / name).open() as stream:
        rows = list(csv.DictReader(line for line in stream if not line.startswith('#')))
    return [{k: _number(v) for k, v in row.items()} for row in rows]


def _number(text):
    """The number in ``text``, or ``text`` itself."""
    try:
        return float(text)
    except ValueError:
        return text


def _phi(gas, temp, pressure):
    """Fugacity coefficient of a pure gas."""
    return real_gas.fugacity_coefficients(temp, pressure)[gas]


def _dissolved(temp, pressure, **fractions):
    """Contents [ppmw] under a gas of these mole fractions at IW."""
    p = dict.fromkeys(GASES, 0.0) | {gas: x * pressure for gas, x in fractions.items()}
    return paper_laws.dissolved_ppmw(p, pressure, temp, 0.0, 'hirschmann')


def _axes():
    """Figure and axes of the size of the validation plots."""
    import matplotlib.pyplot as plt

    return plt.subplots(figsize=(6.6, 4.8))


def _legend_above(fig, ax, columns):
    """``fig`` with the legend of ``ax`` above the axes."""
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1), ncol=columns, fontsize=9)
    fig.tight_layout()
    return fig


def _calculated_against_measured(measured, right, wrong, unit, labels):
    """Figure of measured contents against those of a right and a wrong rule."""
    fig, ax = _axes()
    every = np.concatenate([measured, right, wrong])
    ends = [0.7 * every.min(), 1.4 * every.max()]
    ax.plot(ends, ends, ':', label='Equal')
    ax.plot(right, measured, 'o', mfc='none', label=labels[0])
    ax.plot(wrong, measured, 'x', label=labels[1])
    ax.set(xscale='log', yscale='log', xlabel=f'Law {unit}', ylabel=f'Measured {unit}')
    return _legend_above(fig, ax, 3)


BASALT = (3.28e-5, 0.403)  # molecular H2O at 1 bar, constant a of OH: Dixon et al. (1995)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_h2o_law_against_the_table_of_dixon_and_the_glasses_of_hamilton(
    validation_plot, legend_clear
):
    """Pure H2O over basalt to 6 kbar: the table within 3 % (rounding added), glasses 10 %.

    The last row is a measured lower limit at 10 kbar. The law gives 0.66 of it, a known miss.
    """
    *rows, minimum = _rows('h2o_basalt.csv')
    assert minimum['source'] == 'minimum'
    p, celsius, wet = (np.array([r[k] for r in rows]) for k in ('P_bar', 'T_C', 'H2O_wt'))
    table = np.array([r['source'] == 'model' for r in rows])
    assert (table.sum(), (~table).sum()) == (19, 6)
    temp = celsius + 273.15
    measured = 100.0 * wet / (100.0 - wet)  # g per 100 g of dry melt
    fugacity = np.array([x * _phi('H2O', t, x) for x, t in zip(p, temp)])

    def law(f, pressure, t):
        rows = zip(f, pressure, t, strict=True)
        return 1.0e-4 * np.array([paper_laws.water_ppmw(*q, BASALT) for q in rows])

    off = law(fugacity, p, temp) / measured - 1.0
    assert np.all(np.abs(off[table]) <= 0.03 + 0.005 / wet[table]), off
    assert np.all(np.abs(off[~table]) <= 0.10), off
    least = 100.0 * minimum['H2O_wt'] / (100.0 - minimum['H2O_wt'])
    top, hot = minimum['P_bar'], minimum['T_C'] + 273.15
    at_10_kbar = law([top * _phi('H2O', hot, top)], [top], [hot])[0]
    assert at_10_kbar / least == pytest.approx(0.66, abs=0.01)
    root = measured[np.isclose(p, 100.0) & table] * np.sqrt(np.array([p, fugacity]) / 100.0)
    volume = np.exp(-6.0 * (p - 100.0) / (R * temp))  # half of 12 cm3/mol, for a root of f
    wrong = {
        'root of the partial pressure': (root[0], -0.22),
        'volume term on all H2O': (root[1] * volume, -0.37),
        'partial pressure for the fugacity': (law(p, p, temp), -0.21),
        'no volume term': (law(fugacity, np.ones_like(p), temp), 0.81),
    }
    for rule, (value, at_6_kbar) in wrong.items():
        assert value[-1] / measured[-1] - 1.0 == pytest.approx(at_6_kbar, abs=0.02), rule

    def figure():
        """Law at 1100 C, the points and 2 wrong rules."""
        fig, ax = _axes()
        x = np.geomspace(1.0, 1.1e4, 14)
        at = np.full_like(x, 1373.15)
        f = np.array([q * _phi('H2O', 1373.15, q) for q in x])
        ax.plot(x, law(f, x, at), label='Law')
        on_all = 0.1030 * np.sqrt(f) * np.exp(-6.0 * (x - 100.0) / (R * at))
        ax.plot(x, on_all, ':', label='Volume term, all H$_2$O')
        ax.plot(x, 0.1030 * np.sqrt(x), '-.', label='Root of pressure')
        ax.plot(p[table], measured[table], 's', mfc='none', label='Dixon')
        ax.plot(p[~table], measured[~table], 'o', label='Hamilton')
        ax.plot(top, least, '^', label='Mitchell, at least')
        ax.set(xscale='log', yscale='log', xlabel='Pressure [bar]')
        ax.set_ylabel(r'H$_2$O [g per 100 g of dry melt]')
        return _legend_above(fig, ax, 2)

    legend_clear(figure())
    validation_plot(figure, 'paper_laws_h2o')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_h2o_over_peridotite_against_the_beads_of_sossi(validation_plot, legend_clear):
    """At 1 bar both fits give 524 ppmw, and the beads with little H2 within 15 % on average."""
    beads = [r for r in _rows('sossi2023_beads.csv') if r['fH2_bar'] < 0.1 * r['fH2O_bar']]
    assert len(beads) == 8
    f, temp, measured, error = (
        np.array([r[k] for r in beads])
        for k in ('fH2O_bar', 'T_K', 'H2O_ppmw', 'H2O_error_ppmw')
    )

    def law(constants):
        return np.array([paper_laws.water_ppmw(x, 1.0, t, constants) for x, t in zip(f, temp)])

    for name in paper_laws.H2O_LAWS:
        constants = paper_laws.water_constants(name)
        assert paper_laws.water_ppmw(1.0, 1.0, 2173.0, constants) == pytest.approx(524.0)
        ratio = np.exp(np.log(law(constants) / measured).mean())
        assert ratio == pytest.approx(1.0, abs=0.15), name
    basalt = np.exp(np.log(law(BASALT) / measured).mean())
    assert basalt > 1.8  # the constants of basalt without a fit

    def figure():
        """Measured H2O against the law with the constants of peridotite and of basalt."""
        fig, ax = _axes()
        x = np.geomspace(4.0e-5, 0.03, 30)
        for constants, style, label in (
            (paper_laws.water_constants('fit_molecular'), '-', 'Law, peridotite'),
            (BASALT, ':', 'Law, basalt'),
        ):
            y = [paper_laws.water_ppmw(q, 1.0, 2173.0, constants) for q in x]
            ax.plot(x, y, style, label=label)
        ax.errorbar(f, measured, error, fmt='o', mfc='none', label='Sossi')
        ax.set(xscale='log', yscale='log', xlabel=r'H$_2$O fugacity [bar]')
        ax.set_ylabel(r'H$_2$O [ppmw]')
        return _legend_above(fig, ax, 3)

    legend_clear(figure())
    validation_plot(figure, 'paper_laws_h2o_1bar')


# ppmw at 2173 K for (f, P) [bar] of a second calculation, by law and ppmw at 1 bar
AT = ((1, 1), (10, 10), (1e2, 1e2), (1e3, 1e3), (1e4, 1e4), (5e4, 5e4), (1e2, 1e3), (1e2, 5e4))
SECOND = {
    ('fit_molecular', 524.0): (
        (524.0, 1625.6418, 4906.9266, 14454.405, 37434.820, 20332.091, 4769.4069, 987.78597)
    ),
    ('fit_molecular', 647.0): (
        (647.0, 1999.8242, 6007.9284, 17983.844, 49778.287, 25741.361, 5839.7843, 1217.5714)
    ),
    ('fit_hydroxyl', 524.0): (
        (524.0, 1713.9632, 6041.3733, 25976.165, 114388.38, 43445.875, 5834.9752, 1010.0218)
    ),
    ('fit_hydroxyl', 647.0): (
        (647.0, 2075.8301, 6980.5264, 27870.997, 117006.26, 45647.997, 6753.4101, 1236.7309)
    ),
}


@pytest.mark.physics_invariant
@pytest.mark.parametrize(('law', 'at_1_bar'), SECOND)
def test_h2o_law_against_a_second_calculation(law, at_1_bar):
    """32 contents from a separate derivation of the OH equation and its 2 fits agree."""
    constants = paper_laws.water_constants(law, at_1_bar)
    found = [paper_laws.water_ppmw(f, p, 2173.0, constants) for f, p in AT]
    assert found == pytest.approx(SECOND[law, at_1_bar], rel=2.0e-5)
    other = paper_laws.water_constants(law, 1171.0 - at_1_bar)
    assert other != pytest.approx(constants, rel=0.05)


@pytest.mark.physics_invariant
@settings(derandomize=True, deadline=None, max_examples=300)
@given(
    exponent=st.floats(-300.0, math.log10(0.95)),
    factor=st.floats(1.0001, 10.0),
    a=st.floats(-1.0, 3.0),
)
def test_oh_satisfies_its_equation_and_the_total_rises(exponent, factor, a):
    """The mole fractions stay below 1, solve the regular solution, and total H2O rises."""
    m = 10.0**exponent
    more = min(factor * m, 0.95)
    x, y = paper_laws.hydroxyl(m, a), paper_laws.hydroxyl(more, a)
    assert 0.0 < x < 1.0 - m
    left = 2.0 * math.log(x) - math.log(m) - math.log(1.0 - m - x)
    right = -(a + 15.333 * x + 10.894 * m)
    assert left == pytest.approx(right, abs=1.0e-9 * (1.0 + abs(math.log(m))))
    assert more + 0.5 * y >= m + 0.5 * x


@pytest.mark.physics_invariant
def test_h2o_has_a_largest_content():
    """No content at a fugacity of 0; above a mole fraction of 0.95 it stays constant."""
    constants = paper_laws.water_constants('fit_molecular')
    assert paper_laws.water_ppmw(0.0, 1.0, 2173.0, constants) == 0.0
    top = paper_laws.water_ppmw(math.inf, 1.0, 2173.0, constants)
    x = 0.95 + 0.5 * paper_laws.hydroxyl(0.95)
    assert top == pytest.approx(1.0e6 * 18.015 / 36.594 * x / (1.0 - x), rel=1.0e-4)
    assert paper_laws.water_ppmw(1.0e8, 1.0, 2173.0, constants) == top


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_volume_of_s_against_the_glasses_of_thomas_and_wood(validation_plot, legend_clear):
    """17 glasses to 25 kbar: V fits within 2 standard errors, and the rms is at most 0.20."""
    rows = _rows('thomaswood2026_glasses.csv')
    assert len(rows) == 17
    p, temp, capacity = (np.array([r[k] for r in rows]) for k in ('P_bar', 'T_K', 'log10_CS'))
    # Boulliung & Wood at 1 bar, Eq. 5 of Thomas & Wood: temperature times (log10 CS - 0.225)
    oxides = {'FeO': 25237.0, 'CaO': 5214.0, 'MnO': 12705.0, 'K2O': 19829.0, 'Si0.5O': -1109.0}
    heat = sum(k * np.array([r['X_' + o] for r in rows]) for o, k in oxides.items()) - 8879.0
    change = capacity - 0.225 - heat / temp

    def law(volume=None):
        """log10 of the content at P over that at 1 bar, both at the same S2 fugacity."""
        if volume is not None:
            return -volume * (p - 1.0) / (math.log(10.0) * R * temp)
        content = [
            [paper_laws.sulfur_ppmw(10.0, x, t, 0.0, 'hirschmann') for x in (q, 1.0)]
            for q, t in zip(p, temp)
        ]
        return np.array([math.log10(high / low) for high, low in content])

    slope = (law(1.0) @ change) / (law(1.0) @ law(1.0))  # cm3 per mol of S
    left = change - law(slope)
    error = math.sqrt(left @ left / 16.0 / (law(1.0) @ law(1.0)))
    assert error < 1.0
    assert abs(slope - paper_laws.VOLUME['S2']) <= 2.0 * error

    def rms(value):
        return math.sqrt(((change - value) ** 2).mean())

    assert rms(law()) <= 0.20
    assert rms(law(6.2)) > 0.24  # FeS minus FeO, both solid: Boulliung & Wood (2023)
    assert rms(law(0.0)) > 0.4

    def figure():
        """Change of the sulfide capacity with P/T: glasses, law and 2 other volumes."""
        fig, ax = _axes()
        order = np.argsort(p)
        ax.plot(p[order] / 1e3, law()[order], label='Law, 10.72 cm$^3$/mol')
        ax.plot(p[order] / 1e3, law(6.2)[order], '--', label='6.2 cm$^3$/mol')
        ax.plot(p[order] / 1e3, law(0.0)[order], ':', label='No volume term')
        iron = np.array([r['X_FeO'] for r in rows])
        for low, high, mark, name in (
            (-1.0, 0.01, 'o', 'No iron'),
            (0.01, 0.06, 's', 'Icelandic basalt'),
            (0.06, 1.0, '^', 'Much iron'),
        ):
            on = (iron > low) & (iron <= high)
            ax.plot(p[on] / 1e3, change[on], mark, mfc='none', label=name)
        ax.set(xlabel='Pressure [kbar]', ylabel=r'Change of log$_{10}$ $C_\mathrm{S}$')
        return _legend_above(fig, ax, 2)

    legend_clear(figure())
    validation_plot(figure, 'paper_laws_s2')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_co2_law_against_the_tables_and_the_glasses(validation_plot, legend_clear):
    """Pure CO2 over basalt to 15 kbar: the table of Dixon et al. and the glasses of Pan et al."""
    rows = _rows('co2_basalt.csv')
    assert len(rows) == 14
    p, temp, content, limit = (
        np.array([r[k] for r in rows]) for k in ('P_bar', 'T_C', 'CO2_ppmw', 'limit')
    )
    temp = temp + 273.15
    content = content / (1.0 - 1.0e-6 * content)  # per dry melt, as the law
    fugacity = np.array([x * _phi('CO2', t, x) for x, t in zip(p, temp)])

    def law(f, pressure, t):
        return np.array([paper_laws.carbon_ppmw('CO2', *q) for q in zip(f, pressure, t)])

    off = law(fugacity, p, temp) / content - 1.0
    assert np.all(np.abs(off) <= limit), off
    wrong = {
        'partial pressure for the fugacity': law(p, p, temp),
        'no volume term': law(fugacity, np.ones_like(p), temp),
        'volume term at 1473 K': law(fugacity, 1.0 + (p - 1.0) * temp / 1473.15, temp),
    }
    for rule, value in wrong.items():
        assert np.any(np.abs(value / content - 1.0) > limit), rule

    def figure():
        """Law at 2 temperatures, the points and 2 wrong rules."""
        fig, ax = _axes()
        x = np.geomspace(100.0, 1.5e4, 30)
        f = np.array([q * _phi('CO2', 1473.15, q) for q in x])
        at = np.full_like(x, 1473.15)
        ax.plot(x, law(f, x, at), label='Law, 1200 °C')
        hot = np.array([q * _phi('CO2', 1773.15, q) for q in x])
        ax.plot(x, law(hot, x, at + 300.0), '--', label='Law, 1500 °C')
        ax.plot(x, law(f, np.ones_like(x), at), ':', label='No volume term')
        ax.plot(x, law(x, x, at), '-.', label='Partial pressure')
        for source, mark in {'model': 's', 'measured': 'o'}.items():
            on = np.array([r['source'] == source for r in rows])
            name = {'model': 'Dixon', 'measured': 'Pan'}[source]
            bars = limit[on] * content[on]
            ax.errorbar(p[on], content[on], bars, fmt=mark, mfc='none', label=name)
        ax.set(xscale='log', yscale='log', xlabel='Pressure [bar]', ylabel=r'CO$_2$ [ppmw]')
        return _legend_above(fig, ax, 2)

    legend_clear(figure())
    validation_plot(figure, 'paper_laws_co2')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_ch4_law_against_the_glasses_of_ardia(validation_plot, legend_clear):
    """The law at the fugacities of the paper: mean ratio within 10 %, scatter below 1.4."""
    rows = _rows('ardia2013_glasses.csv')
    assert len(rows) == 13
    p, temp, f, carbon = (
        np.array([r[k] for r in rows]) for k in ('P_GPa', 'T_C', 'f_CH4_GPa', 'C_ppm')
    )
    p, f, temp = 1.0e4 * p, 1.0e4 * f, temp + 273.15
    measured = carbon * molar_mass['CH4'] / molar_mass['C']

    def of_fugacity(value):
        return np.array(
            [paper_laws.carbon_ppmw('CH4', *q) for q in zip(value, p, temp, strict=True)]
        )

    ratio = np.log(of_fugacity(f) / measured)
    assert abs(math.exp(ratio.mean()) - 1.0) <= 0.10
    assert math.exp(ratio.std(ddof=1)) <= 1.4
    wrong = of_fugacity(p)  # the partial pressure of a pure gas for its fugacity
    assert math.exp(np.log(wrong / measured).mean()) < 0.2

    def figure():
        """Measured CH4 against the law with the fugacity and with the pressure."""
        labels = ('Law at the fugacity', 'Law at the pressure')
        return _calculated_against_measured(
            measured, of_fugacity(f), wrong, r'CH$_4$ [ppmw]', labels
        )

    legend_clear(figure())
    validation_plot(figure, 'paper_laws_ch4')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_co_law_against_the_glasses_of_armstrong(validation_plot, legend_clear):
    """23 glasses at 12 kbar and 1673 K: mean log10 ratio within 0.15."""
    glasses = [r for r in _rows('armstrong2015_glasses.csv') if not r['exclusion']]
    assert len(glasses) == 23
    f = 10.0 ** np.array([r['log10_fCO_bar'] for r in glasses])
    measured = np.array([r['total_C_ppm'] - r['C_in_CO2_ppm'] for r in glasses])
    p, temp = 1.2e4, 1673.15

    def carbon(fugacity):
        content = np.array([paper_laws.carbon_ppmw('CO', x, p, temp) for x in fugacity])
        return content * molar_mass['C'] / molar_mass['CO']

    assert abs(np.log10(carbon(f) / measured).mean()) <= 0.15
    wrong = carbon(f / _phi('CO', temp, p))
    assert np.log10(wrong / measured).mean() < -0.5

    def figure():
        """Measured carbon against the law with the fugacity and with the partial pressure."""
        labels = ('Law at the fugacity', 'Law at the partial pressure')
        return _calculated_against_measured(measured, carbon(f), wrong, 'C [ppmw]', labels)

    legend_clear(figure())
    validation_plot(figure, 'paper_laws_co')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_n2_law_takes_the_pressure_and_not_the_fugacity(validation_plot, legend_clear):
    """18 glasses at 15 to 30 kbar: rms log10 ratio within 0.26, the scatter of the fit."""
    rows = _rows('dasgupta2022_glasses.csv')
    assert len(rows) == 18
    oxides = {'SiO2': 60.084, 'Al2O3': 101.961, 'MgO': 40.304, 'CaO': 56.077}
    oxides |= {'Na2O': 61.979, 'FeO': 71.844}
    with_p, with_f = [], []
    for r in rows:
        moles = {k: r[k] / m for k, m in oxides.items()}
        x = {f'x_{k}': moles[k] / sum(moles.values()) for k in ('SiO2', 'Al2O3')}
        law = SolubilityN2('dasgupta', x_TiO2=0.0, **x)
        p, temp = 1.0e4 * r['P_GPa'], r['T_C'] + 273.15
        with_p.append(law(p, p, temp, r['dIW']))
        with_f.append(law(p * _phi('N2', temp, p), p, temp, r['dIW']))
    measured = np.array([1.0e4 * r['N'] for r in rows])
    rms = [np.sqrt((np.log10(c / measured) ** 2).mean()) for c in (with_p, with_f)]
    assert rms[0] <= 0.26
    assert rms[1] > 1.0

    def figure():
        """Measured N against the law with the partial pressure and with the fugacity."""
        labels = ('Law at the partial pressure', 'Law at the fugacity')
        pair = np.array(with_p), np.array(with_f)
        return _calculated_against_measured(measured, *pair, 'N [ppmw]', labels)

    legend_clear(figure())
    validation_plot(figure, 'paper_laws_n2')


DEFAULT_LAWS = {
    'CO2': lambda p, t: SolubilityCO2()(p, t),
    'CO': lambda p, t: SolubilityCO()(p, p),
    'CH4': lambda p, t: SolubilityCH4()(p, p),
    'N2': lambda p, t: SolubilityN2('dasgupta')(p, p, t, 0.0),
    'S2': lambda p, t: SolubilityS2(fO2_model='hirschmann')(p, t, 0.0),
}


def _above_default(gas, temp, pressure):
    """Content of a pure gas over that of the law of its partial pressure, minus 1."""
    default = DEFAULT_LAWS[gas](pressure, temp)
    return _dissolved(temp, pressure, **{gas: 1.0})[gas] / float(default) - 1.0


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_low_pressure_gives_the_laws_of_the_partial_pressure(validation_plot, legend_clear):
    """At 2173 K 5 laws agree to 0.2 % at 10 bar and to 2 % at 100 bar; H2O has another form.

    CH4 deviates by phi exp(-26.85 (P - 1) / (R T)) / exp(-1.93e-4 P) - 1: its limit is 0.2 %
    around this value.
    """
    temp = 2173.0
    limits = {10.0: 0.002, 100.0: 0.02}
    for p, limit in limits.items():
        volume = -26.85 * (p - 1.0) / (R * temp) + 1.93e-4 * p
        expected = dict.fromkeys(DEFAULT_LAWS, 0.0)
        expected['CH4'] = _phi('CH4', temp, p) * math.exp(volume) - 1.0
        for gas, center in expected.items():
            allowed = 0.002 if gas == 'CH4' else limit
            assert abs(_above_default(gas, temp, p) - center) <= allowed, (gas, p)
    assert expected['CH4'] > 0.02  # so the common limit would refuse CH4 at 100 bar
    no_volume = _phi('CO2', temp, 100.0) * math.exp(23.0 * 99.0 / (R * temp)) - 1.0
    assert no_volume > 0.02  # as CO2 without the volume term of its law

    def figure():
        """Deviation of each gas from the law of its partial pressure, with the 2 limits."""
        fig, ax = _axes()
        x = np.geomspace(5.0, 150.0, 40)
        names = {'CO2': 'CO$_2$', 'CH4': 'CH$_4$', 'N2': 'N$_2$', 'S2': 'S$_2$'}
        for gas, style in zip(DEFAULT_LAWS, ('-', '--', '-.', ':', '-')):
            y = [100.0 * _above_default(gas, temp, p) for p in x]
            ax.plot(x, y, style, label=names.get(gas, gas))
        for p, limit in limits.items():
            ax.errorbar([p], [0.0], [100.0 * limit], fmt='none', capsize=5, ecolor='grey')
        ax.set(xscale='log', xlabel='Pressure [bar]', ylabel='Difference [%]')
        return _legend_above(fig, ax, 5)

    legend_clear(figure())
    validation_plot(figure, 'paper_laws_low_pressure')


@pytest.mark.physics_invariant
@pytest.mark.parametrize('temp', [700.0, 1500.0, 2173.0, 4000.0, 6000.0])
@pytest.mark.parametrize('fraction', [1.0, 1.0e-3])
def test_no_content_falls_when_the_pressure_rises(temp, fraction):
    """At a fixed mole fraction every content rises or stays the same from 1 bar to 1 Mbar."""
    pressures = np.geomspace(1.0, 1.0e6, 300)
    found = [_dissolved(temp, p, **{g: fraction for g in GASES}) for p in pressures]
    for gas in GASES:
        content = np.array([c[gas] for c in found])
        assert np.all(content > 0.0), gas
        assert np.all(content[1:] >= content[:-1] * (1.0 - 1.0e-9)), gas


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_the_law_is_held_at_the_maximum_of_a_scan(validation_plot, legend_clear):
    """The formula alone falls above a pressure; the law keeps the maximum there."""
    temp = 2173.0
    water = paper_laws.water_constants('fit_molecular')

    def formula(gas, pressure, part=1.0):
        """Content without the hold under a gas with the mole fraction ``part``."""
        f = part * pressure * _phi(gas, temp, pressure)
        if gas == 'H2O':
            return paper_laws.water_ppmw(f, pressure, temp, water)
        if gas == 'S2':
            return paper_laws.sulfur_ppmw(f, pressure, temp, 0.0, 'hirschmann')
        return paper_laws.carbon_ppmw(gas, f, pressure, temp)

    scan = np.geomspace(1.0e4, 1.0e6, 1500)
    for gas in ('H2O', 'CO2', 'CO', 'CH4', 'S2'):
        contents = np.array([formula(gas, p, 0.3) for p in scan])  # pure H2O reaches 95 %
        at = paper_laws.pressure_of_maximum(gas, temp)
        assert at == pytest.approx(scan[contents.argmax()], rel=0.015), gas
        assert contents.max() == pytest.approx(formula(gas, at, 0.3), rel=1.0e-4), gas
        assert contents[-1] < 0.95 * contents.max(), gas
        for part in (1.0, 0.3):
            for p, read_at in ((9.0e5, at), (0.9 * at, 0.9 * at)):
                found = _dissolved(temp, p, **{gas: part})[gas]
                assert found == pytest.approx(formula(gas, read_at, part), rel=1.0e-12), gas

    def figure():
        """Contents of 4 gases with and without the hold, over the maximum."""
        fig, ax = _axes()
        x = np.geomspace(1.0e3, 1.0e6, 120)
        styles = {'CO2': ('CO$_2$', '-'), 'CO': ('CO', '--'), 'CH4': ('CH$_4$', '-.')}
        styles['H2O'] = ('H$_2$O', '-')
        for name, (label, style) in styles.items():
            top = paper_laws.pressure_of_maximum(name, temp)
            law = np.array([_dissolved(temp, p, **{name: 1.0})[name] for p in x])
            line = ax.plot(x, law / law[-1], style, label=label)[0]
            free = [formula(name, p) / law[-1] for p in x[x >= top]]
            ax.plot(x[x >= top], free, ':', color=line.get_color())
        ax.plot([], [], ':', color='grey', label='No hold')
        ax.set(xscale='log', yscale='log', ylim=(1e-3, 2.0))
        ax.set(xlabel='Pressure [bar]', ylabel='Content / its maximum')
        return _legend_above(fig, ax, 5)

    legend_clear(figure())
    validation_plot(figure, 'paper_laws_maximum')


@pytest.mark.physics_invariant
@pytest.mark.parametrize(('gas', 'volume'), [('CO2', 23.0), ('CH4', 26.85), ('H2O', 12.0)])
def test_pressure_at_volume_is_where_the_gas_has_this_volume(gas, volume):
    """R T d ln f / dP by differences is the volume there; a volume never reached gives 1 Mbar."""
    temp = 2000.0
    p = real_gas.pressure_at_volume(gas, temp, volume)
    step = 1.0e-4 * p
    f = [q * _phi(gas, temp, q) for q in (p - step, p + step)]
    assert R * temp * math.log(f[1] / f[0]) / (2.0 * step) == pytest.approx(volume, rel=1e-3)
    assert real_gas.pressure_at_volume(gas, temp, 1.0) == real_gas.P_LIMIT


@pytest.mark.physics_invariant
def test_an_empty_gas_dissolves_nothing_and_a_trace_stays_finite():
    """Every content is 0 at a pressure of 0; at 1e-300 bar all are finite."""
    empty = _dissolved(2000.0, 0.0)
    assert set(empty) == {'H2O', *GASES}
    assert set(empty.values()) == {0.0}
    trace = _dissolved(2000.0, 1.0e-300, **dict.fromkeys(GASES, 0.2))
    assert all(0.0 <= c < 1.0 for c in trace.values())


@pytest.mark.physics_invariant
def test_a_trace_above_the_maximum_and_a_negative_pressure():
    """1e-320 bar of S2 at 900 kbar dissolves; a total pressure below 0 is refused."""
    p = {**dict.fromkeys(GASES, 0.0), 'S2': 1.0e-320}
    assert paper_laws.dissolved_ppmw(p, 9.0e5, 2173.0, 0.0, 'hirschmann')['S2'] > 0.0
    with pytest.raises(ValueError, match='pressure'):
        _dissolved(2173.0, -1.0, CO2=1.0)


@pytest.mark.physics_invariant
def test_co2_content_is_per_dry_melt():
    """x mol of CO2 per mol of melt is x / (1 - x) per mol of dry melt, infinite at x = 1."""
    per_mol = 1.0e9 * molar_mass['CO2'] / 36.594
    for x in (1.0e-6, 0.3, 0.9):
        found = paper_laws.carbon_ppmw('CO2', x / 3.8e-7, 1.0, 2000.0)
        assert found == pytest.approx(per_mol * x / (1.0 - x), rel=1.0e-9), x
    for x in (1.001, 1.1):
        assert paper_laws.carbon_ppmw('CO2', x / 3.8e-7, 1.0, 2000.0) == math.inf


FITS = ('fit_molecular', 'fit_hydroxyl')


@pytest.mark.physics_invariant
@settings(derandomize=True, deadline=None, max_examples=200)
@given(mantissa=st.integers(1, 10**9), exponent=st.integers(-323, -290))
@example(mantissa=5, exponent=-324)
def test_a_trace_of_h2o_dissolves_as_the_root_of_its_fugacity(mantissa, exponent):
    """Down to the smallest float the OH holds sqrt(m exp(-a)) and nothing divides by 0."""
    m = float(f'{mantissa}e{exponent}')
    for law in FITS:
        a = paper_laws.water_constants(law)[1]
        found = paper_laws.hydroxyl(m, a)
        assert found == pytest.approx(math.sqrt(m) * math.exp(-0.5 * a), rel=1.0e-9, abs=0.0)
        assert 0.0 < found < 1.0e-140


@pytest.mark.parametrize('molecular', [-5.0e-324, -0.1, 1.0, 1.1, math.nan, math.inf])
def test_a_melt_of_whole_h2o_molecules_is_refused(molecular):
    """``hydroxyl`` needs a mole fraction from 0 to below 1."""
    almost = math.nextafter(1.0, 0.0)
    assert 0.0 < paper_laws.hydroxyl(almost) < 1.0e-6
    a = paper_laws.water_constants('fit_hydroxyl', 1.0e5)[1]  # OH takes all that is left
    assert paper_laws.hydroxyl(almost, a) == pytest.approx(1.0 - almost, rel=1.0e-9, abs=0.0)
    with pytest.raises(ValueError, match='mole fraction'):
        paper_laws.hydroxyl(molecular)


# Contents of H2O at 1 bar [ppmw] at and beside the limits of the 2 fits
EDGES = [math.nextafter(x, y) for x in (1.0, 17.0, 1.0e5) for y in (0.0, x, math.inf)]


@pytest.mark.parametrize('law', ['dixon', 'fit_Molecular', None, True, 1, ['fit_molecular']])
def test_an_unknown_water_law_is_refused(law):
    """A name that is none of the 2 laws raises, also for an empty gas."""
    name = law if not isinstance(law, list) else tuple(law)  # a list cannot reach the cache
    with pytest.raises(ValueError, match='law of H2O'):
        paper_laws.water_constants(name)
    empty = dict.fromkeys(GASES, 0.0)
    with pytest.raises(ValueError, match='law of H2O'):
        paper_laws.dissolved_ppmw(empty, 0.0, 2000.0, 0.0, 'hirschmann', h2o_law=name)


@pytest.mark.physics_invariant
@settings(derandomize=True, deadline=None, max_examples=200)
@given(st.floats() | st.floats(0.5, 2.0e5) | st.booleans() | st.sampled_from(EDGES))
def test_the_fits_give_back_their_content_at_1_bar_or_refuse_it(content):
    """A content that a fit accepts is what the law gives at 1 bar; the others raise.

    The molecules of basalt alone are 16.15 ppmw, so 'fit_hydroxyl' starts at 17 ppmw.
    """
    for law, low in {'fit_molecular': 1.0, 'fit_hydroxyl': 17.0}.items():
        if not isinstance(content, bool) and low <= content <= 1.0e5:
            constants = paper_laws.water_constants(law, content)
            found = paper_laws.water_ppmw(1.0, 1.0, 2000.0, constants)
            assert found == pytest.approx(content, rel=1.0e-9)
        else:
            with pytest.raises(ValueError, match='at 1 bar'):
                paper_laws.water_constants(law, content)


@pytest.mark.parametrize('law', paper_laws.H2O_LAWS)
@pytest.mark.parametrize('content', [None, '524', 524j, True, np.bool_(True)])
def test_a_content_at_1_bar_that_is_no_number_is_refused(law, content):
    """Text, None, a complex number and a boolean raise, also after a content equal to them."""
    assert paper_laws.water_constants('fit_molecular', 1.0)[0] > 0.0  # 1.0 == True in a cache
    with pytest.raises(ValueError, match='at 1 bar'):
        paper_laws.water_constants(law, content)


BAD_NUMBERS = (-0.1, math.nan, math.inf, True, None, '1', 1j)


@pytest.mark.parametrize('value', BAD_NUMBERS)
@pytest.mark.parametrize('gas', [*GASES, 'total'])
def test_a_pressure_that_is_no_pressure_is_refused(gas, value):
    """Each partial pressure and the total pressure must be a finite number >= 0."""
    p, total = dict.fromkeys(GASES, 1.0), 1000.0
    if gas == 'total':
        total = value
    else:
        p[gas] = value
    with pytest.raises(ValueError, match='must be a finite number >= 0 bar'):
        paper_laws.dissolved_ppmw(p, total, 2173.0, 0.0, 'hirschmann')


@pytest.mark.parametrize('temp', [-500.0, 0.0, 699.0, 6100.0, math.nan, True, None])
def test_a_temperature_outside_the_real_gas_is_refused(temp):
    """The laws and ``pressure_at_volume`` have the range of the real gas, also without gas."""
    with pytest.raises(ValueError, match='covers T_magma from'):
        paper_laws.dissolved_ppmw(dict.fromkeys(GASES, 0.0), 0.0, temp, 0.0, 'hirschmann')
    with pytest.raises(ValueError, match='covers T_magma from'):
        real_gas.pressure_at_volume('CO2', temp, 23.0)


@pytest.mark.physics_invariant
def test_all_settings_read_1_value_of_h2o_at_1_bar():
    """The default law and the 2 fits of 'paper' give the same content at 1 bar."""
    default = SolubilityH2O()(1.0)
    assert default == pytest.approx(524.0, rel=1.0e-12)
    for law in FITS:
        constants = paper_laws.water_constants(law)
        assert paper_laws.water_ppmw(1.0, 1.0, 2173.0, constants) == pytest.approx(default)


@pytest.mark.parametrize('volume', [0.0, -1.0, math.nan, math.inf, True, None, '23', 1j])
def test_a_volume_that_is_no_volume_is_refused(volume):
    """``pressure_at_volume`` takes a finite volume > 0 and finds large ones below 1 bar."""
    assert real_gas.pressure_at_volume('CO2', 2000.0, 1.0) == real_gas.P_LIMIT  # equal to True
    with pytest.raises(ValueError, match='volume must be a finite number'):
        real_gas.pressure_at_volume('CO2', 2000.0, volume)
    thin = real_gas.pressure_at_volume('CO2', 2000.0, 1.0e7)
    assert thin == pytest.approx(R * 2000.0 / 1.0e7, rel=1.0e-3)
