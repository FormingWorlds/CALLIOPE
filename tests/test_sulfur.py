"""Tests for `src/calliope/sulfur.py`: S3 to S8 in equilibrium with S2.

- Reference pins: atoms per molecule of the vapour (Braune et al. 1951, 103 points) and its
  density (Rau et al. 1973, 40 points below 5 atm).
- The slope of ln K against 1/T is the enthalpy of the reaction, from an integral of the heat
  capacities that is written here.
- Limits: S2 alone in a thin or hot gas, S8 in a dense cold one, no sulfur without S2.
- Error contract of the temperature, over every kind of wrong value.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from calliope.constants import molar_mass, sulfur_allotropes
from calliope.sulfur import _ln_constants, allotrope_pressures, ln_constants

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

DATA = Path(__file__).parent / 'validation' / 'data'
ATOMS = np.arange(2, 9)
R = 8.314462618  # [J/mol/K]
ATM = 1.01325  # [bar]
# Rau et al. (1973), S2 to S8: A, 1e3 B, 1e-5 C of Table 1 [cal/K/mol], then enthalpy
# [kcal/mol] and entropy [cal/K/mol] of Table 2
RAU = {
    2: (8.54, 0.28, -0.79, 31.20, 54.40),
    3: (12.854, 1.04, -1.554, 33.81, 64.39),
    4: (19.092, 0.783, -2.82, 34.84, 74.22),
    5: (25.558, 0.253, -3.771, 26.14, 73.74),
    6: (31.58, 0.12, -4.4, 24.36, 84.60),
    7: (37.038, 0.613, -4.723, 27.17, 97.41),
    8: (42.67, 0.86, -5.11, 24.32, 102.76),
}


def _columns(name):
    """Columns of a data file below its comment lines, as arrays."""
    with open(DATA / name) as fh:
        rows = list(csv.DictReader(line for line in fh if not line.startswith('#')))
    return [np.array([float(row[key]) for row in rows]) for key in rows[0]]


def _pressures(total, temp):
    """Pressures [bar] of S2 to S8 with the sum ``total`` [bar], found with a root search."""

    def gas(ln_p2):
        p2 = np.exp(ln_p2)
        return np.array([p2, *allotrope_pressures(p2, temp).values()])

    ln_p2 = brentq(lambda y: gas(y).sum() / total - 1, np.log(total) - 60, np.log(total))
    return gas(ln_p2)


def _misses(calculated, measured):
    """Relative differences and their mean and root mean square."""
    miss = calculated / measured - 1
    return miss, miss.mean(), np.sqrt(np.mean(miss**2))


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_atoms_per_molecule_match_the_vapour_densities(validation_plot, legend_clear):
    """Mean atoms per molecule against 103 densities at 350 to 1000 C and 0.03 to 1.1 bar.

    Reference: Braune, Peter & Neveling (1951), Z. Naturforsch. 6a, 32, Table 1. The limits
    are 1 % for the mean and 2.5 % for the root mean square. A gas of S2 alone misses the mean
    by more than 30 %.
    """
    temp_c, torr, measured = _columns('braune1951_sulfur.csv')
    assert measured.size == 103 and measured.max() < 8.0
    temp, p = temp_c + 273.15, torr / 760 * ATM

    def atoms(total, t):
        gas = _pressures(total, t)
        return ATOMS @ gas / gas.sum()

    code = np.array([atoms(*row) for row in zip(p, temp)])
    miss, mean, rms = _misses(code, measured)
    assert abs(mean) < 0.01
    assert rms < 0.025
    assert _misses(2.0, measured)[1] < -0.3

    def figure():
        import matplotlib.pyplot as plt

        fig, (top, bottom) = plt.subplots(
            2, 1, sharex=True, height_ratios=[2.4, 1], figsize=(7.2, 6.0)
        )
        for i, t in enumerate((350, 450, 550, 1000)):
            sel, grid = temp_c == t, np.geomspace(0.03, 1.15, 20)
            line = [atoms(x, t + 273.15) for x in grid]
            top.plot(grid, line, color=f'C{i}', label=f'{t} °C')
            top.plot(p[sel], measured[sel], 'o', ms=3.5, color=f'C{i}', clip_on=False)
        bottom.plot(p, 100 * miss, 'o', ms=3, color='0.5', clip_on=False)
        bottom.axhspan(-2.5, 2.5, color='0.5', alpha=0.2, lw=0)
        top.set(xscale='log', ylabel='atoms per molecule', ylim=(1.8, 8.0))
        top.minorticks_off()
        bottom.set(xlabel='pressure [bar]', ylabel='code − data [%]', ylim=(-7.5, 7.5))
        top.legend(loc='center left', bbox_to_anchor=(1.01, 0.4), title='lines: code')
        fig.tight_layout()
        return fig

    legend_clear(figure())
    validation_plot(figure, 'sulfur_atoms_per_molecule')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_density_matches_the_measured_vapour(validation_plot, legend_clear):
    """Density of the vapour at 823 to 1073 K against 40 measured values below 5 atm.

    Reference: Rau, Kutty & Guedes de Carvalho (1973), J. Chem. Thermodyn. 5, 833, Table 3.
    The limits are 1.5 % for the mean and 3.5 % for the root mean square. The 70 points above
    5 atm are in the plot alone: this gas is ideal, and the vapour near its critical point is
    not. A gas of S2 alone misses the mean by more than 20 %.
    """
    temp, p_atm, measured, _ = _columns('rau1973_sulfur.csv')
    assert temp.size == 110 and np.sum(p_atm < 5) == 40

    def density(p, t):
        gas = _pressures(p * ATM, t)
        return ATOMS / 2 @ gas * 1e5 * molar_mass['S2'] / (R * t)  # kg/m3 = mg/cm3

    code = np.array([density(*row) for row in zip(p_atm, temp)])
    low = p_atm < 5
    _, mean, rms = _misses(code[low], measured[low])
    assert abs(mean) < 0.015
    assert rms < 0.035
    s2 = p_atm * ATM * 1e5 * molar_mass['S2'] / (R * temp)
    assert _misses(s2[low], measured[low])[1] < -0.2

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7.2, 4.2))
        style = dict(ls='', ms=4, clip_on=False)
        ax.plot(p_atm, 100 * (code / measured - 1), 'o', label='S$_2$ to S$_8$', **style)
        ax.plot(p_atm[low], 100 * (s2 / measured - 1)[low], 'x', label='S$_2$ alone', **style)
        ax.plot([0.6, 5], [3.5, 3.5], ls=':', color='0.5', label='limit of the rms')
        ax.plot([0.6, 5], [-3.5, -3.5], ls=':', color='0.5')
        ax.set(xscale='log', xlabel='pressure [atm]', ylabel='code − data [%]')
        ax.minorticks_off()
        ax.legend(loc='center left', bbox_to_anchor=(1.01, 0.5))
        fig.tight_layout()
        return fig

    legend_clear(figure())
    validation_plot(figure, 'sulfur_vapour_density')


@pytest.mark.physics_invariant
@pytest.mark.parametrize('temp', [450.0, 900.0, 1700.0, 3000.0])
def test_slope_of_the_constants_is_the_enthalpy_of_the_reaction(temp):
    """d ln K / d(1/T) = -dH/R (van 't Hoff), with dH from an integral of the heat capacities."""

    def enthalpy(atoms):
        a, b, c, h0, _ = RAU[atoms]
        cp = quad(lambda t: a + 1e-3 * b * t + 1e5 * c / t**2, 298.15, temp, epsabs=1e-10)
        return 4.184 * (1e3 * h0 + cp[0])

    step = 1e-4
    up, down = (ln_constants(temp / (1 + sign * step)) for sign in (1, -1))
    slope = (up - down) * temp / (2 * step)
    reaction = np.array([enthalpy(k) - k / 2 * enthalpy(2) for k in range(3, 9)])
    np.testing.assert_allclose(slope, -reaction / R, rtol=1e-6)
    assert np.all(reaction < 0)  # each larger molecule releases heat as it forms


@pytest.mark.physics_invariant
def test_constants_at_900_kelvin():
    """ln K at 900 K against values from the free energies, 1 bar as the unit of pressure.

    The values follow by hand from Tables 1 and 2 of Rau et al. (1973): G = H - T S of each
    molecule with its integrals of Cp and Cp/T. With 1 atm in place of 1 bar the constant of S8
    moves by 0.039, with 298 K in place of 298.15 K by 0.001; both are far above the tolerance.
    """

    def gibbs(atoms):
        a, b, c, h0, s0 = RAU[atoms]
        cp = [
            quad(lambda t, n=n: (a + 1e-3 * b * t + 1e5 * c / t**2) / t**n, 298.15, 900.0)
            for n in (0, 1)
        ]
        return 4.184 * (1e3 * h0 + cp[0][0] - 900.0 * (s0 + cp[1][0]))

    ln_k = [
        (k / 2 * gibbs(2) - gibbs(k)) / (R * 900.0) + (1 - k / 2) * np.log(ATM)
        for k in range(3, 9)
    ]
    found = ln_constants(900.0)
    np.testing.assert_allclose(found, ln_k, atol=1e-7)
    in_atm = ln_k - (1 - np.arange(3, 9) / 2) * np.log(ATM)  # no change of the unit to bar
    assert np.min(np.abs(found - in_atm)) > 0.006


@pytest.mark.parametrize('kind', [np.int16, np.float16, np.float32, int, np.array])
def test_inputs_of_any_number_type_give_the_values_of_a_double(kind):
    """A narrow type does not round the constants or the pressures, also not for later calls."""
    _ln_constants.cache_clear()
    first, gas = ln_constants(kind(1500)), allotrope_pressures(kind(3), 1000.0)
    _ln_constants.cache_clear()  # else the double returns what the narrow type has stored
    assert np.array_equal(first, ln_constants(1500.0))
    assert gas == allotrope_pressures(3.0, 1000.0)
    # a caller that changes its result does not change the next one
    first[:] = 0.0
    assert np.all(ln_constants(1500.0) != first)


@pytest.mark.physics_invariant
def test_pressure_follows_the_power_of_half_the_atoms():
    """p_k = K_k p_S2^(k/2): 4 times the S2 pressure gives 2^k times the pressure of S_k."""
    low, high = (np.array(list(allotrope_pressures(p, 1100.0).values())) for p in (0.3, 1.2))
    np.testing.assert_allclose(high / low, 2.0 ** np.arange(3, 9), rtol=1e-12)
    assert list(allotrope_pressures(0.3, 1100.0)) == list(sulfur_allotropes)


@pytest.mark.physics_invariant
def test_limits_of_the_split():
    """A thin or hot gas is S2, a dense cold one is mostly S8; the density never falls below S2."""
    assert _pressures(1e-6, 1500.0)[0] / 1e-6 == pytest.approx(1.0, abs=1e-3)
    assert _pressures(1.0, 3500.0)[0] == pytest.approx(1.0, abs=5e-3)
    cold = _pressures(1e-3, 420.0)
    assert cold.argmax() == 6 and cold[0] < 1e-4 * cold[6]
    for temp in (420.0, 900.0, 1700.0):
        gas = _pressures(1.0, temp)
        assert np.all(gas > 0) and ATOMS / 2 @ gas > 1.0


def test_molar_masses_are_multiples_of_s2():
    """The mass of S_k is k/2 of that of S2, so a split moves no mass."""
    assert list(sulfur_allotropes.values()) == list(range(3, 9))
    for gas, atoms in sulfur_allotropes.items():
        assert molar_mass[gas] / molar_mass['S2'] == pytest.approx(atoms / 2, rel=1e-15)
    assert molar_mass['S8'] == pytest.approx(0.25656, rel=1e-3)  # kg/mol


@pytest.mark.parametrize('p_s2', [0.0, -1.0, -np.inf, np.nan])
def test_no_s2_gives_no_larger_molecules(p_s2):
    """The state of a solver step without S2 has pressures of 0, not NaN."""
    gas = allotrope_pressures(p_s2, 1000.0)
    assert list(gas) == list(sulfur_allotropes)
    assert all(p == 0.0 for p in gas.values())


@pytest.mark.parametrize('temp', [0.0, -300.0, np.nan, np.inf])
def test_wrong_temperature_raises(temp):
    """A temperature that is not positive and finite stops with its value in the message."""
    for p_s2 in (1.0, 0.0):
        with pytest.raises(ValueError, match='Temperature must be positive') as err:
            allotrope_pressures(p_s2, temp)
        assert repr(float(temp)) in str(err.value)
