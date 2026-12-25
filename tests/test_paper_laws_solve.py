"""Tests for the solubility laws in `src/calliope/solve.py` (``ddict['solubility_laws']``).

- Without the key and with 'partial_pressure' every output is the same number.
- Conservation with 'linear' and 'paper': each element closes, and the oxygen solve gives
  back the state of the fixed-fO2 solve.
- Closed forms, repeated here: each 'paper' law gets the fugacity or the partial pressure of
  its paper; 'linear' is c p^n for the 3 carbon gases.
- A deep state is 1 state from every start, and the lowest one where a budget has several.
- Marks and warnings name the gases.
- Error contract: other names, 'paper' with an ideal gas, ``solubility_H2O`` without 'paper'
  and a dissolved mass that is no finite number >= 0 stop a solve.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import logging
import math

import numpy as np
import pytest

pytest.importorskip('hypothesis')
from hypothesis import given, settings
from hypothesis import strategies as st
from scipy.optimize import brentq
from test_real_gas_solve import DEEP, OCEAN, RICH, _planet, _solve, _solve_oxygen

from calliope import solve as calsolve
from calliope.constants import molar_mass, volatile_species
from calliope.solubility import SolubilityCO2, SolubilityN2, SolubilityS2
from calliope.solve import get_target_from_pressures

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

R = 83.14462618  # bar cm3 / (mol K)

# 3 mixed gases: budgets [kg], T_magma [K], fO2 shift; 9200, 6100 and 5400 bar
MIXED = {
    'carbon': ({'H': 6e21, 'C': 2e22, 'N': 2e21, 'S': 3e21}, 2000.0, 1.0),
    'reduced': ({'H': 1.5e22, 'C': 1e22, 'N': 1e21, 'S': 1e21}, 2500.0, -2.0),
    'oxidised': ({'H': 2e21, 'C': 1e22, 'N': 3e21, 'S': 4e21}, 1800.0, 3.0),
}
DEEP_CARBON = {'H': 1.0e22, 'C': 3.0e23, 'N': 1.0e21, 'S': 1.0e21}


@pytest.fixture(autouse=True)
def _new_process_warnings(monkeypatch):
    """Give each test the real gas warnings of a new process."""
    monkeypatch.setattr(calsolve, '_GAS_WARNED', set())


def _ppmw(out, planet):
    """Contents of the melt [ppmw] of a result, keyed by gas."""
    gases = ('H2O', 'CO2', 'CO', 'CH4', 'N2', 'S2')
    return {s: 1e6 * out[s + '_kg_liquid'] / planet['M_mantle'] for s in gases}


def _assert_closed(out, target):
    """Each budget [kg] is in the gas and the melt."""
    for element, mass in target.items():
        assert out[element + '_kg_total'] == pytest.approx(mass, rel=2.0e-5), element


@pytest.mark.parametrize('gas_model', ['ideal', 'real'])
def test_partial_pressure_is_the_default_with_the_same_numbers(gas_model):
    """Without the key and with 'partial_pressure' both solves give equal outputs.

    The numbers are those of the solver without the key ``solubility_laws``.
    """
    planet = _planet(gas_model=gas_model)
    pinned = {
        'ideal': (10890.118241599881, 4.2322287144604706e21, 2.5889294341349576e16),
        'real': (10745.440356198098, 4.050355021270232e21, 9.926076231016952e16),
    }
    carbon = _solve(MIXED['carbon'][0], planet)
    found = [carbon['P_surf'], carbon['CO2_kg_liquid'], carbon['CH4_kg_liquid']]
    assert found == pytest.approx(pinned[gas_model], rel=1.0e-9)
    named = {**planet, 'solubility_laws': 'partial_pressure'}
    first = _solve(RICH, planet)
    assert first == _solve(RICH, named)
    budgets = {**RICH, 'O': first['O_kg_total']}
    second = _solve_oxygen(budgets, planet)
    assert second == _solve_oxygen(budgets, named)
    assert not {k for k in (*first, *second) if 'solubility_mark' in k}
    linear = _solve(RICH, {**planet, 'solubility_laws': 'linear'})
    assert abs(linear['CO2_kg_liquid'] / first['CO2_kg_liquid'] - 1.0) > 0.01


@settings(derandomize=True, deadline=None, max_examples=60)
@given(
    value=st.none()
    | st.booleans()
    | st.integers()
    | st.floats()
    | st.lists(st.text(max_size=3), max_size=2)
    | st.text(max_size=6).filter(lambda s: s not in ('linear', 'paper'))
    | st.sampled_from(['Paper', 'LINEAR', 'paper '])
)
def test_any_other_name_of_the_laws_is_refused(value):
    """A value that is none of the 3 names stops every entry point before it computes."""
    planet = _planet(
        solubility_laws=value, **{s + '_initial_bar': 1.0 for s in volatile_species}
    )
    for call in (
        lambda: _solve(OCEAN, planet),
        lambda: _solve_oxygen({**OCEAN, 'O': 1e21}, planet),
        lambda: get_target_from_pressures(planet),
    ):
        with pytest.raises(ValueError, match='solubility_laws must be one of'):
            call()


def _entry_points(planet):
    """The 3 functions that read the laws, each as a call without arguments."""
    return (
        lambda: _solve(OCEAN, planet, nguess=1),
        lambda: _solve_oxygen({**OCEAN, 'O': 1e21}, planet),
        lambda: get_target_from_pressures(planet),
    )


@pytest.mark.parametrize(
    ('options', 'text'),
    [
        (dict(gas_model='ideal', solubility_laws='paper'), "gas_model 'real'"),
        (dict(solubility_H2O='fit_molecular'), "needs solubility_laws 'paper'"),
        (
            dict(solubility_laws='linear', solubility_H2O='fit_hydroxyl'),
            'needs solubility_laws',
        ),
        (
            dict(solubility_laws='paper', solubility_H2O='dixon'),
            'solubility_H2O must be one of',
        ),
        (dict(solubility_laws='paper', solubility_H2O=None), 'solubility_H2O must be one of'),
    ],
)
def test_settings_that_do_not_fit_are_refused(options, text):
    """'paper' needs a real gas, and the law of H2O a known name and 'paper'.

    The initial pressures are absent, so ``get_target_from_pressures`` must refuse first.
    """
    for call in _entry_points(_planet(**options)):
        with pytest.raises(ValueError, match=text):
            call()


@pytest.mark.physics_invariant
@pytest.mark.parametrize('gas_model', ['ideal', 'real'])
@pytest.mark.parametrize('name', MIXED)
def test_linear_laws_are_powers_of_the_partial_pressure(name, gas_model):
    """CO2, CO and CH4 follow c p^n; H2O, N2 and S2 keep their laws; the masses close."""
    target, temp, shift = MIXED[name]
    options = dict(gas_model=gas_model, T_magma=temp, fO2_shift_IW=shift)
    planet = _planet(solubility_laws='linear', **options)
    out = _solve(target, planet)
    _assert_closed(out, target)
    p = {s: out[s + '_bar'] for s in ('H2O', 'CO2', 'CO', 'CH4', 'N2', 'S2')}
    expected = {
        'H2O': 524.0 * p['H2O'] ** 0.5,
        'CO2': 3.8e-7 * 1e6 * molar_mass['CO2'] * 1e3 / 36.594 * p['CO2'],
        'CO': 10.0**-0.738 * p['CO'] ** 0.876 * molar_mass['CO'] / molar_mass['C'],
        'CH4': 1.0e-4 * math.exp(4.93) * p['CH4'],
        'N2': SolubilityN2('dasgupta')(p['N2'], out['P_surf'], temp, shift),
        'S2': SolubilityS2(fO2_model=out['fO2_model'])(p['S2'], temp, shift),
    }
    assert _ppmw(out, planet) == pytest.approx(expected, rel=1.0e-6)
    back = _solve_oxygen({**target, 'O': out['O_kg_total']}, planet)
    assert back['P_surf'] == pytest.approx(out['P_surf'], rel=1.0e-4)


def _water(fugacity, over_rt, law):
    """H2O [ppmw] of the molecules and the OH in balance, by bisection; 524 ppmw at 1 bar."""

    def oh(m, a):
        def excess(x):
            return x * x - m * (1.0 - m - x) * math.exp(-a - 15.333 * x - 10.894 * m)

        return brentq(excess, 0.0, 1.0 - m, xtol=1.0e-16, rtol=1.0e-14)

    per_mol = 1.0e9 * molar_mass['H2O'] / 36.594
    total = 524.0 / (per_mol + 524.0)
    m, a = 3.28e-5, 0.403
    if law == 'fit_molecular':
        m = brentq(lambda m: m + 0.5 * oh(m, a) - total, 0.0, total, xtol=1e-18, rtol=1e-14)
    else:
        a = brentq(lambda a: m + 0.5 * oh(m, a) - total, 0.0, 5.0, xtol=1.0e-13)
    m *= fugacity * math.exp(-12.0 * over_rt)
    x = m + 0.5 * oh(m, a)
    return per_mol * x / (1.0 - x)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('law', ['fit_molecular', 'fit_hydroxyl'])
@pytest.mark.parametrize('name', MIXED)
def test_each_paper_law_gets_the_quantity_of_its_paper(name, law):
    """All but N2 take the fugacity and a volume term with P_surf; N2 takes p.

    The other quantity changes each content by more than 9 %, so it cannot pass.
    """
    target, temp, shift = MIXED[name]
    # The buffer is not the one of the default, which the law of S2 must follow
    planet = _planet(solubility_laws='paper', T_magma=temp, fO2_shift_IW=shift)
    planet |= dict(solubility_H2O=law, fO2_model='oneill')
    out = _solve(target, planet)
    _assert_closed(out, target)
    gases = ('H2O', 'CO2', 'CO', 'CH4', 'N2', 'S2')
    p, f = ({s: out[s + end] for s in gases} for end in ('_bar', '_fugacity_bar'))
    total = out['P_surf']

    def contents(of, nitrogen, temp_co=temp):
        """The formulas of the papers at the fugacities ``of`` and N2 pressure ``nitrogen``."""
        over_rt = (total - 1.0) / (R * temp)
        x = 3.8e-7 * of['CO2'] * math.exp(-23.0 * over_rt)
        armstrong = 5.44e-5 * math.log(10.0) * 1673.15 * (total - 1.0) / temp_co
        sulfur = SolubilityS2(fO2_model=out['fO2_model'])(of['S2'], temp, shift)
        return {
            'H2O': _water(of['H2O'], over_rt, law),
            'CO2': 1e9 * molar_mass['CO2'] / 36.594 * x / (1.0 - x),
            'CO': 10.0 ** (-0.738 + 0.876 * math.log10(of['CO']))
            * math.exp(-armstrong)
            * molar_mass['CO']
            / molar_mass['C'],
            'CH4': 1.0e-4 * of['CH4'] * math.exp(4.93 - 26.85 * over_rt),
            'N2': SolubilityN2('dasgupta')(nitrogen, total, temp, shift),
            'S2': sulfur * math.exp(-10.72 * over_rt),
        }

    found = _ppmw(out, planet)
    assert found == pytest.approx(contents(f, p['N2']), rel=1.0e-6)
    for gas, wrong in contents(p, f['N2']).items():
        assert abs(wrong / found[gas] - 1.0) > 0.09, gas
    fixed_temp = contents(f, p['N2'], temp_co=1673.15)['CO']  # Eq. 10 as printed
    assert abs(fixed_temp / found['CO'] - 1.0) > 0.03
    other = SolubilityS2(fO2_model='hirschmann')(f['S2'], temp, shift)
    assert abs(other / SolubilityS2(fO2_model='oneill')(f['S2'], temp, shift) - 1.0) > 0.01
    assert out['solubility_mark'] == (total > 6.1e3)  # the data of H2O end first
    budgets = {**target, 'O': out['O_kg_total']}
    back = _solve_oxygen(budgets, planet)
    _assert_closed(back, budgets)
    assert back['fO2_shift_derived'] == pytest.approx(shift, abs=1.0e-3)
    assert back['P_surf'] == pytest.approx(out['P_surf'], rel=1.0e-4)
    assert back['solubility_mark'] == out['solubility_mark']


@pytest.mark.physics_invariant
@pytest.mark.parametrize('laws', ['linear', 'paper'])
@pytest.mark.parametrize('target', [DEEP_CARBON, DEEP], ids=['carbon', 'hydrogen'])
def test_a_deep_state_is_one_state_from_every_guess(target, laws):
    """Guesses of 0.1 to 10 times the pressures either fail or give the same state again."""
    planet = _planet(solubility_laws=laws)
    out = _solve(target, planet)
    _assert_closed(out, target)
    assert out['P_surf'] > 4.0e4
    state = {s: out[s + '_bar'] for s in volatile_species}
    guesses = [{s: k * p for s, p in state.items()} for k in (0.5, 0.8, 0.95, 1.05, 1.3)]
    guesses += [
        {**state, s: k * state[s]} for s in ('CO2', 'H2O') for k in (0.1, 0.3, 3.0, 10.0)
    ]
    found = []
    for guess in guesses:
        try:
            again = _solve(target, planet, p_guess=guess, nguess=1)
        except RuntimeError:
            continue
        found.append(again['P_surf'])
    assert len(found) >= 5
    assert found == pytest.approx([out['P_surf']] * len(found), rel=1.0e-4)


# M_mantle [kg], radius [m], gravity [m/s2], T_magma [K], fO2 shift, C [kg], laws and the
# pressures [bar] of all states of this carbon budget, from a scan of the CO2 and CO pressures
SEVERAL = {
    'paper 95 kbar': (2.56e25, 1.024e7, 24.5, 2173.0, 3.0, 1.449e24, 95012, 150173, 291306),
    'paper 99 kbar': (2.4e25, 1.024e7, 23.0, 2173.0, 3.0, 1.4e24, 99170, 141124, 259443),
    'paper 69 kbar': (1.5e26, 1.5e7, 65.0, 2000.0, 6.0, 7.5e24, 68869, 401136),
    'linear 313 kbar': (1.5e26, 1.5e7, 65.0, 2000.0, 6.0, 5.5e24, 312902, 502080, 763836),
    'linear 329 kbar': (1.5e26, 1.5e7, 65.0, 2173.0, 5.0, 4.956e24, 329378, 461307, 631318),
    'linear 483 kbar': (4.0e25, 1.15e7, 30.0, 1800.0, 8.0, 2.703e24, 482647, 563834, 653565),
}


@pytest.mark.physics_invariant
@pytest.mark.parametrize('name', SEVERAL)
def test_the_lowest_of_several_states_from_every_guess(name):
    """A carbon budget with 2 or 3 states gives the one of the lowest pressure."""
    mass, radius, gravity, temp, shift, carbon, *states = SEVERAL[name]
    planet = _planet(solubility_laws=name.split()[0], M_mantle=mass, radius=radius)
    planet |= dict(gravity=gravity, T_magma=temp, fO2_shift_IW=shift)
    target = {'H': 0.0, 'C': carbon, 'N': 0.0, 'S': 0.0}
    empty = dict.fromkeys(volatile_species, 0.0)
    # Start guesses with the pressure of each state, and CO2 near half of it
    guesses = [{**empty, 'CO2': 0.5 * p, 'CO': 0.5 * p} for p in states]
    for options in ({}, *(dict(p_guess=g, nguess=1) for g in guesses)):
        out = _solve(target, planet, **options)
        _assert_closed(out, {'C': carbon})
        assert out['P_surf'] == pytest.approx(states[0], rel=1.0e-3)
        assert out['P_surf'] < 0.95 * min(states[1:])


@pytest.mark.parametrize('gas_model', ['ideal', 'real'])
def test_linear_laws_without_carbon_do_not_read_the_default_laws(gas_model):
    """A budget without carbon divides by no zero, as the default law of CO does."""
    planet = _planet(solubility_laws='linear', gas_model=gas_model)
    with np.errstate(divide='raise', invalid='raise'):
        out = _solve({**OCEAN, 'C': 0.0}, planet)
    assert out['CO_kg_liquid'] == 0.0
    assert out['H_kg_total'] == pytest.approx(OCEAN['H'], rel=1.0e-5)


def test_the_mark_and_the_warnings_name_the_gases_once(caplog):
    """0 inside the data, 1 above them, 2 at a maximum; a trace gas does not count."""
    deep = _planet(solubility_laws='paper', T_magma=2500.0, fO2_shift_IW=3.0)
    deeper = {e: 1.5 * m for e, m in DEEP_CARBON.items()}  # 143 kbar; 80 kbar without 1.5
    cases = [(RICH, 0), (DEEP_CARBON, 1), (DEEP_CARBON, 1), (deeper, 2), (deeper, 2)]
    counts = []
    with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
        for target, mark in cases:
            assert _solve(target, deep)['solubility_mark'] == mark
            texts = [t for t in caplog.messages if 'solubility law is' in t]
            counts.append(len(texts))
    assert counts == [0, 1, 1, 2, 2]
    # CH4 is above its maximum of 57 kbar in the first text and holds less than 1 % of the C
    assert texts[0].endswith('above the pressures of its data for H2O, CO2, CO')
    assert texts[1].endswith('held at its maximum for CO2, CH4')
    assert not any('volume term' in t for t in caplog.messages)  # the line of the other laws
    frozen = _solve(DEEP, {**deep, 'Phi_global': 0.0})
    assert frozen['P_surf'] > 8.2e4
    assert frozen['solubility_mark'] == 0


def test_the_mark_of_a_gas_of_nitrogen_and_of_water_at_its_largest_content():
    """N2 counts without H and C; H2O at the largest content of its law gives mark 2."""
    planet = _planet(solubility_laws='paper')
    out = _solve({'H': 0.0, 'C': 0.0, 'N': 5.0e23, 'S': 0.0}, planet)
    assert out['P_surf'] > 8.2e4
    assert out['solubility_mark'] == 1
    masses = {s + '_mol_liquid': 0.0 for s in ('H2O', 'H2', 'CO2', 'CO', 'CH4', 'N2')}
    top = 1.0e-6 * planet['M_mantle'] * 9.4522324e6  # 95 % molecular H2O
    for part, gases in ((1.0, ['H2O']), (0.99, [])):
        state = {**masses, 'H2O_mol_liquid': 1.0, 'H2O_kg_liquid': part * top, 'P_surf': 9e4}
        assert calsolve._beyond_the_laws(state, planet) == {1: ['H2O'], 2: gases}, part


def test_the_warning_names_the_carbon_gases_with_the_linear_laws(caplog):
    """'linear' has no volume term for CO2, CO and CH4; the default has one."""
    texts = {}
    for laws in ('partial_pressure', 'linear'):
        calsolve._GAS_WARNED.clear()
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
            _solve(RICH, _planet(solubility_laws=laws))
        texts[laws] = [t for t in caplog.messages if 'have no volume term' in t]
    assert ['3 carbon gases' in t for t in texts['linear']] == [True]
    assert ['3 carbon gases' in t for t in texts['partial_pressure']] == [False]


@pytest.mark.parametrize('melt', [-1.0, math.nan, math.inf])
def test_a_dissolved_content_that_is_no_content_stops_every_solve(melt, monkeypatch):
    """A negative, undefined or infinite content of the melt raises and gives no state."""
    monkeypatch.setattr('calliope.paper_laws.water_ppmw', lambda *args: melt)
    pressures = {s + '_initial_bar': 1.0 for s in volatile_species}
    for call in _entry_points(_planet(solubility_laws='paper', **pressures)):
        with pytest.raises((RuntimeError, ValueError)):
            call()
    with pytest.raises(RuntimeError, match='no real mass'):
        get_target_from_pressures(_planet(solubility_laws='paper', **pressures))


def test_only_the_laws_that_fall_warn_above_the_co2_maximum(caplog):
    """The warning on a second root of C belongs to 'partial_pressure'."""
    planet = _planet(gas_model='ideal', T_magma=1800.0, fO2_shift_IW=4.0)
    target = {**OCEAN, 'C': 5.0e22}
    counts = {}
    for laws in ('partial_pressure', 'linear'):
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
            out = _solve(target, {**planet, 'solubility_laws': laws})
        assert out['CO2_bar'] > SolubilityCO2().pressure_of_maximum(1800.0), laws
        counts[laws] = sum('has its maximum' in t for t in caplog.messages)
    assert counts == {'partial_pressure': 1, 'linear': 0}
