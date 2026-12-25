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

from calliope import paper_laws, real_gas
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


def test_the_default_carbon_laws_stay_at_their_maximum():
    """With ``hold_carbon`` a gas 3 times above the maximum of a law gives the largest content.

    Without it the laws fall there, and a gas that is not included has no content.
    """
    planet = _planet(CO_included=1, CH4_included=0)
    tops = {
        'CO2': calsolve.SolubilityCO2().pressure_of_maximum(planet['T_magma']),
        'CO': calsolve.SolubilityCO().pressure_of_maximum(),
    }
    for gas, top in tops.items():

        def content(total, hold):
            gases = dict.fromkeys(('CO2', 'CO', 'CH4'), 0.1 * total) | {gas: total}
            return calsolve._carbon_of_partial_pressures(gases, total, planet, hold)

        largest = content(top, True)[gas]
        assert content(3.0 * top, True)[gas] == pytest.approx(largest, rel=1.0e-12), gas
        assert content(3.0 * top, False)[gas] < 0.9 * largest, gas
        assert content(3.0 * top, True)['CH4'] == 0.0


def _entry_points(planet):
    """The 3 functions that read the laws, each as a call without arguments."""
    return (
        lambda: _solve(OCEAN, planet, nguess=1),
        lambda: _solve_oxygen({**OCEAN, 'O': 1e21}, planet),
        lambda: get_target_from_pressures(planet),
    )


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
    for call in _entry_points(planet):
        with pytest.raises(ValueError, match='solubility_laws must be one of'):
            call()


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


def _several(name):
    """Planet, carbon budget [kg] and pressures [bar] of all its states, for a row of ``SEVERAL``."""
    mass, radius, gravity, temp, shift, carbon, *states = SEVERAL[name]
    planet = _planet(solubility_laws=name.split()[0], M_mantle=mass, radius=radius)
    return planet | dict(gravity=gravity, T_magma=temp, fO2_shift_IW=shift), carbon, states


def _guesses(states):
    """Guesses [bar] with the pressure of each carbon state, half of it CO2 and half CO."""
    empty = dict.fromkeys(volatile_species, 0.0)
    return [{**empty, 'CO2': 0.5 * p, 'CO': 0.5 * p} for p in states]


@pytest.mark.physics_invariant
@pytest.mark.parametrize('name', SEVERAL)
def test_the_lowest_of_several_states_from_every_guess(name):
    """A carbon budget with 2 or 3 states gives the one of the lowest pressure."""
    planet, carbon, states = _several(name)
    target = {'H': 0.0, 'C': carbon, 'N': 0.0, 'S': 0.0}
    for options in ({}, *(dict(p_guess=g, nguess=1) for g in _guesses(states))):
        out = _solve(target, planet, **options)
        _assert_closed(out, {'C': carbon})
        assert out['P_surf'] == pytest.approx(states[0], rel=1.0e-3)
        assert out['P_surf'] < 0.95 * min(states[1:])


# T_magma [K], pressure of the guess and of the lowest state [bar] of 2 cold planets
COLD = [(1400.0, 5.0e5, 32957.5), (1200.0, 7.0e5, 52631.5)]


def _budgets_of_the_highest_state(name, h2o, trace):
    """Planet, budgets [kg] and gas [bar] with the CO2 fugacity of the highest carbon state.

    ``h2o`` and ``trace`` are the fugacities [bar] of H2O and of N2 and S2. The budgets are the
    masses of this state, so it holds them exactly.
    """
    planet, carbon, states = _several(name)
    planet['fO2_model'] = 'hirschmann'

    def fugacities(ln_f):
        return {'H2O': h2o, 'CO2': math.exp(ln_f), 'N2': trace, 'S2': trace}

    def excess(ln_f):
        gas = calsolve.get_partial_pressures(fugacities(ln_f), planet)
        return sum(gas.values()) - states[-1]

    high = fugacities(brentq(excess, 0.0, 150.0, xtol=1.0e-12))
    elements = ('H', 'C', 'N', 'S')
    masses = calsolve.func(list(high.values()), planet, dict.fromkeys(elements, 0.0))
    target = dict(zip(elements, map(float, masses)))
    assert target['C'] == pytest.approx(carbon, rel=1.0e-3)
    return planet, target, calsolve.get_partial_pressures(high, planet)


def _hydrogen_budget():
    """Planet, budgets [kg] with H only, and the gas [bar] of its state at 320 kbar."""
    planet = _planet(solubility_laws='paper', M_mantle=1.5e26, radius=1.5e7, gravity=65.0)
    planet |= dict(T_magma=2173.0, fO2_shift_IW=3.0)
    target = {'H': 1.5883694853145023e24, 'C': 0.0, 'N': 0.0, 'S': 0.0}
    guess = {**dict.fromkeys(volatile_species, 0.0), 'H2O': 2707.583, 'H2': 317292.417}
    return planet, target, guess


@pytest.mark.physics_invariant
@pytest.mark.parametrize('name', SEVERAL)
def test_a_step_from_the_highest_state_goes_to_the_lowest(name):
    """The high state of a budget with traces, given as the guess, is replaced by the lowest."""
    planet, target, guess = _budgets_of_the_highest_state(name, 1.0, 1.0)
    for options in ({}, dict(p_guess=guess, nguess=1)):
        out = _solve(target, planet, **options)
        _assert_closed(out, target)
        lowest, *others = _several(name)[2]
        assert out['P_surf'] == pytest.approx(lowest, rel=5.0e-3)
        assert out['P_surf'] < 0.95 * min(others)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'h2o, trace, gas, factor',
    [
        (1.0e-9, 0.0, 'H2O', 0.95),
        (1.0e-6, 0.0, 'H2O', 0.95),
        (1.0e-9, 0.0, 'H2O', 5.0),
        (1.0e-6, 1.0e-6, 'N2', 5.0),
        (1.0e-6, 1.0e-6, 'S2', 5.0),
    ],
)
def test_a_state_after_the_last_repair_is_searched_too(h2o, trace, gas, factor, caplog):
    """Out of attempts, the closest state is repaired; the search below it still runs.

    The guess misses 1 trace. For a guess 5 % too low the repair closes H at 1e-6 bar of H2O and
    does not at 1e-9 bar. For one 5 times too high the closest state has no gas of the trace.
    Each has to end at the lowest state, which closes every element.
    """
    planet, target, guess = _budgets_of_the_highest_state('paper 95 kbar', h2o, trace)
    with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
        out = _solve(target, planet, p_guess={**guess, gas: factor * guess[gas]}, nguess=1)
    _assert_closed(out, target)
    assert out['P_surf'] == pytest.approx(95012.0, rel=1.0e-3)
    assert not out['fallback']
    assert not [t for t in caplog.messages if 'No root closes' in t]


@pytest.mark.physics_invariant
def test_the_lowest_state_of_a_hydrogen_budget(monkeypatch):
    """H2O turns into H2 under pressure, so H alone can have 2 states: 19 kbar and 320 kbar."""
    planet, target, guess = _hydrogen_budget()
    out = _solve(target, planet, p_guess=guess, nguess=1)
    _assert_closed(out, target)
    assert out['P_surf'] == pytest.approx(19027.8, rel=1.0e-4)
    monkeypatch.setattr(calsolve, '_lowest_state', lambda sol, *a, **k: sol)
    out = _solve(target, planet, p_guess=guess, nguess=1)
    assert out['P_surf'] == pytest.approx(320.0e3, rel=1.0e-4)


@pytest.mark.physics_invariant
def test_a_state_equal_to_round_off_is_no_lower_state(monkeypatch):
    """A state is searched again only when its pressure is lower by more than 1e-4."""
    planet, carbon, states = _several('paper 95 kbar')
    calls = []
    scan = calsolve._starts_of_lower_states

    def counted(sol, primaries, ddict, target_d):
        p = calsolve.get_partial_pressures(dict(zip(primaries, sol)), ddict)
        calls.append(calsolve.get_total_pressure(p))
        return scan(sol, primaries, ddict, target_d)

    monkeypatch.setattr(calsolve, '_starts_of_lower_states', counted)
    target = {'H': 0.0, 'C': carbon, 'N': 0.0, 'S': 0.0}
    out = _solve(target, planet, p_guess=_guesses(states)[-1], nguess=1)
    assert out['P_surf'] == pytest.approx(states[0], rel=1.0e-3)
    assert 2 <= len(calls) <= 3
    assert all(low < high * (1.0 - 1.0e-4) for high, low in zip(calls, calls[1:]))


@pytest.mark.parametrize(
    'starts, lowest',
    [
        ({291.0: [150.0, 95.0]}, 95.0),  # 2 starts lead to 2 lower states
        ({291.0: [-1.0, 150.0], 150.0: [-1.0, 95.0]}, 95.0),  # a start without a state first
        ({291.0: [291.0 * (1.0 - 1.1e-4)]}, 291.0 * (1.0 - 1.1e-4)),
        ({291.0: [291.0 * (1.0 - 0.9e-4)]}, 291.0),
        ({291.0: [300.0]}, 291.0),
        ({291.0: [80.0, 150.0, 95.0]}, 95.0),  # the state of 80 bar misses its budget
        ({291.0: [80.0]}, 291.0),
    ],
)
def test_the_search_takes_the_lowest_state_of_all_starts(starts, lowest, monkeypatch):
    """States of 1 gas, named by their pressure; the search below a state has the listed starts."""
    monkeypatch.setattr(
        calsolve,
        '_starts_of_lower_states',
        lambda sol, *a: [np.array([p]) for p in starts.get(sol[0], [])],
    )
    monkeypatch.setattr(calsolve, '_log_root', lambda x, *a, **k: x)
    found = calsolve._lowest_state(
        np.array([291.0]),
        ('CO2',),
        ('C',),
        {},
        {'C': 1.0},
        lambda x: (x, np.array([float(x[0] < 90.0)])) if x[0] > 0.0 else None,
        lambda x: {'CO2': x[0]},
        np.array([1.0e-3]),
    )
    assert found.shape == (1,)
    assert found[0] == pytest.approx(lowest, rel=1.0e-12)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('temp, high, lowest', COLD)
def test_a_start_far_below_the_budget_keeps_its_direction(temp, high, lowest):
    """In a cold gas a start of the search can hold 1e-17 of the carbon and still finds the state.

    The budgets are the masses of a gas of ``high`` bar with 1e5 bar of CO2, N2 and S2 fugacity.
    """
    planet = _planet(solubility_laws='paper', M_mantle=1.5e26, radius=1.5e7, gravity=65.0)
    planet |= dict(T_magma=temp, fO2_shift_IW=5.0, fO2_model='hirschmann')

    def fugacities(ln_f):
        return {'H2O': math.exp(ln_f), 'CO2': 1.0e5, 'N2': 1.0e5, 'S2': 1.0e5}

    def excess(ln_f):
        return sum(calsolve.get_partial_pressures(fugacities(ln_f), planet).values()) - high

    gas = fugacities(brentq(excess, 0.0, 150.0, xtol=1.0e-12))
    elements = ('H', 'C', 'N', 'S')
    masses = calsolve.func(list(gas.values()), planet, dict.fromkeys(elements, 0.0))
    target = dict(zip(elements, map(float, masses)))
    guess = calsolve.get_partial_pressures(gas, planet)
    out = _solve(target, planet, p_guess=guess, nguess=1)
    _assert_closed(out, target)
    assert out['P_surf'] == pytest.approx(lowest, rel=1.0e-3)
    assert out['P_surf'] < 0.2 * high


@pytest.mark.physics_invariant
@pytest.mark.parametrize('element', ['H', 'C'])
def test_a_start_is_where_a_budget_is_first_held(element):
    """Below the highest state the scan has 1 start: the first gas that holds the budget.

    The states lie at 19 and 320 kbar (H), and at 95, 150 and 291 kbar (C).
    """
    if element == 'H':
        planet, target, gas = _hydrogen_budget()
    else:
        planet, target, gas = _budgets_of_the_highest_state('paper 95 kbar', 0.0, 0.0)
    primaries = ('H2O', 'CO2', 'N2', 'S2')
    phi = real_gas.fugacity_coefficients(planet['T_magma'], sum(gas.values()))
    sol = np.array([gas[s] * phi[s] for s in primaries])
    with np.errstate(all='raise'):
        starts = list(calsolve._starts_of_lower_states(sol, primaries, planet, target))
    assert len(starts) == 1
    start = starts[0]
    p = calsolve.get_partial_pressures(dict(zip(primaries, start)), planet)
    lowest = {'H': 19027.8, 'C': 95012.0}[element]
    assert lowest < sum(p.values()) < 1.2 * lowest
    assert calsolve.func(start, planet, target)['HC'.index(element)] > 0.0


def test_the_scan_for_a_lower_state_hides_overflows(monkeypatch):
    """A mass that overflows at a trial gas is above its budget and logs no numpy warning."""
    big = np.array([1.0e308, 0.0, 0.0, 0.0])
    monkeypatch.setattr(calsolve, 'func', lambda *a: big * 10.0)
    planet, _, _ = _several('paper 95 kbar')
    with np.errstate(all='raise'):
        starts = list(
            calsolve._starts_of_lower_states(
                np.array([1.0, 1.0e4, 1.0, 1.0]), ('H2O', 'CO2', 'N2', 'S2'), planet, {}
            )
        )
    assert len(starts) == 1  # the first step only
    assert np.all(starts[0] > 0.0)


def test_the_search_gives_its_start_and_limits_to_the_solver(monkeypatch):
    """It starts at ln f of the gas, and at 1e-12 bar for a missing one with a budget.

    The tolerance and the number of evaluations of the solve hold for the search too.
    """
    given = {}

    def root(residual, x, options):
        given.update(options, start=np.exp(x))
        raise ValueError

    monkeypatch.setattr(calsolve.opt, 'root', root)
    x, target = np.array([700.0, 0.0, 3.0]), np.array([1.0, 1.0, 0.0])
    assert calsolve._log_root(x, target, {}, {}, xtol=1.0e-6, nsolve=3000) is None
    assert given['start'] == pytest.approx([700.0, 1.0e-12], rel=1.0e-9)
    assert (given.get('xtol'), given.get('maxfev')) == (1.0e-6, 3000)


def test_a_start_that_runs_to_infinity_ends_without_a_state(monkeypatch):
    """The balance of 1 gas has its root at ln f = 5000; it never gets an infinite fugacity."""
    trials = []

    def balance(x, *args):
        trials.append(x[0])
        return [math.exp(1.0e-3 * (math.log(x[0]) - 5000.0))]

    monkeypatch.setattr(calsolve, 'func', balance)
    one = np.array([1.0])
    assert calsolve._log_root(one, one, {}, {}, xtol=1.0e-6, nsolve=3000) is None
    assert 1.0e10 < max(trials) < math.inf


def test_the_default_laws_and_an_ideal_gas_do_not_look_for_a_lower_state(monkeypatch):
    """The scan runs for 'linear' and 'paper' with a real gas, and for nothing else."""
    calls = []
    monkeypatch.setattr(calsolve, '_lowest_state', lambda sol, *a, **k: calls.append(1) or sol)
    counts = []
    for options in (
        dict(solubility_laws='partial_pressure'),
        dict(solubility_laws='linear', gas_model='ideal'),
        dict(solubility_laws='linear'),
        dict(solubility_laws='paper'),
    ):
        _solve(OCEAN, _planet(**options))
        counts.append(len(calls))
    assert counts[:2] == [0, 0]  # 'partial_pressure', and 'linear' with the ideal gas
    assert counts[2:] == [1, 2]  # 'linear' and 'paper' with the real gas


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


def test_fit_molecular_is_the_default_water_law():
    """Without ``solubility_H2O`` all 3 entry points give the numbers of 'fit_molecular'."""
    pressures = {s + '_initial_bar': 100.0 for s in volatile_species}
    planet = _planet(solubility_laws='paper', **pressures)
    results = []
    for options in (
        {},
        dict(solubility_H2O='fit_molecular'),
        dict(solubility_H2O='fit_hydroxyl'),
    ):
        named = {**planet, **options}
        fixed = _solve(RICH, named)
        budgets = {**RICH, 'O': 5.0e21}
        results.append((fixed, _solve_oxygen(budgets, named), get_target_from_pressures(named)))
    assert results[0] == results[1]
    for default, other, key in zip(results[0], results[2], ('P_surf', 'P_surf', 'H')):
        assert abs(other[key] / default[key] - 1.0) > 5.0e-4


# Highest pressure [bar] of the experiments: Hamilton 1964, Pan 1991, Stanley 2014, Ardia 2013,
# Dasgupta 2022
ENDS = {'H2O': 6.1e3, 'CO2': 1.5e4, 'CO': 3.2e4, 'CH4': 3.0e4, 'N2': 8.2e4}


@pytest.mark.physics_invariant
@pytest.mark.parametrize('gas', ENDS)
def test_the_mark_starts_at_the_end_of_the_data_and_at_the_maximum(gas):
    """1 % below the end of the data there is no mark, 1 % above it mark 1; then mark 2."""
    planet = _planet(solubility_laws='paper', T_magma=2173.0)
    state = {s + '_mol_liquid': 0.0 for s in ('H2O', 'H2', 'CO2', 'CO', 'CH4', 'N2')}
    state |= {gas + '_mol_liquid': 1.0, 'H2O_kg_liquid': 0.0}

    def marks(pressure):
        return calsolve._beyond_the_laws({**state, 'P_surf': pressure}, planet)

    assert marks(0.99 * ENDS[gas]) == {1: [], 2: []}
    assert marks(1.01 * ENDS[gas]) == {1: [gas], 2: []}
    top = {'H2O': 1.565e5, 'CO2': 1.09e5, 'CO': 1.29e5, 'CH4': 4.9e4, 'N2': None}[gas]
    if top is None:  # the law of N2 has no maximum
        assert marks(9.0e5) == {1: [gas], 2: []}
    else:
        assert marks(0.98 * top) == {1: [gas], 2: []}
        assert marks(1.02 * top) == {1: [gas], 2: [gas]}


@pytest.mark.physics_invariant
def test_the_mark_counts_the_h2_of_the_melt():
    """H2O with less than 1 % of the H of the melt, next to H2, does not set the mark."""
    planet = _planet(solubility_laws='paper')
    mol = {s + '_mol_liquid': 0.0 for s in ('H2O', 'H2', 'CO2', 'CO', 'CH4', 'N2')}
    for h2, gases in ((98.0, ['H2O']), (100.0, [])):  # H atoms: 2 of 198 and 2 of 202
        state = {**mol, 'H2O_mol_liquid': 1.0, 'H2_mol_liquid': h2}
        state |= {'H2O_kg_liquid': 1.0, 'P_surf': 7.0e3}
        assert calsolve._beyond_the_laws(state, planet) == {1: gases, 2: []}, h2
    full = {**state, 'H2O_kg_liquid': planet['M_mantle'] * 10.0}
    assert calsolve._beyond_the_laws(full, planet) == {1: [], 2: []}
    inside = {**state, 'H2_mol_liquid': 0.0, 'P_surf': 6.0e3}
    assert calsolve._beyond_the_laws(inside, planet) == {1: [], 2: []}


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'gas, other, atoms',
    [('CO2', 'CO', 1), ('CO', 'CO2', 1), ('CH4', 'CO2', 1), ('CH4', 'H2', 4)],
)
def test_the_mark_counts_atoms_and_not_moles(gas, other, atoms):
    """A gas counts from 1 % of the C of the melt on, or CH4 from 1 % of its H: 4 atoms to 2."""
    planet = _planet(solubility_laws='paper')
    mol = {s + '_mol_liquid': 0.0 for s in ('H2O', 'H2', 'CO2', 'CO', 'CH4', 'N2')}
    # the gas is far below 1 % of the element that is not tested
    mol |= {'H2_mol_liquid': 1.0e3, 'CO2_mol_liquid': 1.0e3, 'P_surf': 3.5e4}
    mol |= {'H2O_kg_liquid': 0.0, gas + '_mol_liquid': 1.0}
    even = 99.0 * atoms / (2 if other == 'H2' else 1)
    for part, counts in ((0.97, True), (1.03, False)):
        found = calsolve._beyond_the_laws({**mol, other + '_mol_liquid': part * even}, planet)
        assert (gas in found[1]) == counts, part
        assert found[2] == [], part  # 35 kbar is below each maximum


def test_the_mark_of_a_gas_of_nitrogen_and_of_water_at_its_largest_content():
    """N2 counts without H and C; H2O at the largest content of its law gives mark 2."""
    planet = _planet(solubility_laws='paper')
    out = _solve({'H': 0.0, 'C': 0.0, 'N': 5.0e23, 'S': 0.0}, planet)
    assert out['P_surf'] > 8.2e4
    assert out['solubility_mark'] == 1
    masses = {s + '_mol_liquid': 0.0 for s in ('H2O', 'H2', 'CO2', 'CO', 'CH4', 'N2')}
    for law in ('fit_molecular', 'fit_hydroxyl'):
        a = paper_laws.water_constants(law)[1]
        half = brentq(
            lambda y: math.log(4 * y * y / (0.95 * (0.05 - 2 * y))) + a + 30.666 * y + 10.3493,
            1.0e-12,
            0.0249999,
            xtol=1.0e-16,
        )  # half of the OH next to 95 % of molecules
        top = 1.0e3 * molar_mass['H2O'] / 36.594 * (0.95 + half) / (0.05 - half)
        for part, gases in ((1.0, ['H2O']), (1 - 5e-10, ['H2O']), (1 - 2e-9, [])):
            melt = {'H2O_mol_liquid': 1.0, 'H2O_kg_liquid': part * top * planet['M_mantle']}
            state = {**masses, **melt, 'P_surf': 9e4}
            found = calsolve._beyond_the_laws(state, {**planet, 'solubility_H2O': law})
            assert found == {1: ['H2O'], 2: gases}, (law, part)


def test_the_warning_names_the_carbon_gases_with_the_linear_laws(caplog):
    """'linear' has no volume term for CO2, CO and CH4; the default has one."""
    texts = {}
    for laws in ('partial_pressure', 'linear'):  # each law has its own line in 1 process
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
            _solve(RICH, _planet(solubility_laws=laws))
        texts[laws] = [t for t in caplog.messages if 'have no volume term' in t]
    assert 'and those of H2O, S2 and the noble gases have' in texts['partial_pressure'][0]
    assert ['3 carbon gases' in t for t in texts['linear']] == [True]
    assert ['3 carbon gases' in t for t in texts['partial_pressure']] == [False]


def test_the_paper_laws_warn_for_a_noble_gas_only(caplog):
    """A noble gas keeps the law of its partial pressure with 'paper', and the log says so."""
    planet = _planet(solubility_laws='paper')
    counts = []
    for options, target in (({}, RICH), ({'He_included': 1}, {**RICH, 'He': 1.0e17})):
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
            _solve(target, {**planet, **options})
        counts.append([t for t in caplog.messages if 'have no volume term' in t])
    assert counts[0] == []
    assert ['laws of the noble gases take partial pressures' in t for t in counts[1]] == [True]


@pytest.mark.parametrize('melt', [-1.0, math.nan, math.inf])
def test_a_dissolved_content_that_is_no_content_is_refused(melt, monkeypatch):
    """A negative, undefined or infinite content of the melt is no result.

    A solve finds no root with it or ends at the check of the masses, which is tested alone.
    """
    pressures = {s + '_initial_bar': 1.0 for s in volatile_species}
    planet = _planet(solubility_laws='paper', **pressures)
    with pytest.raises(RuntimeError, match='no real mass'):
        calsolve._check_melt({'CO2': 1.0, 'H2O': melt}, planet)
    calsolve._check_melt({'CO2': 1.0, 'H2O': 0.0}, planet)
    monkeypatch.setattr('calliope.paper_laws.water_ppmw', lambda *args: melt)
    with pytest.raises(RuntimeError, match='no real mass'):
        get_target_from_pressures(planet)


def test_both_solves_check_the_masses_of_the_melt(monkeypatch):
    """From the state itself as the guess, each solve checks its masses once."""
    planet = _planet(solubility_laws='paper')
    held = _solve(OCEAN, planet)
    guess = {s: held[s + '_bar'] for s in volatile_species}
    calls = []
    monkeypatch.setattr(calsolve, '_check_melt', lambda masses, ddict: calls.append(masses))
    _solve(OCEAN, planet, p_guess=guess)
    budgets = {**OCEAN, 'O': held['O_kg_total']}
    _solve_oxygen(budgets, planet, p_guess={**guess, 'fO2_shift_IW': 1.0})
    assert len(calls) == 2
    assert [c['H2O'] for c in calls] == pytest.approx([held['H2O_kg_liquid']] * 2, rel=1e-4)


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
