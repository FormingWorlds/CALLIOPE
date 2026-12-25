"""Tests for the real gas in `src/calliope/solve.py` (``ddict['gas_model']``).

- Without the key, and with 'ideal', every output is the same number with the same keys.
- Conservation with 'real': each element closes, the partial pressures sum to P_surf, and
  each gas has f = phi(T, P_surf) p.
- The gas reactions hold for the fugacities and not for the partial pressures.
- The oxygen solve gives back the state of the fixed-fO2 solve, from the state of its search
  and from the pressures of an earlier solve.
- Error contract: an unknown model, a temperature outside the range and a pressure above
  1 Mbar stop a solve; marks and warnings name what is extrapolated.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import logging
import math
import re

import numpy as np
import pytest

pytest.importorskip('hypothesis')
from hypothesis import given, settings
from hypothesis import strategies as st

from calliope import real_gas
from calliope import solve as calsolve
from calliope.chemistry import ModifiedKeq
from calliope.constants import volatile_species
from calliope.oxygen_fugacity import DEFAULT_FO2_MODEL
from calliope.solubility import (
    SolubilityCH4,
    SolubilityCO,
    SolubilityCO2,
    SolubilityH2,
    SolubilityH2O,
    SolubilityN2,
    SolubilityNobleGas,
    SolubilityS2,
)
from calliope.solve import (
    equilibrium_atmosphere,
    equilibrium_atmosphere_authoritative_O,
    get_partial_pressures,
    get_target_from_pressures,
)

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

# Budgets [kg]: 2.5 and 0.5 % H in the mantle, 1 Earth ocean, and a gas mainly of S
DEEP = {'H': 1.0e23, 'C': 1.0e22, 'N': 1.0e20, 'S': 1.0e22}
RICH = {'H': 2.0e22, 'C': 1.0e21, 'N': 1.0e19, 'S': 1.0e21}
OCEAN = {'H': 1.55e20, 'C': 1.55e19, 'N': 8.0e18, 'S': 8.0e20}
SULFUR = {'H': 1.0e19, 'C': 1.0e19, 'N': 1.0e19, 'S': 2.0e22}


def _planet(**options):
    """Coupler options of an Earth-size magma ocean at IW+1 with a real gas."""
    planet = {s + '_included': 1 for s in volatile_species}
    planet.update(M_mantle=4.0e24, gravity=9.8, radius=6.4e6, T_magma=2000.0, Phi_global=1.0)
    return {**planet, 'fO2_shift_IW': 1.0, 'gas_model': 'real', **options}


def _solve(target, planet, **options):
    """Result of the fixed-fO2 solve."""
    return equilibrium_atmosphere(target, planet, print_result=False, **options)


def _solve_oxygen(target, planet, **options):
    """Result of the solve that takes the oxygen budget."""
    options = {'print_result': False, 'nguess': 1, **options}
    return equilibrium_atmosphere_authoritative_O(target, planet, **options)


def _pressures(out):
    """Partial pressures [bar] of a result, keyed by gas."""
    return {s: out[s + '_bar'] for s in real_gas.GASES if s + '_bar' in out}


@pytest.fixture(autouse=True)
def _new_process_warnings(monkeypatch):
    """Give each test the real gas warnings of a new process."""
    monkeypatch.setattr(calsolve, '_GAS_WARNED', set())


@pytest.fixture
def set_s2_constants(monkeypatch):
    """Function that sets eps/k [K] and sigma [1e-10 m] of S2 for 1 test."""

    def forget_tables():
        real_gas._table.cache_clear()
        real_gas._pressures.cache_clear()
        real_gas.pressure_at_volume.cache_clear()

    def set_constants(eps, sigma):
        monkeypatch.setitem(real_gas.PAIR, 'S2', (eps, sigma))
        forget_tables()

    yield set_constants
    forget_tables()


def _initial(pressures):
    """Options of the initial partial pressures [bar]; a volatile that is not named has 0."""
    every = dict.fromkeys(volatile_species, 0.0) | pressures
    return {s + '_initial_bar': p for s, p in every.items()}


NOBLE = {'He_included': 1, 'Ar_included': 1}
METAL = dict(
    metal_mass=1.0e24, P_eq=50.0, T_eq=3500.0, dIW_eq=-2.0, w_O_core=0.02, w_Si_core=0.03
)


@pytest.mark.parametrize(
    ('extra', 'target'),
    [({}, {}), ({'solubility_H2': 'basalt_gilmore26'}, {}), (NOBLE, {'He': 1e18, 'Ar': 1e16})],
    ids=['plain', 'hydrogen_law', 'noble_gases'],
)
def test_ideal_gas_is_the_default_with_the_same_numbers(extra, target):
    """Without the key and with 'ideal' both solves give equal outputs, none of them new."""
    planet = _planet(**extra)
    del planet['gas_model']
    target = {**OCEAN, **target}
    first = _solve(target, planet)
    assert first == _solve(target, {**planet, 'gas_model': 'ideal'})
    budgets = {**target, 'O': first['O_kg_total']}
    second = _solve_oxygen(budgets, planet)
    assert second == _solve_oxygen(budgets, {**planet, 'gas_model': 'ideal'})
    new = {k for k in (*first, *second) if 'fugacity' in k or k == 'P_mark'}
    assert not new
    real = _solve(target, {**planet, 'gas_model': 'real'})
    assert set(real) - set(first) == {s + '_fugacity_bar' for s in _pressures(first)} | {
        'P_mark'
    }


@settings(derandomize=True, deadline=None, max_examples=60)
@given(
    value=st.none()
    | st.booleans()
    | st.integers()
    | st.floats()
    | st.lists(st.text(max_size=3), max_size=2)
    | st.text(max_size=6).filter(lambda s: s not in calsolve.GAS_MODELS)
    | st.sampled_from(['Real', 'IDEAL', 'real '])
)
def test_any_other_gas_model_is_refused(value):
    """A value that is not 'ideal' or 'real' stops every entry point before it computes."""
    planet = _planet(gas_model=value, **{s + '_initial_bar': 1.0 for s in volatile_species})
    pin = dict.fromkeys(('H2O', 'CO2', 'N2', 'S2'), 1.0)
    for call in (
        lambda: _solve(OCEAN, planet),
        lambda: _solve_oxygen({**OCEAN, 'O': 1e21}, planet),
        lambda: get_target_from_pressures(planet),
        lambda: get_partial_pressures(pin, planet),
    ):
        with pytest.raises(ValueError, match='gas_model must be one of'):
            call()


@pytest.mark.parametrize('temp', [699.0, 6001.0, math.nan, True])
def test_temperature_outside_the_real_gas_range_is_refused(temp):
    """Both solves and the target from pressures name the range of T_magma."""
    planet = _planet(T_magma=temp, **{s + '_initial_bar': 1.0 for s in volatile_species})
    for call in (
        lambda: _solve(OCEAN, planet),
        lambda: _solve_oxygen({**OCEAN, 'O': 1e21}, planet),
        lambda: get_target_from_pressures(planet),
    ):
        with pytest.raises(ValueError, match='T_magma'):
            call()
    ideal = _solve(OCEAN, _planet(T_magma=6001.0, gas_model='ideal'))
    assert ideal['P_surf'] > 0.0  # the range belongs to the real gas


# Gas reactions: constant, and the power of each gas for 1 molecule of the product
REACTIONS = {
    'H2': ('janaf_H2', 1.0, {'H2O': 1.0}),
    'CO': ('janaf_CO', 1.0, {'CO2': 1.0}),
    'CH4': ('schaefer_CH4', 1.0, {'CO2': 1.0, 'H2': 2.0}),
    'NH3': ('janaf_NH3', 0.5, {'N2': 0.5, 'H2': 1.5}),
    'SO2': ('janaf_SO2', 0.5, {'S2': 0.5, 'O2': 1.0}),
    'H2S': ('janaf_H2S', 0.5, {'S2': 0.5, 'H2': 1.0}),
}


def _reaction_misses(f, temp, shift, buffer=DEFAULT_FO2_MODEL):
    """ln of each product in ``f`` [bar] less that of its mass action law, in logarithms."""
    miss = {}
    for gas, (name, power, parts) in REACTIONS.items():
        ln_f = power * math.log(ModifiedKeq(name, buffer)(temp, shift))
        ln_f += sum(n * math.log(f[s]) for s, n in parts.items())
        miss[gas] = math.log(f[gas]) - ln_f
    return miss


@pytest.mark.physics_invariant
@settings(derandomize=True, deadline=None, max_examples=80)
@given(
    exponents=st.lists(st.floats(-12.0, 5.0), min_size=4, max_size=4),
    temp=st.floats(700.0, 6000.0),
    shift=st.floats(-6.0, 12.0),
    model=st.sampled_from(calsolve.GAS_MODELS),
)
def test_each_reaction_obeys_its_mass_action_law(exponents, temp, shift, model):
    """The 6 products follow from the primaries with the powers of their reactions."""
    planet = calsolve._with_fO2_model(_planet(T_magma=temp, gas_model=model), None)
    pin = {s: 10.0**x for s, x in zip(('H2O', 'CO2', 'N2', 'S2'), exponents)}
    gas = calsolve._gas_reactions(pin, shift, planet)
    assert {s: gas[s] for s in pin} == pin
    for product, miss in _reaction_misses(gas, temp, shift).items():
        assert abs(miss) < 1e-9, product


@pytest.mark.physics_invariant
def test_reactions_hold_where_a_squared_fugacity_is_out_of_range():
    """SO2 has its equilibrium where f(S2) f(O2)**2 of a trial state is above 1e308 bar3."""
    planet = calsolve._with_fO2_model(_planet(T_magma=700.0), None)
    pin = {'H2O': 1.0, 'CO2': 1.0, 'N2': 1.0, 'S2': 1.0e95}
    f = calsolve._gas_reactions(pin, 118.0, planet)
    assert math.log10(f['S2']) + 2.0 * math.log10(f['O2']) + 46.0 > 308.3  # 1e46: constant
    assert abs(_reaction_misses(f, 700.0, 118.0)['SO2']) < 1e-9


def test_a_negative_trial_fugacity_forms_no_gas():
    """A trial value below 0 of H2O, N2 or S2 gives 0 of each gas that forms from it."""
    planet = calsolve._with_fO2_model(_planet(), None)
    ones = dict.fromkeys(('H2O', 'CO2', 'N2', 'S2'), 1.0)
    products = {'H2O': ('H2', 'NH3', 'H2S'), 'N2': ('NH3',), 'S2': ('SO2', 'H2S')}
    for start, gases in products.items():
        found = calsolve._gas_reactions({**ones, start: -1.0}, 1.0, planet)
        assert [found[s] for s in (start, *gases)] == [0.0] * (1 + len(gases))
        assert found['CO'] > 0.0


@pytest.mark.physics_invariant
def test_the_melt_holds_what_the_laws_give_for_the_partial_pressures():
    """Each dissolved mass is that of its law at the partial pressure, not at the fugacity."""
    options = {'solubility_H2': 'basalt_gilmore26', 'fO2_shift_IW': -1.0, **NOBLE}
    out = _solve({**RICH, 'C': 1.0e22, 'He': 1e19, 'Ar': 1e17}, _planet(**options))
    total, temp = out['P_surf'], 2000.0
    laws = {
        'H2O': SolubilityH2O(),
        'CO2': lambda p: SolubilityCO2()(p, temp),
        'CO': lambda p: SolubilityCO()(p, total),
        'CH4': lambda p: SolubilityCH4()(p, total),
        'N2': lambda p: SolubilityN2('dasgupta')(p, total, temp, -1.0),
        'S2': lambda p: SolubilityS2(fO2_model=out['fO2_model'])(p, temp, -1.0),
        'H2': lambda p: SolubilityH2('basalt_gilmore26')(p, total, temp),
        'He': SolubilityNobleGas('He'),
        'Ar': SolubilityNobleGas('Ar'),
    }
    assert total > 5.0e3
    for gas, law in laws.items():
        held = law(out[gas + '_bar']) * 1e-6 * 4.0e24  # ppmw of the melt to kg
        assert out[gas + '_kg_liquid'] == pytest.approx(held, rel=1e-9), gas
        assert abs(law(out[gas + '_fugacity_bar']) * 4.0e18 / held - 1.0) > 0.02, gas


@pytest.mark.physics_invariant
@pytest.mark.parametrize('target', [RICH, OCEAN, SULFUR], ids=['hydrogen', 'ocean', 'sulfur'])
@pytest.mark.parametrize('shift', [-3.0, 1.0, 5.0], ids='IW{:+.0f}'.format)
def test_real_gas_closes_budgets_pressures_and_reactions(target, shift):
    """Elements close to 1e-5, sum p = P_surf, f = phi p, and the reactions relate fugacities."""
    planet = _planet(fO2_shift_IW=shift, solubility_H2='basalt_gilmore26')
    out = _solve(target, planet)
    for e, budget in target.items():
        assert out[e + '_kg_atm'] + out[e + '_kg_liquid'] == pytest.approx(budget, rel=1e-5)
    p = _pressures(out)
    assert sum(p.values()) == pytest.approx(out['P_surf'], rel=1e-12)
    weight = out['M_atm'] * planet['gravity'] / (4.0 * math.pi * planet['radius'] ** 2)
    assert weight * 1e-5 == pytest.approx(out['P_surf'], rel=1e-9)  # Pa to bar
    phi = real_gas.fugacity_coefficients(2000.0, out['P_surf'])
    for s in p:
        assert out[s + '_fugacity_bar'] == pytest.approx(phi[s] * p[s], rel=1e-9)
    f = {s: out[s + '_fugacity_bar'] for s in p}
    for product, miss in _reaction_misses(f, 2000.0, shift).items():
        assert abs(miss) < 1e-9, product
    if out['P_surf'] > 1.0e4:  # with pressures in place of f each reaction is off
        assert min(abs(v) for v in _reaction_misses(p, 2000.0, shift).values()) > 0.02


@pytest.mark.physics_invariant
def test_thin_real_gas_is_the_ideal_one():
    """At 1 bar both models agree to 1e-3 in every pressure; at 30 kbar they do not."""
    planet = _planet(Phi_global=0.0)
    column = 4.0 * math.pi * planet['radius'] ** 2 / planet['gravity'] * 1e5  # kg per bar
    thin = {'H': 0.02 * column, 'C': 0.1 * column, 'N': 0.1 * column, 'S': 0.1 * column}

    def miss(scale):
        target = {e: scale * m for e, m in thin.items()}
        real, ideal = (_solve(target, {**planet, 'gas_model': g}) for g in ('real', 'ideal'))
        return max(abs(_pressures(real)[s] / p - 1.0) for s, p in _pressures(ideal).items())

    assert miss(1.0) < 1e-3
    assert miss(3.0e4) > 0.05


@pytest.mark.physics_invariant
@pytest.mark.parametrize('temp', [4000.0, 1500.0])
def test_oxygen_solve_gives_back_the_state_of_the_fixed_solve(temp, monkeypatch):
    """The O of a state solved at IW+1 leads back to its pressure and offset without a guess.

    The search hands its state to the last step as fugacities; handed over as pressures the
    1 allowed attempt fails, or a second search has to repair it.
    """
    planet = _planet(T_magma=temp, solubility_H2='basalt_gilmore26')
    fixed = _solve(DEEP, planet)
    budgets = {**DEEP, 'O': fixed['O_kg_total']}
    out = _solve_oxygen(budgets, planet)
    assert out['fO2_shift_derived'] == pytest.approx(1.0, abs=1e-3)
    assert out['P_surf'] == pytest.approx(fixed['P_surf'], rel=1e-4) and out['P_surf'] > 1e4
    phi = real_gas.fugacity_coefficients(temp, out['P_surf'])
    start = calsolve._warm_start_authoritative_O(
        budgets, calsolve._with_fO2_model(planet, None), 1.0, {}, None
    )
    for value, s in zip(start, ('H2O', 'CO2', 'N2', 'S2')):
        assert value == pytest.approx(phi[s] * out[s + '_bar'], rel=1e-2)
        assert abs(math.log(phi[s])) > 0.2


@pytest.mark.physics_invariant
def test_pressures_of_an_earlier_solve_are_a_start(monkeypatch):
    """Given its own pressures, each solve returns the same state without a new search.

    At IW-3 the CO2 law is below its maximum; above it, each solve searches a lower state.
    """
    planet = _planet(fO2_shift_IW=-3.0, **NOBLE)
    target = {**RICH, 'He': 1e19, 'Ar': 1e17}
    fixed = _solve(target, planet)
    budgets = {**target, 'O': fixed['O_kg_total']}

    def no_search(*args, **kwargs):
        raise AssertionError('a start was searched')

    monkeypatch.setattr(calsolve, '_log_pressure_start', no_search)
    guess = _pressures(fixed)
    assert _solve(target, planet, p_guess=guess, nguess=1)['P_surf'] == pytest.approx(
        fixed['P_surf'], rel=1e-6
    )
    again = _solve_oxygen(budgets, planet, p_guess=guess, fO2_hint=-3.0)
    assert again['P_surf'] == pytest.approx(fixed['P_surf'], rel=1e-5)
    assert again['fO2_shift_derived'] == pytest.approx(-3.0, abs=1e-3)


@pytest.mark.physics_invariant
@settings(derandomize=True, deadline=None, max_examples=60)
@given(
    exponents=st.lists(st.floats(-20.0, 5.0), min_size=16, max_size=16),
    temp=st.floats(700.0, 6000.0),
)
def test_a_full_guess_becomes_its_fugacities(exponents, temp):
    """The start of a solve is phi(T, sum p) p of each unknown, and the offset stays as it is."""
    guess = {s: 10.0**x for s, x in zip(real_gas.GASES, exponents)} | {'fO2_shift_IW': 2.5}
    names = ('H2O', 'CO2', 'N2', 'S2', 'fO2_shift_IW', 'Xe')
    values = tuple(guess[n] for n in names)
    planet = _planet(T_magma=temp)
    start = calsolve._guess_as_unknowns(values, names, guess, planet)
    phi = real_gas.fugacity_coefficients(temp, sum(guess[s] for s in real_gas.GASES))
    back = real_gas.partial_pressures({s: guess[s] * phi[s] for s in phi}, temp)
    assert start[4] == guess['fO2_shift_IW']
    for name, value in zip(names, start):
        if name != 'fO2_shift_IW':
            assert value == pytest.approx(phi[name] * guess[name], rel=1e-12)
            assert back[name] == pytest.approx(guess[name], rel=1e-9)
    assert (
        calsolve._guess_as_unknowns(values, names, guess, {**planet, 'gas_model': 'ideal'})
        == values
    )


def test_a_negative_pressure_in_the_guess_counts_as_0():
    """phi of the start is that at the sum of the pressures above 0."""
    guess = {'H2O': 900.0, 'CO2': 100.0, 'N2': 0.0, 'S2': 0.0, 'H2': -500.0}
    names = ('H2O', 'CO2', 'N2', 'S2')
    values = tuple(guess[n] for n in names)
    start = calsolve._guess_as_unknowns(values, names, guess, _planet())
    phi = real_gas.fugacity_coefficients(2000.0, 1000.0)
    assert start == pytest.approx([phi[n] * guess[n] for n in names], rel=1e-12)
    assert phi['CO2'] / real_gas.fugacity_coefficients(2000.0, 500.0)['CO2'] > 1.05


@pytest.mark.parametrize('bad', [math.nan, math.inf, '3', True, None])
def test_a_bad_pressure_of_any_gas_in_the_guess_is_refused(bad):
    """A real gas reads every gas of the guess, so each must be a finite number."""
    guess = {**dict.fromkeys(('H2O', 'CO2', 'N2', 'S2'), 10.0), 'H2': bad}
    with pytest.raises(ValueError, match=r"p_guess\['H2'\] must be a finite real number"):
        _solve(OCEAN, _planet(), p_guess=guess)
    assert _solve(OCEAN, _planet(gas_model='ideal'), p_guess=guess)['P_surf'] > 0.0


@pytest.mark.physics_invariant
@pytest.mark.parametrize('scale', [1e-3, 1.0, 30.0], ids=['1_bar', '1_kbar', '30_kbar'])
def test_target_from_pressures_leads_back_to_them(scale):
    """The budgets of given partial pressures give a solve with these partial pressures."""
    primaries = {'H2O': 600.0, 'CO2': 300.0, 'N2': 50.0, 'S2': 1.0, 'He': 20.0}
    pressures = {s: scale * p for s, p in primaries.items()}
    planet = _planet(He_included=1, fO2_shift_IW=5.0, **_initial(pressures))
    target = get_target_from_pressures(planet)
    out = _solve(target, planet)
    for s, p in pressures.items():
        assert out[s + '_bar'] == pytest.approx(p, rel=1e-3), s
    assert out['P_surf'] > sum(pressures.values())  # the reactions add H2, CO and SO2


def test_initial_pressures_above_the_limit_are_refused():
    """A sum above 1 Mbar has no real gas, whether the primaries or their products reach it."""
    planet = _planet(fO2_shift_IW=-3.0)
    for bar in (9.0e5, 1.1e6):
        with pytest.raises(
            RuntimeError, match='no total pressure up to the limit of 1e.06 bar'
        ):
            get_target_from_pressures({**planet, **_initial({'H2O': bar})})
    assert get_target_from_pressures({**planet, **_initial({'H2O': 300.0})})['H'] > 0.0


@pytest.mark.parametrize(('total', 'refused'), [(0.9999e6, False), (1.0005e6, True)])
def test_the_limit_holds_for_the_total_with_the_gases_that_form(total, refused):
    """Primaries below 1 Mbar are refused when O2 of the buffer lifts the total above it."""
    planet = calsolve._with_fO2_model(_planet(fO2_shift_IW=32.0), None)
    phi = real_gas.fugacity_coefficients(2000.0, total)
    start = {'H2O': 0.0, 'CO2': 0.0, 'N2': 0.0, 'S2': 1.0e3}
    f = calsolve._gas_reactions({s: phi[s] * p for s, p in start.items()}, 32.0, planet)
    start['N2'] = total - sum(f[s] / phi[s] for s in f)
    assert 0.0 < sum(start.values()) < 0.99 * real_gas.P_LIMIT
    if refused:
        with pytest.raises(RuntimeError, match='no total pressure up to the limit'):
            calsolve._fugacities_at(start, planet)
    else:
        found = calsolve._fugacities_at(start, planet)
        assert found['N2'] == pytest.approx(phi['N2'] * start['N2'], rel=1e-6)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    ('pressures', 'temp', 'shift'),
    [
        ({'H2O': 795.7}, 2000.0, -3.0),
        ({'H2O': 2.5e5, 'CO2': 5.0e4, 'N2': 1.0, 'S2': 1.0}, 1500.0, 16.5),
        ({'H2O': 2.5e5, 'CO2': 5.0e4, 'N2': 1.0, 'S2': 1.0}, 700.0, 32.0),
        ({'N2': 499.90613772887394}, 700.0, -10.0),
        ({'N2': 1.0e6}, 2000.0, -10.0),
    ],
    ids=['2_close_totals', 'narrow_1500_K', 'narrow_700_K', 'no_products', 'at_the_limit'],
)
def test_initial_pressures_have_the_lowest_total_pressure(pressures, temp, shift):
    """The gas holds the given pressures, at the first total where its parts sum to it."""
    planet = calsolve._with_fO2_model(_planet(T_magma=temp, fO2_shift_IW=shift), None)
    given_p = dict.fromkeys(('H2O', 'CO2', 'N2', 'S2'), 0.0) | pressures
    gas = get_partial_pressures(calsolve._fugacities_at(given_p, planet), planet)
    for s, p in given_p.items():
        assert gas[s] == pytest.approx(p, rel=1e-9), s
    total, low = sum(gas.values()), sum(given_p.values())
    assert total <= real_gas.P_LIMIT * (1.0 + 1e-9)

    def parts(p_total):
        phi = real_gas.fugacity_coefficients(temp, p_total)
        f = calsolve._gas_reactions({s: p * phi[s] for s, p in given_p.items()}, shift, planet)
        return sum(f[s] / phi[s] for s in f)

    if total > low * (1.0 + 1e-6):
        grid = np.geomspace(low, total * (1.0 - 1e-6), 2000)
        assert all(parts(p) > p for p in grid)


def test_initial_pressures_of_secondary_gases_alone_hold_no_budget():
    """10 bar of H2 without H2O, CO2, N2 and S2 adds nothing to a budget, with either model."""
    for model in calsolve.GAS_MODELS:
        planet = _planet(gas_model=model)
        budget = get_target_from_pressures({**planet, **_initial({'H2': 10.0})})
        assert budget == {'H': 0.0, 'C': 0.0, 'N': 0.0, 'S': 0.0}
        water = get_target_from_pressures({**planet, **_initial({'H2O': 10.0})})
        both = get_target_from_pressures({**planet, **_initial({'H2O': 10.0, 'H2': 10.0})})
        assert water['H'] > 0.0 and both == water


@pytest.mark.parametrize('gas', ['H2O', 'N2', 'He'])
@pytest.mark.parametrize('bad', [math.nan, math.inf, -1.0, '3', True, 1.0 + 0.0j])
def test_a_bad_initial_pressure_is_named(gas, bad):
    """A real gas refuses each primary pressure that is not a finite number >= 0."""
    planet = _planet(He_included=1, **_initial({'CO2': 500.0, 'He': 1.0, gas: bad}))
    with pytest.raises((ValueError, TypeError), match=f'{gas}_initial_bar'):
        get_target_from_pressures(planet)


def test_a_total_pressure_above_the_limit_stops_both_solves():
    """The message names the pressure and the limit of 1 Mbar; an offset above it is refused."""
    huge = {e: 60.0 * m for e, m in DEEP.items()}  # 1.4 Mbar, which a melt could still hold
    planet = _planet()
    refused = r'total pressure of \S+ bar at 2000 K is above the limit of 1e.06 bar'
    with pytest.raises(RuntimeError, match=refused):
        _solve(huge, planet)
    with pytest.raises(RuntimeError, match=refused):
        _solve_oxygen({**huge, 'O': 1.0e24}, planet)
    # O of 1.3 Mbar: the gas holds less at the offset of O2 at 1 Mbar, and the melt no O2
    with pytest.raises(RuntimeError, match='no state found .*O2 at the limit of 1e.06 bar'):
        _solve_oxygen({**OCEAN, 'O': 7.0e24}, _planet())
    with pytest.raises(RuntimeError, match=r'no state found .* and IW\+[\d.]+: gas and melt'):
        _solve_oxygen({**OCEAN, 'O': 7.0e25}, _planet(gas_model='ideal'))
    ceiling = calsolve._fO2_shift_ceiling(planet)
    with pytest.raises(RuntimeError, match='above the limit of 1e.06 bar'):
        _solve(OCEAN, _planet(fO2_shift_IW=ceiling + 0.1))
    # f of O2 at 1 Mbar is far above its pressure, so the offset is far above that of 1 Mbar
    ideal = calsolve._fO2_shift_ceiling({**planet, 'gas_model': 'ideal'})
    phi = real_gas.fugacity_coefficients(2000.0, 1.0e6)['O2']
    assert ceiling - ideal == pytest.approx(math.log10(phi) - 1.0, rel=1e-9) and phi > 100.0


BIG = {'M_mantle': 4.0e25, 'gravity': 20.0, 'radius': 1.3e7}  # 10 Earth masses


@pytest.mark.timeout(180)  # 4 s on a fast machine, above 60 s on a slow one with coverage
@pytest.mark.parametrize('metal', [{}, METAL], ids=['no_metal', 'metal'])
@pytest.mark.parametrize(
    ('scale', 'planet'),
    [
        (200.0, {}),
        (1.0e3, {'T_magma': 3500.0}),
        (400.0, BIG),
        (400.0, {**BIG, 'T_magma': 1600.0}),
    ],
    ids=['5_Mbar', '23_Mbar', 'large_melt', 'large_cool_melt'],
)
def test_a_budget_far_above_the_limit_is_named_too(scale, planet, metal):
    """Budgets of 5 and 23 Mbar stop with a pressure and the limit in the first attempts."""
    target = {e: scale * m for e, m in DEEP.items()}
    planet = _planet(**planet, **metal)
    area = 4.0 * math.pi * planet['radius'] ** 2
    column = sum(target.values()) * planet['gravity'] / area * 1e-5  # Pa to bar
    for call in (
        lambda: _solve(target, planet, nguess=1),
        lambda: _solve_oxygen({**target, 'O': 1.0e23}, planet),
    ):
        with pytest.raises(RuntimeError, match=r'\S+ bar.* limit of 1e.06') as error:
            call()
        found = re.search(r'(?:pressure of|weigh) (\S+) bar', str(error.value))[1]
        assert 0.7 * column < float(found) < 1.01 * column


@pytest.mark.parametrize('oxygen', [False, True], ids=['fixed_fO2', 'oxygen_budget'])
def test_a_state_above_10_mbar_names_the_limit(oxygen):
    """12 Mbar of CO2 over a melt of 17 Earth masses: more than an ideal gas may have."""
    target = {'H': 1e20, 'C': 5.5e25, 'N': 1e20, 'S': 1e20}
    planet = _planet(M_mantle=1.0e26, gravity=20.0, radius=1.3e7)
    solve = _solve_oxygen if oxygen else _solve
    target = {**target, 'O': 1.4e26} if oxygen else target
    with pytest.raises(RuntimeError, match=r'\S+e.07 bar.* limit of 1e.06 bar'):
        solve(target, planet, nguess=1)


@pytest.mark.parametrize(('scale', 'refused'), [(0.95, False), (1.05, True)])
def test_the_limit_is_1_mbar(scale, refused):
    """A column of N2 of 0.95 Mbar is a result and one of 1.05 Mbar is not."""
    planet = _planet(Phi_global=0.0, fO2_shift_IW=0.0)
    per_bar = 4.0 * math.pi * planet['radius'] ** 2 / planet['gravity'] * 1e5  # kg
    target = {'H': 0.0, 'C': 0.0, 'N': scale * 1.0e6 * per_bar, 'S': 0.0}
    if refused:
        with pytest.raises(RuntimeError, match='limit of 1e.06 bar'):
            _solve(target, planet)
    else:
        assert _solve(target, planet)['P_surf'] == pytest.approx(scale * 1.0e6, rel=2e-3)


def test_a_state_at_the_limit_does_not_fail_for_its_last_digits():
    """The total pressure may lie above 1 Mbar by less than 1e-6 of it."""
    state = {'P_surf': real_gas.P_LIMIT * (1.0 + 5.0e-7), 'P_mark': 2, 'S2_bar': 0.0}
    assert calsolve._check_real_gas(state, _planet()) is None
    state['P_surf'] = real_gas.P_LIMIT * (1.0 + 2.0e-6)
    with pytest.raises(RuntimeError, match='above the limit of 1e.06 bar'):
        calsolve._check_real_gas(state, _planet())


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    ('target', 'planet'),
    [
        (
            {**OCEAN, 'H': 1.2e25},
            dict(T_magma=4000.0, fO2_shift_IW=-4.0, solubility_H2='basalt_gilmore26'),
        ),
        ({**OCEAN, 'N': 1.2e25}, {}),
    ],
    ids=['hydrogen', 'nitrogen'],
)
def test_a_melt_that_holds_more_than_its_own_mass_is_solved(target, planet):
    """Budgets of 3 melt masses, most of them dissolved, give a state far below 1 Mbar."""
    out = _solve(target, _planet(**planet), nguess=1)
    for e, budget in target.items():
        assert out[e + '_kg_atm'] + out[e + '_kg_liquid'] == pytest.approx(budget, rel=1e-5)
    assert out['P_surf'] < 0.3 * real_gas.P_LIMIT
    assert max(out['H_kg_liquid'], out['N_kg_liquid']) > 2.0 * 4.0e24


@pytest.mark.parametrize('oxygen', [False, True], ids=['fixed_fO2', 'oxygen_budget'])
def test_a_heavy_budget_without_a_state_stops_before_the_random_starts(oxygen, monkeypatch):
    """Without a state, budgets above 1 Mbar plus the mass of melt and metal end the solve."""
    planet = _planet(metal_mass=1.0e24, _metal_D={}, Phi_global=0.5)
    per_bar = 4.0 * math.pi * planet['radius'] ** 2 / planet['gravity'] * 1e5  # kg
    most = real_gas.P_LIMIT * per_bar + 0.5 * planet['M_mantle'] + planet['metal_mass']
    draws = []

    def draw(*args, **kwargs):
        draws.append(1)
        raise _Reached

    monkeypatch.setattr(calsolve.opt, 'fsolve', lambda f, x0, **kw: (x0, {}, 5, 'stopped'))
    monkeypatch.setattr(calsolve, '_log_pressure_start', lambda *args: np.ones(4))
    monkeypatch.setattr(calsolve, '_warm_start_authoritative_O', lambda *args: np.ones(5))
    monkeypatch.setattr(calsolve, 'get_initial_pressures', draw)
    monkeypatch.setattr(calsolve, 'get_initial_pressures_with_fO2', draw)
    monkeypatch.setattr(calsolve, '_checked_state', lambda *args: None)

    def solve(share, **options):
        target = {'H': 0.4 * most, 'C': (share - 0.4) * most, 'N': 0.0, 'S': 0.0}
        call = _solve_oxygen if oxygen else _solve
        target = {**target, 'O': 0.0} if oxygen else target
        return call(target, {**planet, **options}, nguess=5)

    with pytest.raises(_Reached):
        solve(0.99)
    with pytest.raises(RuntimeError, match=r'no state found, .* weigh 1.0\S* bar, .* 1e.06'):
        solve(1.01)
    with pytest.raises(_Reached):
        solve(2.0, gas_model='ideal')
    assert len(draws) == 2


def test_marks_and_warnings_name_the_extrapolation_once(caplog):
    """P_mark is 0, 1 and 2 below 50, below 400 and above 400 kbar; each kind warns 1 time."""
    planet = _planet(Phi_global=0.0)
    cold = _planet(Phi_global=0.0, T_magma=900.0, fO2_shift_IW=0.0)
    states = [
        ({e: k * m for e, m in DEEP.items()}, planet) for k in (0.1, 1.0, 1.0, 20.0, 20.0)
    ]
    marks, counts, texts = [], [], []
    with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
        for target, options in [*states, (OCEAN, cold), (OCEAN, cold)]:
            marks.append(_solve(target, options)['P_mark'])
            texts = [r.getMessage() for r in caplog.records if 'gas_model' in r.getMessage()]
            counts.append(len(texts))
    assert marks == [0, 1, 1, 2, 2, 0, 0]
    assert counts == [0, 1, 1, 2, 2, 3, 3]
    for text, part in zip(texts, ('extrapolated', 'constant volume', 'phi of S2')):
        assert part in text


def test_a_real_gas_over_melt_warns_once_of_the_solubility_laws(caplog):
    """1 line per process names the laws that lack a volume term; none without melt."""
    frozen = _planet(Phi_global=0.0)
    counts = []
    with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
        for planet in (_planet(gas_model='ideal'), frozen, _planet(), _planet()):
            _solve(OCEAN, planet)
            texts = [t for t in caplog.messages if 'volume term' in t]
            counts.append(len(texts))
    assert counts == [0, 0, 1, 1]
    for part in ("gas_model 'real'", 'partial pressures', 'H2O, S2 and the noble gases'):
        assert part in texts[0]


# Other constants eps/k [K], sigma [1e-10 m] of S2: Svehla (1962), and his eps/k from the
# boiling point of sulfur with sigma from its critical volume
S2_SETS = {'svehla': (847.0, 4.519), 'boiling_point': (847.0, 3.9)}
# The 8 of 92 planets whose pressure moves by more than 2 % with one of these sets: M_mantle
# [kg], gravity [m/s2], radius [m], IW offset, kg of H, C, N, S, He, and both shifts
S2_PLANETS = {
    '194_kbar': (
        (5.375e25, 20.13, 1.407e7, -6.0),
        (2.15e24, 5.375e20, 5.375e20, 5.375e23, 8.148e23),
        (0.2044, -0.0001),
    ),
    '40_kbar': (
        (1.792e25, 26.0, 1.238e7, 6.0),
        (1.792e20, 1.792e20, 1.792e20, 1.792e23, 6.79e19),
        (0.1768, 0.0168),
    ),
    '12_kbar': (
        (2.788e25, 23.91, 1.282e7, 1.885),
        (1.184e23, 2.963e21, 3.881e20, 7.382e22, 4.487e22),
        (0.0202, 0.0031),
    ),
    '8.0_kbar': (
        (6.098e24, 10.35, 8.237e6, 4.617),
        (3.969e20, 5.527e21, 4.168e20, 2.883e22, 1.504e20),
        (0.0420, 0.0126),
    ),
    '6.4_kbar': (
        (3.747e24, 11.82, 7.929e6, 4.617),
        (2.439e20, 3.396e21, 2.561e20, 1.772e22, 9.244e19),
        (0.0229, 0.0080),
    ),
    '6.2_kbar': (
        (3.541e24, 11.52, 7.809e6, 4.617),
        (2.305e20, 3.209e21, 1.19e21, 1.674e22, 8.736e19),
        (0.0202, 0.0072),
    ),
    '6.1_kbar': (
        (3.541e24, 11.52, 7.809e6, 4.617),
        (2.305e20, 3.209e21, 2.42e20, 1.674e22, 8.736e19),
        (0.0203, 0.0073),
    ),
    '6.1_kbar_less_h': (
        (3.541e24, 11.52, 7.809e6, 4.617),
        (1.537e20, 3.209e21, 2.42e20, 1.674e22, 5.824e19),
        (0.0204, 0.0074),
    ),
}


@pytest.mark.parametrize('name', S2_PLANETS)
def test_constants_of_s2_miss_the_limit_of_2_percent(name, set_s2_constants):
    """8 of 92 planets move by more than 2 % in pressure with other constants of S2.

    The limit is missed: this pins the size of the miss, it does not accept it.
    """
    options, masses, change = S2_PLANETS[name]
    planet = _planet(
        **dict(zip(('M_mantle', 'gravity', 'radius', 'fO2_shift_IW'), options)),
        **dict(T_magma=2173.0, He_included=1, solubility_H2='basalt_gilmore26'),
        fO2_model='hirschmann',
    )
    target = dict(zip(('H', 'C', 'N', 'S', 'He'), masses))
    pressure = _solve(target, planet)['P_surf']
    assert pressure == pytest.approx(1.0e3 * float(name.split('_')[0]), rel=0.03)
    moved = []
    for constants in S2_SETS.values():
        set_s2_constants(*constants)
        moved.append(_solve(target, planet)['P_surf'] / pressure - 1.0)
    assert moved == pytest.approx(change, abs=1.0e-3)
    assert moved[0] > 0.02 > abs(moved[1])


@pytest.mark.physics_invariant
def test_real_gas_with_a_metal_reservoir_closes():
    """Gas, melt and metal hold each budget, and the state has its fugacities."""
    out = _solve(RICH, _planet(**METAL))
    for e in ('H', 'C', 'N', 'S'):
        total = out[e + '_kg_atm'] + out[e + '_kg_liquid'] + out[e + '_kg_core']
        assert total == pytest.approx(RICH[e], rel=2e-4)
    assert out['H_kg_core'] > 0.0
    phi = real_gas.fugacity_coefficients(2000.0, out['P_surf'])
    assert out['H2_fugacity_bar'] == pytest.approx(phi['H2'] * out['H2_bar'], rel=1e-9)
    budgets = {**RICH, 'O': out['O_kg_total']}
    again = _solve_oxygen(budgets, _planet(**METAL), nguess=3)
    assert again['P_surf'] == pytest.approx(out['P_surf'], rel=1e-3)


def test_a_metal_loop_that_does_not_settle_stops_with_an_error():
    """H in the metal alternates between 17.1 and 16.4 % of its mass: an error, not a state."""
    budgets = {'H': 2.0e23, 'C': 2.0e22, 'N': 2.0e20, 'S': 2.0e22, 'O': 2.71e23}
    with pytest.raises(RuntimeError, match='metal composition did not converge in 30 passes'):
        _solve_oxygen(budgets, _planet(T_magma=3000.0, **METAL), nguess=3)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(('sulfur', 'heavy'), [(2.0e25, True), (5.0e24, False)])
def test_a_metal_without_iron_names_the_limit_of_a_heavy_budget(sulfur, heavy):
    """Where S takes the place of all iron, a budget above 1 Mbar is named, a lighter one not."""
    target = {**OCEAN, 'S': sulfur}
    planet = _planet(**METAL, fO2_shift_IW=-4.0)
    free = sum(target.values()) - planet['M_mantle'] - planet['metal_mass']  # kg above both
    column = free * planet['gravity'] / (4.0 * math.pi * planet['radius'] ** 2) * 1e-5  # bar
    assert (column > real_gas.P_LIMIT) == heavy
    named = (RuntimeError, 'weigh .* limit of 1e.06') if heavy else (ValueError, 'no iron left')
    with pytest.raises(named[0], match=named[1]):
        _solve(target, planet, nguess=1)
    with pytest.raises(ValueError, match='no iron left'):
        _solve(target, {**planet, 'gas_model': 'ideal'}, nguess=1)


def test_the_metal_loop_starts_from_the_pressures_of_all_gases(monkeypatch):
    """Each pass after the first gives the solve the partial pressure of every gas.

    With the primaries alone the total pressure, and so phi of the start, is too low.
    """
    seen = []
    as_unknowns = calsolve._guess_as_unknowns

    def record(guess, names, p_guess, ddict):
        seen.append((guess, p_guess))
        return as_unknowns(guess, names, p_guess, ddict)

    monkeypatch.setattr(calsolve, '_guess_as_unknowns', record)
    out = _solve({**RICH, 'He': 1.0e19}, _planet(He_included=1, **METAL))
    assert seen[0] == (None, None) and len(seen) > 2
    for _, p_guess in seen[1:]:
        assert set(p_guess) == {*volatile_species, 'He'}
    assert sum(seen[-1][1].values()) == pytest.approx(out['P_surf'], rel=1e-3)


@pytest.mark.timeout(180)
@pytest.mark.parametrize('oxygen', [False, True], ids=['fixed_fO2', 'oxygen_budget'])
def test_a_metal_solve_warns_and_stops_like_any_other(oxygen, caplog):
    """With a metal both solves log the extrapolation 1 time and refuse a state above 1 Mbar."""

    def solve(scale, oxygen_kg):
        target = {e: scale * m for e, m in DEEP.items()}
        if not oxygen:
            return _solve(target, _planet(**METAL), nguess=3)
        return _solve_oxygen({**target, 'O': oxygen_kg}, _planet(**METAL), nguess=3)

    with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
        assert solve(10.0, 1.555e23)['P_mark'] == 1
    texts = [r.getMessage() for r in caplog.records if 'extrapolated' in r.getMessage()]
    assert len(texts) == 1
    with pytest.raises(RuntimeError, match=r'total pressure of \S+ bar .* limit of 1e.06 bar'):
        solve(60.0, 3.0e23)


@pytest.mark.physics_invariant
def test_a_start_may_have_a_fugacity_above_the_pressure_limit(monkeypatch):
    """At 400 kbar f of the gas is above 1e9 bar, and the first attempt from it succeeds."""
    planet = _planet(Phi_global=0.0)
    target = {e: 20.0 * m for e, m in DEEP.items()}
    fixed = _solve(target, planet)
    assert (
        max(calsolve._solver_unknowns(fixed, planet).values()) > 100.0 * calsolve.P_CEILING_BAR
    )

    def no_search(*args, **kwargs):
        raise AssertionError('a start was searched')

    monkeypatch.setattr(calsolve, '_log_pressure_start', no_search)
    guess = _pressures(fixed)
    again = _solve(target, planet, p_guess=guess, nguess=1)
    assert again['P_surf'] == pytest.approx(fixed['P_surf'], rel=1e-5)
    budgets = {**target, 'O': fixed['O_kg_total']}
    oxygen = _solve_oxygen(budgets, planet, p_guess=guess, fO2_hint=1.0)
    assert oxygen['P_surf'] == pytest.approx(fixed['P_surf'], rel=1e-5)


class _Reached(Exception):
    """Carries the bounds that the second solver was given."""


@pytest.mark.parametrize('oxygen', [False, True], ids=['fixed_fO2', 'oxygen_budget'])
@pytest.mark.parametrize('guess', [None, {'H2O': 0.0, 'CO2': 1e-11, 'N2': 5.0, 'S2': 0.0}])
@pytest.mark.parametrize(
    ('model', 'top'), [('ideal', calsolve.P_CEILING_BAR), ('real', math.inf)]
)
def test_the_second_solver_bounds_pressures_but_not_fugacities(
    model, top, guess, oxygen, monkeypatch
):
    """When the searches and the first solver fail, each pressure has the bound of 1e7 bar.

    A pressure that the guess has near 0 is bound to 1 bar. A fugacity has no bound, since
    that of 400 kbar of gas is above 1e9 bar.
    """

    def second(*args, bounds, **kwargs):
        raise _Reached(bounds)

    monkeypatch.setattr(calsolve.opt, 'fsolve', lambda f, x0, **kw: (x0, {}, 5, 'stopped'))
    monkeypatch.setattr(calsolve.opt, 'minimize', second)
    monkeypatch.setattr(calsolve, '_log_pressure_start', lambda *args: None)
    monkeypatch.setattr(calsolve, '_warm_start_authoritative_O', lambda *args: None)
    planet = _planet(gas_model=model)
    with pytest.raises(_Reached) as reached:
        if oxygen:
            _solve_oxygen({**OCEAN, 'O': 1.0e21}, planet, nguess=3, p_guess=guess)
        else:
            _solve(OCEAN, planet, nguess=3, p_guess=guess)
    bounds = reached.value.args[0]
    near_0 = 1.0 if guess and model == 'ideal' else top
    assert list(bounds.ub[:4]) == [near_0, near_0, top, near_0]
    assert not any(bounds.lb[:4])


def test_the_starts_of_s2_keep_the_fugacity_of_so2_below_the_bound(monkeypatch):
    """No start holds more SO2 than the bound of the draws, and some lie within 100 times."""
    planet = _planet(T_magma=1000.0, Phi_global=0.0, fO2_shift_IW=60.0)
    planet, draws = calsolve._with_fO2_model(planet, None), []

    def record(residual, ln_p, **options):
        draws.append(np.exp(ln_p))
        raise FloatingPointError

    monkeypatch.setattr(calsolve.opt, 'root', record)
    assert calsolve._log_pressure_start(DEEP, planet) is None
    pins = [dict(zip(('H2O', 'CO2', 'N2', 'S2'), p)) for p in draws]
    so2 = max(calsolve._gas_reactions(pin, 60.0, planet)['SO2'] for pin in pins)
    assert 1e-2 < so2 / calsolve.P_GUESS_MAX_BAR <= 1.0 + 1e-9


@pytest.mark.parametrize('oxygen', [False, True], ids=['fixed_fO2', 'oxygen_budget'])
@pytest.mark.parametrize('model', calsolve.GAS_MODELS)
def test_random_starts_are_pressures(model, oxygen, monkeypatch):
    """The solver starts from phi p of the drawn pressures, so ``p_guess_max`` is a pressure.

    The first draw keeps the offset of the hint, a later one draws the offset too.
    """
    draw = (3.0e4, 1.0e3, 200.0, 5.0)
    starts = []

    def first(f, x0, **kwargs):
        starts.append(tuple(x0))
        return x0, {}, 5, 'stopped'

    monkeypatch.setattr(calsolve.opt, 'fsolve', first)
    monkeypatch.setattr(calsolve, '_log_pressure_start', lambda *args: None)
    monkeypatch.setattr(calsolve, '_warm_start_authoritative_O', lambda *args: None)
    monkeypatch.setattr(calsolve, 'get_initial_pressures', lambda *a, **k: draw)
    monkeypatch.setattr(
        calsolve,
        'get_initial_pressures_with_fO2',
        lambda *a, restart, **k: (*draw, 4.5 if restart else 2.5),
    )
    solve, target = _solve, OCEAN
    if oxygen:
        solve, target = _solve_oxygen, {**OCEAN, 'O': 1.0e21}
    with pytest.raises(RuntimeError, match='Could not find solution'):
        solve(target, _planet(gas_model=model), nguess=2, opt_solver=False)
    phi = real_gas.fugacity_coefficients(2000.0, sum(draw))
    factor = [phi[s] if model == 'real' else 1.0 for s in ('H2O', 'CO2', 'N2', 'S2')]
    expected = [v * f for v, f in zip(draw, factor)]
    assert len(starts) == 2 and phi['CO2'] > 5.0
    for start, offset in zip(starts, (2.5, 4.5)):
        assert start == pytest.approx([*expected, offset] if oxygen else expected, rel=1e-12)


@pytest.mark.physics_invariant
def test_oxygen_solve_reaches_a_cold_gas_of_o2():
    """At 700 K the offsets of a real gas reach IW+120; the solve gives back IW+90 (599 kbar)."""
    planet = _planet(T_magma=700.0, Phi_global=0.0, fO2_shift_IW=90.0)
    fixed = _solve(OCEAN, planet)
    out = _solve_oxygen({**OCEAN, 'O': fixed['O_kg_total']}, planet)
    assert fixed['O2_vmr'] > 0.99 and fixed['P_surf'] > 5.0e5
    assert out['P_surf'] == pytest.approx(fixed['P_surf'], rel=1e-4)
    assert out['fO2_shift_derived'] == pytest.approx(90.0, abs=1e-2)


@pytest.mark.parametrize('temp', [1300.0, 700.0])
def test_oxygen_above_the_limit_is_named_in_a_cold_gas(temp):
    """O of 1.3 Mbar stops with the limit, also where the offsets reach far above IW+63."""
    with pytest.raises(RuntimeError, match='limit of 1e.06 bar'):
        _solve_oxygen({**OCEAN, 'O': 7.0e24}, _planet(T_magma=temp))


def test_an_unknown_gas_model_stops_before_the_metal_is_read(monkeypatch):
    """The refused solve leaves the warnings of the metal reservoir to the next one."""
    monkeypatch.setattr(calsolve, '_METAL_WARNED', set())
    for solve, target in ((_solve, OCEAN), (_solve_oxygen, {**OCEAN, 'O': 1.0e21})):
        with pytest.raises(ValueError, match='gas_model must be one of'):
            solve(target, _planet(**{**METAL, 'gas_model': 'Real'}))
    assert calsolve._METAL_WARNED == set()


@pytest.mark.parametrize('model', calsolve.GAS_MODELS)
def test_a_missing_planet_property_is_named(model):
    """The oxygen solve names the key that is not there, with a guess as well."""
    guess = dict.fromkeys(('H2O', 'CO2', 'N2', 'S2'), 10.0)
    for key in ('M_mantle', 'Phi_global', 'T_magma', 'gravity', 'radius'):
        planet = _planet(gas_model=model)
        del planet[key]
        for p_guess in (None, guess):
            with pytest.raises(KeyError, match=f'missing required key .*{key}'):
                _solve_oxygen({**OCEAN, 'O': 1.0e21}, planet, p_guess=p_guess)


def test_a_metal_solve_warns_of_carbon_above_its_solubility_maximum(monkeypatch, caplog):
    """The warning comes for a CO2 pressure above the maximum of its law, and not below it."""
    for scale, shift, expected in ((1.0, 1.0, 1), (0.01, -3.0, 0)):
        monkeypatch.setattr(calsolve, '_METAL_WARNED', set())
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
            out = _solve(
                {e: scale * m for e, m in DEEP.items()}, _planet(fO2_shift_IW=shift, **METAL)
            )
        assert (out['CO2_bar'] > 100.0) == bool(expected)
        texts = [t for t in caplog.messages if 'several states can hold the same budgets' in t]
        assert len(texts) == expected, (scale, caplog.messages)


@pytest.mark.physics_invariant
def test_initial_pressures_of_an_ideal_gas_stay_pressures():
    """Without a real gas the budgets are those of the given partial pressures themselves."""
    pin = {'H2O': 2.0e4, 'CO2': 5.0e3, 'N2': 1.0e3, 'S2': 10.0}
    options = _initial(pin) | {'fO2_shift_IW': 5.0}
    ideal = _planet(gas_model='ideal', **options)
    target = get_target_from_pressures(ideal)
    gas, melt = calsolve.atmosphere_mass(pin, ideal), calsolve.dissolved_mass(pin, ideal)
    for e in ('H', 'C', 'N', 'S'):
        assert target[e] == pytest.approx(gas[e] + melt[e], rel=1e-12)
    # at 26 kbar the same pressures hold another mass of H2 as a real gas
    assert abs(get_target_from_pressures(_planet(**options))['H'] / target['H'] - 1.0) > 1e-3


def test_a_state_that_breaks_its_fugacities_is_refused():
    """A pressure changed by 1e-6, and phi at twice the total pressure, stop the result."""
    planet = _planet()
    out = _solve(OCEAN, planet)
    pin = calsolve._solver_unknowns(out, planet)
    calsolve._add_fugacities(dict(out), pin, 1.0, planet)
    broken = {**out, 'H2O_bar': out['H2O_bar'] * (1.0 + 1e-6)}
    with pytest.raises(RuntimeError, match='H2O has f'):
        calsolve._add_fugacities(broken, pin, 1.0, planet)
    with pytest.raises(RuntimeError, match='phi'):
        calsolve._add_fugacities({**out, 'P_surf': 2.0 * out['P_surf']}, pin, 1.0, planet)
    assert np.isfinite(out['P_surf'])
