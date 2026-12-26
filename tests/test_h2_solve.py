"""Tests for the H2 solubility in `src/calliope/solve.py` (``ddict['solubility_H2']``).

- Without the key, and with 'none', the outputs match the cases without dissolved H2 (`tests/data/no_h2_law_reference.json`).
- Conservation: the H of the melt is that of its H2O, CH4 and H2, its O that of H2O, CO2 and
  CO, and gas plus melt (plus metal) close on the budget.
- The dissolved H2 is the value of the law at the solved pressures, times the mass of the melt.
- Error contract: an unknown name stops both solves before the search, and a tally that does
  not close stops the result.
- Flag and warnings: ``H2_miscible``, and 1 log line per process for each kind.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import json
import logging
import math
import re
from pathlib import Path

import numpy as np
import pytest

from calliope import solve as calsolve
from calliope.constants import molar_mass, volatile_species
from calliope.h2_melt import MASS_RATIO, X_CRIT, h2_ppmw
from calliope.solubility import H2_LAWS, SolubilityH2
from calliope.solve import (
    dissolved_mass,
    equilibrium_atmosphere,
    equilibrium_atmosphere_authoritative_O,
    get_target_from_pressures,
)

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

LAWS = H2_LAWS[1:]
# Budgets [kg] of a reduced planet with 5000 ppmw H, and one of 1 Earth ocean
RICH = {'H': 2.0e22, 'C': 1.0e21, 'N': 1.0e19, 'S': 1.0e21}
OCEAN = {'H': 1.55e20, 'C': 1.55e19, 'N': 8.0e18, 'S': 8.0e20}
# outputs on the S and N of the melt, tested in test_melt_oxygen_solve.py
MELT_CONTENT = re.compile('melt_o.*|O_kg_from_silicate|N_kg_nitride|[SN]_ppmw_(melt|limit)')
NO_LAW = Path(__file__).parent / 'data' / 'no_h2_law_reference.json'


def _planet(law=None, **options):
    """Coupler options of an Earth-size magma ocean at IW-2, with ``law`` for H2 if given."""
    planet = {s + '_included': 1 for s in volatile_species}
    planet.update(M_mantle=4.0e24, gravity=9.8, radius=6.4e6, T_magma=3000.0, Phi_global=1.0)
    planet.update(fO2_shift_IW=-2.0, **options)
    return planet if law is None else {**planet, 'solubility_H2': law}


def _solve(target, planet):
    """Result of the fixed-fO2 solve."""
    return equilibrium_atmosphere(target, planet, print_result=False)


@pytest.fixture(autouse=True)
def _new_process_warnings(monkeypatch):
    """Give each test the H2 warnings of a new process."""
    monkeypatch.setattr(calsolve, '_H2_WARNED', set())


def _deep_planet(temp=4000.0, melt=0.1, **options):
    """Budget and options of about 5 Earth masses with an H2 gas above 2 GPa at IW-4."""
    planet = _planet('basalt_gilmore26', **options)
    planet.update(T_magma=temp, fO2_shift_IW=-4.0, Phi_global=melt)
    planet.update(M_mantle=2.0e25, gravity=20.0, radius=1.0e7)
    return {**RICH, 'H': 1.2e24}, planet


@pytest.mark.physics_invariant
@pytest.mark.parametrize('law', [None, 'none'], ids=['no_key', 'none'])
def test_without_a_law_every_output_is_that_of_the_code_without_h2_laws(law):
    """Keys, their order and numbers of 4 solves and of ``dissolved_mass``, without dissolved H2.

    The reference is version 26.12.12, which has no H2 law and no O from the silicate, with
    its CO law in ppmw CO and 663 ppmw of water at 1 bar.
    """
    stored = json.loads(NO_LAW.read_text())
    planet = _planet(law, melt_oxygen='none')
    melt = dissolved_mass({'H2O': 300.0, 'CO2': 40.0, 'N2': 2.0, 'S2': 0.1}, planet)
    assert melt.pop('O_from_silicate') == 0.0 < melt.pop('N_nitride') < melt['N']
    assert list(melt) == list(stored['dissolved_mass'])
    assert melt == pytest.approx(stored['dissolved_mass'], rel=1e-13)
    for name, budget in (('hydrogen_rich', RICH), ('earth_ocean', OCEAN)):
        fixed = _solve(budget, planet)
        target = {**budget, 'O': fixed['O_kg_total']}
        free = equilibrium_atmosphere_authoritative_O(
            target, planet, fO2_hint=0.0, print_result=False
        )
        for out, key in ((fixed, name), (free, name + '_O_budget')):
            assert out['H2_kg_liquid'] == 0.0 < out['H2_bar']
            assert [k for k in out if not MELT_CONTENT.fullmatch(k)] == list(stored[key])
            # the residuals are rounding noise here; the next test covers them
            values = {k: v for k, v in stored[key].items() if not k.endswith('_res')}
            assert out['fO2_model'] == values.pop('fO2_model')
            assert {k: out[k] for k in values} == pytest.approx(values, rel=1e-6)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('law', H2_LAWS)
def test_each_residual_is_the_held_mass_minus_the_budget(law, monkeypatch):
    """Both solves return a state 1e-7 to 5e-7 beside the root, so no residual is 0."""
    find = calsolve._best_candidate

    def beside(*args):
        x, residual = find(*args)
        return x * (1.0 + 1e-7 * np.arange(1, x.size + 1)), residual

    planet = _planet(law)
    target = {**RICH, 'O': _solve(RICH, planet)['O_kg_total']}
    monkeypatch.setattr(calsolve, '_best_candidate', beside)
    fixed = _solve(RICH, planet)
    free = equilibrium_atmosphere_authoritative_O(
        target, planet, fO2_hint=0.0, print_result=False
    )
    for out, budget in ((fixed, RICH), (free, target)):
        for e, kg in budget.items():
            held = out[e + '_kg_atm'] + out[e + '_kg_liquid']
            held -= out['O_kg_from_silicate'] if e == 'O' else 0.0
            assert abs(out[e + '_res']) > 1e-8 * kg
            assert out[e + '_res'] == pytest.approx(held - kg, rel=1e-6)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('law', LAWS)
@pytest.mark.parametrize(
    ('budget', 'melt'),
    [(RICH, 1.0), (RICH, 0.1), (OCEAN, 0.3)],
    ids=['hydrogen_rich', 'hydrogen_rich_melt_0.1', 'earth_ocean_melt_0.3'],
)
def test_melt_holds_the_h2_of_the_law_and_every_budget_closes(law, budget, melt):
    """The melt, not the whole mantle, holds the H2 of the law; it brings H and no O."""
    planet = {**_planet(law), 'Phi_global': melt}
    out = _solve(budget, planet)
    ppmw = SolubilityH2(law)(out['H2_bar'], out['P_surf'], planet['T_magma'])
    assert ppmw > 0
    assert out['H2_kg_liquid'] == pytest.approx(ppmw * 1e-6 * melt * 4.0e24, rel=1e-12)
    moles = {s: out[s + '_kg_liquid'] / molar_mass[s] for s in volatile_species}
    h_melt = 2 * moles['H2O'] + 4 * moles['CH4'] + 2 * moles['H2']
    o_melt = moles['H2O'] + 2 * moles['CO2'] + moles['CO']
    assert out['H_kg_liquid'] == pytest.approx(h_melt * molar_mass['H'], rel=1e-12)
    assert out['O_kg_liquid'] == pytest.approx(o_melt * molar_mass['O'], rel=1e-12)
    for e, kg in budget.items():
        assert out[e + '_kg_atm'] + out[e + '_kg_liquid'] == pytest.approx(kg, rel=1e-5)
    assert out['H2_kg_total'] == out['H2_kg_atm'] + out['H2_kg_liquid']
    # the melt takes H2 out of the gas
    assert out['H2_bar'] < _solve(budget, {**planet, 'solubility_H2': 'none'})['H2_bar']


@pytest.mark.physics_invariant
@pytest.mark.parametrize('law', LAWS)
def test_oxygen_budget_gives_back_the_offset(law):
    """The solve with an O budget returns the offset and the pressures behind that budget."""
    planet = _planet(law)
    fixed = _solve(RICH, planet)
    target = {**RICH, 'O': fixed['O_kg_total']}
    out = equilibrium_atmosphere_authoritative_O(
        target, planet, fO2_hint=0.0, print_result=False
    )
    assert out['fO2_shift_derived'] == pytest.approx(-2.0, abs=2e-3)
    assert out['H2_kg_liquid'] == pytest.approx(fixed['H2_kg_liquid'], rel=5e-3)
    assert ('H2_miscible' in out) == (law == 'basalt_gilmore26')


@pytest.mark.physics_invariant
def test_budget_from_pressures_counts_the_dissolved_h2():
    """Pressures turned into budgets with the law come back from the solve with the law."""
    pressures = {s + '_initial_bar': 0.0 for s in volatile_species}
    pressures.update(H2O_initial_bar=30.0, CO2_initial_bar=5.0, N2_initial_bar=1.0)
    pressures.update(S2_initial_bar=1e-3)
    planet = _planet('basalt_gilmore26', **pressures)
    target = get_target_from_pressures(planet)
    assert (
        target['H'] > 1.2 * get_target_from_pressures({**planet, 'solubility_H2': 'none'})['H']
    )
    out = _solve(target, planet)
    assert out['H2O_bar'] == pytest.approx(30.0, rel=1e-3)
    assert out['CO2_bar'] == pytest.approx(5.0, rel=1e-3)


@pytest.mark.physics_invariant
def test_metal_shares_the_h_of_the_melt_with_h2():
    """With metal the core H is D times the H of the melt, H2 included, and H closes."""
    metal = dict(metal_mass=1.9e24, P_eq=40.0, T_eq=3500.0, dIW_eq=-2.0)
    out = _solve(RICH, _planet('basalt_gilmore26', **metal))
    total = out['H_kg_atm'] + out['H_kg_liquid'] + out['H_kg_core']
    assert total == pytest.approx(RICH['H'], rel=1e-5)
    assert out['H2_kg_liquid'] > 0
    core = out['H_D_metal'] * out['H_kg_liquid'] * metal['metal_mass'] / 4.0e24
    assert out['H_kg_core'] == pytest.approx(core, rel=1e-4)
    assert out['H2_miscible'] in (0, 1)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'missing', [{'melt': 0.0}, {'H2_included': 0}], ids=['solid_mantle', 'gas_without_H2']
)
def test_flag_needs_melt_and_h2(missing, caplog):
    """Above T_C and 2 GPa, a planet without melt or without H2 is not 1 fluid: flag 0."""
    budget, planet = _deep_planet(**missing)
    with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
        out = _solve(budget, planet)
    assert out['P_surf'] > 2.0e4 and planet['T_magma'] > 3500.0
    assert out['H2_kg_liquid'] == 0.0 and out['H2_miscible'] == 0
    assert out['H_kg_atm'] + out['H_kg_liquid'] == pytest.approx(budget['H'], rel=1e-5)
    assert not [r for r in caplog.records if 'H2' in r.getMessage()]


@pytest.mark.physics_invariant
@pytest.mark.parametrize('law', LAWS)
@pytest.mark.parametrize(
    ('key', 'value'),
    [
        ('Phi_global', 0.3),
        ('M_mantle', 4.0e24),
        ('T_magma', 2900.7),
        ('gravity', 9.7),
        ('radius', 6.3e6),
    ],
)
def test_single_precision_planet_gives_the_state_of_double_precision(law, key, value):
    """A property of the planet in float32 passes the 1e-9 checks of the melt in both solves,
    and the state is that of the same number in float64. The input stays as it is."""
    single = {**_planet(law), key: np.float32(value)}
    double = {**single, key: float(np.float32(value))}
    fixed = [_solve(RICH, planet) for planet in (single, double)]
    target = {**RICH, 'O': fixed[1]['O_kg_total']}
    free = [
        equilibrium_atmosphere_authoritative_O(target, p, fO2_hint=0.0, print_result=False)
        for p in (single, double)
    ]
    assert type(single[key]) is np.float32
    for ours, reference in (fixed, free):
        for name in ('P_surf', 'H2_bar', 'H2_kg_liquid', 'H_kg_liquid', 'O_kg_liquid'):
            assert ours[name] == pytest.approx(reference[name], rel=1e-12), name
        held = ours['H_kg_atm'] + ours['H_kg_liquid']
        assert held == pytest.approx(RICH['H'], rel=1e-5)


@pytest.mark.parametrize('law', LAWS)
@pytest.mark.parametrize(
    ('key', 'value'),
    [('Phi_global', np.complex64(0.3 + 0.2j)), ('M_mantle', 4e24 + 1e24j), ('T_magma', '3000')],
)
def test_a_planet_property_that_is_no_real_number_is_refused(law, key, value):
    """Both solves name the key; the imaginary part of a number is never dropped."""
    planet = {**_planet(law), key: value}
    with pytest.raises(ValueError, match=f'{key} must be a finite real number'):
        _solve(RICH, planet)
    with pytest.raises(ValueError, match=f'{key} must be a finite real number'):
        equilibrium_atmosphere_authoritative_O(
            {**RICH, 'O': 1.0e22}, planet, fO2_hint=0.0, print_result=False
        )


@pytest.mark.parametrize('law', H2_LAWS)
def test_a_solve_builds_no_law(law, monkeypatch):
    """The laws exist once per process: 2 solves and the melt tally build none."""
    monkeypatch.setattr(SolubilityH2, '__init__', lambda *a, **k: pytest.fail('built again'))
    planet = _planet(law)
    fixed = _solve(OCEAN, planet)
    free = equilibrium_atmosphere_authoritative_O(
        {**OCEAN, 'O': fixed['O_kg_total']}, planet, fO2_hint=-2.0, print_result=False
    )
    assert free['H2_kg_liquid'] == pytest.approx(fixed['H2_kg_liquid'], rel=1e-4)
    assert (fixed['H2_kg_liquid'] > 0.0) == (law != 'none')


@pytest.mark.parametrize(
    'name',
    ['basalt', 'NONE', '', 'power_law', None, True, 1, ['none'], {}, np.array(['none'])],
    ids=repr,
)
def test_unknown_law_stops_before_the_search(name, monkeypatch):
    """A wrong name or type raises ValueError with the options, and no solve starts."""
    monkeypatch.setattr(calsolve, '_log_pressure_start', lambda *a, **k: pytest.fail('search'))
    planet = {**_planet(), 'solubility_H2': name}
    with pytest.raises(ValueError, match='basalt_gilmore26'):
        _solve(OCEAN, planet)
    with pytest.raises(ValueError, match='basalt_gilmore26'):
        equilibrium_atmosphere_authoritative_O({**OCEAN, 'O': 1e21}, planet, fO2_hint=0.0)
    with pytest.raises(ValueError, match='basalt_gilmore26'):
        SolubilityH2(name)
    pressures = {'H2O': 300.0, 'CO2': 40.0, 'N2': 2.0, 'S2': 0.1}
    with pytest.raises(ValueError, match='basalt_gilmore26'):
        dissolved_mass(pressures, planet)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    ('key', 'factor', 'message'),
    [
        ('H_kg_liquid', 1.0 + 1e-6, 'H in the melt'),
        ('O_kg_liquid', 1.0 + 1e-6, 'O in the melt'),
        ('H2_kg_liquid', 1.5, 'H in the melt'),
        ('H_kg_liquid', math.nan, 'H in the melt'),
        ('H2_kg_liquid', 0.0, 'H in the melt'),
        ('P_surf', 0.5, 'under pure H2'),
    ],
    ids=['H_tally', 'O_tally', 'H2_not_in_H', 'H_is_nan', 'no_H2', 'more_than_pure_H2'],
)
def test_a_state_that_breaks_a_check_is_refused(key, factor, message):
    """A tally that misses 1 species, or more H2 than under pure H2, raises RuntimeError."""
    planet = {**_planet('basalt_gilmore26'), 'T_magma': 2000.0, 'fO2_shift_IW': -6.0}
    out = _solve(RICH, planet)
    calsolve._check_h2_in_melt(dict(out), planet)  # the solved state passes
    with pytest.raises(RuntimeError, match=message):
        calsolve._check_h2_in_melt({**out, key: out[key] * factor}, planet)


def _state(mass, pressure):
    """Synthetic input of the melt check: ``mass`` [kg] of dissolved H2 at ``pressure`` [bar]."""
    melt = {f'{s}_kg_liquid': 0.0 for s in (*volatile_species, 'O')}
    h_mass = 2.0 * (mass / molar_mass['H2']) * molar_mass['H']
    return melt | {'H2_kg_liquid': mass, 'H_kg_liquid': h_mass, 'P_surf': pressure}


@pytest.mark.physics_invariant
def test_the_melt_under_pure_h2_passes_the_check():
    """The largest H2 mass, that under pure H2, is a valid state, and 1 part in 1e8 more is not."""
    planet = {**_planet('basalt_gilmore26'), 'T_magma': 2000.0}
    held = 1e-6 * planet['M_mantle'] * planet['Phi_global'] * h2_ppmw(3e4, 3e4, 2000.0)
    passed = _state(held, 3e4)
    calsolve._check_h2_in_melt(passed, planet)
    assert held > 0.0 and passed['H2_miscible'] == 0
    with pytest.raises(RuntimeError, match='under pure H2'):
        calsolve._check_h2_in_melt(_state(held * (1.0 + 1e-8), 3e4), planet)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('melt', [1.0, 0.3], ids=['molten', 'melt_0.3'])
def test_below_2_gpa_the_flag_follows_the_h2_content_of_the_melt(melt):
    """At 1.9 GPa and 4500 K the flag starts above the critical fraction, 10.16 % of the melt.

    The content is per mass of melt: per mass of mantle it would be 0.3 times that at 30 % melt.
    """
    planet = {**_planet('basalt_gilmore26'), 'T_magma': 4500.0, 'Phi_global': melt}
    critical = MASS_RATIO * X_CRIT / (1.0 - X_CRIT)
    assert critical == pytest.approx(0.10158, rel=1e-4)
    for factor, flag in ((0.3, 0), (1.0 - 1e-6, 0), (1.0 + 1e-6, 1), (3.0, 1)):
        state = _state(factor * critical * melt * planet['M_mantle'], 1.9e4)
        calsolve._check_h2_in_melt(state, planet)
        assert state['H2_miscible'] == flag


@pytest.mark.physics_invariant
def test_both_solves_run_the_check_on_their_result(monkeypatch):
    """With a limit of 0 for the melt under pure H2, neither solve returns a state."""
    planet = _planet('basalt_gilmore26')
    solved = _solve(RICH, planet)
    target = {**RICH, 'O': solved['O_kg_total']}
    guess = {s: solved[s + '_bar'] for s in ('H2O', 'CO2', 'N2', 'S2')}
    monkeypatch.setattr(calsolve, 'h2_ppmw', lambda *state: 0.0)
    with pytest.raises(RuntimeError, match='under pure H2'):
        _solve(RICH, planet)
    with pytest.raises(RuntimeError, match='under pure H2'):
        equilibrium_atmosphere_authoritative_O(target, planet, fO2_hint=-2.0, p_guess=guess)


@pytest.mark.physics_invariant
def test_oxygen_budget_with_metal_warns_once_about_the_law(caplog):
    """With metal and an O budget the solve closes H, finds the offset, and warns 1 time."""
    planet = _planet('basalt_gilmore26', metal_mass=1.9e24, P_eq=40.0, T_eq=3500.0, dIW_eq=-2.0)
    target = {**RICH, 'O': _solve(RICH, planet)['O_kg_total']}
    calsolve._H2_WARNED.clear()
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
        out = equilibrium_atmosphere_authoritative_O(
            target, planet, fO2_hint=-1.0, print_result=False
        )
    total = out['H_kg_atm'] + out['H_kg_liquid'] + out['H_kg_core']
    assert total == pytest.approx(RICH['H'], rel=1e-5)
    assert out['fO2_shift_derived'] == pytest.approx(-2.0, abs=5e-3)
    assert sum('is extrapolated' in r.getMessage() for r in caplog.records) == 1


@pytest.mark.physics_invariant
def test_oxygen_budget_without_metal_warns_about_the_law(caplog):
    """The solve with an O budget and no metal logs that 3000 K and 3 kbar are extrapolated."""
    planet = _planet('basalt_gilmore26')
    target = {**RICH, 'O': _solve(RICH, planet)['O_kg_total']}
    calsolve._H2_WARNED.clear()
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
        out = equilibrium_atmosphere_authoritative_O(
            target, planet, fO2_hint=-2.0, print_result=False
        )
    assert 2.0e3 < out['P_surf'] < 5.0e3 and out['H2_kg_liquid'] > 0.0
    lines = [r.getMessage() for r in caplog.records if 'is extrapolated' in r.getMessage()]
    assert len(lines) == 1 and 'at 3000.0 K' in lines[0]


@pytest.mark.physics_invariant
def test_flag_and_warnings_of_a_miscible_state(caplog):
    """A deep hydrogen gas at 4000 K is 1 fluid with the melt: flag 1, and 1 log line each."""
    deep, planet = _deep_planet()
    with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
        out = _solve(deep, planet)
        _solve(deep, planet)
    assert out['P_surf'] > 2.0e4 and out['H2_miscible'] == 1
    assert out['H2_kg_liquid'] <= 0.1 * 2.0e19 * h2_ppmw(out['P_surf'], out['P_surf'], 4000.0)
    lines = [r.getMessage() for r in caplog.records]
    assert sum('mix in any proportion' in line for line in lines) == 1
    assert sum('is extrapolated' in line for line in lines) == 1
    assert not any('extension' in line for line in lines)
    # below the critical temperature the 2 phases are real
    cool = _solve(deep, {**planet, 'T_magma': 2300.0})
    assert cool['P_surf'] > 2.0e4 and cool['H2_miscible'] == 0


@pytest.mark.physics_invariant
def test_a_melt_of_mostly_h2_below_2_gpa_is_1_fluid_with_the_gas(caplog):
    """At IW-4 and 4500 K, H of 0.25 % and 25 % of the mantle mass gives the flags 0 and 1.

    At 1.6 GPa the second melt holds 5.7 mol of H2 per mol of MgO and SiO2. Only this solve logs
    that the rule below 2 GPa is an extension. A solve with its O budget finds it again.
    """
    planet = _planet('basalt_gilmore26') | {'T_magma': 4500.0, 'fO2_shift_IW': -4.0}
    rich, mixing = {**RICH, 'H': 1.0e24}, 'mix in any proportion'
    with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
        thin = _solve({**RICH, 'H': 1.0e22}, planet)
        assert thin['H2_miscible'] == 0 < thin['H2_kg_liquid']
        assert not any(mixing in line for line in caplog.messages)
        out = _solve(rich, planet)
    assert 1.4e4 < out['P_surf'] < 2.0e4
    oxide_moles = 2.0 * planet['M_mantle'] / 0.1004  # MgO and SiO2; 0.1004 kg/mol MgSiO3
    assert out['H2_kg_liquid'] / molar_mass['H2'] / oxide_moles == pytest.approx(5.7, rel=0.02)
    assert out['H2_miscible'] == 1
    assert out['H_kg_atm'] + out['H_kg_liquid'] == pytest.approx(1.0e24, rel=1e-5)
    lines = [line for line in caplog.messages if mixing in line]
    assert len(lines) == 1 and 'extension' in lines[0] and 'about 0.717' in lines[0]
    guess = {s: out[s + '_bar'] for s in ('H2O', 'CO2', 'N2', 'S2')} | {'fO2_shift_IW': -4.0}
    budget = equilibrium_atmosphere_authoritative_O(
        rich | {'O': out['O_kg_total']}, planet, p_guess=guess, print_result=False
    )
    assert budget['H2_miscible'] == 1 and budget['P_surf'] < 2.0e4
    assert budget['fO2_shift_derived'] == pytest.approx(-4.0, abs=2e-3)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('deep_first', [True, False], ids=['falling', 'rising'])
def test_each_rule_of_the_flag_has_its_own_warning(deep_first, caplog):
    """A planet that crosses 2 GPa logs both rules in 1 process, in either direction.

    The rule of the paper starts at exactly 2 GPa. The log gives the pressure with 4 digits.
    """
    planet = _planet('basalt_gilmore26') | {'T_magma': 4500.0}
    states = [{'H2_kg_liquid': 2.0e24, 'P_surf': p, 'H2_miscible': 1} for p in (2.0e4, 16338.0)]
    with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
        for state in (states if deep_first else states[::-1]) * 2:
            calsolve._warn_h2_law(state, planet)
    lines = [line for line in caplog.messages if 'mix in any proportion' in line]
    assert len(lines) == 2
    assert ['extension' in line for line in lines] == [not deep_first, deep_first]
    assert '1.634e+04 bar' in lines[1 if deep_first else 0]


@pytest.mark.physics_invariant
def test_only_molecular_h2_counts_for_the_flag_below_2_gpa():
    """1.26 GPa at IW-4: the H2 of the melt lies below the critical content, all its H above.

    H in water and CH4 also dissolves, but only H2 mixes with the silicate as the second fluid.
    """
    planet = _planet('basalt_gilmore26') | {'T_magma': 4500.0, 'fO2_shift_IW': -4.0}
    out = _solve({**RICH, 'H': 4.67e23}, planet)
    critical = MASS_RATIO * X_CRIT / (1.0 - X_CRIT) * planet['M_mantle']
    all_h_as_h2 = out['H_kg_liquid'] * molar_mass['H2'] / (2.0 * molar_mass['H'])
    assert out['H2_kg_liquid'] < critical < all_h_as_h2
    assert out['H2_miscible'] == 0


@pytest.mark.parametrize(
    ('law', 'pressure', 'temp', 'warned'),
    [
        ('basalt_gilmore26', 1.0e4, 1700.0, False),
        ('basalt_gilmore26', 5.0e4, 3000.0, False),
        ('basalt_gilmore26', 1.0e4, 3000.0, True),
        ('basalt_gilmore26', 2.5e4, 1673.15, False),
        ('basalt_gilmore26', 2.5e4, 2499.9, True),
        ('basalt_gilmore26', 2.5e4, 2500.0, False),
        ('basalt_gilmore26', 2.5e4, 3250.0, False),
        ('basalt_gilmore26', 2.5e4, 3500.0, False),
        ('basalt_gilmore26', 2.5e4, 3500.1, True),
        ('basalt_gilmore26', 9.9e4, 3000.0, False),
        ('basalt_gilmore26', 1.01e5, 3000.0, True),
        ('basalt_chaudhari25', 5.0e3, 1673.0, False),
        ('basalt_chaudhari25', 2.0e4, 1673.15, False),
        ('basalt_chaudhari25', 2.5e4, 1673.15, True),
        ('basalt_chaudhari25', 1.0e4, 1673.2, True),
        ('basalt_chaudhari25', 1.0e4, 1700.0, True),
        ('basalt_chaudhari25', 5.0e4, 3000.0, True),
        ('none', 1.0, 3000.0, False),
    ],
)
def test_range_warning_names_the_state_outside_the_sources(law, pressure, temp, warned, caplog):
    """Each law has its own boxes in P and T; a state outside them is warned.

    The linear law rests on 3 runs at 1400 C and 0.5-2 GPa, the other one also on the runs of
    2012 up to 3 GPa and on the simulations. The message gives 1 decimal of T, so that a state
    just outside a limit does not look like the limit.
    """
    state = {'H2_kg_liquid': 1.0, 'P_surf': pressure}
    with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
        calsolve._warn_h2_law(state, {'solubility_H2': law, 'T_magma': temp})
        calsolve._warn_h2_law(
            {**state, 'H2_kg_liquid': 0.0}, {'solubility_H2': law, 'T_magma': 1.0}
        )
    lines = [r.getMessage() for r in caplog.records]
    assert len(lines) == int(warned)
    sources = (
        '0.5-2 GPa at 1673 K' if law == 'basalt_chaudhari25' else '2-10 GPa at 2500-3500 K'
    )
    assert all(f'at {temp:.1f} K' in line and law in line for line in lines)
    written = [float(line.split(' bar')[0].split()[-1]) for line in lines]
    assert written == pytest.approx([pressure] * int(warned), rel=5e-3)
    assert all(line.endswith(sources) for line in lines)


@pytest.mark.physics_invariant
def test_basalt_constant_is_515_ppmw_per_gpa():
    """The linear law: 515 ppmw per GPa of H2, whatever the total pressure and temperature."""
    law = SolubilityH2('basalt_chaudhari25')
    assert law(1.0e4, 2.0e4, 1673.0) == pytest.approx(515.0, rel=1e-12)
    assert law(1.0e4, 9.0e4, 4000.0) == law(1.0e4, 2.0e4, 1673.0)
    assert np.isclose(law(2.0, 5.0, 2000.0) / law(1.0, 5.0, 2000.0), 2.0, rtol=1e-14)
    assert SolubilityH2()(1.0e4, 2.0e4, 1673.0) == 0.0
