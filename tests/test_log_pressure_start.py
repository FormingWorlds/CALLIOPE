"""Tests for the cold start in ln(p) of the solves in src/calliope/solve.py (``_log_pressure_start``).

A cold start (no ``p_guess``) solves the balances for the logarithm of the primary pressures
and starts ``fsolve`` from that root. Contract clauses checked here:

- one attempt is enough where the primaries span up to 52 decades: reduced planets at IW-6,
  planets with 40,000 ppmw H, hot planets that lost N and most C, and gas of free O2 whose
  offset lies above IW+12;
- pressures chosen first and turned into budgets come back from the budgets alone (over the
  whole input space in test_invariants_hypothesis.py);
- an absent element keeps its primary at zero; the caller's random draws stay untouched;
- the start and the root of fsolve pass the same rules, and the one that closes better is
  returned, so a valid start is never lost;
- at a fixed offset the solve returns the lowest root where the falling CO2, CO and CH4 laws
  give more than 1, for any guess and any range of the draws; where the low branch has ended
  it returns the high root; a CO2 pressure above the maximum of its law is reported;
- a budget or an offset without an equilibrium in the range stops the solve at once.

The stored states (data/cold_start_states.json) hold budgets and the root of a separate damped
Newton solve in ln(p). Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.optimize import brentq

from calliope import solve as calsolve
from calliope.constants import noble_gases, volatile_species
from calliope.oxygen_fugacity import OxygenFugacity
from calliope.solubility import SolubilityCO2
from calliope.solve import equilibrium_atmosphere, equilibrium_atmosphere_authoritative_O

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

STATES = json.loads((Path(__file__).parent / 'data' / 'cold_start_states.json').read_text())
# tolerances of the PROTEUS outgassing step, and a single attempt
KW = dict(xtol=1e-6, rtol=1e-4, atol=1e16, nguess=1, nsolve=3000, opt_solver=False)
KW.update(print_result=False, fO2_model='sastre27')
PRIMARIES = ('H2O', 'CO2', 'N2', 'S2')


EARTH = dict(M_mantle=4e24, gravity=9.8, radius=6.4e6)
# M g / (4 pi R^2) of the melt is 3.4e12 Pa: above 1.6e12 Pa 3 roots in CO2 can exist
HEAVY = dict(M_mantle=1.5e26, gravity=65.0, radius=1.5e7, T_magma=2000.0, Phi_global=1.0)


def _budgets(p, d):
    """Element budgets [kg] with O of the state with the primary pressures ``p`` [bar]."""
    pin = dict(zip(PRIMARIES, p))
    gas, melt = calsolve.atmosphere_mass(pin, d), calsolve.dissolved_mass(pin, d)
    core = calsolve._core_masses(melt, d)
    return {e: gas[e] + melt[e] + core.get(e, 0.0) for e in 'HCNSO'}


def _options(noble=noble_gases, **opts):
    """Coupler options with every volatile and the given noble gases included."""
    return {**{s + '_included': 1 for s in (*volatile_species, *noble)}, **opts}


def _solve(solver, *args, **kwargs):
    """Result of a solver call that must find a state; an exception is a test failure."""
    try:
        return solver(*args, **kwargs)
    except (RuntimeError, ArithmeticError, KeyError) as err:
        pytest.fail(f'DID NOT solve: {err!r}')


def _assert_root(out, state, rel=3e-4):
    """Every balance closes to rtol, and each pressure, a trace one included, equals the stored root."""
    for e, budget in state['target'].items():
        assert abs(out[e + '_res']) <= max(1e-4 * budget, 10.0), e
    for s, p in state['p'].items():
        assert out[s + '_bar'] == pytest.approx(p, rel=rel, abs=0), s
    assert out['P_surf'] == pytest.approx(state['P_surf'], rel=rel)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('name', STATES['buffered'])
def test_buffered_cold_start_needs_one_attempt(name):
    """The 2173 K states of 8 planets with He to Xe close in one attempt at the stored root.

    The primaries of c11 run from 2.8e-14 bar (N2) to 208 bar next to 2.3e5 bar of gas. A
    wrong state that misses S by 29 % has 1.9e4 bar for c04 (root 2.5e4 bar).
    """
    state = STATES['buffered'][name]
    out = _solve(equilibrium_atmosphere, state['target'], _options(**state['opts']), **KW)
    assert out['fallback'] is False
    assert max(abs(out[e + '_res']) / m for e, m in state['target'].items()) <= 1e-4
    _assert_root(out, state)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('hint', [-6.0, 4.0])
@pytest.mark.parametrize('name', STATES['o_budget'])
def test_o_budget_cold_start_needs_one_attempt(name, hint):
    """With the O budget, one attempt reaches the root from a hint far from it.

    The states are 8 planets at 4000 K, the last 4 states of 3 escape runs (no N, C at 5 %
    or less of its start) and 4 states of free O2 at IW+14 to IW+36.
    """
    state = STATES['o_budget'][name]
    solver, target = equilibrium_atmosphere_authoritative_O, state['target']
    out = _solve(solver, target, _options(**state['opts']), fO2_hint=hint, random_seed=0, **KW)
    _assert_root(out, state)
    assert abs(out['O_res']) <= 1e-4 * state['target']['O']
    assert out['fO2_shift_derived'] == pytest.approx(state['fO2_shift'], abs=2e-3)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('absent', ['H', 'C', 'N', 'S', 'Ar', 'HN', 'CNS'])
def test_absent_element_keeps_its_primary_at_zero(absent):
    """The start holds the primary of an absent element at 0 and closes the other balances."""
    target = {'H': 1e20, 'C': 5e19, 'N': 1e19, 'S': 1e18, 'Ar': 1e15}
    gone = ('Ar',) if absent == 'Ar' else tuple(absent)
    target.update(dict.fromkeys(gone, 0.0))
    d = _options(('Ar',), **EARTH, T_magma=2000.0)
    d.update(Phi_global=0.5, fO2_shift_IW=1.0, fO2_model='sastre27')
    p = dict(zip(target, calsolve._log_pressure_start(target, d)))
    assert {e for e in target if p[e] == 0.0} == set(gone)
    res = calsolve.func(list(p.values()), d, target)
    for r, (e, budget) in zip(res, target.items()):
        assert abs(r) <= 1e-7 * budget, e


@pytest.mark.physics_invariant
def test_start_counts_the_metal_mass():
    """With one mass-basis D, metal acts as extra melt of mass D M_metal in every balance."""
    target = {'H': 1e20, 'C': 5e19, 'N': 1e19, 'S': 1e18}
    d = _options((), gravity=9.8, radius=6.4e6, T_magma=2000.0, Phi_global=1.0)
    d.update(M_mantle=2e24, fO2_shift_IW=1.0, fO2_model='sastre27')
    metal = {**d, 'metal_mass': 1e23, '_metal_D': dict.fromkeys(target, 30.0)}
    p = calsolve._log_pressure_start(target, metal)
    assert p == pytest.approx(
        calsolve._log_pressure_start(target, {**d, 'M_mantle': 5e24}), rel=1e-6
    )
    bare = calsolve._log_pressure_start(target, d)
    assert np.all(np.abs(p / bare - 1.0) > 1e-3), 'the metal moves every pressure'


def _low_offset_state():
    """Budgets and options of the reduced state c04, whose S2 pressure is 3e-13 bar."""
    state = STATES['buffered']['c04']
    return state['target'], _options(**state['opts'], fO2_model='sastre27')


def test_cold_start_leaves_the_random_draws_of_the_caller():
    """A cold start that needs no restart draws nothing from the global or the given generator."""
    target, d = _low_offset_state()
    rng = np.random.default_rng(5)
    before, own = np.random.get_state()[1].copy(), rng.bit_generator.state
    first = equilibrium_atmosphere(target, d, **KW)
    second = equilibrium_atmosphere(target, d, rng=rng, **KW)
    np.testing.assert_array_equal(np.random.get_state()[1], before)
    assert rng.bit_generator.state == own
    assert first['P_surf'] == second['P_surf']


@pytest.mark.parametrize(
    'budget',
    [-1.0, -(10**20), Fraction(-1, 10**330), np.nan, np.inf, 1e20 + 1j, None, True, 'x'],
)
@pytest.mark.parametrize(
    'solver', [equilibrium_atmosphere, equilibrium_atmosphere_authoritative_O]
)
def test_unusable_budget_is_refused(solver, budget):
    """A budget that is no finite real number >= 0 raises ValueError and names the element."""
    d = _options((), **EARTH, T_magma=2000.0, Phi_global=0.5, fO2_shift_IW=1.0)
    target = {'H': 1e20, 'C': budget, 'N': 1e19, 'S': 1e18, 'O': 1e21}
    with pytest.raises(Exception) as caught:
        solver(target, d, **KW)
    assert caught.type is ValueError and "target_d['C']" in str(caught.value)


def test_integer_inputs_give_the_result_of_float_inputs():
    """A Python integer beyond 64 bit is a valid budget [kg] or guess [bar] in both solves."""
    d = _options((), **EARTH, T_magma=2000.0, Phi_global=0.5, fO2_shift_IW=1.0)
    whole = {'H': 10**20, 'C': 5 * 10**19, 'N': 0, 'S': 10**18}
    real = {e: float(m) for e, m in whole.items()}
    fixed = _solve(equilibrium_atmosphere, whole, d, **KW)
    assert fixed['P_surf'] == _solve(equilibrium_atmosphere, real, d, **KW)['P_surf']
    whole['O'] = int(fixed['O_kg_total'])
    free = _solve(equilibrium_atmosphere_authoritative_O, whole, d, **KW)
    assert free['fO2_shift_derived'] == pytest.approx(1.0, abs=1e-3)
    kw = {**KW, 'nguess': 2}
    for solver in (equilibrium_atmosphere, equilibrium_atmosphere_authoritative_O):
        p = [
            _solve(solver, whole, d, p_guess=dict.fromkeys(PRIMARIES, big), **kw)['P_surf']
            for big in (10**20, 1e20)
        ]
        assert p[0] == p[1] == pytest.approx(fixed['P_surf'], rel=1e-3)


@pytest.mark.parametrize('bad', [None, True, '4', 1.0j, np.inf])
def test_unusable_hint_is_named_with_and_without_a_guess(bad):
    """A bad `fO2_hint` is named as such, also where it stands for the offset of a guess."""
    d = _options((), **EARTH, T_magma=2000.0, Phi_global=0.5)
    target = {'H': 1e20, 'C': 1e20, 'N': 1e19, 'S': 1e18, 'O': 1e21}
    for guess in (None, dict.fromkeys(PRIMARIES, 1e4)):
        with pytest.raises(ValueError, match='^fO2_hint must be a finite real number'):
            equilibrium_atmosphere_authoritative_O(target, d, fO2_hint=bad, p_guess=guess, **KW)


@pytest.mark.parametrize('bad', [1.0 + 3.0j, np.nan, np.inf, None])
@pytest.mark.parametrize('name', ['H2O', 'CO2'])
@pytest.mark.parametrize(
    'solver', [equilibrium_atmosphere, equilibrium_atmosphere_authoritative_O]
)
def test_unusable_guess_is_refused(solver, name, bad):
    """A guess that is not a finite real number raises ValueError and names the pressure."""
    d = _options((), **EARTH, T_magma=2000.0, Phi_global=0.5, fO2_shift_IW=1.0)
    guess = {**dict.fromkeys(PRIMARIES, 1e4), name: bad}
    with pytest.raises(Exception) as caught:
        solver({'H': 1e20, 'C': 1e20, 'N': 1e19, 'S': 1e18, 'O': 1e21}, d, p_guess=guess, **KW)
    assert caught.type is ValueError and f"p_guess['{name}']" in str(caught.value)


@pytest.mark.parametrize('bad', [np.nan, -np.inf, True, 1.0 + 1.0j, None, '4'])
def test_unusable_offset_is_refused(bad):
    """An offset that is no finite real number raises ValueError and names the key."""
    d = _options((), **EARTH, T_magma=2000.0, Phi_global=0.5, fO2_shift_IW=bad)
    with pytest.raises(Exception) as caught:
        equilibrium_atmosphere({'H': 1e20, 'C': 1e20, 'N': 1e19, 'S': 1e18}, d, **KW)
    assert caught.type is ValueError and 'fO2_shift_IW' in str(caught.value)


@pytest.mark.parametrize('guess', [None, dict.fromkeys(PRIMARIES, 1.0)])
@pytest.mark.parametrize('nguess', [1, 1000])
def test_no_budget_at_all_returns_the_empty_state_without_a_draw(monkeypatch, nguess, guess):
    """Without H, C, N and S the gas is the O2 of the buffer, in 1 attempt, for any guess."""
    monkeypatch.setattr(calsolve, 'get_initial_pressures', lambda *a, **k: pytest.fail('draw'))
    d = _options((), **EARTH, T_magma=2000.0, Phi_global=0.5, fO2_shift_IW=1.0)
    none = dict.fromkeys('HCNS', 0.0)
    out = _solve(equilibrium_atmosphere, none, d, p_guess=guess, **{**KW, 'nguess': nguess})
    assert [out[s + '_bar'] for s in PRIMARIES] == [0.0] * 4
    assert out['P_surf'] == pytest.approx(
        10.0 ** OxygenFugacity('sastre27')(2000.0, 1.0), rel=1e-12, abs=0
    )


@pytest.mark.parametrize('guess', [None, dict.fromkeys(PRIMARIES, 1.0)])
def test_no_budget_at_all_with_an_o_budget_ends_at_the_lowest_offset(guess):
    """All budgets 0: IW-12 holds less than 10 kg of O at 2000 K, in 1 attempt for any guess."""
    d = _options((), **EARTH, T_magma=2000.0, Phi_global=0.5)
    none = dict.fromkeys('HCNSO', 0.0)
    out = _solve(equilibrium_atmosphere_authoritative_O, none, d, p_guess=guess, **KW)
    assert out['fO2_shift_derived'] == pytest.approx(-12.0, abs=1e-9)
    assert [out[s + '_bar'] for s in PRIMARIES] == [0.0] * 4
    assert 0.0 < out['O_kg_total'] < 10.0


@pytest.mark.filterwarnings('error')
def test_no_o_budget_has_no_sensitivity():
    """An O budget of 0 is met within 10 kg near IW-12: dlnO/dlog10fO2 is NaN, with no warning."""
    d = {**_options((), **EARTH, T_magma=1500.0, Phi_global=1.0), 'CO_included': 0}
    target = {'H': 0.0, 'C': 0.0, 'N': 1e19, 'S': 0.0, 'O': 0.0}
    with np.errstate(divide='raise', invalid='raise'):
        out = _solve(equilibrium_atmosphere_authoritative_O, target, d, **KW)
    assert out['fO2_shift_derived'] < -11.0
    assert 0.0 < out['O_kg_total'] < 10.0
    assert np.isnan(out['dlnO_dlog10fO2']) and out['fO2_shift_uncertainty'] == np.inf


def test_widest_range_of_the_draws_does_not_overflow():
    """p_guess_max of 1e300 bar is a valid number: the start is a state or None."""
    target, d = _low_offset_state()
    try:
        start = calsolve._log_pressure_start(target, d, 1e300)
    except OverflowError as err:
        pytest.fail(repr(err))
    assert start is None or np.all(np.isfinite(start))


@pytest.mark.parametrize('bad', [0.0, -1.0, np.nan, np.inf])
def test_bad_guess_ceiling_is_refused(bad):
    """The bound of the draws is checked before the first draw."""
    target, d = _low_offset_state()
    with pytest.raises(Exception) as caught:
        equilibrium_atmosphere(target, d, p_guess_max=bad, **KW)
    assert caught.type is ValueError and 'p_guess_max' in str(caught.value)


def test_failed_guess_is_followed_by_the_start(monkeypatch):
    """The second attempt after a poor p_guess starts in ln(p); no random draw is needed."""
    target, d = _low_offset_state()
    monkeypatch.setattr(calsolve, 'get_initial_pressures', lambda *a, **k: pytest.fail('draw'))
    guess = dict.fromkeys((*PRIMARIES, *noble_gases), 1e3)
    with pytest.raises(RuntimeError, match='max attempts, 1'):
        equilibrium_atmosphere(target, d, p_guess=guess, **KW)
    out = equilibrium_atmosphere(target, d, p_guess=guess, **{**KW, 'nguess': 2})
    _assert_root(out, STATES['buffered']['c04'])


@pytest.mark.parametrize('nguess', [1, 4])
@pytest.mark.parametrize('mode', ['buffered', 'o_budget'])
def test_start_is_searched_once_and_draws_follow(monkeypatch, mode, nguess):
    """After a poor p_guess: 1 search if an attempt is left, then a random draw per attempt."""
    state = STATES[mode][{'buffered': 'c04', 'o_budget': 'c01_free_O2_1000K'}[mode]]
    poor = dict.fromkeys((*PRIMARIES, *noble_gases), 1e3) | {'fO2_shift_IW': 0.0}
    names = {
        'buffered': ('_log_pressure_start', 'get_initial_pressures'),
        'o_budget': ('_warm_start_authoritative_O', 'get_initial_pressures_with_fO2'),
    }[mode]
    solver = equilibrium_atmosphere
    x0 = [1e3] * (4 + len(noble_gases))
    if mode == 'o_budget':
        solver, x0 = equilibrium_atmosphere_authoritative_O, [1e3] * 4 + [0.0] + x0[4:]
    starts, draws = [], []
    monkeypatch.setattr(calsolve, names[0], lambda *a, **k: starts.append(a))
    monkeypatch.setattr(calsolve, names[1], lambda *a, **k: draws.append(a) or list(x0))
    with pytest.raises(RuntimeError, match=f'max attempts.*{nguess}'):
        solver(
            state['target'], _options(**state['opts']), p_guess=poor, **{**KW, 'nguess': nguess}
        )
    assert len(starts) == (nguess > 1)
    assert len(draws) == nguess - 1


def test_good_guess_needs_no_search_of_the_offset(monkeypatch):
    """With the O budget, a guess at a root below the carbon maxima needs no offset search."""
    state = next(s for s in STATES['o_budget'].values() if s['P_surf'] < 5e3)
    solver, d = equilibrium_atmosphere_authoritative_O, _options(**state['opts'])
    guess = {**state['p'], 'fO2_shift_IW': state['fO2_shift']}
    monkeypatch.setattr(
        calsolve, '_warm_start_authoritative_O', lambda *a, **k: pytest.fail('search')
    )
    out = _solve(solver, state['target'], d, p_guess=guess, **KW)
    _assert_root(out, state)
    assert out['fO2_shift_derived'] == pytest.approx(state['fO2_shift'], abs=2e-3)


def test_start_is_the_root_when_fsolve_stops_early(monkeypatch):
    """fsolve reports no convergence and returns a poor point: the start itself closes and is returned."""
    target, d = _low_offset_state()
    calls = []

    def stopped(fun, x0, **kwargs):
        calls.append(x0)
        return np.full(len(x0), 1.0), {}, 5, 'stub: slow progress'

    monkeypatch.setattr(calsolve.opt, 'fsolve', stopped)
    out = _solve(equilibrium_atmosphere, target, d, **KW)
    assert len(calls) == 1
    np.testing.assert_allclose(calls[0][:4], [out[s + '_bar'] for s in PRIMARIES])
    _assert_root(out, STATES['buffered']['c04'], rel=1e-6)


@pytest.mark.parametrize('factor', [1.08, 1.00001])
@pytest.mark.parametrize('mode', ['buffered', 'o_budget'])
def test_start_is_the_root_when_fsolve_claims_a_worse_point(monkeypatch, mode, factor):
    """fsolve reports convergence (ier 1) at a point with more S2: the start is returned.

    8 % more S2 misses S by 4 %; 1e-5 more passes the tolerance and closes S less well.
    """
    state = STATES[mode]['c04' if mode == 'buffered' else 'c04_4000K']
    solver = {
        'buffered': equilibrium_atmosphere,
        'o_budget': equilibrium_atmosphere_authoritative_O,
    }[mode]
    outer = {'buffered': 'func', 'o_budget': 'func_authoritative_O'}[mode]
    claimed, outer = [], getattr(calsolve, outer)

    def worse(fun, x0, **kwargs):
        x = np.array(x0, dtype=float)
        x[3] *= factor
        if fun is outer:
            claimed.append((x0[3], x[3]))
        return x, {}, 1, 'stub: converged'

    monkeypatch.setattr(calsolve.opt, 'fsolve', worse)
    out = _solve(solver, state['target'], _options(**state['opts']), **KW)
    _assert_root(out, state)
    assert claimed, 'the outer solve ran'
    start, moved = claimed[-1]
    assert out['S2_bar'] == pytest.approx(start, rel=1e-9, abs=0)
    assert moved == pytest.approx(factor * start)


def test_best_draw_above_the_stop_is_still_a_start(monkeypatch):
    """No draw closes ln(M / M_target) to the stop of the search: the best of all draws is used.

    A cold, reduced gas whose largest and smallest pressure lie 22 decades apart ends at a
    residual of 1e-7.
    """
    target = {'H': 3.356922820747647e22, 'C': 1e23, 'N': 1e15, 'S': 1e14}
    d = _options((), **EARTH, T_magma=700.0, Phi_global=0.0, fO2_shift_IW=-4.0)
    monkeypatch.setattr(calsolve, 'LOG_START_TOL', 0.0)
    start = calsolve._log_pressure_start(target, d)
    assert start is not None
    misses = np.abs(calsolve.func(start, d, target)) / list(target.values())
    assert 0.0 < np.max(misses) <= 1e-5
    out = _solve(equilibrium_atmosphere, target, d, **KW)
    assert out['fallback'] is False


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    ('T', 'dIW', 'phi', 'p'),
    [
        (1500.0, 18.0, 1.0, (0.43, 64.5, 5.8e-10, 1.23e-27)),
        (1200.0, 19.2, 1.0, (0.1, 10.0, 0.1, 1.36e-32)),
        (1100.0, 19.6, 0.1, (1.79e-13, 5.0e-6, 2.19e-6, 1.9e-41)),
    ],
)
def test_oxygen_rich_gas_over_melt_comes_back(T, dIW, phi, p):
    """All S is SO2 here and S2 lies below 1e-26 bar: both solves return the chosen pressures.

    A draw of 1e-12 bar of S2 is 1e10 bar of SO2 or more, where the N2 law overflows.
    """
    d = _options((), **EARTH, T_magma=T, Phi_global=phi, fO2_shift_IW=dIW, fO2_model='sastre27')
    target = _budgets(p, d)
    fixed = _solve(equilibrium_atmosphere, target, d, **KW)
    free = _solve(equilibrium_atmosphere_authoritative_O, target, d, fO2_hint=4.0, **KW)
    for out in (fixed, free):
        found = [out[s + '_bar'] for s in PRIMARIES]
        np.testing.assert_allclose(found, p, rtol=2e-3, atol=0.0)
    assert free['fO2_shift_derived'] == pytest.approx(dIW, abs=1e-3)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('hint', [-12.0, -6.0, 0.0, 4.0, 8.0, 12.0])
@pytest.mark.parametrize(
    ('target', 'dIW'),
    [
        ({'H': 1e17, 'C': 5e19, 'N': 1e17, 'S': 1e11, 'O': 1.3424419023913243e21}, 14.0),
        ({'H': 1e20, 'C': 5e19, 'N': 1e17, 'S': 1e12, 'O': 9.265952084902229e20}, 6.0),
    ],
)
def test_offset_does_not_depend_on_the_hint(target, dIW, hint):
    """Thin oxidised gas over melt at 1500 K: every hint of the range leads to the same root."""
    d = _options((), **EARTH, T_magma=1500.0, Phi_global=1.0)
    out = _solve(equilibrium_atmosphere_authoritative_O, target, d, fO2_hint=hint, **KW)
    assert out['fO2_shift_derived'] == pytest.approx(dIW, abs=0.01)
    assert abs(out['O_res']) <= 1e-4 * target['O']


@pytest.mark.physics_invariant
@pytest.mark.parametrize('excess', [0.0, 1e-7, 1e-6])
def test_gas_at_the_pressure_limit_of_o2_is_found(excess):
    """1e7 bar of O2 at 700 K: an O budget within rtol of the end of the range has a state."""
    d = _options((), **EARTH, T_magma=700.0, Phi_global=0.0)
    d['fO2_shift_IW'] = calsolve._fO2_shift_ceiling(d)
    target = _budgets((1.0, 1.0, 1.0, 0.0), d)
    target['O'] *= 1.0 + excess
    out = _solve(equilibrium_atmosphere_authoritative_O, target, d, **KW)
    assert out['O2_bar'] == pytest.approx(1e7, rel=2e-6)
    with pytest.raises(RuntimeError, match='hold less O') as caught:
        equilibrium_atmosphere_authoritative_O({**target, 'O': 1.01 * target['O']}, d, **KW)
    nearest = float(str(caught.value).split('nearest at IW')[1])
    assert nearest == pytest.approx(d['fO2_shift_IW'], abs=1e-6)
    _solve(equilibrium_atmosphere, target, {**d, 'fO2_shift_IW': nearest}, **KW)


@pytest.mark.physics_invariant
def test_gas_above_the_pressure_limit_is_refused():
    """1.001e7 bar of N2, and an offset whose O2 is 2.7e9 bar, raise in the fixed-fO2 solve."""
    cold = _options((), **EARTH, T_magma=2000.0, Phi_global=0.0, fO2_shift_IW=0.0)
    column = 1e5 * 4.0 * np.pi * EARTH['radius'] ** 2 / EARTH['gravity']  # kg per bar
    none = dict.fromkeys('HCS', 0.0)
    held = _solve(equilibrium_atmosphere, {**none, 'N': 0.999e7 * column}, cold, **KW)
    assert held['N2_bar'] == pytest.approx(0.999e7, rel=1e-4)
    with pytest.raises(RuntimeError, match='Could not find solution'):
        equilibrium_atmosphere({**none, 'N': 1.001e7 * column}, cold, **KW)
    hot = _options((), **EARTH, T_magma=3000.0, Phi_global=0.5, fO2_shift_IW=12.0)
    with pytest.raises(RuntimeError, match=r'IW\+12.0 at 3000 K is an O2 pressure above'):
        equilibrium_atmosphere({'H': 1e20, 'C': 1e20, 'N': 0.0, 'S': 1e18}, hot, **KW)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('seed', range(4))
@pytest.mark.parametrize('p_co2', [4.0e3, 7.0e3, 8.0e3])
def test_start_is_the_root_of_low_co2_pressure(monkeypatch, p_co2, seed):
    """A C budget with 3 roots over a heavy planet: every seed gives the one of low pressure.

    The CO2 law has its maximum at 7230 bar at 2000 K. Total C rises with the pressure up to
    about 8700 bar, falls from there to about 24,000 bar and rises again.
    """
    d = _options((), **HEAVY, fO2_shift_IW=6.0, fO2_model='hirschmann')
    target = _budgets((50.0, p_co2, 5.0, 1e-7), d)
    more = {p: _budgets((50.0, p, 5.0, 1e-7), d)['C'] / target['C'] for p in (2.2e4, 1e5)}
    assert more[2.2e4] < 1.0 < more[1e5], 'the C budget is met again at higher pressures'
    monkeypatch.setattr(calsolve, 'LOG_START_SEED', seed)
    start = calsolve._log_pressure_start(target, d)
    assert start[1] == pytest.approx(p_co2, rel=1e-4)


# planets with 3 states for 1 C budget [kg], by the law that falls with the pressure
CARBON_PLANETS = {
    'CO$_2$ law': ({**HEAVY, 'fO2_shift_IW': 6.0}, 5.0e22),
    'CO law': ({**HEAVY, 'M_mantle': 6e26, 'fO2_shift_IW': -4.0}, 6.32e22),
    'CO law, metal': (
        {**EARTH, 'T_magma': 2000.0, 'Phi_global': 1.0, 'fO2_shift_IW': -4.0}
        | {'metal_mass': 1.9e24, '_metal_D': dict.fromkeys('HCNS', 1000.0)},
        1.4e23,
    ),
}


def _carbon(p_co2, d):
    """Total pressure [bar] and C mass [kg] of gas, melt and metal for CO2 and CO alone."""
    pin = {**dict.fromkeys(PRIMARIES, 0.0), 'CO2': float(p_co2)}
    melt = calsolve.dissolved_mass(pin, d)
    core = calsolve._core_masses(melt, d).get('C', 0.0)
    total = sum(calsolve.get_partial_pressures(pin, d).values())
    return total, calsolve.atmosphere_mass(pin, d)['C'] + melt['C'] + core


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_lowest_of_3_carbon_roots_is_returned(validation_plot):
    """Every guess and every range of the draws gives the lowest crossing of C(p) with the budget.

    Reference (separate root search): Brent's method on the C mass of a gas of CO2 and CO, which
    depends on 1 pressure, between the points of a fine grid. The melt loses CO2 above 7230 bar
    of CO2 at 2000 K, and CO above 6993 bar of gas.
    """
    curves = {}
    for name, (opts, budget) in CARBON_PLANETS.items():
        d = _options((), **opts, fO2_model='hirschmann')
        grid = np.geomspace(1e-1, 1e6, 800)
        total, mass = np.array([_carbon(p, d) for p in grid]).T
        cross = np.flatnonzero(np.diff(np.sign(mass - budget)))
        roots = [
            np.exp(
                brentq(lambda y: _carbon(np.exp(y), d)[1] - budget, *np.log(grid[i : i + 2]))
            )
            for i in cross
        ]
        assert len(roots) == 3 and roots[1] > 1.2 * roots[0], name
        target = {**dict.fromkeys('HNS', 0.0), 'C': budget}
        for p_max in (1e3, 1e4, 1e5, 1e6):
            start = calsolve._log_pressure_start(target, d, p_max)
            assert start[1] == pytest.approx(roots[0], rel=1e-6), (name, p_max)
        for p in roots:
            guess = {**dict.fromkeys(PRIMARIES, 0.0), 'CO2': p}
            kw = {**KW, 'fO2_model': 'hirschmann'}
            out = _solve(equilibrium_atmosphere, target, d, p_guess=guess, **kw)
            assert out['CO2_bar'] == pytest.approx(roots[0], rel=1e-4), (name, p)
            assert out['fallback'] is False
        curves[name] = total, mass / budget, [_carbon(p, d)[0] for p in roots], out['P_surf']

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        for total, mass, roots, found in curves.values():
            (line,) = ax.loglog(total, mass)
            ax.plot(roots, [1.0] * 3, 'o', mfc='none', color=line.get_color())
            ax.plot(found, 1.0, 'o', color=line.get_color())
        ax.axhline(1.0, ls=':', color=plt.rcParams['text.color'])
        ax.set(xlabel='total pressure [bar]', ylabel='C mass / C budget')
        ax.set(xlim=(1.5e3, 2e5), ylim=(0.4, 3.0))
        ax.legend(ax.lines[::3], curves, loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=3)
        fig.tight_layout()
        return fig

    validation_plot(figure, 'solve_carbon_roots')


@pytest.mark.physics_invariant
@pytest.mark.parametrize('p_co2', [4.9e4, 5.5e4, 8.0e4])
@pytest.mark.parametrize('others', [(0.0, 0.0, 0.0), (50.0, 5.0, 1e-7)])
def test_budget_above_the_low_branch_has_the_high_root(p_co2, others):
    """More C than the melt keeps below the CO2 maximum: the state of high pressure is found.

    The melt alone lets C(p) rise to a maximum near 8800 bar; a budget above it has 1 root.
    """
    d = _options((), **HEAVY, fO2_shift_IW=6.0, fO2_model='hirschmann')
    p = (others[0], p_co2, *others[1:])
    target = _budgets(p, d)
    low = max(
        _budgets((others[0], x, *others[1:]), d)['C'] for x in np.geomspace(1, 2.5e4, 300)
    )
    assert low < target['C'], 'the low branch ends below this budget'
    kw = {**KW, 'fO2_model': 'hirschmann'}
    for guess in (None, dict(zip(PRIMARIES, p))):
        out = _solve(equilibrium_atmosphere, target, d, p_guess=guess, **kw)
        found = [out[s + '_bar'] for s in PRIMARIES]
        np.testing.assert_allclose(found, p, rtol=1e-3, atol=0.0)


@pytest.mark.physics_invariant
def test_single_root_beside_a_flat_part_of_the_carbon_curve_is_found():
    """C(p) of this planet is nearly flat below its only root, at 27,171 bar of gas: the solves
    from the held laws and from the melt without C both stop there, and the draw reaches it."""
    d = _options((), M_mantle=1.98434e26, gravity=58.6079, radius=1.83645e7, T_magma=2997.5)
    d.update(Phi_global=0.133856, fO2_shift_IW=-1.5694, fO2_model='hirschmann')
    d.update(
        metal_mass=8.23191e25, _metal_D={'H': 4.36286, 'C': 239.014, 'N': 271.377, 'S': 377.079}
    )
    p = np.array([1.93732, 678.773, 2.79396, 6.28629e-11])
    target = {e: m for e, m in _budgets(p, d).items() if e != 'O'}
    start = _solve(calsolve._log_pressure_start, target, d)
    assert start is not None
    np.testing.assert_allclose(start, p, rtol=1e-6, atol=0.0)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('mode', ['guess', 'o_budget', 'o_guess', 'metal'])
def test_every_solve_returns_the_root_of_low_co2_pressure(mode):
    """The root of 4431 bar in all modes, also from guesses of 7200 and 17,000 bar of CO2."""
    d = _options((), **HEAVY, fO2_shift_IW=6.0, fO2_model='hirschmann')
    target = {'H': 1e22, 'C': 5e22, 'N': 1e20, 'S': 1e20}
    kw = {**KW, 'fO2_model': 'hirschmann', 'nguess': 2}
    low = _solve(equilibrium_atmosphere, target, d, **kw)
    assert low['P_surf'] == pytest.approx(4431.1, rel=1e-4)
    guess = {'H2O': 100.0, 'N2': 5.0, 'S2': 1e-7, 'fO2_shift_IW': 6.0}
    full = {**target, 'O': low['O_kg_total']}
    solver = equilibrium_atmosphere_authoritative_O
    if mode == 'metal':
        d.update(**EARTH, metal_mass=1.9e24, P_eq=7.0, T_eq=3500.0, dIW_eq=-2.0)
        d['fO2_shift_IW'] = 4.0
        target = {'H': 1e20, 'C': 7e22, 'N': 1e19, 'S': 1e19}
        out = _solve(equilibrium_atmosphere, target, d, **kw)
        assert out['CO2_bar'] == pytest.approx(4146.0, rel=1e-2)
        return
    if mode == 'o_budget':
        out = _solve(solver, full, d, fO2_hint=0.0, **kw)
        assert out['P_surf'] == pytest.approx(low['P_surf'], rel=1e-4)
        return
    solver, budgets = {'guess': (equilibrium_atmosphere, target), 'o_guess': (solver, full)}[
        mode
    ]
    for p in (7.2e3, 1.7e4):
        out = _solve(solver, budgets, d, p_guess={**guess, 'CO2': p}, **kw)
        assert out['P_surf'] == pytest.approx(low['P_surf'], rel=1e-4), p


@pytest.mark.physics_invariant
@pytest.mark.parametrize(('hint', 'found'), [(1.0, 1.0), (4.0, 2.2523)])
def test_state_of_a_guess_never_goes_to_a_higher_pressure(hint, found):
    """2 offsets hold the same O budget here: IW+1.0 at 17,166 bar and IW+2.25 at 60,083 bar.

    A search without a guess gives the state on the side of its hint. A guess at the state of
    low pressure keeps it with both hints; a guess at the other one leaves it only for the
    lower one.
    """
    d = _options((), **HEAVY, fO2_shift_IW=1.0, fO2_model='hirschmann')
    low = {**dict.fromkeys(PRIMARIES, 0.0), 'CO2': 7200.0, 'fO2_shift_IW': 1.0}
    target = _budgets([low[s] for s in PRIMARIES], d)
    kw = {**KW, 'fO2_model': 'hirschmann', 'fO2_hint': hint, 'nguess': 2}
    solver = equilibrium_atmosphere_authoritative_O
    cold = _solve(solver, target, d, **kw)
    assert cold['fO2_shift_derived'] == pytest.approx(found, abs=1e-3)
    kept = _solve(solver, target, d, p_guess=low, **kw)
    assert kept['fO2_shift_derived'] == pytest.approx(1.0, abs=1e-4)
    assert kept['P_surf'] == pytest.approx(17166.0, rel=1e-3)
    high = {**dict.fromkeys(PRIMARIES, 0.0), 'CO2': 45264.0, 'fO2_shift_IW': 2.25}
    moved = _solve(solver, target, d, p_guess=high, **kw)
    assert moved['fO2_shift_derived'] == pytest.approx(found, abs=1e-3)


@pytest.mark.physics_invariant
def test_state_far_above_the_draws_is_found():
    """The only state has 76,000 bar of CO2 and the draws end at 1000 bar: the solve without C
    in the melt reaches it, while the solves from the held laws and from the draws do not."""
    d = _options((), **EARTH, T_magma=1600.0, Phi_global=0.6, fO2_shift_IW=0.92)
    d.update(metal_mass=1.4e24, _metal_D=dict.fromkeys('HCNS', 650.0), fO2_model='hirschmann')
    p = (0.0, 7.6e4, 0.0, 0.0)
    start = calsolve._log_pressure_start(_budgets(p, d), d, 1e3)
    assert start is not None
    np.testing.assert_allclose(start, p, rtol=1e-6, atol=0.0)


@pytest.mark.physics_invariant
def test_state_of_a_guess_is_not_replaced_by_one_of_higher_pressure(monkeypatch):
    """A guess at the middle one of 3 states keeps it if the start in ln(p) gives the highest one,
    and leaves it for the lowest one: the total pressures decide."""
    opts, budget = CARBON_PLANETS['CO$_2$ law']
    d = _options((), **opts, fO2_model='hirschmann')
    low, middle, high = (
        np.exp(brentq(lambda y: _carbon(np.exp(y), d)[1] - budget, *np.log(ends)))
        for ends in ((1e3, 7e3), (9e3, 2.4e4), (2.4e4, 1e5))
    )
    assert low < middle < high
    target = {**dict.fromkeys('HNS', 0.0), 'C': budget}
    guess = {**dict.fromkeys(PRIMARIES, 0.0), 'CO2': middle}
    for start, kept in ((high, middle), (low, low)):
        found = np.array([0.0, start, 0.0, 0.0])
        monkeypatch.setattr(calsolve, '_log_pressure_start', lambda *args, x=found: x)
        out = _solve(
            equilibrium_atmosphere,
            target,
            d,
            p_guess=guess,
            **{**KW, 'fO2_model': 'hirschmann'},
        )
        assert out['CO2_bar'] == pytest.approx(kept, rel=1e-4)


# C budget [kg], H budget [kg], metal planet, and the primaries and the total pressure [bar] of
# its low state, above a carbon maximum; the high state is where the solve without C in the melt ends
LOW_METAL_STATES = {
    'C': (
        {'C': 2.67e24, 'H': 0.0},
        {'M_mantle': 4e25, 'radius': 1.191735767e7, 'gravity': 28.26351, 'T_magma': 1200.0}
        | {'metal_mass': 1.94e25, 'T_eq': 3500.0, 'P_eq': 7.0, 'dIW_eq': -6.0}
        | {'fO2_shift_IW': -2.4},
        {'H2O': 0.0, 'CO2': 1442.11},
        (58662.0, 839693.0),
    ),
    'H and C': (
        {'C': 1.3901250046267634e23, 'H': 1.5255240257641959e22},
        {**EARTH, 'T_magma': 1300.0, 'metal_mass': 1.9e24, 'T_eq': 1800.0, 'P_eq': 1.0}
        | {'dIW_eq': -3.2, 'fO2_shift_IW': -6.0},
        {'H2O': 0.01, 'CO2': 0.208224},
        (12013.9, 43507.0),
    ),
}


@pytest.mark.physics_invariant
@pytest.mark.parametrize('cold', [False, True])
@pytest.mark.parametrize('case', LOW_METAL_STATES)
def test_metal_planet_gives_the_state_of_lower_pressure(monkeypatch, caplog, case, cold):
    """2 states hold the budgets here; from a guess at the low one and from none the solve gives
    the low one, and 1 warning says that several states can exist.

    The start from the held laws fails in every draw and the one without C in the melt ends at
    the high state, so only the raw draws show the low one.
    """
    budgets, opts, near, (p_low, p_high) = LOW_METAL_STATES[case]
    d = _options((), **opts, Phi_global=1.0, fO2_model='hirschmann')
    target = {**budgets, 'N': 0.0, 'S': 0.0}
    kw = {**KW, 'fO2_model': 'hirschmann', 'rtol': 1e-5}
    monkeypatch.setattr(calsolve, '_METAL_WARNED', set())
    guess = None if cold else {'N2': 0.0, 'S2': 0.0, **near}
    out = _solve(equilibrium_atmosphere, target, d, p_guess=guess, **kw)
    assert out['P_surf'] == pytest.approx(p_low, rel=1e-3)
    assert out['P_surf'] < 0.5 * p_high
    for s, p in near.items():
        assert out[s + '_bar'] == pytest.approx(p, rel=1e-3), s
    for e in 'HC':
        assert abs(out[e + '_res']) <= 1e-4 * target[e], e
    assert sum('several states can hold the same budgets' in m for m in caplog.messages) == 1


@pytest.mark.parametrize('solver', ['buffered', 'o_budget'])
def test_metal_below_the_carbon_maxima_gives_no_warning_of_several_states(
    monkeypatch, caplog, solver
):
    """1e22 kg of C and Earth's metal: a state of 0.4 kbar lies below every carbon maximum."""
    d = _options((), **EARTH, T_magma=2000.0, Phi_global=1.0, metal_mass=1.94e24)
    d.update(P_eq=7.0, T_eq=3500.0, dIW_eq=-2.0, fO2_shift_IW=4.0)
    monkeypatch.setattr(calsolve, '_METAL_WARNED', set())
    target = {'H': 1e20, 'C': 1e22, 'N': 1e19, 'S': 1e18}
    out = _solve(equilibrium_atmosphere, target, d, **KW)
    if solver == 'o_budget':
        target['O'] = out['O_kg_total']
        out = _solve(equilibrium_atmosphere_authoritative_O, target, d, **KW)
    assert 10.0 < out['P_surf'] < 1e3
    assert not any('several states' in m for m in caplog.messages)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(('rtol', 'p_surf'), [(1e-5, 8816.4), (1e-10, 49058.0)])
def test_low_state_counts_only_within_the_tolerance_of_the_call(rtol, p_surf):
    """1e-9 more C than the melt keeps at a low pressure: at rtol 1e-5 the state at the maximum
    of C(p) closes the budget, at rtol 1e-10 only the high state does, in 1 attempt."""
    d = _options((), **HEAVY, fO2_shift_IW=6.0, fO2_model='hirschmann')
    top = max(_carbon(p, d)[1] for p in np.linspace(8.6e3, 8.9e3, 3001))
    target = {**dict.fromkeys('HNS', 0.0), 'C': top * (1.0 + 1.0e-9)}
    kw = {**KW, 'fO2_model': 'hirschmann', 'rtol': rtol}
    out = _solve(equilibrium_atmosphere, target, d, **kw)
    assert abs(out['C_res']) <= rtol * target['C']
    assert out['P_surf'] == pytest.approx(p_surf, rel=1e-3)
    assert out['fallback'] is False


@pytest.mark.parametrize('mode', ['buffered', 'o_budget'])
def test_cold_start_above_a_maximum_searches_once(monkeypatch, mode):
    """The state of 55,000 bar of CO2 comes from a cold start, so no second start follows."""
    d = _options((), **HEAVY, fO2_shift_IW=6.0, fO2_model='hirschmann')
    solver, name = {
        'buffered': (equilibrium_atmosphere, '_log_pressure_start'),
        'o_budget': (equilibrium_atmosphere_authoritative_O, '_warm_start_authoritative_O'),
    }[mode]
    real, calls = getattr(calsolve, name), []
    monkeypatch.setattr(calsolve, name, lambda *args: calls.append(args) or real(*args))
    kw = {**KW, 'fO2_model': 'hirschmann'} | ({} if mode == 'buffered' else {'fO2_hint': 6.0})
    out = _solve(solver, _budgets((0.0, 5.5e4, 0.0, 0.0), d), d, **kw)
    assert out['CO2_bar'] == pytest.approx(5.5e4, rel=1e-3)
    assert len(calls) == 1


def test_start_that_misses_a_trace_budget_does_not_replace_the_guess(monkeypatch):
    """A start with 0.5 % too much N, below `atol`, passes the mass gate but not the balance."""
    d = _options((), **HEAVY, fO2_shift_IW=6.0, fO2_model='hirschmann')
    p, near = (0.0, 5.5e4, 1e-3, 0.0), np.array([0.0, 5.5e4, 1.005e-3, 0.0])
    monkeypatch.setattr(calsolve, '_log_pressure_start', lambda *args: near)
    kw = {**KW, 'fO2_model': 'hirschmann', 'p_guess': dict(zip(PRIMARIES, p))}
    out = _solve(equilibrium_atmosphere, _budgets(p, d), d, **kw)
    assert out['N2_bar'] == pytest.approx(1e-3, rel=1e-4)
    assert abs(out['N_res']) <= max(1e-4 * out['N_kg_total'], 10.0)


@pytest.mark.parametrize('bad', [np.nan, np.inf, 1.0 + 1.0e-9j])
def test_candidate_that_is_not_finite_and_real_is_refused(bad):
    """The check of the numbers comes first: here every balance closes and no gas is too high."""

    def judge(x):
        return calsolve._checked_state(
            x, slice(None), [], lambda x: np.zeros(2), lambda r: True, lambda x: {'CO2': 1.0}
        )

    state, resid = judge([1.0, 2.0])
    assert state.tolist() == pytest.approx([1.0, 2.0]) and not resid.any()
    assert judge([1.0, bad]) is None


@pytest.mark.parametrize('mode', ['buffered', 'o_budget'])
def test_high_root_of_a_guess_stays_if_no_lower_one_is_found(monkeypatch, mode):
    """The search for a lower root fails, or finds that no offset fits: the guess is kept."""
    d = _options((), **HEAVY, fO2_shift_IW=6.0, fO2_model='hirschmann')
    p, kw = (0.0, 5.5e4, 0.0, 0.0), {**KW, 'fO2_model': 'hirschmann'}
    guess = {**dict(zip(PRIMARIES, p)), 'fO2_shift_IW': 6.0}
    searches = []
    if mode == 'buffered':
        solver, name, end = equilibrium_atmosphere, '_log_pressure_start', None
    else:
        solver, name = equilibrium_atmosphere_authoritative_O, '_warm_start_authoritative_O'
        end = calsolve._NoOffsetHoldsO('stub')

    def search(*args):
        searches.append(args)
        if end:
            raise end

    monkeypatch.setattr(calsolve, name, search)
    out = _solve(solver, _budgets(p, d), d, p_guess=guess, **kw)
    assert out['CO2_bar'] == pytest.approx(5.5e4, rel=1e-6)
    assert len(searches) == 1


@pytest.mark.physics_invariant
def test_held_carbon_laws_rise_with_the_pressure():
    """With the laws held at their maxima the melt gains C as the C gases rise next to fixed
    others, and never holds less than the laws give; below 5181 bar of gas nothing is held."""
    d = _options((), **HEAVY, fO2_shift_IW=-4.0, fO2_model='hirschmann')
    law, held, total = [], [], []
    for p_co2 in np.geomspace(1e-3, 1e4, 200):
        pin = {'H2O': 0.3, 'CO2': p_co2, 'N2': 5.0, 'S2': 1e-3}
        total.append(sum(calsolve.get_partial_pressures(pin, d).values()))
        law.append(calsolve.dissolved_mass(pin, d)['C'])
        held.append(calsolve._dissolved_mass(pin, -4.0, d, hold_carbon=True)['C'])
    law, held, total = map(np.array, (law, held, total))
    assert np.all(np.diff(held) >= 0.0) and np.any(np.diff(law) < 0.0)
    assert np.all(held >= law)
    np.testing.assert_array_equal(held[total < 5181.0], law[total < 5181.0])
    assert held[-1] > 1.2 * law[-1]


@pytest.mark.physics_invariant
def test_held_law_is_its_maximum_over_all_lower_pressures_of_the_gas():
    """Above its maximum a held law gives the largest melt content that the same gas has at any
    lower total pressure, found on a grid of pressures."""
    d = _options((), **HEAVY, fO2_shift_IW=2.0, fO2_model='hirschmann')
    pin = {'H2O': 300.0, 'CO2': 20000.0, 'N2': 5.0, 'S2': 1e-3}
    p = calsolve.get_partial_pressures(pin, d)
    total = sum(p.values())
    held = calsolve._dissolved_mass(pin, 2.0, d, hold_carbon=True)
    scale = np.linspace(1e-3, 1.0, 5000)
    ppmw = {
        'CO2': [calsolve.SolubilityCO2()(p['CO2'] * f, d['T_magma']) for f in scale],
        'CO': [calsolve.SolubilityCO()(p['CO'] * f, total * f) for f in scale],
        'CH4': [calsolve.SolubilityCH4()(p['CH4'] * f, total * f) for f in scale],
    }
    for s, grid in ppmw.items():
        assert max(grid) > 1.2 * grid[-1], f'{s} is above its maximum'
        assert held[s] == pytest.approx(1e-6 * d['M_mantle'] * max(grid), rel=1e-5), s


@pytest.mark.physics_invariant
@pytest.mark.parametrize('hint', [-6.0, 4.0, 8.0])
@pytest.mark.parametrize(('share', 'solves'), [(1.0005, True), (0.99, False)])
def test_metal_gives_the_o_mass_a_minimum(caplog, hint, share, solves):
    """Metal takes C from gas and melt, so their O mass has a minimum near IW+6 here.

    An O budget 0.05 % above the minimum has a root on each side of it, within 2 dex steps;
    1 % below it the search reports that it found no state, and the draws find none either.
    """
    d = _options((), **EARTH, T_magma=2000.0, Phi_global=1.0, metal_mass=1.94e24)
    d.update(P_eq=7.0, T_eq=3500.0, dIW_eq=-2.0)
    target = {'H': 1e20, 'C': 1e22, 'N': 1e19, 'S': 1e18}
    o_kg = {
        f: equilibrium_atmosphere(target, {**d, 'fO2_shift_IW': f}, **KW)['O_kg_total']
        for f in (4.0, 6.0, 8.0)
    }
    assert o_kg[6.0] < min(o_kg[4.0], 0.99 * o_kg[8.0])
    target['O'] = share * o_kg[6.0]
    solver = equilibrium_atmosphere_authoritative_O
    if solves:
        out = _solve(solver, target, d, fO2_hint=hint, **KW)
        assert abs(out['O_res']) <= 1e-4 * target['O']
        assert 4.0 < out['fO2_shift_derived'] < 8.0
    else:
        with pytest.raises(RuntimeError, match='Could not find solution') as caught:
            solver(target, d, fO2_hint=hint, **KW)
        assert caught.type is RuntimeError, 'with metal the search never says impossible'
        assert any('no state found that holds the O budget' in m for m in caplog.messages)


# metal planets whose O mass has 2 or more offsets for 1 O budget: options, budgets [kg], hints
O_WITH_METAL = {
    'Earth': (
        {**EARTH, 'T_magma': 2000.0, 'metal_mass': 1.94e24},
        {'H': 2.05e22, 'C': 9.5e22, 'O': 4.21e22},
        (1.5, 4.0),
    ),
    'tenth of Earth': (
        {'M_mantle': 4e23, 'radius': 3437003.5, 'gravity': 3.398021, 'T_magma': 3000.0}
        | {'metal_mass': 1.94e23},
        {'H': 0.0, 'C': 3.2e20, 'O': 2.84e20},
        (3.5, 4.0),
    ),
}


@pytest.mark.physics_invariant
@pytest.mark.parametrize('case', O_WITH_METAL)
def test_o_budget_with_metal_has_a_state_from_each_hint(case):
    """With metal O(f) turns between the samples of the search. The state is found all the same:
    a buffered solve at the derived offset holds the same O mass at the same pressure."""
    opts, budgets, hints = O_WITH_METAL[case]
    d = _options((), **opts, Phi_global=1.0, P_eq=7.0, T_eq=3500.0, dIW_eq=-2.0)
    d.update(fO2_model='hirschmann')
    target = {**budgets, 'N': 0.0, 'S': 0.0}
    kw = {**KW, 'fO2_model': 'hirschmann', 'rtol': 1e-5, 'nguess': 50}
    for hint in hints:
        out = _solve(
            equilibrium_atmosphere_authoritative_O,
            target,
            d,
            fO2_hint=hint,
            random_seed=0,
            **kw,
        )
        assert abs(out['O_res']) <= 1e-5 * target['O'], hint
        at = {**d, 'fO2_shift_IW': out['fO2_shift_derived']}
        guess = {s: out[s + '_bar'] for s in PRIMARIES}
        same = _solve(
            equilibrium_atmosphere, {e: target[e] for e in 'HCNS'}, at, p_guess=guess, **kw
        )
        assert same['O_kg_total'] == pytest.approx(target['O'], rel=1e-4), hint


@pytest.mark.physics_invariant
@pytest.mark.parametrize('hint', [3.0, 6.036])
def test_2_offsets_0_002_dex_apart_are_seen_at_a_strict_tolerance(hint):
    """An O budget 2e-9 above the minimum of O(f) has roots at IW+6.0351 and IW+6.0370."""
    d = _options((), **EARTH, T_magma=2000.0, Phi_global=1.0, metal_mass=1.94e24)
    d['_metal_D'] = {'H': 97.0, 'C': 111.0, 'N': 12.0, 'S': 67.0}
    target = {'H': 1e20, 'C': 1e22, 'N': 1e19, 'S': 1e18, 'O': 1.8728048085856152e21}
    kw = {**KW, 'fO2_model': 'hirschmann', 'rtol': 1e-10, 'random_seed': 0}
    out = _solve(equilibrium_atmosphere_authoritative_O, target, d, fO2_hint=hint, **kw)
    assert abs(out['O_res']) <= 1e-10 * target['O']
    roots = (6.035080691, 6.036982006)
    assert min(abs(out['fO2_shift_derived'] - f) for f in roots) < 1e-5


@pytest.mark.physics_invariant
@pytest.mark.parametrize('offset', [9.6, 350.0, 3e5])
def test_offset_above_the_limit_is_refused(offset):
    """An N2 gas without O closes at any offset, as an O2 pressure beyond the float range is set
    to 0: an offset above IW+9.56 (1e7 bar of O2 at 3000 K) is refused all the same."""
    d = _options((), **EARTH, T_magma=3000.0, Phi_global=0.0, fO2_model='hirschmann')
    n2 = {'H2O': 0.0, 'CO2': 0.0, 'N2': 2.0, 'S2': 0.0}
    target = {**_budgets((0.0, 0.0, 2.0, 0.0), {**d, 'fO2_shift_IW': -12.0}), 'O': 0.0}
    with pytest.raises(RuntimeError, match='Could not find solution'):
        equilibrium_atmosphere_authoritative_O(
            target,
            d,
            p_guess={**n2, 'fO2_shift_IW': offset},
            **{**KW, 'fO2_model': 'hirschmann'},
        )


@pytest.mark.parametrize('metal', [False, True])
@pytest.mark.parametrize(
    'solver', [equilibrium_atmosphere, equilibrium_atmosphere_authoritative_O]
)
def test_co2_pressure_above_the_maximum_of_the_law_warns_once(caplog, solver, metal):
    """1 warning per solve above 83.15 T / 23 bar over melt; none below it and none without melt."""
    d = _options((), **EARTH, T_magma=2000.0, Phi_global=0.5, fO2_shift_IW=4.0)
    d.update(fO2_model='sastre27')
    if metal:
        d.update(metal_mass=1e23, P_eq=7.0, T_eq=3500.0, dIW_eq=-2.0)
    maximum = SolubilityCO2().pressure_of_maximum(2000.0)
    assert maximum == pytest.approx(7230.4, abs=0.1)

    def warned(p_co2, **change):
        state = {**d, **change}
        target = _budgets((10.0, p_co2, 1.0, 1e-3), state)
        caplog.clear()
        out = _solve(solver, target, state, **KW)
        above = [m for m in caplog.messages if 'the CO2 solubility law has its maximum' in m]
        return out['CO2_bar'] > maximum, len(above)

    assert warned(1.0e4) == (True, 1)
    assert warned(5.0e3) == (False, 0)
    if not metal:
        assert warned(1.0e4, Phi_global=0.0) == (True, 0)


def test_arithmetic_error_of_a_draw_goes_to_the_next_draw(monkeypatch):
    """A solve whose residual raises is passed over; without any good solve there is no start."""
    target, d = _low_offset_state()
    real, calls = calsolve.opt.root, []

    def flaky(*args, **kwargs):
        calls.append(args)
        if len(calls) == 1:
            raise OverflowError('stub')
        return real(*args, **kwargs)

    monkeypatch.setattr(calsolve.opt, 'root', flaky)
    assert _solve(calsolve._log_pressure_start, target, d) is not None
    assert len(calls) >= 2

    def broken(*args, **kwargs):
        raise ZeroDivisionError('stub')

    monkeypatch.setattr(calsolve.opt, 'root', broken)
    assert calsolve._log_pressure_start(target, d) is None


@pytest.mark.physics_invariant
def test_offset_ceiling_is_the_pressure_ceiling_of_o2():
    """The largest offset is that of 1e7 bar of O2: above IW+12 in a cold gas, below in a hot one."""
    for T, expected in ((700.0, 39.7), (1400.0, 19.9), (3000.0, 9.6)):
        ceiling = calsolve._fO2_shift_ceiling({'T_magma': T, 'fO2_model': 'hirschmann'})
        assert ceiling == pytest.approx(expected, abs=0.05), T
    log10_p_o2 = OxygenFugacity('hirschmann')(
        700.0, calsolve._fO2_shift_ceiling({'T_magma': 700.0})
    )
    assert log10_p_o2 == pytest.approx(np.log10(calsolve.P_CEILING_BAR), abs=1e-9)
    # the bound follows the buffer of the solve
    fischer = calsolve._fO2_shift_ceiling({'T_magma': 700.0, 'fO2_model': 'fischer'})
    assert fischer == pytest.approx(40.3, abs=0.05)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_free_oxygen_gas_has_the_pressure_of_its_column(validation_plot):
    """An almost pure O2 gas has p = M g / (4 pi R^2), and its offset is log10(p / fO2_IW).

    Reference (analytical limit): with 1e-7 parts of the other elements the O budget is the
    gas column. The offset is IW+34 at 700 K. The tolerance of the pressure is 1e-4 because
    the molar mass of O2 in constants.py is 3e-5 larger than that of 2 O.
    """
    p_bar = 1e-5 * 1e20 * 9.8 / (4.0 * np.pi * 6.4e6**2)
    target = {'H': 1e13, 'C': 1e13, 'N': 1e13, 'S': 1e13, 'O': 1e20}
    temps, found = [700.0, 800.0, 1000.0, 1200.0, 1400.0], []
    iw = OxygenFugacity('sastre27')
    for T in temps:
        d = _options((), **EARTH, T_magma=T, Phi_global=0.0)
        out = equilibrium_atmosphere_authoritative_O(
            target, d, fO2_hint=4.0, random_seed=0, **KW
        )
        found.append(out['fO2_shift_derived'])
        assert out['O2_bar'] == pytest.approx(p_bar, rel=1e-4), T
        assert found[-1] == pytest.approx(np.log10(p_bar) - iw(T, 0.0), abs=1e-4), T
        assert found[-1] > calsolve.FO2_HARD_MAX, T

    def figure():
        import matplotlib.pyplot as plt

        grid = np.linspace(680.0, 1420.0, 100)
        fig, ax = plt.subplots()
        ax.plot(grid, [np.log10(p_bar) - iw(T, 0.0) for T in grid], label='gas column')
        ax.plot(temps, found, 'o', label='solve')
        ax.set(xlabel='T [K]', ylabel=r'$\Delta$IW [dex]')
        ax.legend()
        fig.tight_layout()
        return fig

    validation_plot(figure, 'solve_free_oxygen')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_cold_start_returns_the_chosen_states(validation_plot):
    """25 random states over 18 decades of pressure come back from their budgets in 1 attempt.

    Reference (manufactured solution): the budgets are computed from the chosen pressures, so
    these pressures are the answer. The largest relative error allowed is 1e-3.
    """
    rng, chosen, found = np.random.default_rng(4), [], []
    while len(chosen) < 25:
        p = 10.0 ** rng.uniform(-14.0, 4.5, 4)
        pin = dict(zip(PRIMARIES, p))
        d = _options((), **EARTH, T_magma=rng.uniform(1200, 4000))
        d.update(
            Phi_global=rng.uniform(), fO2_shift_IW=rng.uniform(-6, 8), fO2_model='sastre27'
        )
        gas, melt = calsolve.atmosphere_mass(pin, d), calsolve.dissolved_mass(pin, d)
        target = {e: gas[e] + melt[e] for e in 'HCNS'}
        if min(target.values()) < 1e6 or max(target.values()) > 1e25:
            continue
        out = equilibrium_atmosphere(
            target, d, **{**KW, 'rtol': 1e-7, 'atol': 0.0, 'xtol': 1e-10}
        )
        chosen.append(p)
        found.append([out[s + '_bar'] for s in PRIMARIES])
    chosen, found = np.array(chosen), np.array(found)
    np.testing.assert_allclose(found, chosen, rtol=1e-3)
    assert chosen.max() / chosen.min() > 1e17

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        for i, (s, mark) in enumerate(zip(('H$_2$O', 'CO$_2$', 'N$_2$', 'S$_2$'), 'osD^')):
            ax.loglog(chosen[:, i], found[:, i], mark, mfc='none', label=s)
        edge = np.array([1e-15, 1e6])
        ax.plot(edge, edge, ls=':', color=plt.rcParams['text.color'], label='1:1')
        ax.set(xlabel='chosen pressure [bar]', ylabel='pressure from the solve [bar]')
        ax.legend()
        fig.tight_layout()
        return fig

    validation_plot(figure, 'solve_chosen_states')


def test_start_that_misses_a_balance_by_more_than_1_percent_is_dropped(monkeypatch):
    """20 draws stopped after 3 residual calls are far from the root: there is no start."""
    target, d = _low_offset_state()
    monkeypatch.setattr(calsolve, 'LOG_START_MAXFEV', 3)
    assert calsolve._log_pressure_start(target, d) is None
    monkeypatch.setattr(calsolve, 'LOG_START_MAX', np.inf)
    best = calsolve._log_pressure_start(target, d)
    miss = [abs(r) / b for r, b in zip(calsolve.func(list(best), d, target), target.values())]
    assert max(miss) > 0.01


@pytest.mark.parametrize(('miss', 'found'), [(0.99e-2, True), (1.01e-2, False)])
def test_start_closes_every_balance_to_1_percent(monkeypatch, miss, found):
    """The best draw is a start up to a miss of 1 % in ln(M / M_target), and none above it."""
    target, d = _low_offset_state()
    monkeypatch.setattr(
        calsolve.opt, 'root', lambda f, x, **k: SimpleNamespace(x=x, fun=np.array([0.0, miss]))
    )
    start = calsolve._log_pressure_start(target, d)
    assert (start is not None) == found
    assert start is None or np.all(start > 0.0)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(('dIW', 'top'), [(0.0, 1e5), (18.0, 4.7e-21)])
def test_so2_of_every_draw_stays_below_the_guess_ceiling(monkeypatch, dIW, top):
    """1e5 bar of SO2 at IW+18 and 1500 K hold 5e-21 bar of S2: the draws of S2 end there, and
    span 17 decades as those of the other gases."""
    d = _options((), **EARTH, T_magma=1500.0, Phi_global=1.0, fO2_shift_IW=dIW)
    draws = []

    def record(residual, ln_p, **kwargs):
        draws.append(np.exp(ln_p[3]))
        raise ZeroDivisionError('stub')

    monkeypatch.setattr(calsolve.opt, 'root', record)
    calsolve._log_pressure_start(dict.fromkeys('HCNS', 1e20), d)
    assert draws[::3] == draws[1::3] == draws[2::3], 'each draw is tried from 3 starts'
    draws = draws[::3]
    none = dict.fromkeys(PRIMARIES, 0.0)
    so2 = [calsolve.get_partial_pressures({**none, 'S2': p}, d)['SO2'] for p in draws]
    assert len(so2) == 20 and max(so2 + draws) <= 1e5
    assert max(so2 + draws) > 1e4, 'the draws reach up to the ceiling'
    assert 0.99e-17 * top < min(draws) < 1e-15 * top and max(draws) > 1e-2 * top
