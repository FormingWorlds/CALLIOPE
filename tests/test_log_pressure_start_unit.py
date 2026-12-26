"""Tests of the cold start in ln(p) with the solver or the search of the start mocked.

Covers ``_log_pressure_start`` of src/calliope/solve.py and its use in the 2 solves. Contract
clauses checked here:

- the start is searched once, then random draws follow; an error of a draw goes to the next one;
- the start is returned when fsolve stops early or claims a point that closes less well;
- a state found from a guess is replaced only by one of lower total pressure that closes every
  balance;
- a trial pressure that is not finite ends the solve before the masses are computed;
- a start closes every balance to 1 percent, and no draw has SO2 above the ceiling.

The options, budgets and stored states are those of test_log_pressure_start.py, which runs the
real solver. Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest
from scipy.optimize import brentq
from test_log_pressure_start import (
    CARBON_PLANETS,
    EARTH,
    HEAVY,
    KW,
    PRIMARIES,
    STATES,
    _assert_root,
    _budgets,
    _carbon,
    _low_offset_state,
    _options,
    _solve,
)

from calliope import solve as calsolve
from calliope.constants import noble_gases
from calliope.solve import equilibrium_atmosphere, equilibrium_atmosphere_authoritative_O

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

# the first stored state of each solve, IW-6 with little S, and the gas of free O2 at 1000 K
REDUCED = {mode: next(iter(STATES[mode].values())) for mode in ('buffered', 'o_budget')}
FREE_O2 = next(s for s in STATES['o_budget'].values() if s['opts']['T_magma'] == 1000.0)


@pytest.mark.parametrize('nguess', [1, 4])
@pytest.mark.parametrize('mode', ['buffered', 'o_budget'])
def test_start_is_searched_once_and_draws_follow(monkeypatch, mode, nguess):
    """After a poor p_guess: 1 search if an attempt is left, then a random draw per attempt."""
    state = REDUCED[mode] if mode == 'buffered' else FREE_O2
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
    _assert_root(out, REDUCED['buffered'], rel=1e-6)


@pytest.mark.parametrize('factor', [1.08, 1.00001])
@pytest.mark.parametrize('mode', ['buffered', 'o_budget'])
def test_start_is_the_root_when_fsolve_claims_a_worse_point(monkeypatch, mode, factor):
    """fsolve reports convergence (ier 1) at a point with more S2: the start is returned.

    8 % more S2 misses S by 4 %; 1e-5 more passes the tolerance and closes S less well.
    """
    state = REDUCED[mode]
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


def test_start_that_misses_a_trace_budget_does_not_replace_the_guess(monkeypatch):
    """A start with 0.5 % too much N, below `atol`, passes the mass gate but not the balance."""
    d = _options((), **HEAVY, fO2_shift_IW=6.0, fO2_model='hirschmann')
    p, near = (0.0, 5.5e4, 1e-3, 0.0), np.array([0.0, 5.5e4, 1.005e-3, 0.0])
    monkeypatch.setattr(calsolve, '_log_pressure_start', lambda *args: near)
    kw = {**KW, 'fO2_model': 'hirschmann', 'p_guess': dict(zip(PRIMARIES, p))}
    out = _solve(equilibrium_atmosphere, _budgets(p, d), d, **kw)
    assert out['N2_bar'] == pytest.approx(1e-3, rel=1e-4)
    assert abs(out['N_res']) <= max(1e-4 * out['N_kg_total'], 10.0)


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
        end = calsolve.NoOffsetHoldsO('stub')

    def search(*args):
        searches.append(args)
        if end:
            raise end

    monkeypatch.setattr(calsolve, name, search)
    out = _solve(solver, _budgets(p, d), d, p_guess=guess, **kw)
    assert out['CO2_bar'] == pytest.approx(5.5e4, rel=1e-6)
    assert len(searches) == 1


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


@pytest.mark.parametrize(
    ('ln_p', 'evaluated'), [(709.0, True), (710.0, False), (np.nan, False)]
)
def test_solve_ends_at_a_trial_pressure_that_is_not_finite(monkeypatch, ln_p, evaluated):
    """exp(709) is finite, exp(710) is not: the residual raises before it computes the masses."""
    target, d = _low_offset_state()
    masses, ended = [], []
    zero = dict.fromkeys(target, 0.0)
    monkeypatch.setattr(calsolve, 'atmosphere_mass', lambda pin, d: masses.append(pin) or zero)
    monkeypatch.setattr(calsolve, '_dissolved_mass', lambda *a, **k: dict(zero))

    def root(residual, x, args, **kwargs):
        x[1] = ln_p
        try:
            assert np.isfinite(residual(x, *args)).all()  # with a mass of 0
        except ArithmeticError as err:
            ended.append(str(err))
            raise
        return SimpleNamespace(x=x, fun=np.ones(x.size))

    monkeypatch.setattr(calsolve.opt, 'root', root)
    assert calsolve._log_pressure_start(target, d) is None
    assert bool(masses) == evaluated
    assert ('not finite' in ' '.join(ended)) != evaluated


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
