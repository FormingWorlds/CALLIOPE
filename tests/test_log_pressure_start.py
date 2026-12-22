"""Tests for the cold start in ln(p) of the solves in src/calliope/solve.py (``_log_pressure_start``).

A cold start (no ``p_guess``) solves the balances for the logarithm of the primary pressures
and starts ``fsolve`` from that root. Contract clauses checked here:

- one attempt is enough where the primaries span up to 52 decades: reduced planets at IW-6,
  planets with 40,000 ppmw H, hot planets that lost N and most C, and gas of free O2 whose
  offset lies above IW+12;
- pressures chosen first and turned into budgets come back from the budgets alone (over the
  whole input space in test_invariants_hypothesis.py);
- an absent element keeps its primary at zero; the caller's random draws stay untouched;
- a start that fsolve cannot improve is judged as a root; a state without a root gives None.

The stored states (data/cold_start_states.json) hold budgets and the root of a separate damped
Newton solve in ln(p). Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from calliope import solve as calsolve
from calliope.constants import noble_gases, volatile_species
from calliope.oxygen_fugacity import OxygenFugacity
from calliope.solve import equilibrium_atmosphere, equilibrium_atmosphere_authoritative_O

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

STATES = json.loads((Path(__file__).parent / 'data' / 'cold_start_states.json').read_text())
# tolerances of the PROTEUS outgassing step, and a single attempt
KW = dict(xtol=1e-6, rtol=1e-4, atol=1e16, nguess=1, nsolve=3000, opt_solver=False)
KW.update(print_result=False, fO2_model='sastre27')
PRIMARIES = ('H2O', 'CO2', 'N2', 'S2')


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
    """Every balance closes to rtol, and each pressure above 1e-20 bar equals the stored root."""
    for e, budget in state['target'].items():
        assert abs(out[e + '_res']) <= max(1e-4 * budget, 10.0), e
    for s, p in state['p'].items():
        assert out[s + '_bar'] == pytest.approx(p, rel=rel, abs=1e-20), s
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
    d = _options(('Ar',), M_mantle=4e24, gravity=9.8, radius=6.4e6, T_magma=2000.0)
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
    'target', [dict.fromkeys('HCNS', 0.0), {**dict.fromkeys('HCNS', 1e20), 'H': np.nan}]
)
def test_no_start_without_a_finite_budget(target):
    """No budget at all, or a NaN budget, gives no start and no exception."""
    d = _options((), M_mantle=4e24, gravity=9.8, radius=6.4e6, T_magma=2000.0)
    d.update(Phi_global=0.5, fO2_shift_IW=1.0)
    assert calsolve._log_pressure_start(target, d) is None
    assert calsolve._log_pressure_start({**target, 'H': 1e20}, d) is not None


def test_no_start_for_a_state_without_a_root():
    """S 1e14 kg in a reduced melt has no root (the S2 law gives no S below 1e-20 bar): None."""
    target = {'H': 1e20, 'C': 5e19, 'N': 5e19, 'S': 1e14}
    d = _options((), M_mantle=4e24, gravity=9.8, radius=6.4e6, T_magma=1500.0)
    d.update(Phi_global=1.0, fO2_shift_IW=-4.0)
    assert calsolve._log_pressure_start(target, d) is None
    assert calsolve._log_pressure_start({**target, 'S': 1e18}, d) is not None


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


def test_start_is_searched_once_and_draws_follow(monkeypatch):
    """Without a start, every further attempt after a poor p_guess is a random draw."""
    target, d = _low_offset_state()
    starts, draws, poor = [], [], [1e3] * (4 + len(noble_gases))
    monkeypatch.setattr(calsolve, '_log_pressure_start', lambda *a: starts.append(a))
    monkeypatch.setattr(
        calsolve, 'get_initial_pressures', lambda *a, **k: draws.append(a) or list(poor)
    )
    guess = dict(zip((*PRIMARIES, *noble_gases), poor))
    with pytest.raises(RuntimeError, match='max attempts, 4'):
        equilibrium_atmosphere(target, d, p_guess=guess, **{**KW, 'nguess': 4})
    assert len(starts) == 1
    assert len(draws) >= 3


def test_good_guess_needs_no_search_of_the_offset(monkeypatch):
    """With the O budget, a guess at the root solves in one attempt without the offset search."""
    state = next(iter(STATES['o_budget'].values()))
    solver, d = equilibrium_atmosphere_authoritative_O, _options(**state['opts'])
    guess = {s: state['p'].get(s, 0.0) for s in (*PRIMARIES, *noble_gases)}
    guess['fO2_shift_IW'] = state['fO2_shift']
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


def test_arithmetic_error_of_a_draw_goes_to_the_next_draw(monkeypatch):
    """A draw whose residual raises is passed over; without any good draw there is no start."""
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
    """The largest offset is that of 1e7 bar of O2, and 12 where that lies below IW+12."""
    for T, expected in ((700.0, 39.7), (1400.0, 19.9), (3000.0, 12.0)):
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
        d = _options((), M_mantle=4e24, gravity=9.8, radius=6.4e6, T_magma=T, Phi_global=0.0)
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
        d = _options(
            (), M_mantle=4e24, gravity=9.8, radius=6.4e6, T_magma=rng.uniform(1200, 4000)
        )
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
