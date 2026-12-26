"""Tests for the cold start of ``equilibrium_atmosphere_authoritative_O`` in src/calliope/solve.py.

A cold start (no ``p_guess``) first searches the fO2 offset at which the
fixed-fO2 solve ``equilibrium_atmosphere`` holds the O budget, and starts the
five-unknown solve from that consistent state. Contract clauses checked here:

- the case of issue 55 (Earth mass, 1500 K, Phi 0, gas-only grid inventory
  'low', gravity one float above G M / R^2) converges, and the derived offset
  does not depend on the last bit of the gravity;
- when fsolve stops without convergence from a warm start that already passes
  the per-element test, that start is the accepted root;
- the result carries the conditioning ``dlnO_dlog10fO2`` and the implied fO2
  uncertainty ``fO2_shift_uncertainty`` [dex], and the conditioning matches a
  finite difference of the fixed-fO2 solve;
- a root just below offsets where the fixed-fO2 solve fails is found;
- a failed search falls back to the random restarts; a given ``p_guess``
  skips the search; a seed makes the result reproducible.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import logging
import warnings

import numpy as np
import pytest
from test_metal_solve import _metal

from calliope import solve as calsolve
from calliope.constants import molar_mass, noble_gases, ocean_moles, volatile_species
from calliope.solve import equilibrium_atmosphere, equilibrium_atmosphere_authoritative_O

logging.getLogger('fwl.calliope').setLevel(logging.WARNING)

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(120)]

# Earth mass and radius of the cross-code gas-only grid; G M / R^2 = 9.930522397640205 m s-2
M_EARTH = 5.972e24  # kg
R_GRID = 6.335439e6  # m
G_GRID = 6.67430e-11 * M_EARTH / R_GRID**2
SOLVE_KW = dict(
    rtol=1e-5, atol=1e10, xtol=1e-8, nguess=1000, opt_solver=False, print_result=False
)


def _targets(scale: float) -> dict:
    """Gas-only grid inventory [kg]: H = scale ocean of H2, C = S = H, N = H/2 by mass, O stoichiometric."""
    h = scale * float(ocean_moles * molar_mass['H2'])
    n_h, n_c = h / molar_mass['H'], h / molar_mass['C']
    n_n, n_s = 0.5 * h / molar_mass['N'], h / molar_mass['S']
    n_o = 0.5 * n_h + 2.0 * n_c + 2.0 * n_s
    moles = {'H': n_h, 'C': n_c, 'N': n_n, 'S': n_s, 'O': n_o}
    return {el: n * float(molar_mass[el]) for el, n in moles.items()}


def _ddict(gravity: float = G_GRID, T: float = 1500.0, Phi: float = 0.0) -> dict:
    """Earth-mass planet with a 0.325 core fraction, every volatile on, no noble gases, Fischer IW."""
    d = {
        'M_mantle': (1.0 - 0.325) * M_EARTH,
        'gravity': gravity,
        'radius': R_GRID,
        'Phi_global': Phi,
        'T_magma': T,
        'fO2_shift_IW': 2.0,
        'fO2_model': 'fischer',
    }
    for sp in volatile_species:
        d[sp + '_included'] = 1
        d[sp + '_initial_bar'] = 0.0
    for ng in noble_gases:
        d[ng + '_included'] = 0
        d[ng + '_initial_bar'] = 0.0
        d[ng + '_ppmw'] = 0.0
    return d


def _fixed_fO2_slope(target: dict, d: dict, f: float) -> float:
    """d O_kg_total / d log10 fO2 over the O of gas and melt, from 2 fixed-fO2 solves at f +- 0.05 dex."""
    budget, volatile = [], []
    for x in (f - 0.05, f + 0.05):
        np.random.seed(0)
        fixed = equilibrium_atmosphere(
            {el: target[el] for el in 'HCNS'},
            {**d, 'fO2_shift_IW': x},
            **{**SOLVE_KW, 'nguess': 7500},
        )
        budget.append(fixed['O_kg_total'])
        volatile.append(fixed['O_kg_atm'] + fixed['O_kg_liquid'])
    return (budget[1] - budget[0]) / 0.1 / np.mean(volatile)


def _solve_or_fail(*args, **kwargs):
    """Authoritative-O solve that must return: any exception fails the test by assertion."""
    try:
        return equilibrium_atmosphere_authoritative_O(*args, **kwargs)
    except Exception as exc:
        pytest.fail(f'the solve raised {type(exc).__name__}: {exc}')


def _tol_ratio(out: dict, target: dict, rtol: float = 1e-5) -> np.ndarray:
    """|residual| over the per-element tolerance max(target rtol, 10 kg) for H, C, N, S, O."""
    res = np.array([out[el + '_res'] for el in 'HCNSO'])
    tol = np.maximum(np.array([target[el] for el in 'HCNSO']) * rtol, calsolve.TRUNC_MASS)
    return np.abs(res) / tol


@pytest.mark.physics_invariant
def test_issue_55_one_ulp_above_converges():
    """Issue 55: inventory 'low', 1500 K, Phi 0, gravity nextafter(G M / R^2) converges inside the per-element test."""
    target = _targets(0.1)
    g = float(np.nextafter(G_GRID, np.inf))
    out = equilibrium_atmosphere_authoritative_O(
        dict(target), _ddict(gravity=g), fO2_hint=2.0, random_seed=42, **SOLVE_KW
    )
    assert np.all(_tol_ratio(out, target) <= 1.0)
    # oxidised root: the stoichiometric O budget puts S in SO2, so dIW is high but inside the box
    assert 9.3 < out['fO2_shift_derived'] < 10.9
    assert out['SO2_bar'] > 1e6 * out['S2_bar']


@pytest.mark.physics_invariant
def test_derived_offset_independent_of_last_bit_of_gravity():
    """Gravities 5 floats below to 5 above G M / R^2 give one derived offset to 1e-6 dex."""
    target = _targets(0.1)
    dIW = []
    for k in range(-5, 6):
        g = G_GRID
        for _ in range(abs(k)):
            g = float(np.nextafter(g, np.inf if k > 0 else -np.inf))
        out = equilibrium_atmosphere_authoritative_O(
            dict(target), _ddict(gravity=g), fO2_hint=2.0, random_seed=42, **SOLVE_KW
        )
        dIW.append(out['fO2_shift_derived'])
    assert np.ptp(dIW) < 1e-6
    assert 9.3 < dIW[0] < 10.9


@pytest.mark.physics_invariant
def test_maxfev_stop_accepts_search_start_inside_tolerance(monkeypatch):
    """High inventory, 1500 K, Phi 1, 10 residual calls per fsolve: the five-unknown solve stops
    on maxfev (ier 2) and the search start, which closes every element, is the result."""
    starts, stops = [], []
    search, fsolve = calsolve._warm_start_authoritative_O, calsolve.opt.fsolve

    def spy_search(*args):
        starts.append(search(*args))
        return starts[-1]

    def spy_fsolve(func, x0, **kwargs):
        result = fsolve(func, x0, **kwargs)
        if func is calsolve.func_authoritative_O:
            stops.append(result[2])
        return result

    monkeypatch.setattr(calsolve, '_warm_start_authoritative_O', spy_search)
    monkeypatch.setattr(calsolve.opt, 'fsolve', spy_fsolve)
    target = _targets(10.0)
    kw = {**SOLVE_KW, 'nguess': 1, 'nsolve': 10}
    out = _solve_or_fail(dict(target), _ddict(Phi=1.0), fO2_hint=2.0, random_seed=42, **kw)
    assert stops == [2]
    result = [out[s + '_bar'] for s in ('H2O', 'CO2', 'N2', 'S2')] + [out['fO2_shift_derived']]
    np.testing.assert_array_equal(result, starts[0])
    assert np.all(_tol_ratio(out, target) <= 1.0)
    assert 9.3 < out['fO2_shift_derived'] < 10.9


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'scale,T,Phi',
    [(10.0, 1500.0, 1.0), (0.1, 1500.0, 0.0), (1.0, 2000.0, 1.0), (0.1, 3000.0, 1.0)],
    ids=['high-1500K-molten', 'low-1500K-frozen', 'default-2000K-molten', 'low-3000K-molten'],
)
def test_conditioning_matches_fixed_fO2_finite_difference(scale, T, Phi):
    """dlnO/dlog10fO2 from the result agrees with a central difference of the fixed-fO2 O mass.

    The two are independent routes: the Jacobian of the five-unknown residual at the
    root, and two fixed-fO2 solves at +-0.05 dex. The cases span 4 orders of magnitude
    of the conditioning; 2 % covers the second-order error of the 0.05 dex step.
    """
    target = _targets(scale)
    d = _ddict(T=T, Phi=Phi)
    out = equilibrium_atmosphere_authoritative_O(
        dict(target), d, fO2_hint=2.0, random_seed=42, **SOLVE_KW
    )
    slope = _fixed_fO2_slope(target, d, out['fO2_shift_derived'])
    assert out['dlnO_dlog10fO2'] == pytest.approx(slope, rel=2e-2)
    assert out['dlnO_dlog10fO2'] > 0.0  # more oxidised melt and gas hold more O
    # all 5 tolerances: at least the O part rtol / S, at most 5 times it here
    assert 1e-5 / out['dlnO_dlog10fO2'] < out['fO2_shift_uncertainty'] < 5e-5 / slope


def test_failed_search_falls_back_to_random_restarts(monkeypatch):
    """A fixed-fO2 solve that raises inside the search leads to the random restarts, which converge here."""
    target = _targets(1.0)
    calls = {'n': 0}

    def failing(*args, **kwargs):
        calls['n'] += 1
        raise RuntimeError('fixed-fO2 solve failed')

    monkeypatch.setattr(calsolve, 'equilibrium_atmosphere', failing)
    out = equilibrium_atmosphere_authoritative_O(
        dict(target), _ddict(T=3000.0, Phi=1.0), fO2_hint=2.0, random_seed=42, **SOLVE_KW
    )
    assert calls['n'] == 8  # every start of the window, on both sides of the hint 2
    assert np.all(_tol_ratio(out, target) <= 1.0)


def test_root_next_to_failed_buffered_solves_converges(monkeypatch):
    """O budget 1e3 times the base at 3000 K, where every buffered solve above +8.75 fails.

    The root lies at +8.50. The step from +8 is clipped to the O2 ceiling at +9.95 and fails, and
    so does the first halving at +8.98. The solves at +8.49 and +8.73 succeed and bracket the root.
    The test imposes the failures, so they do not depend on the random draws of the solver.
    """
    target = _targets(1.0)
    target['O'] *= 1e3
    real, found = calsolve._warm_start_authoritative_O, []
    buffered, failed = calsolve.equilibrium_atmosphere, []

    def spy(*args, **kwargs):
        found.append(real(*args, **kwargs))
        return found[-1]

    def buffered_spy(hcns, ddict, **kwargs):
        if ddict['fO2_shift_IW'] > 8.75:
            failed.append(ddict['fO2_shift_IW'])
            raise RuntimeError('imposed failure')
        return buffered(hcns, ddict, **kwargs)

    monkeypatch.setattr(calsolve, '_warm_start_authoritative_O', spy)
    monkeypatch.setattr(calsolve, 'equilibrium_atmosphere', buffered_spy)
    out = _solve_or_fail(
        dict(target),
        _ddict(T=3000.0, Phi=1.0),
        fO2_hint=2.0,
        random_seed=42,
        **{**SOLVE_KW, 'nguess': 1},
    )
    assert len(found) == 1
    assert found[0][4] == pytest.approx(8.5016, abs=1e-3)
    assert failed == pytest.approx([9.95, 8.98], abs=0.01)  # the ceiling, then 1 halving
    assert out['fO2_shift_derived'] == pytest.approx(8.5016, abs=1e-3)
    assert np.all(_tol_ratio(out, target) <= 1.0)


def test_bad_guess_ceiling_raises_before_the_search(monkeypatch):
    """A p_guess_max below the guess floor is an input error: ValueError before any buffered solve."""
    calls = []

    def fake(*args, **kwargs):
        calls.append(args)
        raise RuntimeError('the buffered solve must not run')

    monkeypatch.setattr(calsolve, 'equilibrium_atmosphere', fake)
    with pytest.raises(ValueError, match='p_guess_max'):
        equilibrium_atmosphere_authoritative_O(
            _targets(1.0), _ddict(), fO2_hint=2.0, p_guess_max=1e-30, **SOLVE_KW
        )
    assert calls == []


def test_given_p_guess_skips_the_search(monkeypatch):
    """With p_guess the fixed-fO2 solve is not called."""
    target = _targets(1.0)
    seed = equilibrium_atmosphere_authoritative_O(
        dict(target), _ddict(T=3000.0, Phi=1.0), fO2_hint=2.0, random_seed=42, **SOLVE_KW
    )
    p_guess = {s: seed[s + '_bar'] for s in ('H2O', 'CO2', 'N2', 'S2')}
    p_guess['fO2_shift_IW'] = seed['fO2_shift_derived']

    def forbidden(*args, **kwargs):
        raise AssertionError('fixed-fO2 solve called with p_guess given')

    monkeypatch.setattr(calsolve, 'equilibrium_atmosphere', forbidden)
    out = equilibrium_atmosphere_authoritative_O(
        dict(target),
        _ddict(T=3000.0, Phi=1.0),
        fO2_hint=2.0,
        p_guess=p_guess,
        random_seed=42,
        **SOLVE_KW,
    )
    assert out['fO2_shift_derived'] == pytest.approx(seed['fO2_shift_derived'], abs=1e-6)
    assert np.all(_tol_ratio(out, target) <= 1.0)


def test_seeded_cold_start_is_reproducible():
    """Two cold starts with the same seed give bitwise equal pressures and offset, even after other draws."""
    target = _targets(0.1)
    a = equilibrium_atmosphere_authoritative_O(
        dict(target), _ddict(), fO2_hint=2.0, random_seed=7, **SOLVE_KW
    )
    np.random.seed(123)
    np.random.uniform(size=17)
    b = equilibrium_atmosphere_authoritative_O(
        dict(target), _ddict(), fO2_hint=2.0, random_seed=7, **SOLVE_KW
    )
    assert a['fO2_shift_derived'] == b['fO2_shift_derived']
    assert all(a[s + '_bar'] == b[s + '_bar'] for s in ('H2O', 'CO2', 'N2', 'S2', 'SO2'))


@pytest.mark.usefixtures('random_starts')
def test_solves_without_generator_call_the_draw_as_before(monkeypatch):
    """Without a seed, the buffered and the authoritative-O cold start call get_initial_pressures with 3 arguments.

    Code outside this package replaces the draw with a function of that signature to seed it.
    The replacement stops the solve at its first call, so a TypeError would surface instead.
    """

    class _Drawn(Exception):
        pass

    seen = []

    def old_signature(target_d, p_guess_max=calsolve.P_GUESS_MAX_BAR, n_extra=0):
        seen.append((p_guess_max, n_extra))
        raise _Drawn

    monkeypatch.setattr(calsolve, 'get_initial_pressures', old_signature)
    target = _targets(0.1)
    with pytest.raises(Exception) as buffered:
        equilibrium_atmosphere(
            {el: target[el] for el in 'HCNS'}, _ddict(T=3000.0, Phi=1.0), **SOLVE_KW
        )
    assert buffered.type is _Drawn, buffered.value
    assert seen == [(calsolve.P_GUESS_MAX_BAR, 0)]
    with pytest.raises(Exception) as authoritative:
        equilibrium_atmosphere_authoritative_O(
            dict(target), _ddict(T=3000.0, Phi=1.0), fO2_hint=2.0, **SOLVE_KW
        )
    assert authoritative.type is _Drawn, authoritative.value
    assert seen == [(calsolve.P_GUESS_MAX_BAR, 0)] * 2


@pytest.mark.usefixtures('random_starts')
def test_metal_solve_passes_the_generator_to_the_draw(monkeypatch):
    """A buffered solve with a metal reservoir hands the caller's generator to its first draw."""

    class _Drawn(Exception):
        pass

    seen = []

    def spy(*args, **kwargs):
        seen.append(kwargs.get('rng'))
        raise _Drawn

    monkeypatch.setattr(calsolve, 'get_initial_pressures', spy)
    target = _targets(1.0)
    rng = np.random.default_rng(3)
    with pytest.raises(_Drawn):
        equilibrium_atmosphere(
            {el: target[el] for el in 'HCNS'},
            {**_ddict(T=2500.0, Phi=1.0), **_metal(30.0, 1.9e24)},
            rng=rng,
            **SOLVE_KW,
        )
    assert len(seen) == 1
    assert seen[0] is rng


@pytest.mark.physics_invariant
def test_guess_without_offset_at_oxidised_root_converges(monkeypatch):
    """A guess with the 4 root pressures and no offset (as PROTEUS passes after its first step) converges.

    The hint (+2) is 7.5 dex below the root, so the first attempt fails; the search then gives the
    second attempt, which converges to the same root.
    """
    target = _targets(0.1)
    seed = equilibrium_atmosphere_authoritative_O(
        dict(target), _ddict(), fO2_hint=2.0, random_seed=42, **SOLVE_KW
    )
    p_guess = {s: seed[s + '_bar'] for s in ('H2O', 'CO2', 'N2', 'S2')}
    real, searches = calsolve._warm_start_authoritative_O, []
    monkeypatch.setattr(
        calsolve, '_warm_start_authoritative_O', lambda *a: searches.append(a) or real(*a)
    )
    out = _solve_or_fail(
        dict(target),
        _ddict(),
        fO2_hint=2.0,
        p_guess=p_guess,
        random_seed=42,
        **{**SOLVE_KW, 'nguess': 2},
    )
    assert np.all(_tol_ratio(out, target) <= 1.0)
    assert len(searches) == 1  # the first attempt from the guess failed
    assert out['fO2_shift_derived'] == pytest.approx(
        seed['fO2_shift_derived'], abs=seed['fO2_shift_uncertainty']
    )


def test_search_start_goes_to_fsolve_with_opt_solver(monkeypatch):
    """opt_solver=True (the default) alternates fsolve and trust-constr for random draws; the
    attempt from the search start uses fsolve, so trust-constr never starts there, and the
    result is the root of the cold start within its bound."""
    target = _targets(0.1)
    seed = equilibrium_atmosphere_authoritative_O(
        dict(target), _ddict(), fO2_hint=2.0, random_seed=42, **SOLVE_KW
    )
    real, starts = calsolve._warm_start_authoritative_O, []
    monkeypatch.setattr(
        calsolve,
        '_warm_start_authoritative_O',
        lambda *a: starts.append(real(*a)) or starts[-1],
    )
    real_min, tc = calsolve.opt.minimize, []

    def spy(fun, x0, *args, **kwargs):
        if fun is calsolve.obj_authoritative_O:
            tc.append(tuple(np.asarray(x0, dtype=float)))
        return real_min(fun, x0, *args, **kwargs)

    monkeypatch.setattr(calsolve.opt, 'minimize', spy)
    out = _solve_or_fail(
        dict(target),
        _ddict(),
        fO2_hint=2.0,
        p_guess={s: 1.0 for s in ('H2O', 'CO2', 'N2', 'S2')},
        random_seed=42,
        **{**SOLVE_KW, 'opt_solver': True, 'nguess': 3},
    )
    assert len(starts) == 1
    assert tuple(np.asarray(starts[0], dtype=float)) not in tc
    assert out['fO2_shift_derived'] == pytest.approx(
        seed['fO2_shift_derived'], abs=seed['fO2_shift_uncertainty']
    )


def test_raising_residual_at_the_search_start_is_a_failed_attempt(monkeypatch):
    """A residual that raises at the search start rejects that start like a failed attempt:
    the solve ends with its own RuntimeError, not with the error of the residual."""
    monkeypatch.setattr(
        calsolve, '_warm_start_authoritative_O', lambda *a: (1.0, 1.0, 1.0, 1.0, 2.0)
    )

    def broken(*args, **kwargs):
        raise ZeroDivisionError('residual at a degenerate state')

    monkeypatch.setattr(calsolve, 'func_authoritative_O', broken)
    try:
        equilibrium_atmosphere_authoritative_O(
            dict(_targets(0.1)),
            _ddict(),
            fO2_hint=2.0,
            random_seed=42,
            **{**SOLVE_KW, 'nguess': 2},
        )
        err = None
    except Exception as exc:
        err = exc
    assert isinstance(err, RuntimeError), repr(err)
    assert 'Could not find solution' in str(err)
    assert 'authoritative-O mode' in str(err)


@pytest.mark.parametrize('site', ['solver', 'residual-gate', 'clipped-root'])
def test_overflow_in_an_attempt_is_a_failed_attempt(monkeypatch, site):
    """An OverflowError of the residual inside the solver, at the residual gate or at the
    clipped root rejects that attempt: the solve ends with its own RuntimeError."""
    monkeypatch.setattr(
        calsolve, '_warm_start_authoritative_O', lambda *a: (1.0, 1.0, 1.0, 1.0, 2.0)
    )
    root = np.array([-1.0, 1.0, 1.0, 1.0, 2.0] if site == 'clipped-root' else [1.0] * 5)

    def residual(x, *args, **kwargs):
        if site == 'clipped-root' and np.any(np.asarray(x)[:4] < 0.0):
            return np.zeros(len(x))
        raise OverflowError('residual overflows')

    monkeypatch.setattr(calsolve, 'func_authoritative_O', residual)
    solve, attempts = calsolve.opt.fsolve, []
    if site != 'solver':
        solve = lambda *a, **k: (root.copy(), {}, 1, '')  # noqa: E731
    monkeypatch.setattr(
        calsolve.opt, 'fsolve', lambda *a, **k: attempts.append(1) or solve(*a, **k)
    )
    try:
        equilibrium_atmosphere_authoritative_O(
            dict(_targets(0.1)),
            _ddict(),
            fO2_hint=2.0,
            random_seed=42,
            **{**SOLVE_KW, 'nguess': 2},
        )
        err = None
    except Exception as exc:
        err = exc
    assert isinstance(err, RuntimeError), repr(err)
    assert 'Could not find solution' in str(err)
    assert 'authoritative-O mode' in str(err)
    assert len(attempts) == 2


def test_overflow_in_the_search_falls_back_to_random_draws(monkeypatch, caplog):
    """An OverflowError of the search is logged like the other numerical errors, and the
    random draws converge."""

    def overflow(*args):
        raise OverflowError('secant point overflows')

    monkeypatch.setattr(calsolve, '_warm_start_authoritative_O', overflow)
    target = _targets(1.0)
    with caplog.at_level(logging.WARNING, logger='fwl.calliope'):
        out = _solve_or_fail(
            dict(target), _ddict(T=3000.0, Phi=1.0), fO2_hint=2.0, random_seed=42, **SOLVE_KW
        )
    assert 'fO2 search for a consistent start failed' in caplog.text
    assert np.all(_tol_ratio(out, target) <= 1.0)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('zero', ['N', 'S'])
def test_cold_start_with_a_zero_budget_converges(monkeypatch, zero):
    """A zero N or S budget, a normal PROTEUS case, on the default path (the search first):
    the solve closes every element, and the conditioning and its bound are finite."""
    target = _targets(1.0)
    if zero == 'S':  # the stoichiometric O of the S, as SO2, goes with it
        target['O'] -= 2.0 * target['S'] / float(molar_mass['S']) * float(molar_mass['O'])
    target[zero] = 0.0
    real, searches = calsolve._warm_start_authoritative_O, []
    monkeypatch.setattr(
        calsolve, '_warm_start_authoritative_O', lambda *a: searches.append(a) or real(*a)
    )
    out = _solve_or_fail(
        dict(target), _ddict(T=2000.0, Phi=1.0), fO2_hint=2.0, random_seed=42, **SOLVE_KW
    )
    assert len(searches) == 1
    assert np.all(_tol_ratio(out, target) <= 1.0)
    assert np.isfinite(out['dlnO_dlog10fO2']) and out['dlnO_dlog10fO2'] > 0.0
    assert np.isfinite(out['fO2_shift_uncertainty']) and out['fO2_shift_uncertainty'] > 0.0


def test_search_uses_fsolve_only_with_opt_solver(monkeypatch):
    """With opt_solver=True for the caller, the buffered solves of the search use fsolve only:
    trust-constr there costs about 1 min per cold start. The spy stops at the first call."""
    real_min = calsolve.opt.minimize

    def spy(fun, *args, **kwargs):
        if fun is calsolve.obj:
            raise AssertionError('trust-constr in a buffered solve of the search')
        return real_min(fun, *args, **kwargs)

    real_fsolve, buffered = calsolve.opt.fsolve, []

    def fsolve_spy(func, *args, **kwargs):
        buffered.append(func is calsolve.func)
        return real_fsolve(func, *args, **kwargs)

    monkeypatch.setattr(calsolve.opt, 'minimize', spy)
    monkeypatch.setattr(calsolve.opt, 'fsolve', fsolve_spy)
    target = _targets(0.1)
    out = _solve_or_fail(
        dict(target), _ddict(), fO2_hint=2.0, random_seed=42, **{**SOLVE_KW, 'opt_solver': True}
    )
    assert any(buffered)  # the search ran its buffered solves, so the spy saw them
    assert np.all(_tol_ratio(out, target) <= 1.0)


@pytest.mark.parametrize('opt_solver', [True, False])
def test_restarts_from_draws_alternate_solvers_with_opt_solver(monkeypatch, opt_solver):
    """With no search start, restarts from random draws alternate fsolve and trust-constr
    under opt_solver=True and keep fsolve otherwise."""
    used = []

    def no_start(*args):
        raise RuntimeError('no start')

    def fsolve(func, x0, **kwargs):
        used.append('fsolve')
        return np.asarray(x0, float), {}, 5, 'mock'

    def minimize(fun, x0, **kwargs):
        used.append(kwargs['method'])
        return type('R', (), {'success': False, 'x': np.asarray(x0, float)})()

    monkeypatch.setattr(calsolve, '_warm_start_authoritative_O', no_start)
    monkeypatch.setattr(calsolve.opt, 'fsolve', fsolve)
    monkeypatch.setattr(calsolve.opt, 'minimize', minimize)
    kw = {**SOLVE_KW, 'nguess': 4, 'opt_solver': opt_solver}
    with pytest.raises(RuntimeError, match='Could not find solution'):
        equilibrium_atmosphere_authoritative_O(
            dict(_targets(0.1)), _ddict(), fO2_hint=2.0, random_seed=42, **kw
        )
    assert used == (['fsolve', 'trust-constr'] * 2 if opt_solver else ['fsolve'] * 4)


@pytest.mark.physics_invariant
def test_search_start_within_rtol_lies_within_its_bound(monkeypatch):
    """High inventory, 1500 K, Phi 1, where O changes by 1.6e-5 per dex: a search start 0.1 dex
    below the root holds O to 1.5e-6, inside rtol. When fsolve fails from it, the start is the
    result, and its bound covers the offset to the root."""
    target, d = _targets(10.0), _ddict(Phi=1.0)
    root = _solve_or_fail(dict(target), d, fO2_hint=2.0, random_seed=42, **SOLVE_KW)
    assert root['dlnO_dlog10fO2'] == pytest.approx(1.64e-5, rel=1e-2)
    offset = root['fO2_shift_derived'] - 0.1
    kw = {k: v for k, v in SOLVE_KW.items() if k != 'nguess'}
    hcns = {el: target[el] for el in 'HCNS'}
    fixed = equilibrium_atmosphere(
        hcns, {**d, 'fO2_shift_IW': offset}, rng=np.random.default_rng(42), **kw
    )
    assert 1e-6 < abs(np.log(fixed['O_kg_total'] / target['O'])) < 1e-5
    loose = tuple(fixed[s + '_bar'] for s in ('H2O', 'CO2', 'N2', 'S2')) + (offset,)
    monkeypatch.setattr(calsolve, '_warm_start_authoritative_O', lambda *a: loose)
    monkeypatch.setattr(
        calsolve.opt, 'fsolve', lambda func, x0, **k: (np.asarray(x0, float), {}, 5, 'mock')
    )
    out = _solve_or_fail(
        dict(target), d, fO2_hint=2.0, random_seed=42, **{**SOLVE_KW, 'nguess': 1}
    )
    assert out['fO2_shift_derived'] == offset  # the start itself
    assert abs(offset - root['fO2_shift_derived']) <= out['fO2_shift_uncertainty']


def test_guess_failing_on_the_last_attempt_runs_no_search(monkeypatch):
    """With nguess 1 a guess that fails raises at once; the search is not run for an attempt that never comes."""
    target = _targets(0.1)
    seed = equilibrium_atmosphere_authoritative_O(
        dict(target), _ddict(), fO2_hint=2.0, random_seed=42, **SOLVE_KW
    )
    searches = []
    monkeypatch.setattr(
        calsolve, '_warm_start_authoritative_O', lambda *a: searches.append(a) or None
    )
    with pytest.raises(RuntimeError, match='authoritative-O'):
        equilibrium_atmosphere_authoritative_O(
            dict(target),
            _ddict(),
            fO2_hint=2.0,
            p_guess={s: seed[s + '_bar'] for s in ('H2O', 'CO2', 'N2', 'S2')},
            random_seed=42,
            **{**SOLVE_KW, 'nguess': 1},
        )
    assert searches == []


@pytest.mark.parametrize(
    'result',
    [FloatingPointError, OverflowError, (0.0, 1.0), (1e-3, float('nan'))],
    ids=['error', 'overflow', 'zero-S', 'nan-sum'],
)
def test_failed_conditioning_keeps_the_root(monkeypatch, result):
    """A numerical error, S = 0 or a NaN sum keeps the converged root and gives an infinite bound."""

    def broken(*args, **kwargs):
        if isinstance(result, type):
            raise result('numerical failure in a perturbed residual')
        return result

    monkeypatch.setattr(calsolve, '_o_budget_conditioning', broken)
    target = _targets(1.0)
    out = _solve_or_fail(
        dict(target), _ddict(T=3000.0, Phi=1.0), fO2_hint=2.0, random_seed=42, **SOLVE_KW
    )
    assert np.all(_tol_ratio(out, target) <= 1.0)
    assert np.isnan(out['dlnO_dlog10fO2']) == isinstance(result, type)
    assert out['fO2_shift_uncertainty'] == float('inf')


def test_zero_O_budget_raises_without_warnings():
    """No O next to H and C, and none from the silicate, raises at the lowest offset.

    No RuntimeWarning reaches the caller (default).
    """
    target = _targets(1.0)
    target['O'] = 0.0
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        with pytest.raises(RuntimeError, match='O budget of 0 kg .* nearest at IW-12'):
            equilibrium_atmosphere_authoritative_O(
                target,
                {**_ddict(T=3000.0, Phi=1.0), 'melt_oxygen': 'none'},
                fO2_hint=2.0,
                random_seed=42,
                **{**SOLVE_KW, 'nguess': 2},
            )
    assert [str(w.message) for w in caught if issubclass(w.category, RuntimeWarning)] == []
    assert target['O'] == 0.0


@pytest.mark.physics_invariant
def test_offset_bound_matches_budget_perturbations():
    """fO2_shift_uncertainty is the offset change that all 5 budget tolerances allow.

    Low inventory, 2000 K, Phi 1, rtol 1e-10. Each budget is raised by 1e-5 in turn; the sum
    of |offset shift| per unit relative change, times rtol, is the bound. The O shift alone
    matches 1 / dlnO_dlog10fO2, and at this O-bound root the other budgets double it.
    """
    target = _targets(0.1)
    d = _ddict(T=2000.0, Phi=1.0)
    kw = {**SOLVE_KW, 'rtol': 1e-10, 'atol': 1.0}
    base = equilibrium_atmosphere_authoritative_O(
        dict(target), d, fO2_hint=2.0, random_seed=42, **kw
    )
    shift = {}
    for el in 'HCNSO':
        t = {**target, el: target[el] * (1.0 + 1e-5)}
        out = equilibrium_atmosphere_authoritative_O(t, d, fO2_hint=2.0, random_seed=42, **kw)
        shift[el] = (out['fO2_shift_derived'] - base['fO2_shift_derived']) / 1e-5
    total = sum(abs(v) for v in shift.values())
    assert base['fO2_shift_uncertainty'] == pytest.approx(1e-10 * total, rel=2e-2)
    assert shift['O'] == pytest.approx(1.0 / base['dlnO_dlog10fO2'], rel=1e-2)
    assert total / abs(shift['O']) == pytest.approx(2.0, abs=0.1)
