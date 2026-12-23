"""Solver-loop branch tests for ``equilibrium_atmosphere_authoritative_O``.

The authoritative-O entry point wraps a Monte-Carlo restart loop around
fsolve / trust-constr. Between the raw solver call and accepting a root
it applies three guards that the happy-path smoke tests never trip:

- a per-element residual gate (a converged-looking root whose mass
  residual exceeds tolerance is rejected),
- a physical-box gate (a root with a derived fO2_shift outside
  [-12, +12] or a partial pressure above the 1e7 bar ceiling is rejected,
  because the production unbounded fsolve does not enforce ``bounds``),
- a sign check (a root with a negative partial pressure is judged and
  reported with its pressures clipped at 0, and rejected when that state
  fails the per-element gate),
- an exception firewall (a solver call or residual evaluation that
  raises is treated as a failed attempt, not a crash).

These tests drive each guard by replacing ``opt.fsolve`` and the residual
function ``func_authoritative_O`` so the controlled root reaches the
guard deterministically, in milliseconds, without depending on whether
the real solver happens to find that corner. The accept path then runs
the real chemistry (``_get_partial_pressures`` etc.) on the controlled
root, so the output assertions exercise real physics, not the stub.

Marked ``unit``: every test stubs the iterative solver, so each runs in
well under 100 ms.
"""

from __future__ import annotations

import logging

import numpy as np
import pytest

from calliope import solve as calsolve
from calliope.constants import volatile_species
from calliope.solve import (
    equilibrium_atmosphere_authoritative_O,
    get_initial_pressures_with_fO2,
)

# The module logger is 'fwl.calliope.solve'; raise it to DEBUG so the
# rejection-branch debug lines reach caplog.
_SOLVE_LOGGER = 'fwl.calliope.solve'
logging.getLogger(_SOLVE_LOGGER).setLevel(logging.DEBUG)

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


def _ddict(T: float = 1800.0, Phi: float = 1.0) -> dict:
    """Realistic ddict with every volatile species included."""
    d = {
        'M_mantle': 4.03e24,
        'gravity': 9.81,
        'radius': 6.371e6,
        'Phi_global': Phi,
        'T_magma': T,
        'fO2_shift_IW': 0.0,  # ignored under authoritative-O mode
    }
    for sp in volatile_species:
        d[f'{sp}_included'] = 1
        d[f'{sp}_initial_bar'] = 0.0
    return d


def _target() -> dict:
    """Earth-like element budget [kg] with all five elements."""
    return {'H': 1.5e20, 'C': 1.5e19, 'N': 8.0e18, 'S': 8.0e20, 'O': 2.0e21}


def _without_search(monkeypatch):
    """Let the fO2 search find no start, so the root of the stubbed solver is the only candidate."""

    def no_start(*args, **kwargs):
        raise RuntimeError('stub: no start')

    monkeypatch.setattr(calsolve, '_warm_start_authoritative_O', no_start)


def _stub_solver(monkeypatch, sol, residual):
    """Force the iterative solver to return ``sol`` with ``residual``.

    Patches the module objects directly (not via dotted-string targets):
    ``opt`` is an aliased ``scipy.optimize`` module, so a string target
    like ``'calliope.solve.opt.fsolve'`` fails to resolve and silently
    leaves the real solver running. ``func_authoritative_O`` is replaced
    so the residual gate sees a controlled value.

    Parameters
    ----------
    sol : sequence of 5 floats
        The (H2O, CO2, N2, S2, fO2_shift) root fsolve will report.
    residual : sequence of 5 floats
        The residual the gate will evaluate at ``sol``.
    """

    def _fake_fsolve(*args, **kwargs):
        # Real signature returns (x, infodict, ier, mesg); ier == 1 is
        # nominal convergence.
        return np.asarray(sol, dtype=float), {}, 1, 'stub converged'

    monkeypatch.setattr(calsolve.opt, 'fsolve', _fake_fsolve)
    monkeypatch.setattr(
        calsolve, 'func_authoritative_O', lambda *a, **k: np.asarray(residual, dtype=float)
    )
    _without_search(monkeypatch)


# ---------------------------------------------------------------------------
# Cold-start helper: default-RNG branch
# ---------------------------------------------------------------------------


def test_get_initial_pressures_with_fO2_default_rng():
    """``rng=None`` falls back to the global ``np.random`` state and
    returns a five-vector whose fO2 slot is the unredrawn hint.

    Exercises the ``rng is None`` default-RNG branch. With
    ``restart=False`` the fO2 seed must be the hint verbatim (the
    redraw only happens on restart), which discriminates this path from
    the restart path that draws fO2 from Uniform(-6, +8).
    """
    np.random.seed(42)  # determinism for the global-state branch
    hint = 3.5
    x0 = get_initial_pressures_with_fO2(_target(), hint, restart=False, rng=None)

    assert len(x0) == 5, f'expected 5-vector (4 pressures + fO2), got {len(x0)}'
    pressures = x0[:4]
    assert all(np.isfinite(p) for p in pressures), 'cold-start pressures must be finite'
    # 10 ** Uniform(-12, 5) lands strictly inside (1e-12, 1e5) bar.
    assert all(1e-13 < p < 1e6 for p in pressures), (
        f'pressures out of cold-start range: {pressures}'
    )

    # Discrimination guard: restart=False must pass the hint through
    # untouched. A restart draw would generically miss 3.5 exactly.
    assert x0[4] == pytest.approx(hint), (
        'restart=False must seed fO2 from the hint, not a redraw'
    )


def test_get_initial_pressures_with_fO2_respects_custom_p_guess_max():
    """The optional ``p_guess_max`` widens the cold-start pressure draw without
    touching the solver box, so a high-pressure (e.g. sub-Neptune) case can be
    seeded above the default ~100 kbar maximum.

    Draws many seeded samples at a raised ``p_guess_max`` and asserts the draw range
    actually extends past the default ``P_GUESS_MAX_BAR``, while the
    default-``p_guess_max`` draw never does. The two-sided comparison discriminates a
    working argument from a no-op that ignores ``p_guess_max``.
    """
    from calliope.solve import P_GUESS_MAX_BAR

    raised = 1.0e8  # well above the default P_GUESS_MAX_BAR (1e5)
    rng_hi = np.random.default_rng(0)
    hi = [
        p
        for _ in range(200)
        for p in get_initial_pressures_with_fO2(
            _target(), 0.0, restart=True, rng=rng_hi, p_guess_max=raised
        )[:4]
    ]
    # Every draw stays inside [floor, raised ceiling].
    assert all(1e-13 < p <= raised * (1 + 1e-9) for p in hi), (
        'draw escaped [floor, p_guess_max]'
    )
    # The raised ceiling is actually exercised: some draw lands above the default.
    assert max(hi) > P_GUESS_MAX_BAR, 'p_guess_max did not widen the draw range'

    rng_def = np.random.default_rng(0)
    deflt = [
        p
        for _ in range(200)
        for p in get_initial_pressures_with_fO2(_target(), 0.0, restart=True, rng=rng_def)[:4]
    ]
    # Discrimination: the default draw never exceeds the default ceiling.
    assert max(deflt) <= P_GUESS_MAX_BAR * (1 + 1e-9), 'default draw exceeded P_GUESS_MAX_BAR'


@pytest.mark.usefixtures('random_starts')
def test_equilibrium_atmosphere_forwards_p_guess_max_to_cold_start(monkeypatch):
    """The forward (fixed-fO2) public entry forwards its ``p_guess_max`` to the
    Monte-Carlo cold-start draw, so a caller-supplied widened range (e.g. from
    PROTEUS for a sub-Neptune) reaches the guess. A spy captures the value the
    entry passes down and short-circuits before the solve; the default call
    forwards the module default, discriminating a working forward from a
    hard-coded one."""

    class _Stop(Exception):
        pass

    captured = {}

    def spy(target_d, p_guess_max=calsolve.P_GUESS_MAX_BAR, n_extra=0, rng=None):
        captured['p_guess_max'] = p_guess_max
        raise _Stop

    monkeypatch.setattr(calsolve, 'get_initial_pressures', spy)

    with pytest.raises(_Stop):
        calsolve.equilibrium_atmosphere(
            _target(), _ddict(), p_guess=None, nguess=1, print_result=False, p_guess_max=9.9e7
        )
    assert captured['p_guess_max'] == pytest.approx(9.9e7)
    assert (
        captured['p_guess_max'] != calsolve.P_GUESS_MAX_BAR
    )  # discrimination: not the default

    captured.clear()
    with pytest.raises(_Stop):
        calsolve.equilibrium_atmosphere(
            _target(), _ddict(), p_guess=None, nguess=1, print_result=False
        )
    assert captured['p_guess_max'] == pytest.approx(
        calsolve.P_GUESS_MAX_BAR
    )  # default forwarded


def test_authoritative_O_forwards_p_guess_max_to_cold_start(monkeypatch):
    """The authoritative-O public entry (the path PROTEUS uses for
    ``fO2_source='from_O_budget'``) forwards its ``p_guess_max`` to the cold-start
    helper. A delegating spy records the forwarded value while the stubbed
    solver converges, so the call completes; the default call forwards the
    module default."""
    captured = {}
    real = calsolve.get_initial_pressures_with_fO2

    def spy(*args, **kwargs):
        captured['p_guess_max'] = kwargs.get('p_guess_max')
        return real(*args, **kwargs)

    monkeypatch.setattr(calsolve, 'get_initial_pressures_with_fO2', spy)
    _stub_solver(monkeypatch, [10.0, 5.0, 1.0, 0.5, 1.5], residual=np.zeros(5))

    calsolve.equilibrium_atmosphere_authoritative_O(
        _target(),
        _ddict(),
        fO2_hint=4.0,
        opt_solver=False,
        nguess=1,
        print_result=False,
        p_guess_max=9.9e7,
    )
    assert captured['p_guess_max'] == pytest.approx(9.9e7)
    assert (
        captured['p_guess_max'] != calsolve.P_GUESS_MAX_BAR
    )  # discrimination: not the default

    captured.clear()
    calsolve.equilibrium_atmosphere_authoritative_O(
        _target(), _ddict(), fO2_hint=4.0, opt_solver=False, nguess=1, print_result=False
    )
    assert captured['p_guess_max'] == pytest.approx(
        calsolve.P_GUESS_MAX_BAR
    )  # default forwarded


@pytest.mark.parametrize('bad', [0.0, -1.0, float('inf'), float('nan'), 1.0e-15])
def test_get_initial_pressures_rejects_invalid_ceiling(bad):
    """An out-of-range cold-start ceiling fails loudly instead of silently
    degenerating the draw. A ceiling below P_GUESS_MIN_BAR would invert the
    log-uniform range (which np.random.uniform does not reject), and a
    non-finite ceiling would feed inf/nan into the draw; both must raise."""
    with pytest.raises(ValueError, match='p_guess_max'):
        get_initial_pressures_with_fO2(_target(), 0.0, p_guess_max=bad)
    # The forward helper guards identically.
    from calliope.solve import get_initial_pressures

    with pytest.raises(ValueError, match='p_guess_max'):
        get_initial_pressures(_target(), p_guess_max=bad)


@pytest.mark.usefixtures('random_starts')
def test_equilibrium_atmosphere_forwards_p_guess_max_on_restart(monkeypatch):
    """The restart redraw, not only the initial cold start, forwards
    p_guess_max. fsolve is stubbed to never converge so the loop reaches the
    restart draw on every iteration; the spy asserts every draw (initial plus
    each restart) received the forwarded value, killing a regression that drops
    p_guess_max only on the restart path."""
    calls = []
    real = calsolve.get_initial_pressures

    def spy(*args, **kwargs):
        calls.append(kwargs.get('p_guess_max'))
        return real(*args, **kwargs)

    monkeypatch.setattr(calsolve, 'get_initial_pressures', spy)
    # ier != 1 => fsolve reports non-convergence => the loop redraws every pass.
    monkeypatch.setattr(
        calsolve.opt,
        'fsolve',
        lambda *a, **k: (np.array([10.0, 5.0, 1.0, 0.5]), {}, 0, 'stub: not converged'),
    )

    with pytest.raises(RuntimeError):
        calsolve.equilibrium_atmosphere(
            _target(),
            _ddict(),
            p_guess=None,
            nguess=3,
            opt_solver=False,
            print_result=False,
            p_guess_max=9.9e6,
        )
    assert len(calls) >= 2, 'restart redraw was never reached'
    assert all(c == pytest.approx(9.9e6) for c in calls), (
        'a cold-start draw did not receive the forwarded p_guess_max'
    )


def test_authoritative_O_forwards_p_guess_max_on_restart(monkeypatch):
    """Mirror of the forward-path restart test for the authoritative-O entry:
    the residual gate rejects every stubbed root, so the loop redraws each pass,
    and every draw must carry the forwarded p_guess_max."""
    calls = []
    real = calsolve.get_initial_pressures_with_fO2

    def spy(*args, **kwargs):
        calls.append(kwargs.get('p_guess_max'))
        return real(*args, **kwargs)

    monkeypatch.setattr(calsolve, 'get_initial_pressures_with_fO2', spy)
    # Converged-looking root but a residual far above tolerance => rejected =>
    # the loop redraws on every pass and finally raises RuntimeError.
    _stub_solver(monkeypatch, [10.0, 5.0, 1.0, 0.5, 1.5], residual=np.full(5, 1.0e30))

    with pytest.raises(RuntimeError):
        calsolve.equilibrium_atmosphere_authoritative_O(
            _target(),
            _ddict(),
            fO2_hint=4.0,
            opt_solver=False,
            nguess=3,
            print_result=False,
            p_guess_max=9.9e6,
        )
    assert len(calls) >= 2, 'restart redraw was never reached'
    assert all(c == pytest.approx(9.9e6) for c in calls), (
        'a cold-start draw did not receive the forwarded p_guess_max'
    )


# ---------------------------------------------------------------------------
# Accept path
# ---------------------------------------------------------------------------


def test_accept_path_returns_derived_fo2_and_real_chemistry(monkeypatch, caplog):
    """A converged, in-box, zero-residual root is accepted and the
    derived fO2 plus real outgassed pressures flow to the output.

    Forces fsolve to return a physical root and the residual function to
    report zero residual (so the residual + box gates pass), then lets
    the real chemistry build the output dict. The derived fO2 must equal
    the root's fifth component, NOT the hint, which is the whole point of
    authoritative-O mode.
    """
    sol = [10.0, 5.0, 1.0, 0.5, 1.5]  # H2O, CO2, N2, S2 [bar]; fO2_shift = 1.5
    _stub_solver(monkeypatch, sol, residual=np.zeros(5))

    caplog.set_level(logging.INFO, logger=_SOLVE_LOGGER)
    out = equilibrium_atmosphere_authoritative_O(
        _target(),
        _ddict(),
        fO2_hint=4.0,
        opt_solver=False,
        nguess=1,
        print_result=True,
    )

    # Derived fO2 is the solver output, not the hint.
    assert out['fO2_shift_derived'] == pytest.approx(1.5)
    # Discrimination guard: a buggy implementation that echoed the hint
    # would return 4.0; the gap is 2.5, far outside any rounding. (This
    # is also the symptom of the fsolve stub failing to apply.)
    assert abs(out['fO2_shift_derived'] - 4.0) > 1.0

    # The accepted primary pressures flow through the real chemistry into
    # the output unchanged (H2O is a primary, so p_d['H2O'] == sol[0]).
    assert out['H2O_bar'] == pytest.approx(10.0, rel=1e-9)
    # P_surf sums every species' partial pressure, so it is at least the
    # single H2O contribution and strictly positive.
    assert out['P_surf'] >= out['H2O_bar'] > 0.0

    # The fifth residual (O mass balance) is reported alongside the four
    # legacy ones.
    assert 'O_res' in out and np.isfinite(out['O_res'])
    # print_result=True logs the solve header and the derived-fO2 line.
    assert 'authoritative-O mode' in caplog.text
    assert 'Derived fO2_shift' in caplog.text


def test_p_guess_tiny_pressure_collapses_upper_bound(monkeypatch):
    """A sub-1e-10 bar entry in ``p_guess`` collapses that slot's upper
    bound to 1.0 before the solve, matching the legacy degenerate-slot
    guard.

    Exercises the ``p_guess`` ub-collapse loop. The accept path then
    confirms the run still completes and returns the controlled root, so
    the collapse does not corrupt an otherwise-valid solve.
    """
    sol = [1e-12, 5.0, 1.0, 0.5, 2.0]
    _stub_solver(monkeypatch, sol, residual=np.zeros(5))

    p_guess = {'H2O': 1e-12, 'CO2': 5.0, 'N2': 1.0, 'S2': 0.5}
    out = equilibrium_atmosphere_authoritative_O(
        _target(),
        _ddict(),
        fO2_hint=2.0,
        p_guess=p_guess,
        opt_solver=False,
        nguess=1,
        print_result=False,
    )

    # The solve completes through the collapsed-bound path and returns
    # the controlled root's derived fO2.
    assert out['fO2_shift_derived'] == pytest.approx(2.0)
    # Discrimination guard: the collapse must not have rewritten the
    # derived value toward the 1.0 bound it imposes on the pressure slot.
    assert out['fO2_shift_derived'] != pytest.approx(1.0)


# ---------------------------------------------------------------------------
# Rejection gates: each must exhaust the restart budget and raise.
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ('offset', 'reason'),
    [(-12.01, 'fO2_shift -12.010 is outside'), (20.0, 'fO2_shift 20.000 is outside')],
)
def test_root_with_out_of_box_fo2_is_rejected(monkeypatch, caplog, offset, reason):
    """A converged root whose offset lies below IW-12, or whose O2 lies above
    1e7 bar, is refused: unbounded fsolve does not enforce the range.

    The refusal uses the single attempt, so the loop raises RuntimeError. The
    debug log says why an apparently converged solve was discarded.
    """
    sol = [1e-3, 1e-9, 1e-3, 0.0, offset]
    _stub_solver(monkeypatch, sol, residual=np.zeros(5))

    caplog.set_level(logging.DEBUG, logger=_SOLVE_LOGGER)
    with pytest.raises(RuntimeError, match='Could not find solution'):
        equilibrium_atmosphere_authoritative_O(
            _target(), _ddict(), fO2_hint=4.0, opt_solver=False, nguess=1, print_result=False
        )

    assert reason in caplog.text


def test_root_with_a_mass_carrying_negative_pressure_is_rejected(monkeypatch, caplog):
    """A converged root whose negative partial pressure carries mass is rejected.

    The stub residual closes at the raw root but leaves the whole H budget
    open once pH2O is clipped at zero, as for the low-H root with negative
    water. With one restart the loop then raises RuntimeError.
    """
    sol = [-1.0, 5.0, 1.0, 0.5, 2.0]  # H2O = -1 bar, in-box fO2
    _stub_solver(monkeypatch, sol, residual=np.zeros(5))
    monkeypatch.setattr(
        calsolve,
        'func_authoritative_O',
        lambda x, *a: np.array([0.0 if x[0] < 0.0 else _target()['H'], 0.0, 0.0, 0.0, 0.0]),
    )

    caplog.set_level(logging.DEBUG, logger=_SOLVE_LOGGER)
    with pytest.raises(RuntimeError, match='Could not find solution'):
        equilibrium_atmosphere_authoritative_O(
            _target(), _ddict(), fO2_hint=2.0, opt_solver=False, nguess=1, print_result=False
        )

    assert 'refused: |residual|' in caplog.text
    # Discrimination guard: the fO2 is in-box, so ONLY the negative-pressure
    # branch (not the out-of-box branch) can have rejected this root.
    assert -12.0 <= sol[4] <= 12.0 and min(sol[:4]) < 0.0


def test_root_with_an_inert_negative_pressure_is_accepted(monkeypatch):
    """A negative partial pressure that leaves the residual closed when
    clipped at zero (the primary of an absent element) is accepted on the
    first attempt, and its species is reported as zero."""
    sol = [1.0, 5.0, -3.0, 0.5, 2.0]  # N2 = -3 bar, inert
    _stub_solver(monkeypatch, sol, residual=np.zeros(5))

    r = equilibrium_atmosphere_authoritative_O(
        _target(), _ddict(), fO2_hint=2.0, opt_solver=False, nguess=1, print_result=False
    )
    np.testing.assert_array_equal(r['N2_bar'], 0.0)
    assert r['H2O_bar'] == pytest.approx(1.0, rel=1e-12)
    assert r['fO2_shift_derived'] == pytest.approx(2.0, rel=1e-12)


@pytest.mark.parametrize('failure', ['nan', 'raise'])
def test_root_whose_clipped_residual_cannot_be_judged_is_rejected(monkeypatch, failure):
    """A negative-pressure root whose clipped residual is NaN, or raises, is
    rejected as a failed attempt rather than accepted or crashing the loop."""
    sol = [1.0, 5.0, -3.0, 0.5, 2.0]  # N2 = -3 bar
    _stub_solver(monkeypatch, sol, residual=np.zeros(5))
    seen = []

    def _residual(x, *args):
        seen.append(np.array(x))
        if x[2] < 0.0:
            return np.zeros(5)
        if failure == 'raise':
            raise FloatingPointError('log10 of a zero pressure')
        return np.full(5, np.nan)

    monkeypatch.setattr(calsolve, 'func_authoritative_O', _residual)
    with pytest.raises(RuntimeError, match=r'pN2=-3\.000e\+00 bar'):
        equilibrium_atmosphere_authoritative_O(
            _target(), _ddict(), fO2_hint=2.0, opt_solver=False, nguess=1, print_result=False
        )
    # The clipped state was judged, with fO2_shift left as it was.
    np.testing.assert_array_equal(seen[-1][2], 0.0)
    assert seen[-1][4] == pytest.approx(2.0, rel=1e-12)


def test_accepted_root_is_reported_with_its_pressures_clipped(monkeypatch):
    """A root with a negative pH2O that closes the gate both raw and clipped is
    reported in its clipped form: no CH4 or H2S from the negative pH2."""
    sol = [-1.0, 5.0, 1.0, 0.5, 2.0]  # H2O = -1 bar
    _stub_solver(monkeypatch, sol, residual=np.zeros(5))

    r = equilibrium_atmosphere_authoritative_O(
        _target(), _ddict(), fO2_hint=2.0, opt_solver=False, nguess=1, print_result=False
    )
    np.testing.assert_array_equal([r['H2S_bar'], r['CH4_bar'], r['H2O_bar']], 0.0)
    assert r['CO2_bar'] == pytest.approx(5.0, rel=1e-12)
    # Discrimination guard: the raw root forms H2S from pH2**2.
    raw = calsolve._get_partial_pressures(
        {'H2O': -1.0, 'CO2': 5.0, 'N2': 1.0, 'S2': 0.5}, 2.0, _ddict()
    )
    assert raw['H2S'] > 1.0e-6
    assert raw['CH4'] > 1.0e-12


def test_clipped_noble_slot_is_judged_with_the_root(monkeypatch):
    """A negative He pressure is clipped with the CHNOS pressures, and a
    clipped state that leaves He unbalanced is rejected."""
    sol = [1.0, 5.0, 1.0, 0.5, 2.0, -3.0]  # He = -3 bar, after fO2_shift
    _stub_solver(monkeypatch, sol, residual=np.zeros(6))
    seen = []

    def _residual(x, *args):
        seen.append(np.array(x))
        return np.zeros(6) if x[5] < 0.0 else np.array([0.0] * 5 + [1.0e18])

    monkeypatch.setattr(calsolve, 'func_authoritative_O', _residual)
    p_guess = {'H2O': 1.0, 'CO2': 5.0, 'N2': 1.0, 'S2': 0.5, 'He': 2.0, 'fO2_shift_IW': 2.0}
    with pytest.raises(RuntimeError, match='Could not find solution'):
        equilibrium_atmosphere_authoritative_O(
            dict(_target(), He=1.0e17),
            dict(_ddict(), He_included=1),
            fO2_hint=2.0,
            p_guess=p_guess,
            opt_solver=False,
            nguess=1,
            print_result=False,
        )
    np.testing.assert_array_equal(seen[-1][5], 0.0)
    assert seen[-1][4] == pytest.approx(2.0, rel=1e-12)


@pytest.mark.parametrize(('factor', 'accepted'), [(0.5, True), (2.0, False)])
def test_clipped_root_closes_on_the_per_element_tolerance(monkeypatch, factor, accepted):
    """The clipped state of a root with a negative pressure must close each
    element on its own tolerance: half the N tolerance passes, twice fails."""
    n_res = factor * _target()['N'] * 1.0e-4
    _stub_solver(monkeypatch, [-1.0, 5.0, 1.0, 0.5, 2.0], residual=np.zeros(5))
    monkeypatch.setattr(
        calsolve,
        'func_authoritative_O',
        lambda x, *a: np.array([0.0, 0.0, 0.0 if x[0] < 0.0 else n_res, 0.0, 0.0]),
    )
    kw = dict(fO2_hint=2.0, rtol=1.0e-4, opt_solver=False, nguess=1, print_result=False)
    if accepted:
        r = equilibrium_atmosphere_authoritative_O(_target(), _ddict(), **kw)
        np.testing.assert_array_equal(r['H2O_bar'], 0.0)
        assert r['fO2_shift_derived'] == pytest.approx(2.0, rel=1e-12)
    else:
        with pytest.raises(RuntimeError, match='Could not find solution'):
            equilibrium_atmosphere_authoritative_O(_target(), _ddict(), **kw)
        assert n_res > _target()['N'] * 1.0e-4


def test_tiny_negative_pressure_is_still_clipped(monkeypatch):
    """A root with pH2O of only -1e-9 bar is reported clipped too: no H2S or
    CH4 from the negative pH2, however small."""
    _stub_solver(monkeypatch, [-1.0e-9, 5.0, 1.0, 0.5, 2.0], residual=np.zeros(5))
    r = equilibrium_atmosphere_authoritative_O(
        _target(), _ddict(), fO2_hint=2.0, opt_solver=False, nguess=1, print_result=False
    )
    np.testing.assert_array_equal([r['H2S_bar'], r['CH4_bar'], r['H2O_bar']], 0.0)
    # Discrimination guard: the raw root forms H2S from pH2**2.
    raw = calsolve._get_partial_pressures(
        {'H2O': -1.0e-9, 'CO2': 5.0, 'N2': 1.0, 'S2': 0.5}, 2.0, _ddict()
    )
    assert raw['H2S'] > 0.0


def test_root_above_pressure_ceiling_is_rejected(monkeypatch, caplog):
    """A converged root with a partial pressure above the 1e7 bar ceiling
    is rejected, because unbounded fsolve does not enforce the upper box.

    A mass budget can drive fsolve to a root that closes the element
    balance yet places one partial pressure above the documented 1e7 bar
    bound that trust-constr's ``ub`` array would have enforced. The box
    gate rejects it; with one restart the loop raises RuntimeError instead
    of returning the non-physical state.
    """
    sol = [2.0e7, 5.0, 1.0, 0.5, 2.0]  # H2O = 2e7 bar > 1e7 ceiling, in-box fO2
    _stub_solver(monkeypatch, sol, residual=np.zeros(5))

    caplog.set_level(logging.DEBUG, logger=_SOLVE_LOGGER)
    with pytest.raises(RuntimeError, match='Could not find solution'):
        equilibrium_atmosphere_authoritative_O(
            _target(), _ddict(), fO2_hint=2.0, opt_solver=False, nguess=1, print_result=False
        )

    assert 'refused: a gas above 1e+07 bar' in caplog.text
    # Discrimination guard: fO2 is in-box and every pressure is non-negative,
    # so ONLY the upper-ceiling branch (not the out-of-box or negative-pressure
    # branches) can have rejected this root.
    assert -12.0 <= sol[4] <= 12.0 and min(sol[:4]) >= 0.0 and max(sol[:4]) > 1e7


def test_root_with_excess_residual_is_rejected(monkeypatch, caplog):
    """A root that fsolve flags converged but whose mass residual blows
    past tolerance is rejected by the per-element residual gate.

    The controlled residual exceeds the kg-scale tolerance for every
    element, so the worst-element check trips and the attempt fails. The
    single restart is consumed and the loop raises RuntimeError.
    """
    sol = [10.0, 5.0, 1.0, 0.5, 2.0]
    # Residual far above max(target*rtol, TRUNC_MASS) for every element.
    _stub_solver(monkeypatch, sol, residual=np.full(5, 1e30))

    caplog.set_level(logging.DEBUG, logger=_SOLVE_LOGGER)
    with pytest.raises(RuntimeError, match='Could not find solution'):
        equilibrium_atmosphere_authoritative_O(
            _target(), _ddict(), fO2_hint=2.0, opt_solver=False, nguess=1, print_result=False
        )

    assert 'residual' in caplog.text
    # Discrimination guard: 1e30 kg dwarfs the largest element tolerance
    # (Earth O budget 2e21 kg * rtol 1e-5 = 2e16 kg), so the gate must trip.
    assert 1e30 > max(1e10, 2.0e21 * 1e-5)


def test_residual_evaluation_exception_is_caught(monkeypatch, caplog):
    """A residual evaluation that raises is treated as a failed attempt,
    not a crash propagated to the caller.

    fsolve reports convergence, but the post-solve residual recompute
    raises ValueError. The firewall converts that into a rejected attempt;
    with one restart the loop ends in RuntimeError, never a bare
    ValueError escaping the function.
    """
    sol = [10.0, 5.0, 1.0, 0.5, 2.0]

    def _fake_fsolve(*a, **k):
        return np.asarray(sol, dtype=float), {}, 1, 'stub converged'

    def _raising_residual(*a, **k):
        raise ValueError('residual blew up at trial point')

    monkeypatch.setattr(calsolve.opt, 'fsolve', _fake_fsolve)
    monkeypatch.setattr(calsolve, 'func_authoritative_O', _raising_residual)
    _without_search(monkeypatch)

    caplog.set_level(logging.DEBUG, logger=_SOLVE_LOGGER)
    with pytest.raises(RuntimeError, match='Could not find solution'):
        equilibrium_atmosphere_authoritative_O(
            _target(), _ddict(), fO2_hint=2.0, opt_solver=False, nguess=1, print_result=False
        )

    # The firewall logged the caught exception; the bare ValueError did
    # not escape (pytest.raises above already enforces RuntimeError).
    assert 'refused: ValueError: residual blew up at trial point' in caplog.text


def test_solver_call_exception_is_caught(monkeypatch, caplog):
    """A solver call that raises ZeroDivisionError is caught and retried,
    not propagated.

    fsolve itself raises mid-iteration; the firewall marks the attempt
    failed and the loop redraws. With one restart it ends in RuntimeError.
    """

    def _raising_fsolve(*a, **k):
        raise ZeroDivisionError('residual divided by zero at trial point')

    monkeypatch.setattr(calsolve.opt, 'fsolve', _raising_fsolve)

    caplog.set_level(logging.DEBUG, logger=_SOLVE_LOGGER)
    with pytest.raises(RuntimeError, match='Could not find solution'):
        equilibrium_atmosphere_authoritative_O(
            _target(), _ddict(), fO2_hint=2.0, opt_solver=False, nguess=1, print_result=False
        )

    assert 'restarting' in caplog.text
