"""Tests for _warm_start_authoritative_O in src/calliope/solve.py, with the fixed-fO2 solve mocked.

The mocked buffered solve returns pressures [bar] and an O mass [kg] that depend on the
fixed offset only. Contract clauses: the search returns the offset at which the O mass
equals the budget, with the pressures of that solve; it raises RuntimeError when no offset
in the range holds the budget, when a solve holds no O, and when the search reaches
WARM_START_MAX_SOLVES buffered solves. The mock sets the upper end of the range to IW+12. Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import numpy as np
import pytest

from calliope import solve as calsolve

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

O_TARGET = 1.8e20  # kg, the O of the low gas-only inventory
TARGET = {'H': 1.55e19, 'C': 1.55e19, 'N': 7.75e18, 'S': 1.55e19, 'O': O_TARGET}
HOT = {'T_magma': 3000.0}  # [K]


def _mock_buffered(monkeypatch, ln_ratio_of_f, bad=lambda f: False):
    """Replace the fixed-fO2 solve: O = O_TARGET exp(ln_ratio_of_f(f)); pressures follow f.

    At an offset where bad(f) is 'raise' the solve raises; where it is 'fallback' it returns a
    state that does not close every element; where it is 'nan' or 'inf', a NaN S2 pressure or an
    infinite O mass; where it is an exception class, it raises that.
    """
    calls = []

    def fake(hcns, ddict, **kwargs):
        f = ddict['fO2_shift_IW']
        calls.append(f)
        assert set(hcns) == {'H', 'C', 'N', 'S'}
        if bad(f) == 'raise':
            raise RuntimeError('fixed-fO2 solve failed')
        if isinstance(bad(f), type):
            raise bad(f)('arithmetic failure in the fixed-fO2 solve')
        held = np.inf if bad(f) == 'inf' else O_TARGET * np.exp(ln_ratio_of_f(f))
        return {
            'fallback': bad(f) == 'fallback',
            'O_kg_atm': held,
            'O_kg_liquid': 0.0,
            'O_kg_from_silicate': 0.0,
            'H2O_bar': 36.0 + f,
            'CO2_bar': 6.0,
            'N2_bar': 1.3,
            'S2_bar': np.nan if bad(f) == 'nan' else 10.0 ** (-f),
        }

    monkeypatch.setattr(calsolve, 'equilibrium_atmosphere', fake)
    monkeypatch.setattr(calsolve, '_fO2_shift_ceiling', lambda d: calsolve.FO2_HARD_MAX)
    return calls


@pytest.mark.physics_invariant
def test_search_returns_the_offset_that_holds_the_budget(monkeypatch):
    """ln(O/O_target) = 0.3 (f - 8.97): the root is 8.97, found to 1e-6 / 0.3 dex, with that solve's pressures."""
    calls = _mock_buffered(monkeypatch, lambda f: 0.3 * (f - 8.97))
    x = calsolve._warm_start_authoritative_O(TARGET, {'T_magma': 1500.0}, 2.0, {}, None)
    assert x[4] == pytest.approx(8.97, abs=1e-6 / 0.3)
    assert x[0] == pytest.approx(36.0 + x[4], rel=1e-12)
    assert x[3] == pytest.approx(10.0 ** (-x[4]), rel=1e-12)
    assert calls[:4] == [2.0, 4.0, 6.0, 8.0]  # 2 dex steps upward while O is short
    assert len(calls) < 20  # 4 bracket steps, then a few Illinois steps


def test_search_passes_only_HCNS_budgets_to_the_buffered_solve(monkeypatch):
    """An element outside H, C, N, S, O in the budgets (Cl) is not passed on; the root is found."""
    calls = _mock_buffered(monkeypatch, lambda f: 0.3 * (f - 3.1))
    x = calsolve._warm_start_authoritative_O({**TARGET, 'Cl': 1e18}, HOT, 2.0, {}, None)
    assert x[4] == pytest.approx(3.1, abs=1e-6 / 0.3)
    assert len(calls) > 2  # the mock checks the budget keys of every call


def test_search_steps_down_when_the_hint_holds_too_much_O(monkeypatch):
    """A root below the hint is bracketed by steps of -2 dex and found."""
    calls = _mock_buffered(monkeypatch, lambda f: 0.5 * (f + 4.2))
    try:
        x = calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    except RuntimeError as exc:
        pytest.fail(f'the search raised: {exc}')
    assert x[4] == pytest.approx(-4.2, abs=1e-6 / 0.5)
    assert calls[1:4] == [0.0, -2.0, -4.0]


def test_search_at_the_root_returns_the_hint(monkeypatch):
    """A hint at which the O mass already equals the budget is returned after one solve."""
    calls = _mock_buffered(monkeypatch, lambda f: 0.4 * (f - 2.0))
    x = calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    assert calls == [2.0]
    assert x[4] == pytest.approx(2.0, abs=1e-12)


def test_no_sign_change_in_the_box_raises(monkeypatch):
    """An O budget above the O at every offset raises after the search reaches both box edges."""
    calls = _mock_buffered(monkeypatch, lambda f: 0.1 * f - 5.0)  # ln ratio < 0 for f < 50
    with pytest.raises(calsolve.NoOffsetHoldsO, match=r'hold less O .* nearest at IW\+12'):
        calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    assert calls == [2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 0.0, -2.0, -4.0, -6.0, -8.0, -10.0, -12.0]


def test_solve_without_O_raises(monkeypatch):
    """A fixed-fO2 solve that holds no O raises instead of taking the log of 0."""
    calls = _mock_buffered(monkeypatch, lambda f: -np.inf)
    with pytest.raises(RuntimeError, match='holds no O'):
        calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    starts = [2.0, 0.0, 4.0, -2.0, 6.0, -4.0, 8.0, -6.0]  # the nearest start on both sides
    assert calls == pytest.approx(starts, abs=1e-12)


def test_jump_without_root_ends_on_the_bracket_width(monkeypatch):
    """ln ratio jumping from -1 to +1 at f = 5 has no root; the bracket narrows to
    WARM_START_BRACKET_DEX around the jump and the search raises, before the solve cap."""
    calls = _mock_buffered(monkeypatch, lambda f: 1.0 if f > 5.0 else -1.0)
    with pytest.raises(RuntimeError, match=r'^fO2_shift search: the bracket is 1e-08 dex wide'):
        calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    assert len(calls) < calsolve.WARM_START_MAX_SOLVES
    assert calls[-1] == pytest.approx(5.0, abs=1e-7)


def test_solve_cap_ends_the_step_walk(monkeypatch):
    """With the cap at 5, a walk that would reach the box edge after 6 solves stops at the cap."""
    monkeypatch.setattr(calsolve, 'WARM_START_MAX_SOLVES', 5)
    calls = _mock_buffered(monkeypatch, lambda f: -5.0)
    with pytest.raises(RuntimeError, match='^fO2_shift search stopped at 5 buffered solves$'):
        calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    assert calls == pytest.approx([2.0, 4.0, 6.0, 8.0, 10.0], abs=1e-12)


@pytest.mark.parametrize(
    'kind,root,first',
    [
        (kind, 5.1, [2.0, 4.0, 3.0, 3.5, 3.75, 6.0])
        for kind in (
            'raise',
            ZeroDivisionError,
            FloatingPointError,
            OverflowError,
            ValueError,
            np.linalg.LinAlgError,
            'nan',
            'inf',
        )
    ]
    + [('fallback', 3.0, [2.0, 4.0, 3.0])],
)
def test_bracket_steps_past_a_bad_solve(monkeypatch, kind, root, first):
    """A failed solve at f = 4 (any error, or no closure) is no bracket point: halve toward 2, then step on."""
    calls = _mock_buffered(
        monkeypatch,
        lambda f: 0.3 * (f - root),
        bad=lambda f: kind if abs(f - 4.0) < 1e-9 else False,
    )
    try:
        x = calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    except Exception as exc:
        pytest.fail(f'the search raised {type(exc).__name__}: {exc}')
    assert x[4] == pytest.approx(root, abs=1e-6 / 0.3)
    assert calls[: len(first)] == pytest.approx(first, abs=1e-12)


def test_solve_cap_counts_failed_solves_and_ends_the_start_walk(monkeypatch):
    """Every start fails: with the cap at 2, the start walk stops at the cap, not at the window edge."""
    monkeypatch.setattr(calsolve, 'WARM_START_MAX_SOLVES', 2)
    calls = _mock_buffered(monkeypatch, lambda f: 0.3 * f, bad=lambda f: 'raise')
    with pytest.raises(RuntimeError, match='^fO2_shift search stopped at 2 buffered solves$'):
        calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    assert calls == pytest.approx([2.0, 0.0], abs=1e-12)


def test_step_onto_the_root_returns_without_a_second_solve(monkeypatch):
    """A 2 dex step that lands on the root returns its solve; Illinois does not solve there again."""
    calls = _mock_buffered(monkeypatch, lambda f: 0.5 * (f - 4.0))
    x = calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    assert x[4] == pytest.approx(4.0, abs=1e-12)
    assert calls == pytest.approx([2.0, 4.0], abs=1e-12)


def test_second_failed_region_halves_from_the_new_good_offset(monkeypatch):
    """Failed solves on (3.5, 4.5) and (7.5, 8.5): each region is halved from the good offset below it."""
    calls = _mock_buffered(
        monkeypatch,
        lambda f: f - 11.5,
        bad=lambda f: 'raise' if 3.5 < f < 4.5 or 7.5 < f < 8.5 else False,
    )
    x = calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    assert x[4] == pytest.approx(11.5, abs=1e-6)
    assert calls == pytest.approx(
        [2.0, 4.0, 3.0, 3.5, 3.75, 6.0, 8.0, 7.0, 7.5, 7.75, 10.0, 12.0, 11.5], abs=1e-12
    )


def test_root_between_the_last_good_offset_and_a_failed_step_is_found(monkeypatch):
    """Root 8.25, every solve from +9 up fails: halving from the failed step 10 brackets it at [8, 8.5]."""
    calls = _mock_buffered(
        monkeypatch, lambda f: f - 8.25, bad=lambda f: 'raise' if f >= 9.0 else False
    )
    try:
        x = calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    except RuntimeError as exc:
        pytest.fail(f'the search raised: {exc}')
    assert x[4] == pytest.approx(8.25, abs=1e-6)
    assert calls == pytest.approx([2.0, 4.0, 6.0, 8.0, 10.0, 9.0, 8.5, 8.25], abs=1e-12)


def test_halving_stops_at_a_quarter_dex_then_steps_on(monkeypatch):
    """Failed solves on (8.1, 10.1): halving from 10 stops at 8.25, 0.25 dex from 8; the step to 12 brackets."""
    calls = _mock_buffered(
        monkeypatch, lambda f: f - 10.5, bad=lambda f: 'raise' if 8.1 < f < 10.1 else False
    )
    x = calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    assert x[4] == pytest.approx(10.5, abs=1e-6)
    assert calls == pytest.approx(
        [2.0, 4.0, 6.0, 8.0, 10.0, 9.0, 8.5, 8.25, 12.0, 10.5], abs=1e-12
    )


def test_no_offset_is_solved_twice(monkeypatch):
    """The start 8 fails; the step walk from 6 reaches 8 again and takes the stored failure, with no solve."""
    calls = _mock_buffered(
        monkeypatch, lambda f: f - 9.0, bad=lambda f: 'raise' if abs(f - 8.0) < 1e-12 else False
    )
    monkeypatch.setattr(
        calsolve, 'WARM_START_MAX_SOLVES', 7
    )  # the 7 solves; a stored one is free
    try:
        x = calsolve._warm_start_authoritative_O(TARGET, HOT, 8.0, {}, None)
    except Exception as exc:
        pytest.fail(f'the search raised {type(exc).__name__}: {exc}')
    assert x[4] == pytest.approx(9.0, abs=1e-6)
    assert len(calls) == len(set(calls)) == 7
    assert calls[:6] == pytest.approx([8.0, 6.0, 7.0, 7.5, 7.75, 10.0], abs=1e-12)


def test_hint_outside_the_draw_window_starts_at_its_edge(monkeypatch):
    """A hint of -12 starts the search at FO2_GUESS_MIN, where the fixed-fO2 solve is reliable."""
    calls = _mock_buffered(monkeypatch, lambda f: 0.5 * (f + 4.2))
    x = calsolve._warm_start_authoritative_O(TARGET, HOT, -12.0, {}, None)
    assert calls[0] == calsolve.FO2_GUESS_MIN
    assert x[4] == pytest.approx(-4.2, abs=1e-6 / 0.5)


def test_zero_O_budget_ends_at_the_lowest_offset(monkeypatch):
    """Without O the search walks down to IW-12: it raises there if the gas and melt hold O,
    and returns that solve if they hold less than TRUNC_MASS (10 kg) of it."""
    calls = _mock_buffered(monkeypatch, lambda f: 0.3 * f)
    with pytest.raises(
        calsolve.NoOffsetHoldsO, match='of 0 kg .* hold more O .* nearest at IW-12'
    ):
        calsolve._warm_start_authoritative_O({**TARGET, 'O': 0.0}, HOT, 2.0, {}, None)
    assert calls[:8] == [2.0, 0.0, -2.0, -4.0, -6.0, -8.0, -10.0, -12.0]
    _mock_buffered(monkeypatch, lambda f: np.log(9.0 / O_TARGET) + f + 12.0)  # 9 kg at IW-12
    x = _search_or_fail({**TARGET, 'O': 0.0}, HOT, 2.0, {}, None)
    assert x[4] == pytest.approx(-12.0, abs=1e-12)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('budget', [1.0, 1e-7, 0.0, -1e-7, -0.9])
@pytest.mark.parametrize('hint', [-6.0, 1.0, 8.0])
def test_a_budget_near_or_below_0_is_found_where_silicate_gives_o(monkeypatch, budget, hint):
    """O of the volatiles rises as 10^f and that from the silicate falls as 10^(-f/2).

    The budget is their difference, in units of O_TARGET, down to 1e-7 of each of the 2.
    """

    def fake(hcns, ddict, **kwargs):
        f = ddict['fO2_shift_IW']
        given, held = O_TARGET * 10.0 ** (-f / 2), O_TARGET * 10.0**f
        out = {'O_kg_atm': held, 'O_kg_liquid': 0.0, 'O_kg_from_silicate': given}
        return out | dict.fromkeys(('H2O_bar', 'CO2_bar', 'N2_bar', 'S2_bar'), 1.0)

    monkeypatch.setattr(calsolve, 'equilibrium_atmosphere', fake)
    monkeypatch.setattr(calsolve, '_fO2_shift_ceiling', lambda d: calsolve.FO2_HARD_MAX)
    target = {**TARGET, 'O': budget * O_TARGET}
    f = _search_or_fail(target, HOT, hint, {'rtol': 1e-9}, None)[4]
    assert 10.0**f - 10.0 ** (-f / 2) == pytest.approx(budget, abs=2e-9)
    assert -0.3 < f < 0.3


def test_curved_ln_ratio_converges_in_few_solves(monkeypatch):
    """g = exp(3 (f - 9.3)) - 1 is strongly curved, as the real g at oxidised roots; Illinois needs < 20 solves."""
    calls = _mock_buffered(monkeypatch, lambda f: np.expm1(3.0 * (f - 9.3)))
    x = calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    assert x[4] == pytest.approx(9.3, abs=1e-6)
    assert len(calls) < 20


@pytest.mark.physics_invariant
@pytest.mark.parametrize('hint', [4.0, -6.0, 1.3, 8.0])
def test_o_mass_with_a_minimum_in_the_range_is_searched_between_the_steps(monkeypatch, hint):
    """ln(O / O_target) = 0.1 (f - 1.3)^2 - 1e-3 is negative from 1.2 to 1.4 alone: no 2 dex step
    lands there, and the search goes to the minimum. 1e-3 above the budget it has no root."""
    calls = _mock_buffered(monkeypatch, lambda f: 0.1 * (f - 1.3) ** 2 - 1.0e-3)
    x = _search_or_fail(TARGET, HOT, hint, {}, None)
    assert min(abs(x[4] - 1.2), abs(x[4] - 1.4)) < 1e-5
    assert len(calls) <= calsolve.WARM_START_MAX_SOLVES
    _mock_buffered(monkeypatch, lambda f: 0.1 * (f - 1.3) ** 2 + 1.0e-3)
    with pytest.raises(
        calsolve.NoOffsetHoldsO, match=r'hold more O .* nearest at IW\+1\.(30|29)'
    ):
        calsolve._warm_start_authoritative_O(TARGET, HOT, hint, {}, None)


@pytest.mark.physics_invariant
def test_minimum_is_found_next_to_a_smaller_value_at_the_end_of_the_range(monkeypatch):
    """g is 5e-4 at IW-12 and dips below 0 from IW+1.2 to IW+1.4 alone, where the nearest samples
    are far from 0: the search takes the turn of g, not its smallest sample, and solves no
    offset twice."""

    def g(f):
        return min(5.0e-4 + 0.05 * (f + 12.0), 0.1 * (f - 1.3) ** 2 - 1.0e-3)

    calls = _mock_buffered(monkeypatch, g)
    x = _search_or_fail(TARGET, HOT, 4.0, {}, None)
    assert min(abs(x[4] - 1.2), abs(x[4] - 1.4)) < 1e-5
    assert len(calls) == len(set(calls)) <= calsolve.WARM_START_MAX_SOLVES


@pytest.mark.physics_invariant
@pytest.mark.parametrize(('hint', 'root'), [(0.0992, 0.1), (2.0008, 2.0)])
def test_hint_beside_1_of_2_roots_gives_that_root(monkeypatch, hint, root):
    """g < 0 from IW+0.1 to IW+2.0 alone, inside 1 step, with its minimum at IW+1.3: the search
    narrows on the side whose solve is closest to the budget, not on the side nearest to the
    minimum."""

    def g(f):
        return 0.02 * (((f - 1.3) / (1.2 if f < 1.3 else 0.7)) ** 2 - 1.0)

    calls = _mock_buffered(monkeypatch, g)
    x = _search_or_fail(TARGET, HOT, hint, {}, None)
    assert x[4] == pytest.approx(root, abs=1e-5)
    assert len(calls) == len(set(calls)) < 35


def test_minimum_between_2_equal_samples_is_found(monkeypatch):
    """g has its minimum halfway between the samples at IW+0 and IW+2, which are equal: the
    search narrows between them and solves no offset twice."""
    calls = _mock_buffered(monkeypatch, lambda f: 0.1 * (f - 1.0) ** 2 - 1.0e-3)
    x = _search_or_fail(TARGET, HOT, 2.0, {}, None)
    assert min(abs(x[4] - 0.9), abs(x[4] - 1.1)) < 1e-5
    assert {0.0, 2.0} < set(calls)
    assert len(calls) == len(set(calls)) < 35


def test_root_next_to_a_solved_offset_is_solved_by_itself(monkeypatch):
    """At rtol 1e-10 a root 3e-10 dex above the hint is another offset than the hint."""
    calls = _mock_buffered(monkeypatch, lambda f: 2.0 * (f - 4.0 - 3.0e-10))
    x = _search_or_fail(TARGET, HOT, 4.0, {'rtol': 1e-10}, None)
    assert abs(2.0 * (x[4] - 4.0 - 3.0e-10)) < 1e-10
    assert len(calls) == len(set(calls))


def test_failed_offset_is_no_proof_that_no_state_exists(monkeypatch):
    """The only offset that holds the budget, IW-12, fails: the error says that none was found."""
    _mock_buffered(
        monkeypatch, lambda f: 0.1 * (f + 12.0), bad=lambda f: 'raise' if f < -11 else 0
    )
    with pytest.raises(RuntimeError, match='no state found .* last failed solve') as caught:
        calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    assert caught.type is RuntimeError


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    ('side', 'fails_at', 'solves', 'error'),
    [
        (1.0, None, 40, calsolve.NoOffsetHoldsO),
        (-1.0, None, 40, calsolve.NoOffsetHoldsO),
        (1.0, -12.0, 40, RuntimeError),
        (1.0, 6.0, 40, RuntimeError),
        (1.0, None, 12, RuntimeError),
    ],
    ids=['more_O', 'less_O', 'end_fails', 'middle_fails', 'range_not_finished'],
)
def test_public_error_needs_the_whole_range_and_no_failed_solve(
    monkeypatch, side, fails_at, solves, error
):
    """Gas and melt hold e times the budget, or 1/e of it, at each of the 13 offsets.

    1 failed solve, or a limit of 12 solves, leaves an offset without an answer: the error is
    then a plain RuntimeError.
    """
    _mock_buffered(monkeypatch, lambda f: side, bad=lambda f: 'raise' if f == fails_at else 0)
    monkeypatch.setattr(calsolve, 'WARM_START_MAX_SOLVES', solves)
    with pytest.raises(RuntimeError) as caught:
        calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    assert caught.type is error
    assert ('at each of the 13 solved' in str(caught.value)) == (
        error is calsolve.NoOffsetHoldsO
    )


def test_with_a_metal_the_search_says_that_no_offset_fits(monkeypatch):
    """The metal of another pass can hold the budget: the metal solve reads this error."""
    _mock_buffered(monkeypatch, lambda f: 0.1 * f - 5.0)
    metal = {**HOT, '_metal_D': dict.fromkeys('HCNS', 1.0)}
    with pytest.raises(RuntimeError, match='no state found that holds the O budget') as caught:
        calsolve._warm_start_authoritative_O(TARGET, metal, 2.0, {}, None)
    assert caught.type is calsolve.NoOffsetHoldsO


def test_root_on_the_other_side_of_the_start_is_found(monkeypatch):
    """O falls with the offset up to IW+6: the search from +4 goes down first, then finds +4.7."""
    calls = _mock_buffered(monkeypatch, lambda f: 0.02 * ((f - 6.0) ** 2 - 1.3**2))
    x = _search_or_fail(TARGET, HOT, 4.0, {}, None)
    assert x[4] == pytest.approx(4.7, abs=1e-5)
    assert calls[:10] == [4.0, 2.0, 0.0, -2.0, -4.0, -6.0, -8.0, -10.0, -12.0, 6.0]


@pytest.mark.parametrize('hint,first', [(-12.0, [-6.0, -4.0, -2.0]), (12.0, [8.0, 6.0, 4.0])])
def test_failed_start_moves_toward_the_window_centre(monkeypatch, hint, first):
    """A failed solve at the clipped start is passed over; the start moves 2 dex toward the centre."""
    edge = first[0]
    calls = _mock_buffered(
        monkeypatch,
        lambda f: 0.3 * (f - 3.0),
        bad=lambda f: 'raise' if abs(f - edge) < 1e-9 else False,
    )
    x = calsolve._warm_start_authoritative_O(TARGET, HOT, hint, {}, None)
    assert x[4] == pytest.approx(3.0, abs=1e-6 / 0.3)
    assert calls[:3] == pytest.approx(first, abs=1e-12)


@pytest.mark.parametrize(('hint', 'good'), [(4.0, 8.0), (0.0, -6.0), (4.0, -6.0)])
def test_failed_start_tries_both_sides_of_the_hint(monkeypatch, hint, good):
    """One start alone solves, at an edge of the window: the search finds it on either side."""
    calls = _mock_buffered(
        monkeypatch,
        lambda f: 0.0,
        bad=lambda f: False if f == good else 'raise',
    )
    x = calsolve._warm_start_authoritative_O(TARGET, HOT, hint, {}, None)
    assert x[4] == good
    assert calls[0] == hint and calls[-1] == good


def test_start_failing_across_the_window_raises(monkeypatch):
    """From the upper window edge every start down to the lower edge is tried; all failing raises."""
    calls = _mock_buffered(monkeypatch, lambda f: 0.3 * f, bad=lambda f: 'raise')
    with pytest.raises(RuntimeError, match='start offsets -6 to 8'):
        calsolve._warm_start_authoritative_O(TARGET, HOT, 8.0, {}, None)
    assert calls == pytest.approx([8.0, 6.0, 4.0, 2.0, 0.0, -2.0, -4.0, -6.0], abs=1e-12)


def test_failed_secant_point_is_replaced_by_the_midpoint(monkeypatch):
    """A solve that fails at a secant point inside the bracket [4, 6] is replaced by one at the midpoint."""
    calls = _mock_buffered(
        monkeypatch,
        lambda f: np.expm1(f - 5.5),
        bad=lambda f: 'raise' if 5.02 < f < 5.2 else False,
    )
    x = calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    assert x[4] == pytest.approx(5.5, abs=1e-5)
    assert any(5.02 < f < 5.2 for f in calls)
    assert calls[4] == pytest.approx(5.0, abs=1e-12)


def test_box_edge_message_names_the_last_failed_solve(monkeypatch):
    """O short everywhere and every step above the start failing: the message names the solve failure."""
    calls = _mock_buffered(
        monkeypatch, lambda f: -5.0, bad=lambda f: 'raise' if f > 3.0 else False
    )
    with pytest.raises(RuntimeError, match='holds the O budget.*fixed-fO2 solve failed'):
        calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    # Halving stops 0.25 dex above 3; the failed steps after it are not halved again.
    up = [2.0, 4.0, 3.0, 3.5, 3.25, 6.0, 8.0, 10.0, 12.0]
    assert calls == pytest.approx(up + [0.0, -2.0, -4.0, -6.0, -8.0, -10.0, -12.0], abs=1e-12)


@pytest.mark.physics_invariant
def test_conditioning_is_the_implicit_derivative_of_a_linear_system(monkeypatch):
    """For linear balances M = J x, S and the coupling sum equal direct re-solves of the system.

    Rows and columns: H, C, N, S, O, He (included); N2 is zero, so its column and row are held.
    One cross term is negative, so the sum of |terms| differs from |sum of terms|.
    """
    monkeypatch.setattr(calsolve, '_dissolved_mass', lambda *a: {'O_from_silicate': 0.0})
    rng = np.random.default_rng(3)
    jac = np.eye(6) * 4.0 + rng.uniform(0.1, 1.0, (6, 6))
    jac[4, 1] = -3.0
    sol = np.array([30.0, 5.0, 0.0, 2.0, 1.5, 0.4])
    mass = jac @ sol
    monkeypatch.setattr(  # residual jac @ x - mass, zero at sol
        calsolve, 'func_authoritative_O', lambda x, d, t: list(jac @ np.asarray(x) - mass)
    )
    target = dict(zip(['H', 'C', 'N', 'S', 'O', 'He'], mass))
    keep = [0, 1, 3, 5]

    def mass_O(budgets, f):
        p = np.linalg.solve(jac[np.ix_(keep, keep)], budgets[keep] - jac[keep, 4] * f)
        return jac[4, keep] @ p + jac[4, 4] * f

    S = (mass_O(mass, 1.5 + 1e-3) - mass_O(mass, 1.5 - 1e-3)) / 2e-3 / mass[4]
    terms = [
        (mass_O(mass + 1e-3 * mass * (np.arange(6) == e), 1.5) / mass[4] - 1.0) / 1e-3
        for e in keep
    ]
    slope, coupling = calsolve._o_budget_conditioning(sol, {'He_included': 1}, target)
    assert slope == pytest.approx(S, rel=1e-6)
    assert coupling == pytest.approx(sum(abs(t) for t in terms), rel=1e-6)
    assert abs(sum(terms)) < 0.9 * coupling


def test_conditioning_of_a_singular_system_is_nan(monkeypatch):
    """Balances that do not depend on the pressures give a singular dG/dp: both values are NaN."""
    monkeypatch.setattr(calsolve, 'func_authoritative_O', lambda x, d, t: [0.0] * 5)
    monkeypatch.setattr(calsolve, '_dissolved_mass', lambda *a: {'O_from_silicate': 0.0})
    slope, coupling = calsolve._o_budget_conditioning([30.0, 5.0, 1.0, 2.0, 1.5], {}, TARGET)
    assert np.isnan(slope)
    assert np.isnan(coupling)


@pytest.mark.parametrize('rtol', [1e-5, 1e-8])
def test_search_stop_follows_the_solver_tolerance(monkeypatch, rtol):
    """A flat, curved g = 1.64e-5 x (1 + tanh(x) / 2), x = f - 10.24, as at 1500 K with melt:
    the start holds O to 1e-3 rtol, so it lies within 1e-3 rtol / 1.64e-5 dex of the root
    (a fixed stop of 1e-6 in g allows 0.06 dex here)."""
    slope, root = 1.64e-5, 10.24
    calls = _mock_buffered(
        monkeypatch, lambda f: slope * (f - root) * (1.0 + 0.5 * np.tanh(f - root))
    )
    x = calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {'rtol': rtol}, None)
    assert abs(x[4] - root) <= 1e-3 * rtol / slope
    assert len(calls) < calsolve.WARM_START_MAX_SOLVES


def test_noise_above_the_stop_ends_on_the_bracket_width(monkeypatch):
    """g with 1e-9 of noise and rtol 1e-8: the stop 1e-11 lies below the noise; the bracket
    narrows to WARM_START_BRACKET_DEX and the search returns the end with the smaller |g|."""

    def g(f):
        return 0.3 * (f - 8.97) + 1e-9 * np.sin(1e9 * f)

    calls = _mock_buffered(monkeypatch, g)
    x = calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {'rtol': 1e-8}, None)
    assert x[4] == min(calls, key=lambda f: abs(g(f)))
    assert len(calls) < calsolve.WARM_START_MAX_SOLVES


def _search_or_fail(*args):
    """The fO2 search that must return a start: a RuntimeError fails the test by assertion."""
    try:
        return calsolve._warm_start_authoritative_O(*args)
    except RuntimeError as exc:
        pytest.fail(f'the search raised: {exc}')


def _step_within_rtol(f, root=8.97, scale=1.0):
    """g that never meets the stop 1e-3 rtol (rtol 1e-5); with scale 1 it holds O to rtol near
    the root, with scale 100 nowhere."""
    return scale * (5e-7 * np.sign(f - root) + 1e-6 * (f - root))


@pytest.mark.parametrize('above,below', [(1e-4, -1e-4), (5e-6, -1e-4)])
def test_jump_takes_the_side_within_rtol(monkeypatch, above, below):
    """A jump of g at f = 5 with rtol 1e-5 (the default): the Illinois step returns a solve on
    the side with |g| <= rtol, or raises when |g| > rtol on both sides."""
    _mock_buffered(monkeypatch, lambda f: above if f > 5.0 else below)
    if above > 1e-5:
        with pytest.raises(RuntimeError, match='the bracket is 1e-08 dex wide'):
            calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    else:
        x = _search_or_fail(TARGET, HOT, 2.0, {}, None)
        assert x[4] > 5.0


def test_solve_cap_in_the_illinois_step_returns_a_start_within_rtol(monkeypatch):
    """The cap stops the Illinois step before the bracket stop; the best solve holds O to rtol,
    so the search returns it instead of raising."""
    calls = _mock_buffered(monkeypatch, _step_within_rtol)
    monkeypatch.setattr(calsolve, 'WARM_START_MAX_SOLVES', 12)
    x = _search_or_fail(TARGET, HOT, 2.0, {}, None)
    assert len(calls) == 12
    assert x[4] == min(calls, key=lambda f: abs(_step_within_rtol(f)))
    assert abs(_step_within_rtol(x[4])) <= 1e-5


@pytest.mark.parametrize('root', [8.97, 9.03])
def test_failed_illinois_point_returns_a_start_within_rtol(monkeypatch, root):
    """Every solve after the step walk fails, at the secant point and at its midpoint: the
    bracket end with the smaller |g| (8 for root 8.97, 10 for root 9.03) is returned."""
    calls = _mock_buffered(
        monkeypatch,
        lambda f: _step_within_rtol(f, root),
        bad=lambda f: 'raise' if len(calls) > 5 else False,
    )
    x = _search_or_fail(TARGET, HOT, 2.0, {}, None)
    assert calls[:5] == [2.0, 4.0, 6.0, 8.0, 10.0]
    assert len(calls) == 7
    assert x[4] == (8.0 if root < 9.0 else 10.0)


def test_stops_without_a_start_within_rtol_raise(monkeypatch):
    """With |g| > rtol at every solve, the solve cap in the Illinois step and a failed secant
    point with its midpoint raise instead of returning a start."""
    calls = _mock_buffered(monkeypatch, lambda f: _step_within_rtol(f, scale=100.0))
    monkeypatch.setattr(calsolve, 'WARM_START_MAX_SOLVES', 12)
    with pytest.raises(RuntimeError, match='^fO2_shift search stopped at 12 buffered solves$'):
        calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    assert len(calls) == 12
    monkeypatch.setattr(calsolve, 'WARM_START_MAX_SOLVES', 40)
    calls = _mock_buffered(
        monkeypatch,
        lambda f: _step_within_rtol(f, scale=100.0),
        bad=lambda f: 'raise' if len(calls) > 5 else False,
    )
    with pytest.raises(calsolve._FailedBufferedSolve):
        calsolve._warm_start_authoritative_O(TARGET, HOT, 2.0, {}, None)
    assert len(calls) == 7


def test_step_walk_returns_a_start_within_rtol_at_the_box_edge(monkeypatch):
    """A flat g (1.35e-5 per dex, root 10.16) and failed solves above 10.1: no sign change lies
    in the box, but the solve at 10 holds O to rtol (|g| 2.2e-6), so it is the start."""
    calls = _mock_buffered(
        monkeypatch,
        lambda f: 1.35e-5 * (f - 10.16),
        bad=lambda f: 'raise' if f > 10.1 else False,
    )
    x = _search_or_fail(TARGET, HOT, 2.0, {}, None)
    assert calls[:6] == [2.0, 4.0, 6.0, 8.0, 10.0, 12.0]
    assert x[4] == pytest.approx(10.0, rel=0, abs=0)  # the solve at 10 itself


def test_solve_cap_in_the_step_walk_returns_a_start_within_rtol(monkeypatch):
    """The cap stops the step walk (failed solves from 9 up, cap 7); the solve with the smallest
    |g| holds O to rtol, so the search returns it."""
    calls = _mock_buffered(
        monkeypatch, _step_within_rtol, bad=lambda f: 'raise' if f >= 9.0 else False
    )
    monkeypatch.setattr(calsolve, 'WARM_START_MAX_SOLVES', 7)
    x = _search_or_fail(TARGET, HOT, 2.0, {}, None)
    assert len(calls) == 7
    good = [f for f in calls if f < 9.0]
    assert x[4] == min(good, key=lambda f: abs(_step_within_rtol(f)))
    assert abs(_step_within_rtol(x[4])) <= 1e-5


def test_failed_offset_is_not_solved_again_after_round_off(monkeypatch):
    """The start 0.1 fails; the walk goes to 2.1 and steps back to (0.1 + 2) - 2, which is not 0.1
    in binary: that offset is the stored failure, so 0.1 is solved once."""
    calls = _mock_buffered(
        monkeypatch,
        lambda f: 0.3 * (f + 3.0),
        bad=lambda f: 'raise' if abs(f - 0.1) < 1e-9 else False,
    )
    x = calsolve._warm_start_authoritative_O(TARGET, HOT, 0.1, {}, None)
    assert x[4] == pytest.approx(-3.0, abs=1e-6)
    assert sum(abs(f - 0.1) < 1e-9 for f in calls) == 1
