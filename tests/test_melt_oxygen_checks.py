"""Tests for what a solve with O from the silicate accepts, refuses and marks.

The source is `src/calliope/solve.py`.

- Acceptance: the O residual of a state is judged against the size of that same state, on both
  sides of the tolerance, also where a primary without a budget is set to 0.
- Round trips where the volatiles hold 5 to 20 decades less O than the silicate gives, and the
  budget that a solve at a given fO2 returns at its lowest value.
- A part that the setting leaves out has no effect, also at a trial pressure beyond the float
  range.
- Error contract of the setting in the public mass functions.
- Round trips with a metal, where only a settled metal can hold the budget, and the warnings
  of its trial offsets.
- The sensitivity to the offset against a separate slope of the O budget.
- Marks of a melt over 1 limit, at a limit, and with more S and N than its silicate has O for.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import logging
import math

import numpy as np
import pytest
from test_melt_oxygen_solve import METAL, TIGHT, _count_o, _options
from test_metal_solve import _equal_d_table

from calliope import melt_oxygen as mo
from calliope import solve as calsolve
from calliope.constants import element_list_chnos, molar_mass
from calliope.metal import KLB1, load_partition_table
from calliope.solubility import SolubilityN2
from calliope.solve import (
    dissolved_mass,
    equilibrium_atmosphere,
    equilibrium_atmosphere_authoritative_O,
    func_authoritative_O,
)

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(120)]


def _tolerance(out, o_target, rtol):
    """Largest O residual [kg] of a returned state, from its own masses."""
    return max(rtol * (out['O_kg_from_silicate'] + max(o_target, 0.0)), 10.0)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    ('budget', 'temp', 'more', 'guess'),
    [
        (
            {'H': 1e16, 'C': 0.0, 'N': 0.0, 'S': 0.0, 'O': 8.721232579941482e16},
            1800.0,
            {},
            {'H2O': 1.7872827127030911e-9, 'S2': 1e-9, 'fO2_shift_IW': -6.0},
        ),
        (
            {'H': 0.0, 'C': 0.0, 'N': 0.0, 'S': 0.0, 'O': 0.0, 'He': 1e20},
            1500.0,
            {'He_included': 1, 'CO_included': 0},
            {'S2': 1e-25, 'fO2_shift_IW': -5.0, 'He': 17.848550327814515},
        ),
    ],
    ids=['trace_hydrogen', 'helium_only'],
)
def test_sulfur_without_a_budget_gives_no_o_tolerance(budget, temp, more, guess):
    """The guess has S2, the planet has no S: the state that returns has none and closes its O."""
    kw = dict(rtol=1e-5, xtol=1e-6, nguess=20, random_seed=0, print_result=False)
    guess = {'CO2': 0.0, 'N2': 0.0, 'H2O': 0.0} | guess
    out = equilibrium_atmosphere_authoritative_O(
        budget, _options(temp, **more), p_guess=guess, opt_solver=False, **kw
    )
    assert out['S2_bar'] == out['O_kg_from_silicate'] == 0.0
    held = out['O_kg_atm'] + out['O_kg_liquid'] - budget['O']
    assert abs(held) <= _tolerance(out, budget['O'], 1e-5)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('iw', [-3.0, 0.0], ids=['budget_below_0', 'budget_above_0'])
@pytest.mark.parametrize('miss', [-2.0, -0.5, 0.5, 2.0])
def test_an_o_residual_passes_up_to_the_tolerance_of_its_state(iw, miss, monkeypatch):
    """A state with half the tolerance of O too much or too little returns, with twice it does not.

    Most N is N2 in the gas, so the O of the silicate is far below its largest value, all N as
    nitride: a tolerance from the largest value lets the wrong states pass.
    """
    budget, rtol = {'H': 1e18, 'C': 1e17, 'N': 1e22, 'S': 0.0}, 1e-6
    planet = _options(1700.0, 0.1, iw)
    state = equilibrium_atmosphere(budget, planet, **TIGHT)
    o_kg, given = state['O_kg_total'], state['O_kg_from_silicate']
    assert (o_kg < 0.0) == (iw < -1.0)
    assert 0.0 < given < 0.3 * mo.O_PER_NITRIDE_N * budget['N']
    root = np.array([*(state[g + '_bar'] for g in ('H2O', 'CO2', 'N2', 'S2')), iw])

    def no_search(*args):
        raise RuntimeError('no search')

    monkeypatch.setattr(calsolve, '_warm_start_authoritative_O', no_search)
    monkeypatch.setattr(calsolve.opt, 'fsolve', lambda *a, **k: (root, {}, 1, ''))
    target = budget | {'O': o_kg + miss * rtol * (given + max(o_kg, 0.0))}
    kw = dict(rtol=rtol, nguess=1, print_result=False, opt_solver=False)
    if abs(miss) < 1.0:
        out = equilibrium_atmosphere_authoritative_O(target, planet, **kw)
        assert out['fO2_shift_derived'] == iw
        assert abs(out['O_res']) <= _tolerance(out, target['O'], rtol)
    else:
        with pytest.raises(RuntimeError, match='Could not find solution'):
            equilibrium_atmosphere_authoritative_O(target, planet, **kw)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    ('budget', 'iw'),
    [
        ({'H': 0.0, 'C': 0.0, 'N': 1e19, 'S': 0.0}, -6.0),
        ({'H': 0.0, 'C': 0.0, 'N': 1e21, 'S': 0.0}, -8.0),
        ({'H': 0.0, 'C': 0.0, 'N': 1e21, 'S': 1e21}, -8.0),
        ({'H': 1e6, 'C': 1e6, 'N': 1e21, 'S': 1e21}, -8.0),
        ({'H': 0.0, 'C': 0.0, 'N': 0.0, 'S': 1e19}, -8.0),
        ({'H': 0.0, 'C': 0.0, 'N': 0.0, 'S': 1.1e21}, -10.0),
        ({'H': 0.0, 'C': 0.0, 'N': 0.0, 'S': 1e20}, -4.0),
    ],
    ids=['n_trace', 'n', 'n_and_s', 'trace_h_and_c', 's', 's_iw_10', 's_iw_4'],
)
def test_the_budget_of_a_melt_with_almost_all_s_and_n_returns_a_state(budget, iw):
    """The volatiles hold 14 to 20 decades less O than the silicate gives; 1 attempt is enough.

    The gas then no longer changes the budget, so S alone cannot fix the offset: the solve says so.
    """
    planet = _options(1500.0, 1.0, iw)
    start = equilibrium_atmosphere(budget, planet, **TIGHT)
    given = start['O_kg_from_silicate']
    assert 0.0 < start['O_kg_atm'] + start['O_kg_liquid'] < 1e-13 * given
    out = equilibrium_atmosphere_authoritative_O(
        budget | {'O': start['O_kg_total']}, planet, fO2_hint=0.0, nguess=1, **TIGHT
    )
    counted = _count_o(out, planet, out['fO2_shift_derived']) * molar_mass['O']
    assert counted == pytest.approx(start['O_kg_total'], rel=2e-8)
    if budget['N']:  # the share of N2 molecules still follows the offset
        assert out['fO2_shift_derived'] == pytest.approx(
            iw, abs=max(1e-3, 2 * out['fO2_shift_uncertainty'])
        )
    else:
        assert math.isnan(out['dlnO_dlog10fO2']) and out['fO2_shift_uncertainty'] == math.inf


# H, C, N, S [kg], temperature [K], what the metal has beside METAL, and the sign of the O budget
WITH_METAL = {
    'below_0': ((1e18, 1e17, 1e21, 1e20), 2173.0, {}, -1),
    's_alone': ((0.0, 0.0, 0.0, 3.2e22), 1700.0, {'dIW_eq_mode': 'from_FeO'}, -1),
    'o_partition': (
        (1e19, 5e20, 1e21, 2e20),
        2173.0,
        {'dIW_eq_mode': 'from_FeO', 'O_mode_core': 'partition', 'w_O_core': 0.05},
        1,
    ),
    'si_partition': (
        (1e18, 5e20, 1e21, 2e20),
        2173.0,
        {'dIW_eq_mode': 'from_FeO', 'Si_mode_core': 'partition', 'w_Si_core': 0.15}
        | {'w_O_core': 0.0},
        1,
    ),
}


@pytest.mark.physics_invariant
@pytest.mark.parametrize('hint', [-6.0, 0.0])
@pytest.mark.parametrize('name', WITH_METAL)
def test_a_metal_returns_a_budget_that_its_first_partition_cannot_hold(name, hint, monkeypatch):
    """The start metal takes other S and N, and then no offset has this O budget.

    The search settles the metal at each offset, so its state stands: the metal needs no
    further pass. A failed attempt from the guess of a pass is enough to start it.
    """
    budget, temp, more, sign = WITH_METAL[name]
    budget = dict(zip('HCNS', budget))
    planet = _options(temp, 1.0, -8.0, partition_table=load_partition_table(), **METAL | more)
    start = equilibrium_atmosphere(budget, planet, **TIGHT)
    assert math.copysign(1.0, start['O_kg_total']) == sign
    settled, passes = calsolve._settled_metal, []

    def search(*args):
        passes.append(settled(*args))
        monkeypatch.setattr(calsolve, 'mass_D', lambda *a: pytest.fail('one more metal pass'))
        return passes[0]

    monkeypatch.setattr(calsolve, '_settled_metal', search)
    out = equilibrium_atmosphere_authoritative_O(
        budget | {'O': start['O_kg_total']}, planet, fO2_hint=hint, nguess=1, **TIGHT
    )
    counted = _count_o(out, planet, out['fO2_shift_derived']) * molar_mass['O']
    size = _tolerance(out, start['O_kg_total'], 1.0)
    assert counted == pytest.approx(start['O_kg_total'], abs=2e-8 * size)
    assert out['fO2_shift_derived'] == pytest.approx(
        -8.0, abs=max(1e-3, 2 * out['fO2_shift_uncertainty'])
    )
    for gas in ('H2O', 'CO2', 'N2', 'S2'):  # the state goes on as the guess of the pass
        assert passes[0][2][gas] == pytest.approx(out[gas + '_bar'], rel=1e-3)


def _alternating_metal():
    """Budget and options of a planet whose metal swings between 2 states with an O budget."""
    table = _equal_d_table(1.0)
    table['H']['a'] = 2.0
    table['S'] |= {'a': math.log10(2.0), 'eps': {'H': -4.0}}
    planet = _options(2000.0, 1.0, -6.0, partition_table=table, **METAL | {'w_O_core': 0.0})
    return {'H': 1e20, 'C': 0.0, 'N': 0.0, 'S': 1e22}, planet


@pytest.mark.physics_invariant
@pytest.mark.parametrize('hint', [-6.0, 0.0])
def test_a_metal_whose_passes_alternate_returns_its_state(hint):
    """S that leaves a metal with H lets the passes swing between 2 metals. Each pass has an
    offset for the budget, so only the end of the passes shows that the metal must settle."""
    budget, planet = _alternating_metal()
    start = equilibrium_atmosphere(budget, planet, **TIGHT)
    out = equilibrium_atmosphere_authoritative_O(
        budget | {'O': start['O_kg_total']}, planet, fO2_hint=hint, nguess=1, **TIGHT
    )
    assert start['O_kg_total'] < -2e21
    assert out['fO2_shift_derived'] == pytest.approx(-6.0, abs=1e-3)
    assert out['w_S_core'] == pytest.approx(start['w_S_core'], rel=1e-5)


@pytest.mark.physics_invariant
def test_a_settled_metal_above_the_range_of_the_hint_returns_its_state():
    """At 1200 K the O pressure allows IW+14, but ``fO2_hint`` ends at IW+12."""
    metal = METAL | {'metal_mass': 1.94e24, 'P_eq': 7.0, 'w_O_core': 0.0}
    metal['O_mode_core'] = 'partition'
    planet = _options(1200.0, 1.0, 14.0, partition_table=load_partition_table(), **metal)
    budget = {'H': 1e20, 'C': 1e23, 'N': 1e19, 'S': 1e18}
    start = equilibrium_atmosphere(budget, planet, **TIGHT)
    out = equilibrium_atmosphere_authoritative_O(
        budget | {'O': start['O_kg_total']}, planet, fO2_hint=4.0, random_seed=0, **TIGHT
    )
    assert out['fO2_shift_derived'] == pytest.approx(14.0, abs=1e-3)
    assert out['O_kg_total'] == pytest.approx(start['O_kg_total'], rel=1e-7)
    assert out['w_C_core'] == pytest.approx(start['w_C_core'], rel=1e-5)


@pytest.mark.parametrize('offset', [None, -5.0])
def test_the_second_start_does_not_take_the_last_pass_of_the_first(offset, monkeypatch):
    """After 30 passes the search with a settled metal starts at the offset of the caller: that
    of the guess, or the hint."""
    budget, planet = _alternating_metal()
    o_kg = equilibrium_atmosphere(budget, planet, **TIGHT)['O_kg_total']
    real, metal_starts = calsolve._warm_start_authoritative_O, []

    def search(target_d, ddict, hint, *args):
        if '_metal_D' not in ddict:  # not a search inside a pass
            metal_starts.append(hint)
        return real(target_d, ddict, hint, *args)

    monkeypatch.setattr(calsolve, '_warm_start_authoritative_O', search)
    guess = offset and dict.fromkeys(('H2O', 'CO2', 'N2', 'S2'), 1.0) | {'fO2_shift_IW': offset}
    out = equilibrium_atmosphere_authoritative_O(
        budget | {'O': o_kg}, planet, p_guess=guess, fO2_hint=0.0, nguess=2, **TIGHT
    )
    assert metal_starts == [offset or 0.0]
    assert out['O_kg_total'] == pytest.approx(o_kg, rel=1e-7)


def test_a_pass_that_finds_no_solution_starts_again_with_a_settled_metal(monkeypatch):
    """A pass without a search has only random draws; if they find no root, the metal settles."""
    budget = {'H': 6e20, 'C': 2e20, 'N': 1.6e20, 'S': 2e20}
    planet = _options(iw=-3.0, partition_table=load_partition_table(), **METAL)
    o_kg = equilibrium_atmosphere(budget, planet, **TIGHT)['O_kg_total']
    real_search, settled = calsolve._warm_start_authoritative_O, []
    real_settled = calsolve._settled_metal

    def search(target_d, ddict, *args):
        if '_metal_D' in ddict:
            raise RuntimeError('no start for this pass')
        return real_search(target_d, ddict, *args)

    def settle(*args):
        settled.append(real_settled(*args))
        return settled[-1]

    monkeypatch.setattr(calsolve, '_warm_start_authoritative_O', search)
    monkeypatch.setattr(calsolve, '_settled_metal', settle)
    out = equilibrium_atmosphere_authoritative_O(
        budget | {'O': o_kg}, planet, nguess=1, nsolve=5, random_seed=0, **TIGHT
    )
    assert len(settled) == 1
    assert out['fO2_shift_derived'] == pytest.approx(-3.0, abs=1e-4)


def _failed_check(outdict, ddict):
    """Stand-in for ``_check_h2_in_melt`` that refuses each state but those of a search."""
    if '_fO2_search' not in ddict:
        raise RuntimeError('the check of the melt fails')


@pytest.mark.parametrize(
    ('wrong', 'more', 'check', 'error'),
    [
        ({}, {}, _failed_check, 'the check of the melt fails'),
        ({'gravity': 0.0}, {'nsolve': 5}, None, 'Could not find solution'),
        ({'radius': math.inf}, {'nsolve': 5}, None, 'Could not find solution'),
        ({}, {'atol': math.nan, 'nsolve': 5}, None, 'Could not find solution'),
    ],
    ids=['check', 'gravity_0', 'radius_inf', 'atol_nan'],
)
def test_a_failed_check_or_a_wrong_input_gives_no_second_start(
    wrong, more, check, error, monkeypatch
):
    """Only a solve without a state starts again; other errors reach the caller unchanged."""
    budget = {'H': 6e20, 'C': 2e20, 'N': 1.6e20, 'S': 2e20}
    planet = _options(iw=-3.0, partition_table=load_partition_table(), **METAL)
    o_kg = equilibrium_atmosphere(budget, planet, **TIGHT)['O_kg_total']
    if check:
        monkeypatch.setattr(calsolve, '_check_h2_in_melt', check)
    monkeypatch.setattr(calsolve, '_settled_metal', lambda *a: pytest.fail('second start'))
    with pytest.raises(RuntimeError, match=error):
        equilibrium_atmosphere_authoritative_O(
            budget | {'O': o_kg}, planet | wrong, nguess=2, random_seed=0, **more, **TIGHT
        )


@pytest.mark.physics_invariant
@pytest.mark.parametrize('hint', [0.0, 4.0])
def test_a_settled_metal_keeps_its_state_beside_a_second_one(hint):
    """With the partition of this H-rich metal held, 2 offsets close the budgets: IW+0.34, where
    the metal settles, and IW+4.8. A search from a far hint finds the second one first."""
    metal = METAL | {'metal_mass': 2.9e23, 'P_eq': 41.7, 'T_eq': 4450.0, 'w_O_core': 0.0}
    planet = _options(3150.0, 1.0, 0.34, partition_table=load_partition_table(), **metal)
    budget = {'H': 1.23e23, 'C': 7e19, 'N': 7e19, 'S': 5e20}
    start = equilibrium_atmosphere(budget, planet, **TIGHT)
    out = equilibrium_atmosphere_authoritative_O(
        budget | {'O': start['O_kg_total']}, planet, fO2_hint=hint, nguess=1, **TIGHT
    )
    assert start['w_H_core'] > 0.25
    assert out['fO2_shift_derived'] == pytest.approx(0.34, abs=1e-4)
    assert out['w_H_core'] == pytest.approx(start['w_H_core'], rel=1e-5)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    ('element', 'o_per_kg'), [('S', 15.999 / 32.06), ('N', 23.9985 / 14.007)]
)
def test_a_budget_down_to_the_tolerance_below_the_lowest_one_has_a_state(element, o_per_kg):
    """An O balance closes to 10 kg at least, so the solve takes a budget 9 kg below the O of
    all S or N, and refuses one 11 kg below it."""
    budget, planet = dict.fromkeys('HCNS', 0.0) | {element: 1e5}, _options(1500.0)
    lowest = -1e5 * o_per_kg
    out = equilibrium_atmosphere_authoritative_O(budget | {'O': lowest - 9.0}, planet, **TIGHT)
    assert out['O_kg_total'] == pytest.approx(lowest, abs=0.5)
    assert abs(out['O_res']) == pytest.approx(9.0, abs=0.5)
    with pytest.raises(ValueError, match=r"target_d\['O'\] must be at least"):
        equilibrium_atmosphere_authoritative_O(budget | {'O': lowest - 11.0}, planet, **TIGHT)


@pytest.mark.physics_invariant
def test_a_guess_that_is_the_state_returns_at_a_tight_tolerance():
    """At rtol 1e-12 the search from a far hint cannot close, the offset of the guess can."""
    budget = {'H': 1e18, 'C': 1e17, 'N': 1e21, 'S': 1e20}
    metal = METAL | {
        'metal_mass': 1e24,
        'w_O_core': 0.0,
        'partition_table': _equal_d_table(1.0),
    }
    planet, tight = _options(1800.0, 0.5, -5.27, **metal), TIGHT | dict(rtol=1e-12, xtol=1e-12)
    start = equilibrium_atmosphere(budget, planet, **tight)
    guess = {g: start[g + '_bar'] for g in ('H2O', 'CO2', 'N2', 'S2')} | {'fO2_shift_IW': -5.27}
    out = equilibrium_atmosphere_authoritative_O(
        budget | {'O': start['O_kg_total']}, planet, p_guess=guess, nguess=2, **tight
    )
    assert start['O_kg_total'] < -1e21
    assert out['fO2_shift_derived'] == pytest.approx(-5.27, abs=1e-9)
    assert out['O_kg_total'] == pytest.approx(start['O_kg_total'], rel=1e-11)


@pytest.mark.parametrize(
    ('guess', 'start'), [(None, 4.0), ({'fO2_shift_IW': -3.0}, -3.0), ({'H2O': 1.0}, 4.0)]
)
def test_the_search_of_a_settled_metal_starts_at_the_offset_of_the_guess(
    guess, start, monkeypatch
):
    """Without an offset in the guess it starts at the hint."""

    def search(_target, _options, hint, *_args):
        raise RuntimeError(f'start at {hint}')

    monkeypatch.setattr(calsolve, '_warm_start_authoritative_O', search)
    names = ('hide_warnings', 'rtol', 'atol', 'xtol', 'nsolve', 'p_guess_max', 'random_seed')
    kwargs = dict.fromkeys(names) | {'fO2_hint': 4.0, 'p_guess': guess}
    with pytest.raises(RuntimeError, match=f'start at {start}$'):
        calsolve._settled_metal({}, {}, kwargs)


@pytest.mark.physics_invariant
def test_a_trial_offset_of_a_metal_gives_no_warning_about_its_state(monkeypatch):
    """The state at IW+4 has a C law above its maximum, laws outside their range and a large
    FeO exchange. As a trial of a search it must not say so, nor use the warnings up."""
    warned = set()
    monkeypatch.setattr(calsolve, '_METAL_WARNED', warned)
    budget = {'H': 1e18, 'C': 2e21, 'N': 5e22, 'S': 5e21}
    planet = _options(1700.0, 1.0, 4.0, partition_table=load_partition_table(), **METAL)
    of_state = {'range', 'states', 'exchange'}
    for trial, kinds in (({'_fO2_search': True}, set()), ({}, of_state)):
        out = equilibrium_atmosphere(budget, planet | trial, **TIGHT)
        assert out['P_surf'] > 5000.0
        assert {kind for _, kind in warned} & of_state == kinds


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    ('budget', 'temp', 'melt', 'iw', 'resolved'),
    [
        ((6e20, 2e20, 1.6e20, 2e20), 2173.0, 1.0, 1.0, True),
        ((1e18, 1e17, 1e22, 1e20), 1700.0, 0.1, -5.0, True),
        ((0.0, 0.0, 1e21, 0.0), 1500.0, 1.0, -8.0, True),
        ((0.0, 0.0, 1e21, 1e21), 1500.0, 1.0, -8.0, True),
        ((0.0, 0.0, 2e17, 0.0), 3100.0, 1.0, -9.0, False),
        ((0.0, 0.0, 2e20, 0.0), 1800.0, 1.0, -11.0, False),
        ((0.0, 0.0, 1e19, 0.0), 2500.0, 1.0, -10.0, False),
        ((0.0, 0.0, 0.0, 1e19), 1500.0, 1.0, -8.0, False),
    ],
    ids=['above_0', 'below_0', 'n', 'n_and_s', 'n_iw_9', 'n_iw_11', 'n_iw_10', 's'],
)
def test_the_sensitivity_is_the_slope_of_the_budget_or_none(budget, temp, melt, iw, resolved):
    """The slope of a separate O count between 2 offsets, over the O of the silicate plus a
    budget above 0. Below 1e-8 round-off is a part of the difference in the solve: NaN.

    The count takes the ions as all S and N less what gas and N2 molecules hold, so it keeps
    its digits where the melt holds nearly everything.
    """
    budget, planet = dict(zip('HCNS', budget)), _options(temp, melt, iw)
    melt_kg = melt * planet['M_mantle']

    def count(f):
        out = equilibrium_atmosphere(budget, planet | {'fO2_shift_IW': f}, **TIGHT)
        n2 = SolubilityN2('dasgupta').dasgupta_parts(out['N2_bar'], out['P_surf'], temp, f)[1]
        no_ion = 15.999 / 32.06 * out['S_kg_atm']
        no_ion += 1.5 * 15.999 / 14.007 * (out['N_kg_atm'] + 1e-6 * n2 * melt_kg)
        return out['O_kg_atm'] + out['O_kg_liquid'] + no_ion

    start = equilibrium_atmosphere(budget, planet, **TIGHT)
    size = _tolerance(start, start['O_kg_total'], 1.0)
    slope = (count(iw + 0.01) - count(iw - 0.01)) / 0.02 / size
    out = equilibrium_atmosphere_authoritative_O(
        budget | {'O': start['O_kg_total']}, planet, fO2_hint=iw, nguess=1, **TIGHT
    )
    assert (slope > 1e-8) == resolved
    if resolved:
        assert out['dlnO_dlog10fO2'] == pytest.approx(slope, rel=1e-3)
        assert 0.0 < out['fO2_shift_uncertainty'] < 1e-3
    else:
        assert math.isnan(out['dlnO_dlog10fO2']) and out['fO2_shift_uncertainty'] == math.inf


@pytest.mark.parametrize(
    'rtol',
    [math.nan, math.inf, -0.1, True, None, '1e-5', pytest.param(10**400, id='over_float')],
)
@pytest.mark.parametrize(
    'solve', [equilibrium_atmosphere, equilibrium_atmosphere_authoritative_O]
)
def test_a_tolerance_that_is_no_finite_number_from_0_is_refused(solve, rtol):
    """An infinite one lets each budget pass, NaN hides a negative one."""
    for h_kg in (6e20, -6e20):
        budget = {'H': h_kg, 'C': 2e20, 'N': 1.6e20, 'S': 2e20, 'O': -1e24}
        with pytest.raises(ValueError, match='rtol must be'):
            solve(budget, _options(), **TIGHT | {'rtol': rtol})


@pytest.mark.physics_invariant
def test_a_tolerance_of_0_leaves_the_smallest_error_of_10_kg():
    """Budgets of 1000 kg close at ``rtol`` 0, because each balance may miss 10 kg."""
    budget = dict.fromkeys('HCNS', 1e3)
    out = equilibrium_atmosphere(budget, _options(), **TIGHT | {'rtol': 0.0})
    assert not out['fallback']
    for e in 'HCNS':
        held = out[e + '_kg_atm'] + out[e + '_kg_liquid']
        assert held == pytest.approx(1e3, abs=10.0)


@pytest.mark.physics_invariant
def test_a_part_that_the_setting_leaves_out_has_no_effect_beyond_the_float_range():
    """exp() of the nitride law overflows at a trial offset; the O residual stays a number."""
    trial, target = np.array([1.0, 1.0, 1.0, 0.1, -500.0]), dict.fromkeys('HCNSO', 1e20)
    pin = dict(zip(('H2O', 'CO2', 'N2', 'S2'), trial[:4]))
    with np.errstate(over='ignore'):
        for law, per_s in (('none', 0.0), ('sulfide', mo.O_PER_SULFIDE_S)):
            planet = _options(1500.0, melt_oxygen=law)
            held = calsolve._dissolved_mass(pin, -500.0, planet)
            assert held['N_nitride'] == math.inf
            assert held['O_from_silicate'] == pytest.approx(per_s * held['S'], rel=1e-12)
            residual = func_authoritative_O(trial, planet, target)[4]
            gas = calsolve._atmosphere_mass(pin, -500.0, planet)['O']
            want = gas + held['O'] - per_s * held['S'] - 1e20
            assert residual == pytest.approx(want, rel=1e-12) and math.isfinite(residual)


@pytest.mark.parametrize('melt', [0.0, 1.0], ids=['no_melt', 'melt'])
@pytest.mark.parametrize('law', [None, 'typo', '', ['sulfide'], math.nan])
def test_the_mass_functions_refuse_an_unknown_setting(law, melt):
    """As both solves do, also where no melt is left. Without the key the default counts."""
    pin = {'H2O': 10.0, 'CO2': 10.0, 'N2': 1.0, 'S2': 1.0}
    planet, target = _options(melt=melt), dict.fromkeys(element_list_chnos, 1e20)
    default = dissolved_mass(pin, planet)['O_from_silicate']
    named = dissolved_mass(pin, planet | {'melt_oxygen': mo.DEFAULT_MELT_OXYGEN})
    assert default == named['O_from_silicate'] and (default > 0.0) == (melt > 0.0)
    planet['melt_oxygen'] = law
    with pytest.raises(ValueError, match='melt_oxygen must be one of'):
        dissolved_mass(pin, planet)
    with pytest.raises(ValueError, match='melt_oxygen must be one of'):
        func_authoritative_O([10.0, 10.0, 1.0, 1.0, 0.0], planet, target)


@pytest.mark.parametrize('law', [None, 'typo'])
def test_a_metal_solve_refuses_an_unknown_setting_before_the_first_pass(law, monkeypatch):
    """The metal partition is not evaluated."""
    monkeypatch.setattr(calsolve, 'mass_D', lambda *a, **k: pytest.fail('a metal pass ran'))
    planet = _options(melt_oxygen=law, partition_table=load_partition_table(), **METAL)
    budget = {'H': 6e20, 'C': 2e20, 'N': 1.6e20, 'S': 2e20, 'O': 1e21}
    for solve in (equilibrium_atmosphere, equilibrium_atmosphere_authoritative_O):
        with pytest.raises(ValueError, match='melt_oxygen must be one of'):
            solve(budget, planet, **TIGHT)


# S and N in the melt [wt%], IW offset [dex] and elements above their limits at 1700 K
OVERFULL = {
    's_only': (0.6, 0.0, 0.0, 'S'),
    'n_only': (0.0, 12.0, -8.0, 'N'),
    'n_with_little_s': (0.1, 12.0, -8.0, 'N'),
    'neither': (0.2, 1.0, -6.0, ''),
}


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    ('name', 'metal'),
    [(name, False) for name in OVERFULL] + [('s_only', True), ('neither', True)],
)
def test_1_element_over_its_limit_marks_the_melt(name, metal, caplog):
    """The mark, the warnings and the contents agree with limits that are written here."""
    temp = 1700.0
    s, n, iw, over = OVERFULL[name]
    planet = _options(temp, 0.1, iw)
    melt_kg = 0.1 * planet['M_mantle']
    # the melt holds almost all S and N, so the budget is the content of the melt
    budget = {'H': 1e18, 'C': 1e17, 'N': 0.01 * n * melt_kg, 'S': 0.01 * s * melt_kg}
    if metal:
        table = load_partition_table()
        planet |= dict(partition_table=table, **METAL) | {'metal_mass': 1e18}
    with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
        out = equilibrium_atmosphere(budget, planet, **TIGHT)
    lines = [r.getMessage() for r in caplog.records if 'melt_overfull = 1' in r.getMessage()]
    assert out['melt_overfull'] == int(bool(over)) and len(lines) == len(over)
    assert all(f' wt% {e} at {temp:.0f} K' in line for e, line in zip(over, lines))
    # wt%; that of S from Eqs. 15 and 29 of Thomas & Wood, see below
    limit = {'N': 9.5, 'S': 0.40 if iw == 0.0 else 10.0}
    for e in 'SN':
        held = 100 * out[e + '_kg_liquid'] / melt_kg
        assert (held > limit[e]) == (e in over)
        assert out[e + '_ppmw_melt'] == pytest.approx(1e4 * held, rel=1e-9)
    assert out['N_ppmw_limit'] == pytest.approx(9.5e4, rel=1e-12)


@pytest.mark.physics_invariant
def test_the_mark_starts_above_the_limit():
    """A melt at the N limit has no mark, a melt with the next larger content has one."""
    planet = _options(1700.0, 1.0, -8.0, melt_oxygen='none', M_mantle=1e6)
    masses = dict.fromkeys(('S', 'N_nitride', 'O_from_silicate'), 0.0)
    limit = 9.5e4
    for n_kg, mark in ((limit, 0), (np.nextafter(limit, np.inf), 1)):
        out = {'P_surf': 100.0, 'O_kg_total': 0.0}
        calsolve._add_melt_content(out, masses | {'N': n_kg}, -8.0, planet)
        assert out['N_ppmw_melt'] == n_kg  # 1 kg is 1 ppmw of this melt
        assert out['N_ppmw_limit'] == limit and out['melt_overfull'] == mark


@pytest.mark.physics_invariant
def test_s_and_n_cannot_replace_more_o_than_the_silicate_has():
    """At 3500 K and IW-8 the S law of reduced melts passes 100 wt%: the O of the melt ends it."""
    atoms = {'SiO2': (1, 2, 28.085), 'TiO2': (1, 2, 47.867), 'Al2O3': (2, 3, 26.982)}
    atoms |= {'FeO': (1, 1, 55.845), 'MgO': (1, 1, 24.305), 'CaO': (1, 1, 40.078)}
    atoms |= {'Na2O': (2, 1, 22.990)}
    share = {ox: o * 15.999 / (m * metal + o * 15.999) for ox, (m, o, metal) in atoms.items()}
    o_silicate = sum(KLB1[ox] * share[ox] for ox in KLB1) / sum(KLB1.values())
    assert o_silicate == pytest.approx(0.442, abs=5e-4)

    planet = _options(3500.0, 0.01, -8.0)
    melt_kg = 0.01 * planet['M_mantle']
    for s, n, full in ((0.6, 0.05, 0), (0.8, 0.05, 1), (0.92, 0.0, 1)):
        budget = {'H': 1e18, 'C': 1e17, 'N': n * melt_kg, 'S': s * melt_kg}
        out = equilibrium_atmosphere(budget, planet, **TIGHT)
        used = out['O_kg_from_silicate'] / melt_kg
        assert (used > o_silicate) == bool(full) == bool(out['melt_overfull'])
        beside_n = o_silicate - 1.5 * 15.999 / 14.007 * out['N_kg_nitride'] / melt_kg
        room = beside_n * 32.06 / 15.999
        assert out['S_ppmw_limit'] == pytest.approx(1e6 * room, rel=1e-3)
        assert out['N_ppmw_limit'] == pytest.approx(9.5e4, rel=1e-12)
        assert out['N_ppmw_melt'] < out['N_ppmw_limit']


def test_a_bracket_with_an_infinite_end_is_halved(monkeypatch):
    """Without O from budget and silicate on one side the measure is infinite: no solve is lost.

    The gas holds ``10**(f + 3)`` kg of O. The silicate gives ``10**(5 - f)`` kg up to IW+1.9
    and none above it, so the 2 masses are equal at IW+1.
    """
    calls = []

    def solve(target, planet, **kw):
        f = planet['fO2_shift_IW']
        calls.append(f)
        assert math.isfinite(f)
        given = 0.0 if f > 1.9 else 10.0 ** (5.0 - f)
        gas = dict.fromkeys(('H2O_bar', 'CO2_bar', 'N2_bar', 'S2_bar'), 1.0)
        held = 10.0 ** (f + 3.0)
        return gas | {'O_kg_atm': held, 'O_kg_liquid': 0.0, 'O_kg_from_silicate': given}

    monkeypatch.setattr(calsolve, 'equilibrium_atmosphere', solve)
    target = {'H': 1e20, 'C': 0.0, 'N': 0.0, 'S': 1e20, 'O': 0.0}
    x = calsolve._warm_start_authoritative_O(target, _options(), 4.0, {'rtol': 1e-8}, None)
    assert x[4] == pytest.approx(1.0, abs=1e-6)  # 10**(f + 3) = 10**(5 - f)
    assert calls[:4] == [4.0, 2.0, 0.0, 1.0]  # infinite at 4 and 2, so 1 is the middle
    assert len(calls) < 30
