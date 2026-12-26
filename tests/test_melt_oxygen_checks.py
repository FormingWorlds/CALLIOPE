"""Tests for what a solve with O from the silicate accepts, refuses and marks.

The source is `src/calliope/solve.py`.

- Acceptance: the O residual of a state is judged against the size of that same state, on both
  sides of the tolerance, also where a primary without a budget is set to 0.
- Round trips where the volatiles hold 5 to 20 decades less O than the silicate gives, and the
  budget that a solve at a given fO2 returns at its lowest value.
- A part that the setting leaves out has no effect, also at a trial pressure beyond the float
  range.
- Error contract of the setting in the public mass functions.
- Marks of a melt over 1 limit, at a limit, and with more S and N than its silicate has O for.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import logging
import math

import numpy as np
import pytest
from test_melt_oxygen_solve import SETTINGS, TIGHT, _count_o, _options

from calliope import melt_oxygen as mo
from calliope import solve as calsolve
from calliope.constants import element_list_chnos, molar_mass
from calliope.metal import KLB1, load_partition_table
from calliope.solve import (
    dissolved_mass,
    equilibrium_atmosphere,
    equilibrium_atmosphere_authoritative_O,
    func_authoritative_O,
)

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(120)]

METAL = dict(metal_mass=1.9e24, P_eq=40.0, T_eq=3500.0, dIW_eq=-2.0, dIW_eq_mode='parameter')
METAL |= dict(O_mode_core='fixed', w_O_core=0.03, Si_mode_core='fixed', w_Si_core=0.0)


@pytest.fixture(autouse=True)
def _new_process_warnings(monkeypatch):
    """Give each test the warnings of a new process."""
    monkeypatch.setattr(calsolve, '_OVERFULL_WARNED', set())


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
    try:
        out = equilibrium_atmosphere_authoritative_O(
            budget, _options(temp, **more), p_guess=guess, opt_solver=False, **kw
        )
    except RuntimeError:
        return  # no state is an answer too, a state that misses its budget is not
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
    ('budget', 'temp', 'iw'),
    [
        ({'H': 0.0, 'C': 0.0, 'N': 1e19, 'S': 0.0}, 1500.0, -6.0),
        ({'H': 0.0, 'C': 0.0, 'N': 1e21, 'S': 0.0}, 1500.0, -8.0),
        ({'H': 0.0, 'C': 0.0, 'N': 1e21, 'S': 1e21}, 1500.0, -8.0),
        ({'H': 1e6, 'C': 1e6, 'N': 1e21, 'S': 1e21}, 1500.0, -8.0),
        ({'H': 0.0, 'C': 0.0, 'N': 0.0, 'S': 1e19}, 1500.0, -8.0),
        ({'H': 0.0, 'C': 0.0, 'N': 0.0, 'S': 1.1e21}, 1500.0, -10.0),
        ({'H': 0.0, 'C': 0.0, 'N': 0.0, 'S': 1e20}, 1500.0, -4.0),
    ],
    ids=['n_trace', 'n', 'n_and_s', 'trace_h_and_c', 's', 's_iw_10', 's_iw_4'],
)
def test_the_budget_of_a_melt_with_almost_all_s_and_n_returns_a_state(budget, temp, iw):
    """The volatiles hold 14 to 20 decades less O than the silicate gives; 1 attempt is enough.

    The gas then no longer changes the budget, so S alone cannot fix the offset: the solve says so.
    """
    planet = _options(temp, 1.0, iw)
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


@pytest.mark.physics_invariant
def test_a_metal_and_a_budget_below_0_return_the_offset():
    """The first metal partition holds other S and N, where no offset has this O budget."""
    budget = {'H': 1e18, 'C': 1e17, 'N': 1e21, 'S': 1e20}
    planet = _options(2173.0, 1.0, -8.0, partition_table=load_partition_table(), **METAL)
    start = equilibrium_atmosphere(budget, planet, **TIGHT)
    assert start['O_kg_total'] < -2e20
    kw = TIGHT | dict(random_seed=0, nguess=5)
    for hint in (-6.0, 0.0):
        out = equilibrium_atmosphere_authoritative_O(
            budget | {'O': start['O_kg_total']}, planet, fO2_hint=hint, **kw
        )
        assert out['O_kg_total'] == pytest.approx(start['O_kg_total'], rel=1e-7)
        assert out['fO2_shift_derived'] == pytest.approx(
            -8.0, abs=max(1e-3, 2 * out['fO2_shift_uncertainty'])
        )


@pytest.mark.physics_invariant
def test_a_part_that_the_setting_leaves_out_has_no_effect_beyond_the_float_range():
    """exp() of the nitride law overflows at a trial offset; the O residual stays a number."""
    trial, target = np.array([1.0, 1.0, 1.0, 0.1, -500.0]), dict.fromkeys('HCNSO', 1e20)
    pin = dict(zip(('H2O', 'CO2', 'N2', 'S2'), trial[:4]))
    with np.errstate(over='ignore'):
        for law, per_s in (('none', 0.0), ('sulfide', mo.O_PER_SULFIDE_S)):
            planet = _options(1500.0, melt_oxygen=law)
            assert calsolve._dissolved_mass(pin, -500.0, planet)['N_nitride'] == math.inf
            held = calsolve._dissolved_mass(pin, -500.0, planet)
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


# S and N of the melt [wt%], temperature [K] and offset, and the elements over their limit
OVERFULL = {
    's_only': (0.6, 0.0, 1700.0, 0.0, 'S'),
    'n_only': (0.0, 12.0, 1700.0, -8.0, 'N'),
    'n_with_little_s': (0.1, 12.0, 1700.0, -8.0, 'N'),
    'neither': (0.2, 1.0, 1700.0, -6.0, ''),
}


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    ('name', 'metal'),
    [(name, False) for name in OVERFULL] + [('s_only', True), ('neither', True)],
)
def test_1_element_over_its_limit_marks_the_melt(name, metal, caplog):
    """The mark, the warnings and the contents agree with limits that are written here."""
    s, n, temp, iw, over = OVERFULL[name]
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
def test_the_mark_starts_above_the_limit(monkeypatch):
    """A content equal to the limit is no mark, the next number above it is one."""
    planet = _options(1700.0, 0.1, -8.0) | {'melt_oxygen': 'none'}
    content = 1e-6 * 9.5e4 * planet['M_mantle'] * 0.1
    masses = {'S': 0.0, 'N': content, 'N_nitride': content, 'O_from_silicate': 0.0}
    marks = {}
    for name, n_kg in (('at', content), ('above', np.nextafter(content, np.inf) * (1 + 1e-15))):
        out = {'P_surf': 100.0, 'O_kg_total': 0.0}
        calsolve._add_melt_content(out, masses | {'N': n_kg}, -8.0, planet)
        marks[name] = out['melt_overfull'], out['N_ppmw_melt']
    assert marks['at'] == (0, pytest.approx(9.5e4, rel=1e-12))
    assert marks['above'][0] == 1 and marks['above'][1] > 9.5e4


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


@pytest.mark.parametrize('law', SETTINGS)
def test_a_bracket_with_an_infinite_end_is_halved(law, monkeypatch):
    """Without O from budget and silicate on one side the measure is infinite: no solve is lost.

    The volatiles hold ``10**(f - 2)`` kg of O at the offset f, and the silicate gives O only
    below IW+1.9, so the root for a budget of 0 lies at the edge.
    """
    calls = []

    def solve(target, planet, **kw):
        f = planet['fO2_shift_IW']
        calls.append(f)
        assert math.isfinite(f)
        given = 0.0 if f > 1.9 else 10.0 ** (5.0 - f)
        gas = dict.fromkeys(('H2O_bar', 'CO2_bar', 'N2_bar', 'S2_bar'), 1.0)
        held = 10.0 ** (f + 3.0)
        return gas | {
            'O_kg_atm': held,
            'O_kg_liquid': 0.0,
            'O_kg_total': held - given,
            'O_kg_from_silicate': given,
        }

    monkeypatch.setattr(calsolve, 'equilibrium_atmosphere', solve)
    target = {'H': 1e20, 'C': 0.0, 'N': 0.0, 'S': 1e20, 'O': 0.0}
    planet = _options(melt_oxygen=law)
    x = calsolve._warm_start_authoritative_O(target, planet, 4.0, {'rtol': 1e-8}, None)
    assert x[4] == pytest.approx(1.0, abs=1e-6)  # 10**(f + 3) = 10**(5 - f)
    assert len(calls) < 30
