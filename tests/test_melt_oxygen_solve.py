"""Tests for the O from the silicate in `src/calliope/solve.py` (``ddict['melt_oxygen']``).

- Reference pins: the O of the gas after full crystallization in closed form, and the fO2 of 4
  planets against a separate search with an atom count that is written here.
- Conservation: ``O_kg_total`` is the O of gas and dissolved H2O, CO2 and CO, less 1 O per S
  and 1.5 O per nitride N of the melt, with and without a metal.
- 'none' gives the numbers of the code without the 2 terms
  (`tests/data/no_melt_oxygen_reference.npz`), and the solve at a given fO2 has the same state
  with each setting.
- Error contract: an unknown setting, and an O budget below the lowest one, stop the solve
  before the search.
- Marks and warnings of a melt with more S or N than it can hold.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import logging
import math
import platform
import re
from pathlib import Path

import numpy as np
import pytest
import scipy
from scipy.optimize import brentq
from test_metal_solve import _metal

from calliope import melt_oxygen as mo
from calliope import solve as calsolve
from calliope.constants import molar_mass, volatile_species
from calliope.metal import load_partition_table
from calliope.solubility import SolubilityN2
from calliope.solve import (
    equilibrium_atmosphere,
    equilibrium_atmosphere_authoritative_O,
)

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(120)]

REFERENCE = Path(__file__).parent / 'data' / 'no_melt_oxygen_reference.npz'
MASS = {k: 1e3 * v for k, v in molar_mass.items()}  # g/mol, rounded for each species
TIGHT = dict(rtol=1e-8, xtol=1e-10, print_result=False, opt_solver=False)
# setting -> O atoms from the silicate per S and per nitride N of the melt
ATOMS = {'none': (0.0, 0.0), 'sulfide': (1.0, 0.0), 'sulfide_nitride': (1.0, 1.5)}
SETTINGS = tuple(ATOMS)
EARTH = {'M_mantle': 4.03e24, 'gravity': 9.81, 'radius': 6.371e6}
# 4 planets of a model grid: mass [Earth masses], core fraction, H, C, N, S [ppmw of the
# mantle] and the IW offset at the start. The first tests the S term, the second the N term.
PLANETS = {
    'sulfur_rich': (0.764, 0.526, 4250.0, 106.0, 13.9, 2650.0, 1.88),
    'nitrogen_rich_reduced': (2.24, 0.298, 264.0, 155.0, 3970.0, 435.0, -3.23),
    'nitrogen_rich_hydrogen_gas': (2.91, 0.165, 1550.0, 19.5, 5410.0, 25.3, -4.70),
    'sulfur_and_nitrogen_1_percent': (0.7, 0.7, 10.0, 10.0, 1e4, 1e4, -6.0),
}
RIGHT = mo.O_PER_SULFIDE_S, mo.O_PER_NITRIDE_N
# faults of the 2 terms: O [kg/kg] per S and per nitride N, and whether all N counts
FAULTS = {
    'wrong_sign': (-RIGHT[0], -RIGHT[1], False),
    'one_o_per_n': (RIGHT[0], RIGHT[1] / 1.5, False),
    'moles_for_mass': (1.0, 1.5, False),
    'no_nitride': (RIGHT[0], 0.0, False),
    'no_sulfide': (0.0, RIGHT[1], False),
    'counted_twice': (2 * RIGHT[0], 2 * RIGHT[1], False),
    'all_n_as_nitride': (*RIGHT, True),
    'no_term': (0.0, 0.0, False),
}


@pytest.fixture(autouse=True)
def _new_process_warnings(monkeypatch):
    """Give each test the warnings of a new process."""
    monkeypatch.setattr(calsolve, '_OVERFULL_WARNED', set())


def _options(temp=2173.0, melt=1.0, iw=0.0, **more):
    """Coupler options of a planet with the size of Earth, all 11 species and no noble gas."""
    planet = {s + '_included': 1 for s in volatile_species}
    planet.update(EARTH, T_magma=temp, Phi_global=melt, fO2_shift_IW=iw)
    return planet | more


def _planet(row, temp, melt):
    """Options and H, C, N, S budgets [kg] of a row of ``PLANETS``."""
    mass, core, *ppmw, iw = row
    radius = 1.13 * (1.07 - 0.21 * core) * mass ** (1 / 3.7) * 6.371e6
    size = dict(M_mantle=mass * 5.9722e24 * (1 - core), radius=radius)
    size['gravity'] = 6.6743e-11 * mass * 5.9722e24 / radius**2
    budget = {e: 1e-6 * x * size['M_mantle'] for e, x in zip('HCNS', ppmw)}
    return _options(temp, melt, iw, **size), budget


def _nitride(out, planet, iw):
    """Nitride N of the melt [mol], from the pressures and the law of Dasgupta et al. (2022)."""
    p_tot = sum(out[s + '_bar'] for s in volatile_species)
    ppmw = (out['N2_bar'] / 1e4) ** 0.5 * math.exp(
        5908.0 * (p_tot / 1e4) ** 0.5 / planet['T_magma'] - 1.6 * iw
    )
    return 1e-3 * ppmw * planet['M_mantle'] * planet['Phi_global'] / MASS['N']


def _count_o(out, planet, iw, per_s=1.0, per_n=1.5):
    """O of gas and melt [mol], less ``per_s`` for each S and ``per_n`` for each nitride N.

    From the pressures; it uses no element sum and no gas mass of the solve.
    """
    atoms = {
        s: {e: int(n or 1) for e, n in re.findall(r'([HCNOS])(\d*)', s)}
        for s in volatile_species
    }
    p = {s: out[s + '_bar'] for s in atoms}
    p_tot = sum(p.values())
    mean = sum(p[s] * MASS[s] for s in p) / p_tot
    mol_per_bar = 1e5 * 4 * math.pi * planet['radius'] ** 2 / planet['gravity'] / (1e-3 * mean)
    gas = mol_per_bar * sum(p[s] * a.get('O', 0) for s, a in atoms.items())
    kg = {s: out[s + '_kg_liquid'] for s in ('H2O', 'CO2', 'CO', 'S2')}
    melt = sum(1e3 * kg[s] / MASS[s] * atoms[s]['O'] for s in ('H2O', 'CO2', 'CO'))
    sulfide = 1e3 * kg['S2'] / MASS['S']
    return gas + melt - per_s * sulfide - per_n * _nitride(out, planet, iw)


def _plant(monkeypatch, fault):
    """Put 1 of ``FAULTS`` into the default setting."""
    per_s, per_n, all_n = FAULTS[fault]
    monkeypatch.setitem(mo.MELT_OXYGEN, 'sulfide_nitride', (per_s, per_n))
    if all_n:
        parts = SolubilityN2.dasgupta_parts
        monkeypatch.setattr(
            SolubilityN2, 'dasgupta_parts', lambda self, *a: (sum(parts(self, *a)), 0.0)
        )


def _o_after_freezing(budget, iw):
    """O of the gas [mol] once a molten planet holds no melt: of the code, and in closed form."""
    hot = _options(iw=iw)
    start = equilibrium_atmosphere(budget, hot, **TIGHT)
    want = _count_o(start, hot, iw)
    cold = hot | {'Phi_global': 0.0}
    end = equilibrium_atmosphere_authoritative_O(
        budget | {'O': start['O_kg_total']}, cold, fO2_hint=iw, random_seed=1, nguess=5, **TIGHT
    )
    assert end['O_kg_liquid'] == end['O_kg_from_silicate'] == 0.0
    return _count_o(end, cold, end['fO2_shift_derived']), want, start


# IW offset, S and N [kg] of a molten Earth with 6e20 kg H and 2e20 kg C
FREEZE = (
    (0.0, 8e20, 8e18),
    (-2.0, 8e20, 8e18),
    (-3.0, 8e20, 8e19),
    (-3.0, 2e20, 1.6e20),
    (1.0, 4e21, 8e18),
    (-1.0, 3e21, 3e20),
)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_gas_after_full_crystallization_has_the_o_of_the_closed_form(
    validation_plot, legend_clear
):
    """No melt, so no sulfide and no nitride: O of the gas = O of the volatiles - S - 1.5 N."""
    code, want, gone = [], [], []
    for iw, s, n in FREEZE:
        got, exact, start = _o_after_freezing({'H': 6e20, 'C': 2e20, 'N': n, 'S': s}, iw)
        assert got == pytest.approx(exact, rel=1e-6)
        code.append(got)
        want.append(exact)
        gone.append(1e3 * (start['O_kg_atm'] + start['O_kg_liquid']) / MASS['O'])
    # the 2 terms take 3 % to 38 % of the O here, so a code without them cannot pass
    share = 1.0 - np.array(want) / np.array(gone)
    assert share.min() > 0.02 and share.max() > 0.3

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        x = np.arange(len(FREEZE))
        ax.plot(
            x, np.array(gone) / 1e22, 'x', color='C1', label='no O goes back to the silicate'
        )
        ax.plot(
            x, np.array(want) / 1e22, 's', ms=12, mfc='none', color='C0', label='closed form'
        )
        ax.plot(x, np.array(code) / 1e22, 'o', ms=5, color='C2', label='code')
        names = [f'IW{iw:+.0f}\n{s / 1e20:.0f}, {n / 1e20:.2g}' for iw, s, n in FREEZE]
        ax.set_xticks(x, names, fontsize='small')
        ax.set(
            xlabel='start: offset; S, N [$10^{20}$ kg]', ylabel='O of the gas [$10^{22}$ mol]'
        )
        ax.set_ylim(0.0, 1.45 * max(gone) / 1e22)
        ax.minorticks_off()
        ax.legend(loc='upper left')
        fig.tight_layout()
        return fig

    legend_clear(figure())
    validation_plot(figure, 'melt_oxygen_freeze')


@pytest.mark.physics_invariant
@pytest.mark.parametrize('fault', FAULTS)
def test_the_closed_form_finds_each_fault_of_the_2_terms(fault, monkeypatch):
    """Each fault moves the O of the gas by more than 100 times the limit of the closed form."""
    budget = {'H': 6e20, 'C': 2e20, 'N': 1.6e20, 'S': 2e20}
    got, want, _ = _o_after_freezing(budget, -3.0)
    assert got == pytest.approx(want, rel=1e-6)
    _plant(monkeypatch, fault)
    try:
        got, want, _ = _o_after_freezing(budget, -3.0)
    except (RuntimeError, ValueError):
        return  # the fault leaves no state with the O budget
    assert abs(got / want - 1.0) > 1e-4


def _free_offset(name, melt, temp, law='sulfide_nitride'):
    """IW offset [dex] at the O budget [kg] of the molten start, from the code."""
    row = PLANETS[name]
    hot, budget = _planet(row, 2173.0, 1.0)
    held = equilibrium_atmosphere(budget, hot | {'melt_oxygen': law}, **TIGHT)['O_kg_total']
    planet = _planet(row, temp, melt)[0] | {'melt_oxygen': law}
    out = equilibrium_atmosphere_authoritative_O(
        budget | {'O': held}, planet, fO2_hint=row[-1], random_seed=1, **TIGHT
    )
    return out['fO2_shift_derived'], held


def _separate_offset(name, melt, temp):
    """The same offset [dex] from solves at a given fO2, the atom count and a 1-D search."""
    row = PLANETS[name]
    hot, budget = _planet(row, 2173.0, 1.0)
    held = _count_o(equilibrium_atmosphere(budget, hot, **TIGHT), hot, row[-1])
    planet, _ = _planet(row, temp, melt)

    def more_o(iw):
        out = equilibrium_atmosphere(budget, planet | {'fO2_shift_IW': iw}, **TIGHT)
        return (_count_o(out, planet, iw) - held) / 1e20

    low = high = row[-1]
    while more_o(low) > 0.0:
        low -= 0.5
    while more_o(high) < 0.0:
        high += 0.5
    return brentq(more_o, low, high, xtol=1e-9)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_offset_of_4_planets_matches_a_separate_search(validation_plot, legend_clear):
    """A molten planet freezes to 30 % and 5 % melt at a constant O budget: 0.001 dex."""
    path = ((0.3, 2000.0), (0.05, 1750.0))
    code, want, off, budgets = {}, {}, {}, []
    for name, row in PLANETS.items():
        code[name], want[name], off[name] = [], [row[-1]], [row[-1]]
        for state in path:
            offset, held = _free_offset(name, *state)
            code[name].append(offset)
            budgets.append(held)
            want[name].append(_separate_offset(name, *state))
            off[name].append(_free_offset(name, *state, law='none')[0])
        assert code[name] == pytest.approx(want[name][1:], abs=1e-3), name
    assert min(budgets) < 0.0 < max(budgets)  # both signs of the O budget
    # without the 2 terms the S-rich planet and the N-rich ones end 0.4 dex or more away
    assert sum(abs(off[name][-1] - want[name][-1]) > 0.4 for name in PLANETS) == 4

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        x = [1.0, *(melt for melt, _ in path)]
        for k, name in enumerate(PLANETS):
            ax.plot(x, want[name], '-', color=f'C{k}')
            ax.plot(x, off[name], ':', color=f'C{k}')
            ax.plot(x[1:], code[name], 'o', color=f'C{k}')
        for style, label in (
            ('-', 'separate search with an atom count'),
            ('o', 'code'),
            (':', "code with melt_oxygen = 'none'"),
        ):
            ax.plot([], [], style, color=plt.rcParams['text.color'], alpha=0.6, label=label)
        ax.set(xscale='log', xlabel='melt fraction', xlim=(1.2, 0.04), ylim=(-9.0, 9.5))
        ax.set_xticks(x, [f'{v:g}' for v in x])
        ax.minorticks_off()
        ax.set_ylabel(r'oxygen fugacity [$\Delta$IW]')
        ax.legend(loc='upper left', fontsize='small')
        fig.tight_layout()
        return fig

    legend_clear(figure())
    validation_plot(figure, 'melt_oxygen_planets')


@pytest.mark.physics_invariant
@pytest.mark.parametrize('fault', FAULTS)
def test_the_offset_finds_each_fault_of_the_2_terms(fault, monkeypatch):
    """The S-rich planet or the N-rich planet at 5 % melt moves by more than 0.05 dex."""
    states = [(name, 0.05, 1750.0) for name in ('sulfur_rich', 'nitrogen_rich_reduced')]
    want = [_separate_offset(*state) for state in states]
    assert [_free_offset(*state)[0] for state in states] == pytest.approx(want, abs=1e-3)
    _plant(monkeypatch, fault)
    moved = []
    for state, right in zip(states, want):
        try:
            moved.append(abs(_free_offset(*state)[0] - right))
        except (RuntimeError, ValueError):
            moved.append(math.inf)  # the fault leaves no state with the O budget
    assert max(moved) > 0.05


@pytest.mark.physics_invariant
def test_without_the_2_terms_every_number_is_that_of_the_code_without_them():
    """40 solves of 10 planets: equal in each bit on the platform of the file, else to 1e-6."""
    stored = np.load(REFERENCE)
    names, n = [str(k) for k in stored['keys']], 0
    here = platform.system(), platform.machine(), np.__version__, scipy.__version__
    same = str(stored['platform']) == ' '.join(here)
    keep = [i for i, k in enumerate(names) if not k.endswith('_res')]
    loose = dict(rtol=1e-5, nguess=60, print_result=False, opt_solver=False)
    for row, fixed, free in zip(stored['planets'], stored['fixed'], stored['free']):
        *planet, melt, temp = (float(v) for v in row)
        options, budget = _planet(planet, temp, melt)
        options['melt_oxygen'] = 'none'
        a = equilibrium_atmosphere(budget, options, **loose)
        b = equilibrium_atmosphere_authoritative_O(
            budget | {'O': a['O_kg_total']}, options, fO2_hint=0.0, random_seed=1, **loose
        )
        for out, want in ((a, fixed), (b, free)):
            got = np.array([float(out.get(k, math.nan)) for k in names])
            np.testing.assert_array_equal(np.isfinite(got), np.isfinite(want))
            n += np.isfinite(want).sum()
            if same:
                np.testing.assert_array_equal(got, want)
            else:  # the residuals are rounding noise
                np.testing.assert_allclose(got[keep], want[keep], rtol=1e-6)
            assert out['O_kg_from_silicate'] == 0.0
    assert n == 6380


@pytest.mark.physics_invariant
def test_the_state_at_a_given_fo2_has_the_same_numbers_with_each_setting():
    """Only the O sums and the name of the setting differ."""
    budget = {'H': 6e20, 'C': 2e20, 'N': 1.6e20, 'S': 2e20}
    outs = {}
    for law in SETTINGS:
        outs[law] = equilibrium_atmosphere(budget, _options(iw=-4.0, melt_oxygen=law), **TIGHT)
        assert outs[law]['melt_oxygen'] == law
    differ = {k for k in outs['none'] if len({str(o[k]) for o in outs.values()}) > 1}
    assert differ == {'melt_oxygen', 'O_kg_from_silicate', 'O_kg_total'}
    none, sulfide, both = (outs[law] for law in SETTINGS)
    s, n = none['S_kg_liquid'], none['N_kg_nitride']
    assert 0.0 < n < none['N_kg_liquid']
    assert none['O_kg_from_silicate'] == 0.0
    assert sulfide['O_kg_from_silicate'] == pytest.approx(s * 15.999 / 32.06, rel=1e-4)
    both_o = s * 15.999 / 32.06 + 1.5 * n * 15.999 / 14.007
    assert both['O_kg_from_silicate'] == pytest.approx(both_o, rel=1e-4)
    for out in outs.values():
        held = out['O_kg_atm'] + out['O_kg_liquid'] - out['O_kg_from_silicate']
        assert out['O_kg_total'] == pytest.approx(held, rel=1e-12)


@pytest.mark.parametrize('law', [None, True, 1.5, 'Sulfide', ['sulfide']])
def test_an_unknown_setting_stops_both_solves_before_the_search(law, monkeypatch):
    """No state is searched."""
    monkeypatch.setattr(calsolve, '_checked_inputs', lambda *a, **k: pytest.fail('searched'))
    budget = {'H': 6e20, 'C': 2e20, 'N': 1.6e20, 'S': 2e20, 'O': 1e21}
    for solve in (equilibrium_atmosphere, equilibrium_atmosphere_authoritative_O):
        with pytest.raises(ValueError, match='melt_oxygen must be one of'):
            solve(budget, _options(melt_oxygen=law), **TIGHT)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    ('law', 'melt', 'least'),
    [
        ('none', 1.0, 0.0),
        ('sulfide', 1.0, -2e20 * 15.999 / 32.06),
        ('sulfide_nitride', 0.01, -2e20 * 15.999 / 32.06 - 2.4e20 * 15.999 / 14.007),
        ('sulfide_nitride', 0.0, 0.0),
    ],
    ids=['no_term', 'sulfide', 'both_little_melt', 'no_melt'],
)
def test_an_o_budget_below_the_lowest_one_is_refused(law, melt, least, monkeypatch):
    """The lowest budget has all S and N in the melt; without melt, or a term, it is 0."""
    calls = []
    search = calsolve._warm_start_authoritative_O
    monkeypatch.setattr(
        calsolve,
        '_warm_start_authoritative_O',
        lambda *a, **k: calls.append(1) or search(*a, **k),
    )
    budget = {'H': 6e20, 'C': 2e20, 'N': 1.6e20, 'S': 2e20}
    options = _options(melt=melt, melt_oxygen=law)
    with pytest.raises(ValueError, match=r"target_d\['O'\] must be .* \[kg\]"):
        equilibrium_atmosphere_authoritative_O(
            budget | {'O': least - 2e-4 * abs(least) - 1e10}, options, nguess=1, **TIGHT
        )
    assert not calls
    with pytest.raises(ValueError, match=r"target_d\['O'\] must be .* \[kg\]"):
        equilibrium_atmosphere_authoritative_O(
            dict.fromkeys('HCNS', 0.0) | {'O': -1e-3}, options, nguess=1, **TIGHT
        )
    # just above it the input passes, and the search runs
    try:
        equilibrium_atmosphere_authoritative_O(
            budget | {'O': least + 2e-4 * abs(least)}, options, nguess=1, **TIGHT
        )
    except RuntimeError:
        pass  # no state of the search range holds so little O
    assert calls


@pytest.mark.physics_invariant
@pytest.mark.parametrize('hint', [-6.0, 0.0, 6.0])
@pytest.mark.parametrize(
    ('budget', 'temp'),
    [
        ({'H': 0.0, 'C': 0.0, 'N': 1e19, 'S': 0.0}, 1500.0),
        ({'H': 1e18, 'C': 1e17, 'N': 1e21, 'S': 1e20}, 1500.0),
        ({'H': 1e18, 'C': 0.0, 'N': 0.0, 'S': 1e21}, 2000.0),
    ],
    ids=['nitrogen_only', 'nitrogen_rich', 'sulfur_rich'],
)
def test_an_o_budget_near_0_has_1_state_from_each_hint(budget, temp, hint):
    """O of the volatiles equals the O from the silicate, 6 or more decades below S and N.

    One attempt finds it, for a budget of 0 and for 1e12 kg on both sides, in this order of fO2.
    """
    options, kw = _options(temp), TIGHT | {'nguess': 1, 'random_seed': 0}
    offsets = []
    for o_kg in (-1e12, 0.0, 1e12):
        out = equilibrium_atmosphere_authoritative_O(
            budget | {'O': o_kg}, options, fO2_hint=hint, **kw
        )
        given = out['O_kg_from_silicate']
        assert given > 0.0
        assert out['O_kg_total'] == pytest.approx(o_kg, abs=1e-8 * given + 10.0)
        offsets.append(out['fO2_shift_derived'])
    assert offsets[0] < offsets[1] < offsets[2]


@pytest.mark.physics_invariant
@pytest.mark.parametrize('law', SETTINGS)
def test_a_metal_keeps_the_o_budget_of_gas_and_melt(law):
    """The O of the metal comes from the FeO; the budget still counts the 2 terms."""
    budget = {'H': 6e20, 'C': 2e20, 'N': 1.6e20, 'S': 2e20}
    metal = dict(metal_mass=1.9e24, partition_table=load_partition_table(), P_eq=40.0)
    metal.update(T_eq=3500.0, dIW_eq=-2.0, dIW_eq_mode='parameter')
    metal.update(O_mode_core='fixed', w_O_core=0.03, Si_mode_core='fixed', w_Si_core=0.0)
    options = _options(iw=-3.0, melt_oxygen=law, **metal)
    fixed = equilibrium_atmosphere(budget, options, **TIGHT)
    assert (fixed['O_kg_from_silicate'] > 0.0) == (law != 'none')
    assert min(fixed['S_kg_core'], fixed['N_kg_core']) > 0.0
    free = equilibrium_atmosphere_authoritative_O(
        budget | {'O': fixed['O_kg_total']}, options, fO2_hint=0.0, random_seed=1, **TIGHT
    )
    assert free['fO2_shift_derived'] == pytest.approx(-3.0, abs=1e-3)
    assert free['O_kg_total'] == pytest.approx(fixed['O_kg_total'], rel=1e-6)


@pytest.mark.physics_invariant
def test_a_melt_with_too_much_s_or_n_has_a_mark_and_1_warning_each(caplog):
    """1 wt% S and N in a mantle with 1 % melt: contents above 2 limits, 1 log line for each."""
    options, budget = _planet(PLANETS['sulfur_and_nitrogen_1_percent'], 1750.0, 0.01)
    options['fO2_shift_IW'] = -8.7  # N follows S into the melt only this far below IW
    with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
        for _ in range(2):
            out = equilibrium_atmosphere(budget, options, **TIGHT)
    lines = [r.getMessage() for r in caplog.records if 'melt_overfull = 1' in r.getMessage()]
    assert len(lines) == 2 and ' S at 1750 K' in lines[0] and ' N at 1750 K' in lines[1]
    assert 'a separate sulfide' in lines[0] and 'a separate nitride' in lines[1]
    melt_kg = options['M_mantle'] * 0.01
    for e in 'SN':
        assert out[f'{e}_ppmw_melt'] == pytest.approx(1e6 * out[f'{e}_kg_liquid'] / melt_kg)
        assert out[f'{e}_ppmw_melt'] > out[f'{e}_ppmw_limit'] > 0.0
    assert out['melt_overfull'] == 1 and type(out['melt_overfull']) is int

    caplog.clear()
    options, budget = _planet(PLANETS['sulfur_and_nitrogen_1_percent'], 2173.0, 1.0)
    calm = equilibrium_atmosphere(budget, options, **TIGHT)
    assert calm['melt_overfull'] == 0
    assert not [r for r in caplog.records if r.levelno >= logging.WARNING]
    frozen = equilibrium_atmosphere(budget, options | {'Phi_global': 0.0}, **TIGHT)
    assert frozen['melt_overfull'] == frozen['S_ppmw_melt'] == frozen['N_ppmw_melt'] == 0


@pytest.mark.parametrize('metal', [{}, _metal(0.1, 1e20)], ids=['no_metal', 'metal'])
def test_the_search_and_the_metal_steps_log_no_warning_of_their_own(metal, caplog):
    """A solve for the fO2 runs many inner solves; only the state it returns is reported."""
    options, budget = _planet(PLANETS['sulfur_and_nitrogen_1_percent'], 2173.0, 1.0)
    options |= metal
    start = equilibrium_atmosphere(budget, options, **TIGHT)
    assert start['melt_overfull'] == 0
    with caplog.at_level(logging.WARNING, logger='fwl.calliope.solve'):
        end = equilibrium_atmosphere_authoritative_O(
            budget | {'O': start['O_kg_total']},
            options | {'Phi_global': 0.02, 'T_magma': 1700.0},
            random_seed=1,
            **TIGHT,
        )
    held = [r.getMessage() for r in caplog.records if 'melt_overfull = 1' in r.getMessage()]
    over = [e for e in 'SN' if end[e + '_ppmw_melt'] > end[e + '_ppmw_limit']]
    assert over and len(held) == len(over)
    for e, line in zip(over, held):
        assert f'{end[e + "_ppmw_melt"] / 1e4:.3g} wt% {e}' in line
