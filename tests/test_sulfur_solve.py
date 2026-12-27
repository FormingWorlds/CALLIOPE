"""Tests for S3 to S8 in the solve of `src/calliope/solve.py` (``ddict['sulfur_vapour']``).

- Without the setting each number and each key of a solve is the same as with ``False``.
- A count of the S atoms from the pressures gives the S budget, in both entry points.
- Pressures chosen before the budgets come back from a cold start (manufactured solution).
- The surface pressure is the weight of the gas. For sulfur alone at IW+0 it stays the same
  without a melt and rises above a melt; at IW+4 it falls, as less SO2 holds less oxygen.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import numpy as np
import pytest

from calliope import solve as calsolve
from calliope.constants import molar_mass, sulfur_allotropes, volatile_species
from calliope.solubility import SolubilityS2
from calliope.solve import equilibrium_atmosphere, equilibrium_atmosphere_authoritative_O
from calliope.sulfur import allotrope_pressures

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]

AREA = 4 * np.pi * 6.371e6**2
TIGHT = dict(rtol=1e-9, xtol=1e-11, print_result=False, opt_solver=False)
BUDGET = dict(H=1e20, C=1e20, N=1e19, S=2e22)  # kg; S is 0.5 % of the mantle
ATOMS = {'S2': 2, 'SO2': 1, 'H2S': 1} | {f'S{k}': k for k in range(3, 9)}
GASES = [*volatile_species, *sulfur_allotropes]


def _options(temp=1500.0, melt=0.0, iw=0.0, **more):
    """Coupler options of a planet with the size of Earth, all 11 species and no noble gas."""
    planet = dict(M_mantle=4e24, gravity=9.81, radius=6.371e6, T_magma=temp)
    planet |= dict(Phi_global=melt, fO2_shift_IW=iw)
    return planet | {f'{s}_included': 1 for s in volatile_species} | more


def _gas_sulfur(out):
    """Mass of S in the gas [kg], from the pressures and the column of the whole gas."""
    p = {s: out[f'{s}_bar'] for s in GASES}
    mean = sum(p[s] * molar_mass[s] for s in GASES) / sum(p.values())
    moles = sum(n * p[s] for s, n in ATOMS.items()) * 1e5 * AREA / 9.81 / mean
    return moles * molar_mass['S']


@pytest.mark.physics_invariant
def test_without_the_setting_the_numbers_are_equal():
    """No key and ``False`` give the same keys and bits, and no field of S3 to S8."""
    options = _options(melt=0.05, temp=1500.0)
    plain = equilibrium_atmosphere(BUDGET, options, **TIGHT)
    off = equilibrium_atmosphere(BUDGET, options | {'sulfur_vapour': False}, **TIGHT)
    assert plain == off
    budget = BUDGET | {'O': plain['O_kg_total']}
    calls = [
        equilibrium_atmosphere_authoritative_O(budget, options | flag, random_seed=1, **TIGHT)
        for flag in ({}, {'sulfur_vapour': False})
    ]
    assert calls[0] == calls[1]
    assert not [k for k in plain if k.split('_')[0] in sulfur_allotropes]


@pytest.mark.physics_invariant
@pytest.mark.parametrize('melt', [0.0, 0.05, 1.0], ids=['no_melt', 'little_melt', 'molten'])
def test_atoms_of_the_gas_and_melt_give_the_sulfur_budget(melt):
    """Mass of S from the pressures plus that of the melt is the budget, in both entry points.

    The melt holds what the solubility law gives for the pressure of S2 alone.
    """
    options = _options(temp=1700.0, melt=melt, iw=1.0, sulfur_vapour=True)
    out = equilibrium_atmosphere(BUDGET, options, **TIGHT)
    assert not out['fallback']
    assert _gas_sulfur(out) == pytest.approx(out['S_kg_atm'], rel=1e-9)
    assert _gas_sulfur(out) + out['S_kg_liquid'] == pytest.approx(BUDGET['S'], rel=1e-7)
    # the gas is in equilibrium and its pressures add up
    gas = allotrope_pressures(out['S2_bar'], 1700.0)
    assert [out[f'{s}_bar'] for s in sulfur_allotropes] == pytest.approx(list(gas.values()))
    total = sum(out[f'{s}_bar'] for s in GASES)
    assert out['P_surf'] == pytest.approx(total, rel=1e-12)
    # the melt reads the pressure of S2, and not that of all sulfur vapour
    law = SolubilityS2()
    from_s2, from_all = (
        1e-6 * 4e24 * melt * law(p, 1700.0, 1.0) for p in (out['S2_bar'], total)
    )
    assert out['S_kg_liquid'] == pytest.approx(from_s2, rel=1e-9)
    assert melt == 0.0 or from_all > 1.1 * from_s2
    # the mass of each gas is its share of the column
    assert out['M_atm'] == pytest.approx(sum(out[f'{s}_kg_atm'] for s in GASES), rel=1e-9)
    s8_kg = out['S8_bar'] * molar_mass['S8'] / out['atm_kg_per_mol'] * 1e5 * AREA / 9.81
    assert out['S8_kg_atm'] == pytest.approx(s8_kg, rel=1e-9)
    # the O budget of this state returns the same state
    budget = BUDGET | {'O': out['O_kg_total']}
    back = equilibrium_atmosphere_authoritative_O(budget, options, random_seed=1, **TIGHT)
    assert back['fO2_shift_derived'] == pytest.approx(1.0, abs=1e-5)
    for key in ('P_surf', 'S2_bar', 'S8_bar', 'S_kg_atm'):
        assert back[key] == pytest.approx(out[key], rel=1e-5)
    assert _gas_sulfur(back) == pytest.approx(back['S_kg_atm'], rel=1e-9)


@pytest.mark.physics_invariant
def test_sulfur_vapour_needs_no_other_sulfur_gas():
    """Without SO2 and H2S, and with He, S2 to S8 hold the S budget; numpy's True is True."""
    options = _options(1300.0, SO2_included=0, H2S_included=0, He_included=1)
    options |= {'sulfur_vapour': np.True_}
    out = equilibrium_atmosphere(BUDGET | {'He': 1e18}, options, **TIGHT)
    assert not out['fallback']
    assert out['S8_bar'] == pytest.approx(allotrope_pressures(out['S2_bar'], 1300.0)['S8'])
    atoms_bar = sum(ATOMS[s] * out[f'{s}_bar'] for s in ('S2', *sulfur_allotropes))
    s_kg = atoms_bar * molar_mass['S'] / out['atm_kg_per_mol'] * 1e5 * AREA / 9.81
    assert s_kg == pytest.approx(BUDGET['S'], rel=1e-7)


@pytest.mark.physics_invariant
def test_start_pressure_of_s2_is_that_of_the_molecule():
    """``S2_initial_bar`` sets the pressure of S2; the S budget then also counts S3 to S8."""
    options = _options(1300.0) | {f'{s}_initial_bar': 0.0 for s in volatile_species}
    options |= {'H2O_initial_bar': 1.0, 'S2_initial_bar': 100.0}
    small, large = (
        calsolve.get_target_from_pressures(options | {'sulfur_vapour': f})
        for f in (False, True)
    )
    pressures = {'H2O': 1.0, 'CO2': 0.0, 'N2': 0.0, 'S2': 100.0}
    masses = calsolve.atmosphere_mass(pressures, options | {'sulfur_vapour': True})
    assert large['S'] == pytest.approx(masses['S'], rel=1e-12)
    assert large['S'] > 1.3 * small['S']


@pytest.mark.parametrize(
    'temp, low, high, over',
    [(900.0, 55.0, 60.0, 'S8'), (2300.0, 1.30e5, 1.40e5, 'S7')],
    ids=['cool_S8', 'hot_S7'],
)
def test_start_pressure_that_no_solve_can_return_raises(temp, low, high, over):
    """The pressure of each gas has the limit of the solve, 1e7 bar; the first gas depends on T."""
    options = _options(temp) | {f'{s}_initial_bar': 0.0 for s in volatile_species}
    options |= {'H2O_initial_bar': 1.0, 'sulfur_vapour': True}
    assert max(allotrope_pressures(low, temp).values()) < 1e7
    assert [s for s, p in allotrope_pressures(high, temp).items() if p > 1e7] == [over]
    assert calsolve.get_target_from_pressures(options | {'S2_initial_bar': low})['S'] > 0
    with pytest.raises(ValueError, match='S2_initial_bar'):
        calsolve.get_target_from_pressures(options | {'S2_initial_bar': high})


def test_thin_start_gas_counts_each_of_its_large_molecules():
    """At 705.5 K, 9e-4 bar of S2 passes the limit of 1e-3 bar only with all of S3 to S8."""
    options = _options(705.5) | {f'{s}_initial_bar': 0.0 for s in volatile_species}
    options |= {'S2_initial_bar': 9e-4}
    large = allotrope_pressures(9e-4, 705.5).values()
    total = 9e-4 + sum(large)
    assert total - min(large) < 1e-3 < total
    with pytest.raises(Exception, match='too low'):
        calsolve.get_target_from_pressures(options)
    masses = calsolve.get_target_from_pressures(options | {'sulfur_vapour': True})
    # the smallest of the 6 pressures is 0.2 % of the total
    assert masses['S'] == pytest.approx(total * 1e5 * AREA / 9.81, rel=5e-4)
    with pytest.raises(Exception, match='too low'):
        calsolve.get_target_from_pressures(
            options | {'sulfur_vapour': True, 'S2_initial_bar': 8.9e-4}
        )


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'melt, iw',
    [(0.0, 0.0), (0.02, 0.0), (0.0, 4.0), (0.02, 4.0)],
    ids=['no_melt', 'little_melt', 'oxidised', 'oxidised_little_melt'],
)
def test_pressure_of_sulfur_alone(melt, iw):
    """The pressure is the weight of the sulfur and of the oxygen that SO2 takes from the buffer."""
    off, on = (
        equilibrium_atmosphere(
            dict(H=0.0, C=0.0, N=0.0, S=1e23),
            _options(1700.0, melt, iw, sulfur_vapour=f),
            **TIGHT,
        )
        for f in (False, True)
    )
    assert on['S2_bar'] < 0.95 * off['S2_bar']
    for out in (off, on):
        weight = (1e23 - out['S_kg_liquid'] + out['O_kg_atm']) * 9.81 / AREA / 1e5
        assert out['P_surf'] == pytest.approx(weight, rel=1e-3)
    if iw:
        assert on['O_kg_atm'] < 0.5 * off['O_kg_atm']
        assert on['P_surf'] < 0.9 * off['P_surf']
    elif melt:
        assert on['S_kg_liquid'] < 0.97 * off['S_kg_liquid']
        assert on['P_surf'] > 1.1 * off['P_surf']
    else:
        assert on['P_surf'] == pytest.approx(off['P_surf'], rel=1e-3)


@pytest.mark.physics_invariant
def test_hydrogen_that_leaves_h2s_takes_oxygen():
    """Less S2 moves hydrogen from H2S to H2O, whose oxygen raises the pressure without a melt."""
    off, on = (
        equilibrium_atmosphere(
            dict(H=1e21, C=0.0, N=0.0, S=2e22),
            _options(1400.0, 0.0, 3.0, sulfur_vapour=f),
            **TIGHT,
        )
        for f in (False, True)
    )
    for out in (off, on):
        assert 2 * out['H2S_mol_atm'] + 2 * out['H2O_mol_atm'] < 1e21 / molar_mass['H']
        weight = (1e21 + 2e22 + out['O_kg_atm']) * 9.81 / AREA / 1e5
        assert out['P_surf'] == pytest.approx(weight, rel=1e-3)
    assert on['H2S_mol_atm'] < 0.95 * off['H2S_mol_atm']
    assert on['H2O_mol_atm'] > 1.4 * off['H2O_mol_atm']
    assert on['P_surf'] > 1.02 * off['P_surf']


@pytest.mark.physics_invariant
def test_warm_start_returns_the_state_of_the_cold_start(monkeypatch):
    """A solve from the pressures of a state near by gives the same state."""
    options = _options(1500.0, 0.05, sulfur_vapour=True)
    cold = equilibrium_atmosphere(BUDGET, options, **TIGHT)
    near = {s: 1.2 * cold[f'{s}_bar'] for s in ('H2O', 'CO2', 'N2', 'S2')}
    monkeypatch.setattr(
        calsolve, '_log_pressure_start', lambda *a, **k: pytest.fail('took a cold start')
    )
    warm = equilibrium_atmosphere(BUDGET, options, p_guess=near, **TIGHT)
    for key in ('P_surf', 'S2_bar', 'S8_bar', 'S_kg_liquid'):
        assert warm[key] == pytest.approx(cold[key], rel=1e-7)


@pytest.mark.physics_invariant
def test_dense_sulfur_rich_gas_has_less_s2():
    """At 1300 K most S is in S3 to S8, and the total pressure stays that of the same mass."""
    off, on = (
        equilibrium_atmosphere(BUDGET, _options(1300.0, sulfur_vapour=f), **TIGHT)
        for f in (False, True)
    )
    in_large = sum(ATOMS[s] * on[f'{s}_bar'] for s in sulfur_allotropes)
    assert in_large > 2 * on['S2_bar']
    # the column of gas weighs the same apart from its O, which the buffer gives and takes
    assert on['P_surf'] == pytest.approx(off['P_surf'], rel=2e-3)
    assert on['S2_bar'] < 0.5 * off['S2_bar']
    assert on['atm_kg_per_mol'] > 1.2 * off['atm_kg_per_mol']


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'temp, p_s2, other', [(900.0, 1.0, 1e-2), (1500.0, 150.0, 1.0), (2200.0, 2e3, 1.0)]
)
def test_cold_start_returns_the_chosen_pressures(temp, p_s2, other):
    """Budgets of chosen pressures give these pressures back, with no hint for the start."""
    options = _options(temp=temp, iw=-1.0, sulfur_vapour=True)
    chosen = dict(H2O=20 * other, CO2=30 * other, N2=2 * other, S2=p_s2)
    masses = calsolve.atmosphere_mass(chosen, options)
    out = equilibrium_atmosphere({e: masses[e] for e in 'HCNS'}, options, **TIGHT)
    for gas, p in chosen.items():
        assert out[f'{gas}_bar'] == pytest.approx(p, rel=1e-6)
    assert out['S8_bar'] == pytest.approx(allotrope_pressures(p_s2, temp)['S8'], rel=1e-5)


@pytest.mark.parametrize('temp', [60.0, 700.0])
def test_draws_of_the_cold_start_keep_the_large_molecules_below_the_limit(monkeypatch, temp):
    """No draw puts S3 to S8 above ``p_guess_max``; the limit of S2 alone would.

    At 60 K the pressure of S8 at 1 bar of S2 is no finite number.
    """
    seen = []

    def record(residual, start, **kwargs):
        seen.append(start)
        raise ArithmeticError  # as a failed solve, so that every draw is made

    monkeypatch.setattr(calsolve.opt, 'root', record)
    top = 1e5
    options = _options(temp=temp, sulfur_vapour=True)
    assert calsolve._log_pressure_start(BUDGET, options, p_guess_max=top) is None
    p_s2 = np.exp([draw[3] for draw in seen])
    assert np.unique(p_s2).size == calsolve.LOG_START_DRAWS
    largest = [max(allotrope_pressures(p, temp).values()) for p in p_s2]
    assert 0.01 * top < max(largest) < 1.001 * top
    assert allotrope_pressures(top, temp)['S8'] > 1e6 * top
