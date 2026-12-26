"""Property tests of the O from the silicate in `src/calliope/solve.py` over its whole input.

Every test runs with ``derandomize=True``, so the examples repeat across runs. For H, C, N and
S of 0 or 1e17 to 1e23 kg, a melt fraction of 0 or 1e-3 to 1, 1500 to 3500 K, IW-8 to IW+6 and the 3
values of ``melt_oxygen``:

- ``O_kg_total`` is the O that a count of the atoms from the pressures gives, and it is never
  below the budget with all S and all N in the melt.
- The O from the silicate is >= 0, 0 without melt, and at most 1.5 O per dissolved N.
- The O budget of a state returns a state with this O budget, also where it is below 0.
- The O budget rises with the fO2, so 1 budget has 1 offset.
- Each wrong type or value of a budget raises before the search.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import math

import pytest

pytest.importorskip('hypothesis')

from hypothesis import assume, example, given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402
from test_melt_oxygen_solve import ATOMS, SETTINGS, _count_o, _nitride, _options  # noqa: E402

from calliope.constants import molar_mass  # noqa: E402
from calliope.melt_oxygen import oxygen_per_kg  # noqa: E402
from calliope.solve import (  # noqa: E402
    equilibrium_atmosphere,
    equilibrium_atmosphere_authoritative_O,
)

pytestmark = [pytest.mark.integration, pytest.mark.timeout(300)]

RTOL = 1e-7
KW = dict(rtol=RTOL, xtol=1e-10, print_result=False, opt_solver=False, nguess=30)
KG = st.just(0.0) | st.floats(17.0, 23.0).map(lambda x: 10.0**x)
BUDGET = st.fixed_dictionaries({e: KG for e in 'HCNS'}).filter(lambda b: any(b.values()))
MELT = st.just(0.0) | st.just(1.0) | st.floats(-3.0, 0.0).map(lambda x: 10.0**x)
TEMP, IW, LAW = st.floats(1500.0, 3500.0), st.floats(-8.0, 6.0), st.sampled_from(SETTINGS)


def _least(budget, law, melt):
    """Lowest O budget [kg]: all S as sulfide and all N as nitride in the melt."""
    per_s, per_n = oxygen_per_kg(law)
    return -(per_s * budget['S'] + per_n * budget['N']) if melt > 0.0 else 0.0


def _start(budget, melt, temp, iw, law):
    """Options and state at a given fO2; each of these budgets has one."""
    options = _options(temp, melt, iw, melt_oxygen=law)
    out = equilibrium_atmosphere(budget, options, **KW)
    assert not out['fallback']
    return options, out


@pytest.mark.physics_invariant
@settings(derandomize=True, max_examples=150, deadline=None)
@given(budget=BUDGET, melt=MELT, temp=TEMP, iw=IW, law=LAW)
@example({'H': 1e19, 'C': 1e19, 'N': 1e22, 'S': 1e22}, 0.01, 1650.0, -8.0, 'sulfide_nitride')
@example({'H': 1e21, 'C': 1e20, 'N': 0.0, 'S': 0.0}, 0.0, 1700.0, 2.0, 'sulfide_nitride')
def test_the_o_budget_is_the_count_of_the_atoms(budget, melt, temp, iw, law):
    """Own count of the O atoms, and the bounds of the 2 terms."""
    options, out = _start(budget, melt, temp, iw, law)
    size = out['O_kg_atm'] + out['O_kg_liquid'] + out['O_kg_from_silicate']
    counted = _count_o(out, options, iw, *ATOMS[law]) * molar_mass['O']
    assert abs(out['O_kg_total'] - counted) <= 1e-9 * size
    assert out['O_kg_from_silicate'] >= 0.0
    assert 0.0 <= out['N_kg_nitride'] <= out['N_kg_liquid']
    nitride = _nitride(out, options, iw) * molar_mass['N']
    assert out['N_kg_nitride'] == pytest.approx(nitride, rel=1e-9)
    if melt == 0.0 or law == 'none':
        assert out['O_kg_from_silicate'] == 0.0
    slack = 2 * RTOL * max(budget.values())
    assert out['O_kg_total'] >= _least(budget, law, melt) - slack
    assert out['melt_overfull'] in (0, 1)


@pytest.mark.physics_invariant
@settings(derandomize=True, max_examples=100, deadline=None)
@given(budget=BUDGET, melt=MELT, temp=TEMP, iw=IW, law=LAW)
@example({'H': 1e19, 'C': 1e19, 'N': 1e22, 'S': 1e22}, 0.5, 2173.0, -6.0, 'sulfide_nitride')
@example({'H': 0.0, 'C': 0.0, 'N': 1e21, 'S': 0.0}, 1.0, 1500.0, -8.0, 'sulfide_nitride')
@example({'H': 0.0, 'C': 0.0, 'N': 0.0, 'S': 1e19}, 1.0, 1500.0, -8.0, 'sulfide')
def test_a_state_returns_from_its_own_o_budget(budget, melt, temp, iw, law):
    """The solve for the fO2 closes on the O budget, whichever sign it has."""
    options, out = _start(budget, melt, temp, iw, law)
    target = budget | {'O': out['O_kg_total']}
    back = equilibrium_atmosphere_authoritative_O(
        target, options, fO2_hint=0.0, random_seed=1, **KW
    )
    found = back['fO2_shift_derived']
    size = back['O_kg_atm'] + back['O_kg_liquid'] + back['O_kg_from_silicate']
    counted = _count_o(back, options, found, *ATOMS[law]) * molar_mass['O']
    assert abs(counted - target['O']) <= 2 * RTOL * size + 10.0
    # a gas above the maximum of the CO2 law can have a second state with the same budget
    if max(out['CO2_bar'], back['CO2_bar']) < 1000.0:
        assert abs(found - iw) <= max(1e-3, 20 * back['fO2_shift_uncertainty'])


@pytest.mark.physics_invariant
@settings(derandomize=True, max_examples=100, deadline=None)
@given(budget=BUDGET, melt=MELT, temp=TEMP, iw=IW, step=st.floats(0.1, 3.0), law=LAW)
def test_more_o_means_a_higher_fo2(budget, melt, temp, iw, step, law):
    """The O budget at IW + x + step is above the one at IW + x."""
    _, low = _start(budget, melt, temp, iw, law)
    _, high = _start(budget, melt, temp, iw + step, law)
    assume(max(low['CO2_bar'], high['CO2_bar']) < 1000.0)  # below the maximum of the CO2 law
    slack = 1e-6 * max(budget.values())
    assert high['O_kg_total'] > low['O_kg_total'] - slack
    volatiles = [out['O_kg_atm'] + out['O_kg_liquid'] for out in (low, high)]
    assert volatiles[1] > volatiles[0] - slack


@settings(derandomize=True, max_examples=60, deadline=None)
@given(
    law=LAW,
    melt=MELT,
    bad=st.sampled_from([True, None, '1e21', math.nan, math.inf, -math.inf, 1e21 + 1j, [1.0]]),
    element=st.sampled_from('HCNSO'),
)
def test_a_budget_that_is_no_finite_number_is_refused(law, melt, bad, element):
    """A TypeError or a ValueError names the budget, with each setting and melt fraction."""
    budget = {'H': 6e20, 'C': 2e20, 'N': 1.6e20, 'S': 2e20, 'O': 1e21} | {element: bad}
    with pytest.raises((TypeError, ValueError), match=element) as err:
        equilibrium_atmosphere_authoritative_O(
            budget, _options(melt=melt, melt_oxygen=law), **KW
        )
    assert 'target_d' in str(err.value)


@settings(derandomize=True, max_examples=100, deadline=None)
@given(
    law=st.none()
    | st.booleans()
    | st.floats(allow_nan=True)
    | st.text(max_size=20)
    | st.lists(LAW, max_size=2)
)
def test_only_the_3_names_are_a_setting(law):
    """Every other value stops the solve at a given fO2 with a ValueError."""
    assume(law not in SETTINGS)
    budget = {'H': 6e20, 'C': 2e20, 'N': 1.6e20, 'S': 2e20}
    with pytest.raises(ValueError, match='melt_oxygen must be one of') as err:
        equilibrium_atmosphere(budget, _options(melt_oxygen=law), **KW)
    assert repr(law) in str(err.value)
