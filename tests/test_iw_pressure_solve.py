"""Tests for `src/calliope/solve.py` with the `sastre27` IW buffer of
`src/calliope/iw_pressure.py`.

Invariant: a solve uses the buffer at 1 bar only, where `sastre27` is `hirschmann`, so both
entry points give bit-identical partial pressures with either name, and the result records the
name. Sibling guard: the same solve with `fischer` differs, so the name reaches the solve.

Commands: `docs/How-to/build_tests.md`.
"""

from __future__ import annotations

import numpy as np
import pytest

from calliope.constants import volatile_species
from calliope.oxygen_fugacity import OxygenFugacity
from calliope.solve import equilibrium_atmosphere, equilibrium_atmosphere_authoritative_O

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(420)]  # 4 x about 104 s in the nightly

NAMES = ('hirschmann', 'sastre27', 'fischer')


def test_a_solve_with_sastre27_equals_a_solve_with_hirschmann():
    """Both entry points, warm-started from one cold solve, give the same partial pressures with
    `sastre27` and `hirschmann`. Sibling guard with `fischer`: buffered, H2 and CO2 differ by
    more than 1e-3 relative; with the O budget fixed, the same fO2 gives a derived Delta-IW that
    differs by the offset of the 2 buffers at 2500 K."""
    d = {'M_mantle': 4.03e24, 'gravity': 9.81, 'radius': 6.371e6, 'Phi_global': 1.0}
    d |= {'T_magma': 2500.0, 'fO2_shift_IW': 0.0}
    for sp in volatile_species:
        d[f'{sp}_included'], d[f'{sp}_initial_bar'] = 1, 0.0
    # the N law reads Delta-IW, so the O from nitride would depend on the name of the buffer
    d['melt_oxygen'] = 'sulfide'
    target = {'H': 1.5e20, 'C': 1.5e19, 'N': 8.0e18, 'S': 8.0e20}
    np.random.seed(0)
    cold = equilibrium_atmosphere(target, dict(d), print_result=False, nguess=500)
    guess = {sp: cold[f'{sp}_bar'] for sp in ('H2O', 'CO2', 'N2', 'S2')}
    out, auth = {}, {}
    for name in NAMES:  # warm starts from one cold solve: same start for every buffer name
        np.random.seed(0)
        out[name] = equilibrium_atmosphere(
            target, dict(d), p_guess=guess, print_result=False, nguess=10, fO2_model=name
        )
        auth[name] = equilibrium_atmosphere_authoritative_O(
            dict(target, O=cold['O_kg_total']),
            dict(d),
            p_guess=guess,
            print_result=False,
            nguess=10,
            random_seed=0,
            fO2_model=name,
        )
    assert out['sastre27']['fO2_model'] == 'sastre27'
    for res in (out, auth):
        for sp in volatile_species:
            assert res['sastre27'][f'{sp}_bar'] == res['hirschmann'][f'{sp}_bar']
    for sp in ('H2', 'CO2'):  # buffered: the buffer sets fO2, so the pressures move
        assert abs(out['fischer'][f'{sp}_bar'] / out['hirschmann'][f'{sp}_bar'] - 1) > 1e-3
    shift = {name: auth[name]['fO2_shift_derived'] for name in NAMES}  # O fixed: Delta-IW moves
    assert shift['sastre27'] == shift['hirschmann']
    offset = OxygenFugacity('hirschmann')(2500.0) - OxygenFugacity('fischer')(2500.0)
    assert shift['fischer'] - shift['hirschmann'] == pytest.approx(offset, abs=1e-4)
    assert abs(offset) > 5e-3  # the 2 buffers differ at 2500 K, so the guard discriminates
