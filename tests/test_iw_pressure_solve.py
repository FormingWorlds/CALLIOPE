"""Smoke test: a CALLIOPE solve with the `sastre27` IW buffer equals one with `hirschmann`.

Invariant: a solve uses the buffer at 1 bar only, where `sastre27` is `hirschmann`, so both
entry points give bit-identical partial pressures, and the result records the buffer name.

Commands: `docs/How-to/build_tests.md`.
"""

from __future__ import annotations

import numpy as np
import pytest

from calliope.constants import volatile_species
from calliope.solve import equilibrium_atmosphere, equilibrium_atmosphere_authoritative_O

pytestmark = [pytest.mark.smoke]


@pytest.mark.timeout(300)
def test_a_solve_with_sastre27_equals_a_solve_with_hirschmann():
    """A solve uses the buffer at 1 bar only, where `sastre27` is `hirschmann`: both entry points
    give the same partial pressures with either name, and the result records the name."""
    d = {'M_mantle': 4.03e24, 'gravity': 9.81, 'radius': 6.371e6, 'Phi_global': 1.0}
    d |= {'T_magma': 2500.0, 'fO2_shift_IW': 0.0}
    for sp in volatile_species:
        d[f'{sp}_included'], d[f'{sp}_initial_bar'] = 1, 0.0
    target = {'H': 1.5e20, 'C': 1.5e19, 'N': 8.0e18, 'S': 8.0e20}
    out = {}
    for name in ('hirschmann', 'sastre27'):
        np.random.seed(0)
        out[name] = equilibrium_atmosphere(
            target, dict(d), print_result=False, nguess=2000, fO2_model=name
        )
    assert out['sastre27']['fO2_model'] == 'sastre27'
    for sp in volatile_species:
        assert out['sastre27'][f'{sp}_bar'] == out['hirschmann'][f'{sp}_bar']
    target_o = dict(target, O=out['hirschmann']['O_kg_total'])
    auth = {
        name: equilibrium_atmosphere_authoritative_O(
            target_o, dict(d), print_result=False, nguess=2000, random_seed=0, fO2_model=name
        )
        for name in ('hirschmann', 'sastre27')
    }
    for sp in volatile_species:
        assert auth['sastre27'][f'{sp}_bar'] == auth['hirschmann'][f'{sp}_bar']
