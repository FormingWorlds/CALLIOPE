"""Tests for the cold start of ``equilibrium_atmosphere_authoritative_O`` in src/calliope/solve.py, over the gas-only grid.

The 12 authoritative-O cases of the cross-code gas-only grid (inventories 'low',
'default', 'high' at 1500, 2000, 2500 and 3000 K), each at Phi 0 and Phi 1, are
solved from a cold start with one attempt only (no random restart). Contract
clauses: the start from the fixed-fO2 search converges every case inside the
per-element test, and the conditioning matches a central difference of 2 fixed-fO2
solves to 1 %. For O budgets that a fixed-fO2 solve sets at IW+2 and IW-4 on a 5
Earth-mass planet, the solve returns the start offset within its reported
uncertainty (at most 0.01 dex at rtol 1e-4), with the conditioning between 0.02 and 1.2. Commands:
docs/How-to/build_tests.md.
"""

from __future__ import annotations

import itertools

import numpy as np
import pytest
from test_authoritative_O_cold_start import (
    SOLVE_KW,
    _ddict,
    _fixed_fO2_slope,
    _solve_or_fail,
    _targets,
    _tol_ratio,
)

from calliope.constants import molar_mass, ocean_moles
from calliope.solve import equilibrium_atmosphere, equilibrium_atmosphere_authoritative_O

pytestmark = [pytest.mark.integration, pytest.mark.timeout(300)]

CASES = list(itertools.product((0.1, 1.0, 10.0), (1500.0, 2000.0, 2500.0, 3000.0), (0.0, 1.0)))


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'scale,T,Phi', CASES, ids=[f'H{s:g}ocean-{T:.0f}K-Phi{p:g}' for s, T, p in CASES]
)
def test_cold_start_converges_on_first_attempt(scale, T, Phi):
    """One attempt from the search start converges; dlnO/dlog10fO2 matches 2 fixed-fO2 solves to 1 %."""
    target = _targets(scale)
    d = _ddict(T=T, Phi=Phi)
    out = _solve_or_fail(
        dict(target),
        d,
        fO2_hint=2.0,
        random_seed=42,
        **{**SOLVE_KW, 'nguess': 1},
    )
    assert np.all(_tol_ratio(out, target) <= 1.0)
    assert -12.0 <= out['fO2_shift_derived'] <= 12.0
    slope = _fixed_fO2_slope(target, d, out['fO2_shift_derived'])
    assert out['dlnO_dlog10fO2'] == pytest.approx(slope, rel=1e-2)
    if T < 1600.0:  # nearly all O in H2O, CO2 and SO2: the O budget sets the offset loosely
        assert 1e-5 < out['dlnO_dlog10fO2'] < 2e-4
        assert 9.3 < out['fO2_shift_derived'] < 10.9
        ratio = out['fO2_shift_uncertainty'] * out['dlnO_dlog10fO2'] / SOLVE_KW['rtol']
        assert ratio == pytest.approx(2.0, abs=0.1)


ROUND = list(
    itertools.product((10.0, 500.0, 1000.0), (2.0, -4.0), (3000.0, 2000.0, 1500.0), (1.0, 0.0))
)


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'oceans,f0,T,Phi',
    ROUND,
    ids=[f'H{h:g}ocean-IW{f:+g}-{T:.0f}K-Phi{p:g}' for h, f, T, p in ROUND],
)
def test_budget_set_at_a_moderate_offset_returns_it(oceans, f0, T, Phi):
    """O set by a fixed-fO2 solve at IW+2 or IW-4 gives back that offset; dlnO/dlog10fO2 lies in [0.02, 1.2].

    5 Earth-mass planet (mantle 2.0134e25 kg, g 16.756 m s-2, R 1.0902e7 m); H in Earth
    oceans, C = S = H and N = H/2 by mass; rtol 1e-4 as in PROTEUS.
    """
    h = oceans * float(ocean_moles * molar_mass['H2'])
    hcns = {'H': h, 'C': h, 'N': 0.5 * h, 'S': h}
    d = {
        **_ddict(T=T, Phi=Phi),
        'M_mantle': 2.0134e25,
        'gravity': 16.756,
        'radius': 1.0902e7,
        'fO2_shift_IW': f0,
    }
    kw = dict(rtol=1e-4, atol=1e16, xtol=1e-6, opt_solver=False, print_result=False)
    fixed = equilibrium_atmosphere(hcns, d, rng=np.random.default_rng(0), **kw)
    out = equilibrium_atmosphere_authoritative_O(
        {**hcns, 'O': fixed['O_kg_total']}, d, fO2_hint=f0, random_seed=42, **kw
    )
    assert abs(out['fO2_shift_derived'] - f0) <= out['fO2_shift_uncertainty']
    assert 0.02 <= out['dlnO_dlog10fO2'] <= 1.2
    assert out['fO2_shift_uncertainty'] <= 0.01


@pytest.mark.physics_invariant
def test_offset_bound_at_a_reduced_root_matches_budget_perturbations():
    """At IW-4 the other budgets add less than the O tolerance; the bound still equals their sum.

    5 Earth-mass planet, 10 oceans of H, 2000 K, Phi 1, rtol 1e-9; each budget is raised by
    1e-6 in turn, O by 1e-6 of the O in gas and melt, the scale of its tolerance. The ratio to
    the O part lies below 1.9, so a fixed factor of 2 fails here.
    """
    h = 10.0 * float(ocean_moles * molar_mass['H2'])
    hcns = {'H': h, 'C': h, 'N': 0.5 * h, 'S': h}
    d = {
        **_ddict(T=2000.0, Phi=1.0),
        'M_mantle': 2.0134e25,
        'gravity': 16.756,
        'radius': 1.0902e7,
        'fO2_shift_IW': -4.0,
    }
    kw = dict(rtol=1e-9, atol=1.0, xtol=1e-12, opt_solver=False, print_result=False)
    fixed = equilibrium_atmosphere(hcns, d, rng=np.random.default_rng(0), **kw)
    target = {**hcns, 'O': fixed['O_kg_total']}
    base = equilibrium_atmosphere_authoritative_O(
        dict(target), d, fO2_hint=-4.0, random_seed=42, **kw
    )
    size = {**target, 'O': fixed['O_kg_atm'] + fixed['O_kg_liquid']}
    shift = {}
    for el in 'HCNSO':
        t = {**target, el: target[el] + 1e-6 * size[el]}
        out = equilibrium_atmosphere_authoritative_O(t, d, fO2_hint=-4.0, random_seed=42, **kw)
        shift[el] = (out['fO2_shift_derived'] - base['fO2_shift_derived']) / 1e-6
    total = sum(abs(v) for v in shift.values())
    assert base['fO2_shift_uncertainty'] == pytest.approx(1e-9 * total, rel=1e-2)
    assert 1.2 < total / abs(shift['O']) < 1.9
