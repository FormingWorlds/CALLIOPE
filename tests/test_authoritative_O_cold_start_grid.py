"""Tests for the cold start of ``equilibrium_atmosphere_authoritative_O`` in src/calliope/solve.py, over the gas-only grid.

The 12 authoritative-O cases of the cross-code gas-only grid (inventories 'low',
'default', 'high' at 1500, 2000, 2500 and 3000 K), each at Phi 0 and Phi 1, are
solved from a cold start with one attempt only (no random restart). The contract
clause: the warm start from the fixed-fO2 search converges every case inside the
per-element gate, with a finite positive conditioning. Commands:
docs/How-to/build_tests.md.
"""

from __future__ import annotations

import itertools

import numpy as np
import pytest
from test_authoritative_O_cold_start import SOLVE_KW, _ddict, _gate_ratio, _targets

from calliope.solve import equilibrium_atmosphere_authoritative_O

pytestmark = [pytest.mark.integration, pytest.mark.timeout(300)]

CASES = list(itertools.product((0.1, 1.0, 10.0), (1500.0, 2000.0, 2500.0, 3000.0), (0.0, 1.0)))


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    'scale,T,Phi', CASES, ids=[f'H{s:g}ocean-{T:.0f}K-Phi{p:g}' for s, T, p in CASES]
)
def test_cold_start_converges_on_first_attempt(scale, T, Phi):
    """One attempt from the warm start converges inside the gate, with dlnO/dlog10fO2 finite and > 0."""
    target = _targets(scale)
    out = equilibrium_atmosphere_authoritative_O(
        dict(target),
        _ddict(T=T, Phi=Phi),
        fO2_hint=2.0,
        random_seed=42,
        **{**SOLVE_KW, 'nguess': 1},
    )
    assert np.all(_gate_ratio(out, target) <= 1.0)
    assert -12.0 <= out['fO2_shift_derived'] <= 12.0
    assert np.isfinite(out['dlnO_dlog10fO2']) and out['dlnO_dlog10fO2'] > 0.0
