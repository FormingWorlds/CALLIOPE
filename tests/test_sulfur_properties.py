"""Property tests of `src/calliope/sulfur.py` and of the setting ``ddict['sulfur_vapour']``.

Every test runs with ``derandomize=True``, so the examples repeat across runs. Domains: 200 to
6000 K, S2 pressures of 0 or 1e-30 to 1e5 bar, and every kind of wrong value of the setting.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip('hypothesis')

from hypothesis import given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

from calliope.constants import volatile_species  # noqa: E402
from calliope.solve import (  # noqa: E402
    equilibrium_atmosphere,
    equilibrium_atmosphere_authoritative_O,
)
from calliope.sulfur import allotrope_pressures  # noqa: E402

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

PLANET = dict(M_mantle=4e24, gravity=9.81, radius=6.371e6, T_magma=1500.0, Phi_global=0.0)
PLANET |= dict(fO2_shift_IW=0.0) | {f'{s}_included': 1 for s in volatile_species}
WRONG = (
    st.none()
    | st.integers()
    | st.floats()
    | st.text(max_size=5)
    | st.lists(st.booleans(), max_size=2)
)


@pytest.mark.physics_invariant
@settings(derandomize=True, max_examples=300, deadline=None)
@given(temp=st.floats(200.0, 6000.0), log_p=st.floats(-30.0, 5.0), more=st.floats(1.001, 10.0))
def test_pressures_are_positive_and_rise_with_s2(temp, log_p, more):
    """No NaN and no negative pressure, and each pressure rises with the S2 pressure."""
    p = 10.0**log_p
    low, high = (np.array(list(allotrope_pressures(x, temp).values())) for x in (p, more * p))
    assert np.all(low >= 0.0) and not np.any(np.isnan(high))
    seen = np.isfinite(high) & (low > 1e-290)
    assert np.all(high[seen] > low[seen])


@settings(derandomize=True, max_examples=100, deadline=None)
@given(value=WRONG)
def test_setting_accepts_only_true_and_false(value):
    """Any other value raises in both entry points, and the message names the setting."""
    options = PLANET | {'sulfur_vapour': value}
    budget = dict(H=1e20, C=1e20, N=1e19, S=1e21)
    for solve, target in (
        (equilibrium_atmosphere, budget),
        (equilibrium_atmosphere_authoritative_O, budget | {'O': 1e21}),
    ):
        with pytest.raises(ValueError, match='sulfur_vapour must be True or False'):
            solve(target, options, print_result=False)
    assert options['sulfur_vapour'] is value
