"""Property tests of the flag for 1 fluid of H2 and silicate melt.

- Invariant: at a fixed H2 share of the gas and a fixed temperature, 1 fluid stays 1 fluid as
  the pressure rises, and below 2 GPa it needs the H2 content of the critical point.
- Draws: the whole range of pressures, and as many beside the start of the flag below 2 GPa.

The physics, the reference pins and the limits are in ``tests/test_h2_melt.py``.
"""

from __future__ import annotations

import math

import pytest

pytest.importorskip('hypothesis')

from hypothesis import example, given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

from calliope import h2_melt as h2  # noqa: E402

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

LOG_2_GPA = math.log10(2.0e4)


def _flags(log_p, rise, share, temp):
    """Flags at 10**log_p bar and ``rise`` dex above; a flag of 1 must have its conditions."""
    flags = []
    for p in (10.0**log_p, 10.0 ** (log_p + rise)):
        x = h2.h2_mole_fraction(share * p, p, temp)
        flags.append(h2.is_miscible(p, temp, x))
        if flags[-1]:
            assert temp > h2.critical_temperature(p) and share > 0.0
            # 101577.48 ppmw is the content at X_CRIT
            assert p >= 2.0e4 or h2.h2_ppmw(share * p, p, temp) > 101577.4
    return flags


@pytest.mark.physics_invariant
@settings(max_examples=300, deadline=None, derandomize=True)
@given(
    log_p=st.floats(0.0, 6.0),
    rise=st.floats(0.0, 2.0),
    share=st.floats(0.0, 1.0),
    temp=st.floats(1000.0, 8000.0),
)
@example(log_p=math.log10(1.6e4), rise=0.1, share=1.0, temp=4000.0)
@example(log_p=math.log10(1.99e4), rise=0.01, share=1.0, temp=3486.0)
def test_gas_and_melt_stay_1_fluid_as_the_pressure_rises(log_p, rise, share, temp):
    """From 1 bar to 1e8 bar. The examples start at 1.6 GPa above T_C and 1.99 GPa below it."""
    low, high = _flags(log_p, rise, share, temp)
    assert low <= high
    assert temp > h2.critical_temperature(1.0e5) or not high


@pytest.mark.physics_invariant
def test_1_fluid_stays_1_fluid_below_2_gpa():
    """The same with both pressures between 1 and 2 GPa, where the H2 content sets the flag.

    Each of the 3 pairs of flags must come up in the draws, or they show nothing.
    """
    seen = set()

    @settings(max_examples=300, deadline=None, derandomize=True)
    @given(
        ends=st.tuples(st.floats(4.0, LOG_2_GPA - 1e-9), st.floats(4.0, LOG_2_GPA - 1e-9)),
        share=st.floats(0.6, 1.0),
        temp=st.floats(3400.0, 8000.0),
    )
    def check(ends, share, temp):
        low, high = sorted(ends)
        flags = _flags(low, high - low, share, temp)
        assert flags[0] <= flags[1]
        seen.add(tuple(flags))

    check()
    assert seen == {(False, False), (False, True), (True, True)}
