"""Property tests for `src/calliope/iw_pressure.py` over the full input domain of `sastre27`.

Invariants and contract clauses:

- Every test runs with `derandomize=True`, so the examples repeat across runs.
- Valid input (T in (0, 30000] K, P in [0, 12000] GPa): a finite value, flags in [0, 127], and
  `hirschmann` itself at P <= 66.509 GPa, except within 2 GPa of its fcc/hcp boundary at
  T >= 1000 K.
- Monotonic in P from the hot anchor to 4 TPa at 1000 to 30000 K, over steps of 1 GPa or more.
- Invalid input raises for both `sastre27` and `sastre27_flags`: NaN, inf, T <= 0, P < 0
  (ValueError) and a bool where a number belongs (TypeError).
- The blend widths `dp_anchor`, `dt_melt`, `dp_fcc_hcp` and `t_blend` accept finite values >= 0
  (ascending for `t_blend`) and raise ValueError for NaN, inf or a negative width.
- `OxygenFugacity` accepts only the names in `FO2_MODELS`.
- Bit 16 (B1 FeO outside its field) never clears as P grows at fixed T, and `p_feo_b1_top` is
  continuous with a slope of at most 63 MPa/K and lies below both Ozawa et al. lines.

Commands: `docs/How-to/build_tests.md`.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

pytest.importorskip('hypothesis')

from hypothesis import assume, example, given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

import calliope.iw_pressure as iw  # noqa: E402
from calliope.oxygen_fugacity import FO2_MODELS, OxygenFugacity  # noqa: E402

pytestmark = [pytest.mark.unit, pytest.mark.timeout(120)]

T_OK = st.floats(min_value=1e-3, max_value=3.0e4, allow_nan=False, allow_infinity=False)
P_OK = st.floats(min_value=0.0, max_value=1.2e4, allow_nan=False, allow_infinity=False)
BAD_T = st.sampled_from([math.nan, math.inf, -math.inf, 0.0, -0.0, -1.0, -5000.0])
BAD_P = st.sampled_from([math.nan, math.inf, -math.inf, -1e-9, -1.0, -1.0e4])
BAD_WIDTH = st.sampled_from([math.nan, math.inf, -math.inf, -1e-9, -10.0])


@pytest.mark.physics_invariant
@given(T=T_OK, P=P_OK)
@example(T=8428.0, P=1230.0)
@example(T=3000.0, P=100.0)
@example(T=1e-3, P=0.0)
@example(T=3.0e4, P=1.2e4)
@settings(derandomize=True, deadline=None, max_examples=60)
def test_valid_input_gives_a_finite_value_and_flags(T, P):
    """Finite value and flags in [0, 127] everywhere; `hirschmann` itself below the hot
    anchor."""
    y = float(iw.sastre27(T, P))
    assert math.isfinite(y)
    f = int(iw.sastre27_flags(T, P))
    assert 0 <= f <= 127
    x0, x1, x2 = iw._H21_FCC_HCP
    Tb = min(max(T, 1000.0), -x1 / (2 * x2))
    far = (
        T < 1000.0 or abs(P - (x0 + x1 * Tb + x2 * Tb * Tb)) >= 2.0
    )  # outside the fcc/hcp blend
    if P <= iw.P_ANCHOR_HOT and far:
        assert y == float(OxygenFugacity('hirschmann').hirschmann(T, P * 1e4))


@pytest.mark.physics_invariant
@given(
    T=st.floats(min_value=1000.0, max_value=3.0e4),
    P1=st.floats(min_value=iw.P_ANCHOR_HOT, max_value=iw.P_MONOTONIC),
    P2=st.floats(min_value=iw.P_ANCHOR_HOT, max_value=iw.P_MONOTONIC),
)
@example(T=1000.0, P1=iw.P_ANCHOR_HOT, P2=iw.P_MONOTONIC)
@settings(derandomize=True, deadline=None, max_examples=40)
def test_rises_with_pressure_between_any_two_pressures(T, P1, P2):
    """log10 fO2 at the higher of 2 pressures (1 GPa apart or more) is the larger, and
    neither carries FLAG_NOT_MONOTONIC."""
    lo, hi = sorted((P1, P2))
    lo = min(lo, hi - 1.0)
    y = iw.sastre27(T, np.array([lo, hi]))
    assert y[1] > y[0]
    assert not np.any(iw.sastre27_flags(T, np.array([lo, hi])) & iw.FLAG_NOT_MONOTONIC)


@given(T=BAD_T, P=P_OK)
@settings(derandomize=True, deadline=None, max_examples=20)
def test_invalid_temperature_raises(T, P):
    """NaN, inf and T <= 0 raise ValueError, for the value and for the flags, also through the
    `OxygenFugacity` methods with P in bar."""
    of = OxygenFugacity('sastre27')
    for call in (iw.sastre27, iw.sastre27_flags):
        with pytest.raises(ValueError, match='sastre27 needs'):
            call(T, P)
    for call in (of.sastre27, of.sastre27_flags):
        with pytest.raises(ValueError, match='sastre27 needs'):
            call(T, P * 1e4)


@given(T=T_OK, P=BAD_P)
@settings(derandomize=True, deadline=None, max_examples=20)
def test_invalid_pressure_raises(T, P):
    """NaN, inf and P < 0 raise ValueError, for the value and for the flags, also through the
    `OxygenFugacity` methods with P in bar."""
    of = OxygenFugacity('sastre27')
    for call in (iw.sastre27, iw.sastre27_flags):
        with pytest.raises(ValueError, match='sastre27 needs'):
            call(T, P)
    for call in (of.sastre27, of.sastre27_flags):
        with pytest.raises(ValueError, match='sastre27 needs'):
            call(T, P * 1e4)


@given(bad=st.sampled_from([True, False, np.array([True, False])]), first=st.booleans())
@settings(derandomize=True, deadline=None, max_examples=10)
def test_bool_input_raises_type_error(bad, first):
    """A bool (for example a TOML `true`) where T or P belongs raises TypeError, not 1 K."""
    args = (bad, 100.0) if first else (5000.0, bad)
    with pytest.raises(TypeError, match='bool'):
        iw.sastre27(*args)
    with pytest.raises(TypeError, match='bool'):
        iw.sastre27_flags(*args)


@given(
    name=st.sampled_from(
        ['dp_anchor', 'dt_melt', 'dp_fcc_hcp', 't_blend_lo', 't_blend_hi', 't_blend_order']
    ),
    bad=BAD_WIDTH,
)
@settings(derandomize=True, deadline=None, max_examples=40)
def test_invalid_blend_width_raises(name, bad):
    """A NaN, inf or negative width, or a descending `t_blend`, raises instead of switching the
    blend off."""
    kw = {
        'dp_anchor': {'dp_anchor': bad},
        'dt_melt': {'dt_melt': bad},
        'dp_fcc_hcp': {'dp_fcc_hcp': bad},
        't_blend_lo': {'t_blend': (bad, 3200.0)},
        't_blend_hi': {'t_blend': (3000.0, bad)},
        't_blend_order': {'t_blend': (3200.0, 3000.0)},
    }[name]
    with pytest.raises(ValueError, match='blend'):
        iw._evaluate(5000.0, 300.0, **kw)


@given(
    dp=st.floats(min_value=0.0, max_value=50.0),
    dt=st.floats(min_value=0.0, max_value=1000.0),
    dw=st.floats(min_value=0.0, max_value=40.0),
    t0=st.floats(min_value=2000.0, max_value=4000.0),
    span=st.floats(min_value=0.0, max_value=1000.0),
)
@example(dp=0.0, dt=0.0, dw=0.0, t0=3000.0, span=0.0)
@settings(derandomize=True, deadline=None, max_examples=30)
def test_valid_blend_widths_give_a_finite_value(dp, dt, dw, t0, span):
    """Every finite width >= 0, including 0 (no blend), gives a finite value, and no width
    changes the value below the hot anchor."""
    kw = {'dp_anchor': dp, 'dt_melt': dt, 'dp_fcc_hcp': dw, 't_blend': (t0, t0 + span)}
    assert math.isfinite(float(iw._evaluate(5000.0, 300.0, **kw)))
    assert iw._evaluate(5000.0, 50.0, **kw) == iw.sastre27(5000.0, 50.0)


@given(name=st.one_of(st.text(max_size=12), st.sampled_from([True, 1.0, None, 'Sastre27'])))
@example(name='sastre27 ')
@settings(derandomize=True, deadline=None, max_examples=40)
def test_buffer_name_outside_the_list_raises(name):
    """Only the names in FO2_MODELS give a buffer; any other value raises ValueError."""
    assume(name not in FO2_MODELS)
    with pytest.raises(ValueError, match='Unknown IW buffer'):
        OxygenFugacity(name)


@pytest.mark.physics_invariant
@given(T=T_OK, P=P_OK, dP=st.floats(min_value=0.0, max_value=1.0e4))
@example(T=5000.0, P=221.878, dP=1.0)  # on the B1/B2 line
@example(T=7000.0, P=300.0, dP=300.0)  # liquid, then solid again
@settings(derandomize=True, deadline=None, max_examples=80)
def test_bit_16_once_set_stays_set_at_higher_pressure(T, P, dP):
    """The anchor in use does not move with P, the iron melting curve rises with P and the top
    of the B1 field does not depend on P, so bit 16 never clears as P grows; nor do the bits of
    the fixed pressure limits (2, 4 and 32)."""
    lo, hi = int(iw.sastre27_flags(T, P)), int(iw.sastre27_flags(T, P + dP))
    assert not (lo & iw.FLAG_FEO_B1) or hi & iw.FLAG_FEO_B1
    fixed = iw.FLAG_MELT_SIDE | iw.FLAG_FE2O | iw.FLAG_NOT_MONOTONIC
    assert lo & fixed & ~hi == 0


@pytest.mark.physics_invariant
@given(T=T_OK, dT=st.floats(min_value=0.0, max_value=100.0))
@example(T=250.878 / 0.0692, dT=1.0)  # the crossing of the 2 lines
@example(T=999.5, dT=1.0)  # the end of the hold at 65 GPa
@settings(derandomize=True, deadline=None, max_examples=80)
def test_top_of_the_b1_field_is_continuous_and_below_both_lines(T, dT):
    """`p_feo_b1_top` changes by at most 63 MPa/K and never exceeds either line."""
    a, b = float(iw.p_feo_b1_top(T)), float(iw.p_feo_b1_top(T + dT))
    assert abs(b - a) <= 0.063 * dT * (1 + 1e-9) + 1e-9
    assert a <= 65.0 + 0.063 * max(T - 1000.0, 0.0) + 1e-9
    assert a <= 230.0 - 0.0062 * (T - 3690.0) + 1e-9
