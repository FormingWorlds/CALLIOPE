"""The IW buffer above the calibration range of Hirschmann (2021): the `sastre27` buffer.

Below the anchor pressure Pa(T) the buffer is `OxygenFugacity.hirschmann` itself: Pa = 100 GPa
at T <= 3000 K, and the Eq. 18 fcc/hcp pressure at 3000 K (66.509 GPa) above, where the
Hirschmann (2021) fit is still on its fcc/bcc set. From 1000 K the step of the fit at its Eq. 18
boundary is blended over `DP_FCC_HCP`; below 1000 K it is kept. Above Pa the pressure term of
Fe + 1/2 O2 = FeO is added,

    d log10 fO2 / dP = 2 (V_FeO - V_Fe) / (R T ln 10),

with Fe volumes from PALEOS (hcp from Miozzi et al. 2020 and Hakim et al. 2018, liquid from Luo
et al. 2024), FeO volumes from Komabayashi (2014, B1 and liquid), and the phase switch at the
Anzellini et al. (2013) iron melting curve. Three C1 smoothstep blends remove the steps and
kinks of this rule: solid to liquid across `DT_MELT` around the melting curve, the Hirschmann
slope to the volume term over `DP_ANCHOR` above Pa, and the two anchors over `T_ANCHOR_BLEND`.
A fourth, C2 blend joins the fcc/bcc and hcp sets of the fit over `DP_FCC_HCP`; where its
window covers Pa (3000 to about 3162 K) the part above Pa starts from the value and the slope of
this blend, so the slope is continuous there too.
The blend widths are a smoothing choice, not physics. Pressures are in GPa, temperatures in K,
volumes in cm3/mol. `docs/Explanations/oxygen_fugacity.md` gives the derivation and the limits.
"""

from __future__ import annotations

import functools
import logging
from importlib.resources import as_file, files

import numpy as np
from scipy.interpolate import RectBivariateSpline

from .constants import R_gas
from .oxygen_fugacity import (
    _H21_FCC_BCC,
    _H21_FCC_HCP,
    _H21_FCC_HCP_T_RANGE,
    _H21_HCP,
    OxygenFugacity,
)

log = logging.getLogger('fwl.' + __name__)
_hirsch = OxygenFugacity('hirschmann').hirschmann

# Komabayashi (2014, JGR 119, 4164) Table 2: V0 [cm3/mol], K0 [GPa], K', alpha0 [1/K], delta0,
# kappa; Vinet at 298 K (Eq. 3) and the Anderson-Grueneisen expansivity (Eq. 5).
K14_FEO = {
    'solid': (12.256, 149.0, 3.83, 4.5e-5, 4.25, 1.4),
    'liquid': (13.16, 128.0, 3.85, 4.7e-5, 4.5, 1.4),
}
K14_P_MAX, K14_T_MAX = 350.0, 7000.0  # GPa, K: range of the Komabayashi (2014) database

# Anzellini et al. (2013, Science 340, 464) Simon fits of the iron melting curve: (P0, T0)
# below and the gamma-epsilon-liquid triple point (P_TP, T_TP) above, with (a, c) per branch.
ANZ_LOW = (5.2, 1991.0, 27.39, 2.38)
ANZ_HIGH = (98.5, 3712.0, 161.2, 1.72)

# Limits of the data (GPa, K) that the flags of `sastre27_flags` mark.
T_H21_MIN, T_H21_MAX = 1000.0, 3000.0  # T range of the Hirschmann (2021) calibration (p. 80)
P_MELT_DATA = 136.0  # top of the melt data that constrain Delta-IW
P_FE2O = 288.0  # onset of stable Fe2O
# Top of the B1 FeO field, (P [GPa], T [K], dP/dT [GPa/K]) per line: B1/B8 from the triple point
# of Fei and Mao (1994) (Ozawa et al. 2010, p. 161), B1/B2 (Ozawa et al. 2011, p. 792).
FEO_B1_B8 = (65.0, 1000.0, 0.063)
FEO_B1_B2 = (230.0, 3690.0, -0.0062)
P_MONOTONIC = 4.0e3  # above, the extrapolated K14 FeO turns denser than Fe
P_MAX, T_RANGE = 1.0e4, (300.0, 30000.0)  # range of the PALEOS Fe table

# Anchors (GPa) and the blends (module constants: a smoothing choice, not physics).
P_ANCHOR_COLD = 100.0
P_ANCHOR_HOT = sum(c * T_H21_MAX**k for k, c in enumerate(_H21_FCC_HCP))  # Eq. 18 at 3000 K
T_ANCHOR_BLEND = (T_H21_MAX, 3200.0)  # K
DP_ANCHOR = 10.0  # GPa
DT_MELT = 200.0  # K
DP_FCC_HCP = 4.0  # GPa, the fcc/hcp blend of the Hirschmann fit, from T_H21_MIN up

# Flag bits of `sastre27_flags`.
FLAG_T_EXTRAPOLATED = 1  # T outside 1000-3000 K: the Hirschmann (2021) fit is extrapolated in T
FLAG_MELT_SIDE = 2  # P > 136 GPa: no melt data constrain Delta-IW there
FLAG_FE2O = 4  # P > 288 GPa: Fe2O is stable, the Fe + FeO reaction is metastable
FLAG_K14_RANGE = 8  # FeO above the Komabayashi (2014) database: P > 350 GPa or T > 7000 K
FLAG_FEO_B1 = 16  # the volume term uses K14 B1 FeO where B8 or B2 FeO is stable
FLAG_NOT_MONOTONIC = 32  # P > 4 TPa: V_FeO - V_Fe changes sign, the buffer can fall with P
FLAG_OUTSIDE_TABLE = 64  # above the anchor, outside the Fe table: volumes at its nearest edge

_N_QUAD = 64  # Gauss-Legendre nodes per integration segment
_WARNED = False


def smoothstep(x):
    """C1 smoothstep 3x^2 - 2x^3 of x clipped to [0, 1]."""
    x = np.clip(x, 0.0, 1.0)
    return x * x * (3.0 - 2.0 * x)


def smootherstep(x):
    """C2 smoothstep 6x^5 - 15x^4 + 10x^3 of x clipped to [0, 1] (zero slope and curvature at
    both ends)."""
    x = np.clip(x, 0.0, 1.0)
    return x**3 * (x * (6.0 * x - 15.0) + 10.0)


def t_melt_fe(P):
    """Iron melting temperature [K] at P [GPa]: Anzellini et al. (2013) Eq. 2 below the
    gamma-epsilon-liquid triple point, Eq. 3 above it."""
    P = np.asarray(P, dtype=float)
    lo = ANZ_LOW[1] * ((P - ANZ_LOW[0]) / ANZ_LOW[2] + 1.0) ** (1.0 / ANZ_LOW[3])
    hi = ANZ_HIGH[1] * ((P - ANZ_HIGH[0]) / ANZ_HIGH[2] + 1.0) ** (1.0 / ANZ_HIGH[3])
    return np.where(P < ANZ_HIGH[0], lo, hi)


def _vinet(x, K0, Kp):
    """Vinet pressure [GPa] at x = (V/V0)^(1/3)."""
    return 3.0 * K0 * (1.0 - x) / x**2 * np.exp(1.5 * (Kp - 1.0) * (1.0 - x))


def feo_volume(P, T, phase):
    """Komabayashi (2014) FeO volume [cm3/mol] of `phase` ('solid' B1 or 'liquid') at P [GPa],
    T [K]."""
    return k14_volume(P, T, K14_FEO[phase])


def k14_volume(P, T, params):
    """Volume [cm3/mol] at P [GPa], T [K] from one Komabayashi (2014) Table 2 row `params`:
    the 298 K Vinet volume (Eq. 3) expanded with the Anderson-Grueneisen alpha (Eq. 5)."""
    V0, K0, Kp, a0, d0, kap = params
    P, T = np.broadcast_arrays(np.asarray(P, dtype=float), np.asarray(T, dtype=float))
    lo, hi = np.full(P.shape, 0.1), np.ones(P.shape)  # x bracket: V/V0 from 1e-3 to 1
    for _ in range(60):  # Vinet P(x) falls monotonically with x: bisection to ~1e-18 in x
        mid = 0.5 * (lo + hi)
        above = _vinet(mid, K0, Kp) > P
        lo, hi = np.where(above, mid, lo), np.where(above, hi, mid)
    eta = (0.5 * (lo + hi)) ** 3
    alpha = a0 * np.exp(-(d0 / kap) * (1.0 - eta**kap))
    return V0 * eta * np.exp(alpha * (T - 298.0))


@functools.cache
def _fe_table():
    """Cubic splines of the PALEOS Fe log10 volumes (hcp, liquid) on (log10 P, log10 T), built
    once per process; cubic because a bilinear table biases the long pressure integral."""
    with as_file(files('calliope') / 'data' / 'paleos_fe_volumes.npz') as f, np.load(f) as d:
        lp, lt = d['log10_P'], d['log10_T']
        return {
            ph: RectBivariateSpline(lp, lt, d[key].astype(float), kx=3, ky=3)
            for ph, key in (('solid', 'log10_V_hcp'), ('liquid', 'log10_V_liq'))
        }


def fe_volume(P, T, phase):
    """PALEOS Fe volume [cm3/mol] of `phase` ('solid' hcp or 'liquid') at P [GPa], T [K].

    Valid from 60 GPa, the lowest pressure of the table: below it the 60 GPa value is returned
    without a warning, and T is held to 300-30000 K the same way. `sastre27` calls it only above
    its anchors, from `P_ANCHOR_HOT` up."""
    P, T = np.broadcast_arrays(np.asarray(P, dtype=float), np.asarray(T, dtype=float))
    spline = _fe_table()[phase]
    (p0, p1), (t0, t1) = spline.get_knots()[0][[0, -1]], spline.get_knots()[1][[0, -1]]
    x, y = np.clip(np.log10(P), p0, p1), np.clip(np.log10(T), t0, t1)  # nearest edge outside
    return 10.0 ** spline.ev(x, y).reshape(P.shape)


def p_feo_b1_top(T):
    """Pressure [GPa] above which FeO is not B1 at T [K]: the lower of the B1/B8 line (held at
    its 1000 K value below 1000 K, where rhombohedral FeO takes over) and the B1/B2 line."""
    T = np.asarray(T, dtype=float)
    (p8, t8, s8), (p2, t2, s2) = FEO_B1_B8, FEO_B1_B2
    return np.minimum(p8 + s8 * np.maximum(T - t8, 0.0), p2 + s2 * (T - t2))


def volume_slope(P, T, dt_melt=DT_MELT):
    """2 (V_FeO - V_Fe) / (R T ln 10) [1/GPa], blended from solid to liquid across `dt_melt`
    around the iron melting curve (a step at the curve when `dt_melt` is 0).

    Valid from 60 GPa, as `fe_volume`; `sastre27` calls it only above its anchors."""
    T = np.asarray(T, dtype=float)
    dT = T - t_melt_fe(P)
    phi = smoothstep(dT / dt_melt + 0.5) if dt_melt > 0 else (dT > 0).astype(float)
    v_fe = (1 - phi) * fe_volume(P, T, 'solid') + phi * fe_volume(P, T, 'liquid')
    v_feo = (1 - phi) * feo_volume(P, T, 'solid') + phi * feo_volume(P, T, 'liquid')
    return 2.0e3 * (v_feo - v_fe) / (R_gas * T * np.log(10.0))


def _h21_set(T, P, coeffs):
    """One coefficient set of Hirschmann (2021) Table 1 at T [K], P [GPa]."""
    a, b, c, d = (
        m[0] + m[1] * P + m[2] * P**2 + m[3] * P**3 + m[4] * np.sqrt(P) for m in coeffs
    )
    return a + b * T + c * T * np.log(T) + d / T


def _window(T, P, width):
    """Distance [GPa] of P from the Eq. 18 boundary that `hirschmann` holds, and the mask of the
    fcc/hcp blend window (T >= 1000 K, within `width` / 2 of the boundary)."""
    x = P - sum(c * np.clip(T, *_H21_FCC_HCP_T_RANGE) ** k for k, c in enumerate(_H21_FCC_HCP))
    return x, (T >= T_H21_MIN) & (np.abs(x) < width / 2)


def _smooth_fcc_hcp(T, P, h, width):
    """`h`, the `hirschmann` value at T [K] and P [GPa], with its fcc/hcp step blended over
    `width` [GPa] around Eq. 18 at T >= 1000 K; unchanged elsewhere, and everywhere at width
    0."""
    T, P = np.broadcast_arrays(T, P)
    x, m = _window(T, P, width)
    s = smootherstep(x[m] / width + 0.5)
    h[m] = (1 - s) * _h21_set(T[m], P[m], _H21_FCC_BCC) + s * _h21_set(T[m], P[m], _H21_HCP)
    return h


def _slope_offset(T, Pa, coeffs, width):
    """P-slope [1/GPa] of the fcc/hcp blend at Pa minus that of the set `coeffs`, per T: the
    slope that the part above the anchor adds so that its slope matches the blend below. It
    includes the s'(P) (hcp - fcc) term and is exactly 0 where the window does not reach Pa."""
    x, m = _window(T, Pa, width)
    out = np.zeros(np.shape(T))
    t, u = T[m], x[m] / width + 0.5
    s, ds = smootherstep(u), 30.0 * (u * (1.0 - u)) ** 2 / width
    f, g = (_h21_set(t, Pa, c) for c in (_H21_FCC_BCC, _H21_HCP))
    df, dg = (_h21_slope(t, Pa, c) for c in (_H21_FCC_BCC, _H21_HCP))
    out[m] = (1 - s) * df + s * dg + ds * (g - f) - _h21_slope(t, Pa, coeffs)
    return out


def _h21_slope(T, P, coeffs, h=1e-4):
    """d log10 fO2 / dP [1/GPa] of one Hirschmann (2021) set, central difference."""
    return (_h21_set(T, P + h, coeffs) - _h21_set(T, P - h, coeffs)) / (2 * h)


def _above_anchor(T, P, Pa, coeffs, anchor_value, offset, dp_anchor, dt_melt):
    """anchor_value + int_Pa^P of the slope that blends the Hirschmann set `coeffs` (plus the
    per-row slope `offset`) into the volume term over `dp_anchor`; T, P arrays of one shape with
    P > Pa."""
    x, w = np.polynomial.legendre.leggauss(_N_QUAD)
    out = np.array(anchor_value, dtype=float)
    edges = [Pa, Pa + dp_anchor] if dp_anchor > 0 else [Pa]
    for lo, hi in zip(edges, edges[1:] + [None]):
        if hi is None:  # fixed 0.05 dex segments, cut at each point's own P
            n_seg = int(np.ceil(np.max(np.log10(P / lo)) / 0.05)) + 1
            cuts = [(lo * 10 ** (0.05 * k), lo * 10 ** (0.05 * (k + 1))) for k in range(n_seg)]
        else:
            cuts = [(lo, hi)]
        for e0, e1 in cuts:
            r = P > e0  # rows that reach this segment; the others add exactly 0
            if not np.any(r):
                continue
            a, b = e0, np.minimum(e1, P[r])  # e0 lies in [lo, P) for every row in r
            q = 0.5 * (b - a)[..., None] * x + 0.5 * (b + a)[..., None]
            g = volume_slope(q, T[r][..., None], dt_melt)
            if hi is not None:
                s = smoothstep((q - Pa) / dp_anchor)
                h21 = _h21_slope(T[r][..., None], q, coeffs) + offset[r][..., None]
                g = (1 - s) * h21 + s * g
            out[r] = out[r] + np.sum(w * g, axis=-1) * 0.5 * (b - a)
    return out


def _as_float(T, P):
    """T and P as checked float arrays of one shape: TypeError for a bool (numpy reads it as 0
    or 1) or a complex value, ValueError for non-finite values, T <= 0 or P < 0."""
    for v in (T, P):
        if np.asarray(v).dtype == bool or np.iscomplexobj(v):
            raise TypeError(
                f'sastre27 needs real numbers for T [K] and P, got {v!r} (bool or complex).'
            )
    T, P = (np.array(v, dtype=float) for v in np.broadcast_arrays(T, P))
    if not (np.all(np.isfinite(T)) and np.all(np.isfinite(P))):
        raise ValueError('sastre27 needs finite T [K] and P.')
    if np.any(T <= 0) or np.any(P < 0):
        raise ValueError(f'sastre27 needs T > 0 K and P >= 0, got T={T}, P={P}.')
    return T, P


def sastre27(T, P):
    """log10 fO2 [bar] of the `sastre27` IW buffer at T [K] and P [GPa].

    Equal to `OxygenFugacity.hirschmann` (bit for bit) at P <= 66.509 GPa, and at P <= 100 GPa
    for T <= 3000 K, except within `DP_FCC_HCP` / 2 (2 GPa) of its fcc/hcp boundary at T >= 1000
    K; above, the anchor value plus the blended pressure term (module docstring).
    `OxygenFugacity.sastre27(T, P_bar)` is the same buffer with P in bar.

    Raises
    ------
    TypeError
        T or P is a bool or complex.
    ValueError
        T or P not finite, T <= 0 or P < 0. Points outside the Fe table (P > `P_MAX`, or T
        outside `T_RANGE` above the anchor) are computed with the Fe volumes at the nearest
        table edge and carry FLAG_OUTSIDE_TABLE.
    """
    return _evaluate(T, P)


def _evaluate(T, P, **widths):
    """`sastre27` with the blend widths of `_sastre27` as keywords, for the continuity tests."""
    T, P = _as_float(T, P)
    return _sastre27(T, P, _hirsch(T, P * 1e4), **widths)


def _weight(T, t_blend):
    """Weight of the hot anchor: 0 at T <= t_blend[0], 1 at T >= t_blend[1]."""
    span = t_blend[1] - t_blend[0]
    return smoothstep((T - t_blend[0]) / span) if span > 0 else (T > t_blend[0]).astype(float)


def _sastre27(
    T,
    P,
    h,
    *,
    dp_anchor=DP_ANCHOR,
    dt_melt=DT_MELT,
    t_blend=T_ANCHOR_BLEND,
    dp_fcc_hcp=DP_FCC_HCP,
):
    """`sastre27` on checked float arrays T [K], P [GPa], with `h` the `hirschmann` value at
    the same points, which is returned below the anchor outside the fcc/hcp blend."""
    global _WARNED
    if len(t_blend) != 2:
        raise ValueError(f'sastre27 needs t_blend = (T_low, T_high), got {t_blend}.')
    widths = (dp_anchor, dt_melt, dp_fcc_hcp, *t_blend)
    if not np.all(np.isfinite(widths)) or min(*widths[:3], *np.diff((0, *t_blend))) < 0:
        raise ValueError(
            f'sastre27 blend widths must be finite and >= 0 from 0 K, got {widths}.'
        )
    h = _smooth_fcc_hcp(T, P, np.array(h, dtype=float), dp_fcc_hcp)
    w = _weight(T, t_blend)
    parts = []
    for Pa, coeffs, need in (
        (P_ANCHOR_COLD, _H21_HCP, w < 1),
        (P_ANCHOR_HOT, _H21_FCC_BCC, w > 0),
    ):
        f = h.copy()
        m = (P > Pa) & need
        if np.any(m):
            a = _smooth_fcc_hcp(T[m], Pa, np.array(_hirsch(T[m], Pa * 1e4)), dp_fcc_hcp)
            ds = _slope_offset(T[m], Pa, coeffs, dp_fcc_hcp)
            f[m] = _above_anchor(T[m], P[m], Pa, coeffs, a, ds, dp_anchor, dt_melt)
        parts.append(f)
    deep = P > P_ANCHOR_HOT
    blend = np.where(
        w == 0, parts[0], np.where(w == 1, parts[1], (1 - w) * parts[0] + w * parts[1])
    )
    h[deep] = blend[deep]  # explicit ends: 0 x a NaN part (hirschmann at 1e103 GPa) stays out
    flags = _flags(T, P, t_blend)
    if not _WARNED and np.any(flags):
        log.warning(
            'sastre27 IW buffer used outside its well-constrained range (flag bits %s); '
            'see calliope.iw_pressure.sastre27_flags',
            [1 << i for i in range(int(np.max(flags)).bit_length()) if np.any(flags & 1 << i)],
        )
        _WARNED = True
    return h[()]


def sastre27_flags(T, P):
    """Bit mask per point of the limits that `sastre27` passes at T [K] and P [GPa] (FLAG_*).
    The table, K14 and B1 bits apply only above the anchor in use: 100 GPa at T <= 3000 K,
    66.509 GPa above. The B1 bit also needs a B1 part in the volume term, T < iron melting +
    DT_MELT / 2; the melting curve rises with P, so the end point decides it for the whole
    integral."""
    T, P = _as_float(T, P)
    return _flags(T, P)


def _flags(T, P, t_blend=T_ANCHOR_BLEND):
    """`sastre27_flags` on checked float arrays, with the anchor blend of the value."""
    deep = P > np.where(_weight(T, t_blend) > 0, P_ANCHOR_HOT, P_ANCHOR_COLD)
    return (
        FLAG_T_EXTRAPOLATED * ((T < T_H21_MIN) | (T > T_H21_MAX))
        + FLAG_MELT_SIDE * (P > P_MELT_DATA)
        + FLAG_FE2O * (P > P_FE2O)
        + FLAG_K14_RANGE * (deep & ((P > K14_P_MAX) | (T > K14_T_MAX)))
        + FLAG_FEO_B1 * (deep & (T - t_melt_fe(P) < DT_MELT / 2) & (P > p_feo_b1_top(T)))
        + FLAG_NOT_MONOTONIC * (P > P_MONOTONIC)
        + FLAG_OUTSIDE_TABLE * (deep & ((P > P_MAX) | (T < T_RANGE[0]) | (T > T_RANGE[1])))
    ).astype(int)[()]
