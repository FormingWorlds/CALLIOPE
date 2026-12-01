"""The IW buffer above the calibration range of Hirschmann (2021): the `sastre27` buffer.

Below the anchor pressure Pa(T) the buffer is `OxygenFugacity.hirschmann` itself: Pa = 100 GPa
at T <= 3000 K, and the Eq. 18 fcc/hcp pressure at 3000 K (66.509 GPa) above, where the
Hirschmann (2021) fit is still on its fcc/bcc set. Above Pa the pressure term of
Fe + 1/2 O2 = FeO is added,

    d log10 fO2 / dP = 2 (V_FeO - V_Fe) / (R T ln 10),

with Fe volumes from PALEOS (hcp from Miozzi et al. 2020 and Hakim et al. 2018, liquid from Luo
et al. 2024), FeO volumes from Komabayashi (2014, B1 and liquid), and the phase switch at the
Anzellini et al. (2013) iron melting curve. Three C1 smoothstep blends remove the steps and kinks
of this rule: solid to liquid across `DT_MELT` around the melting curve, the Hirschmann slope
to the volume term over `DP_ANCHOR` above Pa, and the two anchors over `T_ANCHOR_BLEND`. The
blend widths are a smoothing choice, not physics. Pressures are in GPa, temperatures in K,
volumes in cm3/mol. `docs/Explanations/oxygen_fugacity.md` gives the derivation and the limits.
"""

from __future__ import annotations

import logging
from importlib.resources import files

import numpy as np
from scipy.interpolate import RectBivariateSpline

from .constants import R_gas
from .oxygen_fugacity import _H21_FCC_BCC, _H21_HCP, OxygenFugacity

log = logging.getLogger('fwl.' + __name__)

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

# Anchors (GPa) and the blends (module constants: a smoothing choice, not physics).
P_ANCHOR_COLD = 100.0
P_ANCHOR_HOT = -18.64 + 0.04359 * 3000.0 - 5.069e-06 * 3000.0**2  # Eq. 18 at 3000 K
T_ANCHOR_BLEND = (3000.0, 3200.0)  # K
DP_ANCHOR = 10.0  # GPa
DT_MELT = 200.0  # K
P_MAX = 1.0e4  # GPa: top of the PALEOS Fe table
P_MONOTONIC = (
    4.0e3  # GPa: above, the extrapolated K14 FeO turns denser than Fe (FLAG_NOT_MONOTONIC)
)
T_RANGE = (300.0, 30000.0)  # K: T range of the PALEOS Fe table

# Flag bits of `sastre27_flags`.
FLAG_T_EXTRAPOLATED = 1  # T > 3000 K: the Hirschmann (2021) anchor is extrapolated in T
FLAG_MELT_SIDE = 2  # P > 136 GPa: no melt data constrain Delta-IW there
FLAG_FE2O = 4  # P > 288 GPa: Fe2O is stable, the Fe + FeO reaction is metastable
FLAG_K14_RANGE = 8  # FeO above the Komabayashi (2014) database: P > 350 GPa or T > 7000 K
FLAG_FEO_B1 = 16  # P > 255 GPa: K14 has only B1 FeO; B8/B2 FeO is stable there
FLAG_NOT_MONOTONIC = 32  # P > 4 TPa: V_FeO - V_Fe changes sign, the buffer can fall with P
FLAG_OUTSIDE_TABLE = (
    64  # above the anchor and outside the Fe table: volumes at its nearest edge
)

_N_QUAD = 64  # Gauss-Legendre nodes per integration segment
_FE_TABLE = None
_WARNED = False


def smoothstep(x):
    """C1 smoothstep 3x^2 - 2x^3 of x clipped to [0, 1]."""
    x = np.clip(x, 0.0, 1.0)
    return x * x * (3.0 - 2.0 * x)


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
    """Komabayashi (2014) FeO volume [cm3/mol] of `phase` ('solid' B1 or 'liquid') at P [GPa], T [K]."""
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


def _fe_table():
    """Cubic splines of the PALEOS Fe log10 volumes (hcp, liquid) on (log10 P, log10 T), built once
    per process; cubic because a bilinear table biases the long pressure integral."""
    global _FE_TABLE
    if _FE_TABLE is None:
        with np.load(files('calliope') / 'data' / 'paleos_fe_volumes.npz') as d:
            lp, lt = d['log10_P'], d['log10_T']
            _FE_TABLE = {
                ph: RectBivariateSpline(lp, lt, d[key].astype(float), kx=3, ky=3)
                for ph, key in (('solid', 'log10_V_hcp'), ('liquid', 'log10_V_liq'))
            }
    return _FE_TABLE


def fe_volume(P, T, phase):
    """PALEOS Fe volume [cm3/mol] of `phase` ('solid' hcp or 'liquid') at P [GPa], T [K]."""
    P, T = np.broadcast_arrays(np.asarray(P, dtype=float), np.asarray(T, dtype=float))
    spline = _fe_table()[phase]
    (p0, p1), (t0, t1) = spline.get_knots()[0][[0, -1]], spline.get_knots()[1][[0, -1]]
    x, y = np.clip(np.log10(P), p0, p1), np.clip(np.log10(T), t0, t1)  # nearest edge outside
    return 10.0 ** spline.ev(x, y).reshape(P.shape)


def volume_slope(P, T, dt_melt=DT_MELT):
    """2 (V_FeO - V_Fe) / (R T ln 10) [1/GPa], blended from solid to liquid across `dt_melt`
    around the iron melting curve (a step at the curve when `dt_melt` is 0)."""
    P, T = np.broadcast_arrays(np.asarray(P, dtype=float), np.asarray(T, dtype=float))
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


def _h21_slope(T, P, coeffs, h=1e-4):
    """d log10 fO2 / dP [1/GPa] of one Hirschmann (2021) set, central difference."""
    return (_h21_set(T, P + h, coeffs) - _h21_set(T, P - h, coeffs)) / (2 * h)


def _above_anchor(T, P, Pa, coeffs, anchor_value, dp_anchor, dt_melt):
    """anchor_value + int_Pa^P of the slope that blends the Hirschmann set `coeffs` into the
    volume term over `dp_anchor`; T, P arrays of one shape with P > Pa."""
    x, w = np.polynomial.legendre.leggauss(_N_QUAD)
    out = np.array(anchor_value, dtype=float, copy=True)
    edges = [Pa, Pa + dp_anchor] if dp_anchor > 0 else [Pa]
    for lo, hi in zip(edges, edges[1:] + [None]):
        top = P if hi is None else np.minimum(P, hi)
        span = np.maximum(top - lo, 0.0)
        if not np.any(span > 0):
            continue
        n_seg = (
            1
            if hi is not None
            else int(np.ceil(np.max(np.log10(np.maximum(top, lo) / lo)) / 0.05)) or 1
        )
        for k in range(n_seg):  # log-spaced sub-segments keep the quadrature exact to ~1e-10
            a = lo * (np.maximum(top, lo) / lo) ** (k / n_seg)
            b = lo * (np.maximum(top, lo) / lo) ** ((k + 1) / n_seg)
            q = 0.5 * (b - a)[..., None] * x + 0.5 * (b + a)[..., None]
            g = volume_slope(q, T[..., None], dt_melt)
            if hi is not None:
                s = smoothstep((q - Pa) / dp_anchor)
                g = (1 - s) * _h21_slope(T[..., None], q, coeffs) + s * g
            out = out + np.sum(w * g, axis=-1) * 0.5 * (b - a)
    return out


def _as_float(T, P):
    """T and P as float arrays of one shape; TypeError for a bool, which numpy reads as 0 or 1."""
    if any(np.asarray(v).dtype == bool for v in (T, P)):
        raise TypeError('sastre27 needs numbers for T [K] and P [GPa], got a bool.')
    return (np.array(v, dtype=float) for v in np.broadcast_arrays(T, P))


def _check(T, P):
    """Raise ValueError for inputs outside the domain of `sastre27`."""
    if not (np.all(np.isfinite(T)) and np.all(np.isfinite(P))):
        raise ValueError('sastre27 needs finite T [K] and P [GPa].')
    if np.any(T <= 0) or np.any(P < 0):
        raise ValueError(f'sastre27 needs T > 0 K and P >= 0, got T={T}, P={P}.')


def sastre27(T, P, dp_anchor=DP_ANCHOR, dt_melt=DT_MELT, t_blend=T_ANCHOR_BLEND):
    """log10 fO2 [bar] of the `sastre27` IW buffer at T [K] and P [GPa].

    Equal to `OxygenFugacity.hirschmann` (bit for bit) at P <= 66.509 GPa, and at P <= 100 GPa
    for T <= 3000 K; above, the anchor value plus the blended pressure term (module docstring).
    The keyword arguments exist for the continuity tests; callers use the defaults.

    Raises
    ------
    TypeError
        T or P is a bool.
    ValueError
        T or P not finite, T <= 0 or P < 0, or a blend width not finite or negative
        (`t_blend` must rise from 0 K). Points outside the Fe table (P > `P_MAX`, or T outside
        `T_RANGE` above 66.509 GPa) are computed with the Fe volumes at the nearest table edge
        and carry FLAG_OUTSIDE_TABLE.
    """
    global _WARNED
    T, P = _as_float(T, P)
    _check(T, P)
    widths = (dp_anchor, dt_melt, *t_blend)
    if not np.all(np.isfinite(widths)) or min(dp_anchor, dt_melt, *np.diff((0, *t_blend))) < 0:
        raise ValueError(
            f'sastre27 blend widths must be finite and >= 0 from 0 K, got {widths}.'
        )
    hirsch = OxygenFugacity('hirschmann').hirschmann
    h = np.asarray(hirsch(T, P * 1e4), dtype=float)
    span = t_blend[1] - t_blend[0]
    w = smoothstep((T - t_blend[0]) / span) if span > 0 else (T > t_blend[0]).astype(float)
    out = h.copy()
    parts = []
    for Pa, coeffs, need in (
        (P_ANCHOR_COLD, _H21_HCP, w < 1),
        (P_ANCHOR_HOT, _H21_FCC_BCC, w > 0),
    ):
        f = h.copy()
        m = (P > Pa) & need
        if np.any(m):
            f[m] = _above_anchor(
                T[m], P[m], Pa, coeffs, hirsch(T[m], Pa * 1e4), dp_anchor, dt_melt
            )
        parts.append(f)
    deep = P > P_ANCHOR_HOT
    out[deep] = np.where(
        w == 0, parts[0], np.where(w == 1, parts[1], (1 - w) * parts[0] + w * parts[1])
    )[deep]
    flags = sastre27_flags(T, P)
    if not _WARNED and np.any(flags):
        log.warning(
            'sastre27 IW buffer used outside its well-constrained range (flag bits %s); '
            'see calliope.iw_pressure.sastre27_flags',
            sorted({int(b) for b in (1, 2, 4, 8, 16, 32, 64) if np.any(flags & b)}),
        )
        _WARNED = True
    return out[()]


def sastre27_flags(T, P):
    """Bit mask per point of the limits that `sastre27` passes at T [K] and P [GPa] (FLAG_*)."""
    T, P = _as_float(T, P)
    _check(T, P)
    deep = P > P_ANCHOR_HOT
    return (
        FLAG_T_EXTRAPOLATED * (T > 3000.0)
        + FLAG_MELT_SIDE * (P > 136.0)
        + FLAG_FE2O * (P > 288.0)
        + FLAG_K14_RANGE * (deep & ((P > K14_P_MAX) | (T > K14_T_MAX)))
        + FLAG_FEO_B1 * (P > 255.0)
        + FLAG_NOT_MONOTONIC * (P > P_MONOTONIC)
        + FLAG_OUTSIDE_TABLE * (deep & ((P > P_MAX) | (T < T_RANGE[0]) | (T > T_RANGE[1])))
    ).astype(int)[()]
