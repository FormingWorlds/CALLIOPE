"""H2 in silicate melt: basalt measurements and first-principles simulations in 1 equation.

The melt is a mixture of H2 and MgSiO3 with the activity model of Gilmore & Stixrude (2026),
https://doi.org/10.1038/s41586-025-09970-4, Eq. 8. ``x`` is the mole fraction of H2 on their
Eq. 1 basis, H2 / (H2 + MgO + SiO2). Pressures are in bar, temperatures in K.
``docs/Explanations/h2_melt.md`` derives the equations and states what is measured, what is
simulated and what is an extension.
"""

from __future__ import annotations

import math
from functools import lru_cache

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import fsolve

from .constants import R_gas, molar_mass, molar_mass_rock

# Excess Gibbs energy (A (1 - x) + B x) x (1 - x) (1 - T/TAU + P/PI): B, TAU and PI from
# the paper, A fitted to 15 basalt points (the paper has 75 kJ/mol).
A = 86.42e3  # J/mol
B = 424.0e3  # J/mol
TAU = 4400.0  # K
PI = -3.5e5  # bar

P_JOIN = 2.0e4  # bar: the simulations start here; below it the gas fugacity carries P
P_END = 1.0e5  # bar: end of the simulations, held above
V_H2_MELT = 1.06e-5  # m3/mol, H2 in basalt, Hirschmann et al. (2012)

# ln(f/p) of molecular H2 = sum c_i P^m (1000 K / T)^n with P in GPa, fitted to the equation
# of state of Chabrier & Debras (2021) without its dissociation, 1400-5000 K, 50 bar-3.2 GPa.
LN_PHI = ((1, 0, -0.14474), (1, 1, 1.66607), (1, 2, 0.14289), (2, 1, 0.01431), (2, 2, -0.1261))

# kg of H2 per kg of dry melt at 1 mol H2 per mol of (MgO + SiO2)
_MGSIO3 = molar_mass_rock['Mg'] + molar_mass_rock['Si'] + 3.0 * molar_mass['O']  # kg/mol
MASS_RATIO = 2.0 * molar_mass['H2'] / _MGSIO3

# d ln(a)/dx = 1/x + 2 lam (1 - x) (SLOPE_0 - SLOPE_1 x)
SLOPE_0 = B - 2.0 * A
SLOPE_1 = 3.0 * (B - A)
_SUM = SLOPE_0 + SLOPE_1
# Critical point: lam and x at which d ln(a)/dx and its derivative vanish
X_CRIT = (_SUM + math.sqrt(_SUM**2 - 3.0 * SLOPE_0 * SLOPE_1)) / (3.0 * SLOPE_1)
LAM_CRIT = 0.5 / (X_CRIT * (1.0 - X_CRIT) * (SLOPE_1 * X_CRIT - SLOPE_0))  # mol/J

_LAM_TOP = 10.0 * LAM_CRIT  # above it the largest activity is 1 to 1e-9
N_BISECT = 52  # halves a range of 700 in ln x to rounding error
X_MAX = 1.0 - 1.0e-12  # keeps the mass per dry melt finite where H2 replaces the melt


def interaction(p_total, temp):
    """Strength of the H2-silicate repulsion, (1 - T/TAU + P/PI) / (R T) [mol/J].

    The activity depends on T and P only through this number. P is held between 2 and 10
    GPa, the range of the simulations.
    """
    p = min(max(p_total, P_JOIN), P_END)
    return (1.0 - temp / TAU + p / PI) / (R_gas * temp)


def _excess(x, lam):
    """ln(activity / x) of H2 in the melt."""
    return lam * (1.0 - x) ** 2 * (A + 2.0 * (B - A) * x)


def _excess_silicate(x, lam):
    """ln(activity / (1 - x)) of the silicate."""
    return lam * x**2 * (B + 2.0 * (A - B) * (1.0 - x))


_EXCESS_MAX = _excess(SLOPE_0 / SLOPE_1, 1.0)  # J/mol, the maximum of _excess / lam


def _is_stable(x, lam):
    """True where the H2 activity rises with x; a mixture where it falls splits in 2 fluids."""
    return 1.0 + 2.0 * lam * x * (1.0 - x) * (SLOPE_0 - SLOPE_1 * x) > 0.0


def critical_temperature(p_total):
    """Temperature [K] above which H2 and silicate melt mix in any proportion."""
    p = min(max(p_total, P_JOIN), P_END)
    return (1.0 + p / PI) / (1.0 / TAU + LAM_CRIT * R_gas)


def is_miscible(p_total, temp, x):
    """True where the gas and a melt with the H2 mole fraction ``x`` are 1 fluid.

    From 2 GPa up this is each melt with H2 above the critical temperature. Below 2 GPa, an
    extension of the paper, the melt must also hold more H2 than ``X_CRIT``: it is then no
    longer the H2-poor one of 2 fluids. Under pure H2 both rules meet at the critical point.
    """
    return temp > critical_temperature(p_total) and x > (0.0 if p_total >= P_JOIN else X_CRIT)


@lru_cache(maxsize=1)
def _coexistence_line():
    """Spline of ln of the H2 activity at which melt and H2 fluid coexist, against lam.

    Both fluids have equal activities of H2 and of silicate there. The line runs from the
    critical point to ``_LAM_TOP``.

    Raises
    ------
    RuntimeError
        A point of the line does not solve the 2 equations with 2 stable fluids, 1 on each
        side of the critical fraction.
    """

    def unequal(state, lam_s):
        x, y = np.exp(state[0]), -np.expm1(state[1])  # H2 fractions of the melt and the fluid
        h2 = state[0] + _excess(x, lam_s) - np.log(y) - _excess(y, lam_s)
        silicate = np.log1p(-x) + _excess_silicate(x, lam_s)
        return h2, silicate - state[1] - _excess_silicate(y, lam_s)

    # At lam = LAM_CRIT (1 + s^2) both fractions are linear in s near s = 0.
    lam_s = LAM_CRIT * (1.0 + np.linspace(3.0, 0.02, 299) ** 2)
    states = [np.array([-lam_s[0] * A, -lam_s[0] * B])] * 2
    for value in lam_s:
        start = 2.0 * states[-1] - states[-2]
        states.append(fsolve(unequal, start, args=(value,), xtol=1.0e-10))
    states = np.array(states[2:]).T
    x, y = np.exp(states[0]), -np.expm1(states[1])
    # 1e-12 bounds the error of a fraction to 1.2e-8, the largest beside the critical point
    solved = np.abs(unequal(states, lam_s)).max() < 1e-12 and x.max() < X_CRIT < y.min()
    if not (solved and _is_stable(x, lam_s).all() and _is_stable(y, lam_s).all()):
        raise RuntimeError('H2 in melt: no convergence on the coexistence line')
    # Gibbs-Duhem along the coexistence line gives d ln(a) / d lam
    g_x, g_y = (z * (1.0 - z) * (A * (1.0 - z) + B * z) for z in (x, y))
    slope = ((1.0 - y) * g_x - (1.0 - x) * g_y) / (x - y)
    knots = np.append(lam_s, LAM_CRIT)[::-1]
    values = np.append(
        states[0] + _excess(x, lam_s), math.log(X_CRIT) + _excess(X_CRIT, LAM_CRIT)
    )[::-1]
    slopes = np.append(slope, _excess(X_CRIT, 1.0))[::-1]
    return CubicHermiteSpline(knots, values, slopes)


def ln_activity_max(lam):
    """ln of the largest H2 activity of the melt, that under pure H2 gas from 2 GPa up.

    Above ``LAM_CRIT`` the melt coexists with an H2 fluid at this activity. Below it no 2
    phases exist, and the line continues with the activity at the fraction where d ln(a)/dx is
    smallest; the 2 parts join at the critical point with the same slope. For a small lam that
    fraction is 1, and so is the activity.
    """
    if not 0.0 < lam < _LAM_TOP:
        return 0.0
    if lam > LAM_CRIT:
        return float(_coexistence_line()(lam))
    # t = 1/x of the least slope: t^3 + p t - q = 0 with p, q > 0 has 1 real root
    p, q = 2.0 * lam * _SUM, 4.0 * lam * SLOPE_1
    root = math.asinh(1.5 * q / p * math.sqrt(3.0 / p)) / 3.0
    x = min(0.5 / (math.sqrt(p / 3.0) * math.sinh(root)), 1.0)
    return math.log(x) + _excess(x, lam)


def _ln_phi(p, temp):
    """ln(fugacity / pressure) of molecular H2 at ``p`` [bar], fit ``LN_PHI``."""
    return sum(c * (p * 1.0e-4) ** m * (1.0e3 / temp) ** n for m, n, c in LN_PHI)


def _ln_gas_activity(p_h2, p_total, temp):
    """ln of the H2 activity of the gas against pure H2 fluid, an ideal mixture of gases.

    Below ``P_JOIN`` the reference stays pure H2 at ``P_JOIN``: the fugacity of the gas and
    the volume of the dissolved H2 carry the pressure from there.
    """
    if p_total >= P_JOIN:
        return math.log(p_h2) - math.log(p_total)
    volume = V_H2_MELT * (P_JOIN - p_total) * 1.0e5 / (R_gas * temp)
    fugacity = _ln_phi(p_total, temp) - _ln_phi(P_JOIN, temp)
    return math.log(p_h2) - math.log(P_JOIN) + fugacity + volume


def h2_mole_fraction(p_h2, p_total, temp):
    """Mole fraction H2 / (H2 + MgO + SiO2) of silicate melt under a gas with H2.

    Dilute H2 gets the activity r of the gas and pure H2 the largest activity a_max:
    a = r / (1 + r (1 / a_max - 1)). The fraction is the smallest root of the activity model,
    so it lies on the H2-poor side of the miscibility gap. From 2 GPa up, pure H2 at the
    critical temperature gives ``X_CRIT``.

    Parameters
    ----------
    p_h2 : float
        Partial pressure of molecular H2 [bar], >= 0; a value above ``p_total`` counts as it.
    p_total : float
        Total gas pressure [bar], >= 0.
    temp : float
        Temperature [K], > 0.

    Returns
    -------
    float
        Mole fraction, 0 to 1.

    Raises
    ------
    ValueError
        An input is not a number, a pressure is negative, or the temperature is not positive.
    """
    if not (p_h2 >= 0.0 and p_total >= 0.0 and 0.0 < temp < math.inf):
        raise ValueError(f'H2 in melt: p_H2 {p_h2!r} bar, P {p_total!r} bar, T {temp!r} K')
    p_h2 = min(p_h2, p_total)
    if p_h2 == 0.0 or p_total == math.inf:
        return 0.0
    lam = interaction(p_total, temp)
    ln_r = min(_ln_gas_activity(p_h2, p_total, temp), 0.0)
    if ln_r == 0.0 and math.isclose(lam, LAM_CRIT, rel_tol=1e-14):
        return X_CRIT  # ln(a) is flat there, so the bisection stops 1e-5 beside it
    ln_a = ln_r - math.log1p(math.exp(ln_r) * math.expm1(-ln_activity_max(lam)))

    # Bisection in ln x. With a miscibility gap X_CRIT lies where the activity falls with x,
    # so the H2-poor root is below it; without one the activity rises up to x = 1.
    low = ln_a - max(lam, 0.0) * _EXCESS_MAX
    high = math.log(X_CRIT) if lam > LAM_CRIT else 0.0
    for _ in range(N_BISECT):
        ln_x = 0.5 * (low + high)
        x = math.exp(ln_x)
        if _is_stable(x, lam) and ln_x + _excess(x, lam) < ln_a:
            low = ln_x
        else:
            high = ln_x
    return math.exp(0.5 * (low + high))


def h2_ppmw(p_h2, p_total, temp):
    """H2 dissolved in silicate melt [ppmw of the dry melt], inputs of ``h2_mole_fraction``."""
    x = min(h2_mole_fraction(p_h2, p_total, temp), X_MAX)
    return 1.0e6 * MASS_RATIO * x / (1.0 - x)
