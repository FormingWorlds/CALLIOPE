"""Fugacity and total pressure of the gas of ``gas_model = 'real'``.

The fugacity of gas i is ``f_i = phi_i(T, P) x_i P``, with ``phi_i`` the fugacity coefficient
of the pure gas at the temperature and the total pressure (the rule of Lewis and Randall).
``phi`` of 14 gases comes from the equation of state of Zhang & Duan (2009),
https://doi.org/10.1016/j.gca.2009.01.021, Eqs. 8 to 11, 14 and 15; that of H2 and He from
the density tables of Chabrier, Mazevet & Soubiran (2019),
https://doi.org/10.3847/1538-4357/aaf99f. Pressures are in bar, temperatures in K.
``docs/Explanations/real_gas.md`` derives the equations and gives the limits.
"""

from __future__ import annotations

import math
import numbers
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicHermiteSpline, CubicSpline
from scipy.optimize import brentq

from .constants import R_gas, molar_mass, noble_gases, volatile_species

GASES = (*volatile_species, *noble_gases)  # the order of every array of this module

# Energy eps/k [K] and distance sigma [1e-10 m] of the pair potential of each gas
PAIR = {
    # Zhang & Duan (2009), Table 4
    'H2O': (510.0, 2.88),
    'CO2': (235.0, 3.79),
    'CO': (105.6, 3.66),
    'CH4': (154.0, 3.691),
    'O2': (124.5, 3.36),
    # Svehla (1962), NASA TR R-132
    'SO2': (335.4, 4.112),
    # from the critical temperature and volume of sulfur, Rau et al. (1973a)
    'S2': (1000.0, 3.906),
    # fitted to the reference equation of state of the gas inside its measured range
    'N2': (93.1, 3.639),  # Span et al. (2000), 500-1000 K, 0.5-22 kbar
    'NH3': (317.0, 3.265),  # Gao et al. (2023), 600-725 K, 0.5-10 kbar
    'H2S': (281.0, 3.611),  # Lemmon & Span (2006), 500-760 K, 0.2-1.7 kbar
    'Ne': (11.3, 2.767),  # equation in CoolProp 8.1.0, 300-725 K, 0.5-10 kbar
    'Ar': (129.8, 3.405),  # Tegeler et al. (1999), 400-700 K, 0.5-10 kbar
    'Kr': (177.6, 3.612),  # Lemmon & Span (2006), 500-750 K, 0.3-2 kbar
    'Xe': (239.1, 3.966),  # Lemmon & Span (2006), 500-750 K, 0.3-7 kbar
}
# Zhang & Duan (2009), Table 3: a1 to a15, for T_m in K and V_m in dm3/mol
ZD09 = (
    (2.95177298930e-2, -6.33756452413e3, -2.75265428882e5),
    (1.29128089283e-3, -1.45797416153e2, 7.65938947237e4),
    (2.58661493537e-6, 0.52126532146, -1.39839523753e2),
    (-2.36335007175e-8, 5.35026383543e-3, -0.27110649951),
    (2.50387836486e4, 0.73226726041, 1.54833359970e-2),
)
EPS_CH4, SIGMA_CH4 = PAIR['CH4']  # the reference gas of the equation

T_MIN, T_MAX = 700.0, 6000.0  # K: 1 gas phase at the low end; H2 and He tables to 6310 K
T_MIN_S2 = 1300.0  # K: below 1283 K the equation gives S2 a liquid; phi is held there
P_DATA = 5.0e4  # bar: just above the highest static experiments on a gas (H2O, 40 kbar)
P_TOP = 4.0e5  # bar: end of the table; the volume of each gas is constant above
P_LIMIT = 1.0e6  # bar: largest total pressure of a solve

_X_TOP, _X_LIMIT = math.log(P_TOP), math.log(P_LIMIT)
_X = np.linspace(0.0, _X_TOP, 241)  # ln(P / bar) of the table, from 1 bar
_STEP = _X[1]
_DATA = Path(__file__).parent / 'data' / 'h_he_densities.npz'


def zhang_duan(temp, eps, sigma, n=700):
    """Isotherm of a pure gas with the equation of state of Zhang & Duan (2009).

    Their Eq. 8 gives the pressure from the density, so the isotherm is a curve with the
    density as its parameter: no root is searched.

    Parameters
    ----------
    temp : float
        Temperature [K].
    eps, sigma : float
        Pair energy eps/k [K] and distance [1e-10 m].
    n : int, default 700
        Number of points.

    Returns
    -------
    tuple of numpy.ndarray
        Pressure [bar], ln phi, compressibility Z and molar volume [cm3/mol], from a thin gas
        up to the first maximum of the pressure.
    """
    t_m = EPS_CH4 * temp / eps
    v_m = np.geomspace(4.0e3, 4.5e-3, n)
    powers = 1.0 / np.array([v_m, v_m**2, v_m**4, v_m**5])
    b = np.array([c0 + c1 / t_m**2 + c2 / t_m**3 for c0, c1, c2 in ZD09[:4]])
    a13, a14, a15 = ZD09[4]
    q, g = a15 / v_m**2, a13 / t_m**3
    z = 1.0 + b @ powers + g * powers[1] * (a14 + q) * np.exp(-q)
    s1 = (b / [1.0, 2.0, 4.0, 5.0]) @ powers
    s1 += g / (2.0 * a15) * (a14 + 1.0 - (a14 + 1.0 + q) * np.exp(-q))
    volume = 1.0e3 * v_m * (sigma / SIGMA_CH4) ** 3
    pressure = 10.0 * R_gas * z * temp / volume  # 10 R in bar cm3/(mol K)
    falls = np.diff(pressure) <= 0.0
    end = int(np.argmax(falls)) + 1 if falls.any() else n
    pressure, z, s1, volume = pressure[:end], z[:end], s1[:end], volume[:end]
    return pressure, z - 1.0 - np.log(z) + s1, z, volume


def _is_number(value, low, high):
    """Whether ``value`` is a real number from ``low`` to ``high``, not a boolean."""
    if not isinstance(value, float):  # float first: a solve checks 16 numbers at each step
        value = value.item() if isinstance(value, np.generic) else value
        if isinstance(value, bool) or not isinstance(value, numbers.Real):
            return False
    return low <= value <= high


def checked(temp, bars, name):
    """``temp`` [K] and ``bars`` [bar] by gas as floats; ValueError with ``name`` of a bad one."""
    if not _is_number(temp, T_MIN, T_MAX):
        raise ValueError(
            f"gas_model 'real' covers T_magma from {T_MIN:.0f} to {T_MAX:.0f} K, got {temp!r}."
        )
    for gas, value in bars.items():
        if not _is_number(value, 0.0, sys.float_info.max):
            raise ValueError(
                f'the {name}{gas} must be a finite number >= 0 bar, got {value!r}.'
            )
    return float(temp), {gas: float(value) for gas, value in bars.items()}


def _molecule_share(k, pressure):
    """Mole fraction of H2 in an ideal gas of H2 and H, with ``k = p_H^2 / p_H2`` > 0 [bar]."""
    return 1.0 - 2.0 * k / (np.sqrt(k * k + 4.0 * k * pressure) + k)


def _light_ln_phi(volume_ratio, ln_p, dissociates):
    """ln phi on the grid ``_X`` from ``Z = P V / (R T)`` of an isotherm that starts at 1 bar.

    ``ln(f / P)`` is the integral of ``(Z - 1) d ln P`` from its value at 1 bar. The table of
    hydrogen holds H as well as H2 and counts H as half a molecule, so ``2 / Z - 1`` is the
    mole fraction of H2 in the ideal gas at 1 bar and gives the constant of ``H2 = 2 H``. phi
    is that of the molecule: the ideal mole fraction of H2 at each pressure is divided out.
    """
    ln_phi = CubicSpline(ln_p, volume_ratio - 1.0).antiderivative()(_X)
    if dissociates:
        share = 2.0 / volume_ratio[0] - 1.0
        k = (1.0 - share) ** 2 / share
        ln_phi += np.log(_molecule_share(k, 1.0) / _molecule_share(k, np.exp(_X)))
    return ln_phi


@lru_cache(maxsize=1)
def _light_splines():
    """ln phi of H2 and He on the grid ``_X``, as cubic splines in ln T."""
    with np.load(_DATA) as data:
        ln_t, ln_p = data['ln_T'], data['ln_P']
        density = {gas: np.exp(data['ln_rho_' + gas].astype(float)) for gas in ('H2', 'He')}
    splines = {}
    for gas, rho in density.items():
        # Z = P M / (R T rho): 1 bar cm3/g is 0.1 J/g, and molar_mass is in kg/mol
        z = 0.1 * np.exp(ln_p) * molar_mass[gas] * 1.0e3 / (R_gas * np.exp(ln_t)[:, None] * rho)
        rows = [_light_ln_phi(row, ln_p, gas == 'H2') for row in z]
        splines[gas] = CubicSpline(ln_t, rows)
    return splines


@lru_cache(maxsize=4)
def _table(temp):
    """Cubics in ln P of ln phi of all ``GASES`` at ``temp`` [K], and ln phi, Z at ``P_TOP``.

    Kept, since all residuals of a solve are at 1 temperature.
    """
    values, slopes = np.empty((2, len(GASES), _X.size))
    for i, gas in enumerate(GASES):
        if gas in PAIR:
            t = max(temp, T_MIN_S2) if gas == 'S2' else temp
            pressure, ln_phi, z, _ = zhang_duan(t, *PAIR[gas])
            if pressure[-1] < P_TOP:
                raise ValueError(f'{gas} has no single gas phase up to P_TOP at {temp} K')
            curve = CubicHermiteSpline(np.log(pressure), ln_phi, z - 1.0)
        else:
            curve = CubicSpline(_X, _light_splines()[gas](math.log(temp)))
        values[i], slopes[i] = curve(_X), curve(_X, 1)
    cubics = CubicHermiteSpline(_X, values, slopes, axis=1).c
    return cubics, values[:, -1], slopes[:, -1] + 1.0


def _ln_phi_slope(temp, ln_p):
    """ln phi of ``GASES`` at ln(P / bar), and its derivative with ln P."""
    cubics, top, z_top = _table(temp)
    if ln_p > _X_LIMIT:  # each solve refuses this state, but its search needs a finite phi
        return _ln_phi_slope(temp, _X_LIMIT)[0], np.zeros(len(GASES))
    if ln_p <= 0.0:  # the first virial term: ln phi is proportional to P
        ln_phi = cubics[3, 0] * math.exp(ln_p)
        return ln_phi, ln_phi
    if ln_p >= _X_TOP:  # constant volume: Z is proportional to P
        dx = ln_p - _X_TOP
        ratio = math.exp(dx)
        return top + z_top * (ratio - 1.0) - dx, z_top * ratio - 1.0
    i = min(int(ln_p / _STEP), _X.size - 2)
    dx = ln_p - _X[i]
    c3, c2, c1, c0 = cubics[:, i]
    return c0 + dx * (c1 + dx * (c2 + dx * c3)), c1 + dx * (2.0 * c2 + 3.0 * dx * c3)


def fugacity_coefficients(temp, pressure):
    """Fugacity coefficients of the pure gases.

    Parameters
    ----------
    temp : float
        Temperature [K], ``T_MIN`` to ``T_MAX``.
    pressure : float
        Total pressure [bar], finite and >= 0.

    Returns
    -------
    dict
        ``phi = f / p`` of each of ``GASES`` [dimensionless]. Above ``P_LIMIT`` it keeps its
        value there.

    Raises
    ------
    ValueError
        ``temp`` or ``pressure`` is not a real number of its range.
    """
    temp, bars = checked(temp, {'pressure': pressure}, 'total ')
    ln_p = math.log(bars['pressure']) if bars['pressure'] > 0.0 else -math.inf
    phi = np.exp(_ln_phi_slope(temp, ln_p)[0])
    return dict(zip(GASES, phi.tolist()))


@lru_cache(maxsize=32, typed=True)
def pressure_at_volume(gas, temp, volume):
    """Pressure [bar] at which 1 mol of a pure gas fills ``volume`` [cm3/mol].

    The volume ``R T d ln(phi P) / dP`` falls when P rises. ``P_LIMIT`` returns where it stays
    above ``volume``. ValueError unless ``volume`` is a finite number > 0 and ``temp`` [K] is from
    ``T_MIN`` to ``T_MAX``.
    """
    checked(temp, {}, '')
    if not _is_number(volume, sys.float_info.min, sys.float_info.max):
        raise ValueError(f'the volume must be a finite number > 0 cm3/mol, got {volume!r}.')
    i = GASES.index(gas)

    def excess(ln_p):
        z = _ln_phi_slope(temp, ln_p)[1][i] + 1.0
        return 10.0 * R_gas * temp * z - volume * math.exp(ln_p)

    low = min(0.0, math.log(10.0 * R_gas * temp / volume) - 1.0)  # a thin gas has Z near 1
    return P_LIMIT if excess(_X_TOP) >= 0.0 else math.exp(brentq(excess, low, _X_TOP))


def _ln_total_pressure(temp, ln_f):
    """ln P [bar] at which ``sum f_i / (phi_i(T, P) P) = 1``.

    Each term falls when P rises, since ``d ln(phi P) / d ln P > 0``, so there is 1 root. This
    slope is Z of the gas; for H2 it is Z of the table less the share of split molecules.
    Newton steps on the logarithm of the sum, kept inside the bracket found so far.
    """
    ln_p = min(math.log(np.exp(np.minimum(ln_f, 600.0)).sum()), _X_TOP)
    low, high = -math.inf, math.inf
    for _ in range(200):
        ln_phi, slope = _ln_phi_slope(temp, ln_p)
        terms = ln_f - ln_phi - ln_p
        most = terms.max()
        share = np.exp(terms - most)
        total = share.sum()
        excess = most + math.log(total)
        if abs(excess) < 1.0e-13 * max(1.0, abs(ln_p)):
            return ln_p
        low, high = (ln_p, high) if excess > 0.0 else (low, ln_p)
        step = ln_p + excess * total / (share @ (slope + 1.0))
        if not low < step < high:
            step = 0.5 * (low + high) if math.isfinite(high - low) else ln_p + excess
        ln_p = step
    raise ArithmeticError(f'no total pressure for the fugacities exp({ln_f}) at {temp} K')


@lru_cache(maxsize=8)
def _pressures(temp, fugacities):
    """Partial pressures [bar] of ``GASES`` from their fugacities [bar], as tuples.

    Kept, since the gas mass and the dissolved mass of 1 residual ask for the same state.
    """
    f = np.array(fugacities)
    if not f.any():
        return fugacities
    with np.errstate(divide='ignore'):
        ln_f = np.log(f)
    ln_p = _ln_total_pressure(temp, ln_f)
    return tuple(np.exp(ln_f - _ln_phi_slope(temp, ln_p)[0]).tolist())


def partial_pressures(fugacities, temp):
    """Partial pressures of a real gas from its fugacities.

    The total pressure P is the root of ``sum f_i / (phi_i(T, P) P) = 1``; then
    ``p_i = f_i / phi_i(T, P)``, so the partial pressures sum to P.

    Parameters
    ----------
    fugacities : dict
        Fugacities [bar] keyed by gas, finite and >= 0.
    temp : float
        Temperature [K], ``T_MIN`` to ``T_MAX``.

    Returns
    -------
    dict
        Partial pressures [bar] with the keys of ``fugacities``.

    Raises
    ------
    ValueError
        ``temp`` or a fugacity is not a real number of its range.
    """
    temp, fugacities = checked(temp, fugacities, 'fugacity of ')
    found = _pressures(temp, tuple(fugacities.get(s, 0.0) for s in GASES))
    pressures = dict(zip(GASES, found))
    return {s: pressures[s] for s in fugacities}


def pressure_mark(pressure):
    """0 up to ``P_DATA``, 1 above it (extrapolated), 2 above ``P_TOP`` (constant volume)."""
    return int(pressure > P_DATA) + int(pressure > P_TOP)
