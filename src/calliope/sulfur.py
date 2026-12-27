"""Sulfur vapour in chemical equilibrium between S2 and the larger molecules S3 to S8.

In dense or cool vapour, S2 joins into molecules of 3 to 8 atoms. The reaction ``k/2 S2 = S_k``
has the constant ``K_k = p_k / p_S2^(k/2)``, from the heat capacities, enthalpies and entropies
of Rau et al. (1973), J. Chem. Thermodyn. 5, 833. They are fits to measured vapour densities up
to 1273 K; above that they are extrapolated.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from scipy.constants import atm, bar, calorie

from .constants import R_gas, sulfur_allotropes

T_REF = 298.15  # [K]
ATM_BAR = atm / bar  # 1 atm, the standard state of the tables [bar]
HALF_ATOMS = np.array(list(sulfur_allotropes.values())) / 2  # k/2 of S3 to S8

# S2 to S8: a, b, c of Cp = a + b T + c / T^2 (Table 1), enthalpy and entropy at 298.15 K and
# 1 atm (Table 2); from cal, kcal, 1e-3 cal and 1e5 cal to J per mol and K
_RAU = calorie * np.array(
    [
        [8.540, 0.280e-3, -0.790e5, 31.20e3, 54.40],
        [12.854, 1.040e-3, -1.554e5, 33.81e3, 64.39],
        [19.092, 0.783e-3, -2.820e5, 34.84e3, 74.22],
        [25.558, 0.253e-3, -3.771e5, 26.14e3, 73.74],
        [31.580, 0.120e-3, -4.400e5, 24.36e3, 84.60],
        [37.038, 0.613e-3, -4.723e5, 27.17e3, 97.41],
        [42.670, 0.860e-3, -5.110e5, 24.32e3, 102.76],
    ]
)


def ln_constants(temp):
    """Logarithms of the equilibrium constants of ``k/2 S2 = S_k`` for pressures in bar.

    Parameters
    ----------
    temp : float
        Temperature [K], above 0.

    Returns
    -------
    numpy.ndarray
        ``ln(p_k / p_S2^(k/2))`` of S3 to S8, pressures in bar.

    Raises
    ------
    ValueError
        If the temperature is not positive and finite.
    """
    return np.array(_ln_constants(float(temp)))


@lru_cache(maxsize=64)
def _ln_constants(temp):
    """Values of ``ln_constants`` as a tuple; the solve asks for 1 temperature many times."""
    if not 0.0 < temp < np.inf:
        raise ValueError(f'Temperature must be positive and finite, got {temp!r}')
    a, b, c, h0, s0 = _RAU.T
    h = h0 + a * (temp - T_REF) + b / 2 * (temp**2 - T_REF**2) - c * (1 / temp - 1 / T_REF)
    s = s0 + a * np.log(temp / T_REF) + b * (temp - T_REF)
    s -= c / 2 * (1 / temp**2 - 1 / T_REF**2)
    g = h - temp * s
    ln_k = (HALF_ATOMS * g[0] - g[1:]) / (R_gas * temp) + (1 - HALF_ATOMS) * np.log(ATM_BAR)
    return tuple(ln_k)


def allotrope_pressures(p_s2, temp):
    """Partial pressures of S3 to S8 in equilibrium with S2.

    Parameters
    ----------
    p_s2 : float
        Partial pressure of S2 [bar]. At or below 0 or NaN, as in a trial state of a solver,
        all pressures are 0.
    temp : float
        Temperature [K].

    Returns
    -------
    dict of str to float
        Partial pressures [bar] of the gases ``sulfur_allotropes``.
    """
    ln_k = ln_constants(temp)
    p_s2 = float(p_s2)
    if not p_s2 > 0.0:
        return dict.fromkeys(sulfur_allotropes, 0.0)
    with np.errstate(over='ignore'):
        p = np.exp(ln_k + HALF_ATOMS * np.log(p_s2))
    return dict(zip(sulfur_allotropes, p.tolist()))
