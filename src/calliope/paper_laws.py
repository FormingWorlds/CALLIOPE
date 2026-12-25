"""Solubility laws of H2O, CO2, CO, CH4, N2 and S2 in the form of their papers, for a real gas.

``ddict['solubility_laws'] = 'paper'`` selects them. The laws of CO2, CO, CH4 and S2 take the
fugacity f of the gas and hold a volume term: with V the volume that the gas fills in the
melt, their content is ``c f^n exp(-V (P - 1 bar) / (R T))``. H2O dissolves as molecules, with
such a law, and as OH, which is in equilibrium with them. The law of N2 takes the partial
pressure and the total pressure. ``'linear'`` keeps ``c p^n`` alone for the 3 carbon gases.
Contents are ppmw of the dry melt, pressures bar, temperatures K, volumes cm3/mol.
``docs/Explanations/paper_laws.md`` gives the sources and the limits.
"""

from __future__ import annotations

import math
from functools import lru_cache

from scipy.optimize import brentq

from . import real_gas
from .constants import R_gas, molar_mass
from .solubility import (
    ARDIA_LN_CH4,
    ARMSTRONG_LOG_CO,
    ARMSTRONG_POWER,
    ARMSTRONG_SLOPE,
    CO2_VOLUME,
    DIXON_CO2,
    H2O_AT_1_BAR,
    SolubilityN2,
    SolubilityS2,
)

R_BAR = 10.0 * R_gas  # bar cm3 / (mol K)
MELT_G_PER_MOL = 36.594  # dry basalt with 1 oxygen, Dixon et al. (1995), p. 1624
# ppmw of 1 mol of the gas per mol of dry melt
PPMW = {gas: 1.0e9 * molar_mass[gas] / MELT_G_PER_MOL for gas in ('H2O', 'CO2')}
CARBON = ('CO2', 'CO', 'CH4')

# Power n of the fugacity, volume V in the melt [cm3/mol] and content c at 1 bar [ppmw]
POWER = {'CO2': 1.0, 'CO': ARMSTRONG_POWER, 'CH4': 1.0, 'S2': 0.5, 'H2O': 1.0}
VOLUME = {
    'CO2': CO2_VOLUME,  # Dixon et al. (1995), Eq. 6; measured by Pan et al. (1991)
    'CO': ARMSTRONG_SLOPE * math.log(10.0) * R_BAR * 1673.15,  # Armstrong (2015), Eq. 10
    'CH4': 26.85,  # Ardia et al. (2013), p. 65
    'S2': 10.72,  # per S, 0.056 P/T in log10 units: Thomas & Wood (2026), Eq. 14
    'H2O': 12.0,  # of the molecules, Dixon et al. (1995), Eq. 2
}
AT_1_BAR = {
    'CO2': DIXON_CO2 * PPMW['CO2'],  # Dixon et al. (1995), Eq. 6
    # Armstrong et al. (2015), Eq. 10, gives ppmw of C
    'CO': 10.0**ARMSTRONG_LOG_CO * molar_mass['CO'] / molar_mass['C'],
    'CH4': 1.0e-4 * math.exp(ARDIA_LN_CH4),  # Ardia et al. (2013), Eqs. 7a and 8: ppmw per GPa
}
DATA_END = {  # highest pressure of the experiments [bar]
    'H2O': 6.1e3,  # 6.1 kbar, Hamilton et al. (1964)
    'CO2': 1.5e4,  # 15 kbar, Pan et al. (1991)
    'CO': 3.2e4,  # 3.2 GPa, Stanley et al. (2014)
    'CH4': 3.0e4,  # 3 GPa, Ardia et al. (2013)
    'N2': 8.2e4,  # 8.2 GPa, Dasgupta et al. (2022)
}

# Dixon et al. (1995) for basalt: mole fraction of molecular H2O at 1 bar (Eq. 2), and the
# constants a, b, c of the OH equilibrium (Table 5, note c)
BASALT_MOLECULAR = 3.28e-5
OH_A, OH_B, OH_C = 0.403, 15.333, 10.894
H2O_LAWS = ('fit_molecular', 'fit_hydroxyl')
MOLECULAR_MAX = 0.95  # mole fraction: the solver needs a finite content of the melt


def hydroxyl(molecular, a=OH_A):
    """Mole fraction x of OH in equilibrium with the mole fraction m of molecular H2O.

    ``H2O + O = 2 OH`` with ``ln(x^2 / (m (1 - m - x))) = -(a + b x + c m)``, the regular
    solution of Dixon et al. (1995). The Newton steps start at the root without ``b x``, which
    is above the root, and only go down, because the equation is convex in ln x. ValueError
    unless m is from 0 to below 1.
    """
    if not 0.0 <= molecular < 1.0:
        raise ValueError(f'molecular H2O needs a mole fraction from 0 to 1, got {molecular!r}.')
    if molecular == 0.0:
        return 0.0
    free = 1.0 - molecular
    target = math.log(molecular) - a - OH_C * molecular
    q = math.exp(0.5 * target)  # a square root: it stays above 0 for the smallest float
    x = 2.0 * q * free / (q + math.sqrt(q * q + 4.0 * free))
    x = min(x, math.nextafter(free, 0.0))  # the round-off can reach free
    for _ in range(50):
        excess = 2.0 * math.log(x) - math.log(free - x) + OH_B * x - target
        step = excess / (2.0 + x / (free - x) + OH_B * x)
        x *= math.exp(-step)
        if abs(step) < 1.0e-14:
            break
    return x


@lru_cache(maxsize=8, typed=True)
def water_constants(law, at_1_bar=H2O_AT_1_BAR):
    """Molecular H2O at 1 bar [mole fraction] and constant ``a`` of the OH for peridotite.

    Both choices hold ``at_1_bar`` [ppmw] at a fugacity of 1 bar. 'fit_molecular' lowers the
    molecular H2O of basalt and keeps its OH equilibrium, 'fit_hydroxyl' does the reverse.

    Raises
    ------
    ValueError
        ``law`` is not one of ``H2O_LAWS``, or ``at_1_bar`` is no number up to 1e5 ppmw from
        1 or, with 'fit_hydroxyl', 17 ppmw: the molecules of basalt alone are 16.15 ppmw.
    """
    if not (isinstance(law, str) and law in H2O_LAWS):
        raise ValueError(f'the law of H2O must be one of {H2O_LAWS}, got {law!r}.')
    lowest = 17.0 if law == 'fit_hydroxyl' else 1.0
    if not real_gas.is_number(at_1_bar, lowest, 1.0e5):
        raise ValueError(
            f'{law!r} needs {lowest} to 1e5 ppmw of H2O at 1 bar, got {at_1_bar!r}.'
        )
    total = at_1_bar / (PPMW['H2O'] + at_1_bar)
    if law == 'fit_molecular':

        def excess(m):
            return m + 0.5 * hydroxyl(m) - total

        return brentq(excess, 0.0, total, xtol=1.0e-30, rtol=1.0e-14), OH_A
    molecular = BASALT_MOLECULAR
    x = 2.0 * (total - molecular)
    a = -math.log(x * x / (molecular * (1.0 - molecular - x))) - OH_B * x - OH_C * molecular
    return molecular, a


def water_ppmw(fugacity, pressure, temp, constants):
    """Dissolved H2O [ppmw], molecules and OH, at a fugacity and a total pressure [bar].

    ``constants`` are those of ``water_constants``, or ``(BASALT_MOLECULAR, OH_A)`` for basalt.
    """
    molecular_at_1_bar, a = constants
    volume_term = math.exp(-VOLUME['H2O'] * (pressure - 1.0) / (R_BAR * temp))
    molecular = min(molecular_at_1_bar * fugacity * volume_term, MOLECULAR_MAX)
    total = molecular + 0.5 * hydroxyl(molecular, a)
    return PPMW['H2O'] * total / (1.0 - total)


def carbon_ppmw(gas, fugacity, pressure, temp):
    """Dissolved CO2, CO or CH4 at a fugacity >= 0 [bar], a total pressure [bar] and T [K].

    Dixon et al. (1995) give the mole fraction x of CO2 in the melt, which is x / (1 - x) mol
    of CO2 per mol of dry melt. The content is infinite where x reaches 1.
    """
    volume_term = math.exp(-VOLUME[gas] * (pressure - 1.0) / (R_BAR * temp))
    content = AT_1_BAR[gas] * fugacity ** POWER[gas] * volume_term
    if gas != 'CO2':
        return content
    x = content / PPMW['CO2']
    return content / (1.0 - x) if x < 1.0 else math.inf


def sulfur_ppmw(fugacity, pressure, temp, fO2_shift, fO2_model):
    """Dissolved S at an S2 fugacity [bar]: Gaillard et al. (2022), Eq. 10, and its volume."""
    volume_term = math.exp(-VOLUME['S2'] * (pressure - 1.0) / (R_BAR * temp))
    return volume_term * SolubilityS2(fO2_model=fO2_model)(fugacity, temp, fO2_shift)


def pressure_of_maximum(gas, temp):
    """Total pressure [bar] above which the law of ``gas`` falls in a gas of fixed composition.

    There n mol of the pure gas fill the volume V of the law: more pressure then drives less
    gas into the melt. It is at most ``real_gas.P_LIMIT``.
    """
    return real_gas.pressure_at_volume(gas, temp, VOLUME[gas] / POWER[gas])


def held(gas, p, pressure, temp):
    """Fugacity and total pressure [bar] at which the law of ``gas`` is read.

    They are those of the gas, and above ``pressure_of_maximum`` those of the same mole
    fraction ``p / pressure`` at this maximum: the content then stays constant.
    """
    top = pressure_of_maximum(gas, temp)
    if pressure > top:
        p, pressure = p * (top / pressure), top
    return p * real_gas.fugacity_coefficients(temp, pressure)[gas], pressure


def dissolved_ppmw(p, pressure, temp, fO2_shift, fO2_model, h2o_law=H2O_LAWS[0]):
    """Contents of the melt [ppmw] with ``solubility_laws`` 'paper'.

    Parameters
    ----------
    p : dict
        Partial pressures [bar] of the real gas.
    pressure, temp : float
        Total pressure [bar], >= 0, and temperature [K].
    fO2_shift : float
        Offset [log10] from the iron-wüstite buffer ``fO2_model``.
    fO2_model : str
        One of ``calliope.oxygen_fugacity.FO2_MODELS``.
    h2o_law : str
        One of ``H2O_LAWS``.

    Returns
    -------
    dict
        Content [ppmw] of H2O, CO2, CO, CH4, N2 and S2, all 0 in an empty gas.

    Raises
    ------
    ValueError
        A pressure is no finite number >= 0, ``temp`` is outside the range of
        ``real_gas.fugacity_coefficients``, or ``h2o_law`` is unknown.
    """
    temp, p = real_gas.checked(temp, p, 'partial pressure of ')
    pressure = real_gas.checked(temp, {'pressure': pressure}, 'total ')[1]['pressure']
    ppmw = {
        'H2O': water_ppmw(
            *held('H2O', p['H2O'], pressure, temp), temp, water_constants(h2o_law)
        )
    }
    for gas in CARBON:
        ppmw[gas] = carbon_ppmw(gas, *held(gas, p[gas], pressure, temp), temp)
    ppmw['N2'] = SolubilityN2('dasgupta')(p['N2'], pressure, temp, fO2_shift)
    ppmw['S2'] = sulfur_ppmw(*held('S2', p['S2'], pressure, temp), temp, fO2_shift, fO2_model)
    return ppmw
