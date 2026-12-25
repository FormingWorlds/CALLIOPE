"""Solubility laws of CO2, CO, CH4, N2 and S2 in the form of their papers, for a real gas.

``ddict['solubility_laws'] = 'paper'`` selects them. The laws of CO2, CO, CH4 and S2 take the
fugacity f of the gas and hold a volume term: with V the volume that the gas fills in the
melt, their content is ``c f^n exp(-V (P - 1 bar) / (R T))``. The law of N2 takes the partial
pressure and the total pressure. ``'linear'`` keeps ``c p^n`` alone for the 3 carbon gases.
Contents are ppmw of the dry melt, pressures bar, temperatures K, volumes cm3/mol.
``docs/Explanations/solubility.md`` gives the sources and the limits.
"""

from __future__ import annotations

import math

from . import real_gas
from .constants import R_gas, molar_mass
from .solubility import SolubilityN2, SolubilityS2

R_BAR = 10.0 * R_gas  # bar cm3 / (mol K)
MELT_G_PER_MOL = 36.594  # dry basalt with 1 oxygen, Dixon et al. (1995), p. 1624
CO2_PPMW = 1.0e9 * molar_mass['CO2'] / MELT_G_PER_MOL  # of 1 mol of CO2 per mol of dry melt

# Power n of the fugacity, volume V in the melt [cm3/mol] and content c at 1 bar [ppmw]
POWER = {'CO2': 1.0, 'CO': 0.876, 'CH4': 1.0, 'S2': 0.5}
VOLUME = {
    'CO2': 23.0,  # Dixon et al. (1995), Eq. 6; measured by Pan et al. (1991)
    'CO': 5.44e-5 * math.log(10.0) * R_BAR * 1673.15,  # Armstrong et al. (2015), Eq. 10
    'CH4': 26.85,  # Ardia et al. (2013), p. 65
    'S2': 10.72,  # per S, 0.056 P/T in log10 units: Thomas & Wood (2026), abstract
}
AT_1_BAR = {
    'CO2': 3.8e-7 * CO2_PPMW,  # Dixon et al. (1995), Eq. 6
    'CO': 10.0**-0.738 * molar_mass['CO'] / molar_mass['C'],  # Armstrong (2015): ppmw of C
    'CH4': 1.0e-4 * math.exp(4.93),  # Ardia et al. (2013), Eqs. 7a and 8: ppmw per GPa
}
DATA_END = {'CO2': 1.5e4, 'CO': 3.2e4, 'CH4': 3.0e4, 'N2': 8.2e4}  # highest pressure [bar]

H2O_LAW = None  # no choice yet: 'paper' is refused until this is a law (p, pressure, temp)


def carbon_ppmw(gas, fugacity, pressure, temp):
    """Dissolved CO2, CO or CH4 at a fugacity [bar], a total pressure [bar] and T [K].

    Dixon et al. (1995) give the mole fraction x of CO2 in the melt, which is x / (1 - x) mol
    of CO2 per mol of dry melt.
    """
    volume_term = math.exp(-VOLUME[gas] * (pressure - 1.0) / (R_BAR * temp))
    content = AT_1_BAR[gas] * fugacity ** POWER[gas] * volume_term
    return content / (1.0 - content / CO2_PPMW) if gas == 'CO2' else content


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
    at = min(pressure, pressure_of_maximum(gas, temp))
    return p / pressure * at * real_gas.fugacity_coefficients(temp, at)[gas], at


def dissolved_ppmw(p, pressure, temp, fO2_shift, fO2_model):
    """Contents of the melt [ppmw] with ``solubility_laws`` 'paper'.

    Parameters
    ----------
    p : dict
        Partial pressures [bar] of the real gas.
    pressure, temp : float
        Total pressure [bar] and temperature [K].
    fO2_shift : float
        Offset [log10] from the iron-wüstite buffer ``fO2_model``.
    fO2_model : str
        One of ``calliope.oxygen_fugacity.FO2_MODELS``.

    Returns
    -------
    dict
        Content [ppmw] of H2O, CO2, CO, CH4, N2 and S2, all 0 in an empty gas.
    """
    if pressure <= 0.0:
        return dict.fromkeys(('H2O', 'CO2', 'CO', 'CH4', 'N2', 'S2'), 0.0)
    ppmw = {'H2O': H2O_LAW(p['H2O'], pressure, temp)}
    for gas in ('CO2', 'CO', 'CH4'):
        ppmw[gas] = carbon_ppmw(gas, *held(gas, p[gas], pressure, temp), temp)
    ppmw['N2'] = SolubilityN2('dasgupta')(p['N2'], pressure, temp, fO2_shift)
    ppmw['S2'] = sulfur_ppmw(*held('S2', p['S2'], pressure, temp), temp, fO2_shift, fO2_model)
    return ppmw
