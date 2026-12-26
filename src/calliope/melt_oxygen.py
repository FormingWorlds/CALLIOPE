"""Oxygen that dissolved sulfide and nitride set free, and the S and N that a melt can hold.

In a reduced silicate melt S and N are ions that take the place of O(2-):

    1/2 S2 +     O(2-) = S(2-) + 1/2 O2    (O'Neill & Mavrogenes 2002, Eq. 1)
    1/2 N2 + 3/2 O(2-) = N(3-) + 3/4 O2    (Libourel et al. 2003, Eq. 7)

Each S sets 1 O free and each nitride N 1.5 O. This O goes to the volatiles, so the O that a
closed planet conserves is that of its volatiles less the O from the silicate.

References
----------
- O'Neill & Mavrogenes (2002), J. Petrol. 43, 1049, doi:10.1093/petrology/43.6.1049
- Libourel et al. (2003), GCA 67, 4123, doi:10.1016/S0016-7037(03)00259-X
- Dasgupta et al. (2022), GCA 336, 291, doi:10.1016/j.gca.2022.09.012
- Namur et al. (2016), EPSL 448, 102, doi:10.1016/j.epsl.2016.05.024
- Thomas & Wood (2026), GCA 417, 37, doi:10.1016/j.gca.2026.02.003
"""

from __future__ import annotations

import math

from .constants import molar_mass
from .solubility import SolubilityS2

# O from the silicate [kg] per kg of S and per kg of nitride N in the melt
O_PER_SULFIDE_S = molar_mass['O'] / molar_mass['S']
O_PER_NITRIDE_N = 1.5 * molar_mass['O'] / molar_mass['N']

# setting -> O from the silicate [kg/kg] per S and per nitride N that the O budget counts
MELT_OXYGEN = {
    'none': (0.0, 0.0),
    'sulfide': (O_PER_SULFIDE_S, 0.0),
    'sulfide_nitride': (O_PER_SULFIDE_S, O_PER_NITRIDE_N),
}
DEFAULT_MELT_OXYGEN = 'sulfide_nitride'

# Highest N of a melt at nitride saturation [ppmw]: Dasgupta et al. (2022), Fig. 5, found 3.6
# to 9.5 wt%, so a melt below the limit can hold nitride as well
N_LIMIT_PPMW = 9.5e4
# O mass fraction of the peridotite KLB-1, the most that S and N can replace
O_SILICATE = 0.4419
# Activity of FeO in a peridotite melt with 10 wt% FeO: mole fraction 0.0720 times 1.38, the
# coefficient at which Eq. 29 gives the 2147 ppm of Thomas & Wood (2026) for their basalt
A_FEO = 0.0994
# Composition term of Namur et al. (2016), Eq. 10, for the peridotite KLB-1
NAMUR_KLB1 = 0.402
# Highest pressure of the runs behind the 2 sulfur limits [bar]
P_MAX_FES, P_MAX_NAMUR = 2.5e4, 4.0e4


def oxygen_per_kg(law):
    """O from the silicate [kg/kg] per S and per nitride N that the setting ``law`` counts.

    Raises
    ------
    ValueError
        If ``law`` is not one of ``MELT_OXYGEN``.
    """
    if not (isinstance(law, str) and law in MELT_OXYGEN):
        raise ValueError(f'melt_oxygen must be one of {list(MELT_OXYGEN)}, got {law!r}.')
    return MELT_OXYGEN[law]


def sulfur_limit(temp, pressure, log10_fo2):
    """S of a melt at sulfide saturation [ppmw], the larger of 2 published limits.

    A melt with 10 wt% FeO saturates in liquid FeS (Thomas & Wood 2026, Eq. 29 with the
    capacity of :class:`SolubilityS2` at 1 bar and its pressure term, Eq. 15); a reduced melt
    without FeO holds more S (Namur et al. 2016, Eq. 10). Each pressure term stops at the
    highest pressure of its runs.

    Parameters
    ----------
    temp : float
        Temperature of the melt [K].
    pressure : float
        Pressure at the melt surface [bar].
    log10_fo2 : float
        Oxygen fugacity, log10 of its value in bar.

    Returns
    -------
    float
        Largest S content [ppmw of the melt], at most 1e6.

    Raises
    ------
    ValueError
        If ``temp`` is not finite and above 0, ``pressure`` not finite and at least 0, or
        ``log10_fo2`` not finite.
    """
    in_range = {
        'temp': 0.0 < temp < math.inf,
        'pressure': 0.0 <= pressure < math.inf,
        'log10_fo2': math.isfinite(log10_fo2),
    }
    if not all(in_range.values()):
        wrong = [name for name, valid in in_range.items() if not valid]
        raise ValueError(f'sulfur_limit: no melt has this {wrong}')
    # log10 of (fS2/fO2)^0.5 at saturation in pure FeS, Eq. 29 less the capacity at 1 bar
    ratio = -4.1925 + 1.019 * math.log10(temp) + 6380.0 / temp - math.log10(A_FEO)
    ratio += (0.0455 - 0.0573) * min(pressure, P_MAX_FES) / temp  # Eqs. 29 and 15
    ln_fes = SolubilityS2().ln_capacity(temp) + math.log(10.0) * ratio
    ln_wt = 7.25 - 2.54e4 / temp + 0.04 * min(pressure, P_MAX_NAMUR) / temp
    ln_namur = math.log(1.0e4) + ln_wt - 0.551 * log10_fo2 + NAMUR_KLB1
    ln_limit = max(ln_fes, ln_namur)
    return math.exp(ln_limit) if ln_limit < math.log(1.0e6) else 1.0e6
