"""Cross-code thermodynamic and gas-only equilibrium consistency tests.

Scope: gas-phase cross-code consistency only (Phi_global = 0.0; the melt is
checked for element balance only in test_element_balance_grid.py, and no test
compares melt solubility across codes).

Verifies:
1. CALLIOPE equilibrium constants (ModifiedKeq) and algebraic secondary gas
   speciation against the 9-coefficient NASA Glenn reference values across
   T in {1500, 2000, 2500, 3000} K within +-0.002 dex of the measured
   per-temperature reaction-data offset (K_OFFSET_EXPECTED_DEX), for all six reactions.
2. Live 72-case gas-only equilibrium cross-comparison against atmodeller (60
   buffered cases with matched fO2 plus 12 authoritative-O cases) on the shared
   volatile species (H2O, H2, O2, CO2, CO, CH4, N2, NH3, S2, SO2, H2S). This
   72-case grid is a regression snapshot of thermodynamic data that differ by
   construction: the secondary-species pins follow from the K offsets and the
   primary pins to within 2e-6 dex (rounding of the 6-decimal pins), and the
   CH4 and NH3 K offsets are the two largest in K_OFFSET_EXPECTED_DEX. In the
   60 buffered cases both codes receive CALLIOPE's
   OxygenFugacity('fischer') fO2 (Fischer et al. (2011), supplementary Table S2).
   Buffered CALLIOPE solves draw initial guesses from a local default_rng(42)
   copy of get_initial_pressures so multi-start draws do not mutate global NumPy
   RNG state while keeping the pinned roots unchanged. Elemental
   inventories are defined in moles (n_O = 0.5 n_H + 2 n_C + 2 n_S at the
   stoichiometric H2O + CO2 + SO2 endpoint) and converted to mass per code with
   that code's atomic masses (calliope.constants.molar_mass and molmass.Formula),
   and surface gravity is G M / R^2, which atmodeller's solved Planet state reproduces. Across
   all 12 authoritative-O cases (1500 to 3000 K), solved log10(fO2) (O2 partial
   pressure) is pinned to its per-case measured offset (-0.000721 to +0.002971
   dex) +-0.005 dex (-0.005721 to +0.007971 dex total). H2 follows DeltaK with
   H2O and O2, CO with CO2 and O2, CH4 with CO2, O2 and H2 (d_CH4 = DeltaK +
   d_CO2 - d_O2 + 2 d_H2), NH3 with N2 and H2; the relation holds for the
   pinned values.
"""

from __future__ import annotations

import ast
import importlib
import logging
import math
import os
import subprocess
import sys
import types
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from scipy.constants import gravitational_constant

import calliope.solve as solve_mod
from calliope.chemistry import ModifiedKeq
from calliope.constants import molar_mass, noble_gases, ocean_moles, volatile_species
from calliope.oxygen_fugacity import OxygenFugacity
from calliope.solve import (
    TRUNC_MASS,
    atmosphere_mass,
    equilibrium_atmosphere,
    equilibrium_atmosphere_authoritative_O,
)

logging.getLogger('fwl.calliope').setLevel(logging.WARNING)


def _check_cross_code_required_env(module_name: str) -> None:
    """Validate CHEM_CROSS_CODE_REQUIRED and enforce module presence when set to '1'."""
    req = os.environ.get('CHEM_CROSS_CODE_REQUIRED')
    if req not in (None, '', '0', '1'):
        pytest.fail(f'Invalid CHEM_CROSS_CODE_REQUIRED={req!r}; expected unset, "0", or "1".')
    if req == '1':
        importlib.import_module(module_name)


_check_cross_code_required_env('atmodeller')
_check_cross_code_required_env('molmass')
atmodeller = pytest.importorskip('atmodeller')
molmass = pytest.importorskip('molmass')
_ATM_API = (
    'ChemicalSpecies EquilibriumModel FixedActivityConstraint Output '
    'Parameters Planet SolverParameters'
).split()


def _missing_atm_api(module: Any) -> list[str]:
    """Return the atmodeller 2.x names this module uses that ``module`` lacks."""
    return [n for n in _ATM_API if not hasattr(module, n)]


_ATM_MISSING = _missing_atm_api(atmodeller)
if _ATM_MISSING:
    _msg = f'the cross-code test needs the atmodeller 2.x API, missing {_ATM_MISSING}'
    if os.environ.get('CHEM_CROSS_CODE_REQUIRED') == '1':
        pytest.fail(_msg, pytrace=False)
    pytest.skip(_msg, allow_module_level=True)
from molmass import Formula  # noqa: E402

pytestmark = [
    pytest.mark.integration,
    pytest.mark.reference_pinned,
    pytest.mark.timeout(180),
]

# log10(K_p) from the NASA Glenn 9-coefficient fits (McBride, Zehe & Gordon 2002,
# NASA/TP-2002-211556) at T in {1500, 2000, 2500, 3000} K, rounded to 6 decimal places.
NASA_GLENN_LOG10_K_REF: dict[float, dict[str, float]] = {
    1500.0: {
        'janaf_H2': -5.723739,
        'janaf_CO': -5.310764,
        'schaefer_CH4': -16.383992,
        'janaf_SO2': 17.554142,
        'janaf_NH3': -8.411493,
        'janaf_H2S': 1.154363,
    },
    2000.0: {
        'janaf_H2': -3.540416,
        'janaf_CO': -2.879472,
        'schaefer_CH4': -13.712241,
        'janaf_SO2': 11.260191,
        'janaf_NH3': -9.387227,
        'janaf_H2S': -0.421587,
    },
    2500.0: {
        'janaf_H2': -2.226332,
        'janaf_CO': -1.434333,
        'schaefer_CH4': -12.082791,
        'janaf_SO2': 7.483816,
        'janaf_NH3': -9.959570,
        'janaf_H2S': -1.363303,
    },
    3000.0: {
        'janaf_H2': -1.349239,
        'janaf_CO': -0.479923,
        'schaefer_CH4': -10.971185,
        'janaf_SO2': 4.963220,
        'janaf_NH3': -10.327529,
        'janaf_H2S': -1.987895,
    },
}

# Measured log10(K_CALLIOPE / K_NASA_Glenn) per mole of product at each temperature,
# asserted within +-K_OFFSET_MARGIN_DEX (0.002 dex).
K_OFFSET_MARGIN_DEX: float = 0.002
K_OFFSET_EXPECTED_DEX: dict[float, dict[str, float]] = {
    1500.0: {
        'H2': -0.005993,
        'CO': 0.013892,
        'CH4': 0.059525,
        'SO2': 0.007862,
        'NH3': 0.012940,
        'H2S': -0.014997,
    },
    2000.0: {
        'H2': 0.002763,
        'CO': -0.006148,
        'CH4': 0.100441,
        'SO2': 0.007004,
        'NH3': 0.030070,
        'H2S': -0.013703,
    },
    2500.0: {
        'H2': 0.003927,
        'CO': -0.004536,
        'CH4': 0.098591,
        'SO2': 0.006492,
        'NH3': 0.033799,
        'H2S': -0.014854,
    },
    3000.0: {
        'H2': 0.003666,
        'CO': 0.005555,
        'CH4': 0.072052,
        'SO2': 0.007657,
        'NH3': 0.029483,
        'H2S': -0.017231,
    },
}

# Measured log10(P_CALLIOPE / P_atmodeller) offsets at matched moles.
GRID_OFFSET_MARGIN_DEX: float = 0.005
AUTHO_MAJOR_MARGIN_DEX: float = 0.001
BUFFERED_EXPECTED_DEX: dict[str, dict[str, float]] = {
    'buffered_default_T1500_IW+0': {
        'P_surf': -0.000593,
        'H2O': 0.003389,
        'CO2': -0.017046,
        'N2': 0.000697,
        'H2': -0.002604,
        'CO': -0.003154,
        'CH4': 0.037272,
        'NH3': 0.009383,
        'SO2': 0.026290,
        'H2S': 0.000826,
        'S2': 0.036855,
    },
    'buffered_default_T1500_IW+2': {
        'P_surf': 0.000262,
        'H2O': 0.001564,
        'CO2': -0.005711,
        'N2': 0.000260,
        'H2': -0.004428,
        'CO': 0.008181,
        'CH4': 0.044958,
        'NH3': 0.006428,
        'SO2': 0.027542,
        'H2S': 0.000255,
        'S2': 0.039360,
    },
    'buffered_default_T1500_IW+4': {
        'P_surf': 0.000266,
        'H2O': 0.000502,
        'N2': 0.000138,
        'H2': -0.005491,
        'NH3': 0.004774,
        'CH4': 0.047726,
        'CO2': -0.000818,
        'CO': 0.013073,
        'SO2': 0.025132,
        'H2S': -0.003218,
        'S2': 0.034540,
    },
    'buffered_default_T1500_IW-2': {
        'P_surf': -0.002811,
        'H2O': 0.001883,
        'CO2': -0.033663,
        'N2': 0.000174,
        'H2': -0.004110,
        'CO': -0.019771,
        'CH4': 0.017643,
        'NH3': 0.006862,
        'SO2': 0.027227,
        'H2S': 0.000258,
        'S2': 0.038730,
    },
    'buffered_default_T1500_IW-4': {
        'P_surf': -0.001401,
        'H2O': 0.003933,
        'CO2': -0.050768,
        'N2': 0.000003,
        'H2': -0.002060,
        'CO': -0.036876,
        'CH4': 0.004638,
        'NH3': 0.009852,
        'SO2': 0.025019,
        'H2S': 0.000099,
        'S2': 0.034313,
    },
    'buffered_default_T2000_IW+0': {
        'P_surf': -0.000530,
        'H2O': -0.002366,
        'CO2': 0.004889,
        'N2': -0.000640,
        'H2': 0.000398,
        'CO': -0.001260,
        'CH4': 0.106125,
        'NH3': 0.030346,
        'SO2': 0.019703,
        'H2S': -0.000607,
        'S2': 0.025397,
    },
    'buffered_default_T2000_IW+2': {
        'P_surf': 0.000048,
        'H2O': -0.000360,
        'CO2': 0.002870,
        'N2': -0.000033,
        'H2': 0.002404,
        'CO': -0.003279,
        'CH4': 0.108119,
        'NH3': 0.033659,
        'SO2': 0.016823,
        'H2S': -0.001482,
        'S2': 0.019636,
    },
    'buffered_default_T2000_IW+4': {
        'P_surf': 0.000091,
        'H2O': 0.000046,
        'CO2': 0.000550,
        'N2': 0.000053,
        'SO2': 0.000838,
        'H2': 0.002810,
        'CO': -0.005598,
        'CH4': 0.106611,
        'NH3': 0.034311,
        'S2': -0.012333,
        'H2S': -0.017060,
    },
    'buffered_default_T2000_IW-2': {
        'P_surf': -0.000558,
        'H2O': -0.003315,
        'CO2': 0.004395,
        'N2': -0.000296,
        'H2': -0.000551,
        'CO': -0.001753,
        'CH4': 0.103733,
        'NH3': 0.029095,
        'SO2': 0.021049,
        'H2S': -0.000210,
        'S2': 0.028090,
    },
    'buffered_default_T2000_IW-4': {
        'P_surf': -0.002931,
        'H2O': -0.006573,
        'CO2': -0.005564,
        'N2': -0.000075,
        'H2': -0.003810,
        'CO': -0.011712,
        'CH4': 0.087257,
        'NH3': 0.024317,
        'SO2': 0.024462,
        'H2S': -0.000056,
        'S2': 0.034914,
    },
    'buffered_default_T2500_IW+0': {
        'P_surf': -0.000759,
        'CO2': 0.003315,
        'N2': -0.000870,
        'CO': -0.001221,
        'H2O': -0.003111,
        'H2': 0.000817,
        'NH3': 0.034589,
        'CH4': 0.103539,
        'SO2': 0.018581,
        'H2S': -0.001948,
        'S2': 0.024179,
    },
    'buffered_default_T2500_IW+2': {
        'CO2': 0.002297,
        'N2': 0.000066,
        'CO': -0.002239,
        'P_surf': 0.000281,
        'H2O': -0.000180,
        'H2': 0.003747,
        'NH3': 0.039453,
        'CH4': 0.108382,
        'SO2': 0.008471,
        'H2S': -0.009128,
        'S2': 0.003958,
    },
    'buffered_default_T2500_IW+4': {
        'P_surf': 0.000006,
        'H2O': -0.000053,
        'CO2': 0.000400,
        'N2': 0.000005,
        'SO2': 0.000030,
        'H2': 0.003874,
        'CO': -0.004136,
        'CH4': 0.106739,
        'NH3': 0.039612,
        'S2': -0.012924,
        'H2S': -0.017442,
    },
    'buffered_default_T2500_IW-2': {
        'P_surf': -0.000279,
        'H2O': -0.003951,
        'CO2': 0.004129,
        'N2': -0.000374,
        'H2': -0.000023,
        'CO': -0.000407,
        'CH4': 0.102673,
        'NH3': 0.033577,
        'SO2': 0.020320,
        'H2S': -0.001049,
        'S2': 0.027657,
    },
    'buffered_default_T2500_IW-4': {
        'P_surf': -0.000230,
        'H2O': -0.004176,
        'CO2': 0.003646,
        'N2': -0.000104,
        'H2': -0.000249,
        'CO': -0.000890,
        'CH4': 0.101739,
        'NH3': 0.033374,
        'SO2': 0.020814,
        'H2S': -0.000781,
        'S2': 0.028644,
    },
    'buffered_default_T3000_IW+0': {
        'CO2': -0.005878,
        'N2': -0.000876,
        'CO': -0.000323,
        'P_surf': -0.000721,
        'H2O': -0.002688,
        'H2': 0.000978,
        'NH3': 0.030512,
        'CH4': 0.068130,
        'SO2': 0.018566,
        'H2S': -0.005343,
        'S2': 0.021819,
    },
    'buffered_default_T3000_IW+2': {
        'P_surf': -0.000138,
        'H2O': -0.000555,
        'CO2': -0.003014,
        'N2': -0.000247,
        'H2': 0.003111,
        'CO': 0.002541,
        'CH4': 0.075261,
        'NH3': 0.034026,
        'SO2': 0.002231,
        'H2S': -0.019545,
        'S2': -0.010851,
    },
    'buffered_default_T3000_IW+4': {
        'P_surf': -0.000059,
        'H2O': -0.000109,
        'CO2': -0.000565,
        'N2': -0.000061,
        'SO2': -0.000058,
        'H2': 0.003557,
        'CO': 0.004990,
        'CH4': 0.078601,
        'NH3': 0.034788,
        'S2': -0.015429,
        'H2S': -0.021388,
    },
    'buffered_default_T3000_IW-2': {
        'P_surf': -0.000288,
        'CO2': -0.005863,
        'N2': -0.000415,
        'CO': -0.000308,
        'H2O': -0.003593,
        'H2': 0.000073,
        'NH3': 0.029386,
        'CH4': 0.066336,
        'SO2': 0.021400,
        'H2S': -0.003414,
        'S2': 0.027487,
    },
    'buffered_default_T3000_IW-4': {
        'P_surf': -0.000022,
        'CO2': -0.005706,
        'N2': -0.000126,
        'CO': -0.000151,
        'H2O': -0.003562,
        'H2': 0.000104,
        'NH3': 0.029577,
        'CH4': 0.066555,
        'SO2': 0.021722,
        'H2S': -0.003061,
        'S2': 0.028131,
    },
    'buffered_high_T1500_IW+0': {
        'P_surf': -0.000784,
        'H2O': 0.002879,
        'CO2': -0.047442,
        'N2': 0.000189,
        'H2': -0.003113,
        'CO': -0.033550,
        'CH4': 0.005857,
        'NH3': 0.008365,
        'SO2': 0.026862,
        'H2S': 0.000889,
        'S2': 0.038000,
    },
    'buffered_high_T1500_IW+2': {
        'P_surf': -0.001620,
        'H2O': -0.000760,
        'CO2': -0.011934,
        'N2': -0.000269,
        'H2': -0.006752,
        'CO': 0.001958,
        'CH4': 0.034087,
        'NH3': 0.002678,
        'SO2': 0.029456,
        'H2S': -0.000156,
        'S2': 0.043186,
    },
    'buffered_high_T1500_IW+4': {
        'P_surf': 0.000051,
        'H2O': 0.000223,
        'CO2': -0.000925,
        'N2': 0.000026,
        'H2': -0.005770,
        'CO': 0.012966,
        'NH3': 0.004299,
        'CH4': 0.047061,
        'SO2': 0.028257,
        'H2S': -0.000372,
        'S2': 0.040789,
    },
    'buffered_high_T1500_IW-2': {
        'P_surf': 0.000060,
        'H2O': 0.005638,
        'CO2': -0.057826,
        'N2': -0.000772,
        'H2': -0.000355,
        'CO': -0.043934,
        'CH4': 0.000990,
        'NH3': 0.012022,
        'SO2': 0.023594,
        'H2S': 0.000379,
        'S2': 0.031463,
    },
    'buffered_high_T1500_IW-4': {
        'P_surf': 0.000053,
        'H2O': 0.005906,
        'CO2': -0.059120,
        'N2': -0.001027,
        'H2': -0.000087,
        'CO': -0.045228,
        'CH4': 0.000232,
        'NH3': 0.012297,
        'SO2': 0.023115,
        'H2S': 0.000168,
        'S2': 0.030504,
    },
    'buffered_high_T2000_IW+0': {
        'P_surf': -0.003724,
        'H2O': -0.006452,
        'CO2': -0.006267,
        'N2': -0.002034,
        'H2': -0.003688,
        'CO': -0.012415,
        'CH4': 0.086798,
        'NH3': 0.023520,
        'SO2': 0.023528,
        'H2S': -0.000868,
        'S2': 0.033047,
    },
    'buffered_high_T2000_IW+2': {
        'P_surf': -0.000090,
        'H2O': -0.000559,
        'CO2': 0.002711,
        'N2': -0.000371,
        'H2': 0.002204,
        'CO': -0.003438,
        'CH4': 0.107560,
        'NH3': 0.033191,
        'SO2': 0.018282,
        'H2S': -0.000222,
        'S2': 0.022555,
    },
    'buffered_high_T2000_IW+4': {
        'P_surf': 0.000390,
        'H2O': 0.000383,
        'CO2': 0.000707,
        'N2': 0.000195,
        'H2': 0.003147,
        'CO': -0.005442,
        'CH4': 0.107442,
        'NH3': 0.034887,
        'SO2': 0.005414,
        'H2S': -0.012147,
        'S2': -0.003181,
    },
    'buffered_high_T2000_IW-2': {
        'P_surf': -0.007319,
        'H2O': -0.012480,
        'CO2': -0.037888,
        'N2': -0.000901,
        'H2': -0.009716,
        'CO': -0.044037,
        'CH4': 0.043120,
        'NH3': 0.015045,
        'SO2': 0.030205,
        'H2S': -0.000220,
        'S2': 0.046401,
    },
    'buffered_high_T2000_IW-4': {
        'P_surf': -0.003811,
        'H2O': -0.008254,
        'CO2': -0.077258,
        'N2': -0.000619,
        'H2': -0.005491,
        'CO': -0.083406,
        'CH4': 0.012202,
        'NH3': 0.021524,
        'SO2': 0.026313,
        'H2S': 0.000114,
        'S2': 0.038616,
    },
    'buffered_high_T2500_IW+0': {
        'P_surf': -0.001064,
        'H2O': -0.003557,
        'CO2': 0.002519,
        'N2': -0.001650,
        'H2': 0.000370,
        'CO': -0.002016,
        'CH4': 0.101851,
        'NH3': 0.033529,
        'SO2': 0.020039,
        'H2S': -0.000937,
        'S2': 0.027094,
    },
    'buffered_high_T2500_IW+2': {
        'P_surf': 0.000040,
        'H2O': -0.000445,
        'N2': -0.000197,
        'H2': 0.003483,
        'NH3': 0.038925,
        'CH4': 0.107723,
        'CO2': 0.002167,
        'CO': -0.002369,
        'SO2': 0.015304,
        'H2S': -0.002559,
        'S2': 0.017625,
    },
    'buffered_high_T2500_IW+4': {
        'P_surf': 0.000028,
        'H2O': -0.000030,
        'CO2': 0.000411,
        'N2': 0.000009,
        'SO2': 0.000260,
        'H2': 0.003898,
        'CO': -0.004125,
        'CH4': 0.106797,
        'NH3': 0.039650,
        'S2': -0.012464,
        'H2S': -0.017189,
    },
    'buffered_high_T2500_IW-2': {
        'P_surf': -0.002327,
        'H2O': -0.006661,
        'CO2': -0.003470,
        'N2': -0.001153,
        'H2': -0.002734,
        'CO': -0.008006,
        'CH4': 0.089653,
        'NH3': 0.029122,
        'SO2': 0.023726,
        'H2S': -0.000354,
        'S2': 0.034468,
    },
    'buffered_high_T2500_IW-4': {
        'P_surf': -0.006352,
        'H2O': -0.012424,
        'CO2': -0.029132,
        'N2': -0.000421,
        'H2': -0.008496,
        'CO': -0.033668,
        'CH4': 0.052466,
        'NH3': 0.020844,
        'SO2': 0.029777,
        'H2S': -0.000065,
        'S2': 0.046571,
    },
    'buffered_high_T3000_IW+0': {
        'P_surf': -0.000884,
        'CO2': -0.005983,
        'N2': -0.001324,
        'CO': -0.000428,
        'H2O': -0.002992,
        'H2': 0.000674,
        'NH3': 0.029832,
        'CH4': 0.067417,
        'SO2': 0.022643,
        'H2S': -0.001571,
        'S2': 0.029972,
    },
    'buffered_high_T3000_IW+2': {
        'CO2': -0.002843,
        'N2': -0.000147,
        'CO': 0.002712,
        'P_surf': 0.000182,
        'H2O': -0.000175,
        'H2': 0.003491,
        'NH3': 0.034647,
        'CH4': 0.076192,
        'SO2': 0.010495,
        'H2S': -0.010901,
        'S2': 0.005677,
    },
    'buffered_high_T3000_IW+4': {
        'P_surf': -0.000060,
        'H2O': -0.000109,
        'CO2': -0.000566,
        'N2': -0.000065,
        'SO2': -0.000031,
        'H2': 0.003558,
        'CO': 0.004989,
        'CH4': 0.078601,
        'NH3': 0.034787,
        'S2': -0.015376,
        'H2S': -0.021361,
    },
    'buffered_high_T3000_IW-2': {
        'P_surf': -0.000559,
        'H2O': -0.004061,
        'CO2': -0.006708,
        'N2': -0.000873,
        'H2': -0.000395,
        'CO': -0.001153,
        'CH4': 0.064554,
        'NH3': 0.028454,
        'SO2': 0.024583,
        'H2S': -0.000699,
        'S2': 0.033853,
    },
    'buffered_high_T3000_IW-4': {
        'P_surf': -0.001765,
        'H2O': -0.005946,
        'CO2': -0.012512,
        'N2': -0.000466,
        'H2': -0.002279,
        'CO': -0.006957,
        'CH4': 0.054982,
        'NH3': 0.025831,
        'SO2': 0.026724,
        'H2S': -0.000443,
        'S2': 0.038133,
    },
    'buffered_low_T1500_IW+0': {
        'P_surf': 0.000978,
        'H2O': 0.005386,
        'CO2': -0.011318,
        'N2': 0.000981,
        'H2': -0.000607,
        'CO': 0.002574,
        'CH4': 0.046995,
        'NH3': 0.012521,
        'SO2': 0.024431,
        'H2S': 0.000965,
        'S2': 0.033138,
    },
    'buffered_low_T1500_IW+2': {
        'P_surf': 0.000308,
        'H2O': 0.001629,
        'CO2': -0.005612,
        'N2': 0.000296,
        'H2': -0.004364,
        'CO': 0.008280,
        'CH4': 0.045186,
        'NH3': 0.006543,
        'SO2': 0.027203,
        'H2S': -0.000020,
        'S2': 0.038681,
    },
    'buffered_low_T1500_IW+4': {
        'P_surf': 0.000660,
        'H2O': 0.000950,
        'N2': 0.000338,
        'H2': -0.005043,
        'NH3': 0.005546,
        'CH4': 0.048821,
        'CO2': -0.000619,
        'CO': 0.013272,
        'SO2': 0.014445,
        'H2S': -0.013457,
        'S2': 0.013166,
    },
    'buffered_low_T1500_IW-2': {
        'P_surf': 0.000074,
        'H2O': 0.005797,
        'CO2': -0.014206,
        'N2': 0.000269,
        'H2': -0.000196,
        'CO': -0.000315,
        'CH4': 0.044927,
        'NH3': 0.012781,
        'SO2': 0.023321,
        'H2S': 0.000266,
        'S2': 0.030917,
    },
    'buffered_low_T1500_IW-4': {
        'P_surf': -0.001348,
        'H2O': 0.004192,
        'CO2': -0.019541,
        'N2': 0.000077,
        'H2': -0.001800,
        'CO': -0.005649,
        'CH4': 0.036385,
        'NH3': 0.010279,
        'SO2': 0.024723,
        'H2S': 0.000063,
        'S2': 0.033720,
    },
    'buffered_low_T2000_IW+0': {
        'P_surf': -0.000458,
        'H2O': -0.002238,
        'CO2': 0.005032,
        'N2': -0.000501,
        'H2': 0.000525,
        'CO': -0.001116,
        'CH4': 0.106524,
        'NH3': 0.030607,
        'SO2': 0.018608,
        'H2S': -0.001574,
        'S2': 0.023208,
    },
    'buffered_low_T2000_IW+2': {
        'P_surf': 0.000278,
        'H2O': -0.000072,
        'CO2': 0.002984,
        'N2': 0.000110,
        'H2': 0.002691,
        'CO': -0.003164,
        'CH4': 0.108808,
        'NH3': 0.034162,
        'SO2': 0.011626,
        'H2S': -0.006390,
        'S2': 0.009243,
    },
    'buffered_low_T2000_IW+4': {
        'P_surf': 0.000025,
        'H2O': -0.000027,
        'CO2': 0.000516,
        'N2': 0.000021,
        'SO2': 0.000104,
        'H2': 0.002737,
        'CO': -0.005632,
        'CH4': 0.106431,
        'NH3': 0.034185,
        'S2': -0.013801,
        'H2S': -0.017867,
    },
    'buffered_low_T2000_IW-2': {
        'P_surf': -0.000121,
        'H2O': -0.002719,
        'CO2': 0.005927,
        'N2': -0.000154,
        'H2': 0.000045,
        'CO': -0.000222,
        'CH4': 0.106457,
        'NH3': 0.030059,
        'SO2': 0.019720,
        'H2S': -0.000943,
        'S2': 0.025432,
    },
    'buffered_low_T2000_IW-4': {
        'P_surf': -0.000012,
        'H2O': -0.002743,
        'CO2': 0.005997,
        'N2': -0.000006,
        'H2': 0.000020,
        'CO': -0.000152,
        'CH4': 0.106479,
        'NH3': 0.030097,
        'SO2': 0.019903,
        'H2S': -0.000784,
        'S2': 0.025798,
    },
    'buffered_low_T2500_IW+0': {
        'CO2': 0.003329,
        'N2': -0.000785,
        'CO': -0.001207,
        'P_surf': -0.000660,
        'H2O': -0.002895,
        'H2': 0.001033,
        'NH3': 0.034955,
        'CH4': 0.103985,
        'SO2': 0.013914,
        'H2S': -0.006399,
        'S2': 0.014845,
    },
    'buffered_low_T2500_IW+2': {
        'P_surf': 0.000032,
        'H2O': -0.000487,
        'CO2': 0.002164,
        'N2': -0.000052,
        'H2': 0.003441,
        'CO': -0.002372,
        'CH4': 0.107636,
        'NH3': 0.038934,
        'SO2': 0.002088,
        'H2S': -0.015817,
        'S2': -0.008808,
    },
    'buffered_low_T2500_IW+4': {
        'P_surf': 0.000004,
        'H2O': -0.000056,
        'CO2': 0.000399,
        'N2': 0.000004,
        'SO2': 0.000007,
        'H2': 0.003872,
        'CO': -0.004137,
        'CH4': 0.106733,
        'NH3': 0.039609,
        'S2': -0.012970,
        'H2S': -0.017468,
    },
    'buffered_low_T2500_IW-2': {
        'P_surf': -0.000251,
        'CO2': 0.004141,
        'N2': -0.000358,
        'CO': -0.000395,
        'H2O': -0.003792,
        'H2': 0.000136,
        'NH3': 0.033824,
        'CH4': 0.103003,
        'SO2': 0.016280,
        'H2S': -0.004930,
        'S2': 0.019576,
    },
    'buffered_low_T2500_IW-4': {
        'P_surf': -0.000002,
        'CO2': 0.004427,
        'N2': -0.000106,
        'CO': -0.000109,
        'H2O': -0.003756,
        'H2': 0.000171,
        'NH3': 0.034003,
        'CH4': 0.103361,
        'SO2': 0.016548,
        'H2S': -0.004627,
        'S2': 0.020112,
    },
    'buffered_low_T3000_IW+0': {
        'CO2': -0.005789,
        'N2': -0.000745,
        'CO': -0.000234,
        'P_surf': -0.000564,
        'H2O': -0.002507,
        'H2': 0.001159,
        'NH3': 0.030849,
        'CH4': 0.068581,
        'SO2': 0.011606,
        'H2S': -0.012123,
        'S2': 0.007898,
    },
    'buffered_low_T3000_IW+2': {
        'P_surf': -0.000328,
        'H2O': -0.000762,
        'CO2': -0.003117,
        'N2': -0.000343,
        'SO2': -0.000045,
        'H2': 0.002905,
        'CO': 0.002438,
        'CH4': 0.074744,
        'NH3': 0.033669,
        'S2': -0.015405,
        'H2S': -0.022028,
    },
    'buffered_low_T3000_IW+4': {
        'P_surf': -0.000037,
        'H2O': -0.000094,
        'CO2': -0.000550,
        'N2': -0.000045,
        'SO2': -0.000045,
        'H2': 0.003572,
        'CO': 0.005005,
        'CH4': 0.078647,
        'NH3': 0.034819,
        'S2': -0.015404,
        'H2S': -0.021360,
    },
    'buffered_low_T3000_IW-2': {
        'P_surf': -0.000295,
        'CO2': -0.005944,
        'N2': -0.000450,
        'CO': -0.000389,
        'H2O': -0.003481,
        'H2': 0.000186,
        'NH3': 0.029536,
        'CH4': 0.066480,
        'SO2': 0.014469,
        'H2S': -0.010233,
        'S2': 0.013624,
    },
    'buffered_low_T3000_IW-4': {
        'P_surf': -0.000025,
        'H2O': -0.003435,
        'N2': -0.000180,
        'H2': 0.000231,
        'NH3': 0.029739,
        'CH4': 0.066790,
        'CO2': -0.005724,
        'CO': -0.000169,
        'SO2': 0.014751,
        'H2S': -0.009905,
        'S2': 0.014189,
    },
}

AUTHO_EXPECTED_DEX: dict[str, dict[str, float]] = {
    'authO_default_T1500': {
        'P_surf': 0.000003,
        'H2O': 0.000004,
        'CO2': 0.000003,
        'N2': 0.000003,
        'SO2': 0.000003,
        'O2': 0.000085,
        'H2': -0.006032,
        'CO': 0.013852,
        'CH4': 0.047380,
        'NH3': 0.003895,
        'S2': -0.015889,
        'H2S': -0.028973,
    },
    'authO_default_T2000': {
        'P_surf': 0.000003,
        'H2O': 0.000002,
        'CO2': 0.000020,
        'N2': 0.000004,
        'SO2': 0.000004,
        'O2': -0.000718,
        'H2': 0.003124,
        'CO': -0.005769,
        'CH4': 0.107427,
        'NH3': 0.034758,
        'S2': -0.012566,
        'H2S': -0.016863,
    },
    'authO_default_T2500': {
        'P_surf': 0.000003,
        'H2O': -0.000014,
        'CO2': 0.000126,
        'N2': 0.000004,
        'SO2': 0.000005,
        'O2': -0.000181,
        'H2': 0.004004,
        'CO': -0.004319,
        'CH4': 0.106906,
        'NH3': 0.039806,
        'S2': -0.012612,
        'H2S': -0.017156,
    },
    'authO_default_T3000': {
        'P_surf': 0.000003,
        'H2O': -0.000077,
        'CO2': -0.000512,
        'N2': -0.000039,
        'SO2': -0.000030,
        'O2': 0.002875,
        'H2': 0.002152,
        'CO': 0.003605,
        'CH4': 0.072969,
        'NH3': 0.032692,
        'H2S': -0.025641,
        'S2': -0.021125,
    },
    'authO_high_T1500': {
        'P_surf': 0.000003,
        'H2O': 0.000003,
        'CO2': 0.000003,
        'N2': 0.000003,
        'SO2': 0.000003,
        'O2': 0.000085,
        'H2': -0.006031,
        'CO': 0.013853,
        'CH4': 0.047381,
        'NH3': 0.003895,
        'S2': -0.015887,
        'H2S': -0.028972,
    },
    'authO_high_T2000': {
        'P_surf': 0.000003,
        'H2O': 0.000003,
        'CO2': 0.000011,
        'N2': 0.000004,
        'SO2': 0.000004,
        'O2': -0.000721,
        'H2': 0.003126,
        'CO': -0.005777,
        'CH4': 0.107426,
        'NH3': 0.034761,
        'S2': -0.012560,
        'H2S': -0.016857,
    },
    'authO_high_T2500': {
        'P_surf': 0.000003,
        'H2O': -0.000005,
        'CO2': 0.000061,
        'N2': 0.000003,
        'SO2': 0.000004,
        'O2': -0.000221,
        'H2': 0.004033,
        'CO': -0.004364,
        'CH4': 0.106939,
        'NH3': 0.039850,
        'S2': -0.012533,
        'H2S': -0.017088,
    },
    'authO_high_T3000': {
        'P_surf': 0.000003,
        'H2O': -0.000034,
        'CO2': -0.000246,
        'N2': -0.000019,
        'SO2': -0.000010,
        'O2': 0.002971,
        'H2': 0.002146,
        'CO': 0.003823,
        'CH4': 0.073128,
        'NH3': 0.032693,
        'H2S': -0.025722,
        'S2': -0.021276,
    },
    'authO_low_T1500': {
        'P_surf': 0.000003,
        'H2O': 0.000004,
        'CO2': 0.000002,
        'N2': 0.000003,
        'SO2': 0.000003,
        'O2': 0.000085,
        'H2': -0.006032,
        'CO': 0.013851,
        'CH4': 0.047379,
        'NH3': 0.003895,
        'S2': -0.015889,
        'H2S': -0.028973,
    },
    'authO_low_T2000': {
        'P_surf': 0.000003,
        'H2O': -0.000000,
        'CO2': 0.000040,
        'N2': 0.000004,
        'SO2': 0.000004,
        'O2': -0.000708,
        'H2': 0.003117,
        'CO': -0.005754,
        'CH4': 0.107424,
        'NH3': 0.034748,
        'S2': -0.012585,
        'H2S': -0.016879,
    },
    'authO_low_T2500': {
        'P_surf': 0.000003,
        'H2O': -0.000035,
        'CO2': 0.000264,
        'N2': 0.000004,
        'SO2': 0.000005,
        'O2': -0.000103,
        'H2': 0.003944,
        'CO': -0.004221,
        'CH4': 0.106845,
        'NH3': 0.039716,
        'S2': -0.012769,
        'H2S': -0.017295,
    },
    'authO_low_T3000': {
        'P_surf': 0.000003,
        'H2O': -0.000163,
        'CO2': -0.001023,
        'N2': -0.000076,
        'SO2': -0.000067,
        'O2': 0.002663,
        'H2': 0.002172,
        'CO': 0.003200,
        'CH4': 0.072709,
        'NH3': 0.032702,
        'H2S': -0.025446,
        'S2': -0.020774,
    },
}

GAS_SPECIES_STOICH: dict[str, dict[str, int]] = {
    'H2O': {'H': 2, 'O': 1},
    'CO2': {'C': 1, 'O': 2},
    'N2': {'N': 2},
    'S2': {'S': 2},
    'SO2': {'S': 1, 'O': 2},
    'H2S': {'H': 2, 'S': 1},
    'NH3': {'N': 1, 'H': 3},
    'H2': {'H': 2},
    'CH4': {'C': 1, 'H': 4},
    'CO': {'C': 1, 'O': 1},
    'O2': {'O': 2},
}


def _assert_near_dex(
    actual_dex: float,
    expected_dex: float,
    margin_dex: float,
    label: str,
) -> None:
    """Assert that a signed log10 ratio [dex] lies within expected_dex +- margin_dex."""
    lo_dex = expected_dex - margin_dex
    hi_dex = expected_dex + margin_dex
    assert lo_dex <= actual_dex <= hi_dex, (
        f'{label}: log10 offset {actual_dex:+.6f} dex outside '
        f'[{lo_dex:+.6f}, {hi_dex:+.6f}] dex '
        f'(expected {expected_dex:+.6f} +- {margin_dex:.4f})'
    )


def _reconstruct_gas_element_masses(
    cal_out: dict[str, float],
    r_int: float,
    g_surf: float,
    elements: tuple[str, ...],
) -> dict[str, float]:
    """Rebuild gas-phase element totals [kg] from solved species partial pressures."""
    p_tot = sum(float(cal_out[f'{sp}_bar']) for sp in GAS_SPECIES_STOICH)
    mu_atm = (
        sum(float(cal_out[f'{sp}_bar']) * float(molar_mass[sp]) for sp in GAS_SPECIES_STOICH)
        / p_tot
    )
    p_to_m = 1.0e5 * 4.0 * math.pi * (r_int**2) / g_surf
    totals = {el: 0.0 for el in elements}
    for sp, stoich in GAS_SPECIES_STOICH.items():
        m_sp = float(molar_mass[sp])
        sp_mass = float(cal_out[f'{sp}_bar']) * p_to_m * (m_sp / mu_atm)
        for el, count in stoich.items():
            if el in totals:
                totals[el] += sp_mass * (count * float(molar_mass[el]) / m_sp)
    return totals


def _build_gas_only_ddict(
    m_mantle: float,
    g_surf: float,
    r_int: float,
    t_magma: float,
    fo2_shift: float,
) -> dict[str, float | int | str]:
    """Construct CALLIOPE gas-only parameter dictionary (Phi_global = 0.0, Fischer IW buffer)."""
    ddict: dict[str, float | int | str] = {
        'M_mantle': m_mantle,
        'gravity': g_surf,
        'radius': r_int,
        'Phi_global': 0.0,
        'T_magma': t_magma,
        'fO2_shift_IW': fo2_shift,
        'fO2_model': 'fischer',
    }
    for sp in volatile_species:
        ddict[f'{sp}_included'] = 1
        ddict[f'{sp}_initial_bar'] = 0.0
    for ng in noble_gases:
        ddict[f'{ng}_included'] = 0
        ddict[f'{ng}_initial_bar'] = 0.0
        ddict[f'{ng}_ppmw'] = 0.0
    return ddict


def _leaf(table: dict[str, Any], key: str, idx: int) -> float:
    """Return the value of model ``idx`` of the batch from an ``Output.to_dict`` leaf."""
    return float(np.ravel(table[key])[idx])


def _solve_atmodeller(
    species: tuple[Any, ...],
    cases: list[dict[str, Any]],
    elements: tuple[str, ...],
    planet: dict[str, float],
    label: str,
    activity_constraints: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Solve the cases as one atmodeller batch and assert that every case converged.

    Parameters
    ----------
    species : tuple
        atmodeller gas species of the network.
    cases : list of dict
        Cases with ``T_K`` [K], ``atm_targets`` (element mass [kg]) and ``case_id``.
    elements : tuple of str
        Elements whose mass in ``atm_targets`` constrains the solve.
    planet : dict
        Scalar ``Planet.from_species`` inputs, broadcast over the cases.
    label : str
        Name of the batch in the failure message.
    activity_constraints : dict, optional
        atmodeller activity constraints, for example a fixed O2 fugacity [bar].

    Returns
    -------
    dict
        ``Output.to_dict()`` of the batch; leaves are indexed by case.
    """
    out = atmodeller.EquilibriumModel(
        atmodeller.Parameters(
            atmodeller.Planet.from_species(
                species, temperature=np.array([c['T_K'] for c in cases]), **planet
            ),
            activity_constraints=activity_constraints,
            mass_constraints={
                el: np.array([c['atm_targets'][el] for c in cases]) for el in elements
            },
            solver_parameters=atmodeller.SolverParameters(
                atol=1.0e-6, rtol=1.0e-4, max_steps=1024, max_starts=10
            ),
        )
    ).solve_with_default()
    assert isinstance(out, atmodeller.Output)
    ok = np.asarray(out.checked_solution.success, dtype=bool)
    failed = [cases[i]['case_id'] for i in np.where(~ok)[0]]
    assert np.all(ok), f'atmodeller {label} solve failed on {failed}'
    return out.to_dict()


def _guarded_log10_ratio(p1: float, p2: float) -> float:
    """Return log10(p1 / p2), or nan if either pressure is non-positive."""
    if p1 <= 0.0 or p2 <= 0.0:
        return float('nan')
    return math.log10(p1 / p2)


def _solve_calliope_gas_only(
    target: dict[str, float],
    ddict: dict[str, float | int | str],
    autho: bool,
) -> dict[str, float]:
    """Solve CALLIOPE gas-only equilibrium with nguess=1000 using a local RNG."""
    kw: dict[str, Any] = {
        'rtol': 1.0e-5,
        'atol': 1.0e10,
        'xtol': 1.0e-8,
        'nguess': 1000,
        'opt_solver': False,
        'print_result': False,
    }
    fo2 = float(ddict['fO2_shift_IW'])
    if autho:
        return equilibrium_atmosphere_authoritative_O(
            target, ddict, fO2_hint=fo2, random_seed=42, **kw
        )
    rng = np.random.default_rng(42)
    orig_get_init = solve_mod.get_initial_pressures

    def _seeded_get_init(
        target_d_arg: dict[str, float],
        p_guess_max: float = solve_mod.P_GUESS_MAX_BAR,
        n_extra: int = 0,
    ) -> tuple[float, ...]:
        hi = np.log10(p_guess_max)
        lo = np.log10(solve_mod.P_GUESS_MIN_BAR)
        return tuple(
            float(10.0 ** rng.uniform(low=lo, high=hi)) for _ in range(4 + int(n_extra))
        )

    solve_mod.get_initial_pressures = _seeded_get_init
    try:
        return equilibrium_atmosphere(target, ddict, **kw)
    finally:
        solve_mod.get_initial_pressures = orig_get_init


def test_required_env_guards(monkeypatch):
    """CHEM_CROSS_CODE_REQUIRED accepts unset, '0' and '1' and enforces the module on '1'."""
    for bad_val in ('true', 'yes', '2', 'false'):
        monkeypatch.setenv('CHEM_CROSS_CODE_REQUIRED', bad_val)
        with pytest.raises(pytest.fail.Exception, match='Invalid CHEM_CROSS_CODE_REQUIRED'):
            _check_cross_code_required_env('atmodeller')
    for ok_val in ('0', '1', ''):
        monkeypatch.setenv('CHEM_CROSS_CODE_REQUIRED', ok_val)
        _check_cross_code_required_env('math')
    monkeypatch.setenv('CHEM_CROSS_CODE_REQUIRED', '1')
    with pytest.raises(ModuleNotFoundError):
        _check_cross_code_required_env('_nonexistent_cross_code_module_r62')
    monkeypatch.setenv('CHEM_CROSS_CODE_REQUIRED', '0')
    _check_cross_code_required_env('_nonexistent_cross_code_module_r62')


def test_atm_api_check_covers_each_name_used():
    """The 2.x API check lists every atmodeller name this module uses and reports each one."""
    used = {
        n.attr
        for n in ast.walk(ast.parse(Path(__file__).read_text(encoding='utf-8')))
        if isinstance(n, ast.Attribute)
        and isinstance(n.value, ast.Name)
        and n.value.id == 'atmodeller'
    }
    assert used == set(_ATM_API)
    for name in sorted(used):
        stub = types.SimpleNamespace(**{n: object for n in used if n != name})
        assert _missing_atm_api(stub) == [name]


@pytest.mark.parametrize('required', [None, '1'], ids=['optional', 'required'])
def test_atmodeller_without_2x_api_skips_or_fails(tmp_path, required):
    """An atmodeller without the 2.x API skips this module, or fails it when required."""
    (tmp_path / 'atmodeller').mkdir()
    (tmp_path / 'atmodeller' / '__init__.py').write_text('SpeciesNetwork = object\n')
    env = dict(os.environ)
    env.pop('PYTEST_ADDOPTS', None)
    env.pop('CHEM_CROSS_CODE_REQUIRED', None)
    if required:
        env['CHEM_CROSS_CODE_REQUIRED'] = required
    env['PYTHONPATH'] = os.pathsep.join(filter(None, [str(tmp_path), env.get('PYTHONPATH')]))
    run = subprocess.run(
        [sys.executable, '-m', 'pytest', __file__, '--collect-only', '-rs']
        + ['-o', 'addopts=', '-p', 'no:cacheprovider'],
        env=env,
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert '2.x API' in run.stdout, run.stdout[-2000:]
    # Exit 5: the module skips, so no test is collected; exit 2: collection fails.
    assert run.returncode == (2 if required else 5), run.stdout[-2000:]


def test_solve_atmodeller_names_each_unconverged_case(monkeypatch):
    """The batch solve returns the output of a converged batch and fails on an unconverged case."""

    class _Out:
        def __init__(self, success):
            self.checked_solution = types.SimpleNamespace(success=np.array(success))

        def to_dict(self):
            return {'batch': 'out'}

    cases = [
        {'T_K': 1500.0, 'atm_targets': {'O': 1.0}, 'case_id': c} for c in ('c0', 'c1', 'c2')
    ]
    for success, failed in (([True] * 3, None), ([True, False, True], 'c1')):
        stub = types.SimpleNamespace(
            Output=_Out,
            EquilibriumModel=lambda _p, s=success: types.SimpleNamespace(
                solve_with_default=lambda: _Out(s)
            ),
            Parameters=lambda *a, **k: None,
            Planet=types.SimpleNamespace(from_species=lambda *a, **k: None),
            SolverParameters=lambda **k: None,
        )
        monkeypatch.setitem(globals(), 'atmodeller', stub)
        if failed is None:
            assert _solve_atmodeller((), cases, ('O',), {}, 'stub') == {'batch': 'out'}
        else:
            with pytest.raises(AssertionError, match=rf"stub solve failed on \['{failed}'\]"):
                _solve_atmodeller((), cases, ('O',), {}, 'stub')


def test_calliope_equilibrium_constants_and_reaction_quotients_vs_nasa_glenn(
    record_property, validation_plot
):
    """Verify CALLIOPE ModifiedKeq and secondary gas speciation.

    Checked against NASA Glenn reference data.
    """
    keq_models = {
        key: ModifiedKeq(key, 'fischer')
        for key in (
            'janaf_H2',
            'janaf_CO',
            'schaefer_CH4',
            'janaf_SO2',
            'janaf_NH3',
            'janaf_H2S',
        )
    }
    st_expected = {
        'janaf_H2': 0.5,
        'janaf_CO': 0.5,
        'schaefer_CH4': 1.0,
        'janaf_SO2': 0.0,
        'janaf_NH3': 0.0,
        'janaf_H2S': 0.0,
    }
    fo2_model = OxygenFugacity('fischer')
    pin = {'H2O': 120.0, 'CO2': 80.0, 'N2': 15.0, 'S2': 4.0}
    offsets: list[tuple[float, str, float, float]] = []

    for t_k, ref_dict in NASA_GLENN_LOG10_K_REF.items():
        t_label = f'T={int(t_k)} K'
        log10_f = float(fo2_model(t_k, 0.0))
        lk: dict[str, float] = {}
        for key, model in keq_models.items():
            val, st = model.callmodel(t_k)
            lk[key] = float(val)
            assert float(st) == pytest.approx(st_expected[key], abs=0.0), (
                f'{t_label} {key} stoich'
            )
            # Check ModifiedKeq.__call__ at fO2_shift = 0 and nonzero shifts (+2 vs -2).
            assert float(model(t_k, 0.0)) == pytest.approx(
                10.0 ** (lk[key] - st_expected[key] * log10_f), rel=1.0e-12, abs=0.0
            ), f'{t_label} {key} __call__'
            ratio_shift = float(model(t_k, 2.0)) / float(model(t_k, -2.0))
            assert ratio_shift == pytest.approx(
                10.0 ** (-4.0 * st_expected[key]), rel=1.0e-12, abs=0.0
            ), f'{t_label} {key} fO2 shift ratio'

        # Solve gas-only equilibrium and verify reaction quotients in log10 space.
        ddict = _build_gas_only_ddict(
            m_mantle=4.0311e24,
            g_surf=9.930522397640205,
            r_int=6.335439e6,
            t_magma=t_k,
            fo2_shift=0.0,
        )
        m_atm = atmosphere_mass(pin, ddict)
        target = {el: m_atm[el] for el in ('H', 'C', 'N', 'S')}
        out = equilibrium_atmosphere(
            target,
            ddict,
            p_guess=pin,
            rtol=1.0e-5,
            atol=1.0e10,
            xtol=1.0e-8,
            nguess=1000,
            opt_solver=False,
            print_result=False,
        )

        p_h2o = float(out['H2O_bar'])
        p_co2 = float(out['CO2_bar'])
        p_n2 = float(out['N2_bar'])
        p_s2 = float(out['S2_bar'])
        p_o2 = float(out['O2_bar'])
        p_h2 = float(out['H2_bar'])
        p_co = float(out['CO_bar'])
        p_ch4 = float(out['CH4_bar'])
        p_so2 = float(out['SO2_bar'])
        p_nh3 = float(out['NH3_bar'])
        p_h2s = float(out['H2S_bar'])

        q_h2 = p_h2 * (p_o2**0.5) / p_h2o
        q_co = p_co * (p_o2**0.5) / p_co2
        q_so2 = p_so2 / ((p_s2**0.5) * p_o2)
        q_nh3 = p_nh3 / ((p_n2**0.5) * (p_h2**1.5))
        q_ch4 = p_ch4 * p_o2 / (p_co2 * (p_h2**2))
        q_h2s = p_h2s / ((p_s2**0.5) * p_h2)

        assert math.log10(q_h2) == pytest.approx(lk['janaf_H2'], rel=1.0e-12, abs=0.0), (
            f'{t_label} H2 mass-action'
        )
        assert math.log10(q_co) == pytest.approx(lk['janaf_CO'], rel=1.0e-12, abs=0.0), (
            f'{t_label} CO mass-action'
        )
        assert math.log10(q_so2) == pytest.approx(
            0.5 * lk['janaf_SO2'], rel=1.0e-12, abs=0.0
        ), f'{t_label} SO2 mass-action'
        assert math.log10(q_nh3) == pytest.approx(
            0.5 * lk['janaf_NH3'], rel=1.0e-12, abs=0.0
        ), f'{t_label} NH3 mass-action'
        assert math.log10(q_ch4) == pytest.approx(lk['schaefer_CH4'], rel=1.0e-12, abs=0.0), (
            f'{t_label} CH4 mass-action'
        )
        assert math.log10(q_h2s) == pytest.approx(
            0.5 * lk['janaf_H2S'], rel=1.0e-12, abs=0.0
        ), f'{t_label} H2S mass-action'

        product_quotients = {
            'H2': math.log10(q_h2) - ref_dict['janaf_H2'],
            'CO': math.log10(q_co) - ref_dict['janaf_CO'],
            'CH4': math.log10(q_ch4) - ref_dict['schaefer_CH4'],
            'SO2': math.log10(q_so2) - 0.5 * ref_dict['janaf_SO2'],
            'NH3': math.log10(q_nh3) - 0.5 * ref_dict['janaf_NH3'],
            'H2S': math.log10(q_h2s) - 0.5 * ref_dict['janaf_H2S'],
        }
        exp_k = K_OFFSET_EXPECTED_DEX[t_k]
        for sp, d_val in product_quotients.items():
            offsets.append((t_k, sp, d_val, exp_k[sp]))
            _assert_near_dex(
                d_val,
                exp_k[sp],
                K_OFFSET_MARGIN_DEX,
                f'{t_label} {sp}',
            )

    def figure():
        import matplotlib.pyplot as plt

        colors = plt.rcParams['axes.prop_cycle'].by_key()['color']
        fig, ax = plt.subplots()
        for k, sp in enumerate(('H2', 'CO', 'CH4', 'SO2', 'NH3', 'H2S')):
            rows = [(t, d, e) for t, s_, d, e in offsets if s_ == sp]
            color = colors[k % len(colors)]
            ax.errorbar(
                [t for t, _, _ in rows],
                [e for _, _, e in rows],
                yerr=K_OFFSET_MARGIN_DEX,
                fmt='none',
                capsize=4,
                color=color,
            )
            ax.plot(
                [t for t, _, _ in rows], [d for _, d, _ in rows], 'o', color=color, label=sp
            )
        ax.axhline(0.0, color='0.5', ls=':')
        ax.set(xlabel='T [K]', ylabel=r'$\log_{10} Q - \log_{10} K_\mathrm{NASA}$ [dex]')
        ax.legend(ncols=3, fontsize='small')
        fig.tight_layout()
        return fig

    validation_plot(figure, 'chemistry_nasa_glenn_offsets')


def test_calliope_vs_atmodeller_72_case_gas_only_grid(
    record_property, tmp_path, validation_plot
):
    """Verify CALLIOPE vs atmodeller cross-code agreement over all 72 gas-only grid cases."""
    report_env = os.environ.get('CHEM_SULFUR_REPORT_PATH')
    report_path = Path(report_env) if report_env else (tmp_path / 'sulfur_72_case_report.tsv')
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text('case_id\td_H2S_dex\td_S2_dex\td_SO2_dex\n', encoding='utf-8')

    mass_ocean = float(ocean_moles * molar_mass['H2'])
    m_earth = 5.972e24
    r_earth = 6.335439e6
    cmf = 0.325
    m_mantle = (1.0 - cmf) * m_earth
    atom_mass_atm = {el: Formula(el).mass * 1.0e-3 for el in ('H', 'C', 'N', 'S', 'O')}

    # Define inventories in moles (with exact 0.5*n_H + 2*n_C + 2*n_S stoichiometric O)
    # and convert to kg per code with that code's atomic masses.
    moles_inventories: dict[str, dict[str, float]] = {}
    for label, scale in (('low', 0.1), ('default', 1.0), ('high', 10.0)):
        h_ref = scale * mass_ocean
        n_h = h_ref / float(molar_mass['H'])
        n_c = h_ref / float(molar_mass['C'])
        n_n = (0.5 * h_ref) / float(molar_mass['N'])
        n_s = h_ref / float(molar_mass['S'])
        n_o = 0.5 * n_h + 2.0 * n_c + 2.0 * n_s
        moles_inventories[label] = {'H': n_h, 'C': n_c, 'N': n_n, 'S': n_s, 'O': n_o}

    buffered_cases: list[dict[str, Any]] = []
    for inv_label in ('low', 'default', 'high'):
        m_inv = moles_inventories[inv_label]
        for t_k in (1500.0, 2000.0, 2500.0, 3000.0):
            for fo2 in (-4.0, -2.0, 0.0, 2.0, 4.0):
                buffered_cases.append(
                    {
                        'case_id': f'buffered_{inv_label}_T{int(t_k)}_IW{fo2:+.0f}',
                        'T_K': t_k,
                        'fO2_shift_IW': fo2,
                        'cal_targets': {
                            el: m_inv[el] * float(molar_mass[el])
                            for el in (
                                'H',
                                'C',
                                'N',
                                'S',
                            )
                        },
                        'atm_targets': {
                            el: m_inv[el] * atom_mass_atm[el] for el in ('H', 'C', 'N', 'S')
                        },
                    }
                )
    autho_cases: list[dict[str, Any]] = []
    for inv_label in ('low', 'default', 'high'):
        m_inv = moles_inventories[inv_label]
        for t_k in (1500.0, 2000.0, 2500.0, 3000.0):
            autho_cases.append(
                {
                    'case_id': f'authO_{inv_label}_T{int(t_k)}',
                    'T_K': t_k,
                    'fO2_shift_IW': 2.0,
                    'cal_targets': {
                        el: m_inv[el] * float(molar_mass[el])
                        for el in ('H', 'C', 'N', 'S', 'O')
                    },
                    'atm_targets': {
                        el: m_inv[el] * atom_mass_atm[el] for el in ('H', 'C', 'N', 'S', 'O')
                    },
                }
            )

    species_names = ('H2O', 'H2', 'O2', 'CO2', 'CO', 'CH4', 'N2', 'H3N', 'S2', 'O2S', 'H2S')
    gas_species = tuple(atmodeller.ChemicalSpecies.create_gas(sp) for sp in species_names)
    sp_map = {sp.name: sp for sp in gas_species}

    # Verify NASA_GLENN_LOG10_K_REF against atmodeller's live standard_gibbs_over_RT.
    ln10 = math.log(10.0)
    for t_k, ref_dict in NASA_GLENN_LOG10_K_REF.items():
        g = {name: float(sp.standard_gibbs_over_RT(t_k, 1.0)) for name, sp in sp_map.items()}
        assert -(g['H2_g'] + 0.5 * g['O2_g'] - g['H2O_g']) / ln10 == pytest.approx(
            ref_dict['janaf_H2'], rel=0.0, abs=1.0e-6
        )
        assert -(g['CO_g'] + 0.5 * g['O2_g'] - g['CO2_g']) / ln10 == pytest.approx(
            ref_dict['janaf_CO'], rel=0.0, abs=1.0e-6
        )
        ch4_g_combo = -(g['CH4_g'] + g['O2_g'] - g['CO2_g'] - 2.0 * g['H2_g']) / ln10
        assert ch4_g_combo == pytest.approx(ref_dict['schaefer_CH4'], rel=0.0, abs=1.0e-6)
        assert -(2.0 * g['O2S_g'] - g['S2_g'] - 2.0 * g['O2_g']) / ln10 == pytest.approx(
            ref_dict['janaf_SO2'], rel=0.0, abs=1.0e-6
        )
        assert -(2.0 * g['H3N_g'] - g['N2_g'] - 3.0 * g['H2_g']) / ln10 == pytest.approx(
            ref_dict['janaf_NH3'], rel=0.0, abs=1.0e-6
        )
        assert -(2.0 * g['H2S_g'] - g['S2_g'] - 2.0 * g['H2_g']) / ln10 == pytest.approx(
            ref_dict['janaf_H2S'], rel=0.0, abs=1.0e-6
        )

    fo2_fischer = OxygenFugacity('fischer')

    # CALLIOPE takes g = G M / R^2 as a float, not the solved atmodeller g (last bits can
    # differ; g 3 ulp lower takes a CALLIOPE authoritative-O O residual to 3.6e-9).
    g_surf = gravitational_constant * m_earth / r_earth**2
    planet = {
        'planet_mass': m_earth,
        'core_mass_fraction': cmf,
        'mantle_melt_fraction': 0.0,
        'surface_radius': r_earth,
    }
    f_o2_arr = np.array(
        [float(10.0 ** fo2_fischer(c['T_K'], c['fO2_shift_IW'])) for c in buffered_cases]
    )
    dict_buf = _solve_atmodeller(
        gas_species,
        buffered_cases,
        ('H', 'C', 'N', 'S'),
        planet,
        'buffered',
        {'O2_g': atmodeller.FixedActivityConstraint(f_o2_arr)},
    )
    dict_auth = _solve_atmodeller(
        gas_species, autho_cases, ('H', 'C', 'N', 'S', 'O'), planet, 'authO'
    )
    for d, cases in ((dict_buf, buffered_cases), (dict_auth, autho_cases)):
        g_atm = np.asarray(d['state']['surface_gravity'])
        assert g_atm.shape == (len(cases),)
        assert np.allclose(g_atm, g_surf, rtol=1.0e-12, atol=0.0)
    pp_buf = dict_buf['gas']['species']['partial_pressure']
    ptot_buf = np.ravel(dict_buf['gas']['phase']['pressure'])
    pp_auth = dict_auth['gas']['species']['partial_pressure']
    moles_auth = dict_auth['gas']['species']['number_moles']
    ptot_auth = np.ravel(dict_auth['gas']['phase']['pressure'])

    checked: list[tuple[float, float, float]] = []

    def check(actual, expected, margin, label):
        checked.append((actual, expected, margin))
        _assert_near_dex(actual, expected, margin, label)

    sulfur_report_rows: list[str] = []
    expected_sulfur: dict[str, tuple[float, float, float]] = {}

    for idx, case in enumerate(buffered_cases):
        cid = case['case_id']
        ddict = _build_gas_only_ddict(
            m_mantle=m_mantle,
            g_surf=g_surf,
            r_int=r_earth,
            t_magma=case['T_K'],
            fo2_shift=case['fO2_shift_IW'],
        )
        cal_out = _solve_calliope_gas_only(case['cal_targets'], ddict, autho=False)

        d_h2s_case = _guarded_log10_ratio(
            float(cal_out['H2S_bar']), _leaf(pp_buf, 'H2S_g', idx)
        )
        d_s2_case = _guarded_log10_ratio(float(cal_out['S2_bar']), _leaf(pp_buf, 'S2_g', idx))
        d_so2_case = _guarded_log10_ratio(
            float(cal_out['SO2_bar']), _leaf(pp_buf, 'O2S_g', idx)
        )
        expected_sulfur[cid] = (d_h2s_case, d_s2_case, d_so2_case)
        sulfur_report_rows.append(
            f'{cid}: d_H2S={d_h2s_case:+.4f}, d_S2={d_s2_case:+.4f}, d_SO2={d_so2_case:+.4f}'
        )
        with report_path.open('a', encoding='utf-8') as f:
            f.write(f'{cid}\t{d_h2s_case:+.6f}\t{d_s2_case:+.6f}\t{d_so2_case:+.6f}\n')

        # Rebuild gas element totals from solved partial pressures and check against target.
        rec_masses = _reconstruct_gas_element_masses(
            cal_out, r_int=r_earth, g_surf=g_surf, elements=('H', 'C', 'N', 'S')
        )
        hcns_max = max(float(case['cal_targets'][k]) for k in ('H', 'C', 'N', 'S'))
        cal_tol = hcns_max * 1.0e-5 + 1.0e10 + float(TRUNC_MASS)
        for el in ('H', 'C', 'N', 'S'):
            assert abs(rec_masses[el] - float(case['cal_targets'][el])) <= cal_tol, (
                f'{cid} reconstructed {el} mass mismatch'
            )

        exp_case = BUFFERED_EXPECTED_DEX[cid]
        d_psurf = _guarded_log10_ratio(float(cal_out['P_surf']), float(ptot_buf[idx]))
        check(
            d_psurf,
            exp_case['P_surf'],
            GRID_OFFSET_MARGIN_DEX,
            f'{cid} P_surf',
        )
        for sp_cal, sp_atm in (
            ('H2O', 'H2O_g'),
            ('N2', 'N2_g'),
            ('H2', 'H2_g'),
            ('NH3', 'H3N_g'),
            ('CH4', 'CH4_g'),
            ('CO2', 'CO2_g'),
            ('CO', 'CO_g'),
            ('SO2', 'O2S_g'),
            ('H2S', 'H2S_g'),
            ('S2', 'S2_g'),
        ):
            d_sp = _guarded_log10_ratio(
                float(cal_out[f'{sp_cal}_bar']), _leaf(pp_buf, sp_atm, idx)
            )
            check(
                d_sp,
                exp_case[sp_cal],
                GRID_OFFSET_MARGIN_DEX,
                f'{cid} {sp_cal}',
            )

        q_so2_cal = float(cal_out['SO2_bar']) / (
            (float(cal_out['S2_bar']) ** 0.5) * float(cal_out['O2_bar'])
        )
        q_so2_atm = _leaf(pp_buf, 'O2S_g', idx) / (
            (_leaf(pp_buf, 'S2_g', idx) ** 0.5) * _leaf(pp_buf, 'O2_g', idx)
        )
        check(
            math.log10(q_so2_cal / q_so2_atm),
            K_OFFSET_EXPECTED_DEX[case['T_K']]['SO2'],
            K_OFFSET_MARGIN_DEX,
            f'{cid} Q_SO2',
        )

    for idx, case in enumerate(autho_cases):
        cid = case['case_id']
        ddict = _build_gas_only_ddict(
            m_mantle=m_mantle,
            g_surf=g_surf,
            r_int=r_earth,
            t_magma=case['T_K'],
            fo2_shift=case['fO2_shift_IW'],
        )
        cal_out = _solve_calliope_gas_only(
            case['cal_targets'],
            ddict,
            autho=True,
        )

        d_h2s_case = _guarded_log10_ratio(
            float(cal_out['H2S_bar']), _leaf(pp_auth, 'H2S_g', idx)
        )
        d_s2_case = _guarded_log10_ratio(float(cal_out['S2_bar']), _leaf(pp_auth, 'S2_g', idx))
        d_so2_case = _guarded_log10_ratio(
            float(cal_out['SO2_bar']), _leaf(pp_auth, 'O2S_g', idx)
        )
        expected_sulfur[cid] = (d_h2s_case, d_s2_case, d_so2_case)
        sulfur_report_rows.append(
            f'{cid}: d_H2S={d_h2s_case:+.4f}, d_S2={d_s2_case:+.4f}, d_SO2={d_so2_case:+.4f}'
        )
        with report_path.open('a', encoding='utf-8') as f:
            f.write(f'{cid}\t{d_h2s_case:+.6f}\t{d_s2_case:+.6f}\t{d_so2_case:+.6f}\n')

        rec_masses = _reconstruct_gas_element_masses(
            cal_out, r_int=r_earth, g_surf=g_surf, elements=('H', 'C', 'N', 'S', 'O')
        )
        for el in ('H', 'C', 'N', 'S', 'O'):
            cal_el_tol = max(float(case['cal_targets'][el]) * 1.0e-5, float(TRUNC_MASS))
            assert abs(rec_masses[el] - float(case['cal_targets'][el])) <= cal_el_tol, (
                f'{cid} reconstructed {el} mass mismatch'
            )

        # Measured relative O residuals (12 authO cases): CALLIOPE <= 5.6e-10 (authO_low_T1500),
        # atmodeller <= 5.1e-15. The 1e-9 bound holds for this bit pattern of g; a g 3 ulp lower
        # gives 3.6e-9 for CALLIOPE.
        cal_o_tgt = float(case['cal_targets']['O'])
        cal_o_rel = abs(rec_masses['O'] - cal_o_tgt) / cal_o_tgt
        assert cal_o_rel <= 1.0e-9, (
            f'{cid} CALLIOPE relative O residual {cal_o_rel:.4e} > 1.0e-9'
        )

        stoich_o = {'H2O_g': 1, 'O2_g': 2, 'CO2_g': 2, 'CO_g': 1, 'O2S_g': 2}
        atm_o_tgt = float(case['atm_targets']['O'])
        atm_o_rec = sum(
            _leaf(moles_auth, sp_g, idx) * stoich_o[sp_g] * float(atom_mass_atm['O'])
            for sp_g in stoich_o
        )
        atm_o_rel = abs(atm_o_rec - atm_o_tgt) / atm_o_tgt
        assert atm_o_rel <= 1.0e-9, (
            f'{cid} atmodeller relative O residual {atm_o_rel:.4e} > 1.0e-9'
        )

        exp_case = AUTHO_EXPECTED_DEX[cid]
        check(
            _guarded_log10_ratio(float(cal_out['P_surf']), float(ptot_auth[idx])),
            exp_case['P_surf'],
            AUTHO_MAJOR_MARGIN_DEX,
            f'{cid} P_surf',
        )
        for sp_cal, sp_atm in (
            ('H2O', 'H2O_g'),
            ('CO2', 'CO2_g'),
            ('N2', 'N2_g'),
            ('SO2', 'O2S_g'),
            ('O2', 'O2_g'),
            ('H2', 'H2_g'),
            ('CO', 'CO_g'),
            ('CH4', 'CH4_g'),
            ('NH3', 'H3N_g'),
            ('H2S', 'H2S_g'),
            ('S2', 'S2_g'),
        ):
            d_sp = _guarded_log10_ratio(
                float(cal_out[f'{sp_cal}_bar']), _leaf(pp_auth, sp_atm, idx)
            )
            margin = (
                AUTHO_MAJOR_MARGIN_DEX
                if sp_cal in ('H2O', 'CO2', 'N2', 'SO2', 'S2')
                else GRID_OFFSET_MARGIN_DEX
            )
            check(
                d_sp,
                exp_case[sp_cal],
                margin,
                f'{cid} {sp_cal}',
            )

        q_so2_cal = float(cal_out['SO2_bar']) / (
            (float(cal_out['S2_bar']) ** 0.5) * float(cal_out['O2_bar'])
        )
        q_so2_atm = _leaf(pp_auth, 'O2S_g', idx) / (
            (_leaf(pp_auth, 'S2_g', idx) ** 0.5) * _leaf(pp_auth, 'O2_g', idx)
        )
        check(
            math.log10(q_so2_cal / q_so2_atm),
            K_OFFSET_EXPECTED_DEX[case['T_K']]['SO2'],
            K_OFFSET_MARGIN_DEX,
            f'{cid} Q_SO2',
        )

    record_property('sulfur_72_case_report_dex', '\n'.join(sulfur_report_rows))
    print('72-case sulfur species log10(CALLIOPE/atmodeller) report [dex]:')
    for row in sulfur_report_rows:
        print(f'  {row}')
    assert report_path.is_file()
    report_lines = [
        line.strip()
        for line in report_path.read_text(encoding='utf-8').splitlines()
        if line.strip()
    ]
    n_rows = len(report_lines)
    assert n_rows == 73, f'Expected 1 header + 72 data rows, got {n_rows}'
    expected_header = 'case_id\td_H2S_dex\td_S2_dex\td_SO2_dex'
    assert report_lines[0] == expected_header, (
        f'Header mismatch: got {report_lines[0]!r}, expected {expected_header!r}'
    )
    expected_case_ids = [c['case_id'] for c in buffered_cases] + [
        c['case_id'] for c in autho_cases
    ]
    assert len(set(expected_case_ids)) == 72
    row_case_ids = [line.split('\t')[0] for line in report_lines[1:]]
    assert set(row_case_ids) == set(expected_case_ids), 'Report case ID set mismatch'
    assert len(row_case_ids) == 72, f'Expected 72 rows, got {len(row_case_ids)}'
    s_targets_by_id = {
        c['case_id']: float(c['cal_targets']['S']) for c in buffered_cases + autho_cases
    }
    nan_pair_skips = 0
    for line in report_lines[1:]:
        parts = line.split('\t')
        cid = parts[0]
        vals = tuple(float(x) for x in parts[1:])
        exp_vals = expected_sulfur[cid]
        case_nan_skips = 0
        for v_read, v_exp, sp in zip(vals, exp_vals, ('H2S', 'S2', 'SO2'), strict=True):
            if math.isnan(v_read) and math.isnan(v_exp):
                case_nan_skips += 1
                nan_pair_skips += 1
                continue
            assert abs(v_read - v_exp) <= 1.0e-6, (
                f'{cid} {sp} read-back offset {v_read} != {v_exp}'
            )
        if s_targets_by_id[cid] > 0.0:
            assert case_nan_skips == 0, (
                f'{cid}: expected 0 NaN-pair skips for S target > 0, got {case_nan_skips}'
            )
    # Every grid case has an S target > 0, so the report has zero NaN-pair skips.
    assert nan_pair_skips == 0, f'Expected 0 total NaN-pair skips, got {nan_pair_skips}'

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.4, 3.4))
        for margin, marker in (
            (GRID_OFFSET_MARGIN_DEX, 'o'),
            (AUTHO_MAJOR_MARGIN_DEX, 's'),
            (K_OFFSET_MARGIN_DEX, '^'),
        ):
            rows = [(e, a) for a, e, m in checked if m == margin]
            ax.plot(
                [e for e, _ in rows],
                [a for _, a in rows],
                marker,
                ms=2,
                mfc='none',
                rasterized=True,
                label=f'bound {margin} dex',
            )
        lo = min(min(a, e) for a, e, _ in checked)
        hi = max(max(a, e) for a, e, _ in checked)
        ax.plot([lo, hi], [lo, hi], color='0.5', ls=':', label='1:1')
        ax.set(xlabel='stored offset [dex]', ylabel='measured offset [dex]')
        ax.legend(fontsize='small', loc='upper left', bbox_to_anchor=(1.02, 1.0))
        fig.tight_layout()
        return fig

    validation_plot(figure, 'solve_gas_only_grid')
