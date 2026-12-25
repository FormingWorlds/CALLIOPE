from __future__ import annotations

import logging
import math
import numbers
import warnings

import numpy as np
import scipy.optimize as opt

from . import paper_laws, real_gas
from .chemistry import ModifiedKeq
from .constants import (
    element_list_chnos,
    molar_mass,
    molar_mass_rock,
    noble_gases,
    ocean_moles,
    volatile_species,
)
from .h2_melt import h2_ppmw, is_miscible
from .metal import (
    _OXIDES,
    KLB1,
    _mass,
    _metal_moles,
    cation_fraction,
    check_partition_table,
    exchange_metal,
    load_partition_table,
    mass_D,
    metal_masses,
    out_of_range,
)
from .oxygen_fugacity import DEFAULT_FO2_MODEL, FO2_MODELS, OxygenFugacity
from .solubility import (
    H2_LAWS,
    SolubilityCH4,
    SolubilityCO,
    SolubilityCO2,
    SolubilityH2,
    SolubilityH2O,
    SolubilityN2,
    SolubilityNobleGas,
    SolubilityS2,
)

log = logging.getLogger('fwl.' + __name__)

# One Henry's-law solubility model per noble gas, built once at import. The
# models are stateless (a single stored constant), so reuse is safe. Each
# model caches its constant from JAMBON86_STP_HENRY and molar_mass at
# construction, so a test that monkeypatches those dicts at runtime must
# rebuild this mapping for the change to take effect.
_NOBLE_SOLUBILITY = {gas: SolubilityNobleGas(gas) for gas in noble_gases}
_H2_SOLUBILITY = {law: SolubilityH2(law) for law in H2_LAWS}


def _h2_solubility(ddict):
    """The H2 law that ``solubility_H2`` names, 'none' without the key; else ValueError."""
    law = ddict.get('solubility_H2', 'none')
    known = isinstance(law, str) and law in _H2_SOLUBILITY
    return _H2_SOLUBILITY[law] if known else SolubilityH2(law)  # the class names the options


def _with_h2_law(ddict):
    """``ddict`` of one solve, after the check of ``solubility_H2``.

    With a law the planet properties must be finite real numbers and become float64, because a
    float32 breaks the 1e-9 balance of ``_check_h2_in_melt``. Without a law ``ddict`` returns
    as it is.
    """
    if _h2_solubility(ddict) is _H2_SOLUBILITY['none']:
        return ddict
    keys = ('M_mantle', 'Phi_global', 'T_magma', 'gravity', 'radius')
    return ddict | {k: _as_float(ddict[k], k) for k in keys}


GAS_MODELS = ('ideal', 'real')


def _is_real(ddict):
    """Whether ``gas_model`` is 'real'; it is 'ideal' without the key, else ValueError."""
    model = ddict.get('gas_model', 'ideal')
    if not (isinstance(model, str) and model in GAS_MODELS):
        raise ValueError(f'gas_model must be one of {GAS_MODELS}, got {model!r}.')
    return model == 'real'


SOLUBILITY_LAWS = ('partial_pressure', 'linear', 'paper')


def _solubility_laws(ddict):
    """The laws that ``solubility_laws`` names, 'partial_pressure' without the key.

    Raises
    ------
    ValueError
        The name is not one of ``SOLUBILITY_LAWS``, it is 'paper' with an ideal gas, or
        ``solubility_H2O`` is unknown or given without 'paper'.
    """
    laws = ddict.get('solubility_laws', 'partial_pressure')
    if not (isinstance(laws, str) and laws in SOLUBILITY_LAWS):
        raise ValueError(f'solubility_laws must be one of {SOLUBILITY_LAWS}, got {laws!r}.')
    if laws == 'paper' and not _is_real(ddict):
        raise ValueError("solubility_laws 'paper' takes fugacities: set gas_model 'real'.")
    if 'solubility_H2O' in ddict:
        water = ddict['solubility_H2O']
        if laws != 'paper':
            raise ValueError("solubility_H2O needs solubility_laws 'paper'.")
        if not (isinstance(water, str) and water in paper_laws.H2O_LAWS):
            raise ValueError(
                f'solubility_H2O must be one of {paper_laws.H2O_LAWS}, got {water!r}.'
            )
    return laws


def _h2o_law(ddict):
    """The law of H2O that ``solubility_H2O`` names, one of ``paper_laws.H2O_LAWS``."""
    return ddict.get('solubility_H2O', paper_laws.H2O_LAWS[0])


def _solver_unknowns(outdict, ddict):
    """Unknowns of a solved state by gas [bar]: pressures, or the fugacities of a real gas."""
    kind = '_fugacity_bar' if _is_real(ddict) else '_bar'
    return {s: outdict[s + kind] for s in ('H2O', 'CO2', 'N2', 'S2') + _active_noble(ddict)}


def _guess_as_unknowns(guess, names, p_guess, ddict):
    """Start values ``guess`` [bar] of the unknowns ``names``, as fugacities for a real gas.

    phi is that at the sum of all gas pressures in ``p_guess``, so a guess with every gas of
    the previous state gives its fugacities, and one with the primaries alone lower ones.
    """
    if guess is None or not _is_real(ddict):
        return guess
    total = sum(
        max(_as_float(p_guess.get(s, 0.0), f'p_guess[{s!r}]'), 0.0) for s in real_gas.GASES
    )
    phi = real_gas.fugacity_coefficients(ddict['T_magma'], total)
    return tuple(v * phi.get(name, 1.0) for name, v in zip(names, guess))


def _active_noble(ddict):
    """Ordered tuple of noble gases included in this solve.

    A noble gas becomes an extra primary unknown only when its inclusion
    flag is set. Ordering follows `constants.noble_gases` (by atomic number)
    so the position of each noble gas in the unknown and residual vectors is
    deterministic across calls.
    """
    return tuple(gas for gas in noble_gases if is_included(gas, ddict))


# Equilibrium-chemistry mass-balance solver. Original formulation by
# Bower et al. (2022): https://doi.org/10.3847/PSJ/ac5fb1

# Floor [kg] added to the residual tolerance so benign solutions are
# not rejected for sub-10-kg mass-balance noise.
TRUNC_MASS = 1e1

# Parts of the pressure of a solved state at which ``_starts_of_lower_states`` looks for others
LOWER_STATE_SCAN = np.geomspace(0.01, 0.97, 60)
# A state is lower than another if its total pressure is lower by more than this part
LOWER_STATE_TOL = 1.0e-4

# (element, kind) of the metal-reservoir warnings given in this process
_METAL_WARNED = set()

# Pressures [bar] and temperatures [K] of the experiments and simulations behind each H2 law
H2_RANGES = {
    'basalt_chaudhari25': {'0.5-2 GPa at 1673 K': (5.0e3, 2.0e4, 1673.0, 1673.15)},
    'basalt_gilmore26': {
        '0.5-3 GPa at 1673-1723 K': (5.0e3, 3.0e4, 1673.0, 1723.15),
        '2-10 GPa at 2500-3500 K': (2.0e4, 1.0e5, 2500.0, 3500.0),
    },
}
# (law, kind) of the H2 solubility warnings given in this process
_H2_WARNED = set()
# kinds of the real gas warnings given in this process
_GAS_WARNED = set()

# Attempts allowed after the first fallback is stored, before the best one is returned. A
# solvable trace budget (H 1e15 kg) reaches its root within 100 of them for ~85% of seeds.
FALLBACK_ATTEMPTS = 100


def _fallback_rank(resid_abs, elem_tol):
    """Rank of a state that misses closure: elements over tolerance, then worst |res| / tol."""
    ratio = np.asarray(resid_abs) / elem_tol
    return int(np.count_nonzero(ratio > 1.0)), float(np.amax(ratio))


def _as_float(v, name):
    """``v`` as a float; ValueError with ``name`` unless it is a finite real number."""
    if not _finite_number(v):
        raise ValueError(f'{name} must be a finite real number, got {v!r}.')
    return float(v)


def _checked_inputs(target_d, elements, p_guess, names, **defaults):
    """Budgets [kg] and start values of a solve as floats, checked in 1 place.

    Parameters
    ----------
    target_d : dict
        Element budgets [kg]; each of ``elements`` must be a finite real number >= 0.
    elements, names : tuple of str
        Elements of the balances, and keys of ``p_guess`` in the order of the unknowns.
    p_guess : dict or None
        Start values [bar; ``fO2_shift_IW`` in log10 units]; ``defaults`` fills absent keys.

    Returns
    -------
    tuple
        ``target_d`` with float budgets, and the start values as a tuple. The latter is None
        for a cold start: no ``p_guess``, or no budget besides O, where every primary is 0.

    Raises
    ------
    TypeError
        If ``p_guess`` is neither a dict nor None.
    ValueError
        If a budget or a start value breaks its rule, or a name is missing without a default.
    """
    budgets = {e: _as_float(target_d[e], f'target_d[{e!r}]') for e in elements}
    for e in elements:
        if target_d[e] < 0:
            raise ValueError(f'target_d[{e!r}] must be non-negative [kg], got {target_d[e]!r}.')
    guess = None
    if p_guess is not None:
        if not isinstance(p_guess, dict):
            raise TypeError(f'p_guess must be a dict or None, got {type(p_guess).__name__}.')
        p_guess = {**defaults, **p_guess}
        missing = [k for k in names if k not in p_guess]
        if missing:
            raise ValueError(
                f'p_guess is missing required keys: {missing}. Expected all of {list(names)}.'
            )
        guess = tuple(_as_float(p_guess[k], f'p_guess[{k!r}]') for k in names)
        if not any(v for e, v in budgets.items() if e != 'O'):
            guess = None
    return {**target_d, **budgets}, guess


def _checked_state(x, idx, absent, residual, closes, gases, p_max):
    """Judge a candidate root: its state with every pressure >= 0, or None if it is refused.

    The primary of an element without a budget is set to 0, its exact value. The residual must
    then close for the candidate and again once its negative pressures are set to 0, because
    the secondary gases form from a negative pH2O as well (docs/Explanations/mass_balance.md,
    sign check). No gas may lie above ``p_max``.

    Parameters
    ----------
    x : array_like
        Candidate: primary pressures [bar], and the IW offset in the authoritative-O solve.
    idx : list of int or slice
        Positions of the pressures in ``x``.
    absent : list of int
        Positions of the primaries whose element has no budget.
    residual, closes, gases : callable
        Element residuals of a state [kg]; whether these absolute residuals pass; partial
        pressures [bar] of all gases of a state.
    p_max : float
        Largest pressure [bar] of a gas.

    Returns
    -------
    tuple of numpy.ndarray or None
        State and its absolute element residuals [kg].
    """
    x = np.array(x)
    if not (np.isrealobj(x) and np.all(np.isfinite(x))):
        return None
    x[absent] = 0.0
    try:
        resid = np.abs(residual(x))
        closed = closes(resid)
        if closed and np.any(x[idx] < 0.0):
            x[idx] = np.maximum(x[idx], 0.0)
            resid = np.abs(residual(x))
            closed = closes(resid)
        if not closed:
            log.debug('Candidate %s refused: |residual| %s kg', x, resid)
            return None
        if not max(gases(x).values()) <= p_max * (1.0 + 1.0e-6):
            log.debug('Candidate %s refused: a gas above %.0e bar', x, p_max)
            return None
    except (ArithmeticError, ValueError) as exc:
        log.debug('Candidate %s refused: %s: %s', x, type(exc).__name__, exc)
        return None
    return x, resid


def _best_candidate(checked, elem_tol, *candidates):
    """The ``checked`` candidate of the lowest ``_fallback_rank``, or None if none passes."""
    passed = [c for x in candidates if x is not None and (c := checked(x)) is not None]
    return min(passed, key=lambda c: _fallback_rank(c[1], elem_tol), default=None)


def _of_lower_pressure(found, sol, gases):
    """The state ``found`` (or None) if its total pressure is below that of ``sol``, else ``sol``."""
    if found is None or not sum(gases(found[0]).values()) < sum(gases(sol).values()):
        return sol
    return found[0]


def _above_carbon_maximum(pin, fO2_shift, ddict):
    """Whether a carbon law is above its maximum at ``pin`` [bar], so a lower root can exist.

    A law that changes the C of the melt by less than 1e-9 there does not count.
    """
    held = _dissolved_mass(pin, fO2_shift, ddict, hold_carbon=True)
    return held['C'] > _dissolved_mass(pin, fO2_shift, ddict)['C'] * (1.0 + 1.0e-9)


def _starts_of_lower_states(sol, primaries, ddict, target_d):
    """Yield fugacities [bar] of gases thinner than that of ``sol`` that hold the H or C budget.

    A real gas turns CO2 into CO, and H2O into H2, when the pressure rises. CO and H2 dissolve
    less, so the melt can lose C or H, and a budget can have a state at a lower pressure. The
    scan keeps the ratios of the primaries and goes up from 1 % of their pressures. It yields
    each gas at which the H or the C comes above its budget.
    """
    temp = ddict['T_magma']
    p_d = get_partial_pressures(dict(zip(primaries, sol)), ddict)
    p, total = np.array([p_d[s] for s in primaries]), get_total_pressure(p_d)
    above = np.zeros(2, dtype=bool)
    for part in LOWER_STATE_SCAN:
        phi = real_gas.fugacity_coefficients(temp, part * total)
        x = part * p * [phi[s] for s in primaries]
        with np.errstate(all='ignore'):  # at trial fugacities far from the root
            before, above = above, np.array(func(x, ddict, target_d)[:2]) > 0.0
        if np.any(above & ~before):
            yield x


def _log_root(x, target, ddict, target_d, xtol, nsolve):
    """Root of the balances near the fugacities ``x`` [bar], or None after an arithmetic error.

    The unknowns are ln f of the primaries with a budget and the residuals ln(M / M_target),
    with ``target`` [kg] in the order of ``func``: a trace then weighs as much as the main gas.
    A primary that a repair left at 0 starts at ``P_GUESS_MIN_BAR``.
    """
    held = target > 0.0
    start = np.log(np.where(x > 0.0, x, P_GUESS_MIN_BAR)[held])
    limits, no_budget = np.finfo(float), dict.fromkeys(target_d, 0.0)

    def fugacities(ln_f):
        full = np.zeros(x.size)
        full[held] = np.exp(ln_f)
        return full

    def residual(ln_f):
        trial = fugacities(ln_f)
        if not np.isfinite(trial).all():  # ends this solve; the next start follows
            raise FloatingPointError('trial fugacity is not finite')
        mass = np.asarray(func(trial, ddict, no_budget))  # keeps a mass far below the budget
        return np.log(np.clip(mass[held] / target[held], limits.tiny, limits.max))

    options = {'xtol': xtol, 'maxfev': nsolve, 'factor': LOG_START_FACTOR}
    try:
        with np.errstate(all='ignore'):  # at trial fugacities far from the root
            return fugacities(opt.root(residual, start, options=options).x)
    except (ArithmeticError, ValueError) as exc:
        log.debug('No lower state from %s: %s: %s', x, type(exc).__name__, exc)
        return None


def _lowest_state(sol, primaries, elements, ddict, target_d, checked, gases, elem_tol, **opts):
    """The state of lowest pressure that ``_starts_of_lower_states`` leads to from ``sol`` down.

    Only for the laws 'linear' and 'paper' with a real gas. The search goes on below the lowest
    state of all starts, until there is none below it. ``checked``, ``gases`` and the
    tolerances are those of the solve; ``sol`` itself comes back if nothing is lower.
    """
    target = np.array([target_d[e] for e in elements])

    def pressure(x):
        return sum(gases(x).values())

    while True:
        starts = _starts_of_lower_states(sol, primaries, ddict, target_d)
        roots = (_log_root(x, target, ddict, target_d, **opts) for x in starts)
        found = (_best_candidate(checked, elem_tol, x) for x in roots)
        closed = [x[0] for x in found if x and np.all(x[1] <= elem_tol)]
        lowest = min(closed, key=pressure, default=sol)
        if not pressure(lowest) < (1.0 - LOWER_STATE_TOL) * pressure(sol):
            return sol
        sol = lowest


def _warn_above_co2_maximum(p_co2, ddict):
    """Log a warning if ``p_co2`` [bar] over a melt lies above the maximum of the CO2 law."""
    if _solubility_laws(ddict) != 'partial_pressure':  # these laws never fall
        return
    maximum = SolubilityCO2().pressure_of_maximum(ddict['T_magma'])
    if ddict['Phi_global'] > 0.0 and p_co2 > maximum:
        log.warning(
            'p_CO2 = %.0f bar is above %.0f bar, where the CO2 solubility law has its maximum '
            'at %.0f K: the melt holds less CO2 at a higher pressure there, so the split of C '
            'between gas and melt is uncertain and a second root can exist',
            p_co2,
            maximum,
            ddict['T_magma'],
        )


def _polish_fallback(state, resid, ddict, target_d, elem_tol, checked, xtol, nsolve):
    """Re-solve the positive primaries of a fallback state with its zero ones held at 0.

    A clipped root misses what its phantom species carried (the S of the H2S formed by a
    negative pH2O). The polished state is kept only if ``checked`` accepts it and it ranks
    better; otherwise the fallback is returned as it is.
    """
    free = np.flatnonzero(state > 0.0)
    if free.size in (0, state.size):
        return state, resid

    def _free_resid(y):
        x = state.copy()
        x[free] = y
        return np.asarray(func(x, ddict, target_d))[free]

    # opt.root (MINPACK hybrd, as fsolve) keeps this solve out of the restart loop's count.
    result = opt.root(
        _free_resid, state[free], method='hybr', options={'xtol': xtol, 'maxfev': nsolve}
    )
    polished = state.astype(result.x.dtype)  # a complex value reaches the check below
    polished[free] = result.x
    better = _best_candidate(checked, elem_tol, polished)
    if better and _fallback_rank(better[1], elem_tol) < _fallback_rank(resid, elem_tol):
        return better
    return state, resid


# Solver bounds, in one place so the cold-start guess range, the trust-constr
# box, and the fO2-hint validation cannot drift apart.
#
# Pressure cold-start draw is log-uniform over [P_GUESS_MIN_BAR, P_GUESS_MAX_BAR].
# The trust-constr box and the acceptance gate allow pressures up to
# P_CEILING_BAR, which is well above any realistic magma-ocean surface pressure;
# the wider box lets the solver explore from a poor cold start without escaping
# to non-physical territory. Sub-Neptune surface pressures can exceed the
# default guess maximum, so the guess helpers accept an optional ``p_guess_max``
# to widen the cold-start range without touching the box.
P_GUESS_MIN_BAR = 1.0e-12
P_GUESS_MAX_BAR = 1.0e5
P_CEILING_BAR = 1.0e7

# fO2-shift cold-start redraw range (log10 IW offset) and the hard solver box.
# The redraw range spans reducing-mantle to highly-oxidized; the wider hard box
# gives trust-constr room on poor cold starts.
FO2_GUESS_MIN = -6.0
FO2_GUESS_MAX = 8.0
FO2_HARD_MIN = -12.0
FO2_HARD_MAX = 12.0


def _fO2_shift_ceiling(ddict):
    """Largest accepted IW offset [log10 units] at the temperature of the solve.

    The offset at which the O2 pressure is ``P_CEILING_BAR``. The IW buffer falls by 25 dex
    from 2000 to 700 K, so an atmosphere of free O2 lies far above IW+12 once it cools:
    100 bar of O2 is IW+15 at 1400 K and IW+35 at 700 K. For a real gas it is the offset of
    pure O2 at ``real_gas.P_LIMIT``.
    """
    log10_iw = OxygenFugacity(_fO2_model(ddict))(ddict['T_magma'], 0.0)
    f_max = P_CEILING_BAR
    if _is_real(ddict):
        phi = real_gas.fugacity_coefficients(ddict['T_magma'], real_gas.P_LIMIT)
        f_max = real_gas.P_LIMIT * phi['O2']
    return float(np.log10(f_max) - log10_iw)


# Surface pressure below which volatile mixing ratios are reported as zero,
# rather than dividing P_surf into a denormal and amplifying floating-point
# noise into spurious mixing ratios.
P_SURF_FLOOR_BAR = 1.0e-30


def is_included(gas, ddict):
    # Noble gases are opt-in: a caller that predates them never writes a
    # `He_included` / ... flag, so a missing flag defaults to excluded.
    # CHNOS species keep the strict lookup: a missing reaction-network
    # inclusion flag is a malformed ddict and must fail loudly rather than
    # silently drop the species from the solve.
    if gas in noble_gases:
        return bool(ddict.get(gas + '_included', 0) > 0)
    return bool(ddict[gas + '_included'] > 0)


def _fO2_model(ddict):
    """IW buffer name for a solve: ``ddict['fO2_model']``, else the default."""
    return ddict.get('fO2_model', DEFAULT_FO2_MODEL)


def _with_fO2_model(ddict, fO2_model):
    """Copy of ``ddict`` carrying the IW buffer of one solve as ``'fO2_model'``.

    Every place that turns ``fO2_shift`` into an absolute fO2 (the O2
    partial pressure, the modified equilibrium constants, the S2
    solubility) reads the buffer from this key, so one solve uses one
    buffer. The Dasgupta N2 solubility takes ``fO2_shift`` itself as its
    Delta-IW, with no conversion between buffers. ``fO2_model=None`` keeps
    the buffer already in ``ddict``, or the default. A ``fO2_model`` that
    contradicts ``ddict['fO2_model']`` raises ``ValueError`` rather than
    picking one silently, as does an unknown buffer name. The caller's
    ``ddict`` is not modified.
    """
    in_ddict = ddict.get('fO2_model')
    if fO2_model is None:
        fO2_model = DEFAULT_FO2_MODEL if in_ddict is None else in_ddict
    elif in_ddict is not None and in_ddict != fO2_model:
        raise ValueError(
            f'fO2_model={fO2_model!r} contradicts ddict["fO2_model"]={in_ddict!r}; '
            'set the IW buffer in one place.'
        )
    if fO2_model not in FO2_MODELS:
        raise ValueError(
            f'Unknown IW buffer fO2_model={fO2_model!r}; expected one of {FO2_MODELS}.'
        )
    return {**ddict, 'fO2_model': fO2_model}


def _get_partial_pressures(pin, fO2_shift, ddict):
    """Partial pressures [bar] of all 11 species from the 4 primaries.

    Internal helper that takes ``fO2_shift`` as an explicit argument
    instead of reading ``ddict['fO2_shift_IW']``. The user-facing
    ``get_partial_pressures`` is a thin wrapper that reads fO2_shift
    from ddict. Both share the same physics; the explicit form supports
    the authoritative-O solver where fO2_shift is an unknown rather
    than a config input.

    With ``gas_model = 'real'``, ``pin`` holds fugacities [bar]: the gas reactions relate
    fugacities, and ``real_gas.partial_pressures`` turns them into partial pressures.
    """
    gas = _gas_reactions(pin, fO2_shift, ddict)
    return real_gas.partial_pressures(gas, ddict['T_magma']) if _is_real(ddict) else gas


def _gas_reactions(pin, fO2_shift, ddict):
    """Fugacities [bar] of all species from the primaries; in an ideal gas the pressures.

    `pin` provides H2O, CO2, N2, S2; the other 7 species are derived
    via equilibrium constants and the fO2 buffer ``ddict['fO2_model']``
    (default ``DEFAULT_FO2_MODEL``).
    """

    p_d = {s: 0.0 for s in volatile_species}
    buffer = _fO2_model(ddict)
    real = _is_real(ddict)

    def root(constant, first, second, power):
        """``(constant * first * second**power) ** 0.5`` [bar], the root of a doubled reaction.

        For a real gas the roots come first: the square of a trial fugacity can overflow.
        """
        if real:
            return (constant * first) ** 0.5 * max(second, 0.0) ** (0.5 * power)
        return (constant * first * second**power) ** 0.5

    p_d['H2O'] = pin['H2O']

    if is_included('H2', ddict):
        gamma = ModifiedKeq('janaf_H2', buffer)
        gamma = gamma(ddict['T_magma'], fO2_shift)
        p_d['H2'] = gamma * pin['H2O']

    p_d['CO2'] = pin['CO2']

    if is_included('CO', ddict):
        gamma = ModifiedKeq('janaf_CO', buffer)
        gamma = gamma(ddict['T_magma'], fO2_shift)
        p_d['CO'] = gamma * pin['CO2']

    if is_included('H2', ddict) and is_included('CH4', ddict):
        gamma = ModifiedKeq('schaefer_CH4', buffer)
        gamma = gamma(ddict['T_magma'], fO2_shift)
        p_d['CH4'] = gamma * pin['CO2'] * p_d['H2'] ** 2.0

    p_d['N2'] = pin['N2']

    if is_included('NH3', ddict):
        gamma = ModifiedKeq('janaf_NH3', buffer)
        gamma = gamma(ddict['T_magma'], fO2_shift)
        p_d['NH3'] = root(gamma, pin['N2'], p_d['H2'], 3)

    # O2 is set unconditionally from the fO2 buffer regardless of the
    # `O2_included` flag, because every sulfur and carbon equilibrium
    # below reads p_O2 (SO2 reaction, CO2-CO couple, CH4 couple).
    p_d['O2'] = 10.0 ** OxygenFugacity(buffer)(ddict['T_magma'], fO2_shift)

    p_d['S2'] = pin['S2']

    if is_included('SO2', ddict):
        gamma = ModifiedKeq('janaf_SO2', buffer)
        gamma = gamma(ddict['T_magma'], fO2_shift)
        p_d['SO2'] = root(gamma, pin['S2'], p_d['O2'], 2)

    if is_included('H2S', ddict) and is_included('H2', ddict):
        gamma = ModifiedKeq('janaf_H2S', buffer)
        gamma = gamma(ddict['T_magma'], fO2_shift)
        p_d['H2S'] = root(gamma, pin['S2'], p_d['H2'], 2)

    # Noble gases are monatomic and inert: there is no equilibrium to
    # evaluate, so each partial pressure passes straight through from the
    # primary vector. An excluded noble gas keeps its zero initialisation and
    # therefore contributes nothing to the total pressure or the mean molar
    # mass, leaving the CHNOS solve bit-identical.
    for gas in noble_gases:
        if is_included(gas, ddict):
            p_d[gas] = pin.get(gas, 0.0)

    # Clip each pressure of a poor guess to a finite, real value >= 0 for the mass tallies.
    # max(0.0, v) alone keeps inf and raises on a complex value (sqrt of a negative guess).
    for k in p_d.keys():
        v = p_d[k]
        if isinstance(v, complex) or not np.isfinite(v):
            p_d[k] = 0.0
        else:
            p_d[k] = max(0.0, float(v))

    return p_d


def get_partial_pressures(pin, ddict):
    """Partial pressures [bar] of all 11 species from the 4 primaries.

    ``pin`` holds partial pressures [bar], or fugacities [bar] with ``gas_model`` 'real'; so
    does the ``pin`` of ``atmosphere_mass`` and ``dissolved_mass``.

    Thin wrapper around ``_get_partial_pressures`` that reads fO2_shift
    from ``ddict['fO2_shift_IW']``. Preserved bit-for-bit identical to
    the pre-refactor function for all callers.
    """
    return _get_partial_pressures(pin, ddict['fO2_shift_IW'], ddict)


def get_total_pressure(p_d):
    """Sum partial pressures to get total pressure"""
    return sum(p_d.values())


def atmosphere_mean_molar_mass(p_d):
    """Mean molar mass of the atmosphere [g/mol].

    When ``ptot`` collapses to ~0 (every partial pressure clipped to zero
    by the NaN-aware guard in ``_get_partial_pressures``), the division
    would raise ZeroDivisionError. Return a sentinel value of 1.0 g/mol;
    downstream callers in ``_atmosphere_mass`` multiply by ``p_d[k]=0``
    so all element masses come out zero, which propagates a clean
    "atmosphere is empty here" signal to the mass-balance residual.
    """

    ptot = get_total_pressure(p_d)

    if ptot < 1e-30:
        return 1.0

    mu_atm = 0
    for key, value in p_d.items():
        mu_atm += molar_mass[key] * value
    mu_atm /= ptot

    return mu_atm


def _atmosphere_mass(pin, fO2_shift, ddict):
    """Atmospheric mass of volatiles and totals for H, C, N, O, S.

    Internal helper that takes ``fO2_shift`` as an explicit argument.
    The user-facing ``atmosphere_mass`` is a thin wrapper that reads
    fO2_shift from ddict. ``pin`` holds partial pressures [bar], or fugacities [bar] with
    ``gas_model`` 'real'.

    CALLIOPE stores pressures in bar throughout; the only conversion
    to SI Pa happens here (factor 1e5) when computing column mass
    `kg = p_Pa * 4 pi R^2 / g`.
    """

    p_d = _get_partial_pressures(pin, fO2_shift, ddict)
    mu_atm = atmosphere_mean_molar_mass(p_d)

    mass_atm_d = {}
    for key, value in p_d.items():
        mass_atm_d[key] = value * 1.0e5 / ddict['gravity']
        mass_atm_d[key] *= 4.0 * np.pi * ddict['radius'] ** 2.0
        mass_atm_d[key] *= molar_mass[key] / mu_atm

    # Per-element kg accumulators are built in mol-of-element first
    # (atom counts: H2O=2H, CH4=4H, H2S=2H, NH3=3H+1N, SO2=2O+1S, ...)
    # then multiplied by the element molar mass at the end.
    mass_atm_d['H'] = 2 * mass_atm_d['H2O'] / molar_mass['H2O']
    if is_included('H2', ddict):
        mass_atm_d['H'] += 2 * mass_atm_d['H2'] / molar_mass['H2']
    if is_included('CH4', ddict):
        mass_atm_d['H'] += 4 * mass_atm_d['CH4'] / molar_mass['CH4']
    if is_included('H2S', ddict):
        mass_atm_d['H'] += 2 * mass_atm_d['H2S'] / molar_mass['H2S']
    if is_included('NH3', ddict):
        mass_atm_d['H'] += 3 * mass_atm_d['NH3'] / molar_mass['NH3']
    mass_atm_d['H'] *= molar_mass['H']

    mass_atm_d['C'] = mass_atm_d['CO2'] / molar_mass['CO2']
    if is_included('CO', ddict):
        mass_atm_d['C'] += mass_atm_d['CO'] / molar_mass['CO']
    if is_included('CH4', ddict):
        mass_atm_d['C'] += mass_atm_d['CH4'] / molar_mass['CH4']
    mass_atm_d['C'] *= molar_mass['C']

    mass_atm_d['N'] = 2 * mass_atm_d['N2'] / molar_mass['N2']
    if is_included('NH3', ddict):
        mass_atm_d['N'] += mass_atm_d['NH3'] / molar_mass['NH3']
    mass_atm_d['N'] *= molar_mass['N']

    mass_atm_d['O'] = mass_atm_d['H2O'] / molar_mass['H2O']
    mass_atm_d['O'] += 2 * mass_atm_d['O2'] / molar_mass['O2']
    # CO2 is one of the four primary species in `pin`; mass_atm_d['CO2']
    # is populated unconditionally and contributes to the C tally
    # without gating. The O contribution must match for element
    # bookkeeping to be symmetric.
    mass_atm_d['O'] += mass_atm_d['CO2'] / molar_mass['CO2'] * 2.0
    if is_included('CO', ddict):
        mass_atm_d['O'] += mass_atm_d['CO'] / molar_mass['CO']
    if is_included('SO2', ddict):
        mass_atm_d['O'] += mass_atm_d['SO2'] / molar_mass['SO2'] * 2.0
    mass_atm_d['O'] *= molar_mass['O']

    mass_atm_d['S'] = 2 * mass_atm_d['S2'] / molar_mass['S2']
    if is_included('SO2', ddict):
        mass_atm_d['S'] += mass_atm_d['SO2'] / molar_mass['SO2']
    if is_included('H2S', ddict):
        mass_atm_d['S'] += mass_atm_d['H2S'] / molar_mass['H2S']
    mass_atm_d['S'] *= molar_mass['S']

    for e in element_list_chnos:
        mass_atm_d[e] = max(0.0, mass_atm_d[e])

    return mass_atm_d


def atmosphere_mass(pin, ddict):
    """Atmospheric mass of volatiles and totals for H, C, N, O, S.

    Thin wrapper around ``_atmosphere_mass`` that reads fO2_shift from
    ``ddict['fO2_shift_IW']``. Preserved bit-for-bit identical to the
    pre-refactor function for all callers.
    """
    return _atmosphere_mass(pin, ddict['fO2_shift_IW'], ddict)


def _carbon_of_partial_pressures(p_d, ptot, ddict, hold_carbon):
    """Contents of CO2, CO and CH4 [ppmw] from the partial pressures and ``ptot`` [bar].

    The laws fall above a pressure (``pressure_of_maximum``). With ``hold_carbon`` each stays
    at its maximum there: it is evaluated at the pressures scaled down to that pressure, so
    the carbon in the melt rises with that of the gas everywhere.
    """

    def scale(p, maximum):
        return maximum / p if hold_carbon and p > maximum else 1.0

    sol_CO2 = SolubilityCO2()
    f = scale(p_d['CO2'], sol_CO2.pressure_of_maximum(ddict['T_magma']))
    ppmw = {'CO2': sol_CO2(p_d['CO2'] * f, ddict['T_magma'])}

    for gas, law in {'CO': SolubilityCO(), 'CH4': SolubilityCH4()}.items():
        f = scale(ptot, law.pressure_of_maximum())
        ppmw[gas] = law(p_d[gas] * f, ptot * f) if is_included(gas, ddict) else 0.0
    return ppmw


def _ppmw_of_partial_pressures(p_d, ptot, fO2_shift, ddict, hold_carbon):
    """Contents of the melt [ppmw] with 'partial_pressure' or 'linear', which differ in carbon."""
    ppmw = {'H2O': SolubilityH2O()(p_d['H2O'])}
    if _solubility_laws(ddict) == 'linear':
        for gas in paper_laws.CARBON:
            ppmw[gas] = paper_laws.AT_1_BAR[gas] * p_d[gas] ** paper_laws.POWER[gas]
    else:
        ppmw |= _carbon_of_partial_pressures(p_d, ptot, ddict, hold_carbon)

    # Override class default 'libourel'; dasgupta carries fO2 + p_total
    # dependence which the linear Libourel law does not. It reads the raw
    # shift on the solve's buffer; see SolubilityN2.
    ppmw['N2'] = SolubilityN2('dasgupta')(p_d['N2'], ptot, ddict['T_magma'], fO2_shift)
    sol_S2 = SolubilityS2(fO2_model=_fO2_model(ddict))
    ppmw['S2'] = sol_S2(p_d['S2'], ddict['T_magma'], fO2_shift)
    return ppmw


def _dissolved_mass(pin, fO2_shift, ddict, hold_carbon=False):
    """Volatile masses in the (molten) mantle.

    Internal helper that takes ``fO2_shift`` as an explicit argument
    instead of reading ``ddict['fO2_shift_IW']``. Two solubility laws
    (``SolubilityN2('dasgupta')`` and ``SolubilityS2()``) consume fO2_shift
    directly, so the shift must flow through to them too. The user-facing
    ``dissolved_mass`` is a thin wrapper that reads fO2_shift from ddict. ``pin`` is that of
    ``_atmosphere_mass``. ``solubility_laws`` selects the laws; ``hold_carbon`` is that of
    ``_carbon_of_partial_pressures``: the laws of 'linear' and 'paper' never fall.
    """

    p_d = _get_partial_pressures(pin, fO2_shift, ddict)
    ptot = get_total_pressure(p_d)

    # Henry's-law / power-law solubility laws return ppmw of the
    # species in the melt; prefactor converts ppmw -> kg dissolved.
    prefactor = 1e-6 * ddict['M_mantle'] * ddict['Phi_global']

    if _solubility_laws(ddict) == 'paper':
        ppmw = paper_laws.dissolved_ppmw(
            p_d, ptot, ddict['T_magma'], fO2_shift, _fO2_model(ddict), _h2o_law(ddict)
        )
    else:
        ppmw = _ppmw_of_partial_pressures(p_d, ptot, fO2_shift, ddict, hold_carbon)
    mass_int_d = {s: prefactor * content for s, content in ppmw.items()}

    # Noble gases dissolve by Henry's law with no fO2 or total-pressure
    # coupling. Only active noble gases have a partial pressure in p_d.
    # Because a noble gas species and its element are the same entity, this
    # single key doubles as the element dissolved mass.
    for gas in _active_noble(ddict):
        mass_int_d[gas] = prefactor * _NOBLE_SOLUBILITY[gas](p_d[gas])

    h2_law = _h2_solubility(ddict)
    if h2_law is not _H2_SOLUBILITY['none']:
        mass_int_d['H2'] = prefactor * h2_law(p_d['H2'], ptot, ddict['T_magma'])

    # H2S, NH3, SO2 and O2 stay in the gas. Dissolved H2 brings H and no O.
    mass_int_d['H'] = mass_int_d['H2O'] * 2 / molar_mass['H2O']
    mass_int_d['H'] += mass_int_d.get('H2', 0.0) * 2 / molar_mass['H2']
    if is_included('CH4', ddict):
        mass_int_d['H'] += mass_int_d['CH4'] * 4 / molar_mass['CH4']
    mass_int_d['H'] *= molar_mass['H']

    mass_int_d['C'] = mass_int_d['CO2'] / molar_mass['CO2']
    if is_included('CO', ddict):
        mass_int_d['C'] += mass_int_d['CO'] / molar_mass['CO']
    if is_included('CH4', ddict):
        mass_int_d['C'] += mass_int_d['CH4'] / molar_mass['CH4']
    mass_int_d['C'] *= molar_mass['C']

    mass_int_d['N'] = mass_int_d['N2']

    mass_int_d['O'] = mass_int_d['H2O'] / molar_mass['H2O']
    mass_int_d['O'] += mass_int_d['CO2'] / molar_mass['CO2'] * 2.0
    if is_included('CO', ddict):
        mass_int_d['O'] += mass_int_d['CO'] / molar_mass['CO']
    mass_int_d['O'] *= molar_mass['O']

    mass_int_d['S'] = mass_int_d['S2']

    for e in element_list_chnos:
        mass_int_d[e] = max(0.0, mass_int_d[e])

    return mass_int_d


def _check_h2_in_melt(outdict, ddict):
    """Check the melt of an accepted state with an H2 law; for 'basalt_gilmore26' add the flag.

    The H of the melt must be that of its H2O, CH4 and H2, and its O that of H2O, CO2 and CO.
    With 'basalt_gilmore26' the melt holds at most the H2 it takes up under pure H2, and
    ``H2_miscible`` is 1 where this H2 and the gas are 1 fluid.

    Raises
    ------
    RuntimeError
        One of the 3 checks fails.
    """
    law = ddict.get('solubility_H2', 'none')
    if law == 'none':
        return
    moles = {s: outdict[s + '_kg_liquid'] / molar_mass[s] for s in volatile_species}
    held = {
        'H': 2 * moles['H2O'] + 4 * moles['CH4'] + 2 * moles['H2'],
        'O': moles['H2O'] + 2 * moles['CO2'] + moles['CO'],
    }
    for e, n in held.items():
        tally = outdict[e + '_kg_liquid']
        if not math.isclose(tally, n * molar_mass[e], rel_tol=1e-9):
            raise RuntimeError(
                f'{e} in the melt is {tally!r} kg, its species hold {n * molar_mass[e]!r} kg'
            )
    if law == 'basalt_gilmore26':
        pressure, temp = outdict['P_surf'], ddict['T_magma']
        present = outdict['H2_kg_liquid'] > 0.0  # needs melt and H2 in the gas
        outdict['H2_miscible'] = int(present and is_miscible(pressure, temp))
        ppmw_to_kg = 1e-6 * ddict['M_mantle'] * ddict['Phi_global']
        most = ppmw_to_kg * h2_ppmw(pressure, pressure, temp)
        if not outdict['H2_kg_liquid'] <= most * (1.0 + 1e-9):
            raise RuntimeError(
                f'the melt holds {outdict["H2_kg_liquid"]!r} kg of H2, under pure H2 {most!r} kg'
            )


def _warn_h2_law(outdict, ddict):
    """Log once per process that the H2 law is extrapolated or that H2 and melt are 1 fluid."""
    law = ddict.get('solubility_H2', 'none')
    if law == 'none' or outdict['H2_kg_liquid'] == 0.0:
        return
    p, t = outdict['P_surf'], ddict['T_magma']
    state = f'at {t:.1f} K and {p:.3g} bar'
    found = {}
    if outdict.get('H2_miscible'):
        found['miscible'] = (
            f'H2 and melt mix in any proportion {state}; the split into gas and melt is a '
            'convention there'
        )
    ranges = H2_RANGES[law]
    if not any(p0 <= p <= p1 and t0 <= t <= t1 for p0, p1, t0, t1 in ranges.values()):
        found['range'] = (
            f'solubility_H2 {law!r} is extrapolated {state}; it rests on '
            + ' and '.join(ranges)
        )
    for kind in found.keys() - {k for name, k in _H2_WARNED if name == law}:
        _H2_WARNED.add((law, kind))
        log.warning(found[kind])


def _check_melt(mass_int_d, ddict):
    """RuntimeError if a 'paper' law gives a dissolved mass [kg] that is no finite number >= 0."""
    if _solubility_laws(ddict) == 'paper':
        bad = {s: m for s, m in mass_int_d.items() if not 0.0 <= m < math.inf}
        if bad:
            raise RuntimeError(f'the solubility laws give the melt no real mass [kg]: {bad}')


def _beyond_the_laws(outdict, ddict):
    """Gases whose 'paper' law is read beyond its data (1) or at its maximum (2), by mark.

    A gas counts if it brings more than 1 % of the H, C or N of the melt. The maximum of H2O
    is also the largest content ``water_ppmw`` gives, to 1e-9.
    """
    melt = {s: outdict[s + '_mol_liquid'] for s in ('H2O', 'H2', 'CO2', 'CO', 'CH4', 'N2')}
    hydrogen, carbon = {'H2O': 2, 'H2': 2, 'CH4': 4}, {'CO2': 1, 'CO': 1, 'CH4': 1}
    used = {'N2'} if melt['N2'] > 0.0 else set()
    for atoms in (hydrogen, carbon):
        total = sum(n * melt[s] for s, n in atoms.items())
        used |= {s for s, n in atoms.items() if n * melt[s] > 0.01 * total}
    p, temp = outdict['P_surf'], ddict['T_magma']
    at_maximum = {
        s
        for s in used.intersection(('H2O', *paper_laws.CARBON))
        if p > paper_laws.pressure_of_maximum(s, temp)
    }
    constants = paper_laws.water_constants(_h2o_law(ddict))
    top_fraction = 1.0e-6 * paper_laws.water_ppmw(math.inf, 1.0, temp, constants)
    top_kg = (1.0 - 1.0e-9) * top_fraction * ddict['M_mantle'] * ddict['Phi_global']
    if 'H2O' in used and outdict['H2O_kg_liquid'] > top_kg:
        at_maximum.add('H2O')
    ends = paper_laws.DATA_END
    return {
        1: [s for s in ends if s in used and p > ends[s]],
        2: [s for s in ends if s in at_maximum],
    }


def _add_solubility_mark(outdict, ddict):
    """Add ``solubility_mark`` to a state with the 'paper' laws: the largest mark, or 0."""
    if _solubility_laws(ddict) == 'paper':
        marks = _beyond_the_laws(outdict, ddict)
        outdict['solubility_mark'] = max((k for k, gases in marks.items() if gases), default=0)


def _add_fugacities(outdict, pin, fO2_shift, ddict):
    """Add ``<gas>_fugacity_bar`` [bar] and ``P_mark`` to the state of a real gas.

    Raises
    ------
    RuntimeError
        A gas breaks ``f = phi(T, P_surf) p`` by more than 1e-9.
    """
    if not _is_real(ddict):
        return
    phi = real_gas.fugacity_coefficients(ddict['T_magma'], outdict['P_surf'])
    for s, f in _gas_reactions(pin, fO2_shift, ddict).items():
        p = outdict[s + '_bar']
        if not math.isclose(f, phi[s] * p, rel_tol=1e-9, abs_tol=1e-300):
            raise RuntimeError(f'{s} has f {f!r} bar, p {p!r} bar and phi {phi[s]!r}')
        outdict[s + '_fugacity_bar'] = f
    outdict['P_mark'] = real_gas.pressure_mark(outdict['P_surf'])


def _check_budget_weight(target_d, ddict):
    """End a real gas solve without a state, before its random starts, if the budgets weigh much.

    The weight is that of the budgets [kg] less the mass of the melt and of the metal. This
    is no lower bound of the pressure: a melt can hold more than its own mass of volatiles.

    Raises
    ------
    RuntimeError
        The pressure of this weight is above ``real_gas.P_LIMIT``.
    """
    if not _is_real(ddict):
        return
    held = ddict['M_mantle'] * ddict['Phi_global'] + ddict.get('metal_mass', 0.0)
    weight = (sum(target_d.values()) - held) * ddict['gravity']  # N
    p = weight / (4.0 * np.pi * ddict['radius'] ** 2) * 1.0e-5  # bar
    if p > real_gas.P_LIMIT:
        raise RuntimeError(
            'no state found, and the budgets less the mass of the melt and of the metal weigh '
            f"{p:.4g} bar, above the limit of {real_gas.P_LIMIT:.0e} bar of gas_model 'real'"
        )


def _check_real_gas(outdict, ddict):
    """Refuse a real gas above ``real_gas.P_LIMIT``; log once per process what is uncertain.

    Raises
    ------
    RuntimeError
        ``P_surf`` is above the limit.
    """
    if not _is_real(ddict):
        return
    p, temp = outdict['P_surf'], ddict['T_magma']
    if p > real_gas.P_LIMIT * (1.0 + 1.0e-6):
        raise RuntimeError(
            f'the total pressure of {p:.4g} bar at {temp:.0f} K is above the limit of '
            f"{real_gas.P_LIMIT:.0e} bar of gas_model 'real'"
        )
    found = {
        1: f'above {real_gas.P_DATA:.0e} bar the fugacity coefficients are extrapolated',
        2: f'above {real_gas.P_TOP:.0e} bar each gas has a constant volume',
    }
    found = {k: text for k, text in found.items() if k <= outdict['P_mark']}
    if temp < real_gas.T_MIN_S2 and outdict['S2_bar'] > 0.0:
        found['S2'] = f'phi of S2 is that at {real_gas.T_MIN_S2:.0f} K at lower temperatures'
    if _solubility_laws(ddict) == 'paper':
        beyond = _beyond_the_laws(outdict, ddict)
        text = {1: 'above the pressures of its data', 2: 'held at its maximum'}
        for mark in (k for k, gases in beyond.items() if gases):
            found[f'solubility_{mark}'] = (
                f'the solubility law is {text[mark]} for ' + ', '.join(beyond[mark])
            )
    laws = _solubility_laws(ddict)
    carbon = 'the 3 carbon gases, ' if laws == 'linear' else ''
    no_volume = f'take partial pressures, and those of {carbon}H2O, S2 and the noble gases'
    if laws == 'paper':
        noble = 'of the noble gases take partial pressures and'
        no_volume = noble if _active_noble(ddict) else ''
    if no_volume and ddict['M_mantle'] * ddict['Phi_global'] > 0.0:
        found[f'laws_{laws}'] = (
            f'the solubility laws {no_volume} have no volume term; above about 1 kbar the dissolved '
            'masses and the total pressure are uncertain'
        )
    for kind in found.keys() - _GAS_WARNED:
        _GAS_WARNED.add(kind)
        log.warning("gas_model 'real' at %.0f K and %.3g bar: %s", temp, p, found[kind])


def dissolved_mass(pin, ddict):
    """Volatile masses in the (molten) mantle.

    Thin wrapper around ``_dissolved_mass`` that reads fO2_shift from
    ``ddict['fO2_shift_IW']``. Preserved bit-for-bit identical to the
    pre-refactor function for all callers.
    """
    return _dissolved_mass(pin, ddict['fO2_shift_IW'], ddict)


def func(pin_arr, ddict, mass_target_d):
    """Mass-balance residual [kg per element] for the primary partial pressures [bar].

    The unknown vector is the four CHNOS primaries (H2O, CO2, N2, S2), as fugacities [bar]
    with ``gas_model`` 'real', followed by one unknown per active noble gas, in the
    `_active_noble` order. The residual carries one entry per element:
    H, C, N, S, then each active noble gas (whose element and species are
    the same entity).
    """

    active = _active_noble(ddict)
    pin_dict = {'H2O': pin_arr[0], 'CO2': pin_arr[1], 'N2': pin_arr[2], 'S2': pin_arr[3]}
    for i, gas in enumerate(active):
        pin_dict[gas] = pin_arr[4 + i]

    mass_atm_d = atmosphere_mass(pin_dict, ddict)
    mass_int_d = dissolved_mass(pin_dict, ddict)
    mass_core_d = _core_masses(mass_int_d, ddict)

    elems = ['H', 'C', 'N', 'S'] + list(active)
    res_l = [0.0] * len(elems)
    for i, vol in enumerate(elems):
        res_l[i] = mass_atm_d[vol] + mass_int_d[vol] - mass_target_d[vol]
        res_l[i] += mass_core_d.get(vol, 0.0)

    return res_l


def _core_masses(mass_int_d, ddict):
    """Core masses [kg] of H, C, N, S at the mass-basis D in ``ddict['_metal_D']``.

    Without that key (no metal) the result is empty, so the balance is unchanged.
    """
    d_mass = ddict.get('_metal_D')
    return metal_masses(mass_int_d, ddict, d_mass) if d_mass else {}


def obj(pin_arr, ddict, mass_target_d):
    """Norm of the residual of ``func`` [kg], for the unknowns ``pin_arr`` of ``func`` [bar]."""

    res_l = func(pin_arr, ddict, mass_target_d)
    return np.dot(res_l, res_l) ** 0.5


def func_authoritative_O(x_arr, ddict, mass_target_d):
    """Mass-balance residual vector for the authoritative-O solver mode.

    Mass-balance residual [kg per element] over the unknown vector
    ``[pH2O, pCO2, pN2, pS2, fO2_shift, p_noble...]``, where the noble gas
    partial pressures (one per active noble gas, in `_active_noble` order)
    follow fO2_shift. The first four equations are the usual H, C, N, S mass
    balances; the fifth is the O mass balance that was implicit in the
    chemistry (because fO2 was an input) and is now an explicit constraint
    (because fO2 is an unknown); each remaining equation closes one noble
    gas.

    Parameters
    ----------
    x_arr : array_like, length ``5 + len(active_noble)``
        ``[pH2O_bar, pCO2_bar, pN2_bar, pS2_bar, fO2_shift_IW, p_noble...]``.
        The pressures are in bar, and are fugacities with ``gas_model`` 'real';
        ``fO2_shift_IW`` at index 4 is the IW-buffer offset in log10 units
        (typical range -6 to +8).
    ddict : dict
        Coupler options dict. Reads everything except ``fO2_shift_IW``,
        which is taken from ``x_arr[4]`` to expose it as an unknown.
    mass_target_d : dict
        Target elemental mass inventories [kg]. MUST include ``'H'``,
        ``'C'``, ``'N'``, ``'S'``, ``'O'`` and every active noble gas.

    Returns
    -------
    list of float, length ``5 + len(active_noble)``
        Residuals ``(atm_kg + dissolved_kg) - target_kg`` for H, C, N, S, O
        then each active noble gas in that order.
    """

    active = _active_noble(ddict)
    pin_dict = {'H2O': x_arr[0], 'CO2': x_arr[1], 'N2': x_arr[2], 'S2': x_arr[3]}
    fO2_shift = x_arr[4]
    for i, gas in enumerate(active):
        pin_dict[gas] = x_arr[5 + i]

    mass_atm_d = _atmosphere_mass(pin_dict, fO2_shift, ddict)
    mass_int_d = _dissolved_mass(pin_dict, fO2_shift, ddict)
    mass_core_d = _core_masses(mass_int_d, ddict)

    elems = ['H', 'C', 'N', 'S', 'O'] + list(active)
    res_l = [0.0] * len(elems)
    for i, elem in enumerate(elems):
        res_l[i] = mass_atm_d[elem] + mass_int_d[elem] - mass_target_d[elem]
        res_l[i] += mass_core_d.get(elem, 0.0)

    return res_l


def obj_authoritative_O(x_arr, ddict, mass_target_d):
    """Scalar objective for trust-constr fallback in the authoritative-O solver."""
    res_l = func_authoritative_O(x_arr, ddict, mass_target_d)
    return np.dot(res_l, res_l) ** 0.5


def _check_guess_ceiling(p_guess_max):
    """Validate the cold-start pressure-draw ceiling [bar].

    A ceiling below ``P_GUESS_MIN_BAR`` would invert the log-uniform range
    (``low > high``), which ``np.random.uniform`` does not reject; a non-finite
    ceiling would feed inf/nan into the draw. Both are caught here so a
    misconfigured ceiling fails loudly instead of silently degenerating the
    cold start.
    """
    if not np.isfinite(p_guess_max) or p_guess_max < P_GUESS_MIN_BAR:
        raise ValueError(
            f'p_guess_max must be finite and >= P_GUESS_MIN_BAR '
            f'({P_GUESS_MIN_BAR:g} bar), got {p_guess_max!r}.'
        )


def get_initial_pressures(target_d, p_guess_max=P_GUESS_MAX_BAR, n_extra=0, rng=None):
    """Cold-start guesses for the primary partial pressures [bar], for a real gas as well.

    Log-uniform draw over [P_GUESS_MIN_BAR, ``p_guess_max``] bar, covering ~17
    orders of magnitude from trace-volatile undersaturation up to the default
    ~100 kbar. `target_d` is accepted for API stability but not consulted.

    Parameters
    ----------
    target_d : dict
        Accepted for API parity; not consulted.
    p_guess_max : float, default ``P_GUESS_MAX_BAR``
        Upper bound [bar] of the log-uniform cold-start draw. Raise it so the
        guess can sample higher (e.g. for a sub-Neptune) within the solver box.
        It sets where the cold start samples, NOT the maximum pressure the
        solver can accept (that is the fixed ``P_CEILING_BAR`` box), so it does
        not raise the achievable surface pressure. Must be finite and
        >= ``P_GUESS_MIN_BAR``.
    n_extra : int, default 0
        Number of additional noble gas partial pressures to draw after the
        four CHNOS primaries, appended in `_active_noble` order. Each uses
        the same log-uniform draw.
    rng : np.random.Generator or None, default None
        Generator of the draw. None uses the global ``np.random`` state.

    Returns
    -------
    tuple of float
        ``(pH2O, pCO2, pN2, pS2)`` followed by ``n_extra`` noble gas guesses.
    """
    if rng is None:
        rng = np.random
    _check_guess_ceiling(p_guess_max)
    hi = np.log10(p_guess_max)
    lo = np.log10(P_GUESS_MIN_BAR)
    pH2O = 10 ** rng.uniform(low=lo, high=hi)
    pCO2 = 10 ** rng.uniform(low=lo, high=hi)
    pN2 = 10 ** rng.uniform(low=lo, high=hi)
    pS2 = 10 ** rng.uniform(low=lo, high=hi)
    extra = tuple(10 ** rng.uniform(low=lo, high=hi) for _ in range(n_extra))

    return (pH2O, pCO2, pN2, pS2) + extra


def get_initial_pressures_with_fO2(
    target_d, fO2_hint, restart=False, rng=None, p_guess_max=P_GUESS_MAX_BAR, n_extra=0
):
    """Cold-start guesses for the unknowns of the authoritative-O solver.

    Returns ``[pH2O, pCO2, pN2, pS2, fO2_shift, p_noble...]`` with one extra
    log-uniform pressure guess per active noble gas (``n_extra`` of them)
    after fO2_shift. The pressures use the same log-uniform draw as
    ``get_initial_pressures`` over ``[P_GUESS_MIN_BAR, p_guess_max]`` bar.
    The fO2_shift element is ``fO2_hint`` on the first attempt; on solver
    restart (``restart=True``) it is redrawn from a uniform distribution over
    ``[FO2_GUESS_MIN, FO2_GUESS_MAX]``, which covers the reducing-mantle to
    highly-oxidized regimes likely to be encountered.

    Parameters
    ----------
    target_d : dict
        Target elemental mass inventories. Accepted for API parity with
        ``get_initial_pressures`` but not consulted.
    fO2_hint : float
        Initial guess for the IW-buffer offset (log10 units). Typical
        PROTEUS user values lie in ``[-4, +6]``.
    restart : bool, default False
        When True, redraw fO2_shift from ``Uniform(FO2_GUESS_MIN,
        FO2_GUESS_MAX)``. When False, return ``fO2_hint`` unchanged.
    rng : np.random.Generator or None, default None
        Random number generator for the log-uniform pressure draw and
        (when ``restart=True``) the fO2 redraw. When None, the global
        ``np.random`` state is used. The authoritative-O entry point
        threads a seeded generator through this argument to make solver
        outcomes reproducible across calls.
    p_guess_max : float, default ``P_GUESS_MAX_BAR``
        Upper bound [bar] of the log-uniform cold-start draw. Sets where the
        cold start samples, NOT the maximum pressure the solver can accept
        (the fixed ``P_CEILING_BAR`` box). Must be finite and
        >= ``P_GUESS_MIN_BAR``.

    Returns
    -------
    tuple of ``5 + n_extra`` floats
        ``(pH2O, pCO2, pN2, pS2, fO2_shift, p_noble...)``.
    """
    if rng is None:
        rng = np.random

    _check_guess_ceiling(p_guess_max)
    hi = np.log10(p_guess_max)
    lo = np.log10(P_GUESS_MIN_BAR)
    pH2O = 10 ** rng.uniform(low=lo, high=hi)
    pCO2 = 10 ** rng.uniform(low=lo, high=hi)
    pN2 = 10 ** rng.uniform(low=lo, high=hi)
    pS2 = 10 ** rng.uniform(low=lo, high=hi)

    if restart:
        fO2 = rng.uniform(low=FO2_GUESS_MIN, high=FO2_GUESS_MAX)
    else:
        fO2 = float(fO2_hint)

    # Noble gas pressure guesses follow fO2 in the unknown vector, matching
    # the `[pH2O, pCO2, pN2, pS2, fO2_shift, p_noble...]` order that
    # func_authoritative_O unpacks.
    extra = tuple(10 ** rng.uniform(low=lo, high=hi) for _ in range(n_extra))

    return (pH2O, pCO2, pN2, pS2, fO2) + extra


# Search of a cold start in ln(p): seed and number of its draws, step bound of MINPACK (its
# smallest), residual calls per solve, the |ln(M / M_target)| that ends the search and the
# largest that is still a start.
LOG_START_SEED = 0
LOG_START_DRAWS = 20
LOG_START_FACTOR = 0.1
LOG_START_MAXFEV = 600
LOG_START_TOL = 1.0e-8
LOG_START_MAX = 1.0e-2


def _log_pressure_start(
    target_d, ddict, p_guess_max=P_GUESS_MAX_BAR, rtol=LOG_START_TOL, hide_warnings=True
):
    """Cold start of the fixed-fO2 solve: its root in logarithmic variables, or None.

    Solves ``ln(M_e(p) / M_target_e) = 0`` for ``ln(p)`` of every primary, with ``M_e`` the
    gas, melt and metal mass of element ``e``. A step is a factor in these variables and every
    element has the same weight, so roots whose pressures span 25 decades are in reach. The
    primary of an element without a budget is 0.

    The CO2, CO and CH4 laws fall above a pressure, so more than 1 root can exist. Each draw
    first solves the balances with these laws held at their maxima (``_dissolved_mass``),
    where C rises with the pressure and the melt holds at least the C of the real laws: this
    root lies at or below every real one, and the solve with the real laws starts from it.
    If that solve finds no root, the solve starts from above, from the root without C in the
    melt, and from the draw itself. A root found in this way can be a high one, so the rest of
    the draws are tried as well and the root of lowest total pressure is kept. With C in a
    metal all of them can miss a lower root.

    The draws are log-uniform and come from a generator of their own, so the start depends on
    the inputs alone. With ``gas_model`` 'real' the variables, the draws and the result are
    fugacities. They span ``P_GUESS_MIN_BAR`` to ``p_guess_max``, and for S2 the same
    width below the pressure whose SO2 is ``p_guess_max`` (5e-21 bar for 1e5 bar of SO2 at
    IW+18 and 1500 K).

    Parameters
    ----------
    target_d : dict
        Element budgets [kg] of H, C, N, S and each active noble gas.
    ddict : dict
        Coupler options of ``equilibrium_atmosphere``; ``fO2_shift_IW`` is the offset.
    p_guess_max : float, default ``P_GUESS_MAX_BAR``
        Upper bound [bar] of the draws.
    rtol : float, default ``LOG_START_TOL``
        Relative mass tolerance of the call; a root closes to the smaller one of both. Just
        above a maximum of C(p) a state within it can count as a root.
    hide_warnings : bool, default True
        Hide the floating point warnings of numpy at trial pressures far from the root.

    Returns
    -------
    numpy.ndarray or None
        Unknowns [bar] of H2O, CO2, N2, S2 and each active noble gas: the root, else the
        state that closes best within ``LOG_START_MAX``, else None.
    """
    _check_guess_ceiling(p_guess_max)
    elements = ('H', 'C', 'N', 'S') + _active_noble(ddict)
    primaries = ('H2O', 'CO2', 'N2', 'S2') + elements[4:]
    target = np.array([target_d[e] for e in elements], dtype=float)
    held = target > 0.0
    if not held.any():
        return np.zeros(target.size)

    def pressures(ln_p):
        p = np.zeros(target.size)
        p[held] = np.exp(ln_p)
        return p

    def residual(ln_p, melt_carbon):
        p = pressures(ln_p)
        if not np.isfinite(p).all():  # ends this solve; the next start follows
            raise FloatingPointError('trial pressure is not finite')
        pin = dict(zip(primaries, p))
        gas = atmosphere_mass(pin, ddict)
        shift = ddict['fO2_shift_IW']
        melt = _dissolved_mass(pin, shift, ddict, hold_carbon=melt_carbon == 'held')
        if melt_carbon == 'none':
            melt['C'] = 0.0
        core = _core_masses(melt, ddict)
        mass = np.array([gas[e] + melt[e] + core.get(e, 0.0) for e in elements])
        # finite for a mass of 0 or infinity, since MINPACK steps from an infinite value to NaN
        limits = np.finfo(float)
        return np.log(np.clip(mass[held] / target[held], limits.tiny, limits.max))

    def solve(ln_p, melt_carbon):
        # opt.root (MINPACK hybrd, as fsolve) stays out of the restart loop's count
        found = opt.root(residual, ln_p, args=(melt_carbon,), method='hybr', options=options)
        return found.x, np.max(np.abs(found.fun))

    options = {'xtol': 1.0e-10, 'maxfev': LOG_START_MAXFEV, 'factor': LOG_START_FACTOR}
    rng, best, best_rank = np.random.default_rng(LOG_START_SEED), None, (True, LOG_START_MAX)
    with np.errstate(**({'all': 'ignore'} if hide_warnings else {})):
        top = np.full(target.size, np.log(p_guess_max))
        pin = {**dict.fromkeys(primaries, 0.0), 'S2': 1.0}
        so2 = _gas_reactions(pin, ddict['fO2_shift_IW'], ddict)['SO2']
        if so2 > 0.0:  # p_SO2 = so2 * p_S2^0.5; 0 without SO2
            top[3] = min(top[3], 2.0 * (top[3] - np.log(so2)))
        bottom = top - (np.log(p_guess_max) - np.log(P_GUESS_MIN_BAR))
        starts = ('held', 'none', None)
        for _ in range(LOG_START_DRAWS):
            draw = rng.uniform(bottom, top)[held]
            for first in starts:
                try:
                    ln_p = solve(draw, first)[0] if first else draw
                    ln_p, miss = solve(ln_p, 'law')
                except (ArithmeticError, ValueError):
                    continue
                p, closed = pressures(ln_p), miss <= min(LOG_START_TOL, rtol)
                gas = get_partial_pressures(dict(zip(primaries, p)), ddict)
                rank = (not closed, sum(gas.values()) if closed else miss)
                if rank <= best_rank:
                    best, best_rank = p, rank
                if closed and first == 'held':
                    return best
                starts = (None,) if closed else starts
    return best


def get_target_from_params(ddict):

    N_ocean_moles = ddict['hydrogen_earth_oceans']
    CH_ratio = ddict['CH_ratio']
    Nitrogen = ddict['nitrogen_ppmw']
    Sulfur = ddict['sulfur_ppmw']

    H_kg = N_ocean_moles * ocean_moles * molar_mass['H2']
    C_kg = CH_ratio * H_kg
    N_kg = Nitrogen * 1.0e-6 * ddict['M_mantle']
    S_kg = Sulfur * 1.0e-6 * ddict['M_mantle']
    target_d = {'H': H_kg, 'C': C_kg, 'N': N_kg, 'S': S_kg}

    # Noble gas budgets are supplied in ppmw relative to the mantle mass, the
    # same convention as nitrogen and sulfur above. Only included noble gases
    # get a target; the others never enter the solve.
    for gas in noble_gases:
        if is_included(gas, ddict):
            target_d[gas] = ddict.get(gas + '_ppmw', 0.0) * 1.0e-6 * ddict['M_mantle']

    return target_d


def _fugacities_at(pressures, ddict):
    """Fugacities [bar] of the primaries whose partial pressures [bar] are ``pressures``.

    The total pressure P includes the gases that the reactions form, so it is the root of
    ``sum p_i(P) = P``, the first one above the sum of the primaries. The search goes up in
    ln P by ln of the ratio of both sides, at most by 0.1: where the sum rises with P, such a
    step cannot pass the root.

    Raises
    ------
    RuntimeError
        There is no root up to ``real_gas.P_LIMIT``.
    """
    temp, shift = ddict['T_magma'], ddict['fO2_shift_IW']
    if not any(pressures.values()):
        return dict(pressures)

    def fugacities(ln_p):
        phi = real_gas.fugacity_coefficients(temp, math.exp(ln_p))
        return {s: p * phi[s] for s, p in pressures.items()}, phi

    def excess(ln_p):
        f, phi = fugacities(ln_p)
        gases = _gas_reactions(f, shift, ddict)
        return math.log(sum(gases[s] / phi[s] for s in gases)) - ln_p

    ln_p, end = math.log(sum(pressures.values())), math.log(real_gas.P_LIMIT)
    while ln_p <= end:
        miss = excess(ln_p)
        if miss <= 1.0e-12:
            return fugacities(ln_p)[0]
        high = ln_p + min(max(miss, 1.0e-4), 0.1)
        if excess(high) < 0.0:
            high = opt.brentq(excess, ln_p, high, xtol=1e-14)
            if high <= end:
                return fugacities(high)[0]
        ln_p = high
    raise RuntimeError(
        'the initial pressures and the gases that form from them have no total pressure up to '
        f"the limit of {real_gas.P_LIMIT:.0e} bar of gas_model 'real'"
    )


def get_target_from_pressures(ddict):

    _solubility_laws(ddict)
    target_d = {}

    pin_dict = {}
    for vol in volatile_species:
        if is_included(vol, ddict):
            pin_dict[vol] = ddict[vol + '_initial_bar']
    for gas in _active_noble(ddict):
        pin_dict[gas] = ddict[gas + '_initial_bar']

    if _is_real(ddict):
        for s, p in pin_dict.items():
            if _as_float(p, f'{s}_initial_bar') < 0.0:
                raise ValueError(f'{s}_initial_bar must be >= 0 bar, got {p!r}.')

    p_tot = np.sum(list(pin_dict.values()))
    if p_tot < 1.0e-3:
        raise Exception('Initial surface pressure too low! (%.2e bar)' % p_tot)
    if _is_real(ddict):
        primaries = ('H2O', 'CO2', 'N2', 'S2') + _active_noble(ddict)
        pin_dict = _fugacities_at({s: pin_dict[s] for s in primaries}, ddict)

    mass_atm_d = atmosphere_mass(pin_dict, ddict)
    mass_int_d = dissolved_mass(pin_dict, ddict)
    _check_melt(mass_int_d, ddict)

    for vol in ['H', 'C', 'N', 'S'] + list(_active_noble(ddict)):
        target_d[vol] = mass_atm_d[vol] + mass_int_d[vol]

    return target_d


def equilibrium_atmosphere(
    target_d,
    ddict,
    hide_warnings=True,
    rtol=1e-5,
    atol=1e10,
    xtol=1e-8,
    p_guess=None,
    nsolve=1500,
    nguess=7500,
    print_result=True,
    opt_solver=True,
    p_guess_max=P_GUESS_MAX_BAR,
    fO2_model=None,
    rng=None,
):
    """Solve for surface partial pressures assuming melt-vapour equilibrium.

    Parameters
    ----------
    target_d : dict
        Target elemental mass inventories [kg], with keys 'H', 'C', 'N', 'S'.
    ddict : dict
        Dictionary of coupler options variables (planet, magma state, inclusion flags).
        With ``metal_mass`` > 0 [kg] the solve adds a metal reservoir in equilibrium with
        the melt; its keys are listed on the docs page 'Metal reservoir and partition file'.
        ``solubility_H2`` names the law of the H2 in the melt, one of ``H2_LAWS`` (default
        'none'). ``gas_model`` is 'ideal' (default) or 'real' (``calliope.real_gas``).
        ``solubility_laws`` is 'partial_pressure' (default), 'linear' or, with a real gas,
        'paper' (``calliope.paper_laws``); with 'paper', ``solubility_H2O`` is one of
        ``paper_laws.H2O_LAWS``.
    hide_warnings : bool, default True
        Hide floating point runtime warnings of `scipy` and `numpy` for poor guesses.
    rtol : float, default 1e-5
        Relative tolerance for mass conservation. An accepted state closes
        every element to ``max(rtol * budget, TRUNC_MASS)``.
    atol : float, default 1e10
        Absolute tolerance [kg] of the scalar mass test,
        ``rtol * max(budget) + atol + TRUNC_MASS``, that a state returned
        through the warned fallback must pass.
    xtol : float, default 1e-8
        Relative tolerance for fsolve.
    p_guess : dict or None, default None
        Dictionary of initial guess for primary-species partial pressures [bar].
        Must contain the keys 'H2O', 'CO2', 'N2', 'S2', each mapping to a
        finite real number. If this is None, or if the solve from it fails, the start
        is that in ln(p) (``_log_pressure_start``). If the state found from it lies above
        the maximum of a carbon solubility law, the state of that start replaces it when
        its total pressure is lower. With ``gas_model`` 'real' the values are partial
        pressures too; give those of all gases, since their sum sets the fugacity
        coefficients. A non-dict value raises TypeError; missing keys or non-finite values
        raise ValueError.
    nsolve : int, default 1500
        Maximum number of inner-solver iterations per attempt.
    nguess : int, default 7500
        Maximum number of attempts: the first start, then random restarts.
    print_result : bool, default True
        If True, log final outgassed partial pressures at INFO level.
    opt_solver : bool, default True
        If True, alternate between fsolve and trust-constr on each restart.
    p_guess_max : float, default ``P_GUESS_MAX_BAR``
        Upper bound [bar] of the random pressure draws. Sets
        where the cold start samples within the fixed ``P_CEILING_BAR`` solver
        box; it does not raise the maximum pressure the solver can accept, so a
        gas above ``P_CEILING_BAR`` stays out of reach. Must be finite and
        >= ``P_GUESS_MIN_BAR``.
    fO2_model : str or None, default None
        IW buffer the shift is referenced to: one of ``FO2_MODELS``
        ('hirschmann', 'fischer', 'oneill', 'sastre27'). A solve evaluates the buffer
        at the 1 bar reference, where 'sastre27' equals 'hirschmann', so these 2 names
        give the same solve. Sets the O2 partial pressure,
        the modified equilibrium constants and the S2 solubility. The
        Dasgupta N2 solubility takes the shift itself as its Delta-IW on
        any buffer, so it is not converted. ``None`` uses
        ``ddict['fO2_model']`` if present, else ``DEFAULT_FO2_MODEL``. A
        value that contradicts ``ddict['fO2_model']``, or an unknown name,
        raises ValueError.
    rng : np.random.Generator or None, default None
        Generator of the cold-start and restart draws. None uses the global
        ``np.random`` state.

    Returns
    -------
    partial_pressures : dict
        Volatile partial pressures [bar] keyed `<species>_bar`, plus per-species
        reservoir masses [kg], elemental totals, residuals, and atmospheric
        diagnostics (P_surf, M_atm, atm_kg_per_mol, ratios). ``fallback`` is
        True when the returned state misses the tolerance of an element and was
        returned with a warning; a polished state that closes every element is
        returned with ``fallback`` False. ``fO2_model`` names the IW buffer of the
        solve; 'sastre27' records the name of a solve with the 1 bar buffer of
        'hirschmann'. With ``solubility_H2`` 'basalt_gilmore26', ``H2_miscible`` is 1
        where gas and melt are 1 fluid, else 0. With ``gas_model`` 'real',
        ``<species>_fugacity_bar`` is the fugacity [bar] of each gas and ``P_mark`` is 1 above
        ``real_gas.P_DATA``, 2 above ``real_gas.P_TOP``, else 0. With ``solubility_laws``
        'paper', ``solubility_mark`` is 1 if a law is above the pressures of its data, 2 if
        one is held at its maximum, else 0.

    Raises
    ------
    ValueError
        If a budget is negative, complex or not finite, ``p_guess`` is incomplete,
        ``solubility_H2`` is not one of ``H2_LAWS``, ``gas_model`` not one of ``GAS_MODELS``,
        ``solubility_laws`` not one of ``SOLUBILITY_LAWS`` or 'paper' without a real gas,
        ``solubility_H2O`` unknown or without 'paper', or ``T_magma`` outside 700 to 6000 K
        with ``gas_model`` 'real'.
    RuntimeError
        If ``fO2_shift_IW`` puts O2 above ``P_CEILING_BAR``, no attempt gives a root or a
        fallback, or the H2 of the melt fails a check of ``_check_h2_in_melt``. With
        ``gas_model`` 'real' also if ``P_surf`` is above ``real_gas.P_LIMIT``, and with
        ``solubility_laws`` 'paper' if a dissolved mass is negative or infinite.
    """

    ddict = _with_fO2_model(ddict, fO2_model)
    ddict = _with_h2_law(ddict)
    _solubility_laws(ddict)
    p_max = np.inf if _is_real(ddict) else P_CEILING_BAR  # bar; P_LIMIT ends a real gas
    # a call without a generator draws exactly as before: rng is passed only when given
    draw_kw = {} if rng is None else {'rng': rng}

    if 'metal_mass' in ddict and '_metal_D' not in ddict:
        check_metal_fields(ddict)
    if ddict.get('metal_mass', 0.0) > 0 and '_metal_D' not in ddict:
        kwargs = dict(
            hide_warnings=hide_warnings,
            rtol=rtol,
            atol=atol,
            xtol=xtol,
            p_guess=p_guess,
            nsolve=nsolve,
            nguess=nguess,
            print_result=print_result,
            opt_solver=opt_solver,
            p_guess_max=p_guess_max,
            rng=rng,
        )
        out = _with_metal(equilibrium_atmosphere, target_d, ddict, kwargs)
        _warn_above_co2_maximum(out['CO2_bar'], ddict)
        _warn_h2_law(out, ddict)
        _check_real_gas(out, ddict)
        return out

    if print_result:
        log.info('Solving for equilibrium partial pressures at surface')
    log.debug('    target masses: %s' % str(target_d))

    ddict = {**ddict, 'fO2_shift_IW': _as_float(ddict['fO2_shift_IW'], 'fO2_shift_IW')}
    ceiling = _fO2_shift_ceiling(ddict)
    limit = real_gas.P_LIMIT if _is_real(ddict) else P_CEILING_BAR
    if ddict['fO2_shift_IW'] > ceiling + 1.0e-6:
        raise RuntimeError(
            'IW%+.1f at %.0f K is an O2 pressure above the limit of %.0e bar; the largest '
            'offset is IW%+.6f' % (ddict['fO2_shift_IW'], ddict['T_magma'], limit, ceiling)
        )

    # Active noble gases become extra primary unknowns appended after the
    # four CHNOS primaries. Their target masses must be present so the
    # residual can be formed; a missing key is caller error and fails loudly.
    active = _active_noble(ddict)
    missing_targets = [gas for gas in active if gas not in target_d]
    if missing_targets:
        raise KeyError(
            f'target_d is missing noble gas targets {missing_targets}. '
            f'Every included noble gas requires a target mass [kg]; got keys '
            f'{sorted(target_d.keys())}.'
        )
    n_unknown = 4 + len(active)
    elements = ('H', 'C', 'N', 'S') + active
    primaries = ('H2O', 'CO2', 'N2', 'S2') + active
    target_d, guess = _checked_inputs(target_d, elements, p_guess, primaries)
    guess = _guess_as_unknowns(guess, primaries, p_guess, ddict)

    def random_start():
        """Unknowns of a random draw of the pressures of the primaries."""
        draw = get_initial_pressures(
            target_d, p_guess_max=p_guess_max, n_extra=len(active), **draw_kw
        )
        return _guess_as_unknowns(draw, primaries, dict(zip(primaries, draw)), ddict)

    # Hard ub = P_CEILING_BAR is well above any realistic magma-ocean
    # surface pressure; it prevents trust-constr from exploring
    # non-physical regions during a poor cold start. A fugacity has no such bound.
    lb = [0.0] * n_unknown
    ub = [p_max] * n_unknown

    # A cold start searches in ln(p) first; a given guess does so once its first attempt fails.
    searched = guess is None
    start_args = (target_d, ddict, p_guess_max, rtol, hide_warnings)
    x_log = _log_pressure_start(*start_args) if searched else None

    if x_log is not None:
        x0 = x_log
    elif guess is None:
        x0 = random_start()
    else:
        x0 = guess
        # Zero or near-zero guess collapses ub from 1e7 to 1.0 to keep
        # trust-constr from wandering inside a degenerate slot.
        for i in range(n_unknown):
            ub[i] = ub[i] if (x0[i] > 1e-10 or _is_real(ddict)) else 1.0

    bounds = opt.Bounds(lb=lb, ub=ub)

    # Scalar CHNOS mass gate, keyed to the largest CHNOS budget only: a large noble inventory
    # would inflate it and loosen the closure of the trace CHNOS elements, so the noble
    # gases are held to their own per-gas gate below.
    tolerance = np.amax([target_d[e] for e in ('H', 'C', 'N', 'S')]) * rtol + atol + TRUNC_MASS
    elem_tol = np.maximum(np.array([target_d[e] for e in elements]) * rtol, TRUNC_MASS)
    log.debug('Required tolerance: %g' % tolerance)

    absent = [i for i, e in enumerate(elements) if target_d[e] == 0.0]

    def gases(x):
        return get_partial_pressures(dict(zip(primaries, x)), ddict)

    def checked(x):
        """State and |residual| [kg] of a candidate that passes the mass gates, or None."""
        return _checked_state(
            x,
            slice(None),
            absent,
            lambda x: func(x, ddict, target_d),
            lambda r: np.amax(r[:4]) <= tolerance and np.all(r[4:] <= elem_tol[4:]),
            gases,
            p_max,
        )

    with warnings.catch_warnings():
        # Random restarts produce poor guesses that trip
        # RuntimeWarning / UserWarning; the bad attempts are discarded
        # so the warnings should not reach the caller.
        if hide_warnings:
            warnings.filterwarnings('ignore', category=RuntimeWarning)
            warnings.filterwarnings('ignore', category=UserWarning)

        solver: int = 0
        fallback = fallback_rank = fallback_count = None
        for count in range(nguess):
            if solver == 0:
                sol, _, ier, _ = opt.fsolve(
                    func, x0, args=(ddict, target_d), maxfev=nsolve, xtol=xtol, full_output=True
                )
                success = bool(ier == 1)
            else:
                result = opt.minimize(
                    obj,
                    x0,
                    args=(ddict, target_d),
                    method='trust-constr',
                    bounds=bounds,
                    options={'maxiter': nsolve, 'xtol': xtol},
                )
                success = result.success
                sol = result.x

            # The solver's root and the ln(p) start it came from pass the same rules. The mass
            # gate does not bound a budget below it, so each element must close to its own
            # tolerance as well; the best state that misses one is kept as the fallback.
            found = _best_candidate(checked, elem_tol, sol if success else None, x_log)
            success = found is not None and bool(np.all(found[1] <= elem_tol))
            if success:
                sol = found[0]
            elif found:
                rank = _fallback_rank(found[1], elem_tol)
                log.debug('Root refused: %d element(s) over tolerance, %s', rank[0], found[0])
                if fallback is None or rank < fallback_rank:
                    fallback, fallback_rank = found, rank
                    fallback_count = count if fallback_count is None else fallback_count

            if not success and searched and fallback is None:  # the good starts are used
                _check_budget_weight({e: target_d[e] for e in elements}, ddict)
            if success or count == nguess - 1:
                break
            if fallback is not None and count - fallback_count >= FALLBACK_ATTEMPTS:
                break

            x_log = None if searched else _log_pressure_start(*start_args)
            searched = True
            if x_log is not None:
                x0, solver = x_log, 0
                continue
            x0 = random_start()

            # Alternate fsolve <-> trust-constr on each restart so a
            # basin one solver cannot escape gets a chance from the
            # other. Disable via opt_solver=False to pin to fsolve.
            if opt_solver:
                solver = 1 - solver

        # A guess can lead to the higher of 2 roots: the start then gives the lower one.
        pin = dict(zip(primaries, sol))
        if (
            success
            and not searched
            and _above_carbon_maximum(pin, ddict['fO2_shift_IW'], ddict)
        ):
            x_log = _log_pressure_start(*start_args)
            low = _best_candidate(checked, elem_tol, x_log)
            if low and np.all(low[1] <= elem_tol):
                sol = _of_lower_pressure(low, sol, gases)

    # Out of attempts: return the best refused state that passes the mass gates, polished
    # with its emptied primaries held at zero; it is a fallback, warned, unless the polish
    # closes every element.
    fell_back = False
    if not success and fallback is not None:
        sol, fallback_resid = _polish_fallback(
            *fallback, ddict, target_d, elem_tol, checked, xtol, nsolve
        )
        fell_back, success = not np.all(fallback_resid <= elem_tol), True
    if success and _is_real(ddict) and _solubility_laws(ddict) != 'partial_pressure':
        state = (sol, primaries, elements, ddict, target_d)
        lowest = _lowest_state(*state, checked, gases, elem_tol, xtol=xtol, nsolve=nsolve)
        fell_back = fell_back and lowest is sol  # a lower state closes every element
        sol = lowest
    if fell_back:
        log.warning(
            'No root closes every element after %d attempts; returning the closest root that '
            'passes the mass gate, with |residual| over tolerance for %s',
            count + 1,
            ', '.join(
                f'{elements[i]} ({fallback_resid[i]:.3g} kg, tolerance {elem_tol[i]:.3g} kg, '
                f'budget {target_d[elements[i]]:.3g} kg)'
                for i in np.flatnonzero(fallback_resid > elem_tol)
            ),
        )

    if not success:
        raise RuntimeError(
            'Could not find solution for volatile abundances (max attempts, %d)' % nguess
        )

    log.debug('    Initial guess attempt number = %d' % count)

    res_l = func(sol, ddict, target_d)
    log.debug('    Residuals: %s' % res_l)

    sol_dict = {'H2O': sol[0], 'CO2': sol[1], 'N2': sol[2], 'S2': sol[3]}
    for i, gas in enumerate(active):
        sol_dict[gas] = sol[4 + i]
    p_d = get_partial_pressures(sol_dict, ddict)

    # Pass the 4-key primary dict (sol_dict), not the expanded p_d:
    # atmosphere_mass and dissolved_mass each call get_partial_pressures
    # internally, so feeding them p_d would re-run gas-phase chemistry
    # on a dict that already contains the secondaries (read but ignored).
    mass_atm_d = atmosphere_mass(sol_dict, ddict)
    mass_int_d = dissolved_mass(sol_dict, ddict)
    _check_melt(mass_int_d, ddict)
    mass_core_d = _core_masses(mass_int_d, ddict)

    # Active noble gases join the reaction-network species and elements in the
    # output schema, so their partial pressures, reservoir masses, mole
    # counts, and atmospheric ratios are reported alongside the CHNOS fields.
    out_species = list(volatile_species) + list(active)
    out_elements = list(element_list_chnos) + list(active)

    # CALLIOPE has no solid-mantle reservoir; every `_kg_solid` field
    # is 0.0 and exists only for schema parity with the downstream
    # PROTEUS hf_row which carries solid/melt/atmosphere splits.
    outdict = {'M_atm': 0.0, 'P_surf': 0.0}
    for s in out_species:
        outdict[s + '_bar'] = 0.0
        outdict[s + '_kg_atm'] = 0.0
        outdict[s + '_kg_liquid'] = 0.0
        outdict[s + '_kg_solid'] = 0.0
        outdict[s + '_kg_total'] = 0.0

        if s in p_d.keys():
            outdict[s + '_bar'] = p_d[s]
            outdict['P_surf'] += outdict[s + '_bar']

    P_surf = outdict['P_surf']
    for s in out_species:
        outdict[s + '_vmr'] = (
            (outdict[s + '_bar'] / P_surf) if P_surf > P_SURF_FLOOR_BAR else 0.0
        )

        if print_result:
            log.info(
                '    %-6s : %-8.2f bar (%.2e VMR)'
                % (s, outdict[s + '_bar'], outdict[s + '_vmr'])
            )

    all = list(out_species)
    all.extend(['H', 'C', 'N', 'S', 'O'])
    for s in all:
        tot_kg = 0.0

        if s in mass_atm_d.keys():
            outdict[s + '_kg_atm'] = mass_atm_d[s]
            tot_kg += mass_atm_d[s]

        if s in mass_int_d.keys():
            outdict[s + '_kg_liquid'] = mass_int_d[s]
            outdict[s + '_kg_solid'] = 0.0
            tot_kg += mass_int_d[s]

        outdict[s + '_kg_total'] = tot_kg

    for s in out_species:
        outdict['M_atm'] += outdict[s + '_kg_atm']

    outdict['atm_kg_per_mol'] = 0.0
    for s in out_species:
        outdict[s + '_mol_atm'] = outdict[s + '_kg_atm'] / molar_mass[s]
        outdict[s + '_mol_solid'] = outdict[s + '_kg_solid'] / molar_mass[s]
        outdict[s + '_mol_liquid'] = outdict[s + '_kg_liquid'] / molar_mass[s]
        outdict[s + '_mol_total'] = (
            outdict[s + '_mol_atm'] + outdict[s + '_mol_solid'] + outdict[s + '_mol_liquid']
        )

        outdict['atm_kg_per_mol'] += outdict[s + '_vmr'] * molar_mass[s]

    for e1 in out_elements:
        for e2 in out_elements:
            if e1 == e2:
                continue
            em1 = outdict[e1 + '_kg_atm']
            em2 = outdict[e2 + '_kg_atm']
            if em2 == 0:
                continue
            outdict['%s/%s_atm' % (e1, e2)] = em1 / em2

    outdict['H_res'] = res_l[0]
    outdict['C_res'] = res_l[1]
    outdict['N_res'] = res_l[2]
    outdict['S_res'] = res_l[3]
    for i, gas in enumerate(active):
        outdict[gas + '_res'] = res_l[4 + i]
    outdict['fallback'] = fell_back
    _check_h2_in_melt(outdict, ddict)
    _add_fugacities(outdict, sol_dict, ddict['fO2_shift_IW'], ddict)
    _add_solubility_mark(outdict, ddict)
    outdict['fO2_model'] = ddict['fO2_model']
    if 'metal_mass' in ddict:
        for el in ('H', 'C', 'N', 'S'):
            outdict[el + '_kg_core'] = mass_core_d.get(el, 0.0)
    if not ddict.keys() & {'_metal_D', '_fO2_search'}:  # else the outer solve warns once
        _warn_above_co2_maximum(outdict['CO2_bar'], ddict)
        _warn_h2_law(outdict, ddict)
        _check_real_gas(outdict, ddict)

    return outdict


# Cold start of the authoritative-O solve: a 1-D search on the offset fO2_shift_IW.
WARM_START_STEP_DEX = 2.0  # step of the walk
WARM_START_MIN_GAP_DEX = 0.25  # smallest gap to a failed offset when halving
WARM_START_LN_O_RTOL = 1.0e-3  # stop on |ln(O / O_target)|, as a fraction of rtol
WARM_START_BRACKET_DEX = 1.0e-8  # stop on the width of the bracket
WARM_START_EXTREMUM = 0.1  # position of an extremum of the O mass [dex], times rtol^0.5
WARM_START_MAX_SOLVES = 40  # buffered solves per search
WARM_START_MAX_SOLVES_REAL = 100  # the same for a real gas: its offsets reach IW+120 at 700 K
WARM_START_NGUESS = 200  # attempts per buffered solve


class _FailedBufferedSolve(RuntimeError):
    """The fixed-fO2 solve of the fO2 search failed at one offset."""


class _NoOffsetHoldsO(RuntimeError):
    """No solve of the whole offset range holds the O budget, without a metal."""


def _warm_start_authoritative_O(target_d, ddict, fO2_hint, solve_kw, rng):
    """Consistent cold start for the authoritative-O solve from a 1-D search in fO2.

    Finds the IW offset ``f`` at which the fixed-fO2 solve ``equilibrium_atmosphere`` of the
    H, C, N, S and active noble-gas budgets holds the O budget,
    ``g(f) = ln(O_kg_total(f) / O_target) = 0``, and returns the pressures of that solve with
    ``f``: one consistent state.

    The search starts at ``fO2_hint`` clipped to ``[FO2_GUESS_MIN, FO2_GUESS_MAX]`` and the
    ceiling; while the solve fails it takes the next nearest start of the window,
    ``WARM_START_STEP_DEX`` apart, on both sides. It steps by ``WARM_START_STEP_DEX`` inside
    ``[FO2_HARD_MIN, _fO2_shift_ceiling]`` until ``g`` changes sign, first to the side where
    the O mass normally approaches the budget, then to the other one: with a metal, the O mass
    can have a minimum in the range, and a budget near it is looked for beside the solved local
    extremum of ``|g|`` that is nearest to 0. At a
    failed step it halves toward the last good offset, down to ``WARM_START_MIN_GAP_DEX``;
    a root between 2 failed steps is not tried. The Illinois method then narrows the bracket
    until ``|g| < WARM_START_LN_O_RTOL * rtol``. At every other stop (no sign change in the
    box, ``WARM_START_MAX_SOLVES`` solves (``WARM_START_MAX_SOLVES_REAL`` for a real gas), a
    bracket ``WARM_START_BRACKET_DEX`` wide, a failed secant point and midpoint) it returns the
    solve whose O mass is nearest to the budget if that closes to ``rtol`` or ``TRUNC_MASS``.
    An offset that failed once is not solved again.

    Parameters
    ----------
    target_d : dict
        Element budgets [kg] with keys 'H', 'C', 'N', 'S', 'O' and each active noble gas.
    ddict : dict
        Coupler options of the authoritative-O call; ``fO2_shift_IW`` is set per evaluation.
    fO2_hint : float
        First offset of the search [log10 units relative to IW].
    solve_kw : dict
        Tolerances, limits and solver choice passed to ``equilibrium_atmosphere``; its ``rtol``
        (default 1e-5, as there) sets the stop on ``g``.
    rng : np.random.Generator or None
        Generator of the draws of the fixed-fO2 solve; None draws from the global state.

    Returns
    -------
    tuple of float
        ``(pH2O, pCO2, pN2, pS2, fO2_shift, p_noble...)`` [bar; fO2_shift in log10 units],
        with fugacities in place of the pressures for ``gas_model`` 'real'.

    Raises
    ------
    _NoOffsetHoldsO
        If every solve from end to end of the offset range holds more O than the budget, or
        less. The solves are samples, so this is no proof; the caller ends without random draws.
    RuntimeError
        The same with a metal, where O(f) can turn between 2 samples; if no start in the window
        gives a solve; or if the search stops (see above) with the O mass of every solve
        outside the tolerance of the budget.
    """
    active = _active_noble(ddict)
    buffered_target = {el: target_d[el] for el in ('H', 'C', 'N', 'S') + active}
    ceiling = _fO2_shift_ceiling(ddict)
    rtol = solve_kw.get('rtol', 1.0e-5)
    ln_tol = WARM_START_LN_O_RTOL * rtol
    o_tol = max(rtol * target_d['O'], TRUNC_MASS)
    most = WARM_START_MAX_SOLVES_REAL if _is_real(ddict) else WARM_START_MAX_SOLVES
    failed, solved, best = {}, {}, [np.inf, None]

    def ln_ratio(f):
        key = round(f, 12)  # a walk back to an offset can differ from it in the last bits
        if key in solved:
            return solved[key]
        if key not in failed:
            if len(solved) + len(failed) >= most:
                raise RuntimeError('fO2_shift search stopped at %d buffered solves' % most)
            try:
                o_kg, x = buffered(f)
            except (RuntimeError, ArithmeticError, ValueError) as exc:
                failed[key] = exc
            else:
                miss = abs(o_kg - target_d['O'])
                if miss < best[0]:
                    best[:] = miss, x
                g = np.log(o_kg / target_d['O']) if target_d['O'] > 0.0 else np.inf
                solved[key] = float(g), x
                return solved[key]
        raise _FailedBufferedSolve(
            'fixed-fO2 solve failed at %.3f: %s' % (f, failed[key])
        ) from failed[key]

    def buffered(f):
        out = equilibrium_atmosphere(
            buffered_target,
            {**ddict, 'fO2_shift_IW': f, '_fO2_search': True},
            rng=rng,
            **solve_kw,
        )
        if out.get('fallback'):
            raise RuntimeError('fixed-fO2 solve does not close every element at %.3f' % f)
        if not out['O_kg_total'] > 0.0:
            raise RuntimeError('fixed-fO2 solve holds no O at fO2_shift = %.3f' % f)
        x = tuple(_solver_unknowns(out, ddict).values())
        x = x[:4] + (f,) + x[4:]
        if not np.all(np.isfinite(x + (out['O_kg_total'],))):
            raise RuntimeError('fixed-fO2 solve gives a non-finite result at %.3f' % f)
        return out['O_kg_total'], x

    def closes(g):
        return abs(g) < ln_tol

    def walk(a, va, step):
        """Bracket ``(a, g(a), b, g(b), x(b))`` of a root on the side of ``step``, or None."""
        b, near = a, None
        while (nb := float(np.clip(b + step, FO2_HARD_MIN, ceiling))) != b:
            b = nb
            try:
                vb, xb = ln_ratio(b)
            except _FailedBufferedSolve:
                near = b if near is None else near
                # Halve between the last good offset a and the nearest failed one.
                while abs(near - a) > WARM_START_MIN_GAP_DEX:
                    c = 0.5 * (a + near)
                    try:
                        vc, xc = ln_ratio(c)
                    except _FailedBufferedSolve:
                        near = c
                        continue
                    if closes(vc) or va * vc < 0.0:
                        return a, va, c, vc, xc
                    a, va = c, vc
                continue
            if closes(vb) or va * vb < 0.0:
                return a, va, b, vb, xb
            a, va, near = b, vb, None
        return None

    def around_extremum():
        """Bracket of a root beside the extremum of ``g`` nearest to 0 between 3 steps, or None.

        A root can lie on each side; the side with the solve closest to the budget is taken.
        """
        f = sorted(solved)
        g = [abs(solved[k][0]) for k in f]
        turns = [i for i in range(1, len(f) - 1) if g[i - 1] > g[i] <= g[i + 1]]
        if not turns:
            return None
        i = min(turns, key=g.__getitem__)
        sign = np.sign(solved[f[i]][0])
        b = opt.minimize_scalar(
            lambda c: sign * ln_ratio(c)[0],
            bounds=(f[i - 1], f[i + 1]),
            method='bounded',
            options={'xatol': WARM_START_EXTREMUM * rtol**0.5},
        ).x
        vb, xb = ln_ratio(b)
        far = sorted(k for k in solved if solved[k][0] * sign > 0.0)
        n = int(np.searchsorted(far, b))
        a = min(far[max(n - 1, 0) : n + 1], key=lambda k: abs(solved[k][0]))
        va = solved[a][0]
        return (a, va, b, vb, xb) if closes(vb) or va * vb < 0.0 else None

    def no_offset():
        """The error of a range without a sign change of ``g``."""
        f = best[1][4]
        held = 'more' if solved[round(f, 12)][0] > 0.0 else 'less'
        last = '; last failed solve: %s' % list(failed.values())[-1] if failed else ''
        # the C share of a metal changes with the offset, so O(f) can turn between 2 samples
        error = RuntimeError if failed or '_metal_D' in ddict else _NoOffsetHoldsO
        top = f' (O2 at the limit of {real_gas.P_LIMIT:.0e} bar)' if _is_real(ddict) else ''
        return error(
            'no state found that holds the O budget of %.3g kg between IW%+.0f and IW%+.1f%s: gas '
            'and melt hold %s O at each of the %d solved offsets, the nearest at IW%+.6f%s'
            % (target_d['O'], FO2_HARD_MIN, ceiling, top, held, len(solved), f, last)
        )

    def search():
        window = FO2_GUESS_MIN, min(FO2_GUESS_MAX, ceiling)
        hint = float(np.clip(fO2_hint, *window))
        n = math.ceil((FO2_GUESS_MAX - FO2_GUESS_MIN) / WARM_START_STEP_DEX)
        steps = WARM_START_STEP_DEX * np.arange(-n, n + 1)
        starts = sorted(np.unique(np.clip(hint + steps, *window)), key=lambda f: abs(f - hint))
        for a in map(float, starts):
            try:
                va, xa = ln_ratio(a)
                break
            except _FailedBufferedSolve as exc:
                last = exc
        else:
            raise RuntimeError(
                'no fixed-fO2 solve at the start offsets %.0f to %.0f (last: %s)'
                % (*window, last)
            )
        if closes(va):
            return xa
        up = WARM_START_STEP_DEX if va < 0.0 else -WARM_START_STEP_DEX
        bracket = walk(a, va, up) or walk(a, va, -up) or around_extremum()
        if bracket is None:
            raise no_offset()
        a, va, b, vb, xb = bracket
        if closes(vb):
            return xb
        side = 0
        while abs(b - a) > WARM_START_BRACKET_DEX:
            c = (a * vb - b * va) / (vb - va)
            try:
                vc, xc = ln_ratio(c)
            except _FailedBufferedSolve:
                c = 0.5 * (a + b)
                vc, xc = ln_ratio(c)
            if closes(vc):
                return xc
            if vc * va > 0.0:
                a, va = c, vc
                vb = 0.5 * vb if side == -1 else vb
                side = -1
            else:
                b, vb = c, vc
                va = 0.5 * va if side == 1 else va
                side = 1
        raise RuntimeError(
            'fO2_shift search: the bracket is %.0e dex wide and O misses the budget by %.1e kg'
            % (WARM_START_BRACKET_DEX, best[0])
        )

    try:
        return search()
    except RuntimeError:  # every stop before |g| < ln_tol
        if best[0] <= o_tol:
            return best[1]
        raise


def _o_budget_conditioning(sol, ddict, target_d):
    """Sensitivity of the O budget to the IW offset, and to the other budgets, at the root.

    With ``G(p, f) = M(p, f) - M_target = 0`` the H, C, N, S (and noble gas) balances and
    ``O(p, f)`` the O mass, the implicit function theorem gives
    ``dO/df = dO/df|_p - dO/dp (dG/dp)^-1 dG/df`` at fixed budgets, and
    ``dO/dM_e = (dO/dp (dG/dp)^-1)_e`` at fixed ``f``. The partial derivatives are central
    differences of ``func_authoritative_O`` at the root: a relative step of 1e-6 in each
    pressure and 1e-5 in ``f``. A pressure that is zero (a species left out) is held at 0
    together with its balance.

    Parameters
    ----------
    sol : array_like
        Root of ``func_authoritative_O`` [bar, log10 units].
    ddict : dict
        Coupler options of the solve.
    target_d : dict
        Element budgets [kg].

    Returns
    -------
    tuple of float
        ``d ln O / d log10 fO2`` and ``sum_e |d ln O / d ln M_e|`` over the other budgets
        [dimensionless]; NaN if ``dG/dp`` is singular or the O budget is 0.
    """
    if not target_d['O'] > 0.0:
        return float('nan'), float('nan')
    x = np.asarray(sol, dtype=float)
    n = len(x)
    keep = [i for i in range(n) if i != 4 and x[i] != 0.0]
    jac = np.zeros((n, n))
    for j in keep + [4]:
        h = 1e-5 if j == 4 else 1e-6 * abs(x[j])
        xp, xm = x.copy(), x.copy()
        xp[j] += h
        xm[j] -= h
        fp = np.asarray(func_authoritative_O(xp, ddict, target_d))
        fm = np.asarray(func_authoritative_O(xm, ddict, target_d))
        jac[:, j] = (fp - fm) / (2.0 * h)
    a = jac[np.ix_(keep, keep)]
    try:
        dp_df = np.linalg.solve(a, jac[keep, 4])
        dO_dm = np.linalg.solve(a.T, jac[4, keep])
    except np.linalg.LinAlgError:
        return float('nan'), float('nan')
    dO_df = jac[4, 4] - jac[4, keep] @ dp_df
    elems = ['H', 'C', 'N', 'S', 'O'] + list(_active_noble(ddict))
    m = np.array([target_d[elems[i]] for i in keep])
    return float(dO_df / target_d['O']), float(np.sum(np.abs(dO_dm * m)) / target_d['O'])


def equilibrium_atmosphere_authoritative_O(
    target_d,
    ddict,
    fO2_hint=4.0,
    hide_warnings=True,
    rtol=1e-5,
    atol=1e10,
    xtol=1e-8,
    p_guess=None,
    nsolve=1500,
    nguess=7500,
    print_result=True,
    opt_solver=True,
    random_seed=None,
    p_guess_max=P_GUESS_MAX_BAR,
    fO2_model=None,
):
    """Solve for partial pressures AND fO2 given total elemental masses including O.

    Authoritative-oxygen solver mode. Unlike ``equilibrium_atmosphere``
    (which takes fO2 as a config input via ``ddict['fO2_shift_IW']``),
    this entry point treats fO2 as a fifth unknown and solves a 5x5
    nonlinear mass-balance system. The user supplies a target O mass
    alongside H/C/N/S, and the solver returns the partial pressures
    plus the IW-buffer offset (``fO2_shift_derived``) that produces
    that equilibrium.

    Use this when the science model declares atmospheric+dissolved O
    as a budget (e.g. mantle FeO inventory, or whole-planet O accounting
    where atmospheric escape and ingassing debit the same O reservoir).
    For the legacy mode where fO2 is buffered to a user-specified IW
    offset and O is derived, use ``equilibrium_atmosphere`` instead.

    Parameters
    ----------
    target_d : dict
        Target elemental mass inventories [kg]. MUST contain the keys
        ``'H'``, ``'C'``, ``'N'``, ``'S'``, ``'O'``. Missing ``'O'``
        raises ``KeyError``.
    ddict : dict
        Coupler options dict (planet, magma state, inclusion flags).
        ``ddict['fO2_shift_IW']`` is IGNORED by this entry point; the
        value is treated as a solver unknown initialised from
        ``fO2_hint`` instead. With ``metal_mass`` > 0 [kg] the solve adds a
        metal reservoir; its O comes from the silicate FeO and stays out of
        the O budget (docs page 'Metal reservoir and partition file').
        ``solubility_H2`` names the law of the H2 in the melt, one of ``H2_LAWS`` (default
        'none'). ``gas_model`` is 'ideal' (default) or 'real' (``calliope.real_gas``).
        ``solubility_laws`` is 'partial_pressure' (default), 'linear' or, with a real gas,
        'paper' (``calliope.paper_laws``); with 'paper', ``solubility_H2O`` is one of
        ``paper_laws.H2O_LAWS``.
    fO2_hint : float, default 4.0
        Initial guess for the IW-buffer offset (log10 units). The fO2 search of a
        cold start begins at the hint clipped to [-6, +8]; a random first attempt
        starts at the hint; the random restarts redraw from Uniform(-6, +8).
        Typical PROTEUS values lie in [-4, +6].
    hide_warnings : bool, default True
        Hide floating point runtime warnings of `scipy` and `numpy` for poor guesses.
    rtol : float, default 1e-5
        Relative tolerance for mass conservation.
    atol : float, default 1e10
        Absolute tolerance for mass conservation [kg].
    xtol : float, default 1e-8
        Relative tolerance for fsolve.
    p_guess : dict or None, default None
        Initial guess for primary-species partial pressures [bar]. Keys
        must include ``'H2O'``, ``'CO2'``, ``'N2'``, ``'S2'``; the
        optional key ``'fO2_shift_IW'`` overrides ``fO2_hint`` for the
        starting guess. The fO2 search (see Notes) gives the second attempt if the
        first fails. If the state found from the guess lies above the maximum of a
        carbon solubility law, the state of the search replaces it when its total
        pressure is lower. With ``gas_model`` 'real', give the partial pressures of all
        gases, as for ``equilibrium_atmosphere``. Non-dict raises TypeError; missing
        required keys or non-finite values raise ValueError.
    nsolve : int, default 1500
        Maximum number of inner-solver iterations per attempt.
    nguess : int, default 7500
        Maximum number of attempts of the five-unknown solve before giving up. Each
        fixed-fO2 solve of the fO2 search has its own limit, ``WARM_START_NGUESS``.
    print_result : bool, default True
        If True, log final outgassed partial pressures and derived
        fO2 at INFO level.
    opt_solver : bool, default True
        If True, alternate between fsolve and trust-constr on each
        restart from a random draw so a basin one solver cannot escape
        gets a chance from the other. The fO2 search and the attempt from
        its start use fsolve only.
    random_seed : int or None, default None
        Seed for the random restarts, those of the fixed-fO2 solves of the
        fO2 search included; the start in ln(p) does not use it. ``None`` uses the
        global ``np.random`` state (non-deterministic). An integer seed makes
        solver outcomes reproducible across calls, which is required
        for regression testing and for diffing two runs.
    p_guess_max : float, default ``P_GUESS_MAX_BAR``
        Upper bound [bar] of the random pressure draws. Sets
        where the cold start samples within the fixed ``P_CEILING_BAR`` solver
        box; it does not raise the maximum pressure the solver can accept, so a
        surface pressure above the box stays out of reach. Must be finite and
        >= ``P_GUESS_MIN_BAR``.
    fO2_model : str or None, default None
        IW buffer that ``fO2_shift_derived`` is referenced to: one of ``FO2_MODELS``
        ('hirschmann', 'fischer', 'oneill', 'sastre27'). A solve evaluates the buffer
        at the 1 bar reference, where 'sastre27' equals 'hirschmann', so these 2 names
        give the same solve. Sets the O2 partial pressure,
        the modified equilibrium constants and the S2 solubility. The
        Dasgupta N2 solubility takes the shift itself as its Delta-IW on
        any buffer, so it is not converted. ``None`` uses
        ``ddict['fO2_model']`` if present, else ``DEFAULT_FO2_MODEL``. A
        value that contradicts ``ddict['fO2_model']``, or an unknown name,
        raises ValueError.

    Returns
    -------
    partial_pressures : dict
        Volatile partial pressures [bar] keyed ``<species>_bar``, plus
        per-species reservoir masses [kg], elemental totals, residuals,
        and atmospheric diagnostics, as ``equilibrium_atmosphere`` returns
        except ``fallback``. Four additions relative to
        ``equilibrium_atmosphere``:

        - ``fO2_shift_derived`` : float
            The IW-buffer offset the solver converged to. Equals
            ``fO2_hint`` only if the hint happened to be the
            self-consistent value.
        - ``O_res`` : float
            5th residual (O mass-balance), in kg. Pairs with the
            existing ``H_res``/``C_res``/``N_res``/``S_res`` keys.
        - ``dlnO_dlog10fO2`` : float
            Sensitivity of the O budget to the derived offset at fixed H, C, N
            and S budgets, ``d ln O / d log10 fO2`` [dimensionless]. Small in
            cool, oxidised states, where nearly all O sits in H2O, CO2 and SO2.
            NaN if it cannot be computed. With a metal reservoir, at the metal
            partition of the last inner solve.
        - ``fO2_shift_uncertainty`` : float
            ``rtol (1 + sum_e |d ln O / d ln M_e|) / |dlnO_dlog10fO2|`` [dex], the
            sum over the other budgets (noble gases included) at fixed offset: the
            first-order change of the derived offset that the acceptance tolerance
            ``rtol`` on all budgets allows. It bounds the offset that the budgets
            fix, not the error of the returned root, which fsolve usually takes
            far below the tolerance. Where nearly all O sits in H2O, CO2 and SO2
            the sum is close to 1. It ignores the ``TRUNC_MASS`` floor (10 kg).
            Infinite if the sensitivity is 0 or NaN, or the sum is NaN.

        As in ``equilibrium_atmosphere``, ``fO2_model`` names the IW buffer
        that ``fO2_shift_derived`` is referenced to, at 1 bar, ``gas_model`` 'real' adds
        the fugacities and ``P_mark``, and ``solubility_laws`` 'paper' adds
        ``solubility_mark``.

    Raises
    ------
    KeyError
        If ``target_d`` is missing the ``'O'`` key.
    TypeError, ValueError
        If ``p_guess``, ``solubility_H2``, ``gas_model`` or ``solubility_laws`` fails
        validation (same contract as ``equilibrium_atmosphere``).
    RuntimeError
        If the search finds no state that holds the O budget from ``FO2_HARD_MIN`` to the
        offset of ``P_CEILING_BAR`` of O2, or if no attempt of ``nguess`` converges, as with
        a metal, where the draws follow a search without a state; the message then
        includes the final pressures and fO2_shift attempt for diagnosis. Also if the H2 of
        the melt fails a check of ``_check_h2_in_melt``, if ``P_surf`` is above
        ``real_gas.P_LIMIT`` with ``gas_model`` 'real', or if a dissolved mass is negative or
        infinite with ``solubility_laws`` 'paper'.

    Notes
    -----
    Cold start. Without ``p_guess`` the first attempt starts from the offset at
    which the fixed-fO2 solve of the H, C, N, S and active noble-gas budgets holds
    the O budget (``_warm_start_authoritative_O``). If
    fsolve does not converge from the search start but the start itself passes
    the per-element test, the start is the root. If the search fails, the
    attempts start from random draws.

    Mathematical model. The four existing mass-balance equations for
    H/C/N/S are extended with a fifth for O. The four primary
    partial pressures (H2O, CO2, N2, S2) are joined by fO2_shift as a
    fifth unknown. All seven derived partial pressures (H2, CO, CH4,
    NH3, O2, SO2, H2S) and the two fO2-coupled solubility laws (N2
    Dasgupta, S2 Gaillard) consume fO2_shift through the same
    physics functions ``_get_partial_pressures``, ``_atmosphere_mass``,
    ``_dissolved_mass`` that ``equilibrium_atmosphere`` uses.

    Examples
    --------
    Reproducing an equilibrium_atmosphere result through the new mode:

    >>> # First, run the legacy mode at fO2_shift_IW = +4
    >>> ddict = {..., 'fO2_shift_IW': 4.0}
    >>> out_legacy = equilibrium_atmosphere(target_d_HCNS, ddict)
    >>> # Then, run the new mode with the implied O budget
    >>> target_d_HCNSO = dict(target_d_HCNS,
    ...                      O=out_legacy['O_kg_total'])
    >>> out_new = equilibrium_atmosphere_authoritative_O(
    ...     target_d_HCNSO, ddict, fO2_hint=4.0)
    >>> abs(out_new['fO2_shift_derived'] - 4.0) < 0.01  # round-trip
    True
    """
    ddict = _with_fO2_model(ddict, fO2_model)
    ddict = _with_h2_law(ddict)
    _solubility_laws(ddict)
    p_max = np.inf if _is_real(ddict) else P_CEILING_BAR  # bar; P_LIMIT ends a real gas

    if 'metal_mass' in ddict and '_metal_D' not in ddict:
        check_metal_fields(ddict)
    if ddict.get('metal_mass', 0.0) > 0 and '_metal_D' not in ddict:
        kwargs = dict(
            fO2_hint=fO2_hint,
            hide_warnings=hide_warnings,
            rtol=rtol,
            atol=atol,
            xtol=xtol,
            p_guess=p_guess,
            nsolve=nsolve,
            nguess=nguess,
            print_result=print_result,
            opt_solver=opt_solver,
            random_seed=random_seed,
            p_guess_max=p_guess_max,
        )
        out = _with_metal(
            equilibrium_atmosphere_authoritative_O, target_d, ddict, kwargs, o_budget=True
        )
        _warn_above_co2_maximum(out['CO2_bar'], ddict)
        _warn_h2_law(out, ddict)
        _check_real_gas(out, ddict)
        return out

    # Active noble gases are appended after the O residual, so the residual
    # (and target) order is H, C, N, S, O, then each active noble gas.
    active = _active_noble(ddict)
    required_elements = ('H', 'C', 'N', 'S', 'O') + active

    # Contract check: every required element key must be present, finite,
    # and non-negative. A missing key raises KeyError (matching the legacy
    # "target_d must include 'O'" message). Non-finite or negative values
    # are user-error and raise ValueError before the solver wastes effort.
    missing = [e for e in required_elements if e not in target_d]
    if missing:
        raise KeyError(
            'target_d is missing required element keys: %s. '
            'Authoritative-O mode requires all of %s. Got keys: %s'
            % (missing, list(required_elements), sorted(target_d.keys()))
        )
    fO2_hint = _as_float(fO2_hint, 'fO2_hint')
    names = ('H2O', 'CO2', 'N2', 'S2', 'fO2_shift_IW') + active
    target_d, guess = _checked_inputs(
        target_d, required_elements, p_guess, names, fO2_shift_IW=fO2_hint
    )

    # Validate fO2_hint and the planet/state parameters consumed from
    # ddict by the residual chain. The solver evaluates the residual at
    # arbitrarily wild trial points, so it cannot recover from a bad
    # entry value; failing fast here gives a useful error rather than
    # a ZeroDivisionError from deep inside the chemistry path.
    if not (FO2_HARD_MIN <= fO2_hint <= FO2_HARD_MAX):
        raise ValueError(
            'fO2_hint=%.3f is outside the solver bounds [%+g, %+g]. '
            'Pick a value in [%+g, %+g] for physically realistic mantle '
            'redox states.'
            % (fO2_hint, FO2_HARD_MIN, FO2_HARD_MAX, FO2_GUESS_MIN, FO2_GUESS_MAX)
        )

    for required_ddict_key in ('M_mantle', 'Phi_global', 'T_magma', 'gravity', 'radius'):
        if required_ddict_key not in ddict:
            raise KeyError(
                'ddict is missing required key %r. Authoritative-O mode '
                'requires M_mantle, Phi_global, T_magma, gravity, radius.' % required_ddict_key
            )

    M_mantle = ddict['M_mantle']
    if not (np.isfinite(M_mantle) and M_mantle > 0):
        raise ValueError("ddict['M_mantle']=%r must be a positive finite mass [kg]." % M_mantle)

    Phi_global = ddict['Phi_global']
    if not (np.isfinite(Phi_global) and 0.0 <= Phi_global <= 1.0):
        raise ValueError(
            "ddict['Phi_global']=%r must lie in [0, 1] (melt mass fraction)." % Phi_global
        )

    T_magma = ddict['T_magma']
    if not (np.isfinite(T_magma) and T_magma > 0):
        raise ValueError(
            "ddict['T_magma']=%r must be a positive finite temperature [K]." % T_magma
        )

    if nguess < 1:
        raise ValueError('nguess must be >= 1, got %d.' % nguess)
    if nsolve < 1:
        raise ValueError('nsolve must be >= 1, got %d.' % nsolve)
    _check_guess_ceiling(p_guess_max)
    guess = _guess_as_unknowns(guess, names, p_guess, ddict)

    # Random restarts: a generator of their own with a seed, else the global np.random state.
    rng = np.random.default_rng(random_seed) if random_seed is not None else None

    if print_result:
        log.info(
            'Solving for equilibrium partial pressures + fO2_shift '
            '(authoritative-O mode, fO2_hint=%.2f)',
            fO2_hint,
        )
    log.debug('    target masses: %s', target_d)

    # Bounds of [pH2O, pCO2, pN2, pS2, fO2_shift, p_noble...]: pressures in bar as in
    # equilibrium_atmosphere, fO2_shift (index 4) in log10 units and wider than its draws.
    noble_pressure_idx = list(range(5, 5 + len(active)))
    lb = [0.0, 0.0, 0.0, 0.0, FO2_HARD_MIN] + [0.0] * len(active)
    ceiling = _fO2_shift_ceiling(ddict)
    ub = [p_max] * 4 + [ceiling] + [p_max] * len(active)

    solve_kw = dict(
        hide_warnings=hide_warnings,
        rtol=rtol,
        atol=atol,
        xtol=xtol,
        nsolve=nsolve,
        nguess=WARM_START_NGUESS,
        print_result=False,
        opt_solver=False,  # trust-constr in each of up to 40 buffered solves costs ~1 min
        p_guess_max=p_guess_max,
    )

    def search():
        """First attempt from the fO2 search, or None (logged) if the search fails."""
        with warnings.catch_warnings():
            if hide_warnings:
                warnings.filterwarnings('ignore', category=RuntimeWarning)
                warnings.filterwarnings('ignore', category=UserWarning)
            try:
                return _warm_start_authoritative_O(target_d, ddict, fO2_hint, solve_kw, rng)
            except _NoOffsetHoldsO:
                raise
            except (RuntimeError, ArithmeticError, ValueError) as exc:
                log.warning('fO2 search for a consistent start failed (%s); random draws', exc)
                return None

    def random_start(restart):
        """Unknowns of a random draw of the pressures of the primaries, and of the offset."""
        draw = get_initial_pressures_with_fO2(
            target_d,
            fO2_hint,
            restart=restart,
            rng=rng,
            p_guess_max=p_guess_max,
            n_extra=len(active),
        )
        return _guess_as_unknowns(draw, names, dict(zip(names, draw)), ddict)

    # A cold start searches first; a given guess searches once its first attempt fails.
    searched = guess is None
    x_warm = search() if searched else None
    if x_warm is not None:
        x0 = x_warm
    elif guess is None:
        x0 = random_start(restart=False)
    else:
        x0 = guess
        # Match the legacy ub-collapse for tiny pressure guesses so
        # trust-constr does not wander in a degenerate slot. fO2 bound
        # (index 4) stays at the wide range; the noble gas pressure slots
        # collapse like the CHNOS pressures.
        ub_collapsed = list(ub)
        for i in [0, 1, 2, 3] + noble_pressure_idx:
            keep = x0[i] > 1e-10 or _is_real(ddict)
            ub_collapsed[i] = ub_collapsed[i] if keep else 1.0
        ub = ub_collapsed

    bounds = opt.Bounds(lb=lb, ub=ub)

    # Per-element tolerance: each residual must satisfy
    # ``|res_i| <= max(target_i * rtol, TRUNC_MASS)``. The gate is
    # relative per element, so mass closure is judged against each
    # element's own budget rather than the largest. The absolute floor is
    # the small TRUNC_MASS noise level (10 kg) so a near-zero target does
    # not demand an exactly-zero residual. The floor is deliberately not
    # tied to ``atol`` (the planetary negligible-mass threshold, ~1e16
    # kg), which would dominate the relative gate on small-budget
    # elements such as N and let multi-percent closure errors pass there.
    target_vec = np.array([target_d[e] for e in required_elements])
    elem_tolerance = np.maximum(target_vec * rtol, TRUNC_MASS)
    log.debug('Per-element tolerance: %s kg', elem_tolerance.tolist())
    p_idx = [0, 1, 2, 3] + noble_pressure_idx
    primaries = ('H2O', 'CO2', 'N2', 'S2') + active
    elements = ('H', 'C', 'N', 'S') + active
    absent = [i for i, e in zip(p_idx, elements) if target_d[e] == 0.0]

    def gases(x):
        return _get_partial_pressures(dict(zip(primaries, x[p_idx])), x[4], ddict)

    def checked(x):
        """State and |residual| [kg] of a candidate that closes every element, or None."""
        if not FO2_HARD_MIN <= x[4] <= ceiling + 1.0e-6:  # fsolve ignores `bounds`
            log.debug('Root refused: fO2_shift %.3f is outside the range', x[4])
            return None
        return _checked_state(
            x,
            p_idx,
            absent,
            lambda x: func_authoritative_O(x, ddict, target_d),
            lambda r: np.all(r <= elem_tolerance),
            gases,
            p_max,
        )

    # `sol` initialised to a sentinel so the post-loop RuntimeError path
    # can format the final attempt even if every iteration crashed
    # before `sol` was assigned. `success` starts False so an early
    # break from a 0-iteration loop (already rejected by the nguess>=1
    # validator above, but a defensive belt) raises RuntimeError rather
    # than UnboundLocalError.
    sol = np.array(x0, dtype=float)
    success = False
    count = 0

    with warnings.catch_warnings():
        if hide_warnings:
            warnings.filterwarnings('ignore', category=RuntimeWarning)
            warnings.filterwarnings('ignore', category=UserWarning)

        solver: int = 0
        for count in range(nguess):
            # An arithmetic error of the residual at a trial point (overflow, division by
            # zero) is a failed attempt, so the restart loop goes on.
            try:
                if solver == 0:
                    sol, _, ier, _ = opt.fsolve(
                        func_authoritative_O,
                        x0,
                        args=(ddict, target_d),
                        maxfev=nsolve,
                        xtol=xtol,
                        full_output=True,
                    )
                    success = bool(ier == 1)
                else:
                    result = opt.minimize(
                        obj_authoritative_O,
                        x0,
                        args=(ddict, target_d),
                        method='trust-constr',
                        bounds=bounds,
                        options={'maxiter': nsolve, 'xtol': xtol},
                    )
                    success = result.success
                    sol = result.x
            except (ArithmeticError, ValueError) as exc:
                log.debug(
                    'Solver attempt %d (method=%s) raised %s: %s; restarting',
                    count,
                    'fsolve' if solver == 0 else 'trust-constr',
                    type(exc).__name__,
                    exc,
                )
                success = False

            # The solver's root and the search start it came from pass the same rules.
            found = _best_candidate(checked, elem_tolerance, sol if success else None, x_warm)
            success = found is not None
            if success:
                sol = found[0]

            if not success and searched:  # the good starts are used
                _check_budget_weight({e: target_d[e] for e in required_elements}, ddict)
            if success or count == nguess - 1:
                break

            # Restart: from the search start with fsolve if it has not run yet, else from a
            # random draw (log-uniform pressures, fO2 from Uniform(-6, +8)), alternating solvers.
            x_warm = None if searched else search()
            searched = True
            if x_warm is not None:
                x0, solver = x_warm, 0
            else:
                x0 = random_start(restart=True)
                solver = 1 - solver if opt_solver else solver

        # A guess can lead to the higher of 2 roots: the state of the search replaces it if its
        # pressure is lower, since the search can end at another offset of the same O mass.
        pin = dict(zip(primaries, np.asarray(sol)[p_idx]))
        if success and not searched and _above_carbon_maximum(pin, sol[4], ddict):
            try:
                low = _best_candidate(checked, elem_tolerance, search())
            except _NoOffsetHoldsO:
                low = None
            sol = _of_lower_pressure(low, sol, gases)

    if not success:
        raise RuntimeError(
            'Could not find solution for volatile abundances + fO2 under '
            'authoritative-O mode (max attempts: %d). '
            'Final attempt: pH2O=%.3e bar, pCO2=%.3e bar, pN2=%.3e bar, '
            'pS2=%.3e bar, fO2_shift=%.3f. '
            'Either the target O budget is outside the physically '
            'reachable range at this (H, C, N, S, T_magma), or the '
            'chemistry has a non-monotonic region the solver could not '
            'escape. Consider adjusting fO2_hint or the target masses.'
            % (nguess, sol[0], sol[1], sol[2], sol[3], sol[4])
        )

    log.debug('    Initial guess attempt number = %d', count)

    res_l = func_authoritative_O(sol, ddict, target_d)
    log.debug('    Residuals: %s', res_l)
    log.debug('    Derived fO2_shift: %.4f', sol[4])

    sol_dict = {'H2O': sol[0], 'CO2': sol[1], 'N2': sol[2], 'S2': sol[3]}
    for i, gas in enumerate(active):
        sol_dict[gas] = sol[5 + i]
    fO2_derived = sol[4]
    p_d = _get_partial_pressures(sol_dict, fO2_derived, ddict)

    mass_atm_d = _atmosphere_mass(sol_dict, fO2_derived, ddict)
    mass_int_d = _dissolved_mass(sol_dict, fO2_derived, ddict)
    _check_melt(mass_int_d, ddict)

    # Output: the keys of equilibrium_atmosphere (active noble gases included) plus
    # fO2_shift_derived, O_res, dlnO_dlog10fO2 and fO2_shift_uncertainty.
    out_species = list(volatile_species) + list(active)
    out_elements = list(element_list_chnos) + list(active)

    outdict = {'M_atm': 0.0, 'P_surf': 0.0}
    for s in out_species:
        outdict[s + '_bar'] = 0.0
        outdict[s + '_kg_atm'] = 0.0
        outdict[s + '_kg_liquid'] = 0.0
        outdict[s + '_kg_solid'] = 0.0
        outdict[s + '_kg_total'] = 0.0

        if s in p_d.keys():
            outdict[s + '_bar'] = p_d[s]
            outdict['P_surf'] += outdict[s + '_bar']

    P_surf = outdict['P_surf']
    for s in out_species:
        outdict[s + '_vmr'] = (
            (outdict[s + '_bar'] / P_surf) if P_surf > P_SURF_FLOOR_BAR else 0.0
        )

        if print_result:
            log.info(
                '    %-6s : %-8.2f bar (%.2e VMR)',
                s,
                outdict[s + '_bar'],
                outdict[s + '_vmr'],
            )

    all_keys = list(out_species)
    all_keys.extend(['H', 'C', 'N', 'S', 'O'])
    for s in all_keys:
        tot_kg = 0.0

        if s in mass_atm_d.keys():
            outdict[s + '_kg_atm'] = mass_atm_d[s]
            tot_kg += mass_atm_d[s]

        if s in mass_int_d.keys():
            outdict[s + '_kg_liquid'] = mass_int_d[s]
            outdict[s + '_kg_solid'] = 0.0
            tot_kg += mass_int_d[s]

        outdict[s + '_kg_total'] = tot_kg

    for s in out_species:
        outdict['M_atm'] += outdict[s + '_kg_atm']

    outdict['atm_kg_per_mol'] = 0.0
    for s in out_species:
        outdict[s + '_mol_atm'] = outdict[s + '_kg_atm'] / molar_mass[s]
        outdict[s + '_mol_solid'] = outdict[s + '_kg_solid'] / molar_mass[s]
        outdict[s + '_mol_liquid'] = outdict[s + '_kg_liquid'] / molar_mass[s]
        outdict[s + '_mol_total'] = (
            outdict[s + '_mol_atm'] + outdict[s + '_mol_solid'] + outdict[s + '_mol_liquid']
        )

        outdict['atm_kg_per_mol'] += outdict[s + '_vmr'] * molar_mass[s]

    for e1 in out_elements:
        for e2 in out_elements:
            if e1 == e2:
                continue
            em1 = outdict[e1 + '_kg_atm']
            em2 = outdict[e2 + '_kg_atm']
            if em2 == 0:
                continue
            outdict['%s/%s_atm' % (e1, e2)] = em1 / em2

    outdict['H_res'] = res_l[0]
    outdict['C_res'] = res_l[1]
    outdict['N_res'] = res_l[2]
    outdict['S_res'] = res_l[3]
    outdict['O_res'] = res_l[4]
    for i, gas in enumerate(active):
        outdict[gas + '_res'] = res_l[5 + i]
    outdict['fO2_shift_derived'] = fO2_derived
    _check_h2_in_melt(outdict, ddict)
    _add_fugacities(outdict, sol_dict, fO2_derived, ddict)
    _add_solubility_mark(outdict, ddict)
    with warnings.catch_warnings():
        if hide_warnings:
            warnings.filterwarnings('ignore', category=RuntimeWarning)
        try:
            slope, coupling = _o_budget_conditioning(sol, ddict, target_d)
        except (ArithmeticError, ValueError) as exc:
            log.debug('O budget conditioning failed (%s)', exc)
            slope = coupling = float('nan')
    outdict['dlnO_dlog10fO2'] = slope
    bound = rtol * (1.0 + coupling) / abs(slope) if abs(slope) > 0.0 else float('inf')
    outdict['fO2_shift_uncertainty'] = float('inf') if np.isnan(bound) else bound
    outdict['fO2_model'] = ddict['fO2_model']
    if 'metal_mass' in ddict:
        mass_core_d = _core_masses(mass_int_d, ddict)
        for el in ('H', 'C', 'N', 'S'):
            outdict[el + '_kg_core'] = mass_core_d.get(el, 0.0)

    if print_result:
        log.info('    Derived fO2_shift = %.4f (hint was %.4f)', fO2_derived, fO2_hint)

    if '_metal_D' not in ddict:  # else the outer solve warns once
        _warn_above_co2_maximum(outdict['CO2_bar'], ddict)
        _warn_h2_law(outdict, ddict)
        _check_real_gas(outdict, ddict)

    return outdict


def _with_metal(solve, target_d, ddict, kwargs, o_budget=False):
    """Solve with a metal reservoir: fixed point on the metal composition.

    Each pass evaluates the mass-basis D of H, C, N and S on the metal and melt of the
    previous pass with the O and Si of this pass (``metal.mass_D``), solves at those fixed
    D, and takes the new metal H, C, N and S
    from the core masses. O and Si in the metal are fixed mass fractions
    (``O_mode_core``, ``Si_mode_core`` = 'fixed'; ``w_O_core``, ``w_Si_core``) or follow
    their exchange K_D at the dIW of the pass ('partition', ideal activities). A
    partitioned element moves by ``1 / (1 - s)`` of its exchange step, with ``s`` the
    secant slope of the exchange value against the metal value of the last 2 passes when
    ``s < 0`` (1 otherwise): with dIW from FeO, more metal Si raises dIW and lowers the
    exchange Si, and the undamped passes alternate. With O and Si both partitioned each
    secant also holds the move of the other element. The moves of a pass are halved until
    they take at most half of the iron left in the metal; an exchange that leaves no iron
    and does not fall from the previous pass raises ``ValueError``. That is a stop rule, not
    a proof that no fixed point with iron exists: in 'partition' mode ``w_O_core`` and
    ``w_Si_core`` are the start metal, and another start can reach one. O and Si both
    partitioned with dIW from FeO do not converge at 6000-7000 K (P_eq 50 GPa, KLB-1); O
    alone with dIW from FeO stalls near K_D(O) x_FeO = 1/4. The passes stop when
    each metal mass fraction, or exchange step, is at most ``tol_w_core`` (default 1e-6)
    of its value, plus 1e-15; that bounds the last step, not the error. With an oxygen budget
    and more than about 15 % of H in the metal, the passes can alternate between 2 metals
    until the limit of 30 passes. The dIW of a pass
    uses the metal before its O and Si move. The metal O comes from the silicate FeO and never enters the
    volatile O budget; with ``o_budget`` (the authoritative-O solve) gas and melt O close
    on ``target_d['O']``.
    The closure check uses the acceptance gate of the solve: the largest H, C, N, S
    budget times ``rtol`` plus ``atol`` for ``equilibrium_atmosphere``, each budget
    times ``rtol`` (at least 10 kg) with ``o_budget``. ``<e>_kg_total`` stays gas plus
    melt and excludes the core; the bulk inventory is ``<e>_kg_total + <e>_kg_core``.
    A state above the maximum of a carbon solubility law warns once per process: the draws of
    ``_log_pressure_start`` can miss a state of lower pressure.
    ``<e>_D_out_of_range`` is 1 for each element whose law runs outside its (P, T, dIW)
    range or on an unknown range (O and Si only in 'partition' mode); such a law and the
    ideal activities of 'partition' mode each warn once per process. The used laws whose
    entry has ``placeholder`` true (an entry without the flag is not a placeholder) warn
    once per process and set of elements.

    Raises
    ------
    RuntimeError
        No convergence in 30 passes, or a solved state that breaks the element closure.
    ValueError
        A metal field that breaks its rule, or metal with no melt (Phi_global 0).
    PartitionTableError
        A law of the partition table that the solve uses breaks its rule
        (``calliope.metal.check_partition_table``).
    """
    check_metal_fields(ddict)
    table = ddict.get('partition_table')
    table = load_partition_table() if table is None else table
    m_metal, m_melt = ddict['metal_mass'], ddict['M_mantle'] * ddict['Phi_global']
    if not m_melt > 0:
        raise ValueError(
            f'metal_mass {m_metal!r} kg needs melt, but M_mantle * Phi_global is {m_melt!r}'
        )
    oxides = ddict.get('silicate_oxides', KLB1)
    nbo_t = ddict.get('silicate_nbo_t', 2.6)
    p_eq, t_eq = ddict['P_eq'], ddict['T_eq']
    modes = {el: ddict.get(f'{el}_mode_core', 'fixed') for el in ('O', 'Si')}
    fixed = {el: float(ddict.get(f'w_{el}_core', 0.0)) for el in ('O', 'Si')}
    partitioned = tuple(el for el in ('O', 'Si') if modes[el] == 'partition')
    used = ('H', 'C', 'N', 'S') + partitioned
    check_partition_table(table, used)
    for el in partitioned:
        _warn_metal_once(
            el,
            'ideal',
            f"{el}_mode_core 'partition' uses ideal activities in metal and melt; "
            'activity coefficients are not included',
        )
    placeholders = [el for el in used if table[el].get('placeholder', False)]
    if placeholders:
        which = '' if len(placeholders) == len(used) else f' of {", ".join(placeholders)}'
        _warn_metal_once(
            'table', 'placeholder' + which, f'the metal partition laws{which} are placeholders'
        )
    w = {**fixed, 'H': 0.0, 'C': 0.0, 'N': 0.0, 'S': 0.0}
    w_melt = {'H': 0.0, 'C': 0.0}
    tol = ddict.get('tol_w_core', 1e-6)
    # phi of a real gas needs the pressure of every gas
    guessed = tuple(volatile_species) if _is_real(ddict) else ('H2O', 'CO2', 'N2', 'S2')
    guessed += _active_noble(ddict)
    out, last, resid, x_sum = None, {}, {}, math.inf
    for _ in range(30):
        d_iw = _metal_diw(ddict, w, oxides)
        if partitioned:
            x_ex = exchange_metal(table, p_eq, t_eq, d_iw, oxides, partitioned, check=False)
            x_sum, x_prev = sum(x_ex.values()), x_sum
            if x_sum >= max(1.0, x_prev):  # an exchange without iron that does not fall
                raise ValueError(
                    ', '.join(f"{el}_mode_core 'partition'" for el in partitioned)
                    + f': the exchange holds no iron and does not fall ({x_ex}); no fixed '
                    'point was reached from the start metal ('
                    + ', '.join(f'w_{el}_core' for el in partitioned)
                    + ')'
                )
            n_total = _metal_moles(w, ('H', 'C'))[0]
            move = {}
            for el in partitioned:
                target, lam = x_ex[el] * n_total * _mass(el), 1.0
                if el in last and fixed[el] != last[el][0]:
                    slope = (target - last[el][1]) / (fixed[el] - last[el][0])
                    lam = 1.0 / (1.0 - min(slope, 0.0))
                last[el], resid[el] = (fixed[el], target), target - fixed[el]
                move[el] = lam * resid[el]
            # a pass takes at most half of the iron left in the metal
            while sum(w.values()) + sum(move.values()) >= 0.5 * (1.0 + sum(w.values())):
                move = {el: 0.5 * v for el, v in move.items()}
            for el in partitioned:
                fixed[el] += move[el]
        try:
            d_mass = {
                el: mass_D(table[el], p_eq, t_eq, d_iw, {**w, **fixed}, w_melt, oxides, nbo_t)
                for el in ('H', 'C', 'N', 'S')
            }
        except ValueError:  # no iron is left: for a real gas, name budgets above its limit
            _check_budget_weight({e: m for e, m in target_d.items() if e != 'O'}, ddict)
            raise
        inner = {**ddict, '_metal_D': d_mass}
        out = solve(target_d, inner, **kwargs)
        kwargs['p_guess'] = {s: out[s + '_bar'] for s in guessed}
        if o_budget:
            kwargs['p_guess']['fO2_shift_IW'] = out['fO2_shift_derived']
        new = {**fixed, **{el: out[el + '_kg_core'] / m_metal for el in ('H', 'C', 'N', 'S')}}
        w_melt = {el: out[el + '_kg_liquid'] / m_melt for el in ('H', 'C')}
        step = {el: new[el] - w[el] for el in new} | resid
        settled = all(abs(step[el]) <= tol * abs(new[el]) + 1e-15 for el in new)
        w = new
        if settled:
            break
    else:
        raise RuntimeError(f'metal composition did not converge in 30 passes: {w}')
    for el in ('H', 'C', 'N', 'S'):
        out[el + '_D_metal'] = d_mass[el]
        out['w_' + el + '_core'] = w[el]
    for el in ('H', 'C', 'N', 'S') + partitioned:
        out[el + '_D_out_of_range'] = int(out_of_range(table[el], p_eq, t_eq, d_iw))
        if out[el + '_D_out_of_range']:
            _warn_metal_once(
                el,
                'range',
                f'{el} partition law evaluated outside its range or on an unknown range: '
                f'P_eq {p_eq:g} GPa, T_eq {t_eq:g} K, dIW_eq {d_iw:.3g}',
            )
    for el in ('O', 'Si'):
        out['w_' + el + '_core'] = fixed[el]
        out[el + '_kg_core'] = fixed[el] * m_metal
    shift = out['fO2_shift_derived'] if o_budget else ddict['fO2_shift_IW']
    if _above_carbon_maximum(_solver_unknowns(out, ddict), shift, inner):
        _warn_metal_once(
            'C',
            'states',
            'a solubility law of C is above its maximum here, and with C in the metal several '
            f'states can hold the same budgets; P_surf {out["P_surf"]:.0f} bar can be a higher one',
        )
    out.update(_feo_exchange(out['O_kg_core'], out['Si_kg_core'], m_melt, oxides))
    rtol = kwargs['rtol']
    gate = max(target_d[el] for el in ('H', 'C', 'N', 'S')) * rtol + kwargs['atol'] + TRUNC_MASS
    for el in ('H', 'C', 'N', 'S') + (('O',) if o_budget else ()):
        core = out[el + '_kg_core'] if el != 'O' else 0.0  # metal O is rock O, not budget O
        closure = out[el + '_kg_atm'] + out[el + '_kg_liquid'] + core
        # the 1e-12 relative term covers round-off of the 3-term sum
        tol_kg = (max(target_d[el] * rtol, TRUNC_MASS) if o_budget else gate) + 1e-12 * (
            target_d[el]
        )
        if not 0.0 <= core <= target_d[el] + tol_kg:
            raise RuntimeError(
                f'{el} core mass {out[el + "_kg_core"]:.4g} kg is outside [0, budget '
                f'{target_d[el]:.4g} kg]'
            )
        if abs(closure - target_d[el]) > tol_kg:
            raise RuntimeError(
                f'{el} closure over gas, melt and core fails: {closure} vs {target_d[el]}'
            )
    out['dIW_eq'] = d_iw
    return out


def _feo_exchange(o_kg, si_kg, m_melt, oxides):
    """Silicate FeO taken by the metal O and Si, against the FeO of the melt.

    FeO = Fe + O takes 1 FeO per metal O; SiO2 + 2 Fe = Si + 2 FeO gives back 2 per metal
    Si, so ``n_FeO_exchange = n_O - 2 n_Si`` [mol]. ``FeO_exchange_out_of_range`` is 1
    when the exchange is more than 10 % of the melt FeO, in either sign.
    """
    m_feo = _mass('Fe') + molar_mass['O']
    n_ex = o_kg / molar_mass['O'] - 2.0 * si_kg / _mass('Si')
    n_sil = m_melt * oxides.get('FeO', 0.0) / 100.0 / m_feo
    ratio = abs(n_ex) / n_sil if n_sil > 0 else (math.inf if n_ex else 0.0)
    if ratio > 0.1:
        _warn_metal_once(
            'FeO',
            'exchange',
            f'the metal exchange takes more than 10 % of the silicate FeO ({ratio:.3g}); '
            'the melt FeO and dIW_eq of this solve do not follow it',
        )
    return {
        'n_FeO_exchange': n_ex,
        'FeO_kg_exchange': n_ex * m_feo,
        'n_FeO_silicate': n_sil,
        'FeO_exchange_out_of_range': int(ratio > 0.1),
    }


def _warn_metal_once(el, kind, message):
    """Log a metal-reservoir warning once per process for each (element, kind)."""
    if (el, kind) not in _METAL_WARNED:
        _METAL_WARNED.add((el, kind))
        log.warning(message)


def _metal_diw(ddict, w_metal, oxides):
    """dIW of the metal-melt equilibrium: the parameter, or 2 log10(x_FeO / x'_Fe) (ideal).

    x_FeO is on the single-cation basis of the melt, x'_Fe over the metal without H and C
    (Tagawa et al. 2021, Methods Eq. 4 and the fO2 path of their multi-stage model).
    """
    mode = ddict.get('dIW_eq_mode', 'parameter')
    if mode == 'parameter':
        return float(ddict['dIW_eq'])
    if mode != 'from_FeO':
        raise ValueError(f"dIW_eq_mode {mode!r}: use 'parameter' or 'from_FeO'")
    total, _ = _metal_moles(w_metal, ('H', 'C'))
    x_fe = (1.0 - sum(w_metal.values())) / molar_mass_rock['Fe'] / total
    return 2.0 * np.log10(cation_fraction(oxides, 'FeO') / x_fe)


_METAL_MODES = {
    'O_mode_core': ('fixed', 'partition'),
    'Si_mode_core': ('fixed', 'partition'),
    'dIW_eq_mode': ('parameter', 'from_FeO'),
}
# field -> (lowest value, highest value, low end allowed, high end allowed)
_METAL_FIELDS = {
    'metal_mass': (0.0, math.inf, True, False),
    'P_eq': (0.0, math.inf, False, False),
    'T_eq': (0.0, math.inf, False, False),
    'dIW_eq': (-math.inf, math.inf, False, False),
    'silicate_nbo_t': (0.0, math.inf, True, False),
    'w_O_core': (0.0, 1.0, True, False),
    'w_Si_core': (0.0, 1.0, True, False),
    'tol_w_core': (0.0, 1.0, False, False),
}


def check_metal_fields(ddict):
    """Check the metal-reservoir fields of ``ddict`` that are present.

    Each must be a finite real number (not a boolean) in its range: ``metal_mass`` [kg]
    and ``silicate_nbo_t`` >= 0, ``P_eq`` [GPa] and ``T_eq`` [K] > 0, ``tol_w_core`` in
    (0, 1), ``w_O_core`` and ``w_Si_core`` in [0, 1) with a sum below 1. A mode is one of
    its strings. ``silicate_oxides`` is a dict of known
    oxides in wt%, finite and >= 0, that sums to 95-101.

    Raises
    ------
    ValueError
        Names the first field that breaks its rule.
    """
    for field, (lo, hi, lo_ok, hi_ok) in _METAL_FIELDS.items():
        if field not in ddict:
            continue
        v = ddict[field]
        if not _finite_number(v):
            raise ValueError(f'{field} must be a finite number, got {v!r}')
        if v < lo or v > hi or (v == lo and not lo_ok) or (v == hi and not hi_ok):
            raise ValueError(f'{field} = {v!r} is outside its range ({lo}, {hi})')
    if 'silicate_oxides' in ddict:
        ox = ddict['silicate_oxides']
        if not isinstance(ox, dict):
            raise ValueError(f'silicate_oxides must be a dict of oxide wt%, got {ox!r}')
        unknown = [k for k in ox if k not in _OXIDES]
        if unknown:
            raise ValueError(
                f'silicate_oxides has unknown oxides {unknown}; known: {list(_OXIDES)}'
            )
        for k, v in ox.items():
            if not (_finite_number(v) and v >= 0):
                raise ValueError(f'silicate_oxides[{k!r}] must be finite and >= 0, got {v!r}')
        if not 95.0 <= sum(ox.values()) <= 101.0:
            raise ValueError(f'silicate_oxides sum to {sum(ox.values())!r} wt%, not 95-101')
    for field, options in _METAL_MODES.items():
        mode = ddict.get(field, options[0])
        if not isinstance(mode, str) or mode not in options:
            raise ValueError(f'{field} {mode!r}: use one of {options}')
    if ddict.get('w_O_core', 0.0) + ddict.get('w_Si_core', 0.0) >= 1.0:
        raise ValueError('w_O_core + w_Si_core leave no iron in the metal')
    if not ddict.get('metal_mass', 0.0) > 0:
        return
    diw_mode = ddict.get('dIW_eq_mode', 'parameter')
    for field in ('P_eq', 'T_eq') + (('dIW_eq',) if diw_mode == 'parameter' else ()):
        if field not in ddict:
            raise ValueError(f'{field} is required with metal_mass > 0')
    ox = ddict.get('silicate_oxides', KLB1)
    needs = {'FeO': diw_mode == 'from_FeO', 'SiO2': ddict.get('Si_mode_core') == 'partition'}
    for oxide in (k for k, need in needs.items() if need and not ox.get(k, 0) > 0):
        raise ValueError(f'silicate_oxides needs {oxide} above 0 for the selected mode')


def _finite_number(v):
    """A finite real number that is not a boolean (Python or numpy)."""
    if not isinstance(v, numbers.Real) or isinstance(v, bool | np.bool_):
        return False
    try:
        return math.isfinite(v)
    except OverflowError:  # an int beyond the float range
        return False
