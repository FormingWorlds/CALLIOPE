"""Core and mantle split of a bulk element inventory at one equilibration point.

The metal of mass ``M_metal`` equilibrates with a silicate of mass ``M_silicate`` at
``(P_eq, T_eq, dIW)``. For a mass-basis D_i the silicate mass fraction is
``w_i = M_i / (M_silicate + D_i M_metal)``, the core holds ``D_i M_metal w_i`` and the
mantle ``M_silicate w_i``. D_i depends on the metal and melt composition (interaction
terms, mole bases), so the split is a fixed point on the metal composition. The laws come
from :func:`calliope.metal.get_law` by name (:data:`DEFAULT_LAWS`) or as entries. ``dIW``
is the one redox input: a law with an FeO term (the S law) takes the melt FeO mole fraction
``X_FeO = x'_Fe 10^(dIW/2)`` of ideal mixing from the metal of the pass, and the melt
``oxides`` set only the silicate units of the mole bases.

A law outside its (P, T, dIW) range is evaluated at the given point, not clamped, and
flagged with its distance per axis. O and Si are not split as bulk elements: their bulk is
the O and Si of the rock. Without ``exchange`` their metal mass fractions enter as
``w_fixed``; with ``exchange`` the metal takes them from the silicate in a closed Fe-O-Si
balance (:func:`exchange_balance`), which sets the metal O and Si, the end silicate and
``dIW`` as results.
"""

from __future__ import annotations

import logging
import math

import numpy as np
from scipy.optimize import brentq

from .metal import (
    _OXIDES,
    ELEMENTS,
    EXCHANGE_ELEMENTS,
    KLB1,
    PartitionTableError,
    _checked,
    _mass,
    _metal_moles,
    _real,
    cation_fraction,
    check_law,
    get_law,
    log10_D,
    mass_D,
    range_distance,
    silicate_units_per_kg,
)

log = logging.getLogger('fwl.' + __name__)

DEFAULT_LAWS = {
    'H': 'tagawa2021_eq2',
    'C': 'fischer2020_eq1',
    'N': 'suer2023_line',
    'S': 'suer2017_eq7',
}
P_EQ_GPA = 60.0  # Suer et al. 2023 Table 1, deep magma ocean column
T_EQ_K = 4000.0
MAX_PASSES = 50
MAX_RELAXED_PASSES = 1000
DAMPED_LAM = 0.02  # step factor of the passes that look for a root with more iron
MAX_DAMPED_PASSES = 20000
IRON_FLOOR = 1e-8  # iron mass fraction below which a relaxed pass raises ValueError
GRID_RTOL = 1e-9  # step of a steep g that the float grid of w cannot resolve further
TOL_W = 1e-12  # relative step of the metal mass fractions that ends the fixed point
TOL_W_FLOOR = 1e-15  # absolute floor of that step, for an element near 0
LEDGER_RTOL = 1e-12
LEDGER_ATOL = 2 * math.ulp(0.0)  # round-off of a subnormal bulk [kg]

# (element, law, source, ranges) of the out-of-range warnings given in this process
_WARNED = set()


def _check(name, value, positive=False, signed=False):
    """A finite real number (not a boolean), >= 0 (or > 0, or of any sign)."""
    ok = _real(value) and (signed or value > 0 or (value == 0 and not positive))
    if not ok:
        rule = 'finite' if signed else ('finite and > 0' if positive else 'finite and >= 0')
        raise ValueError(f'{name} must be {rule}, got {value!r}')
    return float(value)


def _masses(bulk, d, m_metal, m_sil):
    """Core and mantle masses [kg] of each element at fixed mass-basis D."""
    total = {el: m_sil + d[el] * m_metal for el in bulk}
    for el in (el for el, t in total.items() if not math.isfinite(t)):
        raise ValueError(f'{el!r}: M_silicate + D M_metal is not finite (D {d[el]!r})')
    core = {el: d[el] * m_metal / total[el] * m for el, m in bulk.items()}
    return core, {el: m_sil / total[el] * m for el, m in bulk.items()}


class _Unsettled(Exception):
    """Plain substitution left the metal with no iron or did not settle."""


class _IronOut(ValueError):
    """A relaxed pass left the metal with iron below IRON_FLOOR."""


def _settled(g, w):
    return all(abs(g[el] - w[el]) <= TOL_W * abs(g[el]) + TOL_W_FLOOR for el in g)


def _plain_fixed_point(evaluate, start, fixed):
    """Plain substitution w <- g(w) until the metal and the melt H and C settle.

    An error after the first pass or no settling in MAX_PASSES raises _Unsettled.
    """
    w, w_melt = start, {}
    for k in range(MAX_PASSES):
        try:
            core, mantle, g, new_melt = evaluate(w, w_melt)
        except ValueError:
            if k == 0:
                raise
            raise _Unsettled from None
        melt_settled = _settled(new_melt, w_melt) if w_melt else not new_melt
        settled, w, w_melt = _settled(g, w) and melt_settled, {**fixed, **g}, new_melt
        if settled:
            return core, mantle, w
    raise _Unsettled


def _relaxed_fixed_point(evaluate, start, fixed):
    """Relaxed passes, first with a step factor per element, then with one for all elements.

    Each element moves lam = 1/(1 + |s|) of its step g - w, s being the secant slope of g against
    w of the element over its last 2 passes (as in the metal reservoir of calliope.solve for a
    falling g; a rising slope from the coupling of elements is damped the same way). If those
    passes do not settle or leave no iron, they start again from ``start`` with the smallest lam
    for every element, which keeps coupled moves in step. Raises ValueError when the common
    passes leave no iron, or do not settle after the first passes left no iron, and RuntimeError
    when neither settles. Each return goes to _more_iron; the 4th item is 1 when its damped
    root replaced the first root, else 0.
    """
    iron_out = None
    try:
        out = _relaxed_passes(evaluate, start, fixed, False)
    except _IronOut as err:
        out, iron_out = None, err
    if out is None:
        try:
            out = _relaxed_passes(evaluate, start, fixed, True)
        except _IronOut as err:
            raise ValueError(str(err)) from None
    if out is not None:
        return _more_iron(evaluate, start, fixed, out)
    if iron_out is not None:
        raise ValueError(
            f'{iron_out}; the common passes then did not settle in {MAX_RELAXED_PASSES} passes'
        ) from None
    raise RuntimeError(
        f'the metal of the split did not settle in 2 x {MAX_RELAXED_PASSES} relaxed passes'
    )


def _iron(w):
    return 1.0 - sum(w.values())


def _more_iron(evaluate, start, fixed, out):
    """The root of damped passes from ``start`` when it holds more iron than the relaxed return.

    A relaxed return whose metal holds more S than Fe in moles can sit on a root with little
    iron where an iron-rich root exists too; passes at lam DAMPED_LAM for every element (melt
    undamped) reach the iron-rich root. Their root replaces ``out`` when it holds more iron and
    is another metal (an element apart by more than GRID_RTOL, the widest root acceptance).
    This prefers that root; it does not prove the root unique. Damped passes that do not settle
    or raise ValueError (no iron, a law) keep ``out``.
    """
    core, mantle, w = out
    if w.get('S', 0.0) / _mass('S') <= _iron(w) / _mass('Fe'):
        return core, mantle, w, 0
    try:
        damped = _relaxed_passes(evaluate, start, fixed, True, DAMPED_LAM, MAX_DAMPED_PASSES)
    except ValueError:
        damped = None
    same = damped is not None and all(
        abs(damped[2][el] - v) <= GRID_RTOL * abs(v) + TOL_W_FLOOR for el, v in w.items()
    )
    if damped is not None and not same and _iron(damped[2]) > _iron(w):
        return (*damped[:3], 1)
    return core, mantle, w, 0


def _bracketed(evaluate, w, w_melt, el, ulps=4):
    """g - w of element el changes sign from + to - across ``ulps`` floats each side of w[el]."""

    def excess(x):
        try:
            return evaluate({**w, el: x}, w_melt)[2][el] - x
        except ValueError:
            return math.nan

    step = ulps * math.ulp(w[el])
    return excess(w[el] - step) > 0.0 > excess(w[el] + step)


def _relaxed_passes(evaluate, start, fixed, common, lam_all=None, passes=None):
    """Relaxed passes from ``start``: (core, mantle, w), or None when they do not settle.

    ``common`` moves every element at one lam, ``lam_all`` or else the smallest own lam;
    ``passes`` caps the passes (default MAX_RELAXED_PASSES).
    The melt H and C of the pass must have settled too, since they set the silicate units of
    the mole bases. A pass adds at most half of the iron left. An element has settled when its
    step meets the settle test, or when g falls with w, its move at its own lam is within 2 ulp
    of w and its step within GRID_RTOL of g (the float grid of a steep g), and g - w changes
    sign within 4 ulp each side of the evaluated w; such a pass is returned at w when no mantle
    is negative: a bracketed element takes core mass fraction w and the rest of its bulk as
    mantle, a settled element keeps the core and mantle of the pass. A pass that leaves iron
    below IRON_FLOOR raises _IronOut.
    """
    w, w_melt, last = start, {}, {}
    for _ in range(MAX_RELAXED_PASSES if passes is None else passes):
        core, mantle, g, new_melt = evaluate(w, w_melt)
        melt_settled = _settled(new_melt, w_melt) if w_melt else not new_melt
        w_melt_prev, w_melt = w_melt, new_melt
        slope = {}
        for el, gv in g.items():
            slope[el] = 0.0
            if el in last and w[el] != last[el][0]:
                slope[el] = (gv - last[el][1]) / (w[el] - last[el][0])
            last[el] = (w[el], gv)
        own = {el: 1.0 / (1.0 + abs(s)) for el, s in slope.items()}
        lam = own
        if common:
            lam = dict.fromkeys(own, min(own.values()) if lam_all is None else lam_all)
        move = {el: lam[el] * (gv - w[el]) for el, gv in g.items()}
        if melt_settled and all(
            _settled({el: g[el]}, {el: w[el]})
            or (
                slope[el] < 0.0
                and own[el] * abs(g[el] - w[el]) <= 2.0 * math.ulp(w[el])
                and abs(g[el] - w[el]) <= GRID_RTOL * abs(g[el])
            )
            for el in g
        ):
            if _settled(g, w):
                return core, mantle, {**fixed, **g}
            done = {el for el in g if _settled({el: g[el]}, {el: w[el]})}
            if all(el in done or _bracketed(evaluate, w, w_melt_prev, el) for el in g):
                w_at = {el: g[el] if el in done else w[el] for el in g}
                at_w = {el: core[el] if el in done else w[el] * core[el] / g[el] for el in g}
                rest = {
                    el: mantle[el] + (0.0 if el in done else core[el] * (g[el] - w[el]) / g[el])
                    for el in g
                }
                if min(rest.values()) >= 0.0:
                    return at_w, rest, {**fixed, **w_at}
        while sum(move.values()) > 0.5 * (1.0 - sum(w.values())):
            move = {el: 0.5 * v for el, v in move.items()}
        w = {**w, **{el: w[el] + v for el, v in move.items()}}
        if 1.0 - sum(w.values()) < IRON_FLOOR:
            raise _IronOut(
                f'the metal has no iron left: a pass leaves iron below {IRON_FLOOR:g} by mass '
                f'for this bulk and metal mass ({w})'
            )
    return None


BALANCE_TOL = 1e-10  # largest equation residual [log10] of an accepted balance
EXCHANGE_D_RESIDUAL_TOL = 1e-9  # largest D_residual of an exchange split (measured up to 4e-13)
FEO_FLOOR = 1e-6  # end silicate FeO cation fraction below which an exchange split is refused
_START_EDGE = 1e-9  # start-Fe bracket: 1e-9 of the end metal up to 1 - 1e-9 of the total
_V_EDGE = 700.0  # logit bracket end: the reservoir that vanishes keeps a share e^-700 ~ 1e-304


def _split(v):
    """t = 1 / (1 + e^-v) and 1 - t, each without cancellation."""
    e = math.exp(-abs(v))
    return (1.0 / (1.0 + e), e / (1.0 + e)) if v >= 0.0 else (e / (1.0 + e), 1.0 / (1.0 + e))


class _NoRoot(ValueError):
    """A residual of the exchange balance with no sign change in its bracket."""


ROOT_BOXES = 50_000_000  # boxes the root count may test before it refuses
ROOT_CHUNK = 1 << 13  # boxes bounded at once; a level keeps only its kept boxes
ROOT_SAMPLES = 4096  # points of the Si miss in one group


class _RootCount(ValueError):
    """A root count that does not find exactly 1 root or does not settle."""


class _ManyRoots(_RootCount):
    """A root count that finds more than 1 root."""


def _shares(v):
    """Vector form of the first value of _split."""
    e = np.exp(-np.abs(v))
    return np.where(v >= 0.0, 1.0 / (1.0 + e), e / (1.0 + e))


def _bounds(res, x0, x1, y0, y1):
    """Bounds [mol] of each amount of the O and Si balance on boxes in (x, y).

    ``res`` is (fe0, units0, feo0, sio20, n_other); y is the logit of n_Si / sio20 and x that
    of t, the share of n_O in its bracket (max(0, 2 n_Si - fe0), feo0 + 2 n_Si). Each amount
    is a sum or a product of positive factors, each monotone in x or y (FeO = W (1 - t), Fe =
    max(fe0 - 2 n_Si, 0) (1 - t) + (fe0 + feo0) t), so its bounds come from the box edges with
    no subtraction near 0; each bound is widened by its round-off.
    """
    fe0, units0, feo0, sio20, n_other = res
    t, u = (_shares(x0), _shares(x1)), (_shares(-x1), _shares(-x0))
    n, q = (
        (sio20 * _shares(y0), sio20 * _shares(y1)),
        (sio20 * _shares(-y1), sio20 * _shares(-y0)),
    )
    err = 4.0 * np.finfo(float).eps * fe0  # of fe0 - 2 n_Si and its negative
    w = [np.minimum(feo0 + 2.0 * v, fe0 + feo0) for v in n]
    lo = [np.maximum(2.0 * n[0] - fe0 - err, 0.0), np.maximum(2.0 * n[1] - fe0 + err, 0.0)]
    fe_lo = [np.maximum(fe0 - 2.0 * n[1] - err, 0.0), np.maximum(fe0 - 2.0 * n[0] + err, 0.0)]
    b = {
        'Si': n,
        'SiO2': q,
        'O': [lo[k] + w[k] * t[k] for k in (0, 1)],
        'FeO': [w[k] * u[k] for k in (0, 1)],
        'Fe': [fe_lo[k] * u[k] + (fe0 + feo0) * t[k] for k in (0, 1)],
    }
    b['T'] = [b['Fe'][k] + b['O'][k] + n[k] + n_other for k in (0, 1)]
    rest, err = units0 - feo0 - sio20, 4.0 * np.finfo(float).eps * units0  # rounds the rest
    b['U'] = [rest + (2 * k - 1) * err + b['FeO'][k] + q[k] for k in (0, 1)]
    pad = (1.0 - 16.0 * np.finfo(float).eps, 1.0 + 16.0 * np.finfo(float).eps)
    return {k: (np.maximum(v[0] * pad[0], 0.0), v[1] * pad[1]) for k, v in b.items()}


def _residual_terms(slope):
    """log10 coefficients of the amounts in the O and in the Si residual (without log10 K)."""
    return (
        {'O': 1.0, 'Fe': 1.0, 'U': 1.0, 'FeO': -1.0, 'T': -2.0},
        {'Si': 1.0, 'FeO': 2.0 - 2.0 * slope, 'T': 1.0 - 2.0 * slope, 'SiO2': -1.0,
         'U': 2.0 * slope - 1.0, 'Fe': 2.0 * slope - 2.0},
    )  # fmt: skip


def _enclose(bounds, coef, const=0.0):
    """Bounds of sum c log10(amount) - const from the bounds of each amount."""
    lo = hi = -const
    with np.errstate(divide='ignore'):
        for k, c in coef.items():
            least, most = np.log10(bounds[k][0]), np.log10(bounds[k][1])
            if c > 0.0:
                lo, hi = lo + c * least, hi + c * most
            elif c < 0.0:
                lo, hi = lo + c * most, hi + c * least
    return lo, hi


def _count_roots(fe0, units0, feo0, sio20, lk, n_other, slope):
    """n_Si / sio20 of each root of the O and Si balance, from bounds on boxes.

    Boxes in (x, y) of _bounds, each from -700 to 700, are split in 4 until a residual bound
    excludes 0 (no root in the box) or the box side is below 1e-9, ROOT_CHUNK boxes at a time.
    A root lies in a kept box. Kept boxes in neighbouring rows of y form groups (_root_groups);
    in each group the roots are the sign changes of the Si miss along n_Si, with n_O from the O
    law, at up to ROOT_SAMPLES box centres and 1 box side outside each end. 2 or 3 roots
    between the same 2 points (6.4e-10 apart in y, or the group width over ROOT_SAMPLES) count
    as 0 or 1.
    _RootCount past ROOT_BOXES.
    """
    res = (fe0, units0, feo0, sio20, n_other)
    terms = list(zip(_residual_terms(slope), (lk['O'], lk['Si'])))

    def kept(boxes, h):
        live = np.ones(len(boxes), bool)
        b = _bounds(res, boxes[:, 0], boxes[:, 0] + h, boxes[:, 1], boxes[:, 1] + h)
        for coef, k in terms:
            lo, hi = _enclose(b, coef, k)
            live &= (lo <= 1e-9) & (hi >= -1e-9)
        return boxes[live]

    g = np.linspace(-700.0, 700.0, 65)
    h = g[1] - g[0]
    corners = kept(np.stack([v.ravel() for v in np.meshgrid(g[:-1], g[:-1])], 1), h)
    tested = 64 * 64
    while len(corners) and h >= 1e-9:
        tested += 4 * len(corners)
        if tested > ROOT_BOXES:
            raise _RootCount(f'the root count did not settle within {ROOT_BOXES} boxes')
        h /= 2.0
        nxt, step = [], ROOT_CHUNK // 4  # children of 1 chunk of parents at a time
        for i in range(0, len(corners), step):
            p = corners[i : i + step]
            nxt.append(
                kept(np.concatenate([p + d for d in ((0, 0), (h, 0), (0, h), (h, h))]), h)
            )
        corners = np.concatenate(nxt)
    miss = _balance_parts(fe0, units0, feo0, sio20, lk, n_other, slope)[3]
    roots = []
    for group in _root_groups(corners[:, 1] + h / 2.0, 1.5 * h):
        ys = np.unique(group)
        ys = ys[np.linspace(0, len(ys) - 1, min(len(ys), ROOT_SAMPLES)).astype(int)]
        ys = np.concatenate([[ys[0] - h], ys, [ys[-1] + h]])
        up = np.array([miss(*_split(v)) >= 0.0 for v in ys])
        roots += [
            _split((ys[k] + ys[k + 1]) / 2.0)[0] for k in np.flatnonzero(up[1:] != up[:-1])
        ]
    return roots


def _root_groups(ys, gap):
    """Sorted logit values in groups whose neighbours lie within ``gap``."""
    groups = []
    for v in np.sort(ys):
        if groups and v - groups[-1][-1] <= gap:
            groups[-1].append(float(v))
        else:
            groups.append([float(v)])
    return groups


def _logit_root(f, what):
    """(t, 1 - t) of the root of f(t, 1 - t), increasing in t from -inf at 0 to +inf at 1.

    Raises ValueError when f does not change sign between t = e^-700 and 1 - t = e^-700.
    """
    fa, fb = f(*_split(-_V_EDGE)), f(*_split(_V_EDGE))
    if not (fa < 0.0 < fb):
        raise _NoRoot(f'{what} does not change sign in its bracket: {fa!r}, {fb!r}')
    v = brentq(lambda x: f(*_split(x)), -_V_EDGE, _V_EDGE, xtol=1e-15, maxiter=500)
    return _split(v)


def _balance_parts(fe0, units0, feo0, sio20, lk, n_other, slope):
    """The law residuals, the inner O solve, the n_Si map of a logit share, and the Si miss with
    the O law met, of exchange_balance."""
    lg = math.log10

    def residuals(n_o, n_si, fe, feo, sio2):
        tot, units = fe + n_o + n_si + n_other, units0 - n_o + n_si
        r_o = r_si = 0.0
        if 'O' in lk:
            r_o = lg(n_o) + lg(fe) + lg(units) - lg(feo) - 2 * lg(tot) - lk['O']
        if 'Si' in lk:
            r_si = lg(n_si) + 2 * lg(feo) + lg(tot) - lg(sio2) - lg(units) - 2 * lg(fe)
            r_si -= lk['Si'] + slope * 2 * (lg(feo) - lg(units) - lg(fe) + lg(tot))
        return r_o, r_si

    def inner(n_si, sio2, fe_base):
        """(n_O, Fe, FeO) with the O law met at n_Si; fe_base = fe0 - 2 n_Si."""
        feo_s = feo0 + 2 * n_si
        if 'O' not in lk:
            return 0.0, fe_base, feo_s
        lo = max(0.0, -fe_base)
        width = feo_s - lo

        def parts(t, tc):
            n_o = lo + width * t
            return n_o, (width * t if lo > 0.0 else fe_base + n_o), width * tc

        def res_o(t, tc):
            n_o, fe, feo = parts(t, tc)
            return residuals(n_o, n_si, fe, feo, sio2)[0]

        return parts(*_logit_root(res_o, 'the O residual'))

    hi = sio20 if 'O' in lk else min(sio20, fe0 / 2)

    def outer(s, sc):
        n_si = hi * s
        if hi == sio20:
            return n_si, sio20 * sc, fe0 - 2 * n_si
        return n_si, sio20 - n_si, fe0 * sc

    def res_si(s, sc):
        n_si, sio2, fe_base = outer(s, sc)
        n_o, fe, feo = inner(n_si, sio2, fe_base)
        return residuals(n_o, n_si, fe, feo, sio2)[1]

    return residuals, inner, outer, res_si


def exchange_balance(
    fe0, units0, feo0, sio20, log10_k, n_other=0.0, si_diw_slope=0.0, count_roots=True
):
    """Closed Fe-O-Si exchange of a metal and a silicate for given log10 K_D.

    The reactions FeO(sil) = Fe(met) + O(met) and SiO2(sil) + 2 Fe(met) = Si(met) + 2 FeO(sil)
    move ``n_O`` and ``n_Si`` moles until ``x_O x_Fe / x_FeO = K_O`` and ``x_Si x_FeO^2 /
    (x_SiO2 x_Fe^2) = K_Si`` (ideal activities; Rubie et al. 2015, Eq. 5 and 6; K_D as in
    Fischer et al. 2015, Eq. 2). Metal mole fractions are on the basis of Fe, O, Si and
    ``n_other``; silicate mole fractions on single-cation units. The inner solve is ``n_O`` at
    given ``n_Si`` (its residual increases in ``n_O``), the outer one ``n_Si``, whose sign
    change is checked at both ends. Each solve runs on a logit share of its bracket, so a
    reservoir that vanishes at a bracket end is a product, not a difference, and keeps its
    digits.

    Parameters
    ----------
    fe0, units0, feo0, sio20 : float
        Start metal Fe, silicate cation units, silicate FeO and SiO2 [mol], all > 0, with
        FeO + SiO2 below units0 by more than 1e-12 of it (another cation is left).
    log10_k : dict
        ``log10 K_D`` of ``'O'`` and/or ``'Si'``; an element left out does not exchange.
    n_other : float
        Moles of the other metal elements of the mole basis (S, N) [mol], >= 0.
    si_diw_slope : float
        log10 K_Si is ``log10_k['Si'] + si_diw_slope dIW`` at the dIW of the state: 1 + d for
        a mole-basis D law of Si with a d dIW term (``log10 K_D = log10 D + dIW``), <= 1.
    count_roots : bool
        Count the roots where the balance can have more than 1 (see Notes); False solves for
        one root without the count.

    Returns
    -------
    dict
        ``n_O``, ``n_Si`` [mol moved]; end ``Fe``, ``FeO``, ``SiO2``, ``units`` [mol]; metal
        ``x_Fe``, ``x_O``, ``x_Si``; silicate ``x_FeO``, ``x_SiO2``;
        ``dIW = 2 log10(x_FeO / x_Fe)``; equation residuals ``residual_O``, ``residual_Si``
        [log10].

    Raises
    ------
    ValueError
        An input outside its domain, a residual with no sign change in its bracket, a balance
        with more than 1 root (listed as n_Si / SiO2), or a root count that finds no root or
        runs past ROOT_BOXES.
    RuntimeError
        An equation residual above BALANCE_TOL at the root.

    Notes
    -----
    The balance has 1 root at slope 0 (the 2 laws are the conditions for a minimum of an
    ideal Gibbs energy that is strictly convex in n_O and n_Si) and with 1 element exchanged
    at slope <= 1 (the residual rises with its extent). With both elements and a slope other
    than 0 it can have 3; then, with count_roots, _count_roots counts them before the solve.
    """
    fe0, units0 = _check('Fe', fe0, positive=True), _check('units', units0, positive=True)
    feo0, sio20 = _check('FeO', feo0, positive=True), _check('SiO2', sio20, positive=True)
    n_other = _check('n_other', n_other)
    slope = _check('si_diw_slope', si_diw_slope, signed=True)
    if not isinstance(log10_k, dict) or not set(log10_k) <= {'O', 'Si'}:
        raise ValueError(f"log10_k must map 'O' and/or 'Si' to log10 K_D, got {log10_k!r}")
    if 'Si' in log10_k and slope > 1.0:
        raise ValueError(
            f'si_diw_slope must be <= 1 with Si exchanged, got {slope!r} (above 1 the Si '
            'residual alone can have 3 roots)'
        )
    if units0 - feo0 - sio20 <= 1e-12 * units0:
        raise ValueError(
            f'units0 = {units0!r} mol needs cations other than '
            f'FeO + SiO2 = {feo0 + sio20!r} mol'
        )
    lk = {el: _check(f'log10_k[{el!r}]', v, signed=True) for el, v in log10_k.items()}
    if count_roots and len(lk) == 2 and slope != 0.0:  # slope 0 or 1 element: 1 root
        roots = _count_roots(fe0, units0, feo0, sio20, lk, n_other, slope)
        if not roots:
            raise _RootCount('the root count finds no root of the balance')
        if len(roots) > 1:
            listed = ', '.join(f'{r:.6g}' for r in roots)
            raise _ManyRoots(f'the balance has {len(roots)} roots, n_Si / SiO2 = {listed}')
    residuals, inner, outer, res_si = _balance_parts(
        fe0, units0, feo0, sio20, lk, n_other, slope
    )
    n_si, sio2, fe_base = 0.0, sio20, fe0
    if 'Si' in lk:
        n_si, sio2, fe_base = outer(*_logit_root(res_si, 'the Si residual'))
    n_o, fe, feo = inner(n_si, sio2, fe_base)
    tot, units = fe + n_o + n_si + n_other, units0 - n_o + n_si
    r_o, r_si = residuals(n_o, n_si, fe, feo, sio2)
    out = {
        'n_O': n_o, 'n_Si': n_si, 'Fe': fe, 'FeO': feo, 'SiO2': sio2, 'units': units,
        'x_Fe': fe / tot, 'x_O': n_o / tot, 'x_Si': n_si / tot, 'x_FeO': feo / units,
        'x_SiO2': sio2 / units, 'residual_O': r_o, 'residual_Si': r_si,
    }  # fmt: skip
    out['dIW'] = 2 * math.log10(out['x_FeO'] / out['x_Fe'])
    if max(abs(r_o), abs(r_si)) > BALANCE_TOL:
        raise RuntimeError(f'the exchange balance misses its laws: {out}')
    return out


def _exchange_laws(exchange, p_eq, t_eq):
    """Checked entries, log10 K_D(P, T) and the dIW slope of log10 K_Si (1 + d for Si D)."""
    if not (
        isinstance(exchange, dict) and exchange and set(exchange) <= set(EXCHANGE_ELEMENTS)
    ):
        raise ValueError(
            f"exchange takes 'O' and 'Si' (one or both) mapped to a law, got {exchange!r}"
        )
    entries, lk, slope = {}, {}, 0.0
    for el, spec in exchange.items():
        try:
            entry = get_law(el, spec) if isinstance(spec, str) else spec
            if not isinstance(entry, dict) or entry.get('element') != el:
                raise PartitionTableError(f'needs a law entry of {el!r}')
            entry = _checked(entry, el)
            if el == 'Si' and entry['form'] == 'log10_linear':
                slope = 1.0 + entry['d'] * entry['dIW_factor']
                slope = 0.0 if abs(slope) <= 1e-12 else slope
        except PartitionTableError as err:
            raise PartitionTableError(
                f'exchange[{el!r}] = {spec!r:.60} is not an exchange law of its element: {err}'
            ) from err
        entries[el], lk[el] = entry, log10_D(entry, p_eq, t_eq, 0.0)
    return entries, lk, slope


def _balance_at_mass(lk, slope, m_metal, m_sil, w_other, oxides, count=False):
    """Exchange balance whose end metal is ``m_metal`` [kg] with mass fractions ``w_other``.

    The start metal is pure Fe and the start silicate has ``oxides``; their Fe-O-Si mass is
    ``m_metal (1 - sum w_other) + m_sil``. The start metal mass is the root that gives an end
    Fe, O and Si mass of ``m_metal (1 - sum w_other)``, so the end silicate is ``m_sil``.
    Returns the balance with the start reservoirs (``N0``, ``F0``, ``S0`` [mol],
    ``M_metal_start``, ``M_silicate_start`` [kg]). The bracket of the start Fe begins at 1e-9 of
    the end Fe-O-Si metal; where the balance has no root there, it begins at the lowest start Fe
    with a balance (decade steps, then bisection to 1e-9). The end metal is taken to rise with
    the start Fe. ``count`` counts the roots of the returned balance only; the search takes the
    root the solver finds. Raises ValueError when no start Fe gives that end metal, or when the
    lowest start Fe with a balance already ends above it; there, with 2 elements and a slope
    other than 0, _RootCount when the count of that balance finds 0 roots, more than 1 root
    (_ManyRoots) or does not settle.
    """
    m_fe, m_o, m_si = _mass('Fe'), _mass('O'), _mass('Si')
    target = m_metal * (1.0 - sum(w_other.values()))
    total = target + m_sil
    n_other = m_metal * sum(w / _mass(el) for el, w in w_other.items() if el not in ('H', 'C'))
    units_kg = silicate_units_per_kg(oxides)
    x_feo, x_sio2 = cation_fraction(oxides, 'FeO'), cation_fraction(oxides, 'SiO2')

    def solve(m0, count=False):
        u0 = units_kg * (total - m0)
        return exchange_balance(
            m0 / m_fe, u0, x_feo * u0, x_sio2 * u0, lk, n_other, slope, count
        )

    def excess(m0):
        out = solve(m0)
        return out['Fe'] * m_fe + out['n_O'] * m_o + out['n_Si'] * m_si - target

    def balanced(m0):
        try:
            return excess(m0)
        except _NoRoot:
            return None

    lo, a, b = 0.0, _START_EDGE * target, (1.0 - _START_EDGE) * total
    fa = balanced(a)
    while fa is None and a < b:
        lo, a = a, min(10.0 * a, b)
        fa = balanced(a)
    if fa is None:
        raise ValueError(f'no start Fe up to {b:.6g} kg gives an exchange balance')
    while lo > 0.0 and a > lo * (1.0 + 1e-9):  # the lowest start Fe with a balance, to 1e-9
        mid = math.sqrt(lo) * math.sqrt(a)
        f = balanced(mid)
        lo, a, fa = (mid, a, fa) if f is None else (lo, mid, f)
    if fa >= 0.0:
        if len(lk) == 2 and slope != 0.0:  # the probe took 1 root; others may lie below target
            try:
                solve(a, True)
            except _RootCount as err:
                at = (
                    f'the lowest start Fe with a balance, {a:.6g} kg,'
                    if lo > 0.0
                    else 'the start Fe at the floor of the search (1e-9 of the end Fe-O-Si '
                    f'metal), {a:.6g} kg,'
                )
                msg = f'for M_metal {m_metal:.6g} kg {at} ends above it and {err}'
                if isinstance(err, _ManyRoots):
                    msg += (
                        '; the search follows 1 root, so another start Fe can give a balance '
                        'with 1 root'
                    )
                raise type(err)(msg) from err
        cause = (
            f'no start Fe below {a:.6g} kg has an exchange balance, and that start Fe'
            if lo > 0.0
            else f'the silicate reduces to more metal than M_metal: a start Fe of {a:.6g} kg'
        )
        raise ValueError(
            f'{cause} ends with {fa + target:.6g} kg of Fe, O and Si in the metal against '
            f'{target:.6g} kg'
        )
    fb = excess(b)
    if fb <= 0.0:
        raise ValueError(f'no start Fe up to {b:.6g} kg gives an end metal of {m_metal:.6g} kg')
    m0 = brentq(excess, a, b, xtol=1e-300, rtol=4 * math.ulp(1.0), maxiter=500)
    out = solve(m0, count)
    u0 = units_kg * (total - m0)
    return out | {
        'N0': m0 / m_fe, 'F0': x_feo * u0, 'S0': x_sio2 * u0, 'M_metal_start': m0,
        'M_silicate_start': total - m0,
    }  # fmt: skip


def _exchange_flags(bal, m_metal, m_sil, w_other, oxides):
    """Exchange flags['balance']; RuntimeError when a ledger or a mass misses 1e-12."""
    m_fe, m_o, m_si = _mass('Fe'), _mass('O'), _mass('Si')
    n0, f0, s0 = bal['N0'], bal['F0'], bal['S0']
    n_o, n_si, fe, feo, sio2 = (bal[k] for k in ('n_O', 'n_Si', 'Fe', 'FeO', 'SiO2'))
    ledger = {
        'ledger_Fe': (n0 + f0 - fe - feo) / (n0 + f0),
        'ledger_O': (f0 + 2 * s0 - n_o - feo - 2 * sio2) / (f0 + 2 * s0),
        'ledger_Si': (s0 - n_si - sio2) / s0,
    }
    metal_end = fe * m_fe + n_o * m_o + n_si * m_si + m_metal * sum(w_other.values())
    sil_end = bal['M_silicate_start'] - n_o * (m_fe + m_o) + n_si * (2 * m_fe - m_si)
    if (
        max(abs(v) for v in ledger.values()) > LEDGER_RTOL
        or abs(metal_end - m_metal) > LEDGER_RTOL * m_metal
        or abs(sil_end - m_sil) > LEDGER_RTOL * m_sil
    ):
        raise RuntimeError(
            f'the exchange split breaks a ledger: {ledger}, end metal {metal_end!r} kg against '
            f'{m_metal!r}, end silicate {sil_end!r} kg against {m_sil!r}'
        )
    mass = {ox: wt / 100.0 * bal['M_silicate_start'] for ox, wt in oxides.items()}
    mass['FeO'], mass['SiO2'] = feo * (m_fe + m_o), sio2 * (m_si + 2 * m_o)
    return {
        'dIW_eq': bal['dIW'], 'n_O': n_o, 'n_Si': n_si,
        'w_O': w_other.get('O', 0.0) + n_o * m_o / m_metal,
        'w_Si': w_other.get('Si', 0.0) + n_si * m_si / m_metal, 'x_FeO': bal['x_FeO'],
        'oxides_end': {ox: m / sil_end * 100.0 for ox, m in mass.items()},
        'M_metal_start': bal['M_metal_start'], 'M_silicate_start': bal['M_silicate_start'],
        **ledger, 'residual_O': bal['residual_O'], 'residual_Si': bal['residual_Si'],
    }  # fmt: skip


def split_core_mantle(
    bulk_kg,
    M_metal,
    M_silicate,
    *,
    dIW=None,
    P_eq=P_EQ_GPA,
    T_eq=T_EQ_K,
    laws=None,
    w_fixed=None,
    oxides=KLB1,
    nbo_t=2.6,
    exchange=None,
):
    """Split the bulk mass of each element between core and mantle.

    Parameters
    ----------
    bulk_kg : dict
        Bulk mass [kg] of each element to split, H, C, N or S (or any element of
        :data:`calliope.metal.ELEMENTS` with a D law); O and Si are refused.
    M_metal : float
        Mass of the equilibrating metal [kg], >= 0; 0 evaluates no law and returns the bulk
        as mantle.
    M_silicate : float
        Mass of the equilibrating silicate [kg], > 0.
    dIW : float or None
        Oxygen fugacity of the equilibrium relative to the iron-wustite buffer [log10];
        required without ``exchange``, refused with it (the balance sets it).
    P_eq, T_eq : float
        Equilibration pressure [GPa] and temperature [K], > 0.
    laws : dict or None
        Law per element, a name for :func:`calliope.metal.get_law` or an entry; elements
        not given take :data:`DEFAULT_LAWS`.
    w_fixed : dict or None
        Metal mass fractions of elements that are not split (O, Si), each in [0, 1) with a
        sum below 1.
    oxides : dict
        Silicate composition in oxide wt%: the silicate units of the mole bases and the
        melt a callable law gets (the FeO of a law with an FeO term comes from ``dIW``).
    nbo_t : float
        NBO/T of the silicate.
    exchange : dict or None
        ``'O'`` and/or ``'Si'`` to an ``exchange_KD`` law on the mole basis (a name for
        :func:`calliope.metal.get_law`, such as ``'fischer2015_t2'``, or an entry); Si also
        takes a ``log10_linear`` D law on the mole basis (log10 K_D = log10 D + dIW, its d term
        read at the dIW of the balance). The metal,
        pure Fe at the start, exchanges O and Si with the silicate of ``oxides`` until both
        laws hold at (P_eq, T_eq). The start metal mass is the root that makes the end metal
        ``M_metal`` and the end silicate ``M_silicate``. Each pass of the fixed point solves
        the balance at its volatile metal fractions; the volatile laws then read the metal O
        and Si, ``dIW_eq`` and the end silicate.

    Returns
    -------
    core_kg, mantle_kg : dict
        Core and mantle mass [kg] of each element of ``bulk_kg``; their sum is the bulk to
        1e-12 relative plus 2 ulp of 0 (asserted).
    flags : dict
        Per element: ``out_of_range`` (1 when a distance is not 0) and the distances
        ``P_GPa``, ``T_K``, ``dIW`` of :func:`calliope.metal.range_distance`. Under
        ``'metal'``: the mole fractions ``x_light`` (all light elements) and ``x_S`` over
        the whole metal, ``S_over_Fe`` (moles), and ``beyond_FeS`` (1 when the metal holds
        more S than Fe, past FeS; no clamp). A relaxed split past FeS prefers the root with
        more iron (see the metal page); ``root_rule`` is 1 when that rule replaced the first
        root, else 0. Per element also ``D_residual``: |w - D w_sil| / w
        at the returned split, with w = core / M_metal and w_sil = mantle / M_silicate (0 for
        no core mass). With ``exchange``, the O and Si flags are the range distances of
        their exchange laws at ``dIW_eq``, and ``'balance'`` holds ``dIW_eq``, ``n_O``,
        ``n_Si`` [mol moved], ``w_O``, ``w_Si`` (metal mass fractions), ``x_FeO`` and
        ``oxides_end`` [wt%] of the end silicate, ``M_metal_start``, ``M_silicate_start``
        [kg], the relative Fe, O and Si ledger residuals ``ledger_Fe``, ``ledger_O``,
        ``ledger_Si`` and the law residuals ``residual_O``, ``residual_Si`` [log10].

    Raises
    ------
    ValueError
        An input outside its domain (named), O or Si in ``bulk_kg``, a key of ``laws`` outside
        ``bulk_kg``, a D that overflows with ``M_metal``, or a metal with no iron left (naming
        the split), also when the common relaxed passes do not settle after the per-element
        passes ran out of iron. With ``exchange``: a given ``dIW``, an exchanged element in
        ``w_fixed``, an ``M_metal`` of 0, ``oxides`` that sum outside 95-100 wt%, have no cation
        other than Fe and Si (above 1e-12 of the units) or lack FeO or SiO2 above 0, no start
        Fe that gives the end metal (also when the lowest start Fe with a balance ends above
        it), a returned balance whose root count finds 0 or more than 1 root or fails (naming
        the Si law, ``P_eq`` and ``T_eq``), an end silicate FeO cation fraction below
        :data:`FEO_FLOOR`, or a metal with iron below :data:`IRON_FLOOR`. Without it: no
        ``dIW``. On both paths: ``oxides`` that is not a dict, names an unknown oxide or has a
        value that is not finite and >= 0.
    calliope.metal.PartitionTableError
        A law name that is not held, a law in ``laws`` that is not a D law of its element,
        or an ``exchange`` law that is not an exchange law of its element.
    RuntimeError
        A metal composition that settles neither in :data:`MAX_PASSES` plain passes nor in
        2 x :data:`MAX_RELAXED_PASSES` relaxed passes, or a split that breaks the element
        ledger, the Fe, O or Si ledger or the metal or silicate mass of the exchange, or an
        exchange split whose returned metal misses a volatile law by more than
        :data:`EXCHANGE_D_RESIDUAL_TOL` (``D_residual``).
    """
    bulk = {}
    for el, m in bulk_kg.items():
        if el in EXCHANGE_ELEMENTS:
            raise ValueError(
                f'{el} is not split: its bulk is the rock {el}, which CALLIOPE does not hold; '
                f'give the metal {el} mass fraction in w_fixed'
            )
        if el not in ELEMENTS:
            raise ValueError(f'bulk element {el!r} has no partition law; known: {ELEMENTS}')
        bulk[el] = _check(f'bulk_kg[{el!r}]', m)
    m_metal = _check('M_metal', M_metal)
    m_sil = _check('M_silicate', M_silicate, positive=True)
    p_eq = _check('P_eq', P_eq, positive=True)
    t_eq = _check('T_eq', T_eq, positive=True)
    if not isinstance(oxides, dict):
        raise ValueError(f'oxides must be a dict of oxide to wt%, got {oxides!r}')
    for ox, wt in oxides.items():
        if ox not in _OXIDES:
            raise ValueError(f'oxides[{ox!r}]: not an oxide of {sorted(_OXIDES)}')
        _check(f'oxides[{ox!r}]', wt)
    ex_entries, lk, slope = {}, {}, 0.0
    if exchange is None:
        if dIW is None:
            raise ValueError('dIW is required without exchange')
        d_iw = _check('dIW', dIW, signed=True)
    else:
        if dIW is not None:
            raise ValueError(
                'dIW is a result of the exchange balance; leave it out with exchange'
            )
        ex_entries, lk, slope = _exchange_laws(exchange, p_eq, t_eq)
        for ox in ('FeO', 'SiO2'):
            if ox not in oxides:
                raise ValueError(f'oxides must hold {ox!r} with exchange, got {sorted(oxides)}')
            _check(f'oxides[{ox!r}]', oxides[ox], positive=True)
        total = sum(oxides.values())
        if total > 100.0 * (1.0 + 1e-9):
            raise ValueError(f'oxides sum to {total!r} wt%, above 100: scale them to 100')
        if total < 95.0 * (1.0 - 1e-9):
            raise ValueError(
                f'oxides sum to {total!r} wt%, below 95: oxides must list at least 95 wt% of '
                'the silicate, each in wt%'
            )
        if 1.0 - cation_fraction(oxides, 'FeO') - cation_fraction(oxides, 'SiO2') <= 1e-12:
            raise ValueError('oxides need a cation other than Fe and Si for the exchange')
        d_iw = None  # each pass evaluates its laws at the dIW of its balance
        if m_metal == 0.0:
            raise ValueError('M_metal must be > 0 with exchange')
    fixed = {}
    for el, w in (w_fixed or {}).items():
        if el in lk:
            raise ValueError(f'w_fixed names {el!r}, which exchange solves')
        if el not in ELEMENTS or el in bulk:
            raise ValueError(f'w_fixed: {el!r} must be an element of {ELEMENTS} not in bulk_kg')
        fixed[el] = _check(f'w_fixed[{el!r}]', w)
        if fixed[el] >= 1.0:
            raise ValueError(f'w_fixed[{el!r}] = {w!r} must be below 1')
    if sum(fixed.values()) >= 1.0:
        raise ValueError(f'w_fixed {fixed} leaves no iron in the metal')
    if laws is not None and not isinstance(laws, dict):
        raise ValueError(f'laws must be a dict of element to law, got {laws!r}')
    extra = sorted(set(laws or {}) - set(bulk))
    if extra:
        raise ValueError(f'laws names elements outside bulk_kg: {extra}')
    names, entries = {**DEFAULT_LAWS, **(laws or {})}, {}
    for el in bulk:
        spec = names[el]
        try:
            entries[el] = check_law(get_law(el, spec) if isinstance(spec, str) else spec, el)
        except PartitionTableError as err:
            raise PartitionTableError(f'laws[{el!r}] = {spec!r:.60}: {err}') from err
    start = {**fixed, **dict.fromkeys(bulk, 0.0)}

    def balance(w, count=False):
        try:
            return _balance_at_mass(lk, slope, m_metal, m_sil, w, oxides, count)
        except _RootCount as err:
            law = exchange['Si']
            law = law if isinstance(law, str) else {k: ex_entries['Si'].get(k) for k in 'abcd'}
            raise ValueError(
                f'Si law {law} at P_eq {p_eq:g} GPa, T_eq {t_eq:g} K: {err}'
            ) from err

    def evaluate(w, w_melt):
        d, at_iw, melt = {}, d_iw, oxides
        if lk:
            ex = _exchange_flags(balance(w), m_metal, m_sil, w, oxides)
            at_iw, melt = ex['dIW_eq'], ex['oxides_end']
            w = {**w, **{el: ex[f'w_{el}'] for el in lk}}
        for el in bulk:
            try:
                d[el] = mass_D(entries[el], p_eq, t_eq, at_iw, w, w_melt, melt, nbo_t)
            except ValueError as err:
                raise ValueError(f'split of {el}: {err}') from err
        core, mantle = _masses(bulk, d, m_metal, m_sil)
        g = {el: core[el] / m_metal for el in bulk}
        return core, mantle, g, {el: mantle[el] / m_sil for el in ('H', 'C') if el in bulk}

    root_rule = 0
    if m_metal == 0.0:
        core, mantle, w = dict.fromkeys(bulk, 0.0), dict(bulk), start
    else:
        try:
            core, mantle, w = _plain_fixed_point(evaluate, start, fixed)
        except _Unsettled:
            core, mantle, w, root_rule = _relaxed_fixed_point(evaluate, start, fixed)
    for el, m in bulk.items():
        if not (
            core[el] >= 0.0
            and mantle[el] >= 0.0
            and abs(core[el] + mantle[el] - m) <= LEDGER_RTOL * m + LEDGER_ATOL
        ):
            raise RuntimeError(
                f'{el} ledger of the split fails: core {core[el]!r} + mantle '
                f'{mantle[el]!r} kg '
                f'against bulk {m!r} kg'
            )
    w_ret = {**fixed, **{el: core[el] / m_metal for el in bulk}} if m_metal else w
    if lk:
        ex = _exchange_flags(balance(w_ret, count=True), m_metal, m_sil, w_ret, oxides)
        if ex['x_FeO'] < FEO_FLOOR:
            raise ValueError(
                f'the end silicate FeO cation fraction {ex["x_FeO"]:.3g} is below '
                'FEO_FLOOR '
                f'{FEO_FLOOR:g}: the exchange laws are far outside their data there'
            )
        w_ret = {**w_ret, **{el: ex[f'w_{el}'] for el in lk}}
        if _iron(w_ret) < IRON_FLOOR:
            raise ValueError(
                f'the exchange leaves the metal with iron below {IRON_FLOOR:g}: {w_ret}'
            )
        d_iw, oxides = ex['dIW_eq'], ex['oxides_end']
    total, n = _metal_moles(w_ret)
    n_s, n_fe = n.get('S', 0.0), (1.0 - sum(w_ret.values())) / _mass('Fe')
    flags = {
        'metal': {
            'x_light': sum(n.values()) / total,
            'x_S': n_s / total,
            'S_over_Fe': n_s / n_fe,
            'beyond_FeS': int(n_s > n_fe),
            'root_rule': root_rule,
        }
    }
    w_melt = {el: mantle[el] / m_sil for el in ('H', 'C') if el in bulk}
    specs = {**names, **(exchange or {})}
    for el, entry in {**entries, **ex_entries}.items():
        dist = range_distance(entry, p_eq, t_eq, d_iw)
        flags[el] = {'out_of_range': int(any(v != 0.0 for v in dist.values())), **dist}
        if el in bulk:
            flags[el]['D_residual'] = 0.0
            if core[el] > 0.0:
                d = mass_D(entry, p_eq, t_eq, d_iw, w_ret, w_melt, oxides, nbo_t)
                flags[el]['D_residual'] = (
                    abs(core[el] - d * mantle[el] * m_metal / m_sil) / core[el]
                )
        label = specs[el] if isinstance(specs[el], str) else f'entry ({entry["source"][:40]})'
        ranges = tuple(entry[r] for r in ('P_range_GPa', 'T_range_K', 'dIW_range'))
        key = (el, label, entry['source']) + ranges
        if flags[el]['out_of_range'] and key not in _WARNED:
            _WARNED.add(key)
            shown = {k: round(v, 3) for k, v in dist.items()}
            log.warning(
                f'{el} partition law {label} evaluated outside its range: P_eq {p_eq:g} GPa, '
                f'T_eq {t_eq:g} K, dIW {d_iw:g} (distance {shown})'
            )
    if lk:
        worst = max((flags[el]['D_residual'] for el in bulk), default=0.0)
        if worst > EXCHANGE_D_RESIDUAL_TOL:
            raise RuntimeError(
                f'the metal of the final balance misses a volatile law: D_residual {worst:.3g} '
                f'above EXCHANGE_D_RESIDUAL_TOL {EXCHANGE_D_RESIDUAL_TOL:g}'
            )
        flags['balance'] = ex
    return core, mantle, flags
