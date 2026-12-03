"""Tests for `src/calliope/core_split.py`: the closed Fe-O-Si exchange balance.

Contract clauses: with O alone the O taken by the metal is the root in (0, F0) of the cubic
``n (N0 + n) (U0 - n) = K (F0 - n) (N0 + 2 n)^2``; with Si alone the Si is the root in
(0, min(S0, N0/2)) of the quartic ``s (F0 + 2 s)^2 (N0 - s) = K (S0 - s) (U0 + s) (N0 - 2 s)^2``
(Rubie et al. 2015, Eq. 5 and Eq. 6; K_D as in Fischer et al. 2015, Eq. 2); a silicate much
larger than the metal gives the open-buffer form of ``exchange_metal``; Fe, O and Si moles
close between start and end and both equilibrium conditions hold. Hypothesis tests use
``derandomize=True``. Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import math
import re
from decimal import Decimal, localcontext

import numpy as np
import pytest
from numpy.polynomial import Polynomial

from calliope import core_split, metal
from calliope.constants import M_earth
from calliope.core_split import exchange_balance, split_core_mantle
from calliope.metal import (
    KLB1,
    _mass,
    cation_fraction,
    exchange_metal,
    log10_D,
    silicate_units_per_kg,
)

hypothesis = pytest.importorskip('hypothesis')
from hypothesis import example, given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

# Metal and silicate of an Earth-mass planet at core_frac 0.325 [mol], KLB1 silicate
UNITS0 = silicate_units_per_kg(KLB1) * 0.675 * M_earth
FEO0 = cation_fraction(KLB1, 'FeO') * UNITS0
SIO20 = cation_fraction(KLB1, 'SiO2') * UNITS0
FE0 = 0.325 * M_earth / _mass('Fe')
# Fischer et al. 2015 Table 2 at 60 GPa, 4000 K: log10 K_D(O), log10 K_D(Si)
LOG10_K_O = 0.6 - 3800.0 / 4000.0 + 22.0 * 60.0 / 4000.0
LOG10_K_SI = 1.3 - 13500.0 / 4000.0


def _root(poly, hi, scale):
    """The one real root of poly (in n / scale) in (0, hi / scale), polished by Newton."""
    roots = [
        r.real for r in poly.roots() if abs(r.imag) <= 1e-9 * abs(r) and 0 < r.real < hi / scale
    ]
    assert len(roots) == 1, roots
    t, d = roots[0], poly.deriv()
    for _ in range(3):
        t -= poly(t) / d(t)
    return t * scale


def _cubic_o(k, fe0=FE0, units0=UNITS0, feo0=FEO0):
    """O moved by the O exchange alone, from its cubic (moles scaled by fe0)."""
    n0, u0, f0 = 1.0, units0 / fe0, feo0 / fe0
    n = Polynomial([0.0, 1.0])
    poly = n * (n0 + n) * (u0 - n) - k * (f0 - n) * (n0 + 2 * n) ** 2
    return _root(poly, feo0, fe0)


def _quartic_si(k, fe0=FE0, units0=UNITS0, feo0=FEO0, sio20=SIO20):
    """Si moved by the Si exchange alone, from its quartic (moles scaled by fe0)."""
    n0, u0, f0, s0 = 1.0, units0 / fe0, feo0 / fe0, sio20 / fe0
    s = Polynomial([0.0, 1.0])
    poly = s * (f0 + 2 * s) ** 2 * (n0 - s) - k * (s0 - s) * (u0 + s) * (n0 - 2 * s) ** 2
    return _root(poly, min(sio20, fe0 / 2), fe0)


def _closed(out, fe0=FE0, units0=UNITS0, feo0=FEO0, sio20=SIO20):
    """Fe, O and Si close to 1e-14 of their start and the mole fractions are the end moles."""
    n_o, n_si, fe, feo, sio2 = (out[k] for k in ('n_O', 'n_Si', 'Fe', 'FeO', 'SiO2'))
    assert min(n_o, n_si) >= 0 and min(fe, feo, sio2) > 0
    assert abs(fe + feo - (fe0 + feo0)) <= 1e-14 * (fe0 + feo0)
    assert abs(n_o + feo + 2 * sio2 - (feo0 + 2 * sio20)) <= 1e-14 * (feo0 + 2 * sio20)
    assert abs(n_si + sio2 - sio20) <= 1e-14 * sio20
    assert out['units'] == pytest.approx(units0 - n_o + n_si, rel=1e-14)
    tot = fe + n_o + n_si
    assert out['x_Fe'] == pytest.approx(fe / tot, rel=1e-14)
    assert out['x_FeO'] == pytest.approx(feo / out['units'], rel=1e-14)
    assert out['x_SiO2'] == pytest.approx(sio2 / out['units'], rel=1e-14)
    assert out['dIW'] == pytest.approx(2 * math.log10(out['x_FeO'] / out['x_Fe']), abs=1e-13)


def _new_axes():
    """A single-axis validation figure and the tick label size of the active style."""
    import matplotlib.pyplot as plt

    return (*plt.subplots(figsize=(7.2, 3.6)), plt.rcParams['xtick.labelsize'])


def _finish(fig, ax, size, legend_clear):
    """Legend outside the axes, tight layout, and the check that no text meets a line."""
    ax.minorticks_off()
    ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1.0), borderaxespad=0.0, fontsize=size)
    fig.tight_layout()
    legend_clear(fig)
    return fig


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_o_only_balance_is_the_root_of_its_cubic(validation_plot, legend_clear):
    """O exchange alone, pure Fe metal on the KLB1 silicate of an Earth-mass planet.

    Reference: Rubie et al. 2015, Eq. 5 with the O reaction FeO = Fe + O and K_D(O) =
    x_O x_Fe / x_FeO (Fischer et al. 2015, Eq. 2): the cubic of the module docstring, solved by
    numpy and polished. Discrimination: the open-buffer form at the start dIW (silicate FeO not
    drawn down, x_Fe = 1) puts more O in the metal at every K, and more than 20 % more at the
    Fischer et al. 2015 value (60 GPa, 4000 K).
    """
    log10_k = np.linspace(-2.0, 1.0, 7)
    code, known, open_start = [], [], []
    d_iw0 = 2 * math.log10(FEO0 / UNITS0)
    for lk in (*log10_k, LOG10_K_O):
        out = exchange_balance(FE0, UNITS0, FEO0, SIO20, {'O': lk})
        n_ref = _cubic_o(10.0**lk)
        assert out['n_O'] == pytest.approx(n_ref, rel=1e-12)
        assert out['n_Si'] == 0.0
        _closed(out)
        x_o = out['n_O'] / (FE0 + 2 * out['n_O'])
        x_open = 10.0**lk * 10.0 ** (d_iw0 / 2)
        assert x_open > x_o
        code.append(x_o)
        known.append(n_ref / (FE0 + 2 * n_ref))
        open_start.append(x_open)
    fischer = exchange_balance(FE0, UNITS0, FEO0, SIO20, {'O': LOG10_K_O})
    assert open_start[-1] > 1.2 * code[-1]
    assert -3.0 < fischer['dIW'] < d_iw0  # the metal takes FeO, the silicate gets more reduced
    assert 0.02 < fischer['x_O'] < 0.06  # 1 to 1.5 wt% O for Fischer at 60 GPa, 4000 K

    k_line = np.linspace(-2.0, 1.0, 25)
    line = [_cubic_o(10.0**lk) for lk in k_line]

    def figure():
        fig, ax, size = _new_axes()
        ax.semilogy(k_line, [n / (FE0 + 2 * n) for n in line], '-', label='cubic')
        ax.semilogy(log10_k, code[:-1], 'o', label='balance')
        ax.semilogy(log10_k, open_start[:-1], '--', label='open form')
        ax.semilogy([LOG10_K_O], [code[-1]], 's', label='Fischer, 60 GPa')
        ax.set_xlabel('log10 K_D(O)', fontsize=size)
        ax.set_ylabel('metal O mole fraction', fontsize=size)
        return _finish(fig, ax, size, legend_clear)

    validation_plot(figure, 'core_split_exchange_o_cubic')


def _one_fe_root(k):
    """Si moved by a reaction that takes 1 Fe per Si (a wrong stoichiometry, for contrast)."""
    s = Polynomial([0.0, 1.0])
    n0, u0, f0, s0 = 1.0, UNITS0 / FE0, FEO0 / FE0, SIO20 / FE0
    return _root(
        s * (f0 + s) ** 2 * n0 - k * (s0 - s) * u0 * (n0 - s) ** 2, min(SIO20, FE0), FE0
    )


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_si_only_balance_is_the_root_of_its_quartic(validation_plot, legend_clear):
    """Si exchange alone: SiO2 + 2 Fe = Si + 2 FeO (Rubie et al. 2015, Eq. 6) on KLB1.

    Reference: the quartic of the module docstring, solved by numpy and polished, over log10
    K_Si from -4 to 0 and at the Fischer et al. 2015 value (60 GPa, 4000 K). The reaction makes
    FeO, so the end FeO is above the start; discrimination: a reaction with 1 Fe per Si moves
    the root by more than 1 % at every K.
    """
    log10_k = np.linspace(-4.0, 0.0, 5)
    code = []
    for lk in (*log10_k, LOG10_K_SI):
        out = exchange_balance(FE0, UNITS0, FEO0, SIO20, {'Si': lk})
        s_ref = _quartic_si(10.0**lk)
        assert out['n_Si'] == pytest.approx(s_ref, rel=1e-12)
        assert out['n_O'] == 0.0
        _closed(out)
        assert out['x_FeO'] > FEO0 / UNITS0
        assert abs(_one_fe_root(10.0**lk) / s_ref - 1.0) > 0.01
        code.append(out['x_Si'])
    k_line = np.linspace(-4.0, 0.0, 25)
    quartic = [(s := _quartic_si(10.0**lk)) / (FE0 - s) for lk in k_line]
    one_fe = [_one_fe_root(10.0**lk) / FE0 for lk in k_line]  # metal total stays FE0

    def figure():
        fig, ax, size = _new_axes()
        ax.semilogy(k_line, quartic, '-', label='quartic')
        ax.semilogy(log10_k, code[:-1], 'o', label='balance')
        ax.semilogy(k_line, one_fe, '--', label='1 Fe per Si')
        ax.semilogy([LOG10_K_SI], [code[-1]], 's', label='Fischer, 60 GPa')
        ax.set_xlabel('log10 K_D(Si)', fontsize=size)
        ax.set_ylabel('metal Si mole fraction', fontsize=size)
        return _finish(fig, ax, size, legend_clear)

    validation_plot(figure, 'core_split_exchange_si_quartic')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_a_large_silicate_gives_the_open_buffer_form(validation_plot, legend_clear):
    """A silicate much larger than the metal keeps its FeO, so the closed O balance tends to the
    open form of ``exchange_metal``, x_O = K 10^(dIW/2) at dIW = 2 log10(x_FeO,start /
    x_Fe,end).

    Reference: that open form. Over a silicate 1 to 10^6 times the Earth-like one, the gap to it
    falls at every step, as 1 / size from 100 times on (slope -1 to 0.05 per decade), and is
    below 1e-6 at 10^6; at the Earth-like size it is more than 1 %. At every size the returned
    state meets ``exchange_metal`` at its own dIW to 1e-12 (same K_D definition).
    """
    entry = {
        'form': 'exchange_KD', 'element': 'O', 'a': LOG10_K_O, 'b': 0.0, 'c': 0.0, 'd': 0.0,
        'e': 0.0, 'dIW_factor': 1.0, 'eps': {},
    }  # fmt: skip

    def open_x(d_iw):
        return exchange_metal({'O': entry}, 60.0, 4000.0, d_iw, elements=('O',))['O']

    scales = 10.0 ** np.arange(0, 7)
    gap = []
    for scale in scales:
        out = exchange_balance(
            FE0, UNITS0 * scale, FEO0 * scale, SIO20 * scale, {'O': LOG10_K_O}
        )
        assert out['x_O'] == pytest.approx(open_x(out['dIW']), rel=1e-12)
        gap.append(abs(out['x_O'] / open_x(2 * math.log10(FEO0 / UNITS0 / out['x_Fe'])) - 1.0))
    gap = np.array(gap)
    assert gap[0] > 0.01 and gap[-1] < 1e-6 and np.all(np.diff(gap) < 0)
    assert np.allclose(np.diff(np.log10(gap[2:])), -1.0, atol=0.05)

    def figure():
        fig, ax, size = _new_axes()
        ax.loglog(scales, gap, 'o', label='closed balance')
        ax.loglog(scales, gap[3] * scales[3] / scales, '--', alpha=0.7, label='1 / size')
        ax.set_xlabel('silicate size / Earth-like silicate', fontsize=size)
        ax.set_ylabel('gap to the open form', fontsize=size)
        return _finish(fig, ax, size, legend_clear)

    validation_plot(figure, 'core_split_exchange_open_limit')


@pytest.mark.physics_invariant
@settings(max_examples=60, derandomize=True, deadline=None)
@given(
    lk_o=st.floats(-6.0, 6.0),
    lk_si=st.floats(-6.0, 6.0),
    feo_frac=st.floats(1e-4, 0.3),
    metal=st.floats(0.05, 3.0),
)
def test_joint_balance_meets_both_laws_and_closes_the_ledger(lk_o, lk_si, feo_frac, metal):
    """O and Si together, over log10 K from -6 to 6, a silicate FeO share from 1e-4 to 0.3 and a
    metal from 0.05 to 3 times the KLB1 case: both conditions hold to 1e-10 in log10, Fe, O and
    Si close, every reservoir stays positive (seed fixed by derandomize)."""
    fe0, feo0 = FE0 * metal, UNITS0 * feo_frac
    out = exchange_balance(fe0, UNITS0, feo0, SIO20, {'O': lk_o, 'Si': lk_si})
    _closed(out, fe0=fe0, feo0=feo0)
    assert math.log10(out['x_O'] * out['x_Fe'] / out['x_FeO']) == pytest.approx(lk_o, abs=1e-10)
    lhs = math.log10(out['x_Si'] * out['x_FeO'] ** 2 / (out['x_SiO2'] * out['x_Fe'] ** 2))
    assert lhs == pytest.approx(lk_si, abs=1e-10)


# --- the balance inside split_core_mantle --------------------------------------------------

M_METAL, M_SIL = 0.325 * M_earth, 0.675 * M_earth
BULK = {'H': 1.5e20, 'C': 1.5e19, 'N': 8.0e18, 'S': 8.0e20}
FISCHER = {'O': 'fischer2015_t2', 'Si': 'fischer2015_t2'}


def _x_fe(w):
    """x'_Fe of a metal of mass fractions w (H and C left out of the basis)."""
    total, n = metal._metal_moles(w, exclude=('H', 'C'))
    return (total - sum(n.values())) / total


@pytest.mark.physics_invariant
def test_exchange_split_keeps_the_metal_mass_and_closes_every_ledger():
    """Fischer laws, KLB1 silicate, Earth-like metal and volatiles at 60 GPa and 4000 K.

    The end metal (Fe, O and Si of the moved moles plus the volatile core masses) is M_metal
    and the end silicate is M_silicate, both to 1e-12; Fe, O and Si close to 1e-12; both laws
    hold to 1e-10; an oxide that does not exchange keeps its mass, and the end oxides sum to 100
    wt% less the part KLB1 leaves out, both to 1e-12; dIW_eq is 2 log10(x_FeO / x'_Fe) of the returned silicate and metal; the
    volatile ledger holds and both exchange laws are in range at this point.
    """
    core, mantle, flags = split_core_mantle(BULK, M_METAL, M_SIL, exchange=FISCHER)
    bal = flags['balance']
    m_fe, m_o, m_si = _mass('Fe'), _mass('O'), _mass('Si')
    fe_end = bal['M_metal_start'] / m_fe + bal['n_O'] - 2 * bal['n_Si']
    metal_end = fe_end * m_fe + bal['n_O'] * m_o + bal['n_Si'] * m_si + sum(core.values())
    assert metal_end == pytest.approx(M_METAL, rel=1e-12)
    sil_end = (
        bal['M_silicate_start'] - bal['n_O'] * (m_fe + m_o) + bal['n_Si'] * (2 * m_fe - m_si)
    )
    assert sil_end == pytest.approx(M_SIL, rel=1e-12)
    assert max(abs(bal[k]) for k in ('ledger_Fe', 'ledger_O', 'ledger_Si')) <= 1e-12
    assert max(abs(bal['residual_O']), abs(bal['residual_Si'])) <= 1e-10
    assert bal['w_O'] == pytest.approx(bal['n_O'] * m_o / M_METAL, rel=1e-14)
    w = {**{el: core[el] / M_METAL for el in BULK}, 'O': bal['w_O'], 'Si': bal['w_Si']}
    x_feo = cation_fraction(bal['oxides_end'], 'FeO')
    assert bal['dIW_eq'] == pytest.approx(2 * math.log10(x_feo / _x_fe(w)), abs=1e-12)
    assert bal['oxides_end']['FeO'] > KLB1['FeO']  # the Si exchange makes FeO
    scale = bal['M_silicate_start'] / M_SIL  # the part oxides leave out keeps its mass
    assert bal['oxides_end']['MgO'] == pytest.approx(KLB1['MgO'] * scale, rel=1e-12)
    total = sum(bal['oxides_end'].values())
    assert total == pytest.approx(100.0 - (100.0 - sum(KLB1.values())) * scale, rel=1e-12)
    for el, m in BULK.items():
        assert core[el] + mantle[el] == pytest.approx(m, rel=1e-12)
    assert flags['O']['out_of_range'] == 0 and flags['Si']['out_of_range'] == 0


@pytest.mark.physics_invariant
def test_exchange_split_without_volatiles_is_the_balance_of_its_start_reservoirs():
    """With no volatile the split solves the balance of its start metal and silicate: the same
    n_O and n_Si as exchange_balance on those reservoirs, to 1e-12."""
    _, _, flags = split_core_mantle({}, M_METAL, M_SIL, exchange=FISCHER)
    bal = flags['balance']
    units0 = silicate_units_per_kg(KLB1) * bal['M_silicate_start']
    ref = exchange_balance(
        bal['M_metal_start'] / _mass('Fe'),
        units0,
        cation_fraction(KLB1, 'FeO') * units0,
        cation_fraction(KLB1, 'SiO2') * units0,
        {'O': LOG10_K_O, 'Si': LOG10_K_SI},
    )
    assert bal['n_O'] == pytest.approx(ref['n_O'], rel=1e-12)
    assert bal['n_Si'] == pytest.approx(ref['n_Si'], rel=1e-12)
    assert bal['dIW_eq'] == pytest.approx(ref['dIW'], abs=1e-12)


@pytest.mark.parametrize(
    ('kwargs', 'match'),
    [
        ({'exchange': FISCHER, 'dIW': -2.0}, 'dIW is a result of the exchange balance'),
        ({}, 'dIW is required without exchange'),
        ({'exchange': FISCHER, 'w_fixed': {'O': 0.01}}, "w_fixed names 'O'"),
        ({'exchange': {'S': 'suer2023_line'}}, "exchange takes 'O' and 'Si'"),
        ({'exchange': {}}, "exchange takes 'O' and 'Si'"),
        ({'exchange': ['O']}, "exchange takes 'O' and 'Si'"),
    ],
    ids=['dIW given', 'no dIW', 'O in w_fixed', 'S exchanged', 'empty', 'list'],
)
def test_exchange_inputs_outside_their_domain_are_refused(kwargs, match):
    """Each refusal names its input."""
    with pytest.raises(ValueError, match=match):
        split_core_mantle(BULK, M_METAL, M_SIL, **kwargs)


def test_exchange_with_a_D_law_of_another_element_or_no_metal_is_refused():
    """A law that is not an exchange law of its element, and a metal of 0 kg, are refused."""
    with pytest.raises(metal.PartitionTableError, match='exchange'):
        split_core_mantle(BULK, M_METAL, M_SIL, exchange={'O': 'tagawa2021_eq2'})
    with pytest.raises(ValueError, match='M_metal must be > 0 with exchange'):
        split_core_mantle(BULK, 0.0, M_SIL, exchange=FISCHER)


def test_end_silicate_feo_below_the_floor_is_refused():
    """A silicate with 1e-3 wt% FeO (x_FeO 7e-6, above FEO_FLOOR) and K_O = 10^4: the exchange
    takes x_FeO below FEO_FLOOR, so the floor applies to the end silicate: refused."""
    oxides = {**KLB1, 'FeO': 1e-3, 'MgO': KLB1['MgO'] + KLB1['FeO'] - 1e-3}
    assert cation_fraction(oxides, 'FeO') > core_split.FEO_FLOOR
    entry = {**metal.get_law('O', 'fischer2015_t2'), 'a': 4.0, 'b': 0.0, 'c': 0.0}
    with pytest.raises(ValueError, match='FEO_FLOOR'):
        split_core_mantle({}, M_METAL, M_SIL, exchange={'O': entry}, oxides=oxides)


# Fischer et al. 2015 Table 2 (a, b, c), supplement Table A3 ranges, Tables A7 (Si) and A8 (O)
FISCHER_T2 = {
    'O': ((0.6, -3800.0, 22.0), ((5.0, 100.0), (2073.0, 5700.0), (-4.04, -0.59)),
          [[0.175, -381.0, -4.91], [-381.0, 853000.0, 9820.0], [-4.91, 9820.0, 184.0]]),
    'Si': ((1.3, -13500.0, 0.0), ((6.0, 100.0), (2273.0, 5700.0), (-4.04, -0.59)),
           [[0.106, -295.0, 0.0], [-295.0, 843000.0, 0.0], [0.0, 0.0, 0.0]]),
}  # fmt: skip


@pytest.mark.reference_pinned
def test_fischer2015_t2_is_table_2_with_the_ranges_of_its_data(validation_plot, legend_clear):
    """a, b, c of Fischer et al. 2015 Table 2 (p. 184); P, T and dIW ranges of the fit rows of
    supplement Table A3; the covariance of (a, b, c) from Tables A7 (Si) and A8 (O). The plot
    gives log10 K_D at 60 GPa over the T range of the data with the 1-sigma band of the fit."""
    t = np.linspace(2073.0, 5700.0, 30)
    band = {}
    for el, (coef, ranges, cov) in FISCHER_T2.items():
        entry = metal.get_law(el, 'fischer2015_t2')
        assert (entry['form'], entry['basis'], entry['placeholder']) == (
            'exchange_KD',
            'mole',
            True,
        )
        assert (entry['a'], entry['b'], entry['c']) == coef
        assert (
            tuple(tuple(entry[k]) for k in ('P_range_GPa', 'T_range_K', 'dIW_range')) == ranges
        )
        assert np.array_equal(np.asarray(entry['covariance'])[:3, :3], cov)
        assert not np.any(np.asarray(entry['covariance'])[3:])
        assert entry['doi'] == '10.1016/j.gca.2015.06.026'
        jac = np.column_stack([np.ones_like(t), 1 / t, 60.0 / t])
        mid = np.array([log10_D(entry, 60.0, tk, 0.0) for tk in t])
        assert np.allclose(mid, jac @ np.array(coef), rtol=0, atol=1e-12)
        band[el] = (mid, np.sqrt(np.einsum('ij,jk,ik->i', jac, np.array(cov), jac)))

    def figure():
        fig, ax, size = _new_axes()
        for el, (mid, sd) in band.items():
            (line,) = ax.plot(t, mid, '-', label=f'{el}, Table 2')
            ax.fill_between(t, mid - sd, mid + sd, color=line.get_color(), alpha=0.3, lw=0,
                            label=f'{el}, 1 sigma')  # fmt: skip
        ax.set_xlabel('T [K], at 60 GPa', fontsize=size)
        ax.set_ylabel('log10 K_D', fontsize=size)
        return _finish(fig, ax, size, legend_clear)

    validation_plot(figure, 'core_split_exchange_fischer2015')


# --- a mole-basis D law of Si (log10 K_D = log10 D + dIW) ----------------------------------

SI_D = {
    **metal.get_law('Si', 'fischer2015_t2'),
    'form': 'log10_linear', 'quantity': 'D', 'silicate_basis': 'single_cation',
    'a': -1.0, 'b': 0.0, 'c': 0.0, 'd': 0.0, 'e': 0.0, 'covariance': [],
}  # fmt: skip


def test_a_mole_basis_D_law_of_si_loads_and_other_d_forms_are_refused():
    """A log10_linear D law of Si on the mole basis over single cations is a valid Si law of a
    table; a mass basis, an e term and an eps term are refused, naming the field."""
    table = {**metal.load_partition_table(), 'Si': dict(SI_D)}
    metal.check_partition_table(table, ('Si',))
    for change, field in (
        ({'basis': 'mass'}, 'basis'),
        ({'e': 0.1}, "'e'"),
        ({'eps': {'O': 1.0}}, 'eps'),
    ):
        bad = {**table, 'Si': {**SI_D, **change}}
        with pytest.raises(metal.PartitionTableError, match=field):
            metal.check_partition_table(bad, ('Si',))


@pytest.mark.parametrize('d_iw', [-3.0, -1.0, 0.5])
def test_exchange_metal_takes_the_si_D_law_as_K_D_equal_to_D_10_dIW(d_iw):
    """x_Si of the D law is D x_SiO2 (10^a x_SiO2 at d = 0), the same as an exchange_KD law
    with log10 K_D = a + dIW at that dIW, to 1e-14; a d term scales D by 10^(d dIW)."""
    table = metal.load_partition_table()
    x_d = exchange_metal({**table, 'Si': SI_D}, 60.0, 4000.0, d_iw, elements=('Si',))['Si']
    k_form = {**table['Si'], 'a': -1.0 + d_iw, 'b': 0.0, 'c': 0.0}
    x_k = exchange_metal({**table, 'Si': k_form}, 60.0, 4000.0, d_iw, elements=('Si',))['Si']
    assert x_d == pytest.approx(x_k, rel=1e-14)
    assert x_d == pytest.approx(0.1 * cation_fraction(KLB1, 'SiO2'), rel=1e-14)
    tilted = exchange_metal(
        {**table, 'Si': {**SI_D, 'd': 0.5}}, 60.0, 4000.0, d_iw, elements=('Si',)
    )
    assert tilted['Si'] == pytest.approx(x_d * 10 ** (0.5 * d_iw), rel=1e-14)


@pytest.mark.physics_invariant
def test_exchange_split_with_a_si_D_law_of_si4_equals_its_K_D_law():
    """With O exchanged, a Si D law with d dIW_factor = -1 (Si4+: log10 D = log10 K_D - dIW)
    ends where x_Si / x_SiO2 = D(dIW_eq) to 1e-10 in log10, and equals the split of the
    exchange_KD law with the same a, b, c to 1e-12."""
    k_law = {**metal.get_law('Si', 'fischer2015_t2'), 'a': -1.0, 'b': 0.0, 'c': 0.0}
    splits = [
        split_core_mantle({}, M_METAL, M_SIL, exchange={'O': 'fischer2015_t2', 'Si': law})[2]
        for law in ({**SI_D, 'd': -1.0}, k_law)
    ]
    bal = splits[0]['balance']
    total, n = metal._metal_moles({'O': bal['w_O'], 'Si': bal['w_Si']})
    x_sio2 = cation_fraction(bal['oxides_end'], 'SiO2')
    assert math.log10(n['Si'] / total / x_sio2) == pytest.approx(
        -1.0 - bal['dIW_eq'], abs=1e-10
    )
    for key in ('w_O', 'w_Si', 'dIW_eq', 'x_FeO'):
        assert bal[key] == pytest.approx(splits[1]['balance'][key], rel=1e-12)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_closed_single_stage_against_siebert_2012_report_case(validation_plot, legend_clear):
    """Report case, no tolerance against the data: Fischer et al. 2015 laws at the Siebert et
    al. 2012 single stage (53 GPa, 3600 K; p. 196: 1.3 wt% O and 6 wt% Si at IW-2.3 with 8 wt%
    FeO in the mantle). Siebert et al. 2012 is part of the Fischer et al. 2015 data, so it is
    not an independent check. Over a start FeO of 0.5 to 16 wt% (other KLB1 oxides scaled to the
    KLB1 sum) the ledgers close, and the Si exchange makes FeO: the end silicate FeO stays above
    8 wt% and dIW_eq above IW-2.3, so the closed single stage from a pure Fe metal does not
    reach the end state of Siebert et al. (2012).
    """
    total = sum(KLB1.values())
    start = np.linspace(0.5, 16.0, 8)
    rows = []
    for feo in start:
        scale = (total - feo) / (total - KLB1['FeO'])
        oxides = {ox: (feo if ox == 'FeO' else wt * scale) for ox, wt in KLB1.items()}
        _, _, flags = split_core_mantle(
            {}, M_METAL, M_SIL, P_eq=53.0, T_eq=3600.0, exchange=FISCHER, oxides=oxides
        )
        bal = flags['balance']
        assert max(abs(bal[k]) for k in ('ledger_Fe', 'ledger_O', 'ledger_Si')) <= 1e-12
        rows.append(
            (100 * bal['w_O'], 100 * bal['w_Si'], bal['dIW_eq'], bal['oxides_end']['FeO'])
        )
    w_o, w_si, d_iw, feo_end = (np.array(c) for c in zip(*rows))
    assert feo_end.min() > 8.0 and d_iw.min() > -2.3
    assert np.all(np.diff(w_o) > 0) and np.all(np.diff(w_si) < 0)

    def figure():
        import matplotlib.pyplot as plt

        size = plt.rcParams['xtick.labelsize']
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.2), sharex=True)
        ax1.plot(start, w_o, 'o-', label='O')
        ax1.plot(start, w_si, 's-', label='Si')
        ax1.axhline(1.3, ls='--', color=ax1.lines[0].get_color(), alpha=0.6, label='Siebert O')
        ax1.axhline(6.0, ls=':', color=ax1.lines[1].get_color(), alpha=0.8, label='Siebert Si')
        ax1.set_ylabel('metal wt%', fontsize=size)
        ax2.plot(start, d_iw, 'o-', label='balance')
        ax2.axhline(-2.3, ls='--', alpha=0.6, label='Siebert')
        ax2.set_ylabel('dIW', fontsize=size)
        for ax in (ax1, ax2):
            ax.minorticks_off()
        fig.supxlabel('start silicate FeO [wt%]', fontsize=size)
        ax1.legend(loc='upper left', bbox_to_anchor=(1.0, 1.0), fontsize=size)
        ax2.legend(loc='upper left', bbox_to_anchor=(1.0, 1.0), fontsize=size)
        fig.tight_layout()
        legend_clear(fig)
        return fig

    validation_plot(figure, 'core_split_exchange_siebert2012')


def test_exchange_split_asserts_that_the_returned_metal_meets_every_law(monkeypatch):
    """An exchange split raises RuntimeError when a volatile law misses the returned metal by
    more than EXCHANGE_D_RESIDUAL_TOL (here set to 0 to trip it); the default bound passes."""
    _, _, flags = split_core_mantle(BULK, M_METAL, M_SIL, exchange=FISCHER)
    assert 0.0 < max(flags[el]['D_residual'] for el in BULK) <= 1e-9
    assert core_split.EXCHANGE_D_RESIDUAL_TOL == pytest.approx(1e-9, rel=1e-15)
    monkeypatch.setattr(core_split, 'EXCHANGE_D_RESIDUAL_TOL', 0.0)
    with pytest.raises(RuntimeError, match='D_residual'):
        split_core_mantle(BULK, M_METAL, M_SIL, exchange=FISCHER)


def test_exchange_balance_raises_when_a_law_misses_balance_tol(monkeypatch):
    """The returned state must meet each law to BALANCE_TOL: with the bound below 0, the
    residual of a converged balance (round-off, or exactly 0) raises RuntimeError."""
    out = exchange_balance(FE0, UNITS0, FEO0, SIO20, {'O': LOG10_K_O, 'Si': LOG10_K_SI})
    assert max(abs(out['residual_O']), abs(out['residual_Si'])) <= 1e-10
    assert core_split.BALANCE_TOL == pytest.approx(1e-10, rel=1e-15)
    monkeypatch.setattr(core_split, 'BALANCE_TOL', -1.0)
    with pytest.raises(RuntimeError, match='misses its laws'):
        exchange_balance(FE0, UNITS0, FEO0, SIO20, {'O': LOG10_K_O, 'Si': LOG10_K_SI})


def test_a_broken_si_ledger_alone_raises():
    """A start state with 1e-9 more SiO2, 2e-9 less FeO and 2e-9 more Fe (relative to the SiO2)
    keeps the Fe and O ledgers and both masses, and breaks only the Si ledger: RuntimeError."""
    lk = {'O': LOG10_K_O, 'Si': LOG10_K_SI}
    w = {'S': 0.01}
    bal = core_split._balance_at_mass(lk, 0.0, M_METAL, M_SIL, w, KLB1)
    flags = core_split._exchange_flags(bal, M_METAL, M_SIL, w, KLB1)
    assert abs(flags['ledger_Si']) <= 1e-12
    d = 1e-9 * bal['S0']
    broken = {**bal, 'S0': bal['S0'] + d, 'F0': bal['F0'] - 2 * d, 'N0': bal['N0'] + 2 * d}
    with pytest.raises(RuntimeError, match='breaks a ledger') as err:
        core_split._exchange_flags(broken, M_METAL, M_SIL, w, KLB1)
    led = {k: float(v) for k, v in re.findall(r"'ledger_(\w+)': ([-+.\de]+)", str(err.value))}
    assert led['Si'] == pytest.approx(1e-9, rel=1e-5)
    assert max(abs(led['Fe']), abs(led['O'])) <= 1e-12


@pytest.mark.parametrize('broken', ['metal', 'silicate'])
def test_a_broken_metal_or_silicate_mass_alone_raises(broken):
    """With every ledger closed, an M_metal 1e-9 above the end metal (S at 1 % of M_metal), or
    a start silicate 1e-9 above the one solved, raises RuntimeError; the message gives that
    end mass off its target by the miss this makes and the other on its target to 1e-12."""
    lk, w = {'O': LOG10_K_O, 'Si': LOG10_K_SI}, {'S': 0.01}
    bal = core_split._balance_at_mass(lk, 0.0, M_METAL, M_SIL, w, KLB1)
    m_metal, miss = M_METAL, 1e-9 * bal['M_silicate_start'] / M_SIL
    if broken == 'metal':
        m_metal, miss = M_METAL * (1.0 + 1e-9), (1.0 + 0.01 * 1e-9) / (1.0 + 1e-9) - 1.0
    else:
        bal = {**bal, 'M_silicate_start': bal['M_silicate_start'] * (1.0 + 1e-9)}
    with pytest.raises(RuntimeError, match='breaks a ledger') as err:
        core_split._exchange_flags(bal, m_metal, M_SIL, w, KLB1)
    led = [float(v) for v in re.findall(r"'ledger_\w+': ([-+.\de]+)", str(err.value))]
    assert len(led) == 3 and max(abs(v) for v in led) <= 1e-12
    num = r'([-+.\de]+)'
    got = re.search(rf'end metal {num} kg against {num}, end silicate {num} kg against {num}',
                    str(err.value))  # fmt: skip
    rel = {
        k: float(got[i]) / float(got[i + 1]) - 1.0 for k, i in (('metal', 1), ('silicate', 3))
    }
    assert rel[broken] == pytest.approx(miss, rel=1e-3)
    assert abs(rel['silicate' if broken == 'metal' else 'metal']) <= 1e-12


@pytest.mark.physics_invariant
def test_fitted_si_D_law_with_O_exchanged_has_one_root_and_meets_its_laws(monkeypatch):
    """A Si D law of slope 0.05 (d = -0.95) with O exchanged: the split counts its returned
    balance once, with 1 root, and closes its ledgers."""
    counts, count = [], core_split._count_roots

    def spy(*args):
        counts.append(len(count(*args)))
        return counts[-1] * [0.5]

    monkeypatch.setattr(core_split, '_count_roots', spy)
    law = {**SI_D, 'd': -0.95}
    bal = split_core_mantle({}, M_METAL, M_SIL, exchange={'O': 'fischer2015_t2', 'Si': law})[2][
        'balance'
    ]
    assert counts == [1]
    assert max(abs(bal[k]) for k in ('ledger_Fe', 'ledger_O', 'ledger_Si')) <= 1e-12


def test_split_counts_the_roots_of_its_returned_balance_only(monkeypatch):
    """A constant D of Si (slope 1) with O at 60 GPa, 4000 K: the start-Fe search passes a
    start Fe whose balance has 3 roots, while the returned balance has 1. The split counts only
    the returned balance and closes its ledgers."""
    counts, count = [], core_split._count_roots

    def spy(*args):
        counts.append(len(count(*args)))
        return counts[-1] * [0.5]

    monkeypatch.setattr(core_split, '_count_roots', spy)
    law = {**SI_D, 'a': 0.0}
    bal = split_core_mantle({}, M_METAL, M_SIL, exchange={'O': 'fischer2015_t2', 'Si': law})[2][
        'balance'
    ]
    assert counts == [1]
    assert max(abs(bal[k]) for k in ('ledger_Fe', 'ledger_O', 'ledger_Si')) <= 1e-12


def test_a_balance_with_3_roots_is_refused():
    """At slope 1 (a constant D of Si) with O exchanged this balance has 3 roots, one near
    n_Si / SiO2 = 0.545: ValueError listing them."""
    with pytest.raises(ValueError, match=r'3 roots.*0\.545'):
        exchange_balance(1e-3, 1.0, 0.1, 0.4, {'O': -2.0, 'Si': 0.1549}, 0.0, 1.0)


def test_a_root_count_of_0_beside_a_balance_is_refused(monkeypatch):
    """A count of 0 roots where the solver finds a balance (it solves without the count) is a
    failed count, not a pass."""
    args = (0.1, 2.0, 0.5, 1.0, {'O': -1.0, 'Si': 0.0}, 0.0, 0.0001)
    monkeypatch.setattr(core_split, '_count_roots', lambda *a: [])
    out = exchange_balance(*args, count_roots=False)
    assert max(abs(out['residual_O']), abs(out['residual_Si'])) <= 1e-10
    with pytest.raises(core_split._RootCount, match='finds no root') as err:
        exchange_balance(*args)
    assert not isinstance(err.value, core_split._ManyRoots)


@pytest.mark.parametrize(
    ('n_other', 'expected'),
    [
        (0.0, [0.035060572257, 0.093664285569, 0.533100449028]),
        (0.01, [0.04003913300691, 0.07987405493808, 0.539893600896]),
        (0.05, [0.5639848887961]),
    ],
)
def test_root_count_finds_the_roots_of_an_independent_solution(n_other, expected):
    """Canary: the roots of N0 0.1, U0 2, F0 0.5, S0 1 mol, log10 K 0 (Si) and -1 (O) at slope
    1 with n_other mol of other metal elements, from a 40-digit solution of the 2 laws written
    apart from CALLIOPE, as n_Si / S0 to 1e-8; at slope 0 the same reservoirs have 1 root."""
    args = (0.1, 2.0, 0.5, 1.0, {'O': -1.0, 'Si': 0.0}, n_other)
    assert core_split._count_roots(*args, 1.0) == pytest.approx(expected, rel=1e-8)
    assert len(core_split._count_roots(*args, 0.0)) == 1


def test_a_balance_solved_without_the_count_returns_1_of_its_3_roots():
    """count_roots=False solves the 3-root balance of the refusal test without the count: it
    returns 1 of the 3 roots the count finds (to 1e-8), which meets both laws to 1e-10."""
    args = (1e-3, 1.0, 0.1, 0.4, {'O': -2.0, 'Si': 0.1549}, 0.0, 1.0)
    roots = core_split._count_roots(*args)
    out = exchange_balance(*args, count_roots=False)
    assert len(roots) == 3
    assert min(abs(out['n_Si'] / 0.4 / r - 1.0) for r in roots) <= 1e-8
    assert max(abs(out['residual_O']), abs(out['residual_Si'])) <= 1e-10


def test_exchange_laws_out_of_their_range_are_flagged():
    """At 2 GPa, below the pressures of the Fischer et al. 2015 data, both exchange laws give
    out_of_range 1 with the distance of 2 GPa below their range; 2500 K is inside it."""
    _, _, flags = split_core_mantle({}, M_METAL, M_SIL, P_eq=2.0, T_eq=2500.0, exchange=FISCHER)
    laws = {el: metal.get_law(el, 'fischer2015_t2') for el in ('O', 'Si')}
    for el, law in laws.items():
        assert flags[el]['out_of_range'] == 1
        assert flags[el]['P_GPa'] == pytest.approx(law['P_range_GPa'][0] - 2.0, abs=1e-12)
        assert law['T_range_K'][0] < 2500.0 and flags[el]['T_K'] == 0.0


def test_root_count_finds_the_3_roots_at_slope_one_half():
    """Canary at slope 0.5, where every log10 term of the Si law moves with the slope: the 3
    roots of an independent 40-digit solution of the 2 laws, as n_Si / S0 to 1e-8."""
    roots = core_split._count_roots(
        0.0015, 3.2061, 0.0857, 3.1081, {'O': -0.4, 'Si': -0.24}, 0.0, 0.5
    )
    assert roots == pytest.approx(
        [3.3611991764376e-4, 1.89916715780791e-3, 0.898885654300953], rel=1e-8
    )
    assert len(roots) == 3


def test_a_balance_whose_count_needs_2_million_boxes_is_solved():
    """At slope -1 with the root near Fe exhaustion (2 n_Si close to N0), the count needs about
    2.1 million boxes and finds the 1 root of an independent 40-digit solution."""
    args = (8.12293373473107e-4, 1.0, 4.513614805137928e-3, 0.5327007302995479)
    lk = {'O': -3.8177551810929433, 'Si': 1.5347483271715525}
    bal = exchange_balance(*args, lk, 0.0, -1.0)
    assert bal['n_Si'] / args[3] == pytest.approx(7.61566474993741e-4, rel=1e-8)
    assert max(abs(bal['residual_O']), abs(bal['residual_Si'])) <= 1e-10


def test_a_root_count_holds_its_memory_to_chunks_of_boxes():
    """The slope -1 count tests 1.03 million boxes on its largest level; built from its kept
    parents in chunks of ROOT_CHUNK boxes it stays below 20 MB (traced), against about 400 MB
    in one block."""
    import tracemalloc

    tracemalloc.start()
    try:
        roots = core_split._count_roots(
            8.12293373473107e-4, 1.0, 4.513614805137928e-3, 0.5327007302995479,
            {'O': -3.8177551810929433, 'Si': 1.5347483271715525}, 0.0, -1.0,
        )  # fmt: skip
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert peak < 20e6
    assert roots == pytest.approx([7.61566474993741e-4], rel=1e-8)


def test_root_groups_are_runs_of_neighbouring_rows_in_logit():
    """Groups are runs of kept-box centres whose neighbours lie within the gap given, in the
    logit of n_Si / SiO2: a gap of 1e-8 opens a new group at a limit of 1.5e-9, and 2 roots near
    full reduction of SiO2 (logit 14 and 30, the same share to 1e-6) stay apart."""
    groups = core_split._root_groups(np.array([30.0, 14.0 + 1e-8, 14.0, 14.0 + 1e-9]), 1.5e-9)
    assert [len(g) for g in groups] == [2, 1, 1]
    assert groups[1] == [14.0 + 1e-8] and groups[2] == [30.0]


@pytest.mark.timeout(120)
def test_root_count_separates_the_close_pair_below_a_fold(monkeypatch):
    """1e-9 below the fold of the canary reservoirs in log10 K_Si, 2 of the 3 roots lie 5e-5
    apart in logit and their kept boxes join one group; the sign changes of the Si miss at 4096
    points of the group count both, each within the group width over 4096 of an independent
    40-digit solution. With 2 points per group the pair lies between the same 2 points and
    counts as 0, so 1 root is left."""
    groups, split = [], core_split._root_groups
    monkeypatch.setattr(
        core_split, '_root_groups', lambda *a: groups.append(split(*a)) or groups[-1]
    )
    args = (0.1, 2.0, 0.5, 1.0, {'O': -1.0, 'Si': 0.15116706913607197 - 1e-9}, 0.0, 1.0)
    roots = core_split._count_roots(*args)
    y = max(groups[0], key=len)
    width = 1.0 / (1.0 + math.exp(-max(y))) - 1.0 / (1.0 + math.exp(-min(y)))
    assert len(roots) == 3 and 0.7336 < roots[2] < 0.7337
    assert roots[:2] == pytest.approx(
        [0.0501816806227597, 0.0501841340627985], abs=width / 4096
    )
    monkeypatch.setattr(core_split, 'ROOT_SAMPLES', 2)
    assert [0.7336 < r < 0.7337 for r in core_split._count_roots(*args)] == [True]


def test_root_count_takes_a_flat_single_root():
    """At slope 0.50592 the Si miss of the canary reservoirs is flat at its 1 root (an
    inflection, 2e-3 per unit logit): the count gives that root, equal to an independent
    40-digit solution to 1e-8, and the balance solves."""
    args = (0.1, 2.0, 0.5, 1.0, {'O': -1.0, 'Si': 0.680837}, 0.0, 0.50592)
    assert core_split._count_roots(*args) == pytest.approx([0.129607520015125], rel=1e-8)
    assert exchange_balance(*args)['n_Si'] == pytest.approx(0.129607520015125, rel=1e-8)


def test_split_refuses_a_lowest_start_fe_with_more_balances():
    """A constant D of Si (slope 1) at 0.15 M_earth: the start Fe at the floor of the search has
    3 balances and the search follows 1 root, so another start Fe can give a balance with 1 root
    (1.03 times the end metal does). ValueError naming the law, M_metal, the floor and the 3
    balances, not a metal excess of the silicate alone."""
    floor = r'floor of the search \(1e-9 of the end Fe-O-Si metal\), 8\.958e\+14 kg'
    with pytest.raises(
        ValueError, match=rf'Si law .* M_metal 8\.95.*{floor}.*3 roots.*follows 1 root'
    ):
        split_core_mantle(
            {}, 0.15 * M_earth, 0.85 * M_earth,
            exchange={'O': 'fischer2015_t2', 'Si': {**SI_D, 'a': 0.0}},
        )  # fmt: skip


def test_split_names_the_floor_of_a_start_fe_whose_count_finds_no_root(monkeypatch):
    """A count of 0 roots at the floor of the start-Fe search (the case of 3 balances, with the
    count stubbed to find none) is refused with the floor named, without the remark that
    another start Fe can give 1 root."""
    monkeypatch.setattr(core_split, '_count_roots', lambda *args: [])
    floor = r'floor of the search \(1e-9 of the end Fe-O-Si metal\), 8\.958e\+14 kg'
    with pytest.raises(
        ValueError, match=rf'Si law .* M_metal 8\.95.*{floor}.*finds no root'
    ) as err:
        split_core_mantle(
            {}, 0.15 * M_earth, 0.85 * M_earth,
            exchange={'O': 'fischer2015_t2', 'Si': {**SI_D, 'a': 0.0}},
        )  # fmt: skip
    assert 'follows 1 root' not in str(err.value)


def test_split_names_the_lowest_start_fe_with_a_balance_above_the_floor(monkeypatch):
    """Where start Fe below 1e-6 of the end metal has no balance, the refusal of more roots
    names the lowest start Fe with a balance, not the floor of the search."""
    real = core_split.exchange_balance

    def stub(fe0, units0, feo0, sio20, lk, n_other=0.0, slope=0.0, count_roots=True):
        if fe0 * metal._mass('Fe') < 1e-6 * 0.15 * M_earth:
            raise core_split._NoRoot('no balance below 1e-6 of the end metal')
        if count_roots:
            raise core_split._ManyRoots('the balance has 3 roots')
        return real(fe0, units0, feo0, sio20, lk, n_other, slope, False)

    monkeypatch.setattr(core_split, 'exchange_balance', stub)
    with pytest.raises(ValueError, match=r'lowest start Fe with a balance, 8\.958e\+17 kg'):
        split_core_mantle(
            {}, 0.15 * M_earth, 0.85 * M_earth,
            exchange={'O': 'fischer2015_t2', 'Si': {**SI_D, 'a': 0.0}},
        )  # fmt: skip


def test_a_root_count_groups_rows_within_1_5_box_sides(monkeypatch):
    """The count groups kept boxes whose rows lie within 1.5 times the final box side
    (1400 / 64 / 2^35), so a gap of 1 empty row opens a new group."""
    gaps, real = [], core_split._root_groups

    def spy(ys, gap):
        gaps.append(gap)
        return real(ys, gap)

    monkeypatch.setattr(core_split, '_root_groups', spy)
    args = (0.1, 2.0, 0.5, 1.0, {'O': -1.0, 'Si': 0.680837}, 0.0, 0.50592)
    assert core_split._count_roots(*args) == pytest.approx([0.129607520015125], rel=1e-8)
    assert gaps == [pytest.approx(1.5 * 1400.0 / 64.0 / 2.0**35, rel=1e-12)]


def test_a_root_count_past_its_cap_at_the_search_floor_is_a_failed_count(monkeypatch):
    """A count past ROOT_BOXES at the floor of the start-Fe search is a failed count, named with
    the Si law, not a balance with more roots."""
    monkeypatch.setattr(core_split, 'ROOT_BOXES', 100)
    floor = r'floor of the search \(1e-9 of the end Fe-O-Si metal\), 8\.958e\+14 kg'
    with pytest.raises(
        ValueError, match=rf'Si law .* M_metal 8\.95.*{floor}.*not settle within 100 boxes'
    ) as err:
        split_core_mantle(
            {}, 0.15 * M_earth, 0.85 * M_earth,
            exchange={'O': 'fischer2015_t2', 'Si': {**SI_D, 'a': 0.0}},
        )  # fmt: skip
    assert 'follows 1 root' not in str(err.value)


@pytest.mark.parametrize('spec', [5.0, {'element': 'Si'}])
def test_exchange_refuses_a_law_that_is_not_an_entry_of_its_element(spec):
    """An O law that is not a dict, or an entry of another element, is a PartitionTableError."""
    with pytest.raises(metal.PartitionTableError, match="needs a law entry of 'O'"):
        split_core_mantle({}, M_METAL, M_SIL, exchange={'O': spec})


def test_split_names_the_law_p_and_t_of_a_root_count_past_its_cap(monkeypatch):
    """A root count past ROOT_BOXES in the split names the Si law, P_eq and T_eq too."""
    monkeypatch.setattr(core_split, 'ROOT_BOXES', 100)
    with pytest.raises(
        ValueError, match=r'Si law .*-0\.95.* at P_eq 60.* T_eq 4000.*not settle'
    ):
        split_core_mantle(
            {}, M_METAL, M_SIL, exchange={'O': 'fischer2015_t2', 'Si': {**SI_D, 'd': -0.95}}
        )


def test_split_names_the_law_p_and_t_of_a_balance_with_more_roots(monkeypatch):
    """The split refuses a balance with more than 1 root, naming the Si law, P_eq and T_eq."""
    monkeypatch.setattr(core_split, '_count_roots', lambda *args: [0.1, 0.2, 0.3])
    with pytest.raises(ValueError, match=r'Si law .*-0\.95.* at P_eq 60.* T_eq 4000.*3 roots'):
        split_core_mantle(
            {}, M_METAL, M_SIL, exchange={'O': 'fischer2015_t2', 'Si': {**SI_D, 'd': -0.95}}
        )


def test_a_root_count_past_its_box_cap_is_refused(monkeypatch):
    """The canary count needs 31172 boxes, past its first 4096: a cap of 10000 stops it on a
    later level with ValueError."""
    monkeypatch.setattr(core_split, 'ROOT_BOXES', 10_000)
    with pytest.raises(ValueError, match='root count did not settle within 10000 boxes'):
        exchange_balance(0.1, 2.0, 0.5, 1.0, {'O': -1.0, 'Si': 0.0}, 0.0, 1.0)


def _exact_residuals(res, x, y, slope, other=0.0):
    """log10 miss of the O and Si laws at logit point (x, y) from the mole fractions, with
    ``other`` mol of other metal elements, in 60 digits; each amount is a sum or product of
    positive parts so no digits cancel."""
    with localcontext() as ctx:
        ctx.prec = 60
        fe0, units0, feo0, sio20 = (Decimal(v) for v in res)
        share = lambda v: 1 / (1 + (-Decimal(v)).exp())  # noqa: E731
        n, sio2 = sio20 * share(y), sio20 * share(-y)
        lo = max(2 * n - fe0, Decimal(0))
        w = feo0 + 2 * n - lo
        n_o, feo = lo + w * share(x), w * share(-x)
        fe = w * share(x) if lo else fe0 - 2 * n + w * share(x)
        units = units0 - feo0 - sio20 + feo + sio2
        tot = fe + n_o + n + Decimal(other)
        x_fe, x_feo = fe / tot, feo / units
        r_o = (x_fe * (n_o / tot) / x_feo).log10()
        r_si = ((n / tot) * x_feo**2 / ((sio2 / units) * x_fe**2)).log10()
        return float(r_o), float(r_si - 2 * Decimal(slope) * (x_feo / x_fe).log10())


@settings(max_examples=200, derandomize=True, deadline=None)
@given(
    a=st.tuples(*[st.floats(-6.0, 1.0)] * 3),
    other=st.floats(-11.9, 1.0),
    s=st.floats(-1.0, 1.0),
    x=st.tuples(*[st.floats(-700.0, 700.0)] * 2),
    w=st.tuples(*[st.floats(-9.0, 1.5)] * 2),
    t=st.tuples(*[st.floats(0.0, 1.0)] * 2),
    metal=st.one_of(st.just(None), st.floats(-12.0, 2.0)),
)
@example(a=(0.0, -1.0, math.log10(0.9)), other=math.log10(3e-12), s=0.0, x=(40.0, 40.0),
         w=(-9.0, -9.0), t=(0.5, 0.5), metal=None)  # fmt: skip
def test_box_enclosure_holds_the_residuals_at_points_inside(a, other, s, x, w, t, metal):
    """The bounds of each residual on a box hold, within 1e-9, its value at a point inside the
    box from the mole fractions in 60 digits, up to |logit| 700, other cations down to 1e-12
    of the units (FeO plus SiO2 subtracted in float there) and other metal from 0 or 1e-12 to
    100 mol."""
    n_other = 0.0 if metal is None else 10.0**metal
    fe0, feo0, sio20 = (10.0**v for v in a)
    res = (fe0, 10.0**other * (feo0 + sio20) + feo0 + sio20, feo0, sio20)
    box = [np.array([v]) for v in (x[0], x[0] + 10.0 ** w[0], x[1], x[1] + 10.0 ** w[1])]
    bounds = core_split._bounds((*res, n_other), *box)
    point = [x[k] + t[k] * 10.0 ** w[k] for k in (0, 1)]
    exact = _exact_residuals(res, *point, s, n_other)
    for coef, r in zip(core_split._residual_terms(s), exact):
        r_lo, r_hi = core_split._enclose(bounds, coef)
        assert r_lo[0] <= r + 1e-9
        assert r - 1e-9 <= r_hi[0]


def test_box_enclosure_holds_the_residuals_at_the_fe_exhaustion_edge():
    """At 2 n_Si = fe0 the Fe left, fe0 - 2 n_Si, is a difference near 0, and with the O share
    near 0 (x near -700) the Fe amount is that difference alone; its bounds hold the 60-digit
    residuals only with the round-off of fe0 added."""
    fe0, units0, feo0, sio20 = (
        0.10017601070194451,
        16.661066566072197,
        15.056027792216312,
        1.6050387501637882,
    )
    x, y, w = -692.6285736081954, -3.435417583476693, 1.8860129477519696e-13
    box = [np.array([v]) for v in (x, x + w, y, y)]
    bounds = core_split._bounds((fe0, units0, feo0, sio20, 0.0), *box)
    exact = _exact_residuals((fe0, units0, feo0, sio20), x + w / 2.0, y, 0.0)
    for coef, r in zip(core_split._residual_terms(0.0), exact):
        r_lo, r_hi = core_split._enclose(bounds, coef)
        assert r_lo[0] <= r + 1e-9
        assert r - 1e-9 <= r_hi[0]


def test_si_D_law_with_a_positive_dIW_term_is_refused():
    """D_Si = K_D (x_Fe / X_FeO)^2, so log10 D = log10 K_D - dIW. A d dIW_factor above 0 gives a
    Si residual with up to 3 roots and is refused; exchange_balance refuses a slope above 1."""
    bad = {**SI_D, 'd': 0.5}
    with pytest.raises(metal.PartitionTableError, match="'d'"):
        metal.check_partition_table({**metal.load_partition_table(), 'Si': bad}, ('Si',))
    with pytest.raises(metal.PartitionTableError, match="'d'"):
        split_core_mantle({}, M_METAL, M_SIL, exchange={'Si': bad})
    with pytest.raises(ValueError, match='si_diw_slope'):
        exchange_balance(FE0, UNITS0, FEO0, SIO20, {'Si': -1.0}, si_diw_slope=1.5)


def test_a_metal_far_smaller_than_the_silicate_is_split():
    """The start-metal bracket scales with M_metal: a metal 1e-10 of the silicate splits, and
    its O equals that of a metal 1e-8 of the silicate to 1e-3 (both near the open limit)."""
    bal = [
        split_core_mantle({}, r * M_SIL, M_SIL, exchange=FISCHER)[2]['balance']
        for r in (1e-10, 1e-8)
    ]
    assert bal[0]['w_O'] == pytest.approx(bal[1]['w_O'], rel=1e-3)
    assert max(abs(bal[0][k]) for k in ('ledger_Fe', 'ledger_O', 'ledger_Si')) <= 1e-12


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    ('a', 'd', 'bulk', 'w_fixed', 'moves'),
    [
        (-1.0, 0.0, {'S': 8e20}, None, True),
        (0.5, 0.0, {}, {'S': 0.3}, True),
        (-1.0, 0.0, {}, {'S': 0.9}, True),
        (-1.0, -1.0, {'S': 8e20}, None, False),
    ],
    ids=['S in bulk', 'S 0.3, edge above target', 'S 0.9, edge near target', 'slope 0'],
)
def test_si_only_split_with_a_D_law_and_s_in_the_metal_meets_D(
    monkeypatch, a, d, bulk, w_fixed, moves
):
    """Si exchange alone with a Si D law of slope 1 (d = 0) and S in the metal: at a small start
    Fe the S keeps x_Si below D and the balance has no root, so the start-Fe bracket moves up to
    the lowest start Fe with a balance, also when that lies above the end metal. The split ends
    at x_Si / x_SiO2 = D(dIW_eq) to 1e-10 in log10 with closed ledgers. Slope 0 needs no
    move."""
    misses = []
    root = core_split._logit_root

    def counted(f, what):
        try:
            return root(f, what)
        except core_split._NoRoot:
            misses.append(what)
            raise

    monkeypatch.setattr(core_split, '_logit_root', counted)
    core, _, flags = split_core_mantle(
        bulk, M_METAL, M_SIL, exchange={'Si': {**SI_D, 'a': a, 'd': d}}, w_fixed=w_fixed
    )
    bal = flags['balance']
    w_s = core.get('S', 0.0) / M_METAL + (w_fixed or {}).get('S', 0.0)
    total, n = metal._metal_moles({'Si': bal['w_Si'], 'S': w_s})
    x_sio2 = cation_fraction(bal['oxides_end'], 'SiO2')
    assert math.log10(n['Si'] / total / x_sio2) == pytest.approx(
        a + d * bal['dIW_eq'], abs=1e-10
    )
    assert max(abs(bal[k]) for k in ('ledger_Fe', 'ledger_O', 'ledger_Si')) <= 1e-12
    assert bool(misses) is moves


def test_a_silicate_that_reduces_to_more_metal_than_m_metal_is_refused():
    """At 129 GPa and 5440 K the laws reduce the KLB1 silicate of a planet with core fraction
    0.129 into 2.1 times M_metal even from no start metal, so no start metal exists:
    ValueError."""
    with pytest.raises(ValueError, match='more metal than M_metal'):
        split_core_mantle(
            {}, 0.129 * M_earth, 0.871 * M_earth, P_eq=129.0, T_eq=5440.0, exchange=FISCHER
        )


def test_si_only_split_with_no_balance_below_an_end_metal_above_m_metal_is_refused():
    """Si alone with a D law of slope 1 (a = 0, d = 0) and S 0.9 in the metal: a small start Fe
    has no balance, and the lowest start Fe with one already ends above M_metal. The error
    names that start Fe, not a reduction of the silicate."""
    with pytest.raises(ValueError, match='no start Fe below') as err:
        split_core_mantle(
            {}, M_METAL, M_SIL, exchange={'Si': {**SI_D, 'a': 0.0}}, w_fixed={'S': 0.9}
        )
    assert 'reduces' not in str(err.value)


def test_exchange_balance_refuses_more_feo_and_sio2_than_silicate_units():
    """FeO and SiO2 are part of the silicate cation units, so their sum cannot exceed units0."""
    with pytest.raises(ValueError, match='units0'):
        exchange_balance(1.0, 1.0, 0.9, 0.9, {'O': 0.0})


@pytest.mark.parametrize(
    ('change', 'match'),
    [
        ({'FeO': None}, "oxides must hold 'FeO'"),
        ({'SiO2': None}, "oxides must hold 'SiO2'"),
        ({'MgO': -1.0}, r"oxides\['MgO'\]"),
        ({'CaO': math.nan}, r"oxides\['CaO'\]"),
    ],
    ids=['no FeO', 'no SiO2', 'negative', 'NaN'],
)
def test_exchange_with_an_oxide_set_it_cannot_use_is_refused(change, match):
    """With exchange, the silicate needs FeO and SiO2 above 0 and every oxide finite and >=
    0."""
    oxides = {k: v for k, v in {**KLB1, **change}.items() if v is not None}
    with pytest.raises(ValueError, match=match):
        split_core_mantle({}, M_METAL, M_SIL, exchange=FISCHER, oxides=oxides)


@pytest.mark.parametrize(('moved', 'held', 'w'), [('Si', 'O', 0.03), ('O', 'Si', 0.05)])
def test_balance_reports_the_metal_o_and_si_held_fixed(moved, held, w):
    """flags['balance'] gives the metal O and Si whether exchanged or held fixed by w_fixed."""
    _, _, flags = split_core_mantle(
        {}, M_METAL, M_SIL, exchange={moved: 'fischer2015_t2'}, w_fixed={held: w}
    )
    assert flags['balance'][f'w_{held}'] == pytest.approx(w, rel=1e-15)
    assert flags['balance'][f'w_{moved}'] > 0.0


def test_a_residual_with_no_sign_change_in_its_bracket_is_refused():
    """Si alone with a D law (slope 1), 1e-9 of the Fe and 1 % other metal moles: x_Si cannot
    reach D before the Fe runs out, so the Si residual is negative at both ends: ValueError."""
    with pytest.raises(ValueError, match='does not change sign'):
        exchange_balance(
            FE0 * 1e-9, UNITS0, FEO0, SIO20, {'Si': -1.0}, n_other=FE0 * 0.01, si_diw_slope=1.0
        )


def test_an_exchange_that_leaves_too_little_iron_is_refused(monkeypatch):
    """The end metal (about 12 wt% O and Si) has iron below IRON_FLOOR set to 0.95:
    ValueError."""
    monkeypatch.setattr(core_split, 'IRON_FLOOR', 0.95)
    with pytest.raises(ValueError, match='iron below'):
        split_core_mantle({}, M_METAL, M_SIL, exchange=FISCHER)


@pytest.mark.parametrize(
    ('oxides', 'match'),
    [
        ({'FeO': 30.0, 'SiO2': 70.0}, 'a cation other than Fe and Si'),
        ({'FeO': 30.0, 'SiO2': 69.0, 'MgO': 1e-15}, 'a cation other than Fe and Si'),
        ({'FeO': 30.0, 'SiO2': 69.0, 'MgO': 1e-11}, 'a cation other than Fe and Si'),
        ({ox: 2.0 * wt for ox, wt in KLB1.items()}, 'sum to'),
        ({ox: wt / 100.0 for ox, wt in KLB1.items()}, r'sum to 0\.99.*at least 95 wt%'),
        ({ox: wt * 94.9 / sum(KLB1.values()) for ox, wt in KLB1.items()}, 'at least 95 wt%'),
        ({**KLB1, 'XyZ': 1.0}, "'XyZ'"),
        (None, 'oxides must be a dict'),
    ],
    ids=[
        'FeO and SiO2 only',
        'trace MgO',
        'MgO below 1e-12',
        'sum above 100',
        'fractions, not wt%',
        'sum 94.9',
        'unknown oxide',
        'None',
    ],
)
def test_exchange_with_a_silicate_it_cannot_close_is_refused(oxides, match):
    """With exchange, the oxides sum to 95-100 wt%, name known oxides, and hold a cation
    other than Fe and Si above 1e-12 of the cation units (else the units can reach 0 when
    all FeO and SiO2 move)."""
    with pytest.raises(ValueError, match=match):
        split_core_mantle({}, M_METAL, M_SIL, exchange=FISCHER, oxides=oxides)


@pytest.mark.parametrize(
    ('oxides', 'match'),
    [
        ({**KLB1, 'XyZ': 1.0}, "'XyZ'"),
        (None, 'oxides must be a dict'),
        ({**KLB1, 'MgO': -1.0}, r"oxides\['MgO'\]"),
    ],
    ids=['unknown oxide', 'None', 'negative'],
)
def test_split_without_exchange_refuses_oxides_it_cannot_read(oxides, match):
    """Without exchange the oxides follow the same rules: a dict of known oxides, each finite
    and >= 0."""
    with pytest.raises(ValueError, match=match):
        split_core_mantle(BULK, M_METAL, M_SIL, dIW=-2.0, oxides=oxides)


@pytest.mark.parametrize('total', [95.0, 100.0])
def test_exchange_with_oxides_scaled_to_a_limit_of_the_sum_is_split(total):
    """KLB1 scaled to a sum of 95 or 100 wt% (to round-off) is at a limit of the sum rule and
    splits with closed ledgers."""
    oxides = {ox: wt * total / sum(KLB1.values()) for ox, wt in KLB1.items()}
    bal = split_core_mantle({}, M_METAL, M_SIL, exchange=FISCHER, oxides=oxides)[2]['balance']
    assert max(abs(bal[k]) for k in ('ledger_Fe', 'ledger_O', 'ledger_Si')) <= 1e-12
    assert bal['w_O'] > 0.0 and bal['w_Si'] > 0.0


@pytest.mark.parametrize('log10_k', [None, 5, ['O']], ids=['None', 'int', 'list'])
def test_exchange_balance_refuses_a_log10_k_that_is_not_a_dict(log10_k):
    """log10_k maps 'O' and/or 'Si' to log10 K_D; another type is a ValueError."""
    with pytest.raises(ValueError, match='log10_k must map'):
        exchange_balance(1.0, 1.0, 0.1, 0.2, log10_k, 0.0, 0.5)


@pytest.mark.parametrize('slope', [0.5, 1.5])
def test_o_only_balance_does_not_read_the_si_slope(slope):
    """With O alone the Si slope takes no part: any slope gives the balance of slope 0."""
    ref = exchange_balance(1.0, 1.0, 0.1, 0.2, {'O': 0.0})
    out = exchange_balance(1.0, 1.0, 0.1, 0.2, {'O': 0.0}, 0.0, slope)
    assert out == ref
    assert out['n_Si'] == 0.0


def test_exchange_balance_refuses_a_silicate_of_feo_and_sio2_only():
    """FeO + SiO2 = units0 leaves no other cation, so the units can reach 0: ValueError."""
    with pytest.raises(ValueError, match='units0'):
        exchange_balance(1.0, 1.0, 0.25, 0.75, {'O': 0.0, 'Si': -2.0})


def test_no_start_fe_up_to_the_total_gives_the_end_metal():
    """A metal of 1e12 kg on a silicate of 1 kg: even all Fe-O-Si as start Fe is below
    M_metal."""
    with pytest.raises(ValueError, match='no start Fe up to'):
        split_core_mantle({}, 1e12, 1.0, exchange=FISCHER)


def test_no_start_fe_with_an_exchange_balance_is_refused(monkeypatch):
    """When the balance has no root at any start Fe of the bracket, the split says so."""

    def no_root(f, what):
        raise core_split._NoRoot(what)

    monkeypatch.setattr(core_split, '_logit_root', no_root)
    with pytest.raises(ValueError, match='gives an exchange balance'):
        split_core_mantle({}, M_METAL, M_SIL, exchange=FISCHER)


def _si_sign_changes(args, log10_k, other=0.0, slope=0.0):
    """Sign changes of the Si residual of exchange_balance(*args) on a 240-point logit grid,
    and the balance."""
    seen = []
    root = core_split._logit_root

    def scan(f, what):
        if what == 'the Si residual':
            v = np.concatenate(
                [[-700.0, -200.0], np.linspace(-40.0, 40.0, 236), [200.0, 700.0]]
            )
            r = np.sign([f(*core_split._split(x)) for x in v])
            seen.append(int(np.sum(r[1:] != r[:-1])))
        return root(f, what)

    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(core_split, '_logit_root', scan)
        bal = exchange_balance(*args, log10_k, other, slope)
    return seen, bal


@settings(max_examples=40, derandomize=True, deadline=None)
@given(
    log_k_si=st.floats(-6.0, 2.0),
    log_fe=st.floats(-6.0, 2.0),
    log_feo=st.floats(-4.0, -0.6),
    sio2=st.floats(0.05, 0.6),
    slope=st.floats(-1.0, 1.0),
)
def test_with_si_alone_the_si_residual_has_one_root_at_slopes_up_to_1(
    log_k_si, log_fe, log_feo, sio2, slope
):
    """With Si alone and a dIW slope of log10 K_Si from -1 to 1, the Si residual changes sign
    once over its bracket (a 240-point logit grid), so the balance needs no root count."""
    seen, bal = _si_sign_changes(
        (10.0**log_fe, 1.0, 10.0**log_feo, sio2), {'Si': log_k_si}, 0.0, slope
    )
    assert seen == [1]
    assert abs(bal['residual_Si']) <= 1e-10


@settings(max_examples=40, derandomize=True, deadline=None)
@given(
    log_k_o=st.floats(-5.0, 2.0),
    log_k_si=st.floats(-6.0, 2.0),
    log_fe=st.floats(-6.0, 2.0),
    log_feo=st.floats(-4.0, -0.6),
    sio2=st.floats(0.05, 0.6),
    log_other=st.one_of(st.just(None), st.floats(-4.0, 1.0)),
)
def test_with_constant_K_D_the_si_residual_has_one_root(
    log_k_o, log_k_si, log_fe, log_feo, sio2, log_other
):
    """At constant K_D (slope 0) the Si residual of the O and Si balance changes sign once over
    its bracket (a 240-point logit grid), for any reservoirs, K_D and other metal."""
    other = 0.0 if log_other is None else 10.0**log_other
    args = (10.0**log_fe, 1.0, 10.0**log_feo, sio2)
    seen, bal = _si_sign_changes(args, {'O': log_k_o, 'Si': log_k_si}, other)
    assert seen == [1]
    assert max(abs(bal['residual_O']), abs(bal['residual_Si'])) <= 1e-10
