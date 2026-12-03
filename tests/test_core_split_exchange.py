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
from hypothesis import given, settings  # noqa: E402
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
        import matplotlib.pyplot as plt

        size = plt.rcParams['xtick.labelsize']
        fig, ax = plt.subplots(figsize=(7.2, 3.6))
        ax.semilogy(k_line, [n / (FE0 + 2 * n) for n in line], '-', label='cubic')
        ax.semilogy(log10_k, code[:-1], 'o', label='balance')
        ax.semilogy(log10_k, open_start[:-1], '--', label='open form')
        ax.semilogy([LOG10_K_O], [code[-1]], 's', label='Fischer, 60 GPa')
        ax.set_xlabel('log10 K_D(O)', fontsize=size)
        ax.set_ylabel('metal O mole fraction', fontsize=size)
        ax.minorticks_off()
        ax.legend(
            loc='upper left', bbox_to_anchor=(1.02, 1.0), borderaxespad=0.0, fontsize=size
        )
        fig.tight_layout()
        legend_clear(fig)
        return fig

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
    one_fe = [(s := _one_fe_root(10.0**lk)) / (FE0 - s) for lk in k_line]

    def figure():
        import matplotlib.pyplot as plt

        size = plt.rcParams['xtick.labelsize']
        fig, ax = plt.subplots(figsize=(7.2, 3.6))
        ax.semilogy(k_line, quartic, '-', label='quartic')
        ax.semilogy(log10_k, code[:-1], 'o', label='balance')
        ax.semilogy(k_line, one_fe, '--', label='1 Fe per Si')
        ax.semilogy([LOG10_K_SI], [code[-1]], 's', label='Fischer, 60 GPa')
        ax.set_xlabel('log10 K_D(Si)', fontsize=size)
        ax.set_ylabel('metal Si mole fraction', fontsize=size)
        ax.minorticks_off()
        ax.legend(
            loc='upper left', bbox_to_anchor=(1.02, 1.0), borderaxespad=0.0, fontsize=size
        )
        fig.tight_layout()
        legend_clear(fig)
        return fig

    validation_plot(figure, 'core_split_exchange_si_quartic')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_a_large_silicate_gives_the_open_buffer_form(validation_plot, legend_clear):
    """A silicate much larger than the metal keeps its FeO, so the closed O balance tends to the
    open form of ``exchange_metal``, x_O = K 10^(dIW/2) at dIW = 2 log10(x_FeO,start / x_Fe,end).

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
        import matplotlib.pyplot as plt

        size = plt.rcParams['xtick.labelsize']
        fig, ax = plt.subplots(figsize=(7.2, 3.6))
        ax.loglog(scales, gap, 'o', label='closed balance')
        ax.loglog(scales, gap[3] * scales[3] / scales, '--', alpha=0.7, label='1 / size')
        ax.set_xlabel('silicate size / Earth-like silicate', fontsize=size)
        ax.set_ylabel('gap to the open form', fontsize=size)
        ax.minorticks_off()
        ax.legend(
            loc='upper left', bbox_to_anchor=(1.02, 1.0), borderaxespad=0.0, fontsize=size
        )
        fig.tight_layout()
        legend_clear(fig)
        return fig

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
    hold to 1e-10; dIW_eq is 2 log10(x_FeO / x'_Fe) of the returned silicate and metal; the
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
        import matplotlib.pyplot as plt

        size = plt.rcParams['xtick.labelsize']
        fig, ax = plt.subplots(figsize=(7.2, 3.6))
        for el, (mid, sd) in band.items():
            (line,) = ax.plot(t, mid, '-', label=f'{el}, Table 2')
            ax.fill_between(t, mid - sd, mid + sd, color=line.get_color(), alpha=0.3, lw=0,
                            label=f'{el}, 1 sigma')  # fmt: skip
        ax.set_xlabel('T [K], at 60 GPa', fontsize=size)
        ax.set_ylabel('log10 K_D', fontsize=size)
        ax.minorticks_off()
        ax.legend(
            loc='upper left', bbox_to_anchor=(1.02, 1.0), borderaxespad=0.0, fontsize=size
        )
        fig.tight_layout()
        legend_clear(fig)
        return fig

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
@pytest.mark.parametrize('d', [0.0, -0.4])
def test_exchange_split_with_a_si_D_law_meets_D_at_its_own_dIW(d):
    """With the Si D law, the split ends where x_Si / x_SiO2 = D(dIW_eq) = 10^(a + d dIW_eq)
    (to 1e-10 in log10) and Fe, O and Si close; the d term moves the end state."""
    _, _, flags = split_core_mantle(
        {}, M_METAL, M_SIL, exchange={'O': 'fischer2015_t2', 'Si': {**SI_D, 'd': d}}
    )
    bal = flags['balance']
    x_sio2 = cation_fraction(bal['oxides_end'], 'SiO2')
    w = {'O': bal['w_O'], 'Si': bal['w_Si']}
    total, n = metal._metal_moles(w)
    x_si = n['Si'] / total
    assert math.log10(x_si / x_sio2) == pytest.approx(-1.0 + d * bal['dIW_eq'], abs=1e-10)
    assert max(abs(bal[k]) for k in ('ledger_Fe', 'ledger_O', 'ledger_Si')) <= 1e-12


@pytest.mark.reference_pinned
def test_closed_single_stage_against_siebert_2012_report_case(validation_plot, legend_clear):
    """Report case, no tolerance against the data: Fischer et al. 2015 laws at the Siebert et al.
    2012 single stage (53 GPa, 3600 K; p. 196: 1.3 wt% O and 6 wt% Si at IW-2.3 with 8 wt% FeO in
    the mantle). Siebert et al. 2012 is part of the Fischer et al. 2015 data, so it is not an
    independent check. Over a start FeO of 0.5 to 16 wt% (other KLB1 oxides scaled to the KLB1
    sum) the ledgers close, and the Si exchange makes FeO: the end silicate FeO stays above 8 wt%
    and dIW_eq above IW-2.3, so the closed single stage from a pure Fe metal does not reach the
    end state of Siebert et al. (2012).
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
    """An exchange split raises RuntimeError when a volatile law misses the returned metal by more
    than EXCHANGE_D_RESIDUAL_TOL (here set to 0 to trip it); the default bound passes."""
    _, _, flags = split_core_mantle(BULK, M_METAL, M_SIL, exchange=FISCHER)
    assert (
        0.0 < max(flags[el]['D_residual'] for el in BULK) <= core_split.EXCHANGE_D_RESIDUAL_TOL
    )
    monkeypatch.setattr(core_split, 'EXCHANGE_D_RESIDUAL_TOL', 0.0)
    with pytest.raises(RuntimeError, match='D_residual'):
        split_core_mantle(BULK, M_METAL, M_SIL, exchange=FISCHER)


def test_exchange_balance_raises_when_a_law_misses_balance_tol(monkeypatch):
    """The returned state must meet each law to BALANCE_TOL: with the bound at 0, the round-off
    residual of a converged balance (about 3e-15 in log10) raises RuntimeError."""
    out = exchange_balance(FE0, UNITS0, FEO0, SIO20, {'O': LOG10_K_O, 'Si': LOG10_K_SI})
    assert 0.0 < max(abs(out['residual_O']), abs(out['residual_Si'])) <= core_split.BALANCE_TOL
    monkeypatch.setattr(core_split, 'BALANCE_TOL', 0.0)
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
    with pytest.raises(RuntimeError, match="'ledger_Si': 9.99"):
        core_split._exchange_flags(broken, M_METAL, M_SIL, w, KLB1)


def test_si_D_law_with_a_positive_dIW_term_is_refused():
    """D_Si = K_D (X_FeO / x_Fe)^2, so log10 D falls with dIW. A d dIW_factor above 0 gives a Si
    residual with up to 3 roots and is refused; exchange_balance refuses a slope above 1."""
    bad = {**SI_D, 'd': 0.5}
    with pytest.raises(metal.PartitionTableError, match="'d'"):
        metal.check_partition_table({**metal.load_partition_table(), 'Si': bad}, ('Si',))
    with pytest.raises(metal.PartitionTableError, match="'d'"):
        split_core_mantle({}, M_METAL, M_SIL, exchange={'O': 'fischer2015_t2', 'Si': bad})
    with pytest.raises(ValueError, match='si_diw_slope'):
        exchange_balance(FE0, UNITS0, FEO0, SIO20, {'Si': -1.0}, si_diw_slope=1.5)


def test_a_metal_far_smaller_than_the_silicate_is_split():
    """The start-metal bracket scales with M_metal: a metal 1e-10 of the silicate splits, and its O
    equals that of a metal 1e-8 of the silicate to 1e-3 (both near the open limit)."""
    w = [
        split_core_mantle({}, r * M_SIL, M_SIL, exchange=FISCHER)[2]['balance']['w_O']
        for r in (1e-10, 1e-8)
    ]
    assert w[0] == pytest.approx(w[1], rel=1e-3)


@pytest.mark.physics_invariant
@pytest.mark.parametrize('d', [0.0, -1.0])
def test_si_only_split_with_a_D_law_and_s_in_the_bulk_meets_D(d):
    """Si exchange alone with a Si D law and S in the metal. At a tiny start metal the balance has
    no root (the S keeps x_Si below D), so the start-metal bracket moves up to the first start
    metal with a balance; the split ends at x_Si / x_SiO2 = D(dIW_eq) to 1e-10 in log10."""
    core, _, flags = split_core_mantle(
        {'S': 8e20}, M_METAL, M_SIL, exchange={'Si': {**SI_D, 'd': d}}
    )
    bal = flags['balance']
    total, n = metal._metal_moles({'Si': bal['w_Si'], 'S': core['S'] / M_METAL})
    x_sio2 = cation_fraction(bal['oxides_end'], 'SiO2')
    assert math.log10(n['Si'] / total / x_sio2) == pytest.approx(
        -1.0 + d * bal['dIW_eq'], abs=1e-10
    )


def test_a_silicate_that_reduces_to_more_metal_than_m_metal_is_refused():
    """At 129 GPa and 5440 K the laws reduce the KLB1 silicate of a planet with core fraction 0.129
    into 2.1 times M_metal even from no start metal, so no start metal exists: ValueError."""
    with pytest.raises(ValueError, match='more metal than M_metal'):
        split_core_mantle(
            {}, 0.129 * M_earth, 0.871 * M_earth, P_eq=129.0, T_eq=5440.0, exchange=FISCHER
        )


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
    """With exchange, the silicate needs FeO and SiO2 above 0 and every oxide finite and >= 0."""
    oxides = {k: v for k, v in {**KLB1, **change}.items() if v is not None}
    with pytest.raises(ValueError, match=match):
        split_core_mantle({}, M_METAL, M_SIL, exchange=FISCHER, oxides=oxides)


def test_balance_reports_the_metal_o_and_si_held_fixed():
    """flags['balance'] gives the metal O and Si whether exchanged or held fixed by w_fixed."""
    _, _, flags = split_core_mantle(
        {}, M_METAL, M_SIL, exchange={'Si': 'fischer2015_t2'}, w_fixed={'O': 0.03}
    )
    assert flags['balance']['w_O'] == 0.03 and flags['balance']['w_Si'] > 0.0


def test_a_residual_with_no_sign_change_in_its_bracket_is_refused():
    """Si alone with a D law (slope 1), 1e-9 of the Fe and 1 % other metal moles: x_Si cannot reach
    D before the Fe runs out, so the Si residual is negative at both ends: ValueError."""
    with pytest.raises(ValueError, match='does not change sign'):
        exchange_balance(
            FE0 * 1e-9, UNITS0, FEO0, SIO20, {'Si': -1.0}, n_other=FE0 * 0.01, si_diw_slope=1.0
        )


def test_an_exchange_that_leaves_too_little_iron_is_refused(monkeypatch):
    """The end metal (about 12 wt% O and Si) has iron below IRON_FLOOR set to 0.95: ValueError."""
    monkeypatch.setattr(core_split, 'IRON_FLOOR', 0.95)
    with pytest.raises(ValueError, match='iron below'):
        split_core_mantle({}, M_METAL, M_SIL, exchange=FISCHER)
