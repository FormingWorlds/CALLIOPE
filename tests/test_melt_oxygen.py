"""Tests for `src/calliope/melt_oxygen.py`: the O that S and N in the melt set free.

- Reference pins: O per S from 133 S contents of 13 melts, O per N from the N contents of 5
  melts, the S content at saturation in FeS of a basalt, and the S limit of reduced melts.
- Atoms: the 2 constants from atomic masses written here.
- Bounds and monotonicity of the S limit, and the error contract of the setting.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
import pytest

from calliope import melt_oxygen as mo
from calliope.metal import KLB1
from calliope.solubility import SolubilityN2, SolubilityS2

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

DATA = Path(__file__).parent / 'validation' / 'data'
# ln(C_S) of each melt with its error in the last digit, O'Neill & Mavrogenes (2002), Table 1
CAPACITY = {
    'AD eu': -2.44,
    'AD + Fo': -2.37,
    'AD + En': -2.71,
    'AD + Wo': -1.74,
    'AD + Qz': -3.46,
    'AD + TiO2': -2.09,
    'A': -2.96,
    'B': -3.06,
    'C': -2.61,
    'D': -2.74,
    'E': -2.08,
    'F': -2.78,
    'G': -2.75,
}


def _rows(name):
    """Rows of a data file below its comment lines, as dicts."""
    with open(DATA / name) as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith('#')))


def _sulfur():
    """Melt, ln fS2, ln fO2, S [ppm] and the relative error of S, each as an array."""
    rows = _rows('oneill2002_sulfur.csv')
    melt = np.array([r['melt'] for r in rows])
    s2, o2, s, sd = (
        np.array([float(r[k]) for r in rows])
        for k in ('log10_fS2_bar', 'log10_fO2_bar', 'S_ppm', 'S_sd_ppm')
    )
    return melt, s2 * math.log(10), o2 * math.log(10), s, np.maximum(0.05, sd / s)


def _slopes(melt, y, x, cov):
    """Fit of ``y`` with 1 constant per melt and 1 slope per row of ``x``: slopes and errors.

    The weights are the variances in ``cov``, the errors follow from the whole matrix.
    """
    design = np.column_stack([melt == m for m in np.unique(melt)] + list(x)).astype(float)
    weighted = design.T / np.diag(cov)
    gain = np.linalg.solve(weighted @ design, weighted)
    n = len(x)
    return (gain @ y)[-n:], np.sqrt(np.diag(gain @ cov @ gain.T))[-n:]


@pytest.mark.physics_invariant
def test_constants_hold_the_atoms_of_the_2_reactions():
    """1 O per S and 1.5 O per N, as masses from atomic weights written here."""
    o, s, n = 15.999, 32.06, 14.007
    assert mo.O_PER_SULFIDE_S == pytest.approx(o / s, rel=1e-4)
    assert mo.O_PER_NITRIDE_N == pytest.approx(1.5 * o / n, rel=1e-4)
    # moles in place of masses, 1 O per N, and the gas pair S2 or N2 in place of the atom
    assert abs(mo.O_PER_SULFIDE_S - 1.0) > 0.4
    assert abs(mo.O_PER_NITRIDE_N - o / n) > 0.5
    assert mo.MELT_OXYGEN['none'] == (0.0, 0.0)
    assert mo.MELT_OXYGEN['sulfide'] == (mo.O_PER_SULFIDE_S, 0.0)
    assert mo.MELT_OXYGEN[mo.DEFAULT_MELT_OXYGEN] == (mo.O_PER_SULFIDE_S, mo.O_PER_NITRIDE_N)


@pytest.mark.parametrize(
    'law', [None, True, 1, 0.0, '', 'Sulfide', 'nitride', ('none',), ['none'], b'none']
)
def test_a_setting_outside_the_list_is_refused(law):
    """The message names the 3 settings and the value."""
    with pytest.raises(ValueError, match='melt_oxygen must be one of') as err:
        mo.oxygen_per_kg(law)
    assert repr(law) in str(err.value) and "'sulfide_nitride'" in str(err.value)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_each_sulfur_takes_the_place_of_1_oxygen(validation_plot, legend_clear):
    """O'Neill & Mavrogenes (2002), Table 2: S = C (fS2/fO2)^(n/2) with n = 1 O per S.

    The errors are those of the paper: 5 % or the scatter of the analyses for S, and 0.05 for
    the log10 of each fugacity. The 133 glasses come from 12 gas mixtures, and all glasses of
    1 mixture share the error of its fugacities.
    """
    melt, ln_s2, ln_o2, s, rel = _sulfur()
    assert s.size == 133 and set(melt) == set(CAPACITY)
    mixture = np.column_stack([ln_s2, ln_o2])
    assert len(np.unique(mixture, axis=0)) == 12
    shared = (mixture[:, None] == mixture[None]).all(axis=2)
    cov = np.diag(rel**2) + 2 * (0.5 * 0.05 * math.log(10)) ** 2 * shared
    sigma = np.sqrt(np.diag(cov))
    (slope,), (error,) = _slopes(melt, np.log(s), [ln_s2 - ln_o2], cov)
    assert slope == pytest.approx(0.50, abs=0.05)
    assert (slope, error) == pytest.approx((0.4785, 0.0136), abs=5e-4)  # of this fit
    # the code counts the O that the slope gives, within 2 s.d.
    counted = mo.MELT_OXYGEN[mo.DEFAULT_MELT_OXYGEN][0] * 32.06 / 15.999
    assert abs(2.0 * slope - counted) < 4.0 * error
    # 2 O per S, or S that takes no O, give 1 and 0; both lie 9 tolerances away
    assert min(abs(slope - 1.0), abs(slope)) > 0.45

    # the exponent of fO2 alone, with that of fS2 free: O per S = -2 d ln S / d ln fO2
    (in_s2, in_o2), _ = _slopes(melt, np.log(s), [ln_s2, ln_o2], cov)
    assert -2.0 * in_o2 == pytest.approx(1.0, abs=0.1)
    assert in_s2 == pytest.approx(0.5, abs=0.05)

    # with the exponent 0.5 the data give the capacities that the paper prints
    ln_c = np.log(s) - 0.5 * (ln_s2 - ln_o2)
    for name, printed in CAPACITY.items():
        pick = melt == name
        mean = np.sum((ln_c / sigma**2)[pick]) / np.sum((1 / sigma**2)[pick])
        assert mean == pytest.approx(printed, abs=0.05), name
    # the law without FeO lies inside the range of these 13 melts without FeO
    law = SolubilityS2(x_FeO=0.0)
    assert min(CAPACITY.values()) < law.ln_capacity(1673.15) < max(CAPACITY.values())

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        root = 0.5 * (ln_s2 - ln_o2) / math.log(10)
        steps = np.unique(root)
        low, high = np.array([[f(s[root == x]) for x in steps] for f in (min, max)])
        ink = plt.rcParams['text.color']
        ax.vlines(steps, low, high, color=ink, alpha=0.3, lw=7, label='range of 13 melts')
        for k, name in enumerate(('AD + Wo', 'AD + Qz')):
            pick = melt == name
            err = np.minimum((rel * s)[pick], 0.99 * s[pick])
            label = f'the {("most", "least")[k]} S'
            ax.errorbar(root[pick], s[pick], yerr=err, fmt='os'[k], color=f'C{k}', label=label)
        ends = np.array([2.2, 4.6])
        line = np.exp(law.ln_capacity(1673.15)) * 10**ends
        ax.plot(ends, line, '--', color='C3', label='law without FeO, 1 O per S')
        ax.plot(ends, 300 * 10 ** (2 * (ends - 3.6)), ':', color=ink, label='2 O per S')
        ax.set(yscale='log', ylim=(1, 2e5), ylabel='S in the melt [ppm]')
        ax.minorticks_off()
        ax.set_xlabel(r'$\log_{10}\,(f_{\rm S_2}/f_{\rm O_2})^{1/2}$')
        ax.legend(loc='upper left', fontsize='small')
        fig.tight_layout()
        return fig

    legend_clear(figure())
    validation_plot(figure, 'melt_oxygen_sulfur')


def _nitrogen():
    """IW offset, nitride N and its error [ppm atm^-0.5] of 5 melts at 1 atm, and the fit points.

    CM-1 is the basalt of Libourel et al. (2003); Boulliung et al. (2020) made the other 4.

    A fit leaves out runs with TiN crystals, the run at the blank, and runs above IW-2.5 of
    Boulliung et al. (2020), where N2 molecules hold most of the N.
    """
    runs = {}
    for r in _rows('libourel2003_nitrogen.csv'):
        runs.setdefault((r['run'], float(r['dIW']), float(r['p_N2_atm'])), []).append(
            float(r['N_ppm'])
        )
    runs = [(iw, p, np.mean(n), np.std(n)) for (run, iw, p), n in runs.items() if run != '12']
    iw, p, n, sd = np.array(runs).T
    molecular = 2.21e-9 * 28.0134 * 1e6 * p  # Eq. 22 of the paper, 2.21e-9 mol N2/g/atm
    yield 'CM-1', iw, (n - molecular) / np.sqrt(p), sd / np.sqrt(p), iw > -7.0
    table = _rows('boulliung2020_nitrogen.csv')
    for name in ('AND1', 'MO2', 'CC3', 'KH/C4'):
        columns = ('dIW', 'N_ppm', 'solubility', 'solubility_sd')
        iw, ppm, n, sd = np.array(
            [[float(r[k] or 'nan') for k in columns] for r in table if r['melt'] == name]
        ).T
        # down to IW-1.5 the table divides by p(N2), not by its root; p(N2) = ppm / n there
        root = np.where(iw >= -1.5, np.sqrt(ppm / n), 1.0)
        yield name, iw, n * root, sd * root, iw < -2.5


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_each_nitrogen_takes_the_place_of_1_5_oxygen(validation_plot, legend_clear):
    """N contents of 5 reduced melts: N = C pN2^0.5 fO2^(-n/2) with n = 1.5 O per N."""
    found, melts = [], list(_nitrogen())
    for _, iw, n, _, use in melts:
        fit, cov = np.polyfit(iw[use], np.log10(n[use]), 1, cov=True)
        found.append((-2.0 * fit[0], 2.0 * math.sqrt(cov[0, 0])))
    value, error = np.array(found).T
    assert value == pytest.approx([1.67, 1.43, 1.52, 1.35, 1.21], abs=0.01)

    def mean(pick):
        weight = 1.0 / error[pick] ** 2
        return np.sum(value[pick] * weight) / np.sum(weight), np.sum(weight) ** -0.5

    # 4 melts agree with 1.5 within 2 s.d.; the silica-rich KH/C4 (67 wt% SiO2) lies 2.7 below
    assert (np.abs(1.5 - value) < 2.0 * error).tolist() == [True] * 4 + [False]
    assert 1.5 - value[4] < 3.0 * error[4]
    # 1 O per N (a slip to the S reaction) and 2 O per N lie outside 2 s.d., with KH/C4 or not
    for pick, pinned in ((slice(0, 3), (1.54, 0.07)), (slice(None), (1.42, 0.06))):
        centre, spread = mean(pick)
        assert (centre, spread) == pytest.approx(pinned, abs=0.01)
        assert min(abs(centre - 1.0), abs(centre - 2.0)) > 2.0 * spread > abs(centre - 1.5)
        counted = mo.MELT_OXYGEN[mo.DEFAULT_MELT_OXYGEN][1] * 14.007 / 15.999
        assert abs(centre - counted) < 2.0 * spread  # the count of the code
    law = SolubilityN2('dasgupta')
    slope = np.diff([np.log10(law.dasgupta_parts(1.0, 1.0, 1698.0, x)[0]) for x in (-6, -5)])
    assert -2.0 * slope[0] == pytest.approx(1.39, abs=0.01)  # the exponent of the law itself

    def figure():
        import matplotlib.pyplot as plt

        fig, (left, right) = plt.subplots(1, 2, width_ratios=(1.4, 1))
        ink = plt.rcParams['text.color']
        colors = ('C0', 'C1', 'C2', 'C4', 'C5')
        for k, (_, iw, n, sd, use) in enumerate(melts):
            marker, color = 'os^Dv'[k], colors[k]
            left.plot(iw[use], n[use], marker, color=color, ms=5)
            left.plot(iw[~use], n[~use], marker, mfc='none', color=color, ms=5)
            wide = np.nan_to_num(sd) > 0.15 * n  # a smaller error is inside the symbol
            low = np.maximum(n - sd, 0.02)[wide]
            left.vlines(iw[wide], low, (n + sd)[wide], color=color, lw=1, zorder=1)
            right.hlines(k, value[k] - 2 * error[k], value[k] + 2 * error[k], color=color)
            right.plot(value[k], k, marker, color=color)
        centre, spread = mean(slice(None))
        right.hlines(5, centre - 2 * spread, centre + 2 * spread, color=ink)
        right.plot(centre, 5, '*', ms=9, color=ink)
        ends = np.array([-8.5, 1.0])
        nitride = [law.dasgupta_parts(1.01325, 1.01325, 1698.0, x)[0] for x in ends]
        left.plot(ends, nitride, '--', color='C3', label='law of the code')
        left.set(yscale='log', ylim=(1e-2, 1e5), xlabel=r'$\Delta$IW')
        left.set_ylabel(r'N in the melt [ppm atm$^{-1/2}$]')
        left.set_yticks([1e-2, 1.0, 1e2, 1e4])
        left.minorticks_off()
        left.legend(fontsize='small', loc='upper right')
        for n_o, style in ((1.0, ':'), (1.5, '-'), (2.0, ':')):
            right.axvline(n_o, ls=style, color='C3', zorder=0)
        right.set(xlim=(0.7, 2.3), ylim=(5.6, -0.6), xlabel='O per N, 2 s.d.')
        right.set_xticks([1.0, 1.5, 2.0])
        right.set_yticks(range(6), [name for name, *_ in melts] + ['mean'])
        right.minorticks_off()
        right.grid(False, axis='x')
        fig.tight_layout()
        return fig

    legend_clear(figure())
    validation_plot(figure, 'melt_oxygen_nitrogen')


def _fes_ppmw(temp, bar):
    """S [ppmw] of a melt with 10 wt% FeO in balance with liquid FeS, Thomas & Wood (2026).

    Eq. 29 with the capacity of the law of the code at 1 bar and the pressure term of Eq. 15.
    The FeO content is that of the peridotite KLB-1 with 10 wt% FeO.
    """
    oxides = {'SiO2': 60.084, 'TiO2': 79.866, 'Al2O3': 101.961}
    oxides |= {'MgO': 40.304, 'CaO': 56.077, 'Na2O': 61.979}
    other = sum(KLB1[ox] / mass for ox, mass in oxides.items())
    other *= 90.0 / sum(KLB1[ox] for ox in oxides)
    feo = 10.0 / 71.844
    activity = 1.38 * feo / (feo + other)
    log_c = SolubilityS2().ln_capacity(temp) / math.log(10) - 0.0573 * bar / temp
    log_s = -4.1925 + 1.019 * math.log10(temp) + 6380.0 / temp + log_c
    return 10 ** (log_s - math.log10(activity) + 0.0455 * bar / temp)


def _namur_ppmw(temp, bar, log10_fo2):
    """S [ppmw] of a reduced melt at sulfide saturation, Namur et al. (2016), Eq. 10."""
    ln_wt = 7.25 - 2.54e4 / temp + 0.04 * bar / temp - 0.551 * log10_fo2 + 0.402
    return 1e4 * math.exp(ln_wt)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_sulfur_limit_matches_the_2_published_laws(validation_plot, legend_clear):
    """The larger of the FeS limit of Thomas & Wood (2026) and Eq. 10 of Namur et al. (2016)."""
    # they calculate 2147 ppm for a basalt at 1400 C and 1 bar: its capacity (Eq. 15: 0.3039 ppm)
    # and its 8.27 mol% FeO with the coefficient 1.38, not capacity and FeO of the peridotite
    temp = 1673.15
    law = math.exp(SolubilityS2().ln_capacity(temp))
    basalt = _fes_ppmw(temp, 1.0) * (0.3039 / law) * 0.09941 / (1.38 * 0.0827)
    assert basalt == pytest.approx(2147.0, rel=0.01)
    assert abs(1.38 * basalt - 2147.0) > 500.0  # an ideal melt gives 2956 ppm

    # near the buffer FeS sets the limit; it falls with pressure, as the capacity does
    for bar in (0.0, 1.0, 1e4, 2.5e4):
        assert mo.sulfur_limit(temp, bar, -9.0) == pytest.approx(_fes_ppmw(temp, bar), rel=1e-3)
    assert mo.sulfur_limit(temp, 1.0, -9.0) == pytest.approx(3856.0, rel=1e-3)
    assert mo.sulfur_limit(temp, 2.5e4, -9.0) == pytest.approx(2569.0, rel=1e-3)
    # far below the buffer the limit is that of a melt without FeO; it rises with pressure
    for bar in (0.0, 1.0, 1e4, 2.5e4, 4e4):
        assert mo.sulfur_limit(2000.0, bar, -13.0) == pytest.approx(
            _namur_ppmw(2000.0, bar, -13.0), rel=1e-10
        )
    assert mo.sulfur_limit(2000.0, 4e4, -13.0) > 2.0 * mo.sulfur_limit(2000.0, 1.0, -13.0)

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        ink = plt.rcParams['text.color']
        fo2 = np.linspace(-16.0, -4.0, 200)
        for k, bar in enumerate((1.0, 2.5e4)):
            fes, namur = _fes_ppmw(2000.0, bar), [_namur_ppmw(2000.0, bar, x) for x in fo2]
            ax.plot(fo2, np.full(fo2.size, fes) / 1e4, ':', color=f'C{k}')
            ax.plot(fo2, np.array(namur) / 1e4, '--', color=f'C{k}')
            code = [mo.sulfur_limit(2000.0, bar, x) / 1e4 for x in fo2[::14]]
            ax.plot(fo2[::14], code, 'os'[k], color=f'C{k}', label=f'code, {bar:g} bar')
        ax.plot([], [], ':', color=ink, label='liquid FeS')
        ax.plot([], [], '--', color=ink, label='melt with little FeO')
        ax.set(yscale='log', ylim=(0.05, 300), ylabel='largest S content [wt%]')
        ax.set_xlabel(r'$\log_{10}\,(f_{\rm O_2}\,/\,{\rm bar})$ at 2000 K')
        ax.minorticks_off()
        ax.legend(loc='upper right', fontsize='small')
        fig.tight_layout()
        return fig

    legend_clear(figure())
    validation_plot(figure, 'melt_oxygen_limit')


@pytest.mark.physics_invariant
def test_sulfur_limit_is_bounded_and_rises_with_reduction_and_temperature():
    """Between 1000 and 6000 K, 0 and 1e6 bar, IW-14 and IW+8: 0 < limit <= 1e6 ppmw.

    The laws have no range in temperature; the function takes 1 K and more.
    """
    assert 0.0 <= mo.sulfur_limit(1.0, 1.0, -7.0) <= 1e6
    grid = [
        [
            [mo.sulfur_limit(t, p, f) for f in np.linspace(-40.0, 2.0, 30)]
            for p in (0.0, 1.0, 1e4, 4e4, 1e6)
        ]
        for t in np.linspace(1000.0, 6000.0, 26)
    ]
    grid = np.array(grid)
    assert np.isfinite(grid).all() and grid.min() > 0.0 and grid.max() == pytest.approx(1e6)
    assert (np.diff(grid, axis=2) <= 0.0).all()  # less S in a more oxidised melt
    assert (np.diff(grid, axis=0) >= 0.0).all()  # more S in a hotter melt
    # each pressure term stops at the highest pressure of its runs, the first at 25 kbar
    fes, namur = ([mo.sulfur_limit(2000.0, p, f) for p in (2e4, 2.5e4, 3e4)] for f in (-5, -13))
    assert fes[0] > fes[1] == fes[2] and namur[0] < namur[1] < namur[2]
    assert mo.sulfur_limit(2000.0, 4e4, -13.0) == mo.sulfur_limit(2000.0, 1e6, -13.0) < 1e6


@pytest.mark.parametrize(
    ('values', 'name'),
    [
        ((math.nan, 1.0, -7.0), 'temp'),
        ((math.inf, 1.0, -7.0), 'temp'),
        ((0.0, 1.0, -7.0), 'temp'),
        ((1e-305, 1.0, -7.0), 'temp'),
        ((2000.0, math.nan, -7.0), 'pressure'),
        ((2000.0, -1.0, -7.0), 'pressure'),
        ((2000.0, 1.0, math.nan), 'log10_fo2'),
        ((2000.0, 1.0, -math.inf), 'log10_fo2'),
    ],
)
def test_sulfur_limit_refuses_a_state_that_is_none(values, name):
    """A NaN must not come out as the largest limit, which marks no melt."""
    with pytest.raises(ValueError, match=name):
        mo.sulfur_limit(*values)


@pytest.mark.physics_invariant
def test_the_2_parts_of_the_nitrogen_law_add_up_to_it():
    """Only the nitride depends on fO2, as fO2^-0.69, and only as the root of the N2 pressure."""
    law = SolubilityN2('dasgupta')
    for p, ptot, temp, iw in ((0.0, 1.0, 1700.0, 0.0), (3.0, 500.0, 2100.0, -4.0)):
        nitride, molecular = law.dasgupta_parts(p, ptot, temp, iw)
        assert law(p, ptot, temp, iw) == nitride + molecular
        assert min(nitride, molecular) >= 0.0
        more, same = law.dasgupta_parts(p, ptot, temp, iw - 1.0)
        assert more == pytest.approx(nitride * math.exp(1.6), rel=1e-12) and same == molecular
        root, linear = law.dasgupta_parts(4.0 * p, ptot, temp, iw)
        assert (root, linear) == pytest.approx((2.0 * nitride, 4.0 * molecular), rel=1e-12)
