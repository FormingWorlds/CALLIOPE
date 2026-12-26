"""Tests for the O from the silicate in `src/calliope/solve.py` on planets that freeze.

- Conservation: at each melt fraction a count of the atoms, written outside the solver, gives
  the O budget of the molten start, for each of the 3 settings.
- Sign and monotonicity: a planet ends more reduced than without the 2 terms where its melt
  gives back O, and the difference grows as the melt freezes.
- Sensitivity: the offsets with the fitted 1.39 O per N of the N law in place of 1.5.
- Range: the states of 10 planets against the pressures and fO2 of the data of the 2 laws.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import numpy as np
import pytest
from test_melt_oxygen import _rows
from test_melt_oxygen_solve import ATOMS, REFERENCE, SETTINGS, _count_o, _options, _planet

from calliope import melt_oxygen as mo
from calliope.oxygen_fugacity import OxygenFugacity
from calliope.solve import (
    equilibrium_atmosphere,
    equilibrium_atmosphere_authoritative_O,
)

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(120)]

SOLVE = dict(rtol=1e-7, xtol=1e-10, print_result=False, opt_solver=False)
# melt fraction and temperature [K] of a planet that freezes, 1 simple path at each pressure
MELT = (1.0, 0.8, 0.5, 0.3, 0.2, 0.1, 0.05, 0.02, 0.01)
TEMP = (2800.0, 2600.0, 2250.0, 2000.0, 1938.0, 1850.0, 1750.0, 1693.0, 1650.0)
# the 143 planets of the map: S and N each [ppmw], IW offset at the start, and their states
CONTENT, OFFSET = np.geomspace(10.0, 3162.2777, 11), np.linspace(-5.0, 1.0, 13)
MAP_STATES = tuple((MELT[k], TEMP[k]) for k in (0, 2, 5, 6, 8))


def _freeze(ppmw, iw, law, states=tuple(zip(MELT, TEMP)), size=None):
    """Results from the first state, at the offset ``iw``, to the last at its O budget.

    ``ppmw`` holds H, C, N and S per mass of the mantle; ``size`` are options with the size of
    the planet, by default that of Earth.
    """
    size = {k: (size or _options())[k] for k in ('M_mantle', 'gravity', 'radius')}
    budget = {e: 1e-6 * x * size['M_mantle'] for e, x in zip('HCNS', ppmw)}
    (melt, temp), *rest = states
    options = _options(temp, melt, iw, melt_oxygen=law, **size)
    out = equilibrium_atmosphere(budget, options, **SOLVE)
    outs, held = [out | {'fO2_shift_derived': iw}], out['O_kg_total']
    for melt, temp in rest:
        last = outs[-1]
        outs.append(
            equilibrium_atmosphere_authoritative_O(
                budget | {'O': held},
                _options(temp, melt, melt_oxygen=law, **size),
                fO2_hint=last['fO2_shift_derived'],
                p_guess={s: last[s + '_bar'] for s in ('H2O', 'CO2', 'N2', 'S2')},
                random_seed=1,
                **SOLVE,
            )
        )
    return outs


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_a_freezing_planet_keeps_the_atoms_of_its_start(validation_plot, legend_clear):
    """1000 ppmw S and 300 ppmw N at IW-3: the O of gas, melt and silicate stays constant.

    The atoms are counted from the pressures and the laws, with 0, 1 and 1.5 O per ion.
    """
    paths = {law: _freeze((100.0, 100.0, 300.0, 1000.0), -3.0, law) for law in SETTINGS}
    offset = {law: [out['fO2_shift_derived'] for out in outs] for law, outs in paths.items()}
    for law, outs in paths.items():
        counts = {
            setting: [
                _count_o(out, _options(temp, melt), iw, *atoms)
                for out, melt, temp, iw in zip(outs, MELT, TEMP, offset[law])
            ]
            for setting, atoms in ATOMS.items()
        }
        count = counts.pop(law)
        assert count == pytest.approx([count[0]] * len(count), rel=1e-5), law
        # the count of another setting is not constant, so the check separates the 3
        for other, wrong in counts.items():
            assert np.ptp(wrong) > 0.02 * abs(count[0]), (law, other)
    ends = [offset[law][-1] for law in SETTINGS]
    assert ends == pytest.approx([3.14, 0.85, 0.57], abs=0.02)

    def figure():
        import matplotlib.pyplot as plt

        fig, (left, right) = plt.subplots(1, 2)
        for k, law in enumerate(SETTINGS):
            left.plot(MELT, offset[law], ('--', '-.', '-')[k], color=f'C{k}', label=repr(law))
            full = np.array([out['melt_overfull'] == 1 for out in paths[law]])
            x, y = np.array(MELT), np.array(offset[law])
            left.plot(x[~full], y[~full], 'o', color=f'C{k}')
            left.plot(x[full], y[full], 'o', mfc='none', color=f'C{k}')
        for k, gas in enumerate(('SO2', 'CO2', 'H2')):
            for law, style in (('none', '--'), ('sulfide_nitride', '-')):
                bar = [out[gas + '_bar'] for out in paths[law]]
                name = gas.replace('2', '$_2$')
                label = name if style == '-' else None
                right.plot(MELT, bar, style, color=f'C{k + 3}', label=label)
        for ax in (left, right):
            ax.set(xscale='log', xlabel='melt fraction', xlim=(1.15, 0.009))
            ax.set_xticks([1.0, 0.1, 0.01], ['1', '0.1', '0.01'])
            ax.minorticks_off()
        left.set(ylabel=r'oxygen fugacity [$\Delta$IW]', ylim=(-3.3, 5.2))
        left.legend(loc='upper left', fontsize='small')
        right.set(yscale='log', ylabel='pressure [bar]', ylim=(1e-2, 1e5))
        right.set_yticks([1e-2, 1.0, 1e2, 1e4])
        right.minorticks_off()
        right.legend(loc='upper left', fontsize='small')
        fig.tight_layout()
        return fig

    legend_clear(figure())
    validation_plot(figure, 'melt_oxygen_path')


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_the_shift_follows_the_o_that_the_silicate_takes_back(validation_plot):
    """143 planets with 200 ppmw H, 100 ppmw C and equal S and N, at 50 % to 1 % melt.

    With the 2 terms a planet is more reduced where its S and N in the melt hold less O than
    at the start, and only there. The reference is this sign, from the balance of O alone.
    """
    states, content, offset = MAP_STATES, CONTENT, OFFSET
    shift, back, over = np.empty((3, len(states) - 1, content.size, offset.size))
    for i, ppmw in enumerate(content):
        for j, iw in enumerate(offset):
            planet = (200.0, 100.0, ppmw, ppmw), float(iw)
            off, on = (_freeze(*planet, law, states) for law in ('none', 'sulfide_nitride'))
            shift[:, i, j] = [
                b['fO2_shift_derived'] - a['fO2_shift_derived'] for a, b in zip(off, on)
            ][1:]
            given = np.array([out['O_kg_from_silicate'] for out in on])
            back[:, i, j] = given[0] - given[1:]
            over[:, i, j] = [out['melt_overfull'] for out in on][1:]
    assert (np.sign(shift) == -np.sign(back)).all()
    assert (shift < 0.0).all()  # here each melt ends with less S and N than it started with
    size = np.median(-shift, axis=(1, 2))
    assert (np.diff(size) > 0.0).all()  # it grows as the melt freezes
    assert size == pytest.approx([0.04, 0.21, 0.38, 0.59], abs=0.01)
    small = content < 11.0
    assert -shift[:, small].min() < 0.06  # 10 ppmw of each change no planet by 0.1 dex
    # a melt at 3700 K holds less S than one at 2000 K, so the same rule gives the other sign
    planet, path = (1e3, 100.0, 1e3, 100.0), ((1.0, 3700.0), (0.5, 2000.0), (0.01, 1500.0))
    off, on = (_freeze(planet, 2.0, law, path) for law in ('none', 'sulfide_nitride'))
    given = [out['O_kg_from_silicate'] for out in on]
    assert given[1] == pytest.approx(1.13 * given[0], rel=0.01) and given[2] < 0.02 * given[0]
    turned = [b['fO2_shift_derived'] - a['fO2_shift_derived'] for a, b in zip(off, on)]
    assert turned == pytest.approx([0.0, 0.056, -0.209], abs=0.005)

    def figure():
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(2, 2, sharex=True, sharey=True, layout='constrained')
        levels, ink = [0.0, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0], plt.rcParams['text.color']
        colors = plt.get_cmap('viridis')(np.linspace(0.0, 1.0, len(levels) - 1))
        for ax, change, mark, (melt, _) in zip(axes.flat, shift, over, states[1:]):
            filled = ax.contourf(offset, content, -change, levels, colors=colors)
            if mark.any():
                ax.contour(offset, content, mark, [0.5], colors='w', linestyles='--')
            ax.set(yscale='log', xticks=(-4, -2, 0))
            ax.set_title(f'{melt:.0%} melt'.replace('%', ' %'), fontsize='medium', color=ink)
            ax.minorticks_off()
        fig.supxlabel(r'oxygen fugacity at the start [$\Delta$IW]', fontsize='medium')
        fig.supylabel('S and N, each [ppmw of the mantle]', fontsize='medium')
        bar = fig.colorbar(filled, ax=axes)
        bar.set_label('more reduced by [dex]', fontsize='medium')
        bar.ax.set_yticks(levels, [f'{v:g}' for v in levels])
        return fig

    validation_plot(figure, 'melt_oxygen_map', kind='map')


@pytest.mark.physics_invariant
def test_the_fitted_o_per_n_moves_only_the_most_reduced_planets(monkeypatch):
    """The N law has a slope of 1.39 O per N, the code counts 1.5: the change of the offset.

    Fewer O per N mean a smaller take-back, so each planet of the map ends less reduced.
    """

    def offsets(ppmw, iw, per_n):
        rates = mo.O_PER_SULFIDE_S, mo.O_PER_NITRIDE_N * per_n / 1.5
        monkeypatch.setitem(mo.MELT_OXYGEN, 'sulfide_nitride', rates)
        outs = _freeze((200.0, 100.0, ppmw, ppmw), float(iw), 'sulfide_nitride', MAP_STATES)
        return [out['fO2_shift_derived'] for out in outs[1:]]

    moved = np.empty((CONTENT.size, OFFSET.size, len(MAP_STATES) - 1))
    for i, ppmw in enumerate(CONTENT):
        for j, iw in enumerate(OFFSET):
            baseline = offsets(ppmw, iw, 1.5)
            moved[i, j] = np.subtract(offsets(ppmw, iw, 1.39), baseline)
    assert (moved > 0.0).all()
    assert np.median(moved, axis=(0, 1)) == pytest.approx([0.002] * 4, abs=1e-3)
    assert moved.max(axis=(0, 1)) == pytest.approx([0.04, 0.28, 0.49, 0.58], abs=0.01)
    at_iw_minus_3 = moved[:, OFFSET.tolist().index(-3.0)]
    assert at_iw_minus_3.max(axis=0) == pytest.approx([0.031, 0.053, 0.049, 0.051], abs=1e-3)
    assert moved[:, OFFSET > -3.0].max() < 0.05


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_the_planets_lie_above_the_pressure_of_the_sulfur_data(validation_plot, legend_clear):
    """States of 10 planets from molten to 1 % melt against the data of the 2 laws.

    The S law and the test of 1 O per S rest on runs at 1 bar (O'Neill & Mavrogenes 2002,
    Table 2; Gaillard et al. 2022: IW-1 to FMQ+0.1). The N law has runs from 1 bar to 8.2 GPa
    and IW-8.3 to IW+8.7 (Dasgupta et al. 2022, p. 300).
    """
    rows = np.unique(np.load(REFERENCE)['planets'][::2], axis=0)
    states = tuple((MELT[k], TEMP[k]) for k in (0, 2, 3, 5, 6, 8))
    bar, iw = np.empty((2, len(rows), len(states)))
    for k, (*row, _, _) in enumerate(rows):
        size, _ = _planet(row, 2173.0, 1.0)
        outs = _freeze(row[2:6], row[6], 'sulfide_nitride', states, size)
        bar[k] = [out['P_surf'] for out in outs]
        iw[k] = [out['fO2_shift_derived'] for out in outs]
    runs = np.array([float(r['log10_fO2_bar']) for r in _rows('oneill2002_sulfur.csv')])
    runs = runs - OxygenFugacity()(1673.15, 0.0)
    assert (runs.min(), runs.max()) == pytest.approx((-1.19, 2.95), abs=0.01)
    assert (bar.min(), bar.max()) == pytest.approx((55.8, 3.56e4), rel=0.02)
    inside = (bar < 8.2e4) & (iw > -8.3) & (iw < 8.7)
    assert 0.9 < inside.mean() < 1.0  # the N data hold most states, the S data none

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        ax.fill_between([1.0, 8.2e4], -8.3, 8.7, color='C1', alpha=0.2, lw=0, label='N data')
        ax.vlines(1.0, runs.min(), runs.max(), color='C3', lw=8, label='S data')
        for k in range(len(rows)):
            label = 'planets that freeze' if k == 0 else None
            ax.plot(bar[k], iw[k], '-', color='C0', alpha=0.5)
            ax.plot(bar[k, :1], iw[k, :1], 'o', color='C0', label=label)
        ax.set(xscale='log', xlabel='surface pressure [bar]', xlim=(0.5, 1e6))
        ax.set(ylabel=r'oxygen fugacity [$\Delta$IW]', ylim=(-10.0, 15.0))
        ax.minorticks_off()
        ax.legend(loc='upper left', fontsize='small', ncols=3)
        fig.tight_layout()
        return fig

    legend_clear(figure())
    validation_plot(figure, 'melt_oxygen_range')
