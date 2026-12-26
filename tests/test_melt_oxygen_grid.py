"""Tests for the O from the silicate in `src/calliope/solve.py` on a grid of 143 planets.

- Sign and monotonicity: a planet ends more reduced than without the 2 terms where its melt
  gives back O, and the difference grows as the melt freezes.
- Sensitivity: the offsets with the fitted 1.39 O per N of the N law in place of 1.5.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import numpy as np
import pytest
from test_melt_oxygen_planets import MELT, TEMP, _freeze

from calliope import melt_oxygen as mo

pytestmark = [pytest.mark.slow, pytest.mark.timeout(3600)]

# the 143 planets of the map: S and N each [ppmw], IW offset at the start, and their states
CONTENT, OFFSET = np.geomspace(10.0, 3162.2777, 11), np.linspace(-5.0, 1.0, 13)
MAP_STATES = tuple((MELT[k], TEMP[k]) for k in (0, 2, 5, 6, 8))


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
