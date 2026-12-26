"""128 random planets with and without the H2 solubility, solves of `src/calliope/solve.py`.

Each planet starts at 2173 K with a given oxygen fugacity, keeps the O budget of that state,
heats to 4000 K and cools to 1500 K while its mantle freezes, 8 steps in all.

- Every solve ends with the law and without it, and closes H, C, N, S and O to 1e-5.
- The dissolved H2 is the value of the law, and the H of the melt counts it.
- The median surface pressure of the hydrogen-rich planets falls when the melt takes up H2.

Commands: docs/How-to/build_tests.md.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.stats import qmc

from calliope.constants import const_G, molar_mass, volatile_species
from calliope.solubility import SolubilityH2
from calliope.solve import equilibrium_atmosphere, equilibrium_atmosphere_authoritative_O

pytestmark = [pytest.mark.integration, pytest.mark.timeout(600)]

# T [K] and melt fraction of each step
PATH = (
    (2173.0, 1.0),
    (4000.0, 1.0),
    (3500.0, 1.0),
    (2800.0, 0.8),
    (2300.0, 0.5),
    (2000.0, 0.2),
    (1700.0, 0.05),
    (1500.0, 0.005),
)
# low and high end: planet mass [Earth masses], H, C, N, S [ppmw of the mantle], all in log10
LOG_RANGES = np.log10([(0.7, 10.0), (10.0, 4.0e4), (10.0, 1.0e4), (10.0, 1.0e4), (10.0, 1.0e4)])


def _planets():
    """128 scrambled Sobol points: solver options and H, C, N, S budgets [kg] of each planet."""
    u = qmc.Sobol(7, scramble=True, seed=61).random_base2(7)
    for draw in u:
        logs = LOG_RANGES[:, 0] + draw[[0, 2, 3, 4, 5]] * np.diff(LOG_RANGES)[:, 0]
        mass, *ppmw = 10.0**logs
        core_fraction = 0.1 + 0.6 * draw[1]
        radius = 1.13 * (1.07 - 0.21 * core_fraction) * mass ** (1.0 / 3.7) * 6.371e6
        mantle = mass * 5.9722e24 * (1.0 - core_fraction)
        gravity = const_G * mass * 5.9722e24 / radius**2
        planet = {s + '_included': 1 for s in volatile_species}
        planet.update(M_mantle=mantle, radius=radius, gravity=gravity)
        planet.update(fO2_shift_IW=-6.0 + 12.0 * draw[6])
        yield planet, dict(zip('HCNS', (1e-6 * mantle * c for c in ppmw)))


def _cool(planet, budget, law):
    """Surface pressure and H2 pressure [bar] of each step, after the checks of mass."""
    offset, guess, states = planet['fO2_shift_IW'], None, []
    for temp, melt in PATH:
        options = {**planet, 'T_magma': temp, 'Phi_global': melt, 'solubility_H2': law}
        if guess is None:
            out = equilibrium_atmosphere(budget, options, print_result=False)
            budget = {**budget, 'O': out['O_kg_total']}
        else:
            out = equilibrium_atmosphere_authoritative_O(
                budget, options, fO2_hint=offset, p_guess=guess, print_result=False
            )
            offset = out['fO2_shift_derived']
        guess = {s: out[s + '_bar'] for s in ('H2O', 'CO2', 'N2', 'S2')}
        for e, kg in budget.items():
            given = out['O_kg_from_silicate'] if e == 'O' else 0.0
            held, slack = (
                out[e + '_kg_atm'] + out[e + '_kg_liquid'],
                1.05e-5 * (max(kg, 0.0) + given),
            )
            assert held - given == pytest.approx(kg, abs=slack)
            assert out[e + '_kg_total'] == pytest.approx(kg, abs=slack), (temp, e)
        ppmw = SolubilityH2(law)(out['H2_bar'], out['P_surf'], temp)
        h2_kg = 1e-6 * ppmw * melt * planet['M_mantle']
        assert out['H2_kg_liquid'] == pytest.approx(h2_kg, rel=1e-9)
        moles = 2 * h2_kg / molar_mass['H2']
        moles += 2 * out['H2O_kg_liquid'] / molar_mass['H2O']
        moles += 4 * out['CH4_kg_liquid'] / molar_mass['CH4']
        assert out['H_kg_liquid'] == pytest.approx(moles * molar_mass['H'], rel=1e-9)
        states.append((out['P_surf'], out['H2_bar']))
    return states


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_every_planet_cools_with_the_law_as_without_it(validation_plot, legend_clear):
    """128 planets, 0.7-10 Earth masses, 10-40,000 ppmw H, IW-6 to IW+6 at the start."""
    lost, runs = [], {law: [] for law in ('none', 'basalt_gilmore26')}
    for i, (planet, budget) in enumerate(_planets()):
        for law, states in runs.items():
            try:
                states.append(_cool(planet, budget, law))
            except RuntimeError as err:
                lost.append((i, law, str(err)))
    assert not lost
    none, h2 = (np.array(states) for states in runs.values())
    assert none.shape == h2.shape == (128, len(PATH), 2)
    assert np.isfinite([none, h2]).all() and min(none.min(), h2.min()) > 0.0

    rich = none[:, :, 1] > 1e3  # more than 1 kbar of H2 without the law
    change = h2[:, :, 0] / none[:, :, 0] - 1.0
    medians = [np.median(change[rich[:, j], j]) for j in range(len(PATH))]
    assert max(medians) < 0 and rich.sum(axis=0).min() > 30
    # hot melt takes up more H2 than cool melt: 39 % less pressure at 4000 K, 13 % at 2173 K
    assert medians[1] == pytest.approx(-0.39, abs=0.03)
    assert medians[0] == pytest.approx(-0.13, abs=0.02)
    # not on every planet: the loss of H2 shifts fO2, and the melt can then release N, S or O
    assert 0 < (change[rich[:, 1], 1] > 0).sum() < 10

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        steps = np.arange(len(PATH))
        for k, (group, marker, label) in enumerate(
            ((rich, 'o', 'more than 1 kbar of H$_2$'), (~rich, 's', 'less'))
        ):
            ratio = [1.0 + change[group[:, j], j] for j in steps]
            low, mid, high = np.array([np.percentile(r, (5, 50, 95)) for r in ratio]).T
            ax.errorbar(
                steps + 0.2 * k,
                mid,
                yerr=(mid - low, high - mid),
                fmt=marker,
                capsize=3,
                label=label,
            )
        ax.axhline(1.0, ls=':', color='C2')
        ax.set_xticks(steps, [f'{temp:.0f}' for temp, _ in PATH])
        ax.set(ylim=(0, 1.7), xlabel='temperature of the step [K]')
        ax.set_ylabel('surface pressure, with / without')
        ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncols=2)
        fig.tight_layout()
        return fig

    legend_clear(figure())
    validation_plot(figure, 'h2_melt_planets')
