"""H2 in silicate melt (`src/calliope/h2_melt.py`) against atmodeller.

- The fugacity fit against the H2 equation of state of Chabrier & Debras (2021) in atmodeller,
  with the dissociation of H2 taken out by the NASA Glenn data of H and H2.
- 240 planets of H and O with 1 H2 law and 1 H2O law in both codes, 1673-4000 K, both on
  the mass basis of the dry melt.

Skipped without atmodeller; the nightly cross-code job runs it. Commands:
docs/How-to/build_tests.md.
"""

from __future__ import annotations

import itertools
import math

import numpy as np
import pytest

from calliope import h2_melt as h2
from calliope.constants import R_gas, const_G, molar_mass, volatile_species
from calliope.oxygen_fugacity import OxygenFugacity
from calliope.solubility import SolubilityH2O
from calliope.solve import equilibrium_atmosphere

atmodeller = pytest.importorskip('atmodeller')
if not hasattr(atmodeller, 'EquilibriumModel'):
    pytest.skip('needs the atmodeller 2.x API', allow_module_level=True)

pytest.importorskip('molmass')

import jax  # noqa: E402
import jax.numpy as jnp  # noqa: E402
from atmodeller.containers import ReservoirSpecies  # noqa: E402
from atmodeller.eos import get_eos_models  # noqa: E402
from atmodeller.solubility.core import Solubility, SolubilityPowerLaw  # noqa: E402
from molmass import Formula  # noqa: E402

pytestmark = [pytest.mark.integration, pytest.mark.timeout(300)]

# Largest difference between the codes that the planets of H and O can have [dex]
H2_DEX, OFFSET_DEX = 0.006, 0.012


def _molecular_share(p, temp):
    """Pressure share of H2 in a gas of H2 and H at ``p`` [bar], ideal, NASA Glenn data."""
    gas = atmodeller.ChemicalSpecies.create_gas
    g_h, g_h2 = (float(gas(s).standard_gibbs_over_RT(temp, 1.0)) for s in ('H', 'H2'))
    k = math.exp(g_h2 - 2.0 * g_h)  # p_H^2 / p_H2 [bar]
    p_h = (math.sqrt(k * k + 4.0 * k * p) - k) / 2.0
    return 1.0 - p_h / p


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_fugacity_fit_matches_the_equation_of_state_without_dissociation(validation_plot):
    """1400-5000 K, 50 bar to 3.2 GPa: the fit is within 5 % of the table of the paper.

    The table starts at 1 bar with f = P, where hot H2 is partly H. The fugacity of molecular
    H2 is f = P x (coefficient of the table) x (H2 share at 1 bar), per H2 pressure at P.
    """
    temps = np.array([1400.0, 1673.15, 2000.0, 2500.0, 3000.0, 3500.0, 4000.0, 5000.0])
    pressures = np.geomspace(50.0, 3.2e4, 9)
    grid_t, grid_p = (v.ravel() for v in np.meshgrid(temps, pressures, indexing='ij'))
    ln_f = jax.vmap(get_eos_models()['H2_chabrier21'].log_fugacity)(grid_t, grid_p)
    table = np.asarray(ln_f) - np.log(grid_p)
    table += [
        math.log(_molecular_share(1.0, t) / _molecular_share(p, t))
        for t, p in zip(grid_t, grid_p)
    ]
    fit = [h2._ln_phi(p, t) for t, p in zip(grid_t, grid_p)]
    assert np.abs(fit - table).max() < 0.05
    # the dissociation at 1 bar changes the fugacity 4 times at 4000 K
    assert 1.0 / _molecular_share(1.0, 4000.0) > 4.0
    assert 0.0 < 1.0 - _molecular_share(1.0, 1673.15) < 1e-3

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        fine = np.geomspace(50.0, 3.2e4, 60)
        for k, row in enumerate((0, 2, 4, 7)):
            t = temps[row]
            ax.plot(fine, np.exp([h2._ln_phi(p, t) for p in fine]), label=f'code, {t:.0f} K')
            points = np.exp(table.reshape(temps.size, pressures.size)[row])
            ax.plot(pressures, points, 'o', color=f'C{k}', label=None if k else 'table')
        ax.set(xscale='log', yscale='log', xlabel='pressure [bar]')
        ax.set_ylabel('fugacity / pressure of H$_2$')
        ax.set_yticks([1, 2, 5, 10], ['1', '2', '5', '10'])
        ax.legend()
        fig.tight_layout()
        return fig

    validation_plot(figure, 'h2_melt_fugacity')


class _H2Law(Solubility):
    """The law of ``calliope.h2_melt`` in JAX: bisection, then 1 Newton step for the slope."""

    def concentration(self, fugacity, *, temperature=None, pressure=None, fO2=None):
        """H2 [ppmw of the dry melt], the mass basis of CALLIOPE."""
        x = jnp.exp(jnp.vectorize(self._ln_x)(fugacity, pressure, temperature))
        x = jnp.minimum(x, h2.X_MAX)
        return 1.0e6 * h2.MASS_RATIO * x / (1.0 - x)

    @staticmethod
    def _ln_a_max(lam):
        """ln of the largest activity: the coexistence line, or the least slope d ln(a)/dx."""
        line = h2._coexistence_line()
        i = jnp.clip(jnp.searchsorted(line.x, lam) - 1, 0, line.x.size - 2)
        two_phases = jnp.polyval(jnp.asarray(line.c)[:, i], lam - jnp.asarray(line.x)[i])
        # d ln(a)/dx falls up to its least value, at x = 1 for a small lam
        low, high = 0.3, 1.0
        for _ in range(50):
            x = 0.5 * (low + high)
            falls = 1.0 / x**2 > 2.0 * lam * (2.0 * h2.SLOPE_1 * x - h2.SLOPE_0 - h2.SLOPE_1)
            low, high = jnp.where(falls, x, low), jnp.where(falls, high, x)
        one_phase = jnp.log(x) + lam * (1.0 - x) ** 2 * (h2.A + 2.0 * (h2.B - h2.A) * x)
        return jnp.where(lam > h2.LAM_CRIT, two_phases, jnp.where(lam > 0, one_phase, 0.0))

    @classmethod
    def _ln_x(cls, p_h2, p, temp):
        def ln_phi(at):
            return sum(c * (at / 1e4) ** m * (1e3 / temp) ** n for m, n, c in h2.LN_PHI)

        held = jnp.clip(p, h2.P_JOIN, h2.P_END)
        lam = (1.0 - temp / h2.TAU + held / h2.PI) / (R_gas * temp)
        volume = h2.V_H2_MELT * (h2.P_JOIN - p) * 1e5 / (R_gas * temp)
        below = jnp.log(p_h2 / h2.P_JOIN) + ln_phi(p) - ln_phi(h2.P_JOIN) + volume
        ln_r = jnp.minimum(jnp.where(p < h2.P_JOIN, below, jnp.log(p_h2 / p)), 0.0)
        ln_a = ln_r - jnp.log1p(jnp.exp(ln_r) * jnp.expm1(-cls._ln_a_max(lam)))

        def miss(u):
            x = jnp.exp(u)
            return u + lam * (1.0 - x) ** 2 * (h2.A + 2.0 * (h2.B - h2.A) * x) - ln_a

        def slope(u):
            x = jnp.exp(u)
            return 1.0 + 2.0 * lam * x * (1.0 - x) * (h2.SLOPE_0 - h2.SLOPE_1 * x)

        def halve(_, ends):
            low, high = ends
            mid = 0.5 * (low + high)
            up = (slope(mid) > 0) & (miss(mid) < 0)
            return jnp.where(up, mid, low), jnp.where(up, high, mid)

        ends = (
            ln_a - 2e5 * jnp.abs(lam),
            jnp.where(lam > h2.LAM_CRIT, jnp.log(h2.X_CRIT), 0.0),
        )
        ends = jax.lax.fori_loop(0, 50, halve, jax.lax.stop_gradient(ends))
        root = 0.5 * (ends[0] + ends[1])
        return root - miss(root) / jax.lax.stop_gradient(jnp.maximum(slope(root), 1e-6))


def _states():
    """Planets of H and O: mass, H content, offset, and temperature with melt fraction."""
    earth = 5.9722e24
    melts = ((4000.0, 1.0), (3000.0, 0.9), (2300.0, 0.5), (1673.0, 0.02))
    for mass, ppmw, offset, (temp, melt) in itertools.product(
        (0.7, 2.5, 10.0), (10.0, 300.0, 5e3, 4e4), (-6.0, -3.0, 0.0, 3.0, 6.0), melts
    ):
        radius = 1.13 * mass ** (1.0 / 3.7) * 6.371e6
        planet = {s + '_included': 1 for s in volatile_species}
        planet.update(M_mantle=0.675 * mass * earth, radius=radius, Phi_global=melt)
        planet.update(T_magma=temp, gravity=const_G * mass * earth / radius**2)
        planet.update(fO2_shift_IW=offset, solubility_H2='basalt_gilmore26')
        yield mass * earth, 1e-6 * ppmw * planet['M_mantle'], planet


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_h_and_o_planets_agree_with_atmodeller(validation_plot):
    """240 planets, 0.7-10 Earth masses, 10-40,000 ppmw H, IW-6 to IW+6 at the solve.

    The codes hold the same H and O, and both count the dissolved gas per dry melt: atmodeller
    leaves H2O and H2 out of the mass of the melt phase. Every planet is compared. What is left
    is the difference of the thermodynamic data of H2O and H2.
    """
    cases, ours = list(_states()), []
    for _, hydrogen, planet in cases:
        budget = {'H': hydrogen, 'C': 1e9, 'N': 1e9, 'S': 1e9}  # traces
        ours.append(equilibrium_atmosphere(budget, planet, print_result=False))

    held = {e: np.array([o[e + '_kg_atm'] + o[e + '_kg_liquid'] for o in ours]) for e in 'HO'}
    assert held['H'] == pytest.approx([hydrogen for _, hydrogen, _ in cases], rel=1e-5)
    given = np.array([out['O_kg_from_silicate'] for out in ours])  # of the traces of S and N
    for e, kg in held.items():  # gas and melt of CALLIOPE make its total
        total = np.array([out[e + '_kg_total'] for out in ours])
        assert kg == pytest.approx(total + (given if e == 'O' else 0.0), rel=1e-9)
    # equal moles: the molar masses of the codes differ in the 5th digit
    budgets = {e: kg * (Formula(e).mass / 1e3 / molar_mass[e]) for e, kg in held.items()}

    gas = tuple(atmodeller.ChemicalSpecies.create_gas(s) for s in ('H2O', 'H2', 'O2'))
    h2o_law = SolubilityPowerLaw(SolubilityH2O()(1.0), 0.5)
    melt = tuple(
        ReservoirSpecies.create_dissolved(s, solubility=law, include_in_phase_mass=False)
        for s, law in (('H2O', h2o_law), ('H2', _H2Law()))
    )
    temps = np.array([planet['T_magma'] for *_, planet in cases])
    result = atmodeller.EquilibriumModel(
        atmodeller.Parameters(
            atmodeller.Planet.from_species(
                gas,
                silicate_melt_species=melt,
                temperature=temps,
                planet_mass=np.array([mass for mass, *_ in cases]),
                core_mass_fraction=0.325,
                mantle_melt_fraction=np.array([p['Phi_global'] for *_, p in cases]),
                surface_radius=np.array([p['radius'] for *_, p in cases]),
            ),
            mass_constraints=budgets,
            solver_parameters=atmodeller.SolverParameters(
                atol=1e-6, rtol=1e-6, max_steps=1024, max_starts=10
            ),
        )
    ).solve_with_default()
    assert np.all(np.asarray(result.checked_solution.success))
    theirs = result.to_dict()
    dissolved = {k: np.ravel(v) for k, v in theirs['silicate_melt']['species']['mass'].items()}
    their_h2 = next(v for k, v in dissolved.items() if k.startswith('H2_'))
    p_o2 = np.ravel(theirs['gas']['species']['partial_pressure']['O2_g'])
    buffer = OxygenFugacity()
    their_offset = np.log10(p_o2) - np.array([buffer(t, 0.0) for t in temps])

    our_h2 = np.array([out['H2_kg_liquid'] for out in ours])
    melt_mass = np.array([p['M_mantle'] * p['Phi_global'] for *_, p in cases])
    share = (our_h2 + np.array([out['H2O_kg_liquid'] for out in ours])) / melt_mass
    d_h2 = np.log10(their_h2 / our_h2)
    d_offset = their_offset - np.array([p['fO2_shift_IW'] for *_, p in cases])
    assert share.shape == d_h2.shape == d_offset.shape == (240,)
    assert 0.0 < share.min() < 1e-4 and 0.5 < share.max() < 1.0  # trace to more than half
    for e, kg in budgets.items():  # gas and melt of atmodeller hold the budget too
        theirs_kg = sum(
            np.ravel(mass) * Formula(name.split('_')[0]).composition()[e].fraction
            for phase in ('gas', 'silicate_melt')
            for name, mass in theirs[phase]['species']['mass'].items()
            if e in name
        )
        assert theirs_kg == pytest.approx(kg, rel=1e-6)
    assert np.abs(d_h2).max() < H2_DEX
    assert np.abs(d_offset).max() < OFFSET_DEX

    def figure():
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        edges = np.geomspace(1e-5, 1.0, 11)
        groups = [(share >= a) & (share < b) for a, b in zip(edges[:-1], edges[1:])]
        middles = np.sqrt(edges[:-1] * edges[1:])
        for values, limit, marker, label in (
            (d_h2, H2_DEX, 'o', 'dissolved H$_2$'),
            (d_offset, OFFSET_DEX, 's', 'IW offset'),
        ):
            largest = [np.abs(values[g]).max() if g.any() else np.nan for g in groups]
            (dots,) = ax.plot(middles, largest, marker, label=label)
            ax.axhline(limit, ls='--', color=dots.get_color())
        ax.set(xscale='log', yscale='log', xlabel='dissolved gas / melt mass')
        ax.set_ylabel('largest difference [dex]')
        ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncols=2)
        fig.tight_layout()
        return fig

    validation_plot(figure, 'h2_melt_atmodeller')
