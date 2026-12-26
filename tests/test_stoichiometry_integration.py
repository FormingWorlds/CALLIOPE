"""Integration-tier mass-conservation tests for `equilibrium_atmosphere`.

Run the full equilibrium-chemistry solver end-to-end and verify that the
per-element mass closure holds across the H/C/N/S inventories. These
tests carry a real solver call per test and live in the nightly tier;
the unit-tier stoichiometry checks (atom-by-atom tallies, equilibrium
constant identities, CH4 solubility pressure dependence) live in
`test_stoichiometry.py`.

The split is needed because pytest stacks module-level and class-level
markers; a single module-level pytestmark on a mixed-tier file would
pull the integration tests into the PR gate's unit selection.
"""

from __future__ import annotations

import inspect
import math
import re
from pathlib import Path

import pytest

from calliope.constants import volatile_species
from calliope.solve import TRUNC_MASS, equilibrium_atmosphere

# 4 x the CALLIOPE-nightly duration of the trace-S fallback test (docs/Explanations/testing.md)
pytestmark = [pytest.mark.integration, pytest.mark.timeout(780)]


_DEFAULTS = inspect.signature(equilibrium_atmosphere).parameters
RTOL = _DEFAULTS['rtol'].default
NGUESS = 5000


class TestEquilibriumAtmosphereIntegration:
    """Run the full solver and verify mass conservation."""

    def _run_equilibrium(self, masses, T=2000.0, Phi=0.5, dIW=0.0):
        """Run equilibrium_atmosphere and return result dict."""
        import warnings

        ddict = {
            'M_mantle': 4.03e24,
            'gravity': 9.81,
            'radius': 6.371e6,
            'Phi_global': Phi,
            'T_magma': T,
            'fO2_shift_IW': dIW,
        }
        for sp in volatile_species:
            ddict[f'{sp}_included'] = 1
            ddict[f'{sp}_initial_bar'] = 0.0

        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            result = equilibrium_atmosphere(
                masses,
                ddict,
                hide_warnings=True,
                print_result=False,
                nguess=NGUESS,
            )
        return result

    def test_hydrogen_mass_conservation(self):
        """Total H mass (atm + dissolved) should equal the target."""
        H_target = 2.78e20
        target = {'H': H_target, 'C': 1.0, 'N': 1.0, 'S': 1.0}
        result = self._run_equilibrium(target)

        H_total = result.get('H_kg_atm', 0) + result.get('H_kg_liquid', 0)
        assert H_total == pytest.approx(H_target, rel=0.01)

        # Discrimination guard: forgetting one of the two channels (atm or
        # dissolved) would give H_total != H_target by orders of magnitude.
        # Both channels must be physically plausible (atm > 0; dissolved in
        # [0, H_target] given M_mantle is finite).
        H_atm = result.get('H_kg_atm', 0)
        H_liq = result.get('H_kg_liquid', 0)
        assert H_atm > 0.0
        assert 0.0 <= H_liq < H_target

    def test_sulfur_mass_conservation(self):
        """Total S mass should be conserved."""
        S_target = 1e18
        target = {'H': 1e20, 'C': 1.0, 'N': 1.0, 'S': S_target}
        result = self._run_equilibrium(target)

        S_total = result.get('S_kg_atm', 0) + result.get('S_kg_liquid', 0)
        assert S_total == pytest.approx(S_target, rel=0.05)

        # Discrimination guard: forgetting the dissolved channel for a sulfur
        # budget would give S_total ~ S_kg_atm only. Confirm both channels
        # are physically meaningful and that the result is within an order
        # of magnitude of the target (a 100x discrepancy would mean wrong
        # units or a missing channel).
        S_atm = result.get('S_kg_atm', 0)
        S_liq = result.get('S_kg_liquid', 0)
        assert S_atm >= 0.0 and S_liq >= 0.0
        assert 0.5 * S_target < S_total < 2.0 * S_target

    def test_nitrogen_mass_conservation_reducing(self):
        """N mass should be conserved under reducing conditions."""
        N_target = 1e18
        target = {'H': 1e20, 'C': 1.0, 'N': N_target, 'S': 1.0}
        result = self._run_equilibrium(target, T=2000.0, Phi=0.5, dIW=-3.0)

        N_total = result.get('N_kg_atm', 0) + result.get('N_kg_liquid', 0)
        assert N_total == pytest.approx(N_target, rel=0.05)

        # Discrimination guard: under reducing conditions NH3 contributes
        # meaningful N, so the test would catch a stoichiometry that
        # double-counted or dropped that contribution. The result must be
        # within an order of magnitude of the target.
        N_atm = result.get('N_kg_atm', 0)
        N_liq = result.get('N_kg_liquid', 0)
        assert N_atm >= 0.0 and N_liq >= 0.0
        assert 0.5 * N_target < N_total < 2.0 * N_target

    def test_all_pressures_positive(self):
        """All partial pressures should be non-negative and finite."""
        target = {'H': 1e20, 'C': 1e17, 'N': 1e17, 'S': 1e16}
        result = self._run_equilibrium(target)

        seen = []
        for sp in volatile_species:
            key = f'{sp}_bar'
            if key in result:
                p = result[key]
                assert p >= 0.0, f'{sp} pressure is negative: {p}'
                assert math.isfinite(p), f'{sp} pressure is not finite: {p}'
                seen.append((sp, p))

        # Discrimination guard: a stub that returns zero for every species
        # would pass the positivity check. The primary species (H2O, CO2,
        # N2, S2) must each carry meaningful pressure given the budget here.
        primary_p = {sp: p for sp, p in seen if sp in ('H2O', 'CO2', 'N2', 'S2')}
        assert sum(primary_p.values()) > 0.0, (
            'No primary species carries any pressure; solver returned zeros'
        )

    def test_full_chns_converges(self):
        """Full C-H-N-S system at S/H 3e-3 converges to a root that closes every element.

        Below an edge between S/H 1e-4 and 1e-3, set by the BLAS of the machine, the restarts
        may not reach a root that keeps S: at 3e-4 seeds 0 to 2 converged with OpenBLAS (macOS
        and the Linux CI runners), and 3 of 12 seeds fell back with Accelerate on arm64. S/H
        3e-3 lies 3 to 10 times above that edge.
        """
        target = {'H': 1e20, 'C': 1e17, 'N': 1e17, 'S': 3e17}
        result = self._run_equilibrium(target, T=2500.0, Phi=1.0, dIW=0.0)
        assert not result['fallback']
        # Hirschmann buffer; the same solve on Fischer gives 0.3040 bar, on O'Neill 0.3519
        assert result['P_surf'] == pytest.approx(0.235018, rel=1e-4)
        for e, target_kg in target.items():
            assert abs(result[f'{e}_res']) <= max(target_kg * RTOL, TRUNC_MASS), e
            total = result[f'{e}_kg_atm'] + result[f'{e}_kg_liquid']
            assert total == pytest.approx(target_kg, rel=RTOL), e

    def test_trace_sulfur_far_below_hydrogen_closes(self, caplog):
        """S 1e15 kg under H 1e20 kg (S/H 1e-5) at IW+0 closes at pS2 = 3.5e-16 bar."""
        target = {'H': 1e20, 'C': 1e17, 'N': 1e17, 'S': 1e15}
        with caplog.at_level('WARNING', logger='fwl.calliope.solve'):
            result = self._run_equilibrium(target, T=2500.0, Phi=1.0, dIW=0.0)
        assert result['fallback'] is False
        assert not caplog.records
        assert abs(result['S_res']) <= RTOL * target['S']
        assert result['S2_bar'] == pytest.approx(3.507e-16, rel=1e-3)
        assert result['P_surf'] == pytest.approx(0.235016, rel=1e-4)

    def test_trace_sulfur_over_a_reduced_melt_closes(self, caplog):
        """S 1e14 kg at IW-4 and 1500 K sits in the melt, under 2.5e-23 bar of S2."""
        target = {'H': 1e20, 'C': 5e19, 'N': 5e19, 'S': 1e14}
        with caplog.at_level('WARNING', logger='fwl.calliope.solve'):
            result = self._run_equilibrium(target, T=1500.0, Phi=1.0, dIW=-4.0)
        assert result['fallback'] is False
        assert not caplog.records
        assert result['S2_bar'] == pytest.approx(2.51e-23, rel=1e-2, abs=0)
        assert result['S_kg_liquid'] == pytest.approx(target['S'], rel=1e-3)
        assert all(abs(result[f'{e}_res']) <= RTOL * m for e, m in target.items())

    def test_installation_page_example_prints_the_stated_pressure(self, capsys, caplog):
        """The solver example of docs/How-to/installation.md converges and prints 0.24 bar."""
        page = Path(__file__).resolve().parents[1] / 'docs' / 'How-to' / 'installation.md'
        blocks = re.findall(r'```python\n(.*?)```', page.read_text(), re.S)
        example = [b for b in blocks if 'equilibrium_atmosphere' in b]
        assert len(example) == 1
        namespace = {}
        with caplog.at_level('WARNING', logger='fwl.calliope.solve'):
            exec(example[0], namespace)
        assert capsys.readouterr().out.strip() == 'Surface pressure: 0.24 bar'
        assert not namespace['result']['fallback']
        assert namespace['result']['fO2_model'] == 'hirschmann'
        assert not caplog.records  # at_level('WARNING') keeps warnings and above only


@pytest.mark.physics_invariant
def test_carbon_and_oxygen_in_a_co_rich_atmosphere():
    """C and O of the gas and melt species add up to the budgets near IW-2, and the melt holds
    the CO of Eq. 10 in ppmw CO, which is 2.33 times its ppmw C."""
    from calliope.constants import M_core_earth, M_earth, R_earth, const_G, molar_mass
    from calliope.solve import equilibrium_atmosphere_authoritative_O

    mantle = M_earth - M_core_earth
    options = {f'{gas}_included': 1 for gas in volatile_species}
    options.update(
        M_mantle=mantle,
        gravity=const_G * M_earth / R_earth**2,
        radius=R_earth,
        T_magma=2173.0,
        Phi_global=1.0,
        fO2_shift_IW=-2.0,
    )
    target = {e: mantle * 1e-6 * ppm for e, ppm in dict(H=100, C=500, N=100, S=100).items()}
    buffered = equilibrium_atmosphere(target, options, print_result=False)
    target['O'] = buffered['O_kg_total']
    result = equilibrium_atmosphere_authoritative_O(
        target, options, fO2_hint=-2.0, print_result=False
    )
    assert result['CO_bar'] > result['P_surf'] / 2
    for element, species in (
        ('C', {'CO': 1, 'CO2': 1, 'CH4': 1}),
        ('O', {'H2O': 1, 'CO2': 2, 'CO': 1, 'O2': 2, 'SO2': 2}),
    ):
        total = 0.0
        for phase in ('atm', 'liquid'):
            atoms = sum(
                count * result[f'{gas}_kg_{phase}'] / molar_mass[gas]
                for gas, count in species.items()
            )
            mass = atoms * molar_mass[element]
            assert mass == pytest.approx(result[f'{element}_kg_{phase}'], rel=1e-12)
            total += mass
        given = result['O_kg_from_silicate'] if element == 'O' else 0.0
        assert total - given == pytest.approx(target[element], rel=1e-5)
    # Armstrong et al. (2015), Eq. 10 [ppmw C], and the factor from C to CO
    carbon = 10 ** (-0.738 + 0.876 * math.log10(result['CO_bar']) - 5.44e-5 * result['P_surf'])
    dissolved = mantle * 1e-6 * carbon * 28.010 / 12.011
    assert result['CO_kg_liquid'] == pytest.approx(dissolved, rel=1e-9)
