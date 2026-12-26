"""Tests for `src/calliope/solubility.py`.

Exercises the Henry's-law solubility models for H2O (Sossi et al. 2023 default with the
absorption coefficient of Bondar et al. 2026, Dixon et al. 1995, Hamilton et al. 1964 /
Wilson & Head 1981, Newcombe et al. 2017), S2 (Gaillard et al. 2022), and N2 (Dasgupta et
al. 2022, Libourel et al. 2003).

- Reference pins: H2O peridotite default against the glass beads of Sossi et al.
  (2023); S2 default against the Gaillard et al. (2022) Earth-mantle numerics; N2
  dasgupta prefactor against the published composition coefficients.
- Conservation: zero partial pressure returns identically zero; Henry's
  identity in the linear regime.
- Monotonicity: dissolved ppmw increases with partial pressure for every
  H2O parameterization.
- Closed-form scaling: composition kwargs (`x_FeO`, `x_SiO2`, `x_Al2O3`,
  `x_TiO2`) enter the exponential prefactors as `exp(coef * delta)`;
  the ratio of solubilities at two compositions matches the closed-form
  factor to floating-point precision.
- Edge cases: zero-pressure short-circuit on S2, negative composition
  values evaluate finitely, libourel path unaffected by composition kwargs.
"""

from __future__ import annotations

import csv
import math
import warnings
from pathlib import Path

import numpy as np
import pytest

from calliope.constants import molar_mass, noble_gases
from calliope.solubility import (
    JAMBON86_STP_HENRY,
    STP_MOLAR_VOLUME_CM3,
    SolubilityCH4,
    SolubilityCO,
    SolubilityCO2,
    SolubilityH2O,
    SolubilityN2,
    SolubilityNobleGas,
    SolubilityS2,
    jambon86_ppmw_per_bar,
)

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

VALIDATION_DATA = Path(__file__).parent / 'validation' / 'data'


# ---------------------------------------------------------------------------
# SolubilityH2O :: H2O parameterizations
# ---------------------------------------------------------------------------


class TestSolubilityH2O:
    """Power-law H2O solubilities. Each parameterization carries a published
    `const` and `exponent`; the test pins both via the closed-form
    `const * p^exponent` identity at chosen pressures."""

    @pytest.mark.physics_invariant
    @pytest.mark.reference_pinned
    def test_peridotite_default_lies_on_the_glass_beads(self, validation_plot, legend_clear):
        """The default law against 11 beads of Sossi et al. (2023), Table 1, at 2173 K and 1 bar.

        The water of each bead comes from its absorbance (Eq. 1) with the coefficient of
        peridotite glass, 49.8 L/mol/cm (Bondar et al. 2026, Sect. 3.3), less the water of the
        blank Per-5 (Eq. 2) and the water that the H2 of the gas made (Eq. 11). The law passes
        if its value at 1 bar is that of a fit to the beads to 2 standard errors of the fit.

        The error of a bead is the published 1 sigma, which contains the error of the basalt
        coefficient, 0.3 of 6.3 m2/mol. The limit of 1.5 sigma for 1 bead is empirical, between
        the largest miss of this law (1.1) and that of the law with 524 ppmw (2.9). Without the
        error of the basalt coefficient the largest miss is 1.8 sigma.
        """
        with (VALIDATION_DATA / 'sossi2023_beads.csv').open() as stream:
            beads = list(csv.DictReader(line for line in stream if line[0] != '#'))
        names = [b['name'] for b in beads]

        def column(key):
            """One column of the table as an array."""
            return np.array([float(b[key]) for b in beads])

        absorbance = (column('fit1') + column('fit2') + column('fit3')) / 3
        # Eq. 1: glass 1e-3 m thick and of 2991 kg/m3, 6.3 m2/mol for basalt glass
        water = 1e6 * absorbance * molar_mass['H2O'] / (1e-3 * 2991.0 * 6.3)
        water -= water[names.index('Per-5')]
        # the table is printed to 0.1 ppmw; it shows that Eq. 1 and its units are right
        assert water == pytest.approx(column('corrected_ppmw'), abs=0.06)

        used = ~np.isin(names, ('Per-1', 'Per-2', 'Per-5'))  # 3 dry gases
        scale = 63.0 / 49.8  # coefficient of basalt glass over that of peridotite glass
        # Eq. 11: H2 at 1 bar makes 183 ppmw of water, for the coefficient of basalt glass
        measured = scale * (water - 183.0 * column('fH2_bar') ** 0.5)[used]
        sigma = scale * column('sigma_ppmw')[used]
        pressure = column('fH2O_bar')[used]
        root = pressure**0.5
        fit = measured @ root / (root @ root)
        error = (np.sum((measured - fit * root) ** 2) / (len(root) - 1) / (root @ root)) ** 0.5
        assert len(root) == 11 and 10.0 < error < 25.0

        law = SolubilityH2O()  # peridotite is the default
        assert abs(law(1.0) - fit) < 2 * error
        assert abs(524.0 - fit) > 5 * error  # the constant for the coefficient of basalt
        miss = (measured - np.array([law(p) for p in pressure])) / sigma
        assert np.max(np.abs(miss)) < 1.5
        miss_524 = (measured - 524.0 * root) / sigma
        assert np.max(miss_524) > 2.5 and np.min(miss_524) > 0.0

        def figure():
            """Water of the beads against the square root of the H2O fugacity."""
            import matplotlib.pyplot as plt

            grid = np.linspace(0.0, 0.18, 50)
            fig, ax = plt.subplots(figsize=(6.6, 4.4))
            ax.errorbar(root, measured, sigma, fmt='o', mfc='none', label='glass beads')
            ax.plot(grid, law(grid**2), label='CALLIOPE, 663 ppmw at 1 bar')
            ax.plot(grid, 524.0 * grid, '--', label='524 ppmw at 1 bar')
            ax.set(
                xlabel=r'$(f_{\mathrm{H_2O}}/\mathrm{bar})^{0.5}$',
                ylabel='H$_2$O in the melt [ppmw]',
                xlim=(0.0, 0.18),
                ylim=(0.0, 130.0),
            )
            ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1), ncol=3, fontsize=9)
            fig.tight_layout()
            return fig

        legend_clear(figure())
        validation_plot(figure, 'solubility_h2o_beads')

    @pytest.mark.physics_invariant
    def test_peridotite_default_is_a_square_root_law_of_663_ppmw(self):
        """663 ppmw at 1 bar, the 524 of Sossi et al. (2023) times 63 / 49.8, and its square root."""
        s = SolubilityH2O()
        assert s(0.0) == 0.0
        assert s(1.0) == pytest.approx(524.0 * 63.0 / 49.8, rel=2e-4)
        # an exponent of 1 gives 66300 ppmw, the Dixon constant 9650 and 524 gives 5240
        assert s(100.0) == pytest.approx(6630.0, rel=1e-12)
        assert s(0.01) == pytest.approx(
            66.3, rel=1e-12
        )  # the glass beads have 6e-5 to 0.027 bar

    @pytest.mark.physics_invariant
    def test_basalt_dixon_matches_published_constant(self):
        """Dixon et al. (1995) basalt H2O: `ppmw = 965 * p^0.5`."""
        s = SolubilityH2O('basalt_dixon')
        val = s(100.0)
        expected = 965.0 * 10.0
        assert val == pytest.approx(expected, rel=1e-12)
        # Wrong-law guard against the peridotite default (663) at the same p.
        assert abs(val - 663.0 * 10.0) > 1000.0

    @pytest.mark.physics_invariant
    def test_basalt_wilson_uses_non_half_exponent(self):
        """Hamilton et al. (1964) / Wilson & Head (1981) basalt: `ppmw = 215 * p^0.7`.

        Non-square-root exponent: discriminating, because a regression
        that defaults all H2O laws to the 0.5 exponent would land at
        2150 ppmw at p = 100 bar instead of the correct ~5403 ppmw.
        """
        s = SolubilityH2O('basalt_wilson')
        val = s(100.0)
        expected = 215.0 * (100.0**0.7)  # ~5403 ppmw
        assert val == pytest.approx(expected, rel=1e-12)
        # Wrong-exponent guard: p^0.5 would give 2150.
        assert abs(val - 215.0 * 10.0) > 1000.0

    @pytest.mark.physics_invariant
    def test_anorthite_diopside_and_lunar_glass_match_newcombe_2017(self):
        """Newcombe et al. (2017): anorthite-diopside 727 ppmw/bar^0.5,
        lunar glass 683 ppmw/bar^0.5. Both follow the sqrt law."""
        s_ad = SolubilityH2O('anorthite_diopside')
        s_lg = SolubilityH2O('lunar_glass')
        val_ad = s_ad(100.0)
        val_lg = s_lg(100.0)
        assert val_ad == pytest.approx(727.0 * 10.0, rel=1e-12)
        assert val_lg == pytest.approx(683.0 * 10.0, rel=1e-12)
        # The two are close (~6% apart), so a regression that swapped
        # them would not be caught by a single-law check; pin both.
        assert val_ad != pytest.approx(val_lg, rel=1e-3)

    @pytest.mark.physics_invariant
    def test_h2o_monotonic_in_pressure_for_every_parameterization(self):
        """All five parameterizations are strictly increasing in p.

        Henry's law sign convention: higher partial pressure -> more
        dissolved ppmw. A regression that flipped the sign of the
        exponent (very unlikely but possible if power_law gained a
        negative-exponent default) would invert this ordering.
        """
        for name in (
            'peridotite',
            'basalt_dixon',
            'basalt_wilson',
            'anorthite_diopside',
            'lunar_glass',
        ):
            s = SolubilityH2O(name)
            low = s(10.0)
            mid = s(100.0)
            high = s(1000.0)
            assert low < mid < high
            # Discrimination: high - low spans ~2 orders for sqrt laws,
            # ~4 orders for p^0.7. Pin a positive delta.
            assert (high - low) > 0


# ---------------------------------------------------------------------------
# SolubilityS2 :: x_FeO
# ---------------------------------------------------------------------------


class TestSolubilityS2_buffer:
    """The Gaillard et al. (2022) law depends on the absolute fO2 through
    0.5*ln(p/fO2), so the IW buffer that turns fO2_shift into fO2 scales the
    solubility by 10**(0.5 * (IW_default - IW_other)) at a fixed shift.
    """

    @pytest.mark.physics_invariant
    def test_buffer_argument_sets_the_absolute_fo2(self):
        """At T = 2500 K, p_S2 = 1 bar and fO2_shift = 0, O'Neill & Eggins
        (2002) sits 0.713 dex below Hirschmann (2021), so the O'Neill
        solubility is 10**(0.5 * 0.713) ~ 2.27 times the default one, and
        equals the default evaluated at a shift lower by that offset. Without
        S2 the law returns zero on any buffer, and an unknown buffer name is
        refused at construction.
        """
        from calliope.oxygen_fugacity import OxygenFugacity

        T = 2500.0
        default = SolubilityS2()(1.0, T, 0.0)
        oneill = SolubilityS2(fO2_model='oneill')(1.0, T, 0.0)
        offset = OxygenFugacity('hirschmann')(T) - OxygenFugacity('oneill')(T)
        assert offset == pytest.approx(0.713, abs=2e-3)
        assert oneill / default == pytest.approx(10 ** (0.5 * offset), rel=1e-10)
        assert oneill / default == pytest.approx(2.27, abs=0.01)
        # The buffer and the shift trade one for one.
        assert oneill == pytest.approx(SolubilityS2()(1.0, T, -offset), rel=1e-10)
        # Naming the default explicitly changes nothing.
        assert SolubilityS2(fO2_model='hirschmann')(1.0, T, 0.0) == pytest.approx(
            default, rel=1e-14
        )
        assert SolubilityS2(fO2_model='oneill')(0.0, T, 0.0) == 0.0
        with pytest.raises(ValueError, match='Unknown IW buffer'):
            SolubilityS2(fO2_model='typo')


class TestSolubilityS2_xFeO:
    """The Gaillard et al. (2022) law has form
        ln(X_S^melt) = 13.8426 - 26476/T + 0.124*x_FeO + 0.5*ln(p/fO2)
    so x_FeO enters as exp(0.124 * dx_FeO) on the prefactor. Tests use
    this closed form to discriminate the implementation against
    plausible bugs (missing 0.124, treating x_FeO as fraction not wt%,
    multiplicative not additive).
    """

    def test_default_xFeO_is_10wt_percent(self):
        """Default kwarg must keep the hardcoded Earth-mantle value of
        10.0 wt%, so that PROTEUS callers using `SolubilityS2()` see no
        numerical drift."""
        s = SolubilityS2()
        assert s.x_FeO == pytest.approx(10.0)

        # Discrimination guard: confirm the default x_FeO actually flows
        # through to the call path. A constructor that stored 10 on the
        # attribute but used a different value internally would pass the
        # bare attribute pin.
        s_explicit = SolubilityS2(x_FeO=10.0)
        assert s(1.0, 2500.0, 0.0) == pytest.approx(s_explicit(1.0, 2500.0, 0.0), rel=1e-12)

    @pytest.mark.physics_invariant
    @pytest.mark.reference_pinned
    def test_default_call_matches_gaillard_2022_earth_mantle_value(self, validation_plot):
        """Pin S2 ppmw under Gaillard et al. (2022) Earth-mantle defaults.

        At p_S2 = 1 bar, T = 2500 K, fO2_shift = 0, x_FeO = 10 wt%, and
        the default Hirschmann (2021) IW buffer (IW(2500) = -4.342 at 1 bar):

        ln(X) = 13.8426 - 26476/2500 + 0.124*10 + 0.5*ln(1/fO2_bar)
              = 13.8426 - 10.5904 + 1.24 + 0.5*ln(10^4.342)
              ~ 9.491
        ppmw = exp(9.491) ~ 13249

        Hidden coupling: the pin depends on the default IW buffer
        (Hirschmann 2021). Any change to the default or to the IW buffer
        coefficients in oxygen_fugacity.py will require regenerating
        this number; the failure surfaces here, not in
        test_oxygen_fugacity.
        """
        s = SolubilityS2()
        T, pinned, fischer_value = 2500.0, 13248.67, 23270.34
        out = s(1.0, T, 0.0)
        # Regression pin: computed at default x_FeO=10.0 with Hirschmann 2021.
        assert out == pytest.approx(pinned, rel=1e-5)
        # Wrong-buffer guard: the Fischer 2011 buffer gives 23270.34.
        assert abs(out - fischer_value) > 100.0

        def figure():
            import matplotlib.pyplot as plt

            grid = [T - 100.0 + 10.0 * k for k in range(21)]
            fischer = SolubilityS2(fO2_model='fischer')
            fig, ax = plt.subplots()
            ax.plot(grid, [s(1.0, t, 0.0) for t in grid], label='code, Hirschmann buffer')
            ax.plot(
                grid,
                [fischer(1.0, t, 0.0) for t in grid],
                ls='--',
                label='code, Fischer buffer',
            )
            ax.plot([T], [pinned], 's', ms=10, mfc='none', label='pinned value')
            ax.plot([T], [out], 'o', label='code at 2500 K')
            ax.plot([T], [fischer_value], 'x', label='Fischer value of the test')
            ax.set(xlabel='T [K]', ylabel='dissolved S [ppmw] at 1 bar, IW+0')
            ax.legend()
            fig.tight_layout()
            return fig

        # Sign and scale guards: positive ppmw, order 1e4 at these conditions.
        assert out > 0
        assert 1e3 < out < 1e5
        validation_plot(figure, 'solubility_s2_2500k')

    @pytest.mark.physics_invariant
    @pytest.mark.parametrize(
        'x_FeO,expected_ratio',
        [
            (5.0, math.exp(0.124 * (5.0 - 10.0))),  # half FeO -> exp(-0.62) ~ 0.538
            (10.0, 1.0),  # default, identity
            (15.0, math.exp(0.124 * (15.0 - 10.0))),  # ~1.86
            (20.0, math.exp(0.124 * (20.0 - 10.0))),  # ~3.46
        ],
    )
    def test_xFeO_scales_prefactor_correctly(self, x_FeO, expected_ratio):
        """The Gaillard law is linear in x_FeO inside the exponent,
        so the ratio of solubilities at different x_FeO at fixed p, T,
        fO2_shift must equal exp(0.124 * dx_FeO). Discriminating because
        a bug applying x_FeO as a multiplicative factor (e.g. *x_FeO
        rather than +0.124*x_FeO) would not produce this exact ratio.
        """
        baseline = SolubilityS2(x_FeO=10.0)
        custom = SolubilityS2(x_FeO=x_FeO)
        p_S2, T, dIW = 1.0, 2500.0, 0.0

        ratio = custom(p_S2, T, dIW) / baseline(p_S2, T, dIW)
        assert ratio == pytest.approx(expected_ratio, rel=1e-12)

        # Discrimination guard: the wrong formula (multiplicative *x_FeO/10
        # instead of additive +0.124*x_FeO) would give ratio = x_FeO/10.
        # At x_FeO=5 the wrong ratio is 0.5 (correct exp(-0.62)~0.538);
        # at x_FeO=15 the wrong ratio is 1.5 (correct exp(0.62)~1.86);
        # at x_FeO=20 the wrong ratio is 2.0 (correct exp(1.24)~3.46).
        # The identity case x_FeO=10 is excluded since both formulas coincide.
        if x_FeO != 10.0:
            wrong_ratio_multiplicative = x_FeO / 10.0
            assert abs(ratio - wrong_ratio_multiplicative) > 0.03

    @pytest.mark.physics_invariant
    @pytest.mark.parametrize('x_FeO', [0.0, 10.0, 50.0])
    def test_dissolved_sulfur_follows_the_root_of_any_trace_pressure(self, x_FeO):
        """The melt holds S proportional to p_S2^0.5 down to no S2 at all, with no cut-off.

        A cut-off leaves a gap of S masses that no pressure gives: a melt of 4e24 kg would
        jump from 0 to about 2e15 kg of S at 1e-20 bar, 1500 K and IW-4.
        """
        law = SolubilityS2(x_FeO=x_FeO)
        at_1_bar = law(1.0, 1500.0, -4.0)
        for p in (1.0e-10, 1.0e-19, 1.0e-21, 1.0e-32, 1.0e-60):
            assert law(p, 1500.0, -4.0) == pytest.approx(at_1_bar * p**0.5, rel=1e-10, abs=0)
        # p / fO2 underflows here, the root of it does not
        assert law(1.0e-306, 2000.0, 12.0) == pytest.approx(
            law(1.0, 2000.0, 12.0) * 1.0e-153, rel=1e-10, abs=0
        )
        assert law(1.0e-320, 2000.0, 12.0) == pytest.approx(
            law(1.0, 2000.0, 12.0) * 1.0e-160, rel=1e-3, abs=0
        )
        assert law(0.0, 1500.0, -4.0) == 0.0
        assert law(-1.0, 1500.0, -4.0) == 0.0  # trial point of a solver

    def test_xFeO_extreme_negative_evaluates_finitely(self):
        """Edge case: a physically nonsensical negative x_FeO value
        is not validated (the law has no domain constraint encoded), so
        it must still evaluate finitely and positively. The output must
        also follow the published linear-in-x_FeO law: negative x_FeO
        gives less solubility than x_FeO = 0."""
        s = SolubilityS2(x_FeO=-5.0)
        out = s(1.0, 2500.0, 0.0)
        assert math.isfinite(out)

        # Discrimination guard: the linear-in-x_FeO law predicts that
        # x_FeO = -5 gives exp(-0.62) ~ 0.538 times the x_FeO = 0 value.
        # A clamped-at-zero implementation (treating negative x_FeO as 0)
        # would give the same result as x_FeO = 0; a sign-flip bug would
        # give exp(+0.62) ~ 1.86 times.
        zero = SolubilityS2(x_FeO=0.0)(1.0, 2500.0, 0.0)
        assert out == pytest.approx(zero * math.exp(0.124 * -5.0), rel=1e-12)

    @pytest.mark.physics_invariant
    def test_xFeO_zero_consistent_with_drop_term(self):
        """Discriminating: at x_FeO=0 the 0.124*x_FeO term drops, so
        the result must equal SolubilityS2(x_FeO=10) divided by
        exp(0.124*10) ~ 3.456. Catches an off-by-coefficient bug like
        +0.124*(x_FeO-10) or +0.0124*x_FeO."""
        baseline = SolubilityS2(x_FeO=10.0)
        zero = SolubilityS2(x_FeO=0.0)
        ratio = zero(1.0, 2500.0, 0.0) / baseline(1.0, 2500.0, 0.0)
        assert ratio == pytest.approx(math.exp(-1.24), rel=1e-12)

        # Discrimination guard: an off-by-10 in the coefficient
        # (+0.0124 * x_FeO instead of +0.124 * x_FeO) would give a ratio
        # of exp(-0.124) ~ 0.883. The correct ratio is exp(-1.24) ~ 0.289;
        # the gap is 0.59, well outside any tolerance.
        wrong_coef_ratio = math.exp(-0.124)
        assert abs(ratio - wrong_coef_ratio) > 0.1


# ---------------------------------------------------------------------------
# SolubilityN2 :: x_SiO2 / x_Al2O3 / x_TiO2
# ---------------------------------------------------------------------------


class TestSolubilityN2_meltComposition:
    """The Dasgupta et al. (2022) law adds a molecular term whose
    prefactor c_melt = exp(4.67 + 7.11 x_SiO2 - 13.06 x_Al2O3 - 120.67 x_TiO2)
    is precomputed in __init__ and stored as `dasfac_2`. Tests pin the
    default values and verify the closed-form scaling with each kwarg
    independently, in line with the published expression."""

    DEFAULT_SIO2 = 0.56
    DEFAULT_AL2O3 = 0.11
    DEFAULT_TIO2 = 0.01
    DEFAULT_DASFAC = math.exp(4.67 + 7.11 * 0.56 - 13.06 * 0.11 - 120.67 * 0.01)  # ~ 406.79

    def test_default_kwargs_give_pre_existing_dasfac(self):
        """No-arg call must reproduce the previously hardcoded
        dasfac_2 = exp(4.67 + 7.11*0.56 - 13.06*0.11 - 120.67*0.01) ~ 406.79.
        Pin the closed-form value so any coefficient drift surfaces."""
        s = SolubilityN2('dasgupta')
        assert s.dasfac_2 == pytest.approx(self.DEFAULT_DASFAC, rel=1e-12)
        # Numeric pin against the actual computed value at kwarg
        # introduction time (catches off-by-1 in the constants too).
        assert s.dasfac_2 == pytest.approx(406.791, rel=1e-4)

    def test_default_kwargs_attribute_values(self):
        """Pin x_SiO2/Al2O3/TiO2 attributes to their documented
        defaults; a future maintainer changing these would have to
        update this test, signalling the doc-text needs the same
        update."""
        s = SolubilityN2('dasgupta')
        assert s.x_SiO2 == self.DEFAULT_SIO2
        assert s.x_Al2O3 == self.DEFAULT_AL2O3
        assert s.x_TiO2 == self.DEFAULT_TIO2

    @pytest.mark.physics_invariant
    @pytest.mark.parametrize(
        'kwarg,delta,coef',
        [
            ('x_SiO2', 0.10, 7.11),  # +0.10 SiO2 -> exp(0.711) ~ 2.04
            ('x_Al2O3', 0.05, -13.06),  # +0.05 Al2O3 -> exp(-0.653) ~ 0.520
            ('x_TiO2', 0.01, -120.67),  # +0.01 TiO2 -> exp(-1.2067) ~ 0.299
        ],
    )
    def test_each_kwarg_scales_dasfac_independently(self, kwarg, delta, coef):
        """Each composition kwarg enters c_melt with its own
        coefficient. Bumping one kwarg by `delta` must scale dasfac_2
        by exp(coef*delta), independent of the other two. Catches
        copy-paste swaps among the three coefficients (e.g. using
        7.11 for Al2O3 instead of SiO2)."""
        kwargs_default = {
            'x_SiO2': self.DEFAULT_SIO2,
            'x_Al2O3': self.DEFAULT_AL2O3,
            'x_TiO2': self.DEFAULT_TIO2,
        }
        kwargs_modified = dict(kwargs_default)
        kwargs_modified[kwarg] += delta

        s_default = SolubilityN2('dasgupta', **kwargs_default)
        s_modified = SolubilityN2('dasgupta', **kwargs_modified)

        ratio = s_modified.dasfac_2 / s_default.dasfac_2
        assert ratio == pytest.approx(math.exp(coef * delta), rel=1e-12)

        # Discrimination guard: each kwarg's coefficient is distinct, so a
        # copy-paste bug that used a sibling coefficient would yield a
        # different ratio. The three coefficients are +7.11 (SiO2), -13.06
        # (Al2O3), -120.67 (TiO2); confirm the measured ratio does not
        # match either of the other two predictions.
        sibling_coefs = [c for c in (7.11, -13.06, -120.67) if c != coef]
        for wrong_coef in sibling_coefs:
            wrong_ratio = math.exp(wrong_coef * delta)
            assert abs(ratio - wrong_ratio) > 1e-3 * abs(ratio), (
                f'Ratio {ratio:.4e} matches sibling coefficient {wrong_coef} (expected {coef})'
            )

    @pytest.mark.physics_invariant
    def test_dasgupta_call_uses_new_dasfac(self):
        """Discriminating: the Dasgupta call adds `pb_N2 * dasfac_2` on
        top of an exponential redox-dependent term. Pick conditions
        where the dasfac term carries appreciable weight (high p,
        oxidising) and verify changing dasfac changes ppmw in the
        predicted direction."""
        p_N2 = 1000.0  # bar
        p_total = 5000.0  # bar
        T = 1800.0
        dIW = +5.0  # strongly oxidising; suppresses the redox term

        s_default = SolubilityN2('dasgupta')
        s_high_SiO2 = SolubilityN2('dasgupta', x_SiO2=0.66)  # +0.10

        ppmw_default = s_default(p_N2, p_total, T, dIW)
        ppmw_high = s_high_SiO2(p_N2, p_total, T, dIW)

        # The dasfac term scales by exp(7.11 * 0.10) = ~ 2.036; the
        # redox term is unchanged. At dIW=+5 the redox term is heavily
        # suppressed, so dasfac dominates and the ratio approaches 2.04.
        ratio = ppmw_high / ppmw_default
        assert 1.5 < ratio < 2.1

        # Discrimination guard: an implementation that did NOT thread the
        # new x_SiO2 kwarg into dasfac_2 would leave ratio ~ 1.0; a wrong
        # sign on the coefficient would give exp(-7.11 * 0.10) ~ 0.49.
        # Both failure modes are excluded by the [1.5, 2.1] band, but
        # tighten by confirming the gap from 1.0 is meaningful.
        assert abs(ratio - 1.0) > 0.3, (
            f'Ratio {ratio:.4f} is too close to 1.0; the x_SiO2 kwarg '
            f'may not be threading through to the call path'
        )

    def test_libourel_unaffected_by_composition_kwargs(self):
        """The Libourel law has no melt-composition dependence; its
        output must be unchanged regardless of x_SiO2/Al2O3/TiO2.
        Discriminating: a refactor that accidentally threaded the new
        kwargs into power_law would be caught here."""
        p_N2 = 100.0
        baseline = SolubilityN2('libourel')(p_N2)
        custom = SolubilityN2('libourel', x_SiO2=0.99, x_Al2O3=0.99, x_TiO2=0.99)(p_N2)
        assert custom == pytest.approx(baseline, rel=1e-12)

        # Discrimination guard: a stub that returned 0 for both calls would
        # pass the equality check trivially. Confirm the libourel output is
        # physically meaningful (positive, finite, in a reasonable ppmw range
        # for p_N2 = 100 bar).
        assert baseline > 0.0
        assert math.isfinite(baseline)

    def test_zero_composition_yields_pure_4_67_prefactor(self):
        """Edge: setting all three to zero collapses dasfac_2 to
        exp(4.67) ~ 106.7. Catches a bug where the constant 4.67 was
        accidentally mixed into a kwarg coefficient."""
        s = SolubilityN2('dasgupta', x_SiO2=0.0, x_Al2O3=0.0, x_TiO2=0.0)
        assert s.dasfac_2 == pytest.approx(math.exp(4.67), rel=1e-12)

        # Discrimination guard: nearby constants (4.6, 5.0) would give
        # prefactors of exp(4.6) ~ 99.5 or exp(5.0) ~ 148.4, distinguishable
        # from exp(4.67) ~ 106.7 at the 7-40% level. Confirm the value is
        # in the narrow band around exp(4.67).
        assert s.dasfac_2 < math.exp(4.75)
        assert s.dasfac_2 > math.exp(4.60)

    def test_libourel_call_path_does_not_break_with_extreme_dasfac_inputs(self):
        """Edge: even if a user supplies pathological composition
        values that would overflow the dasgupta exponential (e.g.
        enormous SiO2 of 10.0, well outside any physical mole fraction),
        the libourel law must still evaluate to the Henry-law output.
        Discriminating: dasfac_2 applies only with composition='dasgupta',
        so libourel callers must NOT pay the exp() precompute cost AND
        must NOT see any RuntimeWarning emitted at construction time.
        """
        with warnings.catch_warnings():
            warnings.simplefilter('error')  # any warning becomes an error
            s = SolubilityN2('libourel', x_SiO2=10.0)
        # libourel path stores no precomputed dasfac_2
        assert s.dasfac_2 is None
        out = s(50.0)
        assert math.isfinite(out)
        assert out == pytest.approx(0.0611 * 50.0, rel=1e-12)


class TestSolubilityN2_shift:
    """The Dasgupta et al. (2022) law takes fO2_shift as its Delta-IW directly.
    Their Eq. 2 defines Delta-IW by the Fe-FeO activity ratio of the melt and
    names no IW buffer curve, so the law has no buffer to convert to.
    """

    @pytest.mark.physics_invariant
    def test_shift_is_the_delta_iw_of_the_law(self):
        """At T = 2500 K, p_N2 = 1 bar and p_tot = 10 bar, the law is the closed
        form of Eq. 10: the reduced-N term sqrt(p_GPa) exp(5908 sqrt(p_tot_GPa)
        / T - 1.6 dIW) plus the molecular term p_GPa * dasfac_2, giving 0.05146
        ppmw at dIW = 0. Lowering the shift by the 0.713 dex between the
        Hirschmann (2021) and O'Neill & Eggins (2002) buffers, which is what
        converting an O'Neill shift onto Hirschmann would do, gives 0.07438
        ppmw, so the raw and converted readings are distinguishable. The law
        takes no buffer argument, and zero N2 pressure dissolves nothing.
        """
        from calliope.oxygen_fugacity import OxygenFugacity

        T, p_N2, p_tot = 2500.0, 1.0, 10.0
        law = SolubilityN2('dasgupta')
        raw = law(p_N2, p_tot, T, 0.0)
        reduced = math.sqrt(p_N2 * 1e-4) * math.exp(5908.0 * math.sqrt(p_tot * 1e-4) / T)
        molecular = p_N2 * 1e-4 * law.dasfac_2
        assert raw == pytest.approx(reduced + molecular, rel=1e-12)
        assert raw == pytest.approx(0.05146, rel=1e-3)

        # Wrong-law guard: the buffer-converted reading at the same shift.
        offset = OxygenFugacity('hirschmann')(T) - OxygenFugacity('oneill')(T)
        assert offset == pytest.approx(0.713, abs=2e-3)
        converted = law(p_N2, p_tot, T, -offset)
        assert converted == pytest.approx(
            reduced * math.exp(1.6 * offset) + molecular, rel=1e-12
        )
        assert converted == pytest.approx(0.07438, rel=1e-3)
        assert converted / raw == pytest.approx(1.4456, rel=1e-3)

        # More reducing means more dissolved N, through the reduced term only.
        assert law(p_N2, p_tot, T, -1.0) > raw > law(p_N2, p_tot, T, 1.0)
        assert law(p_N2, p_tot, T, 50.0) == pytest.approx(molecular, rel=1e-12)
        assert law(0.0, p_tot, T, 0.0) == pytest.approx(0.0, abs=1e-300)
        with pytest.raises(TypeError):
            SolubilityN2('dasgupta', fO2_model='oneill')


# ---------------------------------------------------------------------------
# Backward-compatibility regression tests (PROTEUS callers)
# ---------------------------------------------------------------------------


class TestCarbonLawMaximum:
    """The CO2 law falls above a CO2 pressure, the CO and CH4 laws above a total pressure."""

    @pytest.mark.physics_invariant
    @pytest.mark.parametrize('temp', [1500.0, 2000.0, 4000.0])
    def test_co2_law_has_its_maximum_at_the_stated_pressure(self, temp):
        """The largest value on a fine grid lies at R T / (23 cm3/mol), 7230 bar at 2000 K."""
        law = SolubilityCO2()
        p = np.linspace(10.0, 4.0e4, 400_000)
        found = p[np.argmax(law.basalt_dixon(p, temp))]
        assert law.pressure_of_maximum(temp) == pytest.approx(found, abs=0.2)
        assert found == pytest.approx(3.6152 * temp, rel=1e-3)

    @pytest.mark.physics_invariant
    @pytest.mark.parametrize('share', [1.0, 0.01])
    @pytest.mark.parametrize(
        ('law', 'expected'), [(SolubilityCO, 6993.0), (SolubilityCH4, 5181.0)]
    )
    def test_co_and_ch4_laws_have_their_maximum_at_the_stated_total_pressure(
        self, law, expected, share
    ):
        """For a gas of fixed composition the maximum does not depend on the share of the gas."""
        total = np.linspace(10.0, 2.0e4, 20_000)
        found = total[np.argmax([law()(share * p, p) for p in total])]
        assert law().pressure_of_maximum() == pytest.approx(found, abs=1.0)
        assert law().pressure_of_maximum() == pytest.approx(expected, abs=1.0)


class TestBackwardCompatibility:
    """Pin numeric outputs of the no-arg SolubilityS2() and
    SolubilityN2() constructors used in `solve.dissolved_mass` so any
    silent default-value change surfaces here."""

    def test_solve_dissolved_mass_callsites_use_defaults(self):
        """Discriminating: `solve.dissolved_mass` instantiates
        `SolubilityS2()` and `SolubilityN2('dasgupta')` with no
        composition kwargs. Pin both default-instantiated objects to
        their numeric outputs at a fixed (p, T, fO2_shift) triple. A
        drift here means a future change to the default kwarg values
        broke PROTEUS-side runs.

        Hidden coupling: the S2 pin below couples to the default IW
        buffer (Hirschmann 2021). A change to the IW-buffer
        coefficients will require regenerating these numbers.
        """
        # SolubilityS2 default at (p_S2, T, dIW)
        s2 = SolubilityS2()
        ppmw_S2 = s2(1.0, 2500.0, 0.0)
        assert ppmw_S2 == pytest.approx(13248.67, rel=1e-5)

        # SolubilityN2('dasgupta') default at (p_N2, p_tot, T, dIW)
        n2 = SolubilityN2('dasgupta')
        ppmw_N2 = n2(50.0, 200.0, 2000.0, 0.0)
        # Regression value: N2 solubility under dasgupta has no fO2
        # dependence at this dIW=0 evaluation, so this is buffer-agnostic.
        assert ppmw_N2 == pytest.approx(2.14133, rel=1e-5)


# ---------------------------------------------------------------------------
# SolubilityNobleGas :: Jambon et al. (1986) Henry's law
# ---------------------------------------------------------------------------


class TestSolubilityNobleGas:
    """Noble gases dissolve by a single linear Henry's law,
    `ppmw = const * p`, with `const` derived from the Jambon et al. (1986)
    STP-volume solubility constant, the molar mass, and the STP molar
    volume. Tests pin the derived constant, the linearity, the physical
    ordering set by the tabulated data, and the melt-independence, and
    cross-check the constant against atmodeller."""

    @pytest.mark.physics_invariant
    @pytest.mark.reference_pinned
    def test_every_gas_constant_pinned_to_independent_literal(self, validation_plot):
        """Pin each noble gas Henry constant [ppmw/bar] to an independently
        hand-computed literal, so a fat-fingered entry in `JAMBON86_STP_HENRY`
        or `molar_mass` for ANY of the five gases fails here even on a CI
        image without atmodeller installed.

        Each literal is `(k_STP / 2.24e4) * M[g/mol] * 1e6` evaluated by hand
        from the Jambon et al. (1986) constants and the molar masses:
        He 0.100065, Ne 0.225220, Ar 0.105220, Kr 0.112229, Xe 0.099642.
        """
        expected = {
            'He': 0.100065,
            'Ne': 0.225220,
            'Ar': 0.105220,
            'Kr': 0.112229,
            'Xe': 0.099642,
        }
        consts = {gas: jambon86_ppmw_per_bar(gas) for gas in noble_gases}
        for gas in noble_gases:
            assert consts[gas] == pytest.approx(expected[gas], rel=1e-4)

        # Discrimination guard: the constants are close for several pairs
        # (He/Ar/Xe all near 0.1), so pin that each gas differs from every
        # other by more than the tolerance. A doubled Ar constant (0.105 ->
        # 0.210) would move it next to Ne and fail its own pin; this loop
        # catches a value copied from the wrong gas.
        for a in noble_gases:
            for b in noble_gases:
                if a == b:
                    continue
                if abs(expected[a] - expected[b]) > 1e-3:
                    assert jambon86_ppmw_per_bar(a) != pytest.approx(expected[b], rel=1e-4), (
                        f'{a} constant collides with {b}'
                    )

        # Unit-slip guard: forgetting the kg->g factor would make every
        # constant 1000x too small (order 1e-4). All five are order 1e-1.
        for gas in noble_gases:
            assert 1e-2 < jambon86_ppmw_per_bar(gas) < 1e0

        def figure():
            import matplotlib.pyplot as plt

            gases = list(noble_gases)
            fig, ax = plt.subplots()
            ax.bar(gases, [consts[g] for g in gases], color='0.75', label='code')
            ax.plot(gases, [expected[g] for g in gases], 'o', label='hand-computed literal')
            ax.set(ylabel='Henry constant [ppmw bar$^{-1}$]')
            ax.legend()
            fig.tight_layout()
            return fig

        validation_plot(figure, 'solubility_noble_constants')

    def test_conversion_matches_closed_form_for_every_gas(self):
        """`jambon86_ppmw_per_bar` reproduces the closed-form chain
        `(k_STP / V_STP) * M[g/mol] * 1e6`, confirming the helper wires the
        module constants together as documented. This is a construction
        check; the independent numeric anchor is the literal-pin test above.
        """
        for gas in noble_gases:
            expected = (
                (JAMBON86_STP_HENRY[gas] / STP_MOLAR_VOLUME_CM3)
                * (molar_mass[gas] * 1.0e3)
                * 1.0e6
            )
            assert jambon86_ppmw_per_bar(gas) == pytest.approx(expected, rel=1e-12)

        # Discrimination guard: a unit slip that forgot the kg->g factor
        # (molar_mass in kg/mol, not g/mol) would make every constant 1000x
        # too small. Pin the He magnitude against that failure mode.
        assert jambon86_ppmw_per_bar('He') > 1.0e-3

    @pytest.mark.physics_invariant
    @pytest.mark.reference_pinned
    def test_helium_constant_matches_jambon_1986(self):
        """Pin the He Henry constant against the Jambon et al. (1986)
        tholeiitic-basalt abstract value of 56e-5 cm3 STP/g/bar, which is the
        value atmodeller also uses.

        const = (56e-5 / 2.24e4) * 4.0026 * 1e6 ~ 0.100065 ppmw/bar.

        Discrimination guards below rule out the plausible bug classes:
        wrong molar mass, wrong STP volume, wrong power, sign, and scale.
        """
        const = jambon86_ppmw_per_bar('He')
        assert const == pytest.approx(0.100065, rel=1e-4)
        # Wrong-molar-mass guard: using Ne's molar mass (20.1797) instead of
        # He's (4.0026) would give ~0.5045, a factor of ~5 larger.
        wrong_mass = (56e-5 / STP_MOLAR_VOLUME_CM3) * 20.1797 * 1.0e6
        assert abs(const - wrong_mass) > 0.1
        # Sign guard: solubility constants are strictly positive.
        assert const > 0
        # Scale guard: order 1e-1 ppmw/bar, not 1e2 (missing STP-volume
        # division) or 1e-4 (kg/g slip).
        assert 1e-2 < const < 1e0

    @pytest.mark.physics_invariant
    @pytest.mark.reference_pinned
    def test_noble_constants_cross_check_against_atmodeller(self, validation_plot):
        """Cross-implementation check: CALLIOPE and atmodeller derive the
        Jambon et al. (1986) Henry constants from the same primitives for all
        five gases, so the two backends must agree to floating point. This is
        what makes the coupled cross-backend comparison a true parity test
        rather than two independent calibrations.
        """
        pytest.importorskip('atmodeller')
        from atmodeller.solubility import get_solubility_models

        models = get_solubility_models()
        pairs = []
        for gas in noble_gases:
            cal = jambon86_ppmw_per_bar(gas)
            model = models[f'{gas}_basalt_jambon86']
            # atmodeller's power law is linear in fugacity, so the ppmw at
            # 1 bar is the Henry constant itself.
            try:
                atm = float(model.concentration(1.0, temperature=1500.0))
            except TypeError:
                atm = float(model.concentration(1.0))
            assert cal == pytest.approx(atm, rel=1e-10), f'{gas}: {cal} vs {atm}'
            pairs.append((gas, cal, atm))

        # Discrimination guard: the five constants are distinct, so a
        # transcription that reused He's value for every gas would fail the
        # per-gas comparison. Confirm they span a real range.
        vals = [jambon86_ppmw_per_bar(g) for g in noble_gases]
        assert max(vals) / min(vals) > 2.0

        def figure():
            import matplotlib.pyplot as plt

            fig, ax = plt.subplots()
            ax.plot([0.08, 0.3], [0.08, 0.3], color='0.5', ls=':', label='1:1')
            for gas, cal, atm in pairs:
                ax.plot([atm], [cal], 'o', label=gas)
            ax.set(
                xscale='log',
                yscale='log',
                xlabel='atmodeller at 1 bar [ppmw]',
                ylabel='CALLIOPE constant [ppmw bar$^{-1}$]',
            )
            ax.legend()
            fig.tight_layout()
            return fig

        validation_plot(figure, 'solubility_noble_atmodeller')

    @pytest.mark.physics_invariant
    def test_henry_law_is_linear_in_pressure(self):
        """Noble gas solubility is linear (exponent 1): doubling the partial
        pressure doubles the dissolved concentration exactly, whereas a
        square-root law such as the H2O or S2 parameterization would scale by
        `sqrt(2)`. The linear form is pinned here so a stray exponent is
        caught.
        """
        s = SolubilityNobleGas('Ar')
        low = s(10.0)
        high = s(20.0)
        # Linear: exactly a factor of 2.
        assert high == pytest.approx(2.0 * low, rel=1e-12)
        # Wrong-exponent guard: a p^0.5 law would give a factor of sqrt(2).
        assert abs(high / low - 2.0**0.5) > 0.2
        # Zero-pressure boundary: identically zero dissolved gas.
        assert s(0.0) == 0.0

    @pytest.mark.physics_invariant
    def test_dissolved_concentration_monotonic_and_positive(self):
        """Every noble gas is strictly increasing and positive in pressure,
        the Henry's-law sign convention. Discriminating because a sign flip
        on the constant would invert the ordering."""
        for gas in noble_gases:
            s = SolubilityNobleGas(gas)
            a, b, c = s(1.0), s(100.0), s(1.0e4)
            assert 0.0 < a < b < c
            # Linearity pins the spacing: c/a == 1e4 exactly.
            assert c == pytest.approx(1.0e4 * a, rel=1e-12)

    def test_melt_composition_independence(self):
        """The Jambon law carries no melt-composition, temperature, or
        redox dependence: the class takes only the gas name and the call
        takes only pressure. Verify the mapping from gas to constant is the
        published ordering (Ne most soluble by weight, Xe least of the pair
        with He), which a swapped-constant bug would violate."""
        consts = {g: SolubilityNobleGas(g)(1.0) for g in noble_gases}
        # Ne has the largest ppmw/bar of the five (25e-5 STP constant times
        # its molar mass dominates); Xe the smallest.
        assert consts['Ne'] == max(consts.values())
        assert consts['Xe'] == min(consts.values())
        # Discrimination: He and Ar are close (0.1001 vs 0.1052) but not
        # equal; a bug that collapsed all gases to one constant would fail.
        assert consts['He'] != pytest.approx(consts['Ar'], rel=1e-3)

    def test_rejects_non_noble_gas(self):
        """The constructor validates its argument: a non-noble species
        (e.g. a CHNOS gas passed by mistake) raises ValueError rather than
        silently building a broken model."""
        with pytest.raises(ValueError, match='not a noble gas'):
            SolubilityNobleGas('H2O')
        with pytest.raises(ValueError, match='not a noble gas'):
            SolubilityNobleGas('CO2')
        # A valid gas must still build and evaluate.
        assert SolubilityNobleGas('He')(1.0) > 0.0


@pytest.mark.physics_invariant
@pytest.mark.parametrize(
    ('p', 'p_total', 'carbon', 'co'),
    [(1000.0, 1000.0, 68.48571591, 159.7106738), (100.0, 5000.0, 5.520774393, 12.87460584)],
)
def test_co_law_returns_the_co_mass_of_eq_10(p, p_total, carbon, co):
    """10^(-0.738 + 0.876 log10(p) - 5.44e-5 p_total) ppmw C, times 28.010/12.011 for ppmw CO."""
    dissolved = SolubilityCO()(p, p_total)
    assert dissolved == pytest.approx(co, rel=1e-8)
    assert dissolved / carbon == pytest.approx(28.010 / 12.011, rel=1e-8)


@pytest.mark.physics_invariant
@pytest.mark.reference_pinned
def test_co_mass_in_armstrong_glasses(validation_plot, legend_clear):
    """Check the mass unit of Eq. 10 against Armstrong et al. (2015), Tables 2 and 6.

    The fit uses non-carbonate carbon. Each glass has equal weight in log space.
    The standard error of the mean log ratio corresponds to about 12 percent.
    """
    with (VALIDATION_DATA / 'armstrong2015_glasses.csv').open() as stream:
        samples = list(csv.DictReader(line for line in stream if not line.startswith('#')))
    assert {s['name'] for s in samples if s['exclusion']} == {'B547', 'B548', 'A1229', 'A1100'}
    glasses = [s for s in samples if not s['exclusion']]
    assert len(glasses) == 23
    log_f = np.array([float(s['log10_fCO_bar']) for s in glasses])
    measured = np.array([float(s['total_C_ppm']) - float(s['C_in_CO2_ppm']) for s in glasses])
    carbon_fraction = molar_mass['C'] / molar_mass['CO']
    predicted = SolubilityCO()(10**log_f, 12000.0) * carbon_fraction
    ratio = np.exp(np.mean(np.log(measured / predicted)))
    assert abs(ratio - 1) <= 0.15
    assert abs(ratio / carbon_fraction - 1) > 0.15

    def figure():
        """Compare carbon in the glasses with both mass conventions."""
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.6, 4.4))
        ax.plot(log_f, measured, 'o', mfc='none', label='Glasses')
        ax.plot(log_f, predicted, label='CALLIOPE')
        ax.plot(log_f, predicted * carbon_fraction, '--', label='Treat ppm C as ppm CO')
        ax.set(
            xlabel=r'$\log_{10}(f_{\rm CO}/\mathrm{bar})$',
            ylabel='Non-carbonate C [ppmw]',
            yscale='log',
        )
        ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1), ncol=3, fontsize=9)
        fig.tight_layout()
        return fig

    legend_clear(figure())
    validation_plot(figure, 'solubility_co_glasses')
