# Validation: `src/calliope/solubility.py`

## What this page checks

This page checks the solubility laws of CALLIOPE.
A solubility law gives the mass fraction of a gas that dissolves in the silicate melt, in ppmw (parts per million by weight), as a function of the partial pressure of that gas \[bar\] and, for some gases, of the temperature and the oxygen fugacity.
The oxygen fugacity $f\mathrm{O_2}$ \[bar\] measures how oxidising the melt is; CALLIOPE gives it as a shift $\Delta\mathrm{IW}$, in log10 units, from the iron-wüstite (IW) buffer (see the [oxygen fugacity page](oxygen_fugacity.md)).
Validation means that a test runs the code on a case where another source gives the right answer, and checks the result within a stated tolerance.
If a law is wrong, the melt holds the wrong amount of a volatile, so the atmosphere above it gets too much or too little of it.
Each case below says why the check exists, what it tests, how we know the right answer and why it matters, and a box "Test details" ends it.

**Terms used on this page.**

- **Regression check**: a test that compares the code with a stored value, a result the code gave before. It fails when the result changes, but it does not show that the result is right.
- **Cross-code check**: a test that compares CALLIOPE with a second, independent code.
- **atmodeller**: an outgassing code that PROTEUS can use in place of CALLIOPE.

## Carbon in mafic glasses

**Why this check exists.** The published fit gives the mass of carbon, but CALLIOPE needs the mass of CO, including the oxygen in each molecule. Without the conversion, the melt holds only 43 % of the CO.

**What it tests.** We compare the [CO law](../Explanations/solubility.md#co-law) with 23 glasses made at 12 kbar and 1673 K. The measured value is the total carbon minus the carbon in CO$_2$. We convert the CO mass from CALLIOPE to carbon mass and divide the measured value by it. The geometric mean of this ratio over all glasses must be 1 to within 15 %.

**How we know the right answer.** Armstrong et al. (2015)[^cite-armstrong2015] give the CO fugacities in Table 2 and the carbon concentrations in Table 6. These glasses contribute to the fit of Eq. 10. They test the unit of the fit and give no independent measure of its accuracy. We use the tabulated fugacities, including the 5 above the total pressure. Fugacity can exceed pressure in a non-ideal gas.

**Why it matters.** If the code reads ppmw C as ppmw CO, the melt holds too little carbon at a given fugacity. More carbon can then enter the atmosphere.

![Carbon in the glasses and the two predictions against log CO fugacity](../assets/validation/solubility_co_glasses.svg#only-light){ width="80%" }
![Carbon in the glasses and the two predictions against log CO fugacity](../assets/validation/solubility_co_glasses_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The x-axis is $\log_{10}$ of the CO fugacity in bar. The y-axis is the carbon that is not in CO$_2$, in ppmw, on a log scale. Circles are the measured glasses. The solid line is the carbon in the dissolved CO of CALLIOPE. The dashed line is the wrong result without the conversion. Single glasses scatter around the solid line by up to a factor of 3.6, so the test uses their geometric mean. The mean of measured over predicted carbon is 1.03 for the solid line, a pass, and 2.39 for the dashed line, a failure.

??? info "Test details"
    - Reference: Armstrong et al. (2015)[^cite-armstrong2015], Tables 2 and 6, Fig. 7 and Eq. 10. The file `tests/validation/data/armstrong2015_glasses.csv` lists all 27 runs. B547 lacks a CO$_2$ measurement, B548 and A1229 lack total carbon, and A1100 was too thin for CO$_2$ detection (Table 6, note b).
    - Tolerance: the geometric mean must lie between 0.85 and 1.15. The standard error of the mean log ratio corresponds to about 12% in the ratio.
    - Test id: `tests/test_solubility.py::test_co_mass_in_armstrong_glasses`
    - Command: `pytest tests/test_solubility.py -k armstrong --validation-plots`

## Water in peridotite melt

**Why this check exists.** `SolubilityH2O()` with no argument uses the peridotite law, the default of the package. Its constant depends on an infrared absorption coefficient. This number turns the light that a glass absorbs into its water content. With the coefficient of the wrong type of glass, the dissolved water is wrong by the same factor at every pressure.

**What it tests.** The law is $\mathrm{ppmw} = c\,p^{0.5}$, with $p$ the partial pressure of water \[bar\] and $c$ = 663 ppmw bar$^{-0.5}$. We fit $c$ to 11 glass beads (drops of melt, cooled fast to glass). They were molten at about 2173 K and 1 bar in a gas with water. The test requires:

- the $c$ of the code agrees with the fit to 2 standard errors (the uncertainty of the fitted value);
- the law gives the water of each bead to 1.5 $\sigma$ (1 $\sigma$ is the standard deviation of the measurement);
- 524, the value for the coefficient of basalt glass, misses the fit by more than 5 standard errors.

**How we know the right answer.**

1. Sossi et al. (2023)[^cite-sossi2023] give the absorbance of each bead (how strongly it absorbs the infrared light) in Table 1.
2. We convert it to water with their Eq. 1 and 49.8 L mol$^{-1}$ cm$^{-1}$. Bondar et al. (2026)[^cite-bondar2026] measured this coefficient on peridotite glass (Sect. 3.3).
3. We subtract the water of the blank bead Per-5, from a gas with almost no water, as the paper does.
4. Some water comes from the H$_2$ of the gas. We subtract it with the H$_2$ term of their Eq. 11.

Steps 1 to 3 with 63 L mol$^{-1}$ cm$^{-1}$ give the water contents printed in Table 1 to 0.06 ppmw.

**Why it matters.** The solubility of water decides how much water stays in the magma ocean and how much goes into the atmosphere.

![Water in the glass beads against the square root of the water fugacity, with the law for 663 and for 524 ppmw at 1 bar](../assets/validation/solubility_h2o_beads.svg#only-light){ width="80%" }
![Water in the glass beads against the square root of the water fugacity, with the law for 663 and for 524 ppmw at 1 bar](../assets/validation/solubility_h2o_beads_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The x-axis is the square root of the water fugacity (the effective pressure of the gas, in bar), so the law is a straight line through 0. The y-axis is the water in the melt \[ppmw\] after both subtractions. Circles are the beads with an error of 1 $\sigma$. The solid line is the law of CALLIOPE and the dashed line is the law with 524. A pass means that every circle lies within 1.5 $\sigma$ of the solid line. All circles lie above the dashed line, by 0.96 to 2.9 $\sigma$. The fit gives 666 $\pm$ 12 ppmw bar$^{-0.5}$.

**Known limits.**

- This is no independent test of the law. Sossi et al. fitted both terms of Eq. 11 to the same beads. The check shows that the conversion to the new coefficient and the units are right.
- With the blank subtracted, the 11 beads hold 7 to 133 ppmw of water (0.0007 to 0.013 %). The glasses that gave the new coefficient hold 1.8 to 4.7 %. We assume the same coefficient at a low water content, and no measurement tests this.
- Sossi et al. and Bondar et al. drew the baseline (the line under the absorption peak) in different ways. This changes the height of the peak and so the coefficient that belongs to it.
- The error of the new coefficient, 5 %, moves the constant between 630 and 699. It moves the beads and the law together, so this plot does not show it.
- The fit holds the blank and the H$_2$ term fixed. The 2 other beads from a dry gas, Per-1 and Per-2, hold 3.6 and 6.5 ppmw more than the blank. A change of the blank by 1 $\sigma$ (2.9 ppmw) moves the constant by 27, and a fit of both terms of Eq. 11 gives 666 $\pm$ 19. The beads therefore cannot separate 663 from the 647 of an earlier coefficient.
- The $\sigma$ of a bead is that of Table 1 times 63 / 49.8. It includes the error of the coefficient of basalt glass. The limit of 1.5 $\sigma$ is empirical: it lies between the largest miss of this law (1.1 $\sigma$) and that of the law with 524 (2.9 $\sigma$). Without the error of the basalt coefficient the largest miss of this law is 1.8 $\sigma$.
- The data cover fugacities up to 0.027 bar. CALLIOPE uses the law up to thousands of bar.
- CALLIOPE leaves out the water that H$_2$ makes in the melt. In a gas with much H$_2$, the melt holds more water than the law gives.

??? info "Test details"
    - Reference: Sossi et al. (2023)[^cite-sossi2023], Table 1 and Eqs. 1, 2 and 11; Bondar et al. (2026)[^cite-bondar2026], Sect. 3.3. The file `tests/validation/data/sossi2023_beads.csv` lists all 14 beads. The fit leaves out the 3 beads from a gas without water or with only a trace (Per-1, Per-2 and the blank Per-5).
    - Tolerance: 2 standard errors of the fit (24 ppmw bar$^{-0.5}$) for the constant, and 1.5 $\sigma$ for each bead. The law with 524 misses the fit by more than 5 standard errors, lies below every bead, and misses at least 1 bead by more than 2.5 $\sigma$. The water contents of Table 1 agree to 0.06 ppmw.
    - Test id: `tests/test_solubility.py::TestSolubilityH2O::test_peridotite_default_lies_on_the_glass_beads`
    - Command: `pytest tests/test_solubility.py -k glass_beads --validation-plots`
    - The exponent 0.5 also has a test at 0.01, 1 and 100 bar: `tests/test_solubility.py::TestSolubilityH2O::test_peridotite_default_is_a_square_root_law_of_663_ppmw`.

## Sulfur at 2500 K

**Why this check exists.** The S$_2$ law depends on the temperature, the FeO content of the melt and the oxygen fugacity, which comes from the IW buffer. A wrong coefficient, an FeO content in the wrong unit, or a buffer other than the default changes the dissolved sulfur.

**What it tests.** `SolubilityS2()` with its defaults, at $p_\mathrm{S_2}$ = 1 bar, $T$ = 2500 K and $\Delta\mathrm{IW}$ = 0, must give 13248.67 ppmw to a relative 1e-5. The default FeO content is $x_\mathrm{FeO}$ = 10 wt%, and the default buffer is that of Hirschmann (2021)[^cite-hirschmann2021]. The test also requires that the result differs by more than 100 ppmw from the value with the Fischer et al. (2011)[^cite-fischer2011] buffer (23270.34 ppmw), and that it lies between 1e3 and 1e5 ppmw.

**How we know the right answer.** The value 13248.67 is the output of the code, so this case is a regression check. The value agrees with a hand evaluation of the law. Gaillard et al. (2022)[^cite-gaillard2022] give the closed form $\ln X_\mathrm{S} = 13.8426 - 26476/T + 0.124\,x_\mathrm{FeO} + 0.5 \ln(p_\mathrm{S_2}/f\mathrm{O_2})$, where $X_\mathrm{S}$ is the sulfur content of the melt in ppmw. With the Hirschmann buffer at 2500 K and 1 bar, $\log_{10} f\mathrm{O_2}$ = -4.34247, and the closed form gives 13249 ppmw.

**Why it matters.** The dissolved sulfur sets how much S$_2$, SO$_2$ and H$_2$S the atmosphere can hold. The value also depends on the default IW buffer: a change of the default or of its coefficients changes this number, and the test then fails here.

![Dissolved sulfur against temperature with the Hirschmann and the Fischer buffer, with the pinned value at 2500 K](../assets/validation/solubility_s2_2500k.svg#only-light){ width="80%" }
![Dissolved sulfur against temperature with the Hirschmann and the Fischer buffer, with the pinned value at 2500 K](../assets/validation/solubility_s2_2500k_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The lines are the code law with the Hirschmann buffer (solid) and with the Fischer buffer (dashed) and give context. The test asserts the marks at 2500 K: the code value (circle), the pinned value 13248.67 ppmw (square) and the Fischer value 23270.34 ppmw (cross). A pass means that the circle agrees with the square to a relative 1e-5, too small to see, and the cross lies more than 100 ppmw away.

**Known limit.** As a regression check, the case fails when a coefficient, the FeO unit or the buffer changes. It does not test the published law itself.

??? info "Test details"
    - Reference: Gaillard et al. (2022)[^cite-gaillard2022], S2 solubility law with `x_FeO = 10 wt%` Earth-mantle default; Hirschmann (2021)[^cite-hirschmann2021] IW buffer.
    - Tolerance: relative 1e-5; more than 100 ppmw from the Fischer-buffer value.
    - Test id: `tests/test_solubility.py::TestSolubilityS2_xFeO::test_default_call_matches_gaillard_2022_earth_mantle_value`
    - Command: `pytest tests/test_solubility.py -k gaillard_2022_earth_mantle`
    - Companion tests in `TestSolubilityS2_xFeO` check the closed-form scaling with $x_\mathrm{FeO}$ at 5, 10, 15 and 20 wt%, so the coefficient 0.124 is checked on its own.

??? note "Worked numbers"
    At T = 2500 K, p_S2 = 1 bar, x_FeO = 10 wt%, fO2 from the default Hirschmann (2021) IW buffer at 1 bar:

    ```
    log10(fO2) = -4.34247 (Hirschmann at T=2500 K, P=1 bar, dIW=0)
    fO2 = 10^-4.34247 = 4.545e-5 bar
    ln(p_S2/fO2) = ln(1 / 4.545e-5) = 9.9989
    ln(X) = 13.8426 - 10.5904 + 1.24 + 0.5 * 9.9989
          = 3.2522 + 1.24 + 4.9995
          = 9.4917
    ppmw = exp(9.4917) ~ 13249
    ```

    The test value 13248.67 matches this closed form. The Fischer et al. (2011) buffer (log10(fO2) = -4.8317 at 2500 K) gives 23270.34, 76 % higher.

## Noble gas Henry constants

**Why this check exists.** A noble gas follows Henry's law: its dissolved amount is proportional to its partial pressure, and the factor is the Henry constant. CALLIOPE turns the Henry constants of Jambon et al. (1986)[^cite-jambon1986], given as a volume of gas at standard temperature and pressure (STP) per gram of melt, into ppmw per bar. A mistyped constant, a wrong molar mass, a constant copied from another gas, or a missing kg-to-g factor gives a wrong solubility for that gas.

**What it tests.** For each of He, Ne, Ar, Kr and Xe, `jambon86_ppmw_per_bar` must equal a literal value to a relative 1e-4: He 0.100065, Ne 0.225220, Ar 0.105220, Kr 0.112229 and Xe 0.099642 ppmw bar$^{-1}$. No gas may match the value of another gas, where the two literals differ by more than 0.001. Every constant must lie between 0.01 and 1, which catches a missing kg-to-g factor (1000 times too small).

**How we know the right answer.** Each literal is $(k_\mathrm{STP}/V_\mathrm{STP})\,M \times 10^6$, computed by hand from the constants of Jambon et al. (1986) and the molar masses. Here $k_\mathrm{STP}$ \[cm$^3$ STP g$^{-1}$ bar$^{-1}$\] is the published constant (for He the value 56e-5 of the abstract, which atmodeller also uses; Table 5 of the paper gives 56.5e-5), $V_\mathrm{STP}$ = 2.24e4 cm$^3$ mol$^{-1}$ is the molar volume of an ideal gas at STP, and $M$ \[g mol$^{-1}$\] is the molar mass. The test does not need atmodeller, so it runs on every CI image.

**Why it matters.** The dissolved fraction of each noble gas decides how much of it reaches the atmosphere.

![Henry constants of the 5 noble gases from the code, with the hand-computed literals](../assets/validation/solubility_noble_constants.svg#only-light){ width="80%" }
![Henry constants of the 5 noble gases from the code, with the hand-computed literals](../assets/validation/solubility_noble_constants_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each grey column is the constant of the code for one gas, and each mark is the literal that the test asserts. A pass means that every mark sits at the top of its column, to a relative 1e-4.

??? info "Test details"
    - Reference: Jambon et al. (1986)[^cite-jambon1986], noble gas Henry constants in tholeiitic basalt; code in `jambon86_ppmw_per_bar` and `SolubilityNobleGas`.
    - Tolerance: relative 1e-4 per gas; no match with another gas; $0.01 < \mathrm{constant} < 1$ ppmw bar$^{-1}$.
    - Test id: `tests/test_solubility.py::TestSolubilityNobleGas::test_every_gas_constant_pinned_to_independent_literal`, `tests/test_solubility.py::TestSolubilityNobleGas::test_helium_constant_matches_jambon_1986`
    - Command: `pytest tests/test_solubility.py -k "every_gas_constant_pinned or helium_constant_matches"`
    - The helium test also requires that the He constant differs by more than 0.1 from the value with the molar mass of Ne (about 0.5045).

## Noble gas constants against atmodeller

**Why this check exists.** CALLIOPE and atmodeller both compute the Jambon et al. (1986) constants. If the two codes differ, a comparison of the two outgassing codes measures a difference in the constants, not in the physics.

**What it tests.** For each noble gas, the CALLIOPE constant must equal the atmodeller concentration at 1 bar, to a relative 1e-10. The largest constant must be more than 2 times the smallest, so a transcription that used one value for every gas fails.

**How we know the right answer.** atmodeller derives its constants from the same primitives, and its law is linear in the fugacity, so its concentration at 1 bar is the constant itself (a cross-code check).

**Why it matters.** The [cross-code comparison](../Explanations/cross_backend_comparison.md) of CALLIOPE and atmodeller relies on the 2 codes using the same constants.

![CALLIOPE Henry constants against the atmodeller concentrations at 1 bar for the 5 noble gases](../assets/validation/solubility_noble_atmodeller.svg#only-light){ width="80%" }
![CALLIOPE Henry constants against the atmodeller concentrations at 1 bar for the 5 noble gases](../assets/validation/solubility_noble_atmodeller_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Both axes are logarithmic. Each mark is one gas: the atmodeller concentration at 1 bar on the x-axis and the CALLIOPE constant on the y-axis. The 2 axes agree in number only because the pressure is 1 bar. The He mark sits under the Xe mark. A pass means that every mark lies on the dotted 1:1 line, to a relative 1e-10.

**Known limit.** The test is skipped when atmodeller is not installed, so it runs only where atmodeller is present. The nightly cross-code job runs 2 other test files, so it does not cover this case.

??? info "Test details"
    - Reference: cross-code check against atmodeller.
    - Tolerance: relative 1e-10 per gas; the largest constant more than 2 times the smallest.
    - Test id: `tests/test_solubility.py::TestSolubilityNobleGas::test_noble_constants_cross_check_against_atmodeller`
    - Command: `pytest tests/test_solubility.py -k noble_constants_cross_check` (skips without atmodeller)

## Related code and pages

- `src/calliope/solubility.py` (`SolubilityH2O`): the H2O laws.
- `src/calliope/solubility.py` (`SolubilityS2`): the S2 law with the `x_FeO` argument.
- `src/calliope/solubility.py` (`SolubilityN2`): the N2 law with the `x_SiO2`, `x_Al2O3` and `x_TiO2` arguments (Dasgupta et al. (2022)[^cite-dasgupta2022]), and Libourel et al. (2003)[^cite-libourel2003] as the law without composition.
- [Solubility](../Explanations/solubility.md): the explanation page, with the range of validity of each law.

## References

[^cite-bondar2026]: D. Bondar, A. C. Withers, D. Di Genova, A. Zandonà, H. Bureau, H. Khodja, A. Kurnosov, H. Fei, T. Katsura, *[Compositional dependence of molar absorptivities for infrared absorption bands of H2O in rhyolitic to peridotitic glasses](https://doi.org/10.1016/j.chemgeo.2026.123668)*, Chemical Geology, 722, 123668, 2026.
[^cite-dasgupta2022]: R. Dasgupta, E. Falksen, A. Pal, C. Sun, *[The fate of nitrogen during parent body partial melting and accretion of the inner Solar System bodies at reducing conditions](https://doi.org/10.1016/j.gca.2022.09.012)*, Geochimica et Cosmochimica Acta, 336, 291-307, 2022. [SciX](https://scixplorer.org/abs/2022GeCoA.336..291D/abstract).
[^cite-fischer2011]: R. A. Fischer, A. J. Campbell, G. A. Shofner, O. T. Lord, P. Dera, V. B. Prakapenka, *[Equation of state and phase diagram of FeO](https://doi.org/10.1016/j.epsl.2011.02.025)*, Earth and Planetary Science Letters, 304, 496-502, 2011. [SciX](https://scixplorer.org/abs/2011E%26PSL.304..496F/abstract).
[^cite-gaillard2022]: F. Gaillard, F. Bernadou, M. Roskosz, M. A. Bouhifd, Y. Marrocchi, G. Iacono-Marziano, M. Moreira, B. Scaillet, G. Rogerie, *[Redox controls during magma ocean degassing](https://doi.org/10.1016/j.epsl.2021.117255)*, Earth and Planetary Science Letters, 577, 117255, 2022. [SciX](https://scixplorer.org/abs/2022E%26PSL.57717255G/abstract).
[^cite-hirschmann2021]: M. M. Hirschmann, *[Iron-wüstite revisited: a revised calibration accounting for variable stoichiometry and the effects of pressure](https://doi.org/10.1016/j.gca.2021.08.039)*, Geochimica et Cosmochimica Acta, 313, 74-84, 2021. [SciX](https://scixplorer.org/abs/2021GeCoA.313...74H/abstract).
[^cite-jambon1986]: A. Jambon, H. Weber, O. Braun, *[Solubility of He, Ne, Ar, Kr and Xe in a basalt melt in the range 1250-1600 °C. Geochemical implications](https://doi.org/10.1016/0016-7037(86)90193-6)*, Geochimica et Cosmochimica Acta, 50, 401-408, 1986. [SciX](https://scixplorer.org/abs/1986GeCoA..50..401J/abstract).
[^cite-libourel2003]: G. Libourel, B. Marty, F. Humbert, *[Nitrogen solubility in basaltic melt. Part I. Effect of oxygen fugacity](https://doi.org/10.1016/S0016-7037(03)00259-X)*, Geochimica et Cosmochimica Acta, 67, 4123-4135, 2003. [SciX](https://scixplorer.org/abs/2003GeCoA..67.4123L/abstract).
[^cite-sossi2023]: P. A. Sossi, P. M. E. Tollan, J. Badro, D. J. Bower, *[Solubility of water in peridotite liquids and the prevalence of steam atmospheres on rocky planets](https://doi.org/10.1016/j.epsl.2022.117894)*, Earth and Planetary Science Letters, 601, 117894, 2023. [SciX](https://scixplorer.org/abs/2023E%26PSL.60117894S/abstract).
[^cite-armstrong2015]: L. S. Armstrong, M. M. Hirschmann, B. D. Stanley, E. G. Falksen, S. D. Jacobsen, *[Speciation and solubility of reduced C-O-H-N volatiles in mafic melt: implications for volcanism, atmospheric evolution, and deep volatile cycles in the terrestrial planets](https://doi.org/10.1016/j.gca.2015.07.007)*, Geochimica et Cosmochimica Acta, 171, 283-302, 2015. [SciX](https://scixplorer.org/abs/2015GeCoA.171..283A/abstract).
