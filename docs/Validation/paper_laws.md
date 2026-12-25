# Validation: solubility under high pressure

## What this page checks

This page checks the solubility laws of CO$_2$, CH$_4$, CO, N$_2$ and S$_2$ with the setting `solubility_laws = 'paper'`. The [explanation](../Explanations/paper_laws.md) derives them.
A solubility law gives the content of a gas in the melt, in ppmw (micrograms per gram of melt).
Validation means that a test runs the code on a case where another source gives the right answer, and checks the result against a stated tolerance. The sources here are glasses from high-pressure experiments: melts that were cooled so fast that the gas stayed inside.
If a law is wrong, the melt holds the wrong mass of a gas, and the atmosphere above it has the wrong pressure.
Each case says why the check exists, what it tests, how we know the right answer and why it matters, and a box "Test details" ends it.

**Terms used on this page.**

- The **fugacity** $f$ is the pressure that an ideal gas would need to push as hard as the real one. In a dense gas it is larger than the partial pressure.
- The **volume term** $\exp(-V(P - 1\ \mathrm{bar})/(RT))$ is the cost of the volume $V$ that a molecule fills in the melt at the total pressure $P$ and the temperature $T$.
- **1 kbar** is 1000 bar or 0.1 GPa.

**What all cases share.** Each case must also **fail** for a wrong rule, such as the partial pressure in place of the fugacity. The tolerance of each case was fixed before its result was known.

## CO$_2$ in basalt up to 15 kbar { #co2 }

**Why this check exists.** At 10 kbar the fugacity of CO$_2$ is more than 5 times its pressure. A law that takes the pressure then dissolves 10 times too little.

**What it tests.** The code computes the CO$_2$ in a melt under pure CO$_2$ at 14 pairs of pressure and temperature, from 100 bar to 15 kbar and 1200 to 1600 °C. It takes the fugacity from the [real gas](../Explanations/real_gas.md) of CALLIOPE.

**How we know the right answer.** Pan et al. (1991)[^cite-pan1991] measured 7 of the values between 1 and 15 kbar. The other 7, up to 5 kbar, are Table 5 of Dixon et al. (1995)[^cite-dixon1995], who also wrote the law. That table is their model, so it tests our use of the law and our fugacity, not the law itself.

**Why it matters.** CO$_2$ is the main gas of a planet that is rich in carbon and oxidised. Its law moves the pressure of 10 of 92 test planets by more than 10 %.

![CO2 content of basaltic melt against pressure: the law at 2 temperatures, 2 wrong rules, the table of Dixon et al. and the glasses of Pan et al.](../assets/validation/paper_laws_co2.svg#only-light){ width="80%" }
![CO2 content of basaltic melt against pressure: the law at 2 temperatures, 2 wrong rules, the table of Dixon et al. and the glasses of Pan et al.](../assets/validation/paper_laws_co2_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Both axes are logarithmic. Squares are the table of Dixon et al. and circles the glasses of Pan et al.; the bars are the tolerance. The solid and the dashed line are the law at 1200 and 1500 °C. The dotted line has no volume term and the dash-dotted line takes the partial pressure. A pass means that the law goes through the bars, and that each wrong rule misses some of them.

**Known limit.** At 15 kbar the law gives 19 to 25 % more than the glasses.

??? info "Test details"
    - Reference: Dixon et al. (1995), Table 5; Pan et al. (1991), pp. 1591-1592. The file `tests/validation/data/co2_basalt.csv` lists all 14 values.
    - Tolerance: 15 % up to 5 kbar, 10 % at 10 kbar, 28 % at 15 kbar. The partial pressure in place of the fugacity, a law without the volume term, and a volume term at 1473 K must each miss at least 1 value.
    - Test id: `tests/test_paper_laws.py::test_co2_law_against_the_tables_and_the_glasses`
    - Command: `pytest tests/test_paper_laws.py -k co2_law --validation-plots`

## CH$_4$ in basalt at 7 to 30 kbar { #ch4 }

**Why this check exists.** The fugacity of CH$_4$ in these experiments is up to 290 times the pressure. The fit of the paper is written for the fugacity.

**What it tests.** The code computes the CH$_4$ of 13 glasses at the fugacities of the paper. The mean ratio of the law to the measurement must be 1 to within 10 %, and the scatter at most a factor of 1.4. The test finds a mean of 1.02 and a scatter of 1.33.

**How we know the right answer.** Ardia et al. (2013)[^cite-ardia2013] made the glasses at 7 to 30 kbar and 1400 to 1450 °C and measured their carbon. Their Table 6 gives the fugacities. The law was fitted to the same glasses, so the test checks units and form, not the law on new data.

**Why it matters.** CH$_4$ is the main carbon gas of a reduced planet under high pressure.

![CH4 measured in 13 glasses against the CH4 of the law, with the fugacity and with the pressure](../assets/validation/paper_laws_ch4.svg#only-light){ width="80%" }
![CH4 measured in 13 glasses against the CH4 of the law, with the fugacity and with the pressure](../assets/validation/paper_laws_ch4_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each mark is 1 glass: the height is the measured CH$_4$, the position to the right the CH$_4$ of the law, both in ppmw on a logarithmic axis. On the dotted line both are equal. Circles take the fugacity, crosses the total pressure. A pass means that the circles scatter around the line and the crosses lie far to its left.

??? info "Test details"
    - Reference: Ardia et al. (2013), Tables 1, 5 and 6 (part B, method 6). `tests/validation/data/ardia2013_glasses.csv` lists the 13 glasses. Run B340 is left out, because Table 6 gives it no fugacity.
    - Tolerance: 10 % on the geometric mean of the ratio, 1.4 on its scatter (1 standard deviation). With the pressure in place of the fugacity the mean must be below 0.2.
    - Test id: `tests/test_paper_laws.py::test_ch4_law_against_the_glasses_of_ardia`
    - Command: `pytest tests/test_paper_laws.py -k ch4_law --validation-plots`

## CO in basalt at 12 kbar { #co }

**Why this check exists.** The law of CO moves more test planets than any other law on this page. With the partial pressure in place of the fugacity it dissolves 9 times too little at 12 kbar.

**What it tests.** The code computes the carbon of 23 glasses at the CO fugacities of the paper. The mean of $\log_{10}$(law/measured) must be 0 to within 0.15, a factor of 1.4. The test finds -0.01.

**How we know the right answer.** Armstrong et al. (2015)[^cite-armstrong2015] made these glasses at 12 kbar and 1673 K, measured their carbon and calculated the fugacities. Their fit uses the same glasses, so the test checks units and form.

**Why it matters.** CO is the main gas of a planet that is rich in carbon and slightly reduced. Its law moves the pressure of 18 of 92 test planets by more than 10 %.

![Carbon measured in 23 glasses against the carbon of the CO law, with the fugacity and with the partial pressure](../assets/validation/paper_laws_co.svg#only-light){ width="80%" }
![Carbon measured in 23 glasses against the carbon of the CO law, with the fugacity and with the partial pressure](../assets/validation/paper_laws_co_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The axes are those of the CH$_4$ plot, for carbon that is not in CO$_2$. Circles take the fugacity, crosses the partial pressure. A pass means that the circles scatter around the dotted line and the crosses lie to its left.

**Known limit.** All glasses have the same pressure and temperature. The test says nothing about the [temperature in the volume term](../Explanations/paper_laws.md#constants).

??? info "Test details"
    - Reference: Armstrong et al. (2015), Tables 2 and 6 and Eq. 10. `tests/validation/data/armstrong2015_glasses.csv` lists all runs; 4 have no usable carbon value.
    - Tolerance: 0.15 on the mean of $\log_{10}$(law/measured). With the partial pressure it must be below -0.5.
    - Test id: `tests/test_paper_laws.py::test_co_law_against_the_glasses_of_armstrong`
    - Command: `pytest tests/test_paper_laws.py -k co_law --validation-plots`

## N$_2$ takes the partial pressure { #n2 }

**Why this check exists.** The other laws of this page take the fugacity. If the code did the same for N$_2$, the melt would hold about 10 times too much nitrogen at 15 to 30 kbar.

**What it tests.** The code computes the nitrogen of 18 glasses that hold bubbles of N$_2$, once with the partial pressure and once with the fugacity. The typical (rms) difference of $\log_{10}$(law/measured) must be at most 0.26 with the partial pressure. The test finds 0.25, a factor of 1.8.

**How we know the right answer.** Dasgupta et al. (2022)[^cite-dasgupta2022] made the glasses at 15 to 30 kbar and give 0.26 as the scatter of their fit. With the fugacity the difference is 1.15, a factor of 14.

**Why it matters.** The law decides how much nitrogen stays in the magma ocean.

![Nitrogen measured in 18 glasses against the nitrogen of the law, with the partial pressure and with the fugacity](../assets/validation/paper_laws_n2.svg#only-light){ width="80%" }
![Nitrogen measured in 18 glasses against the nitrogen of the law, with the partial pressure and with the fugacity](../assets/validation/paper_laws_n2_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The axes are those of the CH$_4$ plot, for nitrogen. Circles take the partial pressure, crosses the fugacity. A pass means that the circles scatter around the dotted line and the crosses lie to its right.

??? info "Test details"
    - Reference: Dasgupta et al. (2022), Tables 2 and 3 and Eq. 10. `tests/validation/data/dasgupta2022_glasses.csv` lists the 18 glasses.
    - Tolerance: 0.26 on the rms of $\log_{10}$(law/measured). With the fugacity it must be above 1.
    - Test id: `tests/test_paper_laws.py::test_n2_law_takes_the_pressure_and_not_the_fugacity`
    - Command: `pytest tests/test_paper_laws.py -k n2_law --validation-plots`

## The same laws at low pressure { #low-pressure }

**Why this check exists.** In a thin gas the fugacity equals the partial pressure and the volume term is 1. The laws must then give the default content. A wrong constant or unit shows here at once, for example ppmw of carbon read as ppmw of CO.

**What it tests.** The code compares each content with that of the default law at 2173 K under the pure gas. They must agree to 0.2 % at 10 bar and to 2 % at 100 bar. CH$_4$ has its own expected difference, because the default law has a volume term at a fixed temperature.

**How we know the right answer.** Both laws come from the same paper and the same constants. The difference of CH$_4$ follows from its fugacity and the 2 volume terms: 0.22 % at 10 bar and 2.04 % at 100 bar.

**Why it matters.** The default laws have their [own checks](solubility.md). This case carries them over to the new setting.

![Difference in percent of each law from the default law between 5 and 150 bar, with the limits at 10 and 100 bar](../assets/validation/paper_laws_low_pressure.svg#only-light){ width="80%" }
![Difference in percent of each law from the default law between 5 and 150 bar, with the limits at 10 and 100 bar](../assets/validation/paper_laws_low_pressure_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each line is 1 gas. The height is the content over that of the default law, minus 1, in percent. The 2 grey bars are the limits. A pass means that the lines of CO$_2$, CO, N$_2$ and S$_2$ go through both bars. The line of CH$_4$ leaves the bar at 100 bar by 0.04 %, as calculated.

??? info "Test details"
    - Reference: the default laws in `calliope.solubility`.
    - Tolerance: 0.2 % at 10 bar and 2 % at 100 bar; for CH$_4$ 0.2 % around the calculated difference at both. CO$_2$ without its volume term must miss 2 %.
    - Test id: `tests/test_paper_laws.py::test_low_pressure_gives_the_laws_of_the_partial_pressure`
    - Command: `pytest tests/test_paper_laws.py -k low_pressure --validation-plots`

## No content falls when the pressure rises { #maximum }

**Why this check exists.** Each carbon formula has a maximum and falls above it. If a content fell, a planet with much carbon could have more than 1 atmosphere for the same budget.

**What it tests.** The code finds the pressure of the maximum from the volume of the gas. The test finds it again with a scan of 1500 pressures at 2173 K. Both must agree to 1 %, and above this pressure the content must stay constant.

**How we know the right answer.** The maximum of a curve is where a scan of the curve is highest. This needs no other source.

**Why it matters.** A solve can then start from any guess and finds the same state. A second test solves a planet with much carbon from 13 starts and compares the pressures.

![Contents of CO2, CO and CH4 over their maximum against pressure, with the falling formula as dotted lines](../assets/validation/paper_laws_maximum.svg#only-light){ width="80%" }
![Contents of CO2, CO and CH4 over their maximum against pressure, with the falling formula as dotted lines](../assets/validation/paper_laws_maximum_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each line is the content of 1 pure gas, divided by its largest value. The dotted lines are the formulas without the hold. A pass means that each line turns flat where its dotted line begins to fall.

??? info "Test details"
    - Reference: a scan of each formula from 10 to 400 kbar.
    - Tolerance: 1 % on the pressure and 1e-5 on the content of the maximum. The formula at 400 kbar must be more than 10 % below it.
    - Test id: `tests/test_paper_laws.py::test_the_law_is_held_at_the_maximum_of_a_scan`; the solve is `tests/test_paper_laws_solve.py::test_a_deep_state_is_one_state_from_every_guess`
    - Command: `pytest tests/test_paper_laws.py -k maximum_of_a_scan --validation-plots`

[^cite-ardia2013]: P. Ardia, M. M. Hirschmann, A. C. Withers, B. D. Stanley, *[Solubility of CH$_4$ in a synthetic basaltic melt, with applications to atmosphere-magma ocean-core partitioning of volatiles and to the evolution of the Martian atmosphere](https://doi.org/10.1016/j.gca.2013.03.028)*, Geochimica et Cosmochimica Acta, 114, 52-71, 2013. [SciX](https://scixplorer.org/abs/2013GeCoA.114...52A/abstract).
[^cite-armstrong2015]: L. S. Armstrong, M. M. Hirschmann, B. D. Stanley, E. G. Falksen, S. D. Jacobsen, *[Speciation and solubility of reduced C-O-H-N volatiles in mafic melt: implications for volcanism, atmospheric evolution, and deep volatile cycles in the terrestrial planets](https://doi.org/10.1016/j.gca.2015.07.007)*, Geochimica et Cosmochimica Acta, 171, 283-302, 2015. [SciX](https://scixplorer.org/abs/2015GeCoA.171..283A/abstract).
[^cite-dasgupta2022]: R. Dasgupta, E. Falksen, A. Pal, C. Sun, *[The fate of nitrogen during parent body partial melting and accretion of the inner Solar System bodies at reducing conditions](https://doi.org/10.1016/j.gca.2022.09.012)*, Geochimica et Cosmochimica Acta, 336, 291-307, 2022. [SciX](https://scixplorer.org/abs/2022GeCoA.336..291D/abstract).
[^cite-dixon1995]: J. E. Dixon, E. M. Stolper, J. R. Holloway, *[An experimental study of water and carbon dioxide solubilities in mid-ocean ridge basaltic liquids. Part I: Calibration and solubility models](https://doi.org/10.1093/oxfordjournals.petrology.a037267)*, Journal of Petrology, 36, 1607-1631, 1995. [SciX](https://scixplorer.org/abs/1995JPet...36.1607D/abstract).
[^cite-pan1991]: V. Pan, J. R. Holloway, R. L. Hervig, *[The pressure and temperature dependence of carbon dioxide solubility in tholeiitic basalt melts](https://doi.org/10.1016/0016-7037(91)90130-W)*, Geochimica et Cosmochimica Acta, 55, 1587-1595, 1991. [SciX](https://scixplorer.org/abs/1991GeCoA..55.1587P/abstract).
