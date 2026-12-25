# Validation: solubility under high pressure

## What this page checks

This page checks the solubility laws of H$_2$O, CO$_2$, CH$_4$, CO, N$_2$ and S$_2$ with `solubility_laws = 'paper'`, which the [explanation](../Explanations/paper_laws.md) derives. A solubility law gives the content of a gas in the melt, in ppmw (micrograms per gram of melt without its gases).
Validation means that a test runs the code on a case with a known answer and checks the result against a stated tolerance. Most answers come from glasses, melts that were cooled so fast that the gas stayed inside. The last 2 cases use the default laws and a scan of each formula.
If a law is wrong, the melt holds the wrong mass of a gas, and the atmosphere above it has the wrong pressure.
Each case says why the check exists, what it tests, how we know the right answer and why it matters, and a box "Test details" ends it.

**Terms used on this page.**

- The **fugacity** $f$ is the pressure that an ideal gas would need to push as hard as the real one. In a dense gas it is larger than the partial pressure; S$_2$ at 1 kbar and 2173 K is an exception.
- The **volume term** $\exp(-V(P - 1\ \mathrm{bar})/(RT))$ is the cost of the volume $V$ that a molecule fills in the melt at the total pressure $P$ and the temperature $T$.
- **1 kbar** is 1000 bar or 0.1 GPa.

**What the cases share.** Each comparison with a measurement must also **fail** for a wrong rule, such as the partial pressure in place of the fugacity.

## H$_2$O in basalt up to 6 kbar { #h2o }

**Why this check exists.** Water dissolves as whole molecules and as OH. The volume term belongs to the molecules alone. A law that puts it on all the water, or that leaves out the molecules, gives too little water in the melt.

**What it tests.** The code computes the water in a basalt melt under pure H$_2$O at 25 pairs of pressure and temperature, from 1 bar to 6 kbar at 1100 and 1200 °C. It takes the constants of basalt from the paper, and the fugacity from the [real gas](../Explanations/real_gas.md) of CALLIOPE.

**How we know the right answer.** Hamilton et al. (1964)[^cite-hamilton1964] measured 6 of the values. The other 19 are Table 5 of Dixon et al. (1995)[^cite-dixon1995], who wrote the law. That table is their model, so it tests our use of the law and our fugacity, not the law itself.

**Why it matters.** Many young planets have a thick atmosphere of steam. This law moves the pressure of 14 of 92 test planets by more than 10 %, by up to -47 %.

![H2O content of basaltic melt against pressure: the law at 1100 C, 2 wrong rules, the table of Dixon et al. and the glasses of Hamilton et al.](../assets/validation/paper_laws_h2o.svg#only-light){ width="80%" }
![H2O content of basaltic melt against pressure: the law at 1100 C, 2 wrong rules, the table of Dixon et al. and the glasses of Hamilton et al.](../assets/validation/paper_laws_h2o_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The pressure in bar runs to the right and the H$_2$O in g per 100 g of dry melt runs up; both axes are logarithmic. Squares are the table of Dixon et al. at 1200 °C, circles the glasses of Hamilton et al. at 1100 °C, and the triangle is the least content of Mitchell et al. (2017)[^cite-mitchell2017] at 1200 °C. All 3 lines are at 1100 °C. The solid line is the law, the dotted line puts the volume term on all the water, and the dash-dotted line is a square root of the pressure. A pass means that the solid line follows the circles; the test takes each point at its own temperature.

**Known limit.** The law is 7 % below the glasses at 4 kbar and 4.5 % below them at 6 kbar. Above that it [can hold too little water](../Explanations/paper_laws.md#limits-of-water): at 10 kbar it gives 0.66 of the least content of Mitchell et al., per gram of dry melt. Per gram of the whole melt this is 14.5 % against 20.6 %. The test holds this known miss.

??? info "Test details"
    - Reference: Dixon et al. (1995), Table 5; Hamilton et al. (1964), Table 3. The file `tests/validation/data/h2o_basalt.csv` lists all 25 values and that of Mitchell et al.
    - Tolerance: 10 % for the glasses, 3 % for the table, plus half of the last printed digit. At 6 kbar the wrong rules must give their known miss: -37 % for the volume term on all the water, -22 % for the square root of the pressure, -21 % for the partial pressure in place of the fugacity and +81 % for no volume term. The ratio to the value of Mitchell et al. must be 0.66 ± 0.01.
    - Test id: `tests/test_paper_laws.py::test_h2o_law_against_the_table_of_dixon_and_the_glasses_of_hamilton`
    - Command: `pytest tests/test_paper_laws.py -k glasses_of_hamilton --validation-plots`

## H$_2$O in mantle rock at 1 bar { #h2o-1bar }

**Why this check exists.** A magma ocean is made of mantle rock (peridotite), which holds about half as much water as basalt. The law of basalt must be changed for it.

**What it tests.** The code computes the water in 8 small beads of molten peridotite at 1 bar and 2124 to 2197 K, with both choices of `solubility_H2O`. The geometric mean of the ratio of law to measurement must be 1 to within 15 %. The test finds 0.89 with `'fit_molecular'` and 0.87 with `'fit_hydroxyl'`.

**How we know the right answer.** Sossi et al. (2023)[^cite-sossi2023] measured the beads. We take those with less than 0.1 bar of H$_2$ per bar of H$_2$O, because the law does not count water that comes from H$_2$.

**Why it matters.** The value at 1 bar sets the water of every planet with a molten mantle. With the constants of basalt the ratio is 1.95, and the test fails.

![H2O measured in 8 peridotite beads against the H2O fugacity, with the law for peridotite and for basalt](../assets/validation/paper_laws_h2o_1bar.svg#only-light){ width="80%" }
![H2O measured in 8 peridotite beads against the H2O fugacity, with the law for peridotite and for basalt](../assets/validation/paper_laws_h2o_1bar_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Both axes are logarithmic. Circles are the beads with their errors. The solid line is the law for peridotite and the dotted line that for basalt. A pass means that the circles scatter around the solid line.

??? info "Test details"
    - Reference: Sossi et al. (2023), Table 1, with the absorption coefficient 6.3 m$^2$/mol. The file is `tests/validation/data/sossi2023_beads.csv`.
    - Tolerance: 15 % on the mean ratio, and 524 ppmw at 1 bar to 1 part in 10$^6$. The constants of basalt must give a ratio above 1.8.
    - Test id: `tests/test_paper_laws.py::test_h2o_over_peridotite_against_the_beads_of_sossi`
    - Command: `pytest tests/test_paper_laws.py -k beads_of_sossi --validation-plots`

## CO$_2$ in basalt up to 15 kbar { #co2 }

**Why this check exists.** At 10 kbar and 1200 °C the fugacity of CO$_2$ is more than 10 times its pressure. A law that takes the pressure then dissolves 10 times too little.

**What it tests.** The code computes the CO$_2$ in a melt under pure CO$_2$ at 14 pairs of pressure and temperature, from 100 bar to 15 kbar and 1200 to 1600 °C. It takes the fugacity from the [real gas](../Explanations/real_gas.md) of CALLIOPE.

**How we know the right answer.** Pan et al. (1991)[^cite-pan1991] measured 7 of the values between 1 and 15 kbar. The other 7, up to 5 kbar, are Table 5 of Dixon et al. (1995)[^cite-dixon1995], who also wrote the law. That table is their model, so it tests our use of the law and our fugacity, not the law itself.

**Why it matters.** CO$_2$ is the main gas of a planet that is rich in carbon and oxidised. Its law moves the pressure of 10 of 92 test planets by more than 10 %.

![CO2 content of basaltic melt against pressure: the law at 2 temperatures, 2 wrong rules, the table of Dixon et al. and the glasses of Pan et al.](../assets/validation/paper_laws_co2.svg#only-light){ width="80%" }
![CO2 content of basaltic melt against pressure: the law at 2 temperatures, 2 wrong rules, the table of Dixon et al. and the glasses of Pan et al.](../assets/validation/paper_laws_co2_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Both axes are logarithmic. Squares are the table of Dixon et al. and circles the glasses of Pan et al.; the bars are the tolerance. The solid and the dashed line are the law at 1200 and 1500 °C. The dotted line has no volume term and the dash-dotted line takes the partial pressure. A pass means that the law goes through the bars, and that each wrong rule misses some of them.

**Known limit.** At 15 kbar the law gives 20 to 26 % more than the glasses.

??? info "Test details"
    - Reference: Dixon et al. (1995), Table 5; Pan et al. (1991), pp. 1591-1592. The file `tests/validation/data/co2_basalt.csv` lists all 14 values. The test counts the CO$_2$ per gram of dry melt, as the law does.
    - Tolerance: 15 % up to 5 kbar, 10 % at 10 kbar, 28 % at 15 kbar. The partial pressure in place of the fugacity, a law without the volume term, and a volume term at 1473 K must each miss at least 1 value.
    - Test id: `tests/test_paper_laws.py::test_co2_law_against_the_tables_and_the_glasses`
    - Command: `pytest tests/test_paper_laws.py -k co2_law --validation-plots`

## CH$_4$ in basalt at 7 to 30 kbar { #ch4 }

**Why this check exists.** The fugacity of CH$_4$ in these experiments is up to 290 times the pressure. The fit of the paper is written for the fugacity.

**What it tests.** The code computes the CH$_4$ of 13 glasses at the fugacities of the paper. The geometric mean of the ratio of law to measurement must be 1 to within 10 %, and the scatter at most a factor of 1.4. The test finds a mean of 1.02 and a scatter of 1.33.

**How we know the right answer.** Ardia et al. (2013)[^cite-ardia2013] made the glasses at 7 to 30 kbar and 1400 to 1450 °C and measured their carbon. Their Table 6 gives the fugacities. The law was fitted to the same glasses, so the test checks units and form, not the law on new data.

**Why it matters.** CH$_4$ is the main carbon gas of a reduced planet under high pressure.

![CH4 measured in 13 glasses against the CH4 of the law, with the fugacity and with the pressure](../assets/validation/paper_laws_ch4.svg#only-light){ width="80%" }
![CH4 measured in 13 glasses against the CH4 of the law, with the fugacity and with the pressure](../assets/validation/paper_laws_ch4_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each mark is 1 glass: the height is the measured CH$_4$, the position to the right the CH$_4$ of the law, both in ppmw on a logarithmic axis. On the dotted line both are equal. Circles take the fugacity, crosses the total pressure. A pass means that the circles scatter around the line and the crosses lie far to its left.

??? info "Test details"
    - Reference: Ardia et al. (2013), Tables 2, 5 and 6 (part B, method 6). `tests/validation/data/ardia2013_glasses.csv` lists the 13 glasses. Run B340 is left out, because method 6 has no solution for it.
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
    - Reference: Dasgupta et al. (2022), Tables 2 and 3 and Eq. 10. `tests/validation/data/dasgupta2022_glasses.csv` lists the 18 glasses. Their contents are per gram of glass with its gases, as in the fit of the paper.
    - Tolerance: 0.26 on the rms of $\log_{10}$(law/measured). With the fugacity it must be above 1.
    - Test id: `tests/test_paper_laws.py::test_n2_law_takes_the_pressure_and_not_the_fugacity`
    - Command: `pytest tests/test_paper_laws.py -k n2_law --validation-plots`

## The volume of S up to 25 kbar { #s2 }

**Why this check exists.** Pressure pushes S out of a melt. How strongly depends on 1 number, the volume of S in the melt, and 2 published values differ by a factor of 1.7.

**What it tests.** The code computes how much the S content falls between 1 bar and the pressure of 17 glasses, 3 to 25 kbar at 1400 °C. The test compares this fall with the measured one. It also fits the volume to the glasses.

**How we know the right answer.** Thomas & Wood (2026)[^cite-thomaswood2026] melted 3 rocks with a gas of known S$_2$ and O$_2$ and measured the S in the glass. The value of each rock at 1 bar comes from the fit of Boulliung & Wood (2023)[^cite-boulliungwood2023], which Thomas & Wood give as Eq. 5. The volume in the code, 10.72 cm$^3$/mol, comes from their own fit (Eq. 14), so the test checks its use and unit, not the value on new data.

**Why it matters.** The volume decides how much S a deep magma ocean keeps. At 60 kbar the melt of 5 test planets holds 59 to 60 % of the S, and 85 to 87 % with the smaller volume.

![Change of the sulfide capacity between 1 bar and the pressure of 17 glasses, with the law and 2 other volumes](../assets/validation/paper_laws_s2.svg#only-light){ width="80%" }
![Change of the sulfide capacity between 1 bar and the pressure of 17 glasses, with the law and 2 other volumes](../assets/validation/paper_laws_s2_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The height is the change of $\log_{10} C_\mathrm{S}$, where the sulfide capacity $C_\mathrm{S}$ is the S content at a fixed S$_2$ and O$_2$ fugacity. The horizontal axis is the pressure in kbar. Circles are the rock without iron, squares the Icelandic basalt and triangles the rock with much iron. The solid line is the law, the dashed line has 6.2 cm$^3$/mol and the dotted line has no volume. A pass means that the symbols scatter around the solid line.

??? info "Test details"
    - Reference: Thomas & Wood (2026), Eqs. 5 and 14, and the sheet `logCS2-_lit_data` of their supplement. The file is `tests/validation/data/thomaswood2026_glasses.csv`.
    - Tolerance: the fitted volume lies within 2 standard errors of 10.72 cm$^3$/mol (it is 10.9 ± 0.9), and the root mean square of $\log_{10} C_\mathrm{S}$ is at most 0.20 (it is 0.157). The volume of 6.2 cm$^3$/mol gives 0.252 and no volume gives 0.481: both must miss.
    - Test id: `tests/test_paper_laws.py::test_volume_of_s_against_the_glasses_of_thomas_and_wood`
    - Command: `pytest tests/test_paper_laws.py -k thomas_and_wood --validation-plots`

## The same laws at low pressure { #low-pressure }

**Why this check exists.** In a thin gas the fugacity equals the partial pressure and the volume term is 1. The laws of CO$_2$, CO, CH$_4$, N$_2$ and S$_2$ must then give the default content. A wrong constant or unit shows here at once, for example ppmw of carbon read as ppmw of CO.

**What it tests.** The code compares the content of these 5 gases with that of the default law at 2173 K under the pure gas. They must agree to 0.2 % at 10 bar and to 2 % at 100 bar. CH$_4$ has its own expected difference, because the default law has a volume term at a fixed temperature. H$_2$O is not part of this case: its law counts whole molecules and OH also in a thin gas. With `'fit_molecular'` it gives 2 % less than the default at 10 bar and 6 % less at 100 bar, and with `'fit_hydroxyl'` 3 % and 16 % more. [Its own case](#h2o-1bar) checks it at 1 bar.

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

## Do the laws stay at their maximum? { #maximum }

**Why this check exists.** Each formula has a maximum and falls above it, where nobody measured. CALLIOPE keeps the content at the maximum, so it must find the right pressure.

**What it tests.** The code finds the pressure of the maximum from the volume of the gas. The test finds it again with a scan of 1500 pressures at 2173 K, for H$_2$O, CO$_2$, CO, CH$_4$ and S$_2$. Both must agree to 1.5 %, and above this pressure the content must stay constant, for a pure gas and for a mole fraction of 0.3. A second test solves planets with [several states](../Explanations/mass_balance.md#several-states-real-gas), from a cold start and from a guess at each state. It must find the lowest one each time.

**How we know the right answer.** The maximum of a curve is where a scan of the curve is highest. This needs no other source. The states of each planet of the second test come from a separate scan of the CO$_2$ and CO pressures.

**Why it matters.** If a content fell, a planet with much carbon would have more atmospheres that fit its budget.

![Contents of CO2, CO, CH4 and H2O over their maximum against pressure, with the falling formula as dotted lines](../assets/validation/paper_laws_maximum.svg#only-light){ width="80%" }
![Contents of CO2, CO, CH4 and H2O over their maximum against pressure, with the falling formula as dotted lines](../assets/validation/paper_laws_maximum_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the pressure in bar, and both axes are logarithmic. Each line is the content of 1 pure gas, divided by its largest value. S$_2$ is not in the plot. The dotted lines are the formulas without the hold. A pass means that the lines of CO$_2$, CO and CH$_4$ turn flat where their dotted lines begin to fall. Pure H$_2$O turns flat earlier, at 118 kbar, because its law stops at a mole fraction of 0.95 of whole molecules.

??? info "Test details"
    - Reference: a scan of each formula from 10 to 1000 kbar at a mole fraction of 0.3.
    - Tolerance: 1.5 % on the pressure and 1e-4 on the content of the maximum. The formula at 1000 kbar must be more than 5 % below it.
    - Test id: `tests/test_paper_laws.py::test_the_law_is_held_at_the_maximum_of_a_scan`; the solve is `tests/test_paper_laws_solve.py::test_the_lowest_of_several_states_from_every_guess`
    - Command: `pytest tests/test_paper_laws.py -k maximum_of_a_scan --validation-plots`
    - Second test: 1 part in 1000 on the pressure, `pytest tests/test_paper_laws_solve.py -k lowest_of_several_states`

[^cite-ardia2013]: P. Ardia, M. M. Hirschmann, A. C. Withers, B. D. Stanley, *[Solubility of CH$_4$ in a synthetic basaltic melt, with applications to atmosphere-magma ocean-core partitioning of volatiles and to the evolution of the Martian atmosphere](https://doi.org/10.1016/j.gca.2013.03.028)*, Geochimica et Cosmochimica Acta, 114, 52-71, 2013. [SciX](https://scixplorer.org/abs/2013GeCoA.114...52A/abstract).
[^cite-armstrong2015]: L. S. Armstrong, M. M. Hirschmann, B. D. Stanley, E. G. Falksen, S. D. Jacobsen, *[Speciation and solubility of reduced C-O-H-N volatiles in mafic melt: implications for volcanism, atmospheric evolution, and deep volatile cycles in the terrestrial planets](https://doi.org/10.1016/j.gca.2015.07.007)*, Geochimica et Cosmochimica Acta, 171, 283-302, 2015. [SciX](https://scixplorer.org/abs/2015GeCoA.171..283A/abstract).
[^cite-dasgupta2022]: R. Dasgupta, E. Falksen, A. Pal, C. Sun, *[The fate of nitrogen during parent body partial melting and accretion of the inner Solar System bodies at reducing conditions](https://doi.org/10.1016/j.gca.2022.09.012)*, Geochimica et Cosmochimica Acta, 336, 291-307, 2022. [SciX](https://scixplorer.org/abs/2022GeCoA.336..291D/abstract).
[^cite-dixon1995]: J. E. Dixon, E. M. Stolper, J. R. Holloway, *[An experimental study of water and carbon dioxide solubilities in mid-ocean ridge basaltic liquids. Part I: Calibration and solubility models](https://doi.org/10.1093/oxfordjournals.petrology.a037267)*, Journal of Petrology, 36, 1607-1631, 1995. [SciX](https://scixplorer.org/abs/1995JPet...36.1607D/abstract).
[^cite-hamilton1964]: D. L. Hamilton, C. W. Burnham, E. F. Osborn, *[The solubility of water and effects of oxygen fugacity and water content on crystallization in mafic magmas](https://doi.org/10.1093/petrology/5.1.21)*, Journal of Petrology, 5, 21-39, 1964. [SciX](https://scixplorer.org/abs/1964JPet....5...21H/abstract).
[^cite-pan1991]: V. Pan, J. R. Holloway, R. L. Hervig, *[The pressure and temperature dependence of carbon dioxide solubility in tholeiitic basalt melts](https://doi.org/10.1016/0016-7037(91)90130-W)*, Geochimica et Cosmochimica Acta, 55, 1587-1595, 1991. [SciX](https://scixplorer.org/abs/1991GeCoA..55.1587P/abstract).
[^cite-sossi2023]: P. A. Sossi, P. M. E. Tollan, J. Badro, D. J. Bower, *[Solubility of water in peridotite liquids and the prevalence of steam atmospheres on rocky planets](https://doi.org/10.1016/j.epsl.2022.117894)*, Earth and Planetary Science Letters, 601, 117894, 2023. [SciX](https://scixplorer.org/abs/2023E%26PSL.60117894S/abstract).
[^cite-thomaswood2026]: R. W. Thomas, B. J. Wood, *[Sulfur speciation in silicate melts at high pressure](https://doi.org/10.1016/j.gca.2026.02.003)*, Geochimica et Cosmochimica Acta, 417, 37-51, 2026. [SciX](https://scixplorer.org/abs/2026GeCoA.417...37T/abstract).
[^cite-mitchell2017]: A. L. Mitchell, G. A. Gaetani, J. A. O'Leary, E. H. Hauri, *[H$_2$O solubility in basalt at upper mantle conditions](https://doi.org/10.1007/s00410-017-1401-x)*, Contributions to Mineralogy and Petrology, 172, 85, 2017. [SciX](https://scixplorer.org/abs/2017CoMP..172...85M/abstract).
[^cite-boulliungwood2023]: J. Boulliung, B. J. Wood, *[Sulfur oxidation state and solubility in silicate melts](https://doi.org/10.1007/s00410-023-02033-9)*, Contributions to Mineralogy and Petrology, 178, 56, 2023. [SciX](https://scixplorer.org/abs/2023CoMP..178...56B/abstract).
