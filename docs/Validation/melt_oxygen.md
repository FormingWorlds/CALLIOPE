# Validation: oxygen from dissolved sulfur and nitrogen

## What this page checks

This page checks how much oxygen dissolved sulfur and nitrogen set free from a silicate melt, and what that does to a planet that freezes. The [explanation](../Explanations/melt_oxygen.md) derives the 2 reactions.
Validation means that a test runs the code on a case where another source gives the right answer, and checks the result against a stated tolerance.
The sources here are laboratory runs, published limits and a balance that can be solved by hand. One more is a count of the atoms. It takes the gas pressures and the dissolved masses that a solve returns, and none of its oxygen sums.
If this oxygen is wrong, a planet rich in sulfur or nitrogen gets the wrong oxygen fugacity when it freezes, and so the wrong gas.
Each case says why the check exists, what it tests, how we know the right answer and why it matters, and a box "Test details" ends it.

**Terms used on this page.**

- **Sulfide** is sulfur in the melt as the ion S$^{2-}$, **nitride** is nitrogen as N$^{3-}$.
- The **IW offset** is the oxygen fugacity in log10 units from the iron-wüstite buffer. IW-3 is 3 units below it.
- **ppmw** means parts per million by weight.
- **s.d.** is 1 standard deviation.

## 1 oxygen per sulfur

**Why this check exists.** The code counts 1 O per S. A count of 2, or of none, gives a wrong budget that still closes, so no balance inside the code can find it. Only measurements can tell.

**What it tests.** Suppose that each S takes the place of 1 O. The sulfur content of a melt then rises with the square root of the ratio of S$_2$ to O$_2$ in the gas. A fit of 133 measured contents must give a power between 0.45 and 0.55. The test also fits O$_2$ alone, with the power of S$_2$ free, and it compares the sulfur capacity of each melt with the printed one. At the end it asks that the count of the code lies within 2 s.d. of the fit.

**How we know the right answer.** O'Neill & Mavrogenes (2002)[^cite-oneillmavrogenes2002] equilibrated 13 melts with gases of known S$_2$ and O$_2$ at 1673 K and 1 bar. The fit uses their contents and their errors, and not the law of the code.

**Why it matters.** In a reduced magma ocean nearly all sulfur is sulfide, so this number sets the largest part of the oxygen from the silicate.

![Sulfur content of 13 melts against the square root of the ratio of S2 to O2, with the law of the code](../assets/validation/melt_oxygen_sulfur.svg#only-light){ width="80%" }
![Sulfur content of 13 melts against the square root of the ratio of S2 to O2, with the law of the code](../assets/validation/melt_oxygen_sulfur_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the log10 of the square root of the ratio of S$_2$ to O$_2$. With 1 O per S, 1 unit to the right gives 10 times more sulfur in the melt \[ppm\]. The dashed line is the law of the code without FeO, because these melts have none. The dotted line is what 2 O per S would give. The marks must follow the slope of the dashed line; their height differs from melt to melt. The grey bars show the 13 melts together; 2 of them are drawn with their errors.

**Known limit.** The fit gives a power of 0.479 ± 0.014, so 0.96 ± 0.03 O per S. The runs share 12 gas mixtures, and an error in 1 mixture moves all glasses of it. The error of the fit counts this. If each run had its own error only, it would be 0.01, and 1 would lie outside 2 s.d.

??? info "Test details"
    - Reference: O'Neill & Mavrogenes (2002), Table 2 (contents) and Table 1 (capacities).
    - Tolerance: power 0.50 ± 0.05; O per S from O$_2$ alone 1.0 ± 0.1; ln of each capacity within 0.05.
    - Test id: `tests/test_melt_oxygen.py::test_each_sulfur_takes_the_place_of_1_oxygen`
    - Command: `pytest tests/test_melt_oxygen.py -k each_sulfur`

## 1.5 oxygen per nitrogen

**Why this check exists.** The code counts 1.5 O per nitride N. The number 1 is an easy slip, because it is right for sulfur. As for sulfur, only measurements can tell.

**What it tests.** Suppose that each N takes the place of 1.5 O. Then the nitrogen content of a reduced melt falls with the power -0.75 of the oxygen fugacity. The test fits this power for 5 melts and turns it into O per N. The weighted mean must lie at most 2 s.d. from the count of the code, and more than 2 s.d. from 1 and 2.

**How we know the right answer.** Libourel et al. (2003)[^cite-libourel2003] measured nitrogen in 1 basalt melt, and Boulliung et al. (2020)[^cite-boulliung2020] in 4 other melts, at 1 atm and 1673 to 1698 K. The fit uses only runs in which nitride holds most of the nitrogen.

**Why it matters.** On a reduced planet with much nitrogen, this term is larger than that of sulfur.

![Nitrogen content of 5 melts against the IW offset with the law of the code, and the O per N of each melt with its error](../assets/validation/melt_oxygen_nitrogen.svg#only-light){ width="80%" }
![Nitrogen content of 5 melts against the IW offset with the law of the code, and the O per N of each melt with its error](../assets/validation/melt_oxygen_nitrogen_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Left: the measured nitrogen, divided by the square root of the N$_2$ pressure \[ppm atm$^{-1/2}$\], against the IW offset. The dashed line is the nitride term of the code. The fits use the filled marks; at the open marks N$_2$ molecules or crystals hold much of the nitrogen. Only the values of CM-1 have the N$_2$ molecules taken off, with the solubility that Libourel et al. (2003) give. Right: O per N of each melt, with an error bar of 2 s.d. The solid line is the 1.5 of the code, the dotted lines are 1 and 2. The error bar of the mean must cross the solid line and neither dotted line.

**Known limit.** The melt KH/C4 gives 1.21 ± 0.11, so 1.5 lies 2.7 s.d. above it. It has 67 wt% SiO$_2$, more than each of the other 4. The mean is 1.42 ± 0.06 with it. Without it and CC3 it is 1.54 ± 0.07. The nitride term of the code is a fit with 1.39. With 1.39 in place of 1.5, the offsets of the [143 planets](#the-sign-of-the-effect-on-143-planets) change by 0.002 in the median. The largest change is 0.04 at 50 % melt and 0.56 at 1 % melt, for starts at IW-4 or below.

??? info "Test details"
    - Reference: Libourel et al. (2003), Table 2; Boulliung et al. (2020), Table 3.
    - Tolerance: 1.5 within 2 s.d. of the mean and of 4 melts, within 3 s.d. of KH/C4; 1 and 2 more than 2 s.d. from the mean.
    - Test id: `tests/test_melt_oxygen.py::test_each_nitrogen_takes_the_place_of_1_5_oxygen`
    - Command: `pytest tests/test_melt_oxygen.py -k each_nitrogen`
    - Effect of 1.39: `tests/test_melt_oxygen_planets.py::test_the_fitted_o_per_n_moves_only_the_most_reduced_planets`

## The gas once no melt is left

**Why this check exists.** A planet without melt has no sulfide and no nitride. All oxygen that they set free must be back in the silicate then. A wrong sign or a wrong factor leaves too much or too little in the gas.

**What it tests.** 6 molten planets freeze fully with their oxygen budget. The oxygen of the gas at the end must equal a value computed from the molten start, to 1 part in $10^6$.

**How we know the right answer.** The end follows by hand: the moles of O of the gas are the moles of O of the volatiles at the start, less 1 per dissolved S and 1.5 per nitride N. The test counts these atoms from the returned pressures and dissolved masses, without an oxygen sum of the code. The pressures at the end come from the solve.

**Why it matters.** This is the first gas over a solid mantle, so the later atmosphere starts from it.

![Oxygen of the gas after full crystallization of 6 planets: closed form, code, and the value without the oxygen from the silicate](../assets/validation/melt_oxygen_freeze.svg#only-light){ width="80%" }
![Oxygen of the gas after full crystallization of 6 planets: closed form, code, and the value without the oxygen from the silicate](../assets/validation/melt_oxygen_freeze_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each position on the horizontal axis is 1 planet, with its IW offset at the start and its mass of S and N \[10$^{20}$ kg\]. The vertical axis is the oxygen of the gas \[10$^{22}$ mol\]. The squares are the values by hand, and each dot must sit in its square. The crosses are the oxygen if the silicate took none back. The gap to the cross is what the silicate takes back.

??? info "Test details"
    - Reference: balance of O at full crystallization (analytical).
    - Tolerance: 1e-6 of the O of the gas; the code agrees to about 1e-15.
    - Test id: `tests/test_melt_oxygen_solve.py::test_gas_after_full_crystallization_has_the_o_of_the_closed_form`
    - Command: `pytest tests/test_melt_oxygen_solve.py -k full_crystallization`

## 4 planets with little melt left

**Why this check exists.** With some melt left, the solver must find the oxygen fugacity at which gas, melt and silicate share the oxygen. A fault that cancels in the empty melt shows here.

**What it tests.** 4 planets freeze to 30 % and 5 % melt. Their IW offset must agree with a separate search to 0.001. 2 planets are rich in nitrogen, 1 in sulfur, and 1 in both. Their oxygen budgets have both signs.

**How we know the right answer.** The separate search solves at a given oxygen fugacity, where the oxygen budget plays no role. It counts the atoms from the returned pressures and dissolved masses, and moves the offset until the count equals that of the start.

**Why it matters.** Models of magma oceans often end at a few percent melt. The offset there sets the gas that such a model reports.

![IW offset of 4 planets at 100, 30 and 5 percent melt: separate search, code, and the code without the oxygen from the silicate](../assets/validation/melt_oxygen_planets.svg#only-light){ width="80%" }
![IW offset of 4 planets at 100, 30 and 5 percent melt: separate search, code, and the code without the oxygen from the silicate](../assets/validation/melt_oxygen_planets_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The vertical axis is the IW offset. Each colour is 1 planet, which freezes from left to right. The solid line is the separate search, and the dots of the code must lie on it to 0.001, less than the size of a dot. The dotted line is the code with `melt_oxygen = 'none'`: it ends 0.4 or more away for each planet.

??? info "Test details"
    - Reference: search with solves at a given oxygen fugacity and a separate count of the atoms.
    - Tolerance: 0.001 in the IW offset.
    - Test id: `tests/test_melt_oxygen_solve.py::test_offset_of_4_planets_matches_a_separate_search`
    - Command: `pytest tests/test_melt_oxygen_solve.py -k separate_search`

## A planet on its way to 1 % melt

**Why this check exists.** A planet model calls the solver again and again while the melt freezes, and each call starts from the last state. No state on the way may lose oxygen.

**What it tests.** 1 planet with 1000 ppmw S and 300 ppmw N freezes over 9 states from molten at 2800 K to 1 % melt at 1650 K, with each of the 3 settings. Each state gets the oxygen budget of the molten start. The atoms of O must stay constant to 1 part in $10^5$ over the path.

**How we know the right answer.** The oxygen of a closed planet does not change. The test counts the atoms from the returned pressures and dissolved masses and from the nitrogen law, with 0, 1 or 1.5 O per ion as the setting says. A count with the numbers of another setting must fail.

**Why it matters.** The 3 settings end at IW+3.1, IW+0.9 and IW+0.6, with 73, 0.068 and 0.027 bar of SO$_2$.

![Oxygen fugacity and gas pressures of a planet that freezes from molten to 1 percent melt, with the 3 settings](../assets/validation/melt_oxygen_path.svg#only-light){ width="80%" }
![Oxygen fugacity and gas pressures of a planet that freezes from molten to 1 percent melt, with the 3 settings](../assets/validation/melt_oxygen_path_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The planet freezes from left to right. Left: the IW offset with the 3 settings. An open circle marks a melt that holds more sulfur than it can. Right: the pressures of 3 gases \[bar\] with `'none'` (dashed) and `'sulfide_nitride'` (solid). A pass is not visible as such: the test checks the count of the atoms, and the plot shows what the count does to the planet.

??? info "Test details"
    - Reference: conservation of O, with a count of the atoms outside the solver.
    - Tolerance: 1e-5 of the O count at each step; the 3 end offsets to 0.02.
    - Test id: `tests/test_melt_oxygen_planets.py::test_a_freezing_planet_keeps_the_atoms_of_its_start`
    - Command: `pytest tests/test_melt_oxygen_planets.py -k keeps_the_atoms`

## The sign of the effect on 143 planets

**Why this check exists.** The cases above use few planets. A solve that lands on a wrong state for some mixture would not show there.

**What it tests.** 143 planets with 10 to 3162 ppmw of S and N each start molten between IW-5 and IW+1 and freeze to 50, 10, 5 and 1 % melt. Each must be more reduced with `'sulfide_nitride'` than with `'none'` where its melt has given oxygen back to the silicate, and only there. One more planet starts very hot, at 3700 K and IW+2. Its melt takes up sulfur until 50 % melt and 2000 K, so it must be more oxidised there, and more reduced at 1 % melt and 1500 K.

**How we know the right answer.** The sign follows from the balance alone. The volatiles have less oxygen than at the start by exactly what the silicate took back, and less oxygen at the same H, C, N and S means a lower oxygen fugacity.

**Why it matters.** The map shows which planets need the oxygen from the silicate:

| S and N, each | 50 % melt | 10 % melt | 1 % melt |
|---:|---:|---:|---:|
| 10 ppmw | 0 to 0.04 | 0.01 to 0.05 | 0.02 to 0.05 |
| 100 ppmw | 0 to 0.3 | 0.07 to 0.4 | 0.15 to 0.5 |
| 1000 ppmw | 0.01 to 1.0 | 0.7 to 3.7 | 1.4 to 6.5 |

*Range of the difference in the IW offset for starts from IW-5 to IW+1.*

![Difference in oxygen fugacity between the settings sulfide_nitride and none, against the start and the S and N content, at 50, 10, 5 and 1 percent melt](../assets/validation/melt_oxygen_map.avif#only-light){ width="80%" }
![Difference in oxygen fugacity between the settings sulfide_nitride and none, against the start and the S and N content, at 50, 10, 5 and 1 percent melt](../assets/validation/melt_oxygen_map_dark.avif#only-dark){ width="80%" }

**How to read the plot.** Each panel is 1 melt fraction. The horizontal axis is the IW offset of the molten start, the vertical axis the content of S and of N \[ppmw of the mantle\]. The colour is how much lower the oxygen fugacity is with `'sulfide_nitride'`, in log10 units. The median colour must grow from the first panel to the last; a single planet can lose a little on the way. Above the dashed line the melt holds more S or N than it can. The line turns at the left of the 10 % and 5 % panels, because some strongly reduced melts can hold their sulfur.

**Known limit.** The 143 planets cool along 1 simple path: 2800 K molten, then 2250, 1850, 1750 and 1650 K. It does not follow the melting temperature of each planet, because the case tests the solve and not real planets. At the melting temperature that belongs to each surface pressure all signs are the same, and the median at 1 % melt is 0.49 in place of 0.50.

??? info "Test details"
    - Reference: sign of the O balance (analytical).
    - Tolerance: the sign on each of the 572 states; the median difference 0.04, 0.21, 0.37 and 0.50 within 0.01; less than 0.06 at 10 ppmw; 0.056 and -0.21 within 0.005 for the planet with the hot start.
    - Test id: `tests/test_melt_oxygen_planets.py::test_the_shift_follows_the_o_that_the_silicate_takes_back`
    - Command: `pytest tests/test_melt_oxygen_planets.py -k takes_back`

## The largest sulfur content of a melt

**Why this check exists.** The output marks a melt with more sulfur than it can hold. A wrong limit gives a wrong mark.

**What it tests.** Near the buffer the limit is saturation in liquid FeS. The test writes this law again from the paper and compares it with the code at 4 pressures up to 25 000 bar. Put into the same law, the capacity and the FeO of 1 basalt must give the sulfur content that the paper calculates for it to 1 %. Far below the buffer the limit must equal a published equation for reduced melts. Other tests check the mark itself, for planets with too much of 1 element, of both and of none.

**How we know the right answer.** Thomas & Wood (2026)[^cite-thomas2026] give the law (Eq. 29) and the pressure term of the capacity (Eq. 15). With them they calculate 2147 ppm for their basalt at 1673 K and 1 bar. Namur et al. (2016)[^cite-namur2016] give the equation for reduced melts (Eq. 10).

**Why it matters.** Above the limit the split of sulfur between gas and mantle is uncertain, and a reader of the output must know it.

![Largest sulfur content of a melt against the oxygen fugacity at 2000 K, at 1 bar and at 25000 bar, with the 2 published laws](../assets/validation/melt_oxygen_limit.svg#only-light){ width="80%" }
![Largest sulfur content of a melt against the oxygen fugacity at 2000 K, at 1 bar and at 25000 bar, with the 2 published laws](../assets/validation/melt_oxygen_limit_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the log10 of the oxygen fugacity in bar at 2000 K, the vertical axis the largest sulfur content \[wt%\]. The dotted lines are saturation in liquid FeS, the dashed lines the law for reduced melts. Each mark of the code must lie on the higher of the 2 lines of its colour. At high pressure a melt near the buffer holds less sulfur, and a reduced melt holds more.

**Known limit.** The activity coefficient of FeO, 1.38, is set so that the basalt value comes out. The 2147 ppm is itself a value that the paper calculates, not a measurement. The 1 % therefore checks the code and its units, not the law. No case on this page compares the limit with a measured sulfur content at saturation.

??? info "Test details"
    - Reference: Thomas & Wood (2026), Eqs. 15 and 29 and the value for their basalt; Namur et al. (2016), Eq. 10.
    - Tolerance: 1 % for the basalt; 0.1 % for saturation in FeS; 1e-10 for the equation of reduced melts.
    - Test id: `tests/test_melt_oxygen.py::test_sulfur_limit_matches_the_2_published_laws`
    - Command: `pytest tests/test_melt_oxygen.py -k published_laws`
    - The mark: `tests/test_melt_oxygen_checks.py::test_1_element_over_its_limit_marks_the_melt`

## Where the laws have data

**Why this check exists.** A law that fits its data can still be used far outside them. This case states how far.

**What it tests.** 10 planets freeze from molten at 2800 K to 1 % melt at 1650 K. The test compares their pressures and oxygen fugacities with the ranges of the data of the 2 laws.

**How we know the right answer.** The ranges are those of the papers: 1 bar for the sulfur runs (Gaillard et al. (2022)[^cite-gaillard2022]), and 1 bar to 8.2 GPa and IW-8.3 to IW+8.7 for nitrogen (Dasgupta et al. (2022)[^cite-dasgupta2022], p. 300).

**Why it matters.** The nitrogen data hold more than 90 % of these states, and the sulfur data none: each planet has at least 55 bar. No experiment tests the sulfur law at these pressures.

![Pressure and oxygen fugacity of 10 planets that freeze, against the range of the sulfur and nitrogen data](../assets/validation/melt_oxygen_range.svg#only-light){ width="80%" }
![Pressure and oxygen fugacity of 10 planets that freeze, against the range of the sulfur and nitrogen data](../assets/validation/melt_oxygen_range_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The axes are the pressure at the surface \[bar\] and the IW offset. Each circle is a molten planet, and its line is the path to 1 % melt. The shaded box is the range of the nitrogen data. The bar at 1 bar is the range of the sulfur runs of the first case. A path outside the box uses the nitrogen law without data.

**Known limit.** The ranges show where the laws are extrapolated. They do not show how large the error is there.

??? info "Test details"
    - Reference: ranges of Gaillard et al. (2022), O'Neill & Mavrogenes (2002) and Dasgupta et al. (2022).
    - Tolerance: 55.8 bar and 35 600 bar, the smallest and the largest pressure, within 2 %; 90 to 100 % of the states inside the nitrogen data.
    - Test id: `tests/test_melt_oxygen_planets.py::test_the_planets_lie_above_the_pressure_of_the_sulfur_data`
    - Command: `pytest tests/test_melt_oxygen_planets.py -k sulfur_data`

[^cite-boulliung2020]: J. Boulliung, E. Füri, C. Dalou, L. Tissandier, L. Zimmermann, Y. Marrocchi, *[Oxygen fugacity and melt composition controls on nitrogen solubility in silicate melts](https://doi.org/10.1016/j.gca.2020.06.020)*, Geochimica et Cosmochimica Acta, 284, 120-133, 2020. [SciX](https://scixplorer.org/abs/2020GeCoA.284..120B/abstract).
[^cite-dasgupta2022]: R. Dasgupta, E. Falksen, A. Pal, C. Sun, *[The fate of nitrogen during parent body partial melting and accretion of the inner Solar System bodies at reducing conditions](https://doi.org/10.1016/j.gca.2022.09.012)*, Geochimica et Cosmochimica Acta, 336, 291-307, 2022. [SciX](https://scixplorer.org/abs/2022GeCoA.336..291D/abstract).
[^cite-gaillard2022]: F. Gaillard, F. Bernadou, M. Roskosz, M. A. Bouhifd, Y. Marrocchi, G. Iacono-Marziano, M. Moreira, B. Scaillet, G. Rogerie, *[Redox controls during magma ocean degassing](https://doi.org/10.1016/j.epsl.2021.117255)*, Earth and Planetary Science Letters, 577, 117255, 2022. [SciX](https://scixplorer.org/abs/2022E%26PSL.57717255G/abstract).
[^cite-libourel2003]: G. Libourel, B. Marty, F. Humbert, *[Nitrogen solubility in basaltic melt. Part I. Effect of oxygen fugacity](https://doi.org/10.1016/S0016-7037(03)00259-X)*, Geochimica et Cosmochimica Acta, 67, 4123-4135, 2003. [SciX](https://scixplorer.org/abs/2003GeCoA..67.4123L/abstract).
[^cite-namur2016]: O. Namur, B. Charlier, F. Holtz, C. Cartier, C. McCammon, *[Sulfur solubility in reduced mafic silicate melts: Implications for the speciation and distribution of sulfur on Mercury](https://doi.org/10.1016/j.epsl.2016.05.024)*, Earth and Planetary Science Letters, 448, 102-114, 2016. [SciX](https://scixplorer.org/abs/2016E%26PSL.448..102N/abstract).
[^cite-oneillmavrogenes2002]: H. St. C. O'Neill, J. A. Mavrogenes, *[The sulfide capacity and the sulfur content at sulfide saturation of silicate melts at 1400 °C and 1 bar](https://doi.org/10.1093/petrology/43.6.1049)*, Journal of Petrology, 43, 1049-1087, 2002. [SciX](https://scixplorer.org/abs/2002JPet...43.1049O/abstract).
[^cite-thomas2026]: R. W. Thomas, B. J. Wood, *[Sulfur speciation in silicate melts at high pressure](https://doi.org/10.1016/j.gca.2026.02.003)*, Geochimica et Cosmochimica Acta, 417, 37-51, 2026.
