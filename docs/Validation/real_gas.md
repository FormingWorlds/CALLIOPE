# Validation: real gas

## What this page checks

This page checks the fugacity of each gas with the setting `gas_model = 'real'`. The [explanation](../Explanations/real_gas.md) says what a fugacity is and where the numbers come from.
Validation means that a test runs the code on a case where another source gives the right answer, and checks the result against a stated tolerance.
The sources here are the reference equations of the gases, the critical point of sulfur, a published table of water volumes, an older CO$_2$ model and a second integration of the same H$_2$ table.
If a fugacity is wrong, the planet gets the wrong pressure and the wrong mixture of gases.
Each case says why the check exists, what it tests, how we know the right answer and why it matters, and a box "Test details" ends it.

**Terms used on this page.**

- The **fugacity** $f$ is the pressure that an ideal gas would need to push as hard as the real one.
- A **reference equation** is a long formula fitted to all good measurements of 1 gas. We computed it with CoolProp 8.1.0 and stored the values in `tests/validation/data/gas_reference_fugacity.csv`.
- **1 kbar** is 1000 bar or 0.1 GPa.

**What all gas cases share.** Each case compares $\ln f$ at 1 or more temperatures up to a largest pressure. It must also **fail** for a wrong choice: an ideal gas, or other published constants for the same gas. The tolerance of each case was fixed before its result was known. Many reference equations end at a lower temperature than a magma ocean has. There the test follows the equation beyond its range, which works because a hot gas at a given density behaves more simply than a cold one. Each case names its range under **What it tests**.

### How to read the plots of the gases { #how-to-read }

Each panel is 1 gas and each line 1 temperature. The height is $\ln(f/f_\mathrm{ref})$, the natural logarithm of the fugacity in CALLIOPE over that of the reference: 0 is perfect agreement, 0.1 is 10 %. The dashed lines are the tolerance.

## CO$_2$ and H$_2$O { #co2-and-h2o }

**Why this check exists.** These are the 2 most abundant gases of an oxidised magma ocean, and the 2 with the best measurements. Another CO$_2$ equation that geologists often use, that of Holland & Powell (1998)[^cite-hollandpowell1998], misses the reference by 0.17 in $\ln f$ at 8 kbar and 2000 K.

**What it tests.** The code computes the fugacity at 1200, 1600 and 2000 K, for CO$_2$ up to 8 kbar and for H$_2$O up to 10 kbar. It must agree to 0.10 and 0.07 in $\ln f$. The largest differences are 0.074 and 0.054.

**How we know the right answer.** Span & Wagner (1996)[^cite-spanwagner1996] and Wagner & Pruß (2002)[^cite-wagnerpruss2002] give the reference equations, to 1100 K and 8 kbar for CO$_2$ and to 1273 K and 10 kbar for H$_2$O. The test follows them to 2000 K. For H$_2$O, Wagner & Pruß found that the density of the equation behaves reasonably up to about 5000 K and 1000 kbar (p. 432).

**Why it matters.** An error of 0.1 in $\ln f$ of CO$_2$ is an error of 10 % in its pressure.

![Difference in ln fugacity of CO2 and H2O from their reference equations against pressure at 1000 to 2000 K](../assets/validation/real_gas_co2_h2o.svg#only-light){ width="80%" }
![Difference in ln fugacity of CO2 and H2O from their reference equations against pressure at 1000 to 2000 K](../assets/validation/real_gas_co2_h2o_dark.svg#only-dark){ width="80%" }

**How to read the plot.** See [above](#how-to-read) for the axes. A pass means that the lines at 1200, 1600 and 2000 K stay between the dashed lines. The line at 1000 K is context.

??? info "Test details"
    - Reference: Span & Wagner (1996) for CO$_2$, Wagner & Pruß (2002) for H$_2$O.
    - Tolerance: 0.10 (CO$_2$) and 0.07 (H$_2$O) in $\ln f$. The equation of Holland & Powell (1998) for CO$_2$ must miss it at 1600 and 2000 K, and the ideal gas for H$_2$O at each temperature.
    - Test id: `tests/test_real_gas.py::test_fugacity_matches_the_reference_equation[co2_h2o]`
    - Command: `pytest "tests/test_real_gas.py::test_fugacity_matches_the_reference_equation[co2_h2o]"`

## H$_2$ and He { #h2-and-he }

**Why this check exists.** The code integrates these 2 gases from a table of densities. The table counts split H$_2$ molecules as well. If the integral ignores them at its start, the fugacity at 4000 K and 20 kbar is 4 times too large.

**What it tests.** H$_2$ at 1500, 2000, 3000 and 4000 K up to 20 kbar, and He at 1500 and 2000 K up to 10 kbar, to 0.15 in $\ln f$. The largest differences are 0.131 and 0.115.

**How we know the right answer.** Leachman et al. (2009)[^cite-leachman2009] give the equation of H$_2$. Its stated range ends at 1000 K. It has no atoms, so it is the fugacity of the molecule. Ortiz-Vega et al. (2023)[^cite-ortizvega2023] give that of He to 2000 K and 10 kbar.

**Why it matters.** The fugacity of H$_2$ sets how much water a reduced planet has.

![Difference in ln fugacity of H2 and He from their reference equations against pressure at 1000 to 4000 K](../assets/validation/real_gas_h2_he.svg#only-light){ width="80%" }
![Difference in ln fugacity of H2 and He from their reference equations against pressure at 1000 to 4000 K](../assets/validation/real_gas_h2_he_dark.svg#only-dark){ width="80%" }

**How to read the plot.** See [above](#how-to-read) for the axes. A pass means that the lines from 1500 K up stay between the dashed lines at ±0.15.

**Known limit.** At 1000 K the code is outside this tolerance: H$_2$ by -0.28 at 20 kbar and He by +0.21 at 10 kbar. The densities of the table differ from the reference equations there. Such a cold gas lies over a frozen planet, so the case starts at 1500 K.

??? info "Test details"
    - Reference: Leachman et al. (2009), normal H$_2$; Ortiz-Vega et al. (2023).
    - Tolerance: 0.15 in $\ln f$. The ideal gas must miss it at 1500 and 2000 K, and an integral that starts without split molecules at 3000 and 4000 K.
    - Test id: `tests/test_real_gas.py::test_fugacity_matches_the_reference_equation[h2_he]`
    - Command: `pytest "tests/test_real_gas.py::test_fugacity_matches_the_reference_equation[h2_he]"`

## N$_2$, CO and CH$_4$ { #n2-co-and-ch4 }

**Why this check exists.** Zhang & Duan (2009)[^cite-zhangduan2009] print no constants for N$_2$. Constants of N$_2$ from low-pressure viscosity (Svehla (1962)[^cite-svehla1962]) miss the reference by up to 0.45 in $\ln f$ at 10 kbar, so CALLIOPE uses constants fitted to the reference equation at 500 to 1000 K.

**What it tests.** N$_2$ at 1000, 1500 and 2000 K to 0.06 in $\ln f$ up to 10 kbar and to 0.25 up to 20 kbar; CO and CH$_4$ at 1500 and 2000 K up to 10 kbar to 0.12. The largest differences are 0.042, 0.204, 0.052 and 0.100.

**How we know the right answer.** Span et al. (2000)[^cite-span2000] give N$_2$ to 1000 K and 22 kbar. Lemmon & Span (2006)[^cite-lemmonspan2006] give CO to 500 K and 1 kbar, and Setzmann & Wagner (1991)[^cite-setzmannwagner1991] CH$_4$ to 625 K and 10 kbar. The test follows all 3 beyond these temperatures, and CO and CH$_4$ far beyond, so for these 2 it shows that 2 equations agree and is not a measurement. Lemmon & Span write that their equation of CO should not be used above 1 kbar (p. 832). The hot CO of this test stays below 25 mol/L, less than the 28 mol/L of CO at 1 kbar and 150 K, so the test goes beyond their temperatures but not beyond their densities.

**Why it matters.** CO and CH$_4$ hold the carbon of a reduced planet.

![Difference in ln fugacity of N2, CO and CH4 from their reference equations against pressure at 1000 to 2000 K](../assets/validation/real_gas_n2_co_ch4.svg#only-light){ width="80%" }
![Difference in ln fugacity of N2, CO and CH4 from their reference equations against pressure at 1000 to 2000 K](../assets/validation/real_gas_n2_co_ch4_dark.svg#only-dark){ width="80%" }

**How to read the plot.** See [above](#how-to-read) for the axes. N$_2$ has a narrow tolerance up to 10 kbar and a wide one up to 20 kbar. A pass means that the lines stay between the dashed lines.

??? info "Test details"
    - Reference: Span et al. (2000), Lemmon & Span (2006), Setzmann & Wagner (1991).
    - Tolerance: 0.06 and 0.25 (N$_2$), 0.12 (CO, CH$_4$) in $\ln f$. The constants of Svehla (1962) must miss it for N$_2$, the ideal gas for CO and CH$_4$.
    - Test id: `tests/test_real_gas.py::test_fugacity_matches_the_reference_equation[n2_co_ch4]`
    - Command: `pytest "tests/test_real_gas.py::test_fugacity_matches_the_reference_equation[n2_co_ch4]"`

## NH$_3$ and Ne { #nh3-and-ne }

**Why this check exists.** NH$_3$ is a polar molecule, for which published constants differ most, and Ne has the weakest attraction of these gases. Both are fitted here.

**What it tests.** NH$_3$ to 0.20 and Ne to 0.10 in $\ln f$, at 1200, 1500 and 2000 K up to 10 kbar. The largest differences are 0.160 and 0.065.

**How we know the right answer.** Gao et al. (2023)[^cite-gao2023] give the equation of NH$_3$ to 725 K and 10 kbar. The equation of Ne is that in CoolProp (Thol and co-workers), to 725 K and 10 kbar; we found no published paper on it. The constants are fitted below 725 K, so the test at 1200 K and more shows how well they carry over to a hot gas.

**Why it matters.** NH$_3$ takes N from N$_2$ in a dense, reduced gas.

![Difference in ln fugacity of NH3 and Ne from their reference equations against pressure at 1000 to 2000 K](../assets/validation/real_gas_nh3_ne.svg#only-light){ width="80%" }
![Difference in ln fugacity of NH3 and Ne from their reference equations against pressure at 1000 to 2000 K](../assets/validation/real_gas_nh3_ne_dark.svg#only-dark){ width="80%" }

**How to read the plot.** See [above](#how-to-read) for the axes. A pass means that the lines from 1200 K up stay between the dashed lines.

??? info "Test details"
    - Reference: Gao et al. (2023); the equation of Ne in CoolProp 8.1.0.
    - Tolerance: 0.20 (NH$_3$) and 0.10 (Ne) in $\ln f$. The constants of Svehla (1962) must miss it at each temperature.
    - Test id: `tests/test_real_gas.py::test_fugacity_matches_the_reference_equation[nh3_ne]`
    - Command: `pytest "tests/test_real_gas.py::test_fugacity_matches_the_reference_equation[nh3_ne]"`

## Ar, Kr and Xe { #ar-kr-and-xe }

**Why this check exists.** The constants of these gases are fitted here too, below 750 K. A magma ocean is hotter.

**What it tests.** Each gas at 1200, 1500 and 2000 K up to 10 kbar to 0.10 in $\ln f$. The largest differences are 0.029, 0.083 and 0.039.

**How we know the right answer.** Tegeler et al. (1999)[^cite-tegeler1999] give Ar to 700 K and 10 kbar. Lemmon & Span (2006) give Kr to 750 K and 2 kbar and Xe to 750 K and 7 kbar.

**Why it matters.** These constants set the output `<gas>_fugacity_bar`, and a planet whose gas is mainly He or Ar has its total pressure from the same rule. They do not change how much of a noble gas the melt holds: a noble gas does not react, and its [solubility law takes the partial pressure](../Explanations/real_gas.md#solubility-laws).

![Difference in ln fugacity of Ar, Kr and Xe from their reference equations against pressure at 1000 to 2000 K](../assets/validation/real_gas_ar_kr_xe.svg#only-light){ width="80%" }
![Difference in ln fugacity of Ar, Kr and Xe from their reference equations against pressure at 1000 to 2000 K](../assets/validation/real_gas_ar_kr_xe_dark.svg#only-dark){ width="80%" }

**How to read the plot.** See [above](#how-to-read) for the axes. A pass means that the lines from 1200 K up stay between the dashed lines at ±0.10.

**Known limit.** At 1000 K, below the range of the case, Kr differs by -0.11 at 10 kbar. This is 5 times the largest pressure of the range of its reference equation.

??? info "Test details"
    - Reference: Ar: Tegeler et al. (1999). Kr and Xe: Lemmon & Span (2006).
    - Tolerance: 0.10 in $\ln f$. The constants of Svehla (1962) must miss it for Ar, the ideal gas for Kr and Xe.
    - Test id: `tests/test_real_gas.py::test_fugacity_matches_the_reference_equation[ar_kr_xe]`
    - Command: `pytest "tests/test_real_gas.py::test_fugacity_matches_the_reference_equation[ar_kr_xe]"`

## O$_2$, SO$_2$ and H$_2$S { #o2-so2-and-h2s }

**Why this check exists.** The gases of this case have measurements only to about 1 kbar.

**What it tests.** Each gas at 1000, 1500 and 2000 K to 0.08 in $\ln f$: O$_2$ up to 800 bar, SO$_2$ up to 1 kbar and H$_2$S up to 1.7 kbar. The largest differences are 0.025, 0.053 and 0.045.

**How we know the right answer.** Schmidt & Wagner (1985)[^cite-schmidtwagner1985] give O$_2$ to 300 K and 818 bar, Gao et al. (2016)[^cite-gao2016] SO$_2$ to 525 K and 350 bar, and Lemmon & Span (2006) H$_2$S to 760 K and 1.7 kbar. The test follows all 3 beyond these temperatures, and SO$_2$ to almost 3 times this pressure.

**Why it matters.** SO$_2$ is the main gas of an oxidised, sulfur-rich planet.

![Difference in ln fugacity of O2, SO2 and H2S from their reference equations against pressure at 1000 to 2000 K](../assets/validation/real_gas_o2_so2_h2s.svg#only-light){ width="80%" }
![Difference in ln fugacity of O2, SO2 and H2S from their reference equations against pressure at 1000 to 2000 K](../assets/validation/real_gas_o2_so2_h2s_dark.svg#only-dark){ width="80%" }

**How to read the plot.** See [above](#how-to-read) for the axes. A pass means that the lines stay between the dashed lines at ±0.08.

**Known limit.** Nothing tests SO$_2$, O$_2$ and H$_2$S above these pressures, and S$_2$ has no reference equation at all. The next 2 cases check it in other ways.

??? info "Test details"
    - Reference: Schmidt & Wagner (1985), Gao et al. (2016), Lemmon & Span (2006).
    - Tolerance: 0.08 in $\ln f$; the ideal gas must miss it at each temperature.
    - Test id: `tests/test_real_gas.py::test_fugacity_matches_the_reference_equation[o2_so2_h2s]`
    - Command: `pytest "tests/test_real_gas.py::test_fugacity_matches_the_reference_equation[o2_so2_h2s]"`

## Critical point of sulfur { #critical-point-of-sulfur }

**Why this check exists.** Nobody measured pure, dense S$_2$ gas, so there is no fugacity to compare with. The best data are those of the **critical point**, the state above which liquid and vapour are 1 fluid. An equation of state must have its own critical point there.

**What it tests.** The code searches for the lowest temperature at which its equation gives S$_2$ no liquid. This temperature must agree with the measured 1313 K to 3 %, the molar volume with 158 cm$^3$/mol to 1 % and the pressure with 182 bar to 5 %. It finds 1283 K, 157 cm$^3$/mol and 186 bar.

**How we know the right answer.** Rau et al. (1973a)[^cite-rau1973a] give the 3 values for sulfur. The first 2 set the [2 constants of S$_2$](../Explanations/real_gas.md#constants-of-s2), so only the pressure is a check of the equation. Near this point sulfur is a mixture: an average molecule has 2.8 atoms.

**Why it matters.** S$_2$ sets how much sulfur a hot, oxidised or dry planet has in its gas.

![Pressure against molar volume of S2 at the critical temperature for 3 choices of its constants, with the measured critical point](../assets/validation/real_gas_s2_critical_point.svg#only-light){ width="80%" }
![Pressure against molar volume of S2 at the critical temperature for 3 choices of its constants, with the measured critical point](../assets/validation/real_gas_s2_critical_point_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each line is the pressure of S$_2$ against its molar volume, at the critical temperature that belongs to 1 choice of the 2 constants. The flat part of a line is its critical point. The circle is the measured one. A pass means that the flat part of the line of CALLIOPE lies at the circle. The other 2 choices give a critical pressure that is 13 and 44 % too low.

??? info "Test details"
    - Reference: Rau et al. (1973a).
    - Tolerance: 3 % in the temperature, 1 % in the volume, 5 % in the pressure. The 2 other choices must miss the temperature and the pressure by more than 10 %.
    - Test id: `tests/test_real_gas.py::test_the_constants_of_s2_give_the_critical_point_of_sulfur`
    - Command: `pytest tests/test_real_gas.py -k critical_point`

## S$_2$ with other constants: 8 planets miss the limit { #constants-of-s2 }

**Why this check exists.** No measurement fixes the 2 constants of S$_2$ above 146 bar. The [explanation](../Explanations/real_gas.md#constants-of-s2) names 3 ways to choose them. If the choice changed many planets, no result with sulfur would be safe.

**What it tests.** We solve 92 test planets at 2173 K with each choice. The limit is a change of 2 % in the total pressure. **84 planets keep it, 8 miss it.** The test holds these 8 and pins the size of each change:

| Planet | $P$ \[kbar\] | Svehla (1962) | Boiling point |
|---|---:|---:|---:|
| 4 % H and 1 % S in the mantle, IW-6 | 194 | +20.4 % | 0.0 % |
| 1 % S in the mantle, IW+6 | 40 | +17.7 % | +1.7 % |
| 0.26 % S and 0.42 % H in the mantle, IW+1.9 | 12 | +2.0 % | +0.3 % |
| 0.47 % S in the mantle, IW+4.6 | 8.0 | +4.2 % | +1.3 % |
| 0.47 % S in the mantle, IW+4.6, 4 smaller planets | 6.1 to 6.4 | +2.0 to +2.3 % | +0.7 to +0.8 % |

**How we know the right answer.** We do not. This case measures how much the answer depends on a choice that no measurement decides. So it has no reference value and no plot.

**Why it matters.** Take the pressure of a planet with about 1 % of S in its mantle as uncertain by up to 20 %.

??? info "Test details"
    - Reference: none. The 2 other sets of constants are those of Svehla (1962), and his energy with the critical volume of Rau et al. (1973a).
    - Limit: 2 % in the total pressure. It is missed, so the test pins the 16 changes to 0.1 % and asserts that those with the constants of Svehla (1962) are above the limit.
    - Test id: `tests/test_real_gas_solve.py::test_constants_of_s2_miss_the_limit_of_2_percent`
    - Command: `pytest tests/test_real_gas_solve.py -k constants_of_s2`

## Volume of water up to 40 kbar { #volume-of-water }

**Why this check exists.** The equation has 15 constants and several powers. A slip in 1 of them can hide in a comparison of fugacities. A printed table of volumes shows it at once.

**What it tests.** The code computes the molar volume of H$_2$O at the 31 states of Table 6 of Zhang & Duan (2009), 983 to 1873 K and 8.5 to 40 kbar. Each must equal the printed value to 0.011 cm$^3$/mol, half of its last digit plus the reading of our curve.

**How we know the right answer.** The table holds the volumes that the authors computed with their own code, next to 31 measured ones. The first set tests the code. The second set tests the equation: on average it lies 1.5 % from the experiments.

**Why it matters.** These are the highest pressures at which anyone measured a gas of this model.

![Volume of water in CALLIOPE against the measured volume for 31 experiments](../assets/validation/real_gas_h2o_volume.svg#only-light){ width="80%" }
![Volume of water in CALLIOPE against the measured volume for 31 experiments](../assets/validation/real_gas_h2o_volume_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each circle is 1 experiment. A circle on the line means that the volume in CALLIOPE equals the measured one. The scatter is that of the experiments and of the equation. The test compares the volume in CALLIOPE with the printed one, which no eye could tell apart on this scale.

??? info "Test details"
    - Reference: Zhang & Duan (2009), Table 6.
    - Tolerance: 0.011 cm$^3$/mol against the printed volumes; mean difference from the experiments 0.015 ± 0.002.
    - Test id: `tests/test_real_gas.py::test_water_volumes_match_the_table_of_the_equation`
    - Command: `pytest tests/test_real_gas.py -k water_volumes`

## CO$_2$ in the model of Dixon et al. (1995) { #co2-dixon }

**Why this check exists.** The CO$_2$ solubility law of CALLIOPE comes from Dixon et al. (1995)[^cite-dixon1995], who used their own fugacities. If those differed from the ones here, the law would need other constants with a real gas.

**What it tests.** The fugacity of CO$_2$ at 1473 K (1200 °C) must agree to 0.10 in $\ln f$ with 7 values from 100 bar to 5 kbar. The largest difference is 0.063, at 5 kbar.

**How we know the right answer.** Table 5 of Dixon et al. (1995) prints them, from a modified Redlich-Kwong equation.

**Why it matters.** A law that takes these fugacities can keep its constants with the gas of this module. In a solve the CO$_2$ law [still takes the partial pressure](../Explanations/real_gas.md#solubility-laws).

![Difference in ln fugacity of CO2 from the values of Dixon et al. (1995) against pressure at 1473 K](../assets/validation/real_gas_co2_dixon.svg#only-light){ width="80%" }
![Difference in ln fugacity of CO2 from the values of Dixon et al. (1995) against pressure at 1473 K](../assets/validation/real_gas_co2_dixon_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each circle is 1 value of the table. The height is the natural logarithm of the fugacity in CALLIOPE over that of Dixon et al. (1995). A pass means that all circles lie between the dashed lines at ±0.10. The 2 models drift apart above 2 kbar.

??? info "Test details"
    - Reference: Dixon et al. (1995), Table 5.
    - Tolerance: 0.10 in $\ln f$. The ideal gas misses the value at 5 kbar by 1.15.
    - Test id: `tests/test_real_gas.py::test_co2_matches_the_model_of_dixon_1995`
    - Command: `pytest tests/test_real_gas.py -k dixon`

## H$_2$ in 2 parts of CALLIOPE { #h2-two-parts }

**Why this check exists.** The [law of H$_2$ in the melt](h2_melt.md) has its own fit of the fugacity of H$_2$. With a real gas both act in 1 solve, so they must agree.

**What it tests.** $\ln\varphi$ of H$_2$ from the fit and from this module at 1500, 2000, 3000 and 4000 K and 50 bar to 32 kbar, to 0.05.

**How we know the right answer.** Both rest on the densities of Chabrier et al. (2019)[^cite-chabrier2019], integrated in 2 separate ways. They take the split molecules from different data. This is a check of the integration and not of the table.

**Why it matters.** A difference would move H$_2$ between gas and melt for no physical reason.

![Difference in ln fugacity coefficient of H2 between the 2 parts of CALLIOPE against pressure at 1500 to 4000 K](../assets/validation/real_gas_h2_fit.svg#only-light){ width="80%" }
![Difference in ln fugacity coefficient of H2 between the 2 parts of CALLIOPE against pressure at 1500 to 4000 K](../assets/validation/real_gas_h2_fit_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each line is 1 temperature. The height is $\ln\varphi$ of H$_2$ in the gas minus that in the law of the melt. A pass means that all lines stay between the dashed lines at ±0.05. The largest difference is 0.024, at 4000 K.

??? info "Test details"
    - Reference: the fit of `calliope.h2_melt` (cross-check of 2 implementations).
    - Tolerance: 0.05 in $\ln\varphi$; the fit itself reaches more than 0.4 at each temperature.
    - Test id: `tests/test_real_gas.py::test_h2_agrees_with_the_fit_of_the_h2_solubility_law`
    - Command: `pytest tests/test_real_gas.py -k h2_agrees`

## Checks of the code without a reference value

These tests have no published source and so no plot. They run in the unit and smoke tiers.

- `tests/test_real_gas.py::test_pressures_sum_to_the_total_and_give_back_the_fugacities`: for 150 random mixtures the partial pressures times $\varphi$ give back the fugacities to a relative 1e-10.
- `tests/test_real_gas.py::test_fugacity_rises_with_pressure`: every fugacity rises with pressure at 80 random states, so the total pressure has 1 solution.
- `tests/test_real_gas.py::test_a_second_derivation_gives_the_same_coefficients`: $\ln\varphi$ of 6 gases at 7 states up to 800 kbar agrees to 1e-3 with a second derivation in a separate script.
- `tests/test_real_gas_solve.py::test_each_reaction_obeys_its_mass_action_law`: the 6 gases that form in the reactions have the fugacities of their equilibrium constants, for random fugacities, temperatures and oxygen offsets.
- `tests/test_real_gas_solve.py::test_the_melt_holds_what_the_laws_give_for_the_partial_pressures`: each dissolved mass is that of its law at the partial pressure and not at the fugacity.
- `tests/test_real_gas_solve.py::test_ideal_gas_is_the_default_with_the_same_numbers`: without the key and with `'ideal'` both solves give equal outputs.
- `tests/test_real_gas_solve.py::test_real_gas_closes_budgets_pressures_and_reactions`: each element closes to 1e-5, and the gas reactions hold for the fugacities and not for the pressures.
- `tests/test_real_gas_solve.py::test_oxygen_solve_gives_back_the_state_of_the_fixed_solve`: the mass of oxygen of a solved state leads back to that state at 27 and 58 kbar.

[^cite-chabrier2019]: G. Chabrier, S. Mazevet, F. Soubiran, *[A new equation of state for dense hydrogen-helium mixtures](https://doi.org/10.3847/1538-4357/aaf99f)*, The Astrophysical Journal, 872, 51, 2019. [SciX](https://scixplorer.org/abs/2019ApJ...872...51C/abstract).
[^cite-dixon1995]: J. E. Dixon, E. M. Stolper, J. R. Holloway, *[An experimental study of water and carbon dioxide solubilities in mid-ocean ridge basaltic liquids. Part I: Calibration and solubility models](https://doi.org/10.1093/oxfordjournals.petrology.a037267)*, Journal of Petrology, 36, 1607-1631, 1995. [SciX](https://scixplorer.org/abs/1995JPet...36.1607D/abstract).
[^cite-gao2016]: K. Gao, J. Wu, P. Zhang, E. W. Lemmon, *[A Helmholtz energy equation of state for sulfur dioxide](https://doi.org/10.1021/acs.jced.6b00195)*, Journal of Chemical & Engineering Data, 61, 2859-2872, 2016.
[^cite-gao2023]: K. Gao, J. Wu, I. H. Bell, A. H. Harvey, E. W. Lemmon, *[A reference equation of state with an associating term for the thermodynamic properties of ammonia](https://doi.org/10.1063/5.0128269)*, Journal of Physical and Chemical Reference Data, 52, 013102, 2023. [SciX](https://scixplorer.org/abs/2023JPCRD..52a3102G/abstract).
[^cite-hollandpowell1998]: T. J. B. Holland, R. Powell, *[An internally consistent thermodynamic data set for phases of petrological interest](https://doi.org/10.1111/j.1525-1314.1998.00140.x)*, Journal of Metamorphic Geology, 16, 309-343, 1998. [SciX](https://scixplorer.org/abs/1998JMetG..16..309H/abstract).
[^cite-leachman2009]: J. W. Leachman, R. T. Jacobsen, S. G. Penoncello, E. W. Lemmon, *[Fundamental equations of state for parahydrogen, normal hydrogen, and orthohydrogen](https://doi.org/10.1063/1.3160306)*, Journal of Physical and Chemical Reference Data, 38, 721-748, 2009. [SciX](https://scixplorer.org/abs/2009JPCRD..38..721L/abstract).
[^cite-lemmonspan2006]: E. W. Lemmon, R. Span, *[Short fundamental equations of state for 20 industrial fluids](https://doi.org/10.1021/je050186n)*, Journal of Chemical & Engineering Data, 51, 785-850, 2006.
[^cite-ortizvega2023]: D. O. Ortiz Vega, K. R. Hall, J. C. Holste, A. H. Harvey, E. W. Lemmon, *[An equation of state for the thermodynamic properties of helium](https://doi.org/10.6028/NIST.IR.8474)*, NIST Interagency Report 8474, 2023.
[^cite-rau1973a]: H. Rau, T. R. N. Kutty, J. R. F. Guedes de Carvalho, *[High temperature saturated vapour pressure of sulphur and the estimation of its critical quantities](https://doi.org/10.1016/s0021-9614(73)80089-8)*, The Journal of Chemical Thermodynamics, 5, 291-302, 1973.
[^cite-schmidtwagner1985]: R. Schmidt, W. Wagner, *[A new form of the equation of state for pure substances and its application to oxygen](https://doi.org/10.1016/0378-3812(85)87016-3)*, Fluid Phase Equilibria, 19, 175-200, 1985. [SciX](https://scixplorer.org/abs/1985FlPEq..19..175S/abstract).
[^cite-setzmannwagner1991]: U. Setzmann, W. Wagner, *[A new equation of state and tables of thermodynamic properties for methane covering the range from the melting line to 625 K at pressures up to 1000 MPa](https://doi.org/10.1063/1.555898)*, Journal of Physical and Chemical Reference Data, 20, 1061-1155, 1991. [SciX](https://scixplorer.org/abs/1991JPCRD..20.1061S/abstract).
[^cite-span2000]: R. Span, E. W. Lemmon, R. T. Jacobsen, W. Wagner, A. Yokozeki, *[A reference equation of state for the thermodynamic properties of nitrogen for temperatures from 63.151 to 1000 K and pressures to 2200 MPa](https://doi.org/10.1063/1.1349047)*, Journal of Physical and Chemical Reference Data, 29, 1361-1433, 2000. [SciX](https://scixplorer.org/abs/2000JPCRD..29.1361S/abstract).
[^cite-spanwagner1996]: R. Span, W. Wagner, *[A new equation of state for carbon dioxide covering the fluid region from the triple-point temperature to 1100 K at pressures up to 800 MPa](https://doi.org/10.1063/1.555991)*, Journal of Physical and Chemical Reference Data, 25, 1509-1596, 1996. [SciX](https://scixplorer.org/abs/1996JPCRD..25.1509S/abstract).
[^cite-svehla1962]: R. A. Svehla, *Estimated viscosities and thermal conductivities of gases at high temperatures*, NASA Technical Report R-132, 1962.
[^cite-tegeler1999]: C. Tegeler, R. Span, W. Wagner, *[A new equation of state for argon covering the fluid region for temperatures from the melting line to 700 K at pressures up to 1000 MPa](https://doi.org/10.1063/1.556037)*, Journal of Physical and Chemical Reference Data, 28, 779-850, 1999. [SciX](https://scixplorer.org/abs/1999JPCRD..28..779T/abstract).
[^cite-wagnerpruss2002]: W. Wagner, A. Pruß, *[The IAPWS formulation 1995 for the thermodynamic properties of ordinary water substance for general and scientific use](https://doi.org/10.1063/1.1461829)*, Journal of Physical and Chemical Reference Data, 31, 387-535, 2002. [SciX](https://scixplorer.org/abs/2002JPCRD..31..387W/abstract).
[^cite-zhangduan2009]: C. Zhang, Z. Duan, *[A model for C-O-H fluid in the Earth's mantle](https://doi.org/10.1016/j.gca.2009.01.021)*, Geochimica et Cosmochimica Acta, 73, 2089-2102, 2009. [SciX](https://scixplorer.org/abs/2009GeCoA..73.2089Z/abstract).
