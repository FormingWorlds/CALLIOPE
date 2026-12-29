# Validation: hydrogen in the melt

## What this page checks

This page checks how much molecular hydrogen (H$_2$) a silicate melt holds with the setting `'basalt_gilmore26'`, and what that does to a planet. The [explanation](../Explanations/h2_melt.md) derives the law.
Validation means that a test runs the code on a case where another source gives the right answer, and checks the result against a stated tolerance.
The sources are laboratory runs, first-principles simulations, the balance of mass and atmodeller, a second outgassing code.
If the law is wrong, a hydrogen-rich planet keeps the wrong amount of H$_2$ in its magma ocean, so its surface pressure and its oxygen fugacity are wrong.
Each case says why the check exists, what it tests, how we know the right answer and why it matters, and a box "Test details" ends it.

**Terms used on this page.**

- **ppmw** means parts per million by weight. For dissolved H$_2$ it is the mass of H$_2$ over the mass of dry melt, for the H of a planet the mass of H over the mass of the mantle.
- **dex** is a step of 1 in log10, so 0.01 dex is 2.3 %.
- The **IW offset** is the oxygen fugacity in log10 units from the iron-wüstite buffer.

## H$_2$ in basalt melt

**Why this check exists.** Laboratory runs are the only direct measure of H$_2$ in melt. The 2012 contents used without their correction are 8 times too high, and the repulsion constant of the simulations gives 1.5 times the measured content.

**What it tests.** The code computes the H$_2$ content at the pressure, temperature and H$_2$ pressure of 15 runs with basalt melt at 0.5 to 3 GPa and 1673 to 1723 K. The geometric mean of the ratio of measured to computed content must be 1, and no run may be off by more than a factor of 1.7.

**How we know the right answer.** Hirschmann et al. (2012)[^cite-hirschmann2012] measured 12 runs and Chaudhari et al. (2025)[^cite-chaudhari2025] 3. The older contents are corrected with the infrared calibration of Chaudhari et al. (2025), and all contents are converted from melt with its water to dry melt. One constant of the law, $A$, is fitted to these runs, so the mean of 1 checks the fit and the code, not the law. The fit does not set the scatter.

**Why it matters.** These runs fix the law for magma oceans that are about to freeze.

![Ratio of measured to computed H2 content for 15 basalt runs against pressure](../assets/validation/h2_melt_basalt.svg#only-light){ width="80%" }
![Ratio of measured to computed H2 content for 15 basalt runs against pressure](../assets/validation/h2_melt_basalt_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each mark is 1 run; its height is the measured content over that of the code. The solid line at 1 is perfect agreement. The dotted lines at 1.7 and 1/1.7 are the limits of the test. Every mark must lie between them; the test also checks the geometric mean and the scatter. They spread by about 30 %. This is the scatter of the experiments.

??? info "Test details"
    - Reference: Hirschmann et al. (2012), Tables 1 and 2, times 0.26/2.12; Chaudhari et al. (2025), Table 2; both divided by the mass share of dry melt.
    - Tolerance: geometric mean of the ratio 1.000 ± 0.005; standard deviation of ln(ratio) 0.294 ± 0.02; each run within a factor of 1.7.
    - Test id: `tests/test_h2_melt.py::test_basalt_measurements_scatter_around_the_law`
    - Command: `pytest tests/test_h2_melt.py -k basalt_measurements`

## H$_2$ at low pressure

**Why this check exists.** Below 2 GPa the law is an extension of CALLIOPE. A fugacity table that counts split H$_2$ molecules would give 4 times too little H$_2$ at 4000 K, and nothing else would look wrong.

**What it tests.** A trace of gas must follow Henry's law: the dissolved content over the pressure is the same from $10^{-6}$ to 10 bar. This ratio must be 0.0533 ppmw/bar at 1673 K, 0.841 at 3000 K and 2.019 at 4000 K.

**How we know the right answer.** A dilute gas that dissolves as whole molecules follows Henry's law, and the law here treats dissolved H$_2$ as molecular. The value at 1673 K follows from the basalt runs. A second derivation of the same equations, made without this code and with the contents per mass of wet melt, gave 0.0523, 0.822 and 2.03 ppmw/bar.

**Why it matters.** Most hot planets have less than 2 GPa of gas, so this part of the law acts on them.

![Dissolved H2 per bar against temperature at 1 bar and 1000 bar, with the pinned values](../assets/validation/h2_melt_low_pressure.svg#only-light){ width="80%" }
![Dissolved H2 per bar against temperature at 1 bar and 1000 bar, with the pinned values](../assets/validation/h2_melt_low_pressure_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The height is the dissolved content per bar of H$_2$, on a log axis. The lines are the code at 1 and 1000 bar. The squares are the values of the test, and a pass means that the solid line runs through them. The cross is the value with split molecules, which the test excludes. The 2 % tolerance is smaller than the squares.

??? info "Test details"
    - Reference: Henry's law (analytical limit); 0.0533 ppmw/bar at 1673 K from the 15 basalt runs.
    - Tolerance: ratio constant to 1 % from 1e-6 to 10 bar at 1400 to 5000 K; the 3 values to 2 %.
    - Test id: `tests/test_h2_melt.py::test_low_pressure_is_henrys_law`
    - Command: `pytest tests/test_h2_melt.py -k low_pressure`

## Where H$_2$ and melt mix fully

**Why this check exists.** Hot, deep melt and H$_2$ become 1 fluid. A wrong sign in the pressure term, or 2 exchanged constants, moves this boundary by hundreds of kelvin, and the melt then holds far too much or too little H$_2$.

**What it tests.** Under pure H$_2$ the melt must reach the H$_2$ fraction of 4 simulated phase pairs at most 150 K from the simulated temperature. For the pairs at 2.05 and 9.58 GPa the fraction itself must agree to 0.05. The pair at 1.65 GPa lies below 2 GPa, so it tests the extension of the law and not the coexistence of 2 fluids. The critical temperature must be 3500 K at 2 GPa and 2600 K at 10 GPa, to 50 K.

**How we know the right answer.** Gilmore & Stixrude (2026)[^cite-gilmore2026] simulated both fluids from first principles (Extended Data Table 1) and give the 2 critical temperatures in the text (p. 61).

**Why it matters.** The boundary sets the largest H$_2$ content of a magma ocean and, from 2 GPa up, the output `H2_miscible`.

![Temperature against H2 fraction of the melt at the pressures of 4 simulated pairs, with the pairs and 2 published critical temperatures](../assets/validation/h2_melt_phases.svg#only-light){ width="80%" }
![Temperature against H2 fraction of the melt at the pressures of 4 simulated pairs, with the pairs and 2 published critical temperatures](../assets/validation/h2_melt_phases_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each line is the H$_2$ fraction of melt under pure H$_2$ at the pressure of 1 simulated pair, and the mark of the same colour is that pair. The vertical bars are the 150 K of the test, the horizontal bars the ± 0.05 in the fraction. A pass means that each line crosses the vertical bar of its colour. The dotted lines are the published critical temperatures at 2 and 10 GPa.

**Known limit.** The pair at 5.14 GPa and 3000 K has a fraction of 0.587, and the code gives 0.39 there. The curve is flat near its top, so a shift of 131 K closes this gap.

??? info "Test details"
    - Reference: Gilmore & Stixrude (2026), Extended Data Table 1 and p. 61.
    - Tolerance: 150 K for the 4 pairs; 0.05 in the fraction at 2.05 and 9.58 GPa; 50 K for the critical temperatures.
    - Test id: `tests/test_h2_melt.py::test_simulated_phases_lie_on_the_coexistence_curve`
    - Command: `pytest tests/test_h2_melt.py -k simulated_phases`

## Where gas and melt are 1 fluid

**Why this check exists.** The output `H2_miscible` says where the split into gas and melt is only a convention. The simulated law covers 2 to 10 GPa, and CALLIOPE extends the rule to lower pressure. A limit at 2 GPa alone misses hot H$_2$-rich planets. The temperature alone marks planets that have a surface.

**What it tests.** The code computes the flag for a melt under pure H$_2$ at the pressure and temperature of 14 simulations. This compares pressure and temperature only: in the 10 runs that ended as 1 fluid, the melt under pure H$_2$ holds more H$_2$ than the box of the simulation. The flag must be 1 for the 10 runs that ended as 1 fluid and 0 for the 4 runs that ended as 2 fluids. It must also hold with each pressure moved up and down by its published error.

**How we know the right answer.** Gilmore & Stixrude (2026)[^cite-gilmore2026] list the state at the end of each run in Extended Data Table 1. 5 of the 14 runs lie between 1.41 and 1.89 GPa, so they also test the extension below 2 GPa.

**Why it matters.** Where the flag is 1, only the total mass of H has a meaning, not its split. A wrong flag makes a user trust or reject the wrong states of a hydrogen-rich planet.

![Temperature against pressure with the line above which the code has 1 fluid under pure H2, and 14 simulations that ended as 1 or 2 fluids](../assets/validation/h2_melt_one_fluid.svg#only-light){ width="80%" }
![Temperature against pressure with the line above which the code has 1 fluid under pure H2, and 14 simulations that ended as 1 or 2 fluids](../assets/validation/h2_melt_one_fluid_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Above the line, the code has 1 fluid under pure H$_2$. The solid part is the critical temperature, and the dashed part is the extension below 2 GPa. Filled circles are runs that ended as 1 fluid, open squares runs that ended as 2. The bars are the published errors of the pressure. A pass means that each circle lies above the line and each square below it.

**Known limit.** The 4 runs with 1 fluid below 2 GPa have an H$_2$ fraction of 0.46 to 0.57 in the whole box. For a melt with this fraction, which a mixed gas can give, the flag is 0, so the rule misses these 4. A second test holds this limit, and the flag of 1 for the 6 runs with 1 fluid above 2 GPa. The runs at 6000 and 8000 K lie above the 5000 K where the fit of the fugacity ends.

??? info "Test details"
    - Reference: Gilmore & Stixrude (2026), Extended Data Table 1.
    - Tolerance: none; all 14 flags agree, at the pressure and at the pressure plus and minus its error.
    - Test id: `tests/test_h2_melt.py::test_1_fluid_where_the_simulations_end_with_1`; the known limit in `test_the_flag_misses_1_fluid_below_2_gpa_at_the_h2_content_of_the_simulations`
    - Command: `pytest tests/test_h2_melt.py -k simulations`

## Fugacity of molecular H$_2$

**Why this check exists.** Dense H$_2$ pushes into the melt more strongly than an ideal gas. The code uses a fit with 5 numbers for this. A wrong coefficient, or a fit that still contains split molecules, changes the H$_2$ content below 2 GPa.

**What it tests.** The fit is compared at 72 states, 1400 to 5000 K and 50 to 32 000 bar, with the published equation of state, after the split molecules are taken out of it.

**How we know the right answer.** The table of Chabrier & Debras (2021)[^cite-chabrier2021] comes from atmodeller. The share of split molecules follows from the thermodynamic data of H and H$_2$ in atmodeller. CALLIOPE uses neither at run time.

**Why it matters.** At 1673 K and 2 GPa the fugacity is about 5 times the pressure.

![Fugacity over pressure of H2 against pressure at 1400, 2000, 3000 and 5000 K, fit and table](../assets/validation/h2_melt_fugacity.svg#only-light){ width="80%" }
![Fugacity over pressure of H2 against pressure at 1400, 2000, 3000 and 5000 K, fit and table](../assets/validation/h2_melt_fugacity_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The height is the fugacity over the pressure, so 1 is an ideal gas. Lines are the fit of the code and dots the corrected table, for 4 of the 8 temperatures of the test. A pass means that the dots lie on the lines to 5 %, about the size of a dot.

??? info "Test details"
    - Reference: Chabrier & Debras (2021) as `H2_chabrier21` in atmodeller, times the H$_2$ share at 1 bar divided by the share at the test pressure, both from the NASA Glenn data (cross-code check).
    - Tolerance: 0.05 in ln(fugacity/pressure).
    - Test id: `tests/test_cross_code_h2_melt.py::test_fugacity_fit_matches_the_equation_of_state_without_dissociation`
    - Command: `pytest tests/test_cross_code_h2_melt.py -k fugacity` (needs atmodeller)

## Cooling of 128 planets { #cooling-of-128-planets }

**Why this check exists.** A new gas in the melt can break the solve in 2 ways: the search finds no state, or an element no longer adds up because H$_2$ is missing in the H of the melt.

**What it tests.** 128 random planets of 0.7 to 10 Earth masses hold 10 to 40 000 ppmw of H. Each starts at 2173 K, heats to 4000 K and cools to 1500 K while its mantle freezes, 8 steps in all. Every step must end, with the law and without it, and H, C, N, S and O must add up to their budgets.

**How we know the right answer.** Conservation of mass fixes the sums. The sign of the effect is known for the median: H$_2$ in the melt is missing in the gas, so the median pressure of the hydrogen-rich planets must fall. Single planets can differ, because the new oxygen fugacity can drive N, S or O out of the melt. The 2 pinned medians (-39 % at 4000 K, -12 % at 2173 K) are results of the code, so that part is a regression check.

**Why it matters.** A planet that fails in 1 step stops a PROTEUS run.

![Surface pressure with the law over without it for 128 planets at 8 temperatures](../assets/validation/h2_melt_planets.svg#only-light){ width="80%" }
![Surface pressure with the law over without it for 128 planets at 8 temperatures](../assets/validation/h2_melt_planets_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Time runs from left to right: each position is 1 step with its temperature. The height is the surface pressure with the law over that without it. Marks are medians and bars hold 90 % of the planets. Circles are planets with more than 1 kbar of H$_2$ in the run without the law, squares the others. The test asserts that the circles lie below the dotted line at 1.

??? info "Test details"
    - Reference: conservation of mass (analytical); the 2 medians are stored results.
    - Tolerance: every element closes to 1.05e-5; no solve lost; the dissolved H$_2$ is that of the law; median change -0.39 ± 0.03 at 4000 K and -0.12 ± 0.02 at 2173 K.
    - Test id: `tests/test_h2_planets.py::test_every_planet_cools_with_the_law_as_without_it`
    - Command: `pytest tests/test_h2_planets.py` (about 1 minute)

## H$_2$ in the melt against atmodeller

**Why this check exists.** CALLIOPE adds the dissolved H$_2$ to its own mass balance. A slip there, for example H$_2$ counted per mole in place of per mass, can still give a closed balance with wrong pressures.

**What it tests.** 240 planets of H and O are solved by CALLIOPE and by atmodeller, with the same H$_2$ and H$_2$O laws. CALLIOPE also gets a trace of C, N and S, 10$^9$ kg of each. They cover 0.7 to 10 Earth masses, 10 to 40 000 ppmw of H, IW-6 to IW+6 and 1673 to 4000 K. In both codes the contents count per mass of dry melt, and gas and melt together hold the given H and O. No planet is left out, and dissolved H$_2$ and the IW offset must agree on each.

**How we know the right answer.** atmodeller has its own thermodynamic data, mass balance and solver. The test gives it the H$_2$ law in a second form that finds the root and its slope in another way.

**Why it matters.** PROTEUS can use either code, and a planet must not depend on that choice.

![Largest difference of dissolved H2 and of the IW offset between the codes against the dissolved gas content of the melt](../assets/validation/h2_melt_atmodeller.svg#only-light){ width="80%" }
![Largest difference of dissolved H2 and of the IW offset between the codes against the dissolved gas content of the melt](../assets/validation/h2_melt_atmodeller_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The horizontal axis is the mass of dissolved H$_2$ and H$_2$O over the mass of dry melt. Each mark is the largest difference of all planets in that range, circles for dissolved H$_2$ and squares for the offset. The dashed lines are the limits of the test in the same colour. A pass means that every mark lies below its line.

**Known limit.** The codes differ by up to 0.004 dex in dissolved H$_2$ and 0.008 dex in the offset. This is the thermodynamic data and not the melt. The equilibrium constants of the 2 codes for the reaction of H$_2$ and O$_2$ to H$_2$O differ by up to 0.004 dex, the offset changes by twice this, and the difference does not grow with the dissolved mass.

??? info "Test details"
    - Reference: atmodeller (cross-code check).
    - Tolerance: 0.006 dex in dissolved H$_2$ and 0.012 dex in the offset, on each of the 240 planets.
    - Test id: `tests/test_cross_code_h2_melt.py::test_h_and_o_planets_agree_with_atmodeller`
    - Command: `pytest tests/test_cross_code_h2_melt.py -k planets` (needs atmodeller)

## Checks of the code without a reference value

These tests have no outside source and so no plot. They run in the unit and smoke tiers.

- `tests/test_h2_melt.py::test_fraction_equals_a_separate_root_search`: the fast root and the coexistence line equal a slow search of the same equations to a relative 1e-6.
- `tests/test_h2_melt.py::test_content_equals_a_40_digit_solution_of_the_equations`: the content at 5 states equals, to a relative 1e-6, a solution of the equations with 40 digits that shares no code with CALLIOPE.
- `tests/test_h2_melt.py::test_mass_beside_the_critical_point_and_beside_the_end_of_the_continuation`: the dissolved mass, which reacts to the largest activity far more than the fraction does, equals the slow search too.
- `tests/test_h2_melt.py::test_no_jump_at_the_critical_temperature_or_at_2_gpa`: the H$_2$ fraction has no jump where 2 parts of the law meet.
- `tests/test_h2_solve.py::test_without_a_law_every_output_is_that_of_the_code_without_h2_laws`: with `'none'` or no key, both solves reproduce the stored cases of version 26.12.12, which has no H$_2$ law. The stored cases use the current [CO law](../Explanations/solubility.md#co-law) and the current [water law](../Explanations/solubility.md#per-species-inventory).

[^cite-chabrier2021]: G. Chabrier, F. Debras, *[A new equation of state for dense hydrogen-helium mixtures. II. Taking into account hydrogen-helium interactions](https://doi.org/10.3847/1538-4357/abfc48)*, The Astrophysical Journal, 917, 4, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...917....4C/abstract).
[^cite-chaudhari2025]: A. Chaudhari, M. Masotta, S. Shcheka, H. Keppler, *[The solubility of molecular hydrogen in silicate melts and the origin of hydrogen in the interiors of terrestrial planets](https://doi.org/10.1007/s00410-025-02272-y)*, Contributions to Mineralogy and Petrology, 180, 84, 2025.
[^cite-gilmore2026]: T. Gilmore, L. Stixrude, *[Core-envelope miscibility in sub-Neptunes and super-Earths](https://doi.org/10.1038/s41586-025-09970-4)*, Nature, 650, 60-64, 2026.
[^cite-hirschmann2012]: M. M. Hirschmann, A. C. Withers, P. Ardia, N. T. Foley, *[Solubility of molecular hydrogen in silicate melts and consequences for volatile evolution of terrestrial planets](https://doi.org/10.1016/j.epsl.2012.06.031)*, Earth and Planetary Science Letters, 345-348, 38-48, 2012. [SciX](https://scixplorer.org/abs/2012E%26PSL.345...38H/abstract).
