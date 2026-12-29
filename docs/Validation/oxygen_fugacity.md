# Validation: oxygen fugacity (`src/calliope/oxygen_fugacity.py` and `iw_pressure.py`)

## What this page checks

The oxygen fugacity $f\mathrm{O_2}$ \[bar\] measures how oxidising the melt is, as an effective O$_2$ pressure.
This page checks the iron-wüstite (IW) buffer in CALLIOPE: the $f\mathrm{O_2}$ at which iron metal and wüstite (FeO) are in equilibrium. CALLIOPE gives the $f\mathrm{O_2}$ of a run as a shift $\Delta\mathrm{IW}$ from the buffer, in log10 units.
The first half checks the 3 published fits of `OxygenFugacity`: Hirschmann (2021)[^cite-hirschmann2021] (the default), Fischer et al. (2011)[^cite-fischer2011] and O'Neill & Eggins (2002)[^cite-oneilleggins2002]. The second half checks `sastre27` (`src/calliope/iw_pressure.py`), which extends the Hirschmann buffer above 100 GPa with the volume term of the Fe-FeO reaction.
Validation means that a test runs the code on a case where another source gives the right answer, and checks the result within a stated tolerance. If the buffer is wrong, every reaction with O$_2$ and every solubility law that depends on $f\mathrm{O_2}$ gets a wrong value.
Each case says why the check exists, what it tests, how we know the right answer and why it matters. A box "Test details" ends it.

**Terms used on this page.**

- **dex**: a difference in log10 units; 0.05 dex is a factor of $10^{0.05} \approx 1.12$.
- **Regression check**: a test that compares the code with a stored value, a result the code gave before. It fails when the result changes, but it does not show that the result is right.
- **Cross-check**: a comparison with a second published fit or a second code.
- **atmodeller**: an outgassing code that PROTEUS can use in place of CALLIOPE.
- **EOS (equation of state)**: the relation between the volume, the pressure and the temperature of a phase.
- **B1, B8, B2**: crystal structures of FeO. B1 is the rock-salt structure; B8 and B2 are stable at higher pressure.
- **Anchor pressure**: the pressure above which `sastre27` adds the volume term to the Hirschmann value.
- **C1 smoothstep**: a blend between 2 curves that keeps both the value and the slope continuous.
- **C2 smoothstep**: a blend that also keeps the curvature continuous.
- **fcc/bcc and hcp**: crystal structures of iron. fcc and bcc are the cubic phases at low pressure; hcp is the hexagonal phase at high pressure. The Hirschmann fit has one set of coefficients for each.
- **Ramp compression**: a laser experiment that compresses a sample in steps, so that it stays far below the temperature of a single shock.

## Fischer buffer against Table S2

**Why this check exists.** The `fischer` buffer is 2 numbers copied from a table. A wrong digit moves every $f\mathrm{O_2}$ that a run sets with this buffer, and no error message appears. For example, a constant of 6.94 in place of 6.44 is the buffer IW + 0.5.

**What it tests.** The test compares the code at 1 bar with the 0 GPa column of the table, at 16 temperatures from 1000 to 2500 K. Each value must lie 0.10 to 0.15 dex below the table. This difference must also be the same at all temperatures to 0.03 dex, which checks the slope in $1/T$. At 1000 K and at 2500 K the code must equal the polynomial of the table to $10^{-9}$ dex. Two temperatures fix both numbers, so this checks every digit of them.

**How we know the right answer.** Supplementary Table S2 of Fischer et al. (2011)[^cite-fischer2011] gives $\log_{10} f\mathrm{O_2}$ of the Fe-FeO buffer from 1000 to 2500 K and 0 to 200 GPa. The authors calculate the 1 bar curve from the JANAF tables of Chase (1998)[^cite-chase1998] and add the pressure integral of their Eq. 2.
The same table gives a polynomial, and the code uses its terms without pressure: $6.44059 - 28180.8/T$. The authors fitted the polynomial from 5 to 200 GPa, so it does not pass exactly through the 0 GPa column: the code lies 0.12 to 0.13 dex below it. The limits of 0.10 and 0.15 dex allow this known difference, and a constant that is wrong by 0.1 dex fails.

**Why it matters.** CALLIOPE uses this buffer when the input dictionary sets `fO2_model = 'fischer'`. The comparison of CALLIOPE with atmodeller uses it too ([cross-code comparison](../Explanations/cross_backend_comparison.md)).

![Difference of the 3 IW buffers from Table S2 of Fischer et al. against temperature, with the tolerance band](../assets/validation/oxygen_fugacity_fischer_table_s2.svg#only-light){ width="80%" }
![Difference of the 3 IW buffers from Table S2 of Fischer et al. against temperature, with the tolerance band](../assets/validation/oxygen_fugacity_fischer_table_s2_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The y-axis is $\log_{10} f\mathrm{O_2}$ of the code minus the table value, so the table itself is the row of circles at 0. The grey band is the accepted range, from -0.15 to -0.10 dex. A pass means that the solid line (`fischer`) lies in the band at every temperature and is almost flat. The other 2 buffers lie outside the band at each of the 16 temperatures of the table, so the test also catches a call that takes the wrong buffer.

**Known limit.** The case shows that the code repeats the published law. It does not show which of the 3 buffers is closest to nature.

??? info "Test details"
    - Reference: Fischer et al. (2011)[^cite-fischer2011], supplementary Table S2, column at 0 GPa.
    - Tolerance: code minus table between -0.15 and -0.10 dex at each temperature; spread of the difference below 0.03 dex; $6.44059 - 28180.8/T$ at 1000 K and at 2500 K to $10^{-9}$ dex. The O'Neill & Eggins buffer and the Hirschmann buffer must each differ from the table by more than 0.75 dex at one temperature or more.
    - Test id: `tests/test_oxygen_fugacity.py::test_oxygen_fugacity_fischer_matches_table_s2_of_fischer_2011_at_1_bar`
    - Command: `pytest tests/test_oxygen_fugacity.py -k fischer_matches_table_s2`
    - Companion test: `test_oxygen_fugacity_oneill_value_at_2000K_matches_published_fit` checks the O'Neill & Eggins (2002)[^cite-oneilleggins2002] buffer at 2000 K (-7.4078) against the free energy in their Table 6.

## Hirschmann buffer at 1473 K

**Why this check exists.** The Hirschmann fit is the default buffer of CALLIOPE. A change of its Table 1 coefficients that moves the value at 1473 K by more than 0.05 dex, a call at the wrong pressure, or a call that takes another fit gives the wrong default buffer, and this case catches each of them.

**What it tests.** At $T$ = 1473 K and 1 bar the code gives $\log_{10} f\mathrm{O_2}$ = -11.957. The test requires -11.94, with a tolerance of 0.05 dex. It also requires that the value differs by more than 0.2 dex from the Fischer value (-12.691) and from the O'Neill & Eggins value (-11.699). A call at 1 kbar must differ by more than 0.03 dex, so the test catches a call at the wrong pressure. The value must lie between -14 and -10.

**How we know the right answer.** Fig. 5 of Hirschmann (2021) shows the IW value at 1473 K and 1 bar at about -11.94. The value is read off the figure, so the tolerance is 0.05 dex.

**Why it matters.** Every solve that does not set `fO2_model` uses this buffer, so every $\Delta\mathrm{IW}$ of such a solve is relative to it.

![Log10 fO2 of the 3 IW buffers against temperature near 1473 K, with the figure value and the code values at 1473 K](../assets/validation/oxygen_fugacity_hirschmann_1473k.svg#only-light){ width="80%" }
![Log10 fO2 of the 3 IW buffers against temperature near 1473 K, with the figure value and the code values at 1473 K](../assets/validation/oxygen_fugacity_hirschmann_1473k_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The lines are the 3 buffers from `OxygenFugacity` at 1 bar and give context; the y-axis is $\log_{10} f\mathrm{O_2}$ in bar. The test asserts the marks at 1473 K. The circle is the Hirschmann code value, and the square with its error bar of 0.05 dex is the figure value. The lower cross (x) is the Fischer value and the upper cross (+) is the O'Neill & Eggins value. The triangle is the Hirschmann value at 1 kbar. A pass means that the circle lies inside the error bar and both crosses lie more than 0.2 dex from the circle. The circle must also equal the 1 bar value of the Hirschmann buffer to 1e-12. The triangle lies 0.04 dex above the circle and overlaps it at this scale; the test requires more than 0.03 dex. The square of the figure value sits behind the circle and the triangle.

**Known limit.** The reference value is read off a figure, so the case catches only changes larger than 0.05 dex.

??? info "Test details"
    - Reference: Hirschmann (2021)[^cite-hirschmann2021], Table 1 and Fig. 5.
    - Tolerance: 0.05 dex (value read from a figure); more than 0.2 dex from Fischer and from O'Neill & Eggins; more than 0.03 dex from the 1 kbar value.
    - Test id: `tests/test_oxygen_fugacity.py::test_oxygen_fugacity_hirschmann_value_at_1473K_matches_published_figure`
    - Command: `pytest tests/test_oxygen_fugacity.py -k hirschmann_value_at_1473K`
    - Companion test: `test_oxygen_fugacity_hirschmann_branches_continuous_at_fcc_hcp_boundary` checks the Table 1 coefficients another way. The fit has one branch for fcc/bcc iron and one for hcp iron, which meet at the boundary of Eq. 18. At 1000, 1500, 2000, 2500 and 3000 K the jump between them must be below 0.056 dex, twice the published maximum fit mismatch of 0.028 dex; the fit gives at most 0.0185 dex.

## Hirschmann buffer under pressure

**Why this check exists.** The Hirschmann fit has a pressure term. A slip between bar and GPa changes the pressure slope by a factor of $10^4$, and a wrong sign moves the buffer the wrong way under pressure.

**What it tests.** The test takes the change of $\log_{10} f\mathrm{O_2}$ from 1 bar to 1 GPa at 1200, 2000 and 3000 K. At each temperature this slope must differ by less than 15 % from the estimate $2\,\Delta V / (R\,T \ln 10)$, and it must be positive. Here $\Delta V$ \[m$^3$ mol$^{-1}$\] is the volume change of the solids in the reaction Fe + 1/2 O$_2$ = FeO, $R$ = 8.314 J mol$^{-1}$ K$^{-1}$ is the gas constant, and the slope is in dex per Pa; the test gives it in dex per GPa. The fit is 7.5 %, 8.2 % and 10.4 % above the estimate at the 3 temperatures.

**How we know the right answer.** In the reaction Fe + 1/2 O$_2$ = FeO, only the solids Fe and FeO change their volume with pressure in the free energy of the reaction, while O$_2$ enters through $f\mathrm{O_2}$. So $\log_{10} f\mathrm{O_2}$ changes with pressure as $2\,\Delta V / (R\,T \ln 10)$, where $\Delta V$ is the volume change of the solid phases and the factor 2 comes from the 1/2 O$_2$ (an analytical limit). $\Delta V = V(\mathrm{FeO}) - V(\mathrm{Fe})$, with $V(\mathrm{FeO})$ = 12.256 cm$^3$ mol$^{-1}$ from Hirschmann (2021) Appendix A and $V(\mathrm{Fe}) = 55.845/7.874$ cm$^3$ mol$^{-1}$ from the density of alpha iron. These volumes are at room temperature and leave out thermal expansion and the change of stoichiometry, so the test allows 15 %.

**Why it matters.** The solve evaluates every buffer at 1 bar, so that $\Delta\mathrm{IW}$ has one meaning. The pressure term gives the buffer at depth when a caller passes `P_bar` to `OxygenFugacity.hirschmann`, and this case checks that term.

![Ratio of the fitted pressure slope to the volume estimate at 3 temperatures, with the 15 percent band](../assets/validation/oxygen_fugacity_hirschmann_pressure_slope.svg#only-light){ width="80%" }
![Ratio of the fitted pressure slope to the volume estimate at 3 temperatures, with the 15 percent band](../assets/validation/oxygen_fugacity_hirschmann_pressure_slope_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each mark is the change of $\log_{10} f\mathrm{O_2}$ from 1 bar to 1 GPa divided by the estimate from $\Delta V$, at one of the 3 temperatures. The grey band is the tolerance of 15 % and the dotted line is a ratio of 1. A pass means that all 3 marks lie inside the band. They sit 7.5 % to 10.4 % above 1.

??? info "Test details"
    - Reference: analytical limit $d \log_{10} f\mathrm{O_2} / dP = 2\,\Delta V / (R\,T \ln 10)$; Hirschmann (2021) Appendix A for $V(\mathrm{FeO})$.
    - Tolerance: relative 0.15 at 1200, 2000 and 3000 K; slope positive.
    - Test id: `tests/test_oxygen_fugacity.py::test_oxygen_fugacity_hirschmann_low_pressure_slope_matches_volume_change`
    - Command: `pytest tests/test_oxygen_fugacity.py -k low_pressure_slope`

## The high-pressure buffer `sastre27`: summary of the cases

`sastre27` extends the Hirschmann buffer above its 100 GPa limit with the pressure term of Fe + 1/2 O$_2$ = FeO. The [explanation](../Explanations/oxygen_fugacity.md#the-iw-buffer-above-100-gpa-sastre27) gives the method. The cases below check, in this order:

1. [that `sastre27` leaves `hirschmann` and the solve unchanged](#sastre27-leaves-hirschmann-and-the-solve-unchanged);
2. [that the volume term continues the Hirschmann slope](#hirschmann-slope-and-the-volume-term-below-3000-k);
3. the [FeO](#feo-volumes-at-core-pressures) and [iron](#iron-volumes-from-paleos-against-other-data) volumes;
4. the [iron melting curve](#iron-melting-curve);
5. the [field of B1 FeO](#top-of-the-b1-feo-field) and its [error against B2 FeO](#b1-feo-against-b2-feo-data-above-300-gpa);
6. the [step that sets the hot anchor](#the-step-of-the-hirschmann-fit-at-75-gpa-above-4300-k);
7. the [continuity of the result](#continuity-and-monotonicity-of-sastre27).

## `sastre27` leaves `hirschmann` and the solve unchanged

**Why this check exists.** `sastre27` must not change any result of a run that uses `hirschmann`. A change in shared code could move `hirschmann` itself, or make a solve with `sastre27` differ from one with `hirschmann`.

**What it tests.** 4 exact identities of the code:

- `hirschmann` returns, bit for bit, a stored array of 110 of its values.
- A call of the object `OxygenFugacity('sastre27')(T, shift)`, which evaluates the buffer at 1 bar, gives the same value as `OxygenFugacity('hirschmann')(T, shift)`.
- `sastre27` equals `hirschmann` below its anchor pressure, outside the 4 GPa window of the fcc/hcp blend from 1000 K, also through `OxygenFugacity.sastre27(T, P_bar)`.
- A solve gives the same partial pressures with either buffer name.

**How we know the right answer.** The right answer is `hirschmann` itself: its stored array of 110 values, the call of `OxygenFugacity('hirschmann')` at 1 bar, and a solve with `fO2_model='hirschmann'`. A solve with `fO2_model='fischer'` must differ, which shows that the name reaches the solve.

**Why it matters.** A solve reads the buffer at 1 bar only, so with these identities the choice of `sastre27` changes no solve result.

These cases have no plot, because a bit-for-bit identity has nothing to draw.

??? info "Test details (identities)"
    - Reference: a stored array of `hirschmann` values (`tests/data/hirschmann_reference_values.json`).
    - Tolerance: bit for bit; the `fischer` guard: 1e-3 relative in the partial pressures, 1e-4 dex in the derived shift.
    - Test ids: `tests/test_iw_pressure.py::test_hirschmann_and_its_dispatcher_equal_the_stored_values`, `::test_sastre27_dispatcher_is_the_hirschmann_dispatcher_at_1_bar`, `::test_sastre27_equals_hirschmann_below_the_anchor_and_departs_above`, `::test_method_path_is_hirschmann_bit_for_bit_below_the_anchor`, `tests/test_iw_pressure_solve.py::test_a_solve_with_sastre27_equals_a_solve_with_hirschmann`
    - Command: `pytest tests/test_iw_pressure.py tests/test_iw_pressure_solve.py -k "stored_values or dispatcher_is or below_the_anchor or a_solve"`

## Hirschmann slope and the volume term below 3000 K

**Why this check exists.** At the anchor the buffer changes from the Hirschmann fit to the volume term. The two must describe the same reaction, or the anchor joins two different quantities.

**What it tests.** At 75 to 100 GPa and 1500 to 3000 K, the pressure slope of the fit must equal $2\,(V_\mathrm{FeO} - V_\mathrm{Fe}) / (R\,T \ln 10)$ with the solid volumes of Komabayashi (2014)[^cite-komabayashi2014] within 1 %. Guard: with liquid volumes the slope misses by more than 3 % at 3000 K.

**How we know the right answer.** Hirschmann (2021)[^cite-hirschmann2021] builds the fit from the Komabayashi (2014) volumes of solid Fe and FeO (p. 78), so in its calibrated range its slope is this volume term.

**Why it matters.** This shows that the volume term continues the fit in the same frame, the frame of solid Fe and FeO (IW), and not of the liquids (IW*, Hirschmann (2022)[^cite-hirschmann2022]).

![Ratio of the Hirschmann slope to the volume term with solid and with liquid volumes, at 3 temperatures](../assets/validation/iw_pressure_h21_slope_vs_k14.svg#only-light){ width="80%" }
![Ratio of the Hirschmann slope to the volume term with solid and with liquid volumes, at 3 temperatures](../assets/validation/iw_pressure_h21_slope_vs_k14_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each point is the slope of the fit divided by the volume term, at one pressure and temperature. Filled points use solid volumes and must lie in the 1 % band. Open squares use liquid volumes and lie 4 to 7 % below it.

??? info "Test details"
    - Reference: Hirschmann (2021) Table 1 and p. 78; Komabayashi (2014) Table 2.
    - Tolerance: relative 0.01; liquid guard at least 0.03 at 3000 K.
    - Test id: `tests/test_iw_pressure.py::test_hirschmann_slope_equals_the_komabayashi_solid_volume_term_below_3000_k`
    - Command: `pytest tests/test_iw_pressure.py -k komabayashi_solid_volume_term`

## FeO volumes at core pressures

**Why this check exists.** Above its anchor, `sastre27` takes the FeO volume from the equation of state (EOS) of Komabayashi (2014)[^cite-komabayashi2014]. A typing error in a parameter, or a missing thermal expansion, changes the volume and so the slope of the buffer.

**What it tests.** The volume of liquid FeO at 136 GPa and 4000 K and at 330 GPa and 5000 K, and the density of solid (B1) FeO at 330 GPa and 5000 K, against the values in the paper. Guards: the solid volume and a volume without thermal expansion must both miss the liquid value.

**How we know the right answer.** Table 3 of Komabayashi (2014) lists these volumes, and the paper gives 11.11 g/cm$^3$ for solid FeO at 330 GPa and 5000 K.

**Why it matters.** From 10 GPa above the anchor pressure (the width of the blend), the slope of $\log_{10} f\mathrm{O_2}$ in pressure is $2\,(V_\mathrm{FeO} - V_\mathrm{Fe}) / (R\,T \ln 10)$ in SI units, so an error in $V_\mathrm{FeO}$ moves $\log_{10} f\mathrm{O_2}$ by an amount that grows with depth.

![FeO volumes against pressure at 4000 and 5000 K with the 3 values of Komabayashi (2014)](../assets/validation/iw_pressure_feo_volumes_k14.svg#only-light){ width="80%" }
![FeO volumes against pressure at 4000 and 5000 K with the 3 values of Komabayashi (2014)](../assets/validation/iw_pressure_feo_volumes_k14_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Solid lines are liquid FeO and dashed lines solid FeO, at 4000 and 5000 K. The crosses are the 2 liquid volumes of the paper and the plus sign its solid density, as a volume. A pass means each mark sits on its curve within 0.005 cm$^3$/mol, too small to see.

??? info "Test details"
    - Reference: Komabayashi (2014) Table 3 (p. 4174) and p. 4173.
    - Tolerance: 0.005 cm$^3$/mol (half the printed digit); 0.006 g/cm$^3$ for the density.
    - Test id: `tests/test_iw_pressure.py::test_feo_volumes_match_komabayashi_2014_table_3`
    - Command: `pytest tests/test_iw_pressure.py -k komabayashi_2014_table_3`

## Iron volumes from PALEOS against other data

**Why this check exists.** The iron volume comes from a table of the PALEOS EOS. A table built from the wrong phase, the wrong units or a coarse grid gives a wrong volume.

**What it tests.** The solid (hcp) iron volume against Komabayashi (2014) from 70 to 350 GPa within 3 %, and against the ramp-compression isentrope of Smith et al. (2018)[^cite-smith2018] at 300 to 1400 GPa within 4 %. The liquid iron volume against Xie et al. (2025)[^cite-xie2025] at 136 to 330 GPa and 4000 to 6000 K within 4 %.

**How we know the right answer.** These are 3 independent sources: a thermodynamic database fitted to static experiments, a laser ramp-compression experiment, and molecular dynamics of liquid iron. Xie et al. (2025) state a largest deviation of 3.67 % from experiment.

**Why it matters.** $V_\mathrm{Fe}$ enters the term as directly as $V_\mathrm{FeO}$.

![Solid iron volume against pressure from PALEOS, Komabayashi (2014) and Smith et al. (2018), and liquid iron from PALEOS and Xie et al. (2025)](../assets/validation/iw_pressure_fe_volumes.svg#only-light){ width="100%" }
![Solid iron volume against pressure from PALEOS, Komabayashi (2014) and Smith et al. (2018), and liquid iron from PALEOS and Xie et al. (2025)](../assets/validation/iw_pressure_fe_volumes_dark.svg#only-dark){ width="100%" }

**How to read the plot.** Left: solid iron at 2000 K; the 3 lines must agree within the tolerances above. Right: liquid iron at 4000 and 6000 K; the lines are PALEOS and the points Xie et al. (2025). PALEOS is 1 to 2 % denser than Xie et al. here.

??? info "Test details"
    - Reference: Komabayashi (2014) Table 2; Smith et al. (2018) p. 453 (Vinet, 8.43 g/cm$^3$, 177.7 GPa, 5.64); Xie et al. (2025) Eq. 1-5 and Table 1.
    - Tolerance: 3 % (Komabayashi), 4 % (Smith et al.), 4 % (Xie et al.).
    - Test id: `tests/test_iw_pressure.py::test_paleos_iron_against_komabayashi_smith_and_xie`
    - Command: `pytest tests/test_iw_pressure.py -k komabayashi_smith_and_xie`

## Iron melting curve

**Why this check exists.** `sastre27` uses solid volumes below the iron melting curve and liquid volumes above it, with a blend over 200 K centred on the curve. A wrong curve puts the switch at the wrong pressure.

**What it tests.** The melting temperature $T_\mathrm{melt}$ at 330 GPa against the paper, and the whole curve against the curve of PALEOS (Attia et al. (2026)[^cite-attia2026]) stored with the iron table. Guard: the low-pressure branch of the curve misses the 330 GPa value by more than 100 K.

**How we know the right answer.** Anzellini et al. (2013)[^cite-anzellini2013] fit their melting points, measured to 205 GPa, with 2 Simon equations (a melting temperature that rises as a power of the pressure) and extrapolate to 6230 K at 330 GPa. PALEOS uses the same 2 equations.

**Why it matters.** The melting curve decides where the buffer changes from the solid to the liquid volume change.

![Iron melting temperature against pressure from Anzellini et al. (2013), with the PALEOS curve and the 330 GPa value](../assets/validation/iw_pressure_iron_melting.svg#only-light){ width="80%" }
![Iron melting temperature against pressure from Anzellini et al. (2013), with the PALEOS curve and the 330 GPa value](../assets/validation/iw_pressure_iron_melting_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The line is the curve in CALLIOPE, the circles are the PALEOS curve and the cross is 6230 K at 330 GPa. The shaded band is the pressure range of the experiments; above it the curve is an extrapolation. A pass means the circles and the cross lie on the line.

**Known limit.** Komabayashi (2014) gives an iron melting curve too (6380 K at 330 GPa). `sastre27` does not use it, because it takes the iron volumes from PALEOS and the melting curve of Anzellini et al. (2013), which PALEOS uses too, so no case checks that curve. FeO changes to liquid at this iron curve too, as the code has no FeO melting curve; where the 2 curves differ, solid FeO with liquid iron would give a lower slope, by 7.5 % at 100 GPa, 6.8 % at 136 GPa and 4.9 % at 330 GPa at the iron melting temperature.

??? info "Test details"
    - Reference: Anzellini et al. (2013) Eq. 2 and 3 and their 6230 K at 330 GPa; PALEOS `T_melt_Fe`.
    - Tolerance: 5 K at 330 GPa (the paper rounds to 10 K); relative 1e-12 against PALEOS.
    - Test id: `tests/test_iw_pressure.py::test_iron_melting_curve_matches_anzellini_2013_and_the_paleos_table`
    - Known-limit test: `tests/test_iw_pressure.py::test_solid_feo_would_lower_the_slope_where_the_2_melting_curves_differ`
    - Command: `pytest tests/test_iw_pressure.py -k "melting_curve_matches or solid_feo_would"`

## Top of the B1 FeO field

**Why this check exists.** The Komabayashi (2014) EOS that the volume term uses has only the B1 structure of solid FeO. Flag `FLAG_FEO_B1` marks the points where the term uses it outside the B1 field, so the boundary of that field must match the phases seen in experiments.

**What it tests.** `p_feo_b1_top` and bit 16 against the 18 heated points of Ozawa et al. (2010)[^cite-ozawa2010] Table 1, at 183 to 208 GPa and 2130 to 3800 K, each B1 or B8. Bit 16 is set at every B8 point and clear at every B1 point, except one B8 point at 206.1 GPa and 3270 K, 1.9 GPa below the line and inside its pressure error of 3.8 GPa. Guard: the rule $P > 255$ GPa misses all 9 B8 points. Two more tests pin the values of the line and the switch of the bit at the anchor in use and at the iron melting curve.

**How we know the right answer.** Ozawa et al. (2010) identified the structure by X-ray diffraction in a laser-heated diamond-anvil cell, with the pressure from the equation of state of hcp iron. They draw the B1/B8 line through these points with a slope of 63 ± 13 MPa/K from the triple point near 65 GPa and 1000 K (p. 161) and place it at 200 GPa and 3200 K; `p_feo_b1_top` gives 203.6 GPa there. Ozawa et al. (2011)[^cite-ozawa2011] found B2 FeO above 240 GPa at 4000 K and the B1, B2 and B8 phases together at 230 GPa and 3690 K, near the triple point. They derive the B1/B2 slope, -6.2 MPa/K, from the other 2 lines and state that the B1/B2 boundary is not tightly constrained.

**Why it matters.** Where bit 16 is set, the FeO volume of the term belongs to the wrong phase. Below 1556 K the B1/B8 line lies under the 100 GPa anchor, so every value above the anchor has bit 16 there.

![Pressure against temperature from 2000 to 6000 K: the top of the B1 FeO field, the B1/B8 and B1/B2 lines of Ozawa et al., the iron melting curve and the B1 and B8 observations of Ozawa et al. (2010)](../assets/validation/iw_pressure_feo_b1_field.svg#only-light){ width="80%" }
![Pressure against temperature from 2000 to 6000 K: the top of the B1 FeO field, the B1/B8 and B1/B2 lines of Ozawa et al., the iron melting curve and the B1 and B8 observations of Ozawa et al. (2010)](../assets/validation/iw_pressure_feo_b1_field_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The solid line is the top of the B1 field, the lower of the B1/B8 line (dashed) and the B1/B2 line (dotted). Bit 16 is set above it, left of the line 100 K (half of `DT_MELT`) above the iron melting curve (dash-dot). Filled points are B8 and open points B1, with their pressure errors; the cross is the triple point of Ozawa et al. (2011). Below 2000 K, outside the plot, the B1/B8 line falls to 65 GPa at 1000 K and stays there below 1000 K.

??? info "Test details"
    - Reference: Ozawa et al. (2010) Table 1 (p. 159), stored in `tests/validation/data/ozawa2010_feo_b1_b8.csv`; B1/B8 line p. 161; B1/B2 line Ozawa et al. (2011) p. 792.
    - Tolerance: each point on its side of the line, or within its stated pressure error of it.
    - Test ids: `tests/test_iw_pressure.py::test_bit_16_against_the_ozawa_2010_b1_and_b8_observations`, `::test_top_of_the_b1_feo_field_is_the_lower_of_the_ozawa_lines`, `::test_bit_16_marks_b1_feo_outside_its_field_where_the_volume_term_uses_it`
    - Command: `pytest tests/test_iw_pressure.py -k "ozawa or bit_16"`

## B1 FeO against B2 FeO data above 300 GPa

**Why this check exists.** At 357 to 664 GPa FeO is B2, not the B1 structure that the Komabayashi (2014) EOS describes ([previous case](#top-of-the-b1-feo-field)). `sastre27` still uses that EOS there (flag `FLAG_FEO_B1`), so the size of the error needs a number.

**What it tests.** The B1 FeO volume against the 6 measured B2 FeO volumes of Coppari et al. (2021)[^cite-coppari2021] at 357 to 664 GPa, at 2000, 4000 and 6000 K. Guard: a volume 5 % larger leaves the band.

**How we know the right answer.** Coppari et al. (2021) measured the B2 lattice with X-ray diffraction under ramp compression. The experiment gives no temperature; the paper bounds it to 2000 to 6000 K. The densities assume stoichiometric FeO, so they convert back to the measured volume per formula unit.

**Why it matters.** At 664 GPa the B1 volume is smaller than the data by 5 to 7 %, more than twice the stated density error. A smaller $V_\mathrm{FeO}$ gives a smaller volume change, so `sastre27` rises too slowly above 300 GPa. If the volume of the term followed a linear fit of the difference to the data, `sastre27` would rise by about 3.5 dex more at 2000 K, 1.1 dex more at 4000 K and 0.3 dex more at 6000 K between 300 and 664 GPa. Over that range `sastre27` rises by 36.3 dex at 2000 K, 18.4 dex at 4000 K and 12.4 dex at 6000 K.

![FeO volume against pressure from 300 to 720 GPa: Komabayashi (2014) B1 FeO at 3 temperatures and the B2 FeO data of Coppari et al. (2021)](../assets/validation/iw_pressure_feo_b2_coppari.svg#only-light){ width="80%" }
![FeO volume against pressure from 300 to 720 GPa: Komabayashi (2014) B1 FeO at 3 temperatures and the B2 FeO data of Coppari et al. (2021)](../assets/validation/iw_pressure_feo_b2_coppari_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The lines are the B1 FeO volume at 2000, 4000 and 6000 K, the points the B2 data with their pressure and density errors. A pass means every point lies within -8 % to +2 % of each line. The band is wide: it cannot tell B1 FeO from liquid FeO, or detect a missing thermal expansion.

??? info "Test details"
    - Reference: Coppari et al. (2021) Supplementary Table 3 (Supplementary Information p. 16), from the Dryad file `Coppari_Paper_ProcessedData.xlsx`[^cite-coppari2021data], stored in `tests/validation/data/coppari2021_b2_feo.csv`; temperature bounds p. 3; molar mass p. 4.
    - Tolerance: -8 % to +2 % in volume at each point; at 664 GPa the gap must exceed twice the stated density error.
    - Test ids: `tests/test_iw_pressure.py::test_komabayashi_b1_feo_against_coppari_b2_data_above_300_gpa`, `::test_the_b1_feo_bias_and_the_rise_that_the_docs_quote`
    - Command: `pytest tests/test_iw_pressure.py -k "coppari or b1_feo_bias"`

## The step of the Hirschmann fit at 75 GPa above 4300 K

**Why this check exists.** Above 4300 K the Hirschmann fit changes from its fcc/bcc branch to its hcp branch at 75 GPa, and the value has a step down there. With an anchor above 75 GPa, `sastre27` would have that step too. If a change of the fit, or of its held boundary, makes the step small, this check fails. The hot anchor then needs a new reason.

**What it tests.** At the step at 75 GPa `hirschmann` goes down by more than 0.1 dex at 5000 K and by more than 2 dex at 8000 K, and it grows from 5000 to 6500 to 8000 K. The steps are those of `hirschmann`; the same test also checks that the blends change `sastre27` by less than 0.3 dex.

**How we know the right answer.** There is no outside reference: the step is a property of the coded fit. The bounds only show that the step is too large to keep, so the hot anchor at 66.509 GPa lies below it.

**Why it matters.** It is the reason for the hot anchor ([explanation](../Explanations/oxygen_fugacity.md#anchor-and-blends)).

![The Hirschmann buffer from 50 to 150 GPa at 5 temperatures, with the step at its fcc/hcp boundary and the 2 anchor pressures](../assets/validation/iw_pressure_hirschmann_held_boundary_step.svg#only-light){ width="80%" }
![The Hirschmann buffer from 50 to 150 GPa at 5 temperatures, with the step at its fcc/hcp boundary and the 2 anchor pressures](../assets/validation/iw_pressure_hirschmann_held_boundary_step_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each line is `hirschmann` at one temperature from 50 to 150 GPa; the y-axis is $\log_{10} f\mathrm{O_2}$ in bar. The dotted vertical line is the hot anchor (66.509 GPa) and the dashed line the cold anchor (100 GPa). Above 4300 K each line has a step down at 75 GPa, right of the hot anchor. The test asserts the steps at 5000, 6500 and 8000 K; the 3000 and 4500 K lines are context.

**Known limit.** The Hirschmann fit is calibrated from 1000 to 3000 K. Above 3000 K its value at the hot anchor (66.509 GPa) is an extrapolation in temperature: $\log_{10} f\mathrm{O_2}$ = 8.18 at 3200 K, 7.92 at 4000 K and 8.22 at 6000 K (in bar). From 3200 K up every value of `sastre27` above the anchor starts from this value. From 3000 to 3200 K it is blended with the cold-anchor part, which is the Hirschmann fit, with its fcc/hcp step smoothed, up to 100 GPa. These values carry the flag `FLAG_T_EXTRAPOLATED`. A buffer that integrates the volume term of liquid Fe and FeO of Komabayashi (2014)[^cite-komabayashi2014] from 1 bar lies 1.0 dex below the anchor value at 6000 K, which is 63 % of its difference of 1.6 dex to `sastre27` at 300 GPa. This case tests the step, not the anchor value. The stored grid of the [continuity case](#continuity-and-monotonicity-of-sastre27) holds the `sastre27` values at the anchor at 3200 and 6000 K to a relative 1e-11; it detects a change, not a wrong value, and it has no 4000 K row.

??? info "Test details"
    - Reference: construction (the coded Hirschmann (2021) Table 1 branches and Eq. 18 held at 4300 K).
    - Tolerance: step below -0.1 dex at 5000 K and below -2 dex at 8000 K; step growing with T.
    - Test id: `tests/test_iw_pressure.py::test_blends_move_sastre27_little_and_the_held_boundary_step_grows_with_t`
    - Command: `pytest tests/test_iw_pressure.py -k blends_move`

## Continuity and monotonicity of `sastre27`

**Why this check exists.** Four smooth blends join the parts of the buffer: at the anchor pressure, between the two anchors in temperature, across the melting curve, and at the fcc/hcp boundary of the Hirschmann fit from 1000 K. A missing blend leaves a kink or a step that a solver or a plot would see.

**What it tests.** 4 groups of checks:

- **Blends.** At every edge of a blend the one-sided slopes agree to 1e-6 per GPa in pressure and to 1e-6 per K in temperature, on dense grids: both anchors and the tops of their blends, both edges of the fcc/hcp window and of the melting blend, the ends of the temperature blend, and the temperature (near 3162 K) where the fcc/hcp window leaves the hot anchor. Each blend has a check that fails without it.
- **Integral.** The integral of the slope equals an adaptive quadrature of the same slope to 1e-6 dex at 3 tested points, up to 1.3 TPa. The values that the explanation quotes are pinned.
- **Rise with pressure.** The buffer rises with pressure from the anchor to 4 TPa at every temperature from 1000 to 30000 K. The Hirschmann fit does not: its pressure slope turns negative at about 300 GPa at 1000 K and 120 GPa at 8428 K (see the [explanation](../Explanations/oxygen_fugacity.md#the-iw-buffer-above-100-gpa-sastre27)).
- **The fcc/hcp step.**
    - `sastre27` keeps the step of `hirschmann` at its fcc/hcp boundary bit for bit below 1000 K and has none from 1000 K; the same step above 4300 K, at 75 GPa, lies above the hot anchor (see the [previous case](#the-step-of-the-hirschmann-fit-at-75-gpa-above-4300-k)).
    - Compared with the same buffer without the blend, the blend changes it within 2.5 GPa of the boundary by at most 0.0090, 0.0093 and 0.0115 dex at 1000 to 2000, 2000 to 3000 and 3000 to 3200 K. It leaves a step in $T$ of at most 0.0090 dex at 1000 K.
    - Between 3000 and about 3162 K the part above the hot anchor starts from the value and the slope of the blend at the anchor. This moves every value above the anchor blend by one amount per temperature, at most 0.0127 dex, the largest change of the blend.
    - Outside the window and outside 3000 to 3162 K a stored grid fixes every value to 1e-11 relative.

The widths of the blends are a smoothing choice. The table gives the change of $\log_{10} f\mathrm{O_2}$ when a width differs from its default:

- `DP_ANCHOR`, `DT_MELT` and no blends at all: at 1230 GPa and 8428 K;
- `T_ANCHOR_BLEND`: inside its band, at 300 GPa and 3100 K;
- `DP_FCC_HCP`: the largest change over a grid of temperatures and pressures, including the points above the anchor blend.

| Width | Change of $\log_{10} f\mathrm{O_2}$ (dex) |
|---|---|
| `DP_ANCHOR` 5 or 20 GPa instead of 10 | -0.078 or +0.175 |
| `DT_MELT` 100 or 400 K instead of 200 | below 0.001 |
| `T_ANCHOR_BLEND` 100 or 400 K wide instead of 200, at 3100 K | +0.089 or -0.061 |
| `DP_FCC_HCP` 2 or 8 GPa instead of 4, at 1000 to 3000 K | up to 0.0056 or 0.0081 |
| `DP_FCC_HCP` 2 or 8 GPa instead of 4, at 3000 to 3400 K (the 8 GPa window acts up to 3350 K) | up to 0.0127 or 0.0226 |
| no blends at all | -0.151 |

**How we know the right answer.** These are properties of the construction: a blend with a C1 smoothstep is continuous in value and slope, one with a C2 smoothstep also in curvature, and $V_\mathrm{FeO} > V_\mathrm{Fe}$ below 4 TPa.

**Why it matters.** A profile of $\Delta\mathrm{IW}$ through a magma ocean must not jump because of the method.

![sastre27 against pressure at 3 temperatures with and without the blends, and the effect of the blends](../assets/validation/iw_pressure_sastre27_profiles.svg#only-light){ width="100%" }
![sastre27 against pressure at 3 temperatures with and without the blends, and the effect of the blends](../assets/validation/iw_pressure_sastre27_profiles_dark.svg#only-dark){ width="100%" }

**How to read the plot.** Left: `sastre27` (solid), the same without blends (dashed) and `hirschmann` (dotted) at 3 temperatures. Right: `sastre27` minus the version without blends. The blends change the buffer by less than 0.3 dex; the small wiggles near 200 GPa come from the version without blends, whose integrand jumps at the melting curve.

**Known limit.** Below 1000 K `sastre27` keeps the step of `hirschmann` at its fcc/hcp boundary (0.19 dex at 800 K, 1.5 dex at 300 K), where the values have the flag `FLAG_T_EXTRAPOLATED`, and at 1000 K it has a step in $T$ of at most 0.0090 dex near 19.9 GPa. Above 4 TPa the extrapolated FeO EOS becomes denser than iron and the buffer can fall with pressure; values there have the flag `FLAG_NOT_MONOTONIC`. A one-off comparison on random points, which no test repeats, gave agreement with the quadrature to 1e-7 dex below 1 TPa and to about 1e-5 dex near 10 TPa.

??? info "Test details"
    - Reference: construction (C1 and C2 smoothsteps); the sign of $V_\mathrm{FeO} - V_\mathrm{Fe}$.
    - Tolerance: slope jump below 1e-6 per GPa and per K on the scan grids (1e-5 per GPa and per K, 1e-4 per GPa at the melting curve, in the single-point checks); value jump in T below 1e-6; quadrature 1e-6 dex; value pins relative 1e-9; the step of `hirschmann` kept bit for bit below 1000 K and below 1e-5 dex over 2e-6 GPa from 1000 K; the changes of the fcc/hcp blend 2e-4 dex (offset 1e-4 dex); width table 5e-4 dex (the fcc/hcp rows 1e-4 dex, maxima over the grid); stored grid 1e-11 relative.
    - Test ids: `tests/test_iw_pressure.py::test_slope_continuous_across_the_anchor_blend_and_kinked_without_it`, `::test_value_and_temperature_slope_continuous_across_the_anchor_t_blend`, `::test_slope_continuous_across_the_melting_curve_blend`, `::test_sastre27_rises_with_pressure_to_4_tpa_and_is_flagged_above`, `::test_blends_move_sastre27_little_and_the_held_boundary_step_grows_with_t`, `::test_sastre27_values_at_the_documented_points_and_against_adaptive_quadrature`, `::test_no_slope_jump_in_p_at_any_blend_edge`, `::test_no_slope_jump_in_t_at_any_blend_edge`, `::test_the_hot_slope_match_leaves_values_outside_3000_to_3162_k_unchanged`, `::test_sastre27_keeps_the_fcc_hcp_step_below_1000_k_and_removes_it_above`, `::test_the_fcc_hcp_blend_changes_sastre27_by_the_documented_amounts`, `::test_anchor_and_blend_widths_are_the_documented_values`
    - Command: `pytest tests/test_iw_pressure.py -k "continuous or slope_jump or hot_slope_match or rises or blends_move or documented_points or fcc_hcp or blend_widths"`


## Default buffer

The default IW buffer of CALLIOPE is Hirschmann (2021), `DEFAULT_FO2_MODEL` in `src/calliope/oxygen_fugacity.py`. A test that pins an IW value must check it against the other buffers, so that a change of the default, or a config that silently selects another buffer, does not move the reference of the test. The Fischer case and the Hirschmann case at 1473 K check against both other buffers.

## Related code and pages

- `src/calliope/oxygen_fugacity.py` (`OxygenFugacity.hirschmann`, `OxygenFugacity.fischer`, `OxygenFugacity.oneill`): the 3 buffers at 1 bar; `OxygenFugacity.sastre27` is `hirschmann` at 1 bar and the high-pressure buffer below with a pressure. An inline comment in `OxygenFugacity.oneill` keeps the coded gas constant `8.31441` J mol$^{-1}$ K$^{-1}$; a change, for example to `constants.R_gas`, moves every IW value of this buffer.
- `src/calliope/iw_pressure.py` (`sastre27`, `sastre27_flags`) and `src/calliope/data/paleos_fe_volumes.npz`: the high-pressure buffer and its iron table.
- [Oxygen fugacity](../Explanations/oxygen_fugacity.md): the explanation page, with the observed values (Earth about IW+3.5, Mars about IW, Mercury IW-2.8 to IW-5.4) for the buffers.
- [Cross-code comparison](../Explanations/cross_backend_comparison.md): CALLIOPE with the Fischer buffer (passed as `fO2_model='fischer'` by the comparison script) against atmodeller with the Hirschmann buffer, with a difference of 0.72 dex at the Earth case, of which 0.60 dex is the buffer.

## References

[^cite-fischer2011]: R. A. Fischer, A. J. Campbell, G. A. Shofner, O. T. Lord, P. Dera, V. B. Prakapenka, *[Equation of state and phase diagram of FeO](https://doi.org/10.1016/j.epsl.2011.02.025)*, Earth and Planetary Science Letters, 304, 496-502, 2011. [SciX](https://scixplorer.org/abs/2011E%26PSL.304..496F/abstract).
[^cite-hirschmann2021]: M. M. Hirschmann, *[Iron-wüstite revisited: a revised calibration accounting for variable stoichiometry and the effects of pressure](https://doi.org/10.1016/j.gca.2021.08.039)*, Geochimica et Cosmochimica Acta, 313, 74-84, 2021. [SciX](https://scixplorer.org/abs/2021GeCoA.313...74H/abstract).
[^cite-oneilleggins2002]: H. St. C. O'Neill, S. M. Eggins, *[The effect of melt composition on trace element partitioning: an experimental investigation of the activity coefficients of FeO, NiO, CoO, MoO$_2$ and MoO$_3$ in silicate melts](https://doi.org/10.1016/S0009-2541(01)00414-4)*, Chemical Geology, 186, 151-181, 2002. [SciX](https://scixplorer.org/abs/2002ChGeo.186..151O/abstract). The IW expression of the code uses the free energy of Fe + 0.5 O$_2$ = FeO(liquid) in their Table 6, p. 163.
[^cite-chase1998]: M. W. Chase, *[NIST-JANAF Thermochemical Tables, 4th edition](https://janaf.nist.gov/)*, Journal of Physical and Chemical Reference Data Monograph 9, 1998.
[^cite-komabayashi2014]: T. Komabayashi, *[Thermodynamics of melting relations in the system Fe-FeO at high pressure: Implications for oxygen in the Earth's core](https://doi.org/10.1002/2014JB010980)*, Journal of Geophysical Research: Solid Earth, 119, 4164-4177, 2014. [SciX](https://scixplorer.org/abs/2014JGRB..119.4164K/abstract).
[^cite-anzellini2013]: S. Anzellini, A. Dewaele, M. Mezouar, P. Loubeyre, G. Morard, *[Melting of Iron at Earth’s Inner Core Boundary Based on Fast X-ray Diffraction](https://doi.org/10.1126/science.1233514)*, Science, 340, 464-466, 2013. [SciX](https://scixplorer.org/abs/2013Sci...340..464A/abstract).
[^cite-hirschmann2022]: M. M. Hirschmann, *[Magma oceans, iron and chromium redox, and the origin of comparatively oxidized planetary mantles](https://doi.org/10.1016/j.gca.2022.04.005)*, Geochimica et Cosmochimica Acta, 328, 221-241, 2022. [SciX](https://scixplorer.org/abs/2022GeCoA.328..221H/abstract).
[^cite-smith2018]: R. F. Smith, D. E. Fratanduono, D. G. Braun, T. S. Duffy, J. K. Wicks, P. M. Celliers, S. J. Ali, A. Fernandez-Pañella, R. G. Kraus, D. C. Swift, G. W. Collins, J. H. Eggert, *[Equation of state of iron under core conditions of large rocky exoplanets](https://doi.org/10.1038/s41550-018-0437-9)*, Nature Astronomy, 2, 452-458, 2018. [SciX](https://scixplorer.org/abs/2018NatAs...2..452S/abstract).
[^cite-xie2025]: M. Xie, J. Fu, A. B. Belonoshko, *[Equation of state and thermodynamic properties of liquid Fe-O in the Earth's outer core](https://doi.org/10.1016/j.gsf.2024.101847)*, Geoscience Frontiers, 16, 101847, 2025. [SciX](https://scixplorer.org/abs/2025GeoFr..1601847X/abstract).
[^cite-ozawa2010]: H. Ozawa, K. Hirose, S. Tateno, N. Sata, Y. Ohishi, *[Phase transition boundary between B1 and B8 structures of FeO up to 210 GPa](https://doi.org/10.1016/j.pepi.2009.11.005)*, Physics of the Earth and Planetary Interiors, 179, 157-163, 2010. [SciX](https://scixplorer.org/abs/2010PEPI..179..157O/abstract).
[^cite-ozawa2011]: H. Ozawa, F. Takahashi, K. Hirose, Y. Ohishi, N. Hirao, *[Phase transition of FeO and stratification in Earth’s outer core](https://doi.org/10.1126/science.1208265)*, Science, 334, 792-794, 2011. [SciX](https://scixplorer.org/abs/2011Sci...334..792O/abstract).
[^cite-coppari2021]: F. Coppari, R. F. Smith, J. Wang, M. Millot, D. Kim, J. R. Rygg, S. Hamel, J. H. Eggert, T. S. Duffy, *[Implications of the iron oxide phase transition on the interiors of rocky exoplanets](https://doi.org/10.1038/s41561-020-00684-y)*, Nature Geoscience, 14, 121-126, 2021. [SciX](https://scixplorer.org/abs/2021NatGe..14..121C/abstract).
[^cite-coppari2021data]: F. Coppari, R. Smith, J. Wang, M. Millot, D. Kim, R. Rygg, S. Hamel, J. Eggert, T. Duffy, *[Processed data file for article "Implications of the iron oxide phase transition on the interiors of rocky exoplanets"](https://doi.org/10.5061/dryad.pg4f4qrn8)*, Dryad, 2021.
[^cite-attia2026]: M. Attia, T. Lichtenberg, E. Jungová, M. Sastre, *[PALEOS: Multiphase equations of state and mass-radius relations for exoplanet interiors](https://doi.org/10.1051/0004-6361/202660790)*, Astronomy & Astrophysics, 713, A225, 2026. [SciX](https://scixplorer.org/abs/2026A%26A...713A.225A/abstract).
