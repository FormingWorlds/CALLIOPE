# Validation: O and Si exchange in the core split

## What this page checks

This page checks how the [core and mantle split](../Explanations/core_split.md) moves O and Si from the silicate into the metal.
With `exchange` on, the metal takes O, Si or both from the FeO and the SiO2 of the silicate, and both reservoirs change until the exchange law of each of these elements holds ([O and Si exchange](../Explanations/core_split_exchange.md)).
Validation here means that we run the code on a case where another source gives the right answer, and check that the code gives that answer within a stated tolerance.
The right answer comes from a polynomial that follows from mass balance, from the open form of the same law, or from a published table.
If this part of the code is wrong, the core gets the wrong O and Si, and the mantle the wrong FeO and the wrong redox state $\Delta\mathrm{IW}$.
Each case below says why the check exists, what it tests, how we know the right answer and why it matters; the box "Test details" gives the reference, the tolerance, the test id and the command.
The last case, the single stage of Siebert et al. (2012), is a report case: its test checks that the ledgers close to 1e-12 and that the end state stays on one side of the values of Siebert et al. (2012), end FeO above 8 wt% and dIW above IW-2.3, with no match to them as the right answer; it records how the closed balance differs from a published model.

**Terms used on this page.**

- $K_\mathrm{D}$, the exchange coefficient of Fischer et al. (2015)[^cite-fischer2015], p. 182: $K_\mathrm{D}(\mathrm{O}) = x_\mathrm{Fe}\,x_\mathrm{O}/X_\mathrm{FeO}$ and $K_\mathrm{D}(\mathrm{Si}) = x_\mathrm{Si}\,X_\mathrm{FeO}^2/(X_\mathrm{SiO_2}\,x_\mathrm{Fe}^2)$.
- $x$, a mole fraction in the metal; $X$, a mole fraction in the silicate, with one mole per mole of cations (the single-cation basis).
- $\Delta\mathrm{IW}$, the oxygen fugacity relative to the iron-wüstite (IW) buffer, $2\log_{10}(X_\mathrm{FeO}/x_\mathrm{Fe})$.
- KLB1, the peridotite silicate that CALLIOPE uses by default (8.1 wt% FeO).
- $N_0$, $F_0$, $S_0$, $U_0$: the start moles of Fe in the metal, and of FeO, SiO2 and cation units in the silicate.
- Closed balance: Fe, O and Si move only between the metal and the silicate, so the total of each stays the same.
- Open form: the O law solved for $x_\mathrm{O}$ with the silicate FeO held at its start value, $x_\mathrm{O} = K_\mathrm{D}\,X_\mathrm{FeO}/x_\mathrm{Fe}$, which is $K_\mathrm{D}\,10^{\Delta\mathrm{IW}/2}$. The O case takes $x_\mathrm{Fe} = 1$ (the start metal); the large-silicate case takes the $x_\mathrm{Fe}$ of the end metal.

All cases use the metal and silicate masses of an Earth-mass planet with a core mass fraction of 0.325.

## O moved by the O exchange alone

**Why this check exists.** The O reaction FeO = Fe + O takes FeO out of the silicate. A code that does not draw the FeO down, or that counts the Fe of the reaction wrongly, puts too much O into the metal.

**What it tests.** A pure Fe metal on the KLB1 silicate, with the O reaction only, for $\log_{10} K_\mathrm{D}(\mathrm{O})$ from -2 to 1 and at the value of Fischer et al. (2015)[^cite-fischer2015] at 60 GPa and 4000 K. With $n$ the moles of O that move, the metal holds $N_0 + n$ moles of Fe and $n$ of O, and the silicate $F_0 - n$ moles of FeO in $U_0 - n$ cation units. The law $K_\mathrm{D}(\mathrm{O})$ then gives one cubic in $n$:

$$
n\,(N_0 + n)\,(U_0 - n) = K_\mathrm{D}\,(F_0 - n)\,(N_0 + 2n)^2 .
$$

**How we know the right answer.** The cubic follows from the mass balance of Fe and O alone. The test solves it with numpy, independently of the solver in CALLIOPE, and compares the moved O.

**Why it matters.** The O of the metal sets part of the light-element budget of the core and the FeO left in the mantle.

![Metal O mole fraction against log10 K_D(O): balance points on the cubic, the open form above](../assets/validation/core_split_exchange_o_cubic.svg#only-light){ width="80%" }
![Metal O mole fraction against log10 K_D(O): balance points on the cubic, the open form above](../assets/validation/core_split_exchange_o_cubic_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The x-axis is $\log_{10} K_\mathrm{D}(\mathrm{O})$ and the y-axis the O mole fraction of the metal, on a log scale. The line is the root of the cubic and the round points are the balance of CALLIOPE. The dashed line is the open form at the start state: start silicate FeO and pure Fe metal. The square is the Fischer et al. (2015) value at 60 GPa and 4000 K. A pass means that the points lie on the line and below the dashed line.

??? info "Test details"
    - Reference: the cubic above, from the mass balance of Fe and O and $K_\mathrm{D}(\mathrm{O})$ of Fischer et al. (2015), p. 182.
    - Tolerance: relative 1e-12 for the moved O; Fe, O and Si close to 1e-14 of their start; the open form lies above the balance at every $K_\mathrm{D}$, and more than 20 % above it at the Fischer et al. (2015) value.
    - Test id: `tests/test_core_split_exchange.py::test_o_only_balance_is_the_root_of_its_cubic` (unit tier)
    - Command: `pytest tests/test_core_split_exchange.py -k cubic`

## Si moved by the Si exchange alone

**Why this check exists.** The Si reaction SiO2 + 2 Fe = Si + 2 FeO (Rubie et al. (2015)[^cite-rubie2015], Eq. 6, p. 93) makes 2 FeO for each Si that enters the metal. A code that takes 1 Fe and makes 1 FeO per Si, in place of 2, gets a wrong Si content and a mantle that is too reduced.

**What it tests.** A pure Fe metal on the KLB1 silicate, with the Si reaction only, for $\log_{10} K_\mathrm{D}(\mathrm{Si})$ from -4 to 0 and at the Fischer et al. (2015)[^cite-fischer2015] value at 60 GPa and 4000 K. With $s$ the moles of Si that move and $S_0$ the start moles of SiO2, the law gives one quartic in $s$:

$$
s\,(F_0 + 2s)^2\,(N_0 - s) = K_\mathrm{D}\,(S_0 - s)\,(U_0 + s)\,(N_0 - 2s)^2 .
$$

The test also checks that the end FeO is above the start FeO, and that a reaction with 1 Fe per Si moves the root by more than 1 %.

**How we know the right answer.** The quartic follows from the mass balance of Fe, O and Si alone. The test solves it with numpy, independently of the solver in CALLIOPE.

**Why it matters.** The Si reaction is the step that oxidises the mantle during core formation: it adds FeO to the silicate and raises $\Delta\mathrm{IW}$.

![Metal Si mole fraction against log10 K_D(Si): balance points on the quartic, the reaction with 1 Fe per Si above it up to log10 K_D(Si) of -0.097 and below it from there to 0](../assets/validation/core_split_exchange_si_quartic.svg#only-light){ width="80%" }
![Metal Si mole fraction against log10 K_D(Si): balance points on the quartic, the reaction with 1 Fe per Si above it up to log10 K_D(Si) of -0.097 and below it from there to 0](../assets/validation/core_split_exchange_si_quartic_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The x-axis is $\log_{10} K_\mathrm{D}(\mathrm{Si})$ and the y-axis the Si mole fraction of the metal, on a log scale. The line is the root of the quartic and the round points are the balance of CALLIOPE. The dashed line is the Si mole fraction of a reaction with 1 Fe per Si, shown for contrast: it lies above the quartic up to $\log_{10} K_\mathrm{D}(\mathrm{Si}) = -0.097$ and below it from there to 0. The square is the Fischer et al. (2015) value at 60 GPa and 4000 K. A pass means that the points lie on the line.

??? info "Test details"
    - Reference: the quartic above, from the mass balance of Fe, O and Si, Eq. 6 of Rubie et al. (2015) and $K_\mathrm{D}(\mathrm{Si})$ of Fischer et al. (2015), p. 182.
    - Tolerance: relative 1e-12 for the moved Si; Fe, O and Si close to 1e-14 of their start; the reaction with 1 Fe per Si differs by more than 1 % at every $K_\mathrm{D}$.
    - Test id: `tests/test_core_split_exchange.py::test_si_only_balance_is_the_root_of_its_quartic` (unit tier)
    - Command: `pytest tests/test_core_split_exchange.py -k quartic`

## A very large silicate gives the open form

**Why this check exists.** A silicate much larger than the metal hardly loses FeO, so the closed balance must tend to the open form of the same law, the form the [metal reservoir](metal.md) uses. A closed balance that does not tend to it uses another definition of $K_\mathrm{D}$ or of $\Delta\mathrm{IW}$.

**What it tests.** The O reaction alone at $\log_{10} K_\mathrm{D}(\mathrm{O})$ of Fischer et al. (2015)[^cite-fischer2015] at 60 GPa and 4000 K. The silicate is 1 to $10^6$ times its Earth-like size. At each size the test compares the metal O with the open form $x_\mathrm{O} = K_\mathrm{D}\,10^{\Delta\mathrm{IW}/2}$ at the start silicate FeO. It also checks that the returned state meets `calliope.metal.exchange_metal` at its own $\Delta\mathrm{IW}$.

**How we know the right answer.** As the silicate grows, the FeO that the metal takes is a smaller part of it. The gap to the open form must then fall as 1 / size.

**Why it matters.** The split and the metal reservoir use the same law. This case shows that the 2 forms agree where they must.

![Gap between the closed balance and the open form against the silicate size, on a line of slope -1](../assets/validation/core_split_exchange_open_limit.svg#only-light){ width="80%" }
![Gap between the closed balance and the open form against the silicate size, on a line of slope -1](../assets/validation/core_split_exchange_open_limit_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The x-axis is the silicate size relative to the Earth-like silicate and the y-axis the relative gap between the metal O of the balance and of the open form, both on log scales. The points are the balance and the dashed line has slope -1. A pass means that the points fall on the line from a size of 100 on.

??? info "Test details"
    - Reference: the open form of the O law at the start silicate FeO (analytical limit).
    - Tolerance: the gap falls at every step; the slope per decade is -1 within 0.05 from a size of 100 on; the gap is above 1 % at the Earth-like size and below 1e-6 at $10^6$; the returned state meets `exchange_metal` at its own $\Delta\mathrm{IW}$ to relative 1e-12.
    - Test id: `tests/test_core_split_exchange.py::test_a_large_silicate_gives_the_open_buffer_form` (unit tier)
    - Command: `pytest tests/test_core_split_exchange.py -k open_buffer`

## The packaged O and Si laws

**Why this check exists.** The packaged O and Si laws, `fischer2015_t2`, come from a file. The split has no default law: you name the laws in `exchange`. A wrong sign, a wrong coefficient or a wrong range in that file changes every exchange split with these laws, and no other case catches it.

**What it tests.** The coefficients $a$, $b$ and $c$ of $\log_{10} K_\mathrm{D} = a + b/T + cP/T$ (Fischer et al. (2015)[^cite-fischer2015], Eq. 2) against Table 2, p. 184. The pressure, temperature and $\Delta\mathrm{IW}$ ranges against the rows of supplement Table A3 that enter the fit (p. 186). The covariance of $a$, $b$ and $c$ against supplement Tables A7 (Si) and A8 (O). The test also checks that the law gives $a + b/T + cP/T$ at 60 GPa.

**How we know the right answer.** The values are copied by hand from the paper and its supplement, and the test holds them as numbers.

**Why it matters.** Every exchange split with these laws uses these numbers. Over 1 sigma of the O law at this point, the core O of an Earth-like split at 60 GPa and 4000 K goes from 4.1 to 5.8 wt% ([O and Si exchange](../Explanations/core_split_exchange.md#how-reliable-it-is)).

![log10 K_D of O and Si at 60 GPa against temperature, with the 1-sigma band of each fit](../assets/validation/core_split_exchange_fischer2015.svg#only-light){ width="80%" }
![log10 K_D of O and Si at 60 GPa against temperature, with the 1-sigma band of each fit](../assets/validation/core_split_exchange_fischer2015_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The x-axis is the temperature over the range of the data, at 60 GPa, and the y-axis $\log_{10} K_\mathrm{D}$. The lines are the 2 laws and the shaded bands their 1-sigma uncertainty from the covariance. The width of the band shows how well the data constrain each law. The plot shows the laws; the test asserts the numbers behind them.

| Law | $a$ | $b$ (K) | $c$ (K/GPa) | $P$ (GPa) | $T$ (K) | $\Delta\mathrm{IW}$ |
|---|---|---|---|---|---|---|
| O | 0.6 | -3800 | 22 | 5 to 100 | 2073 to 5700 | -4.04 to -0.59 |
| Si | 1.3 | -13500 | 0 | 6 to 100 | 2273 to 5700 | -4.04 to -0.59 |

??? info "Test details"
    - Reference: Fischer et al. (2015), Table 2 (p. 184), the fit rows of supplement Table A3, supplement Tables A7 and A8.
    - Tolerance: exact equality of each number; the law value to 1e-12.
    - Test id: `tests/test_core_split_exchange.py::test_fischer2015_t2_is_table_2_with_the_ranges_of_its_data` (unit tier)
    - Command: `pytest tests/test_core_split_exchange.py -k fischer2015`

## The single stage of Siebert et al. (2012)

**Why this check exists.** A closed split that loses Fe, O or Si fails its ledgers, and a Si reaction that makes no FeO leaves the mantle too reduced. This case runs a full exchange split at a published point and checks both. It does not test the result against the values of Siebert et al. (2012)[^cite-siebert2012], because that paper is part of the data of Fischer et al. (2015)[^cite-fischer2015], so it is not an independent check.

**What it tests.** Siebert et al. (2012), p. 196, find that a single stage at 53 GPa and 3600 K gives a core with 1.3 wt% O and 6 wt% Si at $\Delta\mathrm{IW} = -2.3$. $\Delta\mathrm{IW} = -2.3$ is the present redox state of the mantle, with about 8 wt% FeO (p. 195). The case runs the split at that point, with the Fischer et al. (2015) laws, a pure Fe start metal and a start silicate FeO of 0.5 to 16 wt%. Each start silicate is KLB1 with its FeO set to the start value and the other KLB1 oxides scaled so that the sum stays the KLB1 sum of 99.29 wt%. It checks that the Fe, O and Si ledgers close, and records the end state.

**How we know the right answer.** There is no right answer here. The case shows how the closed balance differs from a model that holds the mantle FeO fixed.

**Why it matters.** The Si reaction makes FeO, so in a closed single stage from a pure Fe metal the mantle ends with more FeO than it started with. At every start FeO the end FeO is above 8 wt% and $\Delta\mathrm{IW}$ above -2.3. Even a silicate that starts with 0.5 wt% FeO ends with 11.5 wt% FeO and $\Delta\mathrm{IW} = -2.0$.

![Metal O and Si and dIW of the closed split against the start silicate FeO, with the values of Siebert et al. 2012](../assets/validation/core_split_exchange_siebert2012.svg#only-light){ width="80%" }
![Metal O and Si and dIW of the closed split against the start silicate FeO, with the values of Siebert et al. 2012](../assets/validation/core_split_exchange_siebert2012_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The x-axis is the start silicate FeO in wt%. The left panel gives the O and Si of the metal in wt%, and the right panel $\Delta\mathrm{IW}$ at the end. The points are the split and the horizontal lines the values of Siebert et al. (2012). The plot shows a difference, not a pass or a fail.

**Known limit.** The closed single stage does not reach the end state of Siebert et al. (2012), who keep the mantle FeO at 8 wt%.

??? info "Test details"
    - Reference: Siebert et al. (2012), pp. 195-196 (report only, no tolerance against the data).
    - Tolerance: the Fe, O and Si ledgers close to 1e-12; the end FeO stays above 8 wt% and $\Delta\mathrm{IW}$ above -2.3; the metal O rises and the metal Si falls with the start FeO.
    - Test id: `tests/test_core_split_exchange.py::test_closed_single_stage_against_siebert_2012_report_case` (unit tier)
    - Command: `pytest tests/test_core_split_exchange.py -k siebert`

[^cite-fischer2015]: R. A. Fischer, Y. Nakajima, A. J. Campbell, D. J. Frost, D. Harries, F. Langenhorst, N. Miyajima, K. Pollok, D. C. Rubie, *[High pressure metal-silicate partitioning of Ni, Co, V, Cr, Si, and O](https://doi.org/10.1016/j.gca.2015.06.026)*, Geochimica et Cosmochimica Acta, 167, 177-194, 2015. [SciX](https://scixplorer.org/abs/2015GeCoA.167..177F/abstract).
[^cite-rubie2015]: D. C. Rubie, S. A. Jacobson, A. Morbidelli, D. P. O'Brien, E. D. Young, J. de Vries, F. Nimmo, H. Palme, D. J. Frost, *[Accretion and differentiation of the terrestrial planets with implications for the compositions of early-formed Solar System bodies and accretion of water](https://doi.org/10.1016/j.icarus.2014.10.015)*, Icarus, 248, 89-108, 2015. [SciX](https://scixplorer.org/abs/2015Icar..248...89R/abstract).
[^cite-siebert2012]: J. Siebert, J. Badro, D. Antonangeli, F. J. Ryerson, *[Metal-silicate partitioning of Ni and Co in a deep magma ocean](https://doi.org/10.1016/j.epsl.2012.01.013)*, Earth and Planetary Science Letters, 321-322, 189-197, 2012. [SciX](https://scixplorer.org/abs/2012E%26PSL.321..189S/abstract).
