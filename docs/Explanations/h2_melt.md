# Hydrogen in the melt

A hot magma ocean can dissolve enough molecular hydrogen to change the pressure and the oxygen fugacity of its atmosphere.

Cool basalt melt holds little H$_2$, about 0.05 ppmw (parts per million by weight) per bar at 1673 K. Hot melt holds far more: the law on this page gives about 40 times as much at 4000 K. On most hydrogen-rich planets this lowers the surface pressure and leaves a more oxidised gas.

CALLIOPE dissolves H$_2$ only when you ask for it. The key `solubility_H2` of `ddict` selects 1 of 3 settings:

| Setting | Law | Rests on |
|---|---|---|
| `'none'` (default) | no H$_2$ in the melt | the assumption of Bower et al. (2022)[^cite-bower2022] |
| `'basalt_chaudhari25'` | 0.0515 ppmw per bar of H$_2$ at every temperature | Chaudhari et al. (2025)[^cite-chaudhari2025], p. 15: about 515 ppmw per GPa in dry basalt under pure H$_2$, estimated from runs with mixed gas |
| `'basalt_gilmore26'` | the law of this page, which depends on temperature and total pressure | basalt runs, and the simulations of Gilmore & Stixrude (2026)[^cite-gilmore2026] |

The [tutorial](../Tutorials/h2_melt.md) runs 1 planet with all 3.

## What is measured, what is simulated, what is added { #measured-simulated-added }

Neither experiments nor simulations cover a magma ocean, so `'basalt_gilmore26'` joins them.

- **Measured.** 15 runs with basalt melt at 0.5 to 3 GPa and 1673 to 1723 K. Hirschmann et al. (2012)[^cite-hirschmann2012] made 12 and Chaudhari et al. (2025) made 3. Chaudhari et al. (2025) also measured how strongly dissolved H$_2$ absorbs infrared light, and found 2.12 in place of 0.26 L mol$^{-1}$ cm$^{-1}$. The contents printed in 2012 are therefore 8 times too high, and CALLIOPE uses them divided by 2.12/0.26.
- **Simulated.** First-principles simulations of H$_2$ with MgSiO$_3$ melt at about 2 to 10 GPa and 2500 to 3500 K by Gilmore & Stixrude (2026). They show 2 fluids that mix fully above a critical temperature.
- **Added here.** The basalt runs end at 1723 K, and the simulations of hotter melt start near 2 GPa. For hot melt at lower pressure CALLIOPE carries the simulated law down with the fugacity of the gas and the volume of dissolved H$_2$. This matters: of 128 random planets at 4000 K, 107 have less than 2 GPa of gas.

**How uncertain is the added part?** The start of the extension, 2 GPa, is a choice. With a start at 1.5 or 3 GPa, and the law fitted to the basalt runs again, the melt at 4000 K holds 2.5 or 1.5 ppmw per bar in place of 2.0. The pressure of hydrogen-rich planets hardly changes with this choice, see [below](#effect-on-a-planet).

## The law { #the-law }

The melt is a mixture of H$_2$ and silicate. Let $x$ be the mole fraction of H$_2$, moles of H$_2$ over moles of H$_2$, MgO and SiO$_2$ together. H$_2$ and silicate repel each other up to about 4150 K at 2 GPa and 3140 K at 10 GPa, so a little H$_2$ in the melt acts as if there were more of it. In hotter melt it acts as if there were less. This effective amount is the **activity** $a$. It is 1 for pure H$_2$. The mixing energy of Gilmore & Stixrude (2026) (Eq. 8) gives

$$
\ln a = \ln x + \Lambda\,(1-x)^2\,\left[A + 2(B-A)\,x\right], \qquad
\Lambda = \frac{1 - T/\tau + P_\mathrm{int}/\pi}{R\,T},
$$

with $T$ the temperature \[K\] and $R$ the gas constant. $P_\mathrm{int}$ \[Pa\] is the total pressure $P$, held between 2 and 10 GPa, the range of the simulations. $B$ = 424 kJ/mol, $\tau$ = 4400 K and $\pi$ = -35 GPa are the values of the paper. $A$ is the repulsion of the first H$_2$ in the melt. The paper has 75 kJ/mol for MgSiO$_3$; CALLIOPE uses 86.42 kJ/mol. With this value the geometric mean of measured over computed content is 1 for the 15 basalt runs. $\Lambda$ \[mol/J\] is the strength of the repulsion. It falls as $T$ rises, so hot melt takes up more H$_2$, and it falls as $P$ rises from 2 to 10 GPa.

Gas and melt are in equilibrium when H$_2$ has the same activity in both. CALLIOPE computes the activity of the gas (next section) and then finds the smallest $x$ that has it. The content in ppmw of the dry melt is $10^6 \times 0.0402\,x/(1-x)$, where 0.0402 is the mass of 1 mol of H$_2$ over the mean mass of 1 mol of MgO and SiO$_2$. Hot melt under pure H$_2$ can reach $x = 1$, and this content has no upper limit there. CALLIOPE therefore uses $1 - 10^{-12}$ in place of $x = 1$ in this formula. Such a melt is H$_2$ and no longer silicate, so its content is only a number that keeps the solve finite. Gas and melt are [1 fluid](#critical-temperature) at these states.

## The activity of the gas { #gas-activity }

Let $r$ be the activity of H$_2$ in the gas, measured against pure H$_2$. From $P_0$ = 2 GPa up, the reference has the pressure of the gas, so $r = p_\mathrm{H_2}/P$. Below $P_0$ the reference stays at $P_0$, and 2 terms carry the pressure:

$$
\ln r = \ln\frac{p_\mathrm{H_2}}{P_0} + \ln\frac{\varphi(P)}{\varphi(P_0)} + \frac{V\,(P_0 - P)}{R\,T}.
$$

- $\varphi$ is the fugacity coefficient of molecular H$_2$: how much more strongly the dense gas pushes into the melt than an ideal gas. It is a fit to the equation of state of Chabrier & Debras (2021)[^cite-chabrier2021]. Their table starts at 1 bar, where hot H$_2$ is partly split into atoms. The fit takes this share out, because $p_\mathrm{H_2}$ means the molecule only. If it stayed in, the melt at 4000 K and 1 bar would hold 4 times less.
- $V$ = 10.6 cm$^3$/mol is the volume of H$_2$ in basalt melt from Hirschmann et al. (2012).

Even under pure H$_2$ at 2 GPa or more, where $r = 1$, the activity is below 1, because some silicate evaporates into the gas. Let $a_\mathrm{max}$ be this largest activity, the one at which the 2 fluids coexist. CALLIOPE uses

$$
a = \frac{r}{1 + r\,(1/a_\mathrm{max} - 1)},
$$

which gives $a = r$ for a trace of H$_2$ and $a = a_\mathrm{max}$ for $r = 1$.

## Above the critical temperature { #critical-temperature }

Above the critical temperature $T_C$, H$_2$ and silicate mix in any proportion and there is no surface between gas and melt:

$$
T_C = \frac{1 + P_\mathrm{int}/\pi}{1/\tau + \Lambda_C R}, \qquad \Lambda_C = 5.19\times10^{-6}\ \mathrm{mol/J}.
$$

This is 3487 K at 2 GPa and 2642 K at 10 GPa. A solve still needs a gas and a melt, so CALLIOPE continues $a_\mathrm{max}$ with the activity at the $x$ where $\ln a$ rises most slowly. This line joins the coexistence curve at $T_C$ without a step. As the melt heats further, $a_\mathrm{max}$ rises to 1.

The split into gas and melt is a **convention** there, not a prediction. The output `H2_miscible` is 1 for such a state, and CALLIOPE then logs 1 warning. The mass of H stays closed. The flag has 2 rules, and both need a temperature above $T_C$:

- **From 2 GPa up**, each melt with H$_2$ gets the flag.
- **Below 2 GPa**, the melt must also hold more H$_2$ than the critical fraction, $x$ > 0.717 or 10.2 % of the mass of the dry melt. Such a melt can no longer be the H$_2$-poor one of 2 fluids.

The second rule is an extension made for CALLIOPE, because Gilmore & Stixrude (2026) give the critical temperature for 2 to 10 GPa. The temperature alone is not enough there: 1 bar of H$_2$ over a magma ocean at 4000 K has a surface. Under pure H$_2$ the 2 rules meet at the critical point, 2 GPa and 3487 K. At 4000 K the flag then starts at 1.57 GPa, at 4500 K at 1.24 GPa.

**A flag of 0 below 2 GPa does not prove a surface.** Other gases lower the H$_2$ content of the melt and can keep the flag at 0. But 4 simulations at 1.4 to 1.9 GPa and at least 4000 K ended as 1 fluid with an H$_2$ fraction of about 0.5.

**Where this is checked.** [Where gas and melt are 1 fluid](../Validation/h2_melt.md#where-gas-and-melt-are-1-fluid) compares the flag with 14 simulations.

## Effect on a planet { #effect-on-a-planet }

Take a molten mantle with the mass of the Earth's mantle and 5000 ppmw of H. It starts at 2173 K and 2 log units below the iron-wüstite buffer (IW-2) and heats to 4000 K. Each run keeps the total mass of oxygen of its own start. The surface pressure at 4000 K is then 5202 bar without H$_2$ in the melt and 1945 bar with `'basalt_gilmore26'`.

The gas also becomes more oxidised, from IW-2.1 to IW-1.0. H$_2$ leaves the gas, the water stays, and the ratio of water to H$_2$ sets the oxygen fugacity.

The second run starts with less gas and so with 10 % less oxygen. With the oxygen of the first run it ends at 2026 bar and IW-0.8, so the dissolved H$_2$ causes most of the change.

A set of [128 random planets](../Validation/h2_melt.md#cooling-of-128-planets) shows the range. "Hydrogen-rich" means more than 1 kbar of H$_2$ without the law.

| At 4000 K, extension from | 1.5 GPa | 2 GPa (CALLIOPE) | 3 GPa |
|---|---:|---:|---:|
| Surface pressure of hydrogen-rich planets, median change | -40 % | -39 % | -37 % |
| Planets with a buffer offset changed by more than 0.5 | 72 | 72 | 70 |
| Median offset change of planets below IW | +1.3 | +1.1 | +0.9 |

**The pressure does not fall on every planet.** At 4000 K it rises on 5 of the 44 hydrogen-rich planets, by at most 9 %, and on 75 of the 84 others, on 9 of them by more than 10 %. The loss of H$_2$ changes the oxygen fugacity, and with it the N and S that the melt holds and the O$_2$, CO and CO$_2$ of the gas. In the extreme case S from the melt nearly doubles the pressure.

The pressure effect fades as the planet cools: the median change is -20 % at 2800 K and -5 % at 2000 K. At 1500 K, 18 of the 128 planets are more reduced by over 0.5: they started with less gas and so with less oxygen, and the H$_2$ returned when the melt froze.

## Limits { #limits }

- **Outside the ranges.** A law is evaluated at every state, and the first solve that ends with dissolved H$_2$ outside its data logs 1 warning (1 for each law and Python process). A direct call of `h2_ppmw` or `SolubilityH2` logs none. The data are 0.5 to 2 GPa at 1673 K for `'basalt_chaudhari25'`, and for `'basalt_gilmore26'` 0.5 to 3 GPa at 1673 to 1723 K and 2 to 10 GPa at 2500 to 3500 K. The warning compares pressure and temperature with these rectangles. They are the bounding boxes of the data, so a state inside can still be far from a run: the 2 runs at 1723 K are both at 1.5 GPa. The simulated pair at 1.65 GPa and 3500 K lies outside, because the box starts where the law follows the simulations, at 2 GPa.
- **H counted as H$_2$.** In the simulations some of the H$_2$ reacts with the melt to OH, H$_2$O and SiH$_n$. The fit counts all H as H$_2$, so the law gives the hydrogen component of the melt and not the share of intact molecules.
- **Above 10 GPa.** $\Lambda$ uses 10 GPa, the end of the simulations.
- **Composition.** The runs are basalt and the simulations MgSiO$_3$. No term corrects for other melts or for water in the melt. The papers give the H$_2$ contents per mass of melt with its 0.5 to 3.2 % of water, and the fit converts them to dry melt.
- **Reaction with the silicate.** Hot H$_2$ can take oxygen from the melt, SiO$_2$ + H$_2$ = SiO + H$_2$O. CALLIOPE leaves this out, so the water of a hot, hydrogen-rich planet is a lower limit.
- **Real gas.** Only this law uses the fugacity of H$_2$. The gas reactions of CALLIOPE treat every gas as ideal. At 10 kbar and 3000 K the fugacity of H$_2$ is 1.52 times its pressure, which alone would shift the oxygen fugacity from the ratio of water to H$_2$ by 0.36 log units.
- **Metal.** With a [metal reservoir](metal.md), the H partition coefficient applies to all H of the melt, dissolved H$_2$ included.
- **Density.** CALLIOPE returns the dissolved mass in `H2_kg_liquid` and does not compute a melt density. An interior model that leaves this H$_2$ out gets a mantle that is slightly too dense.

**Where this is checked.** [H$_2$ in the melt](../Validation/h2_melt.md) on the Validation tab.

[^cite-bower2022]: D. J. Bower, K. Hakim, P. A. Sossi, P. Sanan, *[Retention of water in terrestrial magma oceans and carbon-rich early atmospheres](https://doi.org/10.3847/PSJ/ac5fb1)*, The Planetary Science Journal, 3, 93, 2022. [SciX](https://scixplorer.org/abs/2022PSJ.....3...93B/abstract).
[^cite-chabrier2021]: G. Chabrier, F. Debras, *[A new equation of state for dense hydrogen-helium mixtures. II. Taking into account hydrogen-helium interactions](https://doi.org/10.3847/1538-4357/abfc48)*, The Astrophysical Journal, 917, 4, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...917....4C/abstract).
[^cite-chaudhari2025]: A. Chaudhari, M. Masotta, S. Shcheka, H. Keppler, *[The solubility of molecular hydrogen in silicate melts and the origin of hydrogen in the interiors of terrestrial planets](https://doi.org/10.1007/s00410-025-02272-y)*, Contributions to Mineralogy and Petrology, 180, 84, 2025.
[^cite-gilmore2026]: T. Gilmore, L. Stixrude, *[Core-envelope miscibility in sub-Neptunes and super-Earths](https://doi.org/10.1038/s41586-025-09970-4)*, Nature, 650, 60-64, 2026.
[^cite-hirschmann2012]: M. M. Hirschmann, A. C. Withers, P. Ardia, N. T. Foley, *[Solubility of molecular hydrogen in silicate melts and consequences for volatile evolution of terrestrial planets](https://doi.org/10.1016/j.epsl.2012.06.031)*, Earth and Planetary Science Letters, 345-348, 38-48, 2012. [SciX](https://scixplorer.org/abs/2012E%26PSL.345...38H/abstract).
