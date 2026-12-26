# Oxygen from dissolved sulfur and nitrogen

The gases S$_2$, H$_2$S, N$_2$ and NH$_3$ hold no oxygen. Why do sulfur and nitrogen still change the oxygen budget of a magma ocean?

Because of the melt. In a reduced silicate melt, sulfur and part of the nitrogen are negative ions. Such ions take the place of oxygen ions of the silicate: 1 O per sulfur and 1.5 O per nitrogen. That oxygen goes to the gas and to the dissolved H$_2$O, CO$_2$ and CO. When the melt freezes, sulfur and nitrogen return to the gas, and the silicate takes the oxygen back.

CALLIOPE counts this oxygen. Without it, a planet rich in sulfur or nitrogen usually ends too oxidised; [while much melt is left, the sign can turn](#sign). The [tutorial](../Tutorials/melt_oxygen.md) runs 1 planet with and without it.

On this page, the oxygen fugacity $f_\mathrm{O_2}$ is given relative to the iron-wüstite (IW) buffer, in log10 units. IW-3 is an $f_\mathrm{O_2}$ 1000 times lower than that of the buffer.

## The 2 reactions { #reactions }

A silicate melt is a network of silicon and oxygen with metal ions such as Mg$^{2+}$ in it. Some of its oxygen is present as O$^{2-}$ ions. In a reduced melt, sulfur takes their place as **sulfide**, S$^{2-}$, and nitrogen as **nitride**, N$^{3-}$:

$$
\tfrac{1}{2}\,\mathrm{S_2} + \mathrm{O^{2-}} = \mathrm{S^{2-}} + \tfrac{1}{2}\,\mathrm{O_2},
\qquad
\tfrac{1}{2}\,\mathrm{N_2} + \tfrac{3}{2}\,\mathrm{O^{2-}} = \mathrm{N^{3-}} + \tfrac{3}{4}\,\mathrm{O_2}.
$$

The first is Eq. 1 of O'Neill & Mavrogenes (2002)[^cite-oneillmavrogenes2002], the second Eq. 7 of Libourel et al. (2003)[^cite-libourel2003].

The numbers follow from the charge. The melt stays neutral, so S$^{2-}$ replaces 1 O$^{2-}$, and 2 N$^{3-}$ replace 3 O$^{2-}$. That is **1 O per S and 1.5 O per N**.

A solubility law can show the same number. A law that rises with $f_\mathrm{O_2}^{-1/2}$, as the sulfur law of CALLIOPE does, describes an ion that sets 1 O free. A solve that uses such a law and leaves out this oxygen contradicts itself.

Nitrogen also dissolves as whole N$_2$ molecules, which sit in holes of the network. They replace nothing and set no oxygen free. The law of Dasgupta et al. (2022)[^cite-dasgupta2022] in CALLIOPE has 1 term for each form ([solubility laws](solubility.md)), and only the nitride term counts here.

## The oxygen budget { #budget }

What stays constant when a closed planet cools? It is the oxygen of the volatiles less the oxygen from the silicate.

All $M$ below are masses \[kg\], and $m$ are the atomic masses of O, S and N. Let $M_\mathrm{S}^\mathrm{melt}$ be the dissolved sulfur and $M_\mathrm{N^{3-}}^\mathrm{melt}$ the nitrogen that is nitride. With the default setting, the oxygen from the silicate is

$$
M_\mathrm{O}^\mathrm{sil} = \frac{m_\mathrm{O}}{m_\mathrm{S}}\,M_\mathrm{S}^\mathrm{melt}
+ \frac{3}{2}\,\frac{m_\mathrm{O}}{m_\mathrm{N}}\,M_\mathrm{N^{3-}}^\mathrm{melt}.
$$

The 2 factors are about 0.499 and 1.713. Let $M_\mathrm{O}^\mathrm{gas}$ be the oxygen of the gas and $M_\mathrm{O}^\mathrm{melt}$ that of dissolved H$_2$O, CO$_2$ and CO. The oxygen budget is

$$
M_\mathrm{O} = M_\mathrm{O}^\mathrm{gas} + M_\mathrm{O}^\mathrm{melt} - M_\mathrm{O}^\mathrm{sil}.
$$

The output `O_kg_total` is $M_\mathrm{O}$, and `O_kg_from_silicate` is $M_\mathrm{O}^\mathrm{sil}$. The key `melt_oxygen` of `ddict` selects what counts:

| Setting | Oxygen from the silicate | Lowest budget with melt |
|---|---|---|
| `'none'` | none | 0 |
| `'sulfide'` | 1 O per S in the melt | about $-0.499\,M_\mathrm{S}$ |
| `'sulfide_nitride'` (default) | 1 O per S and 1.5 O per nitride N in the melt | about $-(0.499\,M_\mathrm{S} + 1.713\,M_\mathrm{N})$ |

The setting changes a solve with an [oxygen budget](authoritative_oxygen.md). A solve at a given oxygen fugacity has the same gas and melt with each setting; only the oxygen sums differ.

**The budget can be 0 or negative.** This is no error. A planet with little H and C and much S has little oxygen in its volatiles, and all of it can come from the silicate. The lowest budget has all S and all N as ions in the melt; $M_\mathrm{S}$ and $M_\mathrm{N}$ are the budgets of S and N \[kg\]. Without melt it is 0.

CALLIOPE raises a `ValueError` for a budget below the lowest one. A lowest budget below 0 has a margin, the tolerance of the oxygen balance there: `rtol` of it, or 10 kg if that is more. A lowest budget of 0 has none. A budget that passes can still have no state, and the solve then ends with a `RuntimeError`.

**Where this is checked.** [The gas once no melt is left](../Validation/melt_oxygen.md#the-gas-once-no-melt-is-left).

## A planet that freezes { #worked-example }

Take a molten mantle with the mass of the Earth's mantle. It has 100 ppmw (parts per million by weight) of H and of C, 300 ppmw of N and 1000 ppmw of S. It starts at 2800 K and IW-3. It then cools along a simple path that this page sets: 2250 K at 50 % melt, 1850 K at 10 %, 1750 K at 5 % and 1650 K at 1 %.

All of the sulfur and 8 % of the nitrogen are ions in the melt at the start. They have set $2.18 \times 10^{21}$ kg of oxygen free. This is 61 % of the $3.59 \times 10^{21}$ kg in the volatiles, so the budget is $1.40 \times 10^{21}$ kg.

![Oxygen fugacity and gas pressures of a planet that freezes from molten to 1 percent melt, with the 3 settings](../assets/validation/melt_oxygen_path.svg#only-light){ width="80%" }
![Oxygen fugacity and gas pressures of a planet that freezes from molten to 1 percent melt, with the 3 settings](../assets/validation/melt_oxygen_path_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The planet freezes from left to right. Left: the oxygen fugacity with the 3 settings. An open circle marks a melt with more sulfur than it can hold ([below](#overfull)). Right: 3 gases with `'none'` (dashed) and `'sulfide_nitride'` (solid).

At 1 % melt the planet is at IW+3.1 without the oxygen from the silicate, at IW+0.9 with sulfide, and at IW+0.6 with both. The gas shows it. From `'none'` to `'sulfide_nitride'`, SO$_2$ falls from 73 to 0.03 bar, and H$_2$ rises from 18 to 153 bar.

**Where this is checked.** [A planet on its way to 1 % melt](../Validation/melt_oxygen.md#a-planet-on-its-way-to-1-melt).

## Which planets need it { #size-of-the-effect }

The effect is largest for planets with much S and N that start far below the buffer. With 10 ppmw of S and N each it is at most 0.05 log units, with 100 ppmw at most 0.5. With 1000 ppmw it reaches 1 at 50 % melt and 6 at 1 % melt.

![Difference in oxygen fugacity between the settings sulfide_nitride and none, against the start and the S and N content, at 50, 10, 5 and 1 percent melt](../assets/validation/melt_oxygen_map.avif#only-light){ width="80%" }
![Difference in oxygen fugacity between the settings sulfide_nitride and none, against the start and the S and N content, at 50, 10, 5 and 1 percent melt](../assets/validation/melt_oxygen_map_dark.avif#only-dark){ width="80%" }

**How to read the plot.** Each point is a planet with 200 ppmw of H, 100 ppmw of C and equal contents of S and N (vertical axis). It starts molten at the oxygen fugacity of the horizontal axis. The colour is how much lower it ends with `'sulfide_nitride'` than with `'none'`. Above the dashed line the melt holds [more S or N than it can](#overfull). This line turns where reduced melts can hold their sulfur.

The median effect of these planets grows as the melt freezes, because the ions then lose their place. For a start far below the buffer nitrogen is nitride, and the volatiles hold little oxygen of their own.

**The temperatures are not those of real planets.** All 143 cool along the path [above](#worked-example). A real mantle melts at a temperature that rises with the pressure of the gas on it. At 1 % melt these planets have 600 to 5000 bar, where a peridotite begins to melt at 1400 to 1460 K (Hirschmann (2000)[^cite-hirschmann2000]). With such temperatures every planet is still more reduced, and the median at 1 % melt is 0.49 in place of 0.50. A single planet changes by up to 1.5.

### When the sign turns { #sign }

A planet becomes more oxidised when its melt holds more of the ions than at the start. This can happen while much melt is left, because a very hot melt can dissolve less sulfur or nitrogen than a cooler one.

An example has 1000 ppmw of H and of N, and 100 ppmw of C and of S. It starts at 3700 K and IW+2. At 50 % melt and 2000 K, the melt holds 13 % more sulfur than at the start. The planet is then 0.06 log units more oxidised with `'sulfide_nitride'` than with `'none'`. At 1 % melt the sulfur is back in the gas, and the planet is 0.2 log units more reduced.

Under a heavy gas nitrogen can do the same, often above 82 000 bar, where its law [has no data](#limits).

**Where this is checked.** [The sign of the effect on 143 planets](../Validation/melt_oxygen.md#the-sign-of-the-effect-on-143-planets).

## What the measurements say { #evidence }

Do experiments give the same numbers as the charge? At a fixed gas pressure of S$_2$ or N$_2$, an ion that sets $n$ oxygen atoms free has a content proportional to $f_\mathrm{O_2}^{-n/2}$. Laboratory runs measure this power, and -2 times the power is $n$.

- **Sulfur.** O'Neill & Mavrogenes (2002) made 133 glasses of 13 melts. They give $n = 0.96 \pm 0.03$.
- **Nitrogen.** 1 melt of Libourel et al. (2003) and 4 melts of Boulliung et al. (2020)[^cite-boulliung2020] have a weighted mean of $1.42 \pm 0.06$.

Each error is 1 standard deviation. The numbers of the charge, 1 and 1.5, lie within 2 standard deviations. For sulfur 0 and 2 are far outside, and so are 1 and 2 for nitrogen. 1 melt lies low: KH/C4, with 67 wt% SiO$_2$, gives $1.21 \pm 0.11$. A mantle melt has far less SiO$_2$.

CALLIOPE uses the exact numbers and not the fits. The nitride term of Dasgupta et al. (2022) is itself a fit and has $n = 1.39$. With 1.39 in place of 1.5, the $f_\mathrm{O_2}$ of the 143 planets [above](#size-of-the-effect) changes by 0.002 log units in the median. The largest change is 0.56, for a very reduced planet at 1 % melt.

**Where this is checked.** [1 oxygen per sulfur](../Validation/melt_oxygen.md#1-oxygen-per-sulfur) and [1.5 oxygen per nitrogen](../Validation/melt_oxygen.md#15-oxygen-per-nitrogen).

## A melt with too much sulfur or nitrogen { #overfull }

A melt cannot hold any amount of S or N. Above a limit, a separate sulfide liquid or a nitride forms. CALLIOPE has no such phase. It compares the contents with 2 limits and marks the state with `melt_overfull` = 1:

- **Sulfur**, `S_ppmw_limit`: the larger of 2 published limits.
    - Near the buffer it is saturation in liquid FeS for a mantle with 10 wt% FeO, Eqs. 15 and 29 of Thomas & Wood (2026)[^cite-thomas2026]. At 1673 K it falls from 0.39 wt% at 1 bar to 0.26 wt% at 25 000 bar.
    - Far below the buffer it is Eq. 10 of Namur et al. (2016)[^cite-namur2016] for melts with little FeO. At IW-8 and 2000 K it rises from 26 wt% at 1 bar to 42 wt% at 25 000 bar.
- **Nitrogen**, `N_ppmw_limit`: 9.5 wt%, the highest content of Dasgupta et al. (2022) in runs with solid nitride. Their other runs with nitride have 3.6 wt% or more, so a melt below the limit can also form a nitride.

S and N cannot replace more oxygen than the silicate has, 44 wt% of a mantle melt. This bounds the sulfur limit too.

The oxygen count stays right at such a state. FeS sets 1 O per S free, as sulfide does (FeO + ½ S$_2$ = FeS + ½ O$_2$), and Si$_3$N$_4$ sets 1.5 O per N free (3 SiO$_2$ + 2 N$_2$ = Si$_3$N$_4$ + 3 O$_2$). The **split** of S or N between gas and mantle is what is uncertain: the real gas has a different share of it. The first such state of a process logs 1 warning per element.

**Where this is checked.** [The largest sulfur content of a melt](../Validation/melt_oxygen.md#the-largest-sulfur-content-of-a-melt).

## What the laws do not know { #limits }

![Pressure and oxygen fugacity of 10 planets that freeze, against the range of the sulfur and nitrogen data](../assets/validation/melt_oxygen_range.svg#only-light){ width="80%" }
![Pressure and oxygen fugacity of 10 planets that freeze, against the range of the sulfur and nitrogen data](../assets/validation/melt_oxygen_range_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each circle is a molten planet, and its line is the path to 1 % melt. The shaded box is the range of the nitrogen data, the bar at 1 bar that of the sulfur runs.

- **Pressure.** The sulfur law rests on runs at 1 bar (Gaillard et al. (2022)[^cite-gaillard2022]). The nitrogen law has data up to 82 000 bar. Above that, its pressure term, $\exp(5908\sqrt{P}/T)$ with $P$ in GPa and $T$ in K, grows without a limit. At 3500 K it is 170 000 times larger at 1 million bar than at 82 000 bar. The nitride content under such a gas is an extrapolation.
- **Temperature.** The same term needs a temperature that fits the pressure. At 1 million bar, 1650 K in place of 4500 K makes it more than $10^9$ times too large. Use the temperature at which the mantle has this melt fraction at this pressure.
- **Sulfate.** From 1 to 2 log units above the fayalite-magnetite-quartz buffer (FMQ) on, most sulfur is sulfate, SO$_4^{2-}$, which takes 3 O per S out of the gas (Boulliung & Wood (2023)[^cite-boulliungwood2023], Eq. 3). CALLIOPE has no sulfate, so its count has the wrong sign there.
- **Nitrogen with hydrogen.** A melt with water also holds N bound to H. The nitride term contains such ions, which set fewer than 1.5 O per N free.
- **Iron.** The silicate itself can give or take oxygen: FeO can become Fe$_2$O$_3$ or iron metal. CALLIOPE does not count this, and it can damp the change.
- **Composition.** The sulfur law uses a melt with 10 wt% FeO at every state.

**Where this is checked.** [Where the laws have data](../Validation/melt_oxygen.md#where-the-laws-have-data).

[^cite-boulliung2020]: J. Boulliung, E. Füri, C. Dalou, L. Tissandier, L. Zimmermann, Y. Marrocchi, *[Oxygen fugacity and melt composition controls on nitrogen solubility in silicate melts](https://doi.org/10.1016/j.gca.2020.06.020)*, Geochimica et Cosmochimica Acta, 284, 120-133, 2020. [SciX](https://scixplorer.org/abs/2020GeCoA.284..120B/abstract).
[^cite-boulliungwood2023]: J. Boulliung, B. J. Wood, *[Sulfur oxidation state and solubility in silicate melts](https://doi.org/10.1007/s00410-023-02033-9)*, Contributions to Mineralogy and Petrology, 178, 56, 2023. [SciX](https://scixplorer.org/abs/2023CoMP..178...56B/abstract).
[^cite-dasgupta2022]: R. Dasgupta, E. Falksen, A. Pal, C. Sun, *[The fate of nitrogen during parent body partial melting and accretion of the inner Solar System bodies at reducing conditions](https://doi.org/10.1016/j.gca.2022.09.012)*, Geochimica et Cosmochimica Acta, 336, 291-307, 2022. [SciX](https://scixplorer.org/abs/2022GeCoA.336..291D/abstract).
[^cite-gaillard2022]: F. Gaillard, F. Bernadou, M. Roskosz, M. A. Bouhifd, Y. Marrocchi, G. Iacono-Marziano, M. Moreira, B. Scaillet, G. Rogerie, *[Redox controls during magma ocean degassing](https://doi.org/10.1016/j.epsl.2021.117255)*, Earth and Planetary Science Letters, 577, 117255, 2022. [SciX](https://scixplorer.org/abs/2022E%26PSL.57717255G/abstract).
[^cite-hirschmann2000]: M. M. Hirschmann, *[Mantle solidus: Experimental constraints and the effects of peridotite composition](https://doi.org/10.1029/2000GC000070)*, Geochemistry, Geophysics, Geosystems, 1, 2000GC000070, 2000.
[^cite-libourel2003]: G. Libourel, B. Marty, F. Humbert, *[Nitrogen solubility in basaltic melt. Part I. Effect of oxygen fugacity](https://doi.org/10.1016/S0016-7037(03)00259-X)*, Geochimica et Cosmochimica Acta, 67, 4123-4135, 2003. [SciX](https://scixplorer.org/abs/2003GeCoA..67.4123L/abstract).
[^cite-namur2016]: O. Namur, B. Charlier, F. Holtz, C. Cartier, C. McCammon, *[Sulfur solubility in reduced mafic silicate melts: Implications for the speciation and distribution of sulfur on Mercury](https://doi.org/10.1016/j.epsl.2016.05.024)*, Earth and Planetary Science Letters, 448, 102-114, 2016. [SciX](https://scixplorer.org/abs/2016E%26PSL.448..102N/abstract).
[^cite-oneillmavrogenes2002]: H. St. C. O'Neill, J. A. Mavrogenes, *[The sulfide capacity and the sulfur content at sulfide saturation of silicate melts at 1400 °C and 1 bar](https://doi.org/10.1093/petrology/43.6.1049)*, Journal of Petrology, 43, 1049-1087, 2002. [SciX](https://scixplorer.org/abs/2002JPet...43.1049O/abstract).
[^cite-thomas2026]: R. W. Thomas, B. J. Wood, *[Sulfur speciation in silicate melts at high pressure](https://doi.org/10.1016/j.gca.2026.02.003)*, Geochimica et Cosmochimica Acta, 417, 37-51, 2026.
