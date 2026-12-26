# Oxygen from dissolved sulfur and nitrogen

The gases S$_2$, H$_2$S, N$_2$ and NH$_3$ hold no oxygen. Why do sulfur and nitrogen still change the oxygen budget of a magma ocean?

Because of the melt. In a reduced silicate melt, sulfur and most nitrogen are negative ions. Each ion takes the place of an oxygen ion of the silicate, and that oxygen goes to the gas and to the dissolved H$_2$O, CO$_2$ and CO. When the melt freezes, sulfur and nitrogen return to the gas, and the silicate takes the oxygen back.

CALLIOPE counts this oxygen. Without it, a planet rich in sulfur or nitrogen ends too oxidised. The key `melt_oxygen` of `ddict` selects what counts:

| Setting | Oxygen from the silicate |
|---|---|
| `'none'` | none |
| `'sulfide'` | 1 O per S in the melt |
| `'sulfide_nitride'` (default) | 1 O per S and 1.5 O per nitride N in the melt |

The setting changes a solve with an [oxygen budget](authoritative_oxygen.md). A solve at a given oxygen fugacity has the same gas and melt with each setting; only the oxygen sums differ. The [tutorial](../Tutorials/melt_oxygen.md) runs 1 planet with all 3.

## The 2 reactions { #reactions }

A silicate melt is a network of silicon and oxygen with metal ions such as Mg$^{2+}$ in it. Some of its oxygen is present as O$^{2-}$ ions. In a reduced melt, sulfur takes their place as **sulfide**, S$^{2-}$, and nitrogen as **nitride**, N$^{3-}$:

$$
\tfrac{1}{2}\,\mathrm{S_2} + \mathrm{O^{2-}} = \mathrm{S^{2-}} + \tfrac{1}{2}\,\mathrm{O_2},
\qquad
\tfrac{1}{2}\,\mathrm{N_2} + \tfrac{3}{2}\,\mathrm{O^{2-}} = \mathrm{N^{3-}} + \tfrac{3}{4}\,\mathrm{O_2}.
$$

The first is Eq. 1 of O'Neill & Mavrogenes (2002)[^cite-oneillmavrogenes2002], the second Eq. 7 of Libourel et al. (2003)[^cite-libourel2003].

The numbers follow from the charge. The melt stays neutral, so S$^{2-}$ replaces 1 O$^{2-}$, and 2 N$^{3-}$ replace 3 O$^{2-}$. That is **1 O per S and 1.5 O per N**.

Nitrogen also dissolves as whole N$_2$ molecules, which sit in holes of the network. They replace nothing and set no oxygen free. The law of Dasgupta et al. (2022)[^cite-dasgupta2022] in CALLIOPE has 1 term for each form ([solubility laws](solubility.md)), and only the nitride term counts here.

## What the measurements say { #evidence }

The reactions also predict how the content of the melt changes with the oxygen fugacity $f_\mathrm{O_2}$. At a fixed gas pressure of S$_2$ or N$_2$, an ion that sets $n$ oxygen atoms free has a content proportional to $f_\mathrm{O_2}^{-n/2}$. Laboratory runs measure this slope, so they measure $n$.

- **Sulfur.** O'Neill & Mavrogenes (2002) made 133 glasses of 13 melts at 1673 K. A fit gives $n = 0.96 \pm 0.01$ from the ratio of S$_2$ to O$_2$.
- **Nitrogen.** 1 melt of Libourel et al. (2003) and 4 melts of Boulliung et al. (2020)[^cite-boulliung2020] at 1673 to 1698 K give 1.67, 1.43, 1.52, 1.35 and 1.21. Their weighted mean is $1.42 \pm 0.06$.

For sulfur, the fit lies 4 % below 1. This is more than its formal error, but far from 0 or 2. For nitrogen, 1.5 lies within 2 standard deviations of the mean, and 1 and 2 do not. 1 melt lies low: KH/C4, with 67 wt% SiO$_2$, gives $1.21 \pm 0.11$. A mantle melt has far less SiO$_2$.

This link also works the other way. A law that rises with $f_\mathrm{O_2}^{-1/2}$, as the sulfur law of CALLIOPE does, describes an ion that sets 1 O free. A solve that uses the law and leaves out this oxygen contradicts itself.

CALLIOPE uses the exact numbers 1 and 1.5 and not the fits. The nitride term of Dasgupta et al. (2022) has a slope of 1.39. With 1.39 in place of 1.5, the oxygen fugacity of 3 test planets changes by at most 0.06 log units.

## The oxygen budget { #budget }

What stays constant when a closed planet cools is the oxygen of the volatiles less the oxygen from the silicate:

$$
M_\mathrm{O} = M_\mathrm{O}^\mathrm{gas} + M_\mathrm{O}^\mathrm{melt}
- 0.499\,M_\mathrm{S}^\mathrm{melt} - 1.713\,M_\mathrm{N^{3-}}^\mathrm{melt}.
$$

All $M$ are masses \[kg\]. $M_\mathrm{O}^\mathrm{gas}$ is the oxygen of the gas and $M_\mathrm{O}^\mathrm{melt}$ that of dissolved H$_2$O, CO$_2$ and CO. $M_\mathrm{S}^\mathrm{melt}$ is the dissolved sulfur and $M_\mathrm{N^{3-}}^\mathrm{melt}$ the nitrogen that is nitride. The factors are $m_\mathrm{O}/m_\mathrm{S}$ and $1.5\,m_\mathrm{O}/m_\mathrm{N}$, with $m$ the atomic masses.

The output `O_kg_total` is $M_\mathrm{O}$, and `O_kg_from_silicate` is the sum of the last 2 terms.

**The budget can be 0 or negative.** This is no error. A planet with little H and C and much S has little oxygen in its volatiles, and all of it can come from the silicate. The smallest possible value has all S as sulfide and all N as nitride: $-(0.499\,M_\mathrm{S} + 1.713\,M_\mathrm{N})$ with melt, and 0 without melt. CALLIOPE refuses a budget below it with a `ValueError`.

## A planet that freezes { #worked-example }

Take a molten mantle with the mass of the Earth's mantle. It has 100 ppmw (parts per million by weight) of H and of C, 300 ppmw of N and 1000 ppmw of S. It starts at 2800 K and 3 log units below the iron-wüstite buffer (IW-3).

All of the sulfur and 8 % of the nitrogen are ions in the melt at the start. They have set $2.18 \times 10^{21}$ kg of oxygen free. This is 62 % of the $3.50 \times 10^{21}$ kg in the volatiles, so the budget is $1.32 \times 10^{21}$ kg.

![Oxygen fugacity and gas pressures of a planet that freezes from molten to 1 percent melt, with the 3 settings](../assets/validation/melt_oxygen_path.svg#only-light){ width="80%" }
![Oxygen fugacity and gas pressures of a planet that freezes from molten to 1 percent melt, with the 3 settings](../assets/validation/melt_oxygen_path_dark.svg#only-dark){ width="80%" }

**How to read the plot.** The planet freezes from left to right. Left: the oxygen fugacity with the 3 settings. An open circle marks a melt with more sulfur than it can hold ([below](#overfull)). Right: 3 gases with `'none'` (dashed) and `'sulfide_nitride'` (solid).

At 1 % melt the planet is at IW+3.1 without the oxygen from the silicate, at IW+0.7 with sulfide, and at IW+0.5 with both. The gas shows it: 65 bar of SO$_2$ against 0.02 bar, and 19 bar of H$_2$ against 170 bar.

## Which planets need it { #size-of-the-effect }

![Difference in oxygen fugacity between the settings sulfide_nitride and none, against the start and the S and N content, at 50, 10, 5 and 1 percent melt](../assets/validation/melt_oxygen_map.avif#only-light){ width="80%" }
![Difference in oxygen fugacity between the settings sulfide_nitride and none, against the start and the S and N content, at 50, 10, 5 and 1 percent melt](../assets/validation/melt_oxygen_map_dark.avif#only-dark){ width="80%" }

**How to read the plot.** Each point is a planet with 200 ppmw of H, 100 ppmw of C and equal contents of S and N (vertical axis). It starts molten at the oxygen fugacity of the horizontal axis. The colour is how much lower the oxygen fugacity is with `'sulfide_nitride'` than with `'none'`. Above the dashed line the melt holds more S or N than it can.

| S and N, each | 50 % melt | 10 % melt | 1 % melt |
|---:|---:|---:|---:|
| 10 ppmw | 0 to 0.04 | 0.01 to 0.05 | 0.02 to 0.05 |
| 100 ppmw | 0 to 0.4 | 0.07 to 0.4 | 0.15 to 0.5 |
| 1000 ppmw | 0.01 to 1.0 | 0.7 to 3.7 | 1.4 to 6.5 |

*Range of the difference \[log units\] for starts from IW-5 to IW+1.*

The effect grows as the melt freezes, because the ions then lose their place. It is largest for a start far below the buffer. There nitrogen is nitride, and the volatiles hold little oxygen of their own.

Above about $10^5$ bar the sign can turn. The nitride content of a melt rises there while it cools, so the melt takes up nitrogen and gives more oxygen to the gas. A planet with 20 000 ppmw of H and 8000 ppmw of N that starts at IW+3 becomes 0.005 log units more oxidised at 5 % melt.

## A melt with too much sulfur or nitrogen { #overfull }

A melt cannot hold any amount of S or N. Above a limit, a separate sulfide liquid or a nitride forms. CALLIOPE has no such phase. It compares the contents with 2 limits and marks the state with `melt_overfull` = 1:

- **Sulfur**, `S_ppmw_limit`: the larger of 2 published limits. Near the buffer it is saturation in liquid FeS for a mantle with 10 wt% FeO, Eq. 29 of Thomas & Wood (2026)[^cite-thomas2026]. Far below the buffer it is Eq. 10 of Namur et al. (2016)[^cite-namur2016] for melts with little FeO.
- **Nitrogen**, `N_ppmw_limit`: 9.5 wt%, the highest content of Dasgupta et al. (2022) in runs with solid nitride.

The oxygen count stays right at such a state. FeS sets 1 O per S free, as sulfide does (FeO + ½ S$_2$ = FeS + ½ O$_2$), and Si$_3$N$_4$ sets 1.5 O per N free (3 SiO$_2$ + 2 N$_2$ = Si$_3$N$_4$ + 3 O$_2$). The **split** of S or N between gas and mantle is what is uncertain: the real gas has a different share of it. The first such state of a process logs 1 warning per element.

## What the laws do not know { #limits }

![Pressure and oxygen fugacity of 10 planets that freeze, against the range of the sulfur and nitrogen data](../assets/validation/melt_oxygen_range.svg#only-light){ width="80%" }
![Pressure and oxygen fugacity of 10 planets that freeze, against the range of the sulfur and nitrogen data](../assets/validation/melt_oxygen_range_dark.svg#only-dark){ width="80%" }

**How to read the plot.** Each circle is a molten planet, and its line is the path to 1 % melt. The shaded box is the range of the nitrogen data, the bar at 1 bar that of the sulfur runs.

- **Pressure.** The sulfur law rests on runs at 1 bar (Gaillard et al. (2022)[^cite-gaillard2022]). Every planet lies far above. The nitrogen law has data up to 82 000 bar.
- **Sulfate.** From 1 to 2 log units above the FMQ buffer on, most sulfur is sulfate, SO$_4^{2-}$, which takes 3 O per S out of the gas (Boulliung & Wood (2023)[^cite-boulliungwood2023], Eq. 3). CALLIOPE has no sulfate, so its count has the wrong sign there.
- **Nitrogen with hydrogen.** A melt with water also holds N bound to H. Such ions set fewer than 1.5 O per N free. The nitride term of Dasgupta et al. (2022) contains them.
- **Iron.** The silicate itself can give or take oxygen: FeO can become Fe$_2$O$_3$ or iron metal. CALLIOPE does not count this. A real mantle can therefore damp the change of the oxygen fugacity.
- **Composition.** The sulfur law uses a melt with 10 wt% FeO at every state.

**Where this is checked.** [Oxygen from dissolved sulfur and nitrogen](../Validation/melt_oxygen.md) on the Validation tab.

[^cite-boulliung2020]: J. Boulliung, E. Füri, C. Dalou, L. Tissandier, L. Zimmermann, Y. Marrocchi, *[Oxygen fugacity and melt composition controls on nitrogen solubility in silicate melts](https://doi.org/10.1016/j.gca.2020.06.020)*, Geochimica et Cosmochimica Acta, 284, 120-133, 2020. [SciX](https://scixplorer.org/abs/2020GeCoA.284..120B/abstract).
[^cite-boulliungwood2023]: J. Boulliung, B. J. Wood, *[Sulfur oxidation state and solubility in silicate melts](https://doi.org/10.1007/s00410-023-02033-9)*, Contributions to Mineralogy and Petrology, 178, 56, 2023. [SciX](https://scixplorer.org/abs/2023CoMP..178...56B/abstract).
[^cite-dasgupta2022]: R. Dasgupta, E. Falksen, A. Pal, C. Sun, *[The fate of nitrogen during parent body partial melting and accretion of the inner Solar System bodies at reducing conditions](https://doi.org/10.1016/j.gca.2022.09.012)*, Geochimica et Cosmochimica Acta, 336, 291-307, 2022. [SciX](https://scixplorer.org/abs/2022GeCoA.336..291D/abstract).
[^cite-gaillard2022]: F. Gaillard, F. Bernadou, M. Roskosz, M. A. Bouhifd, Y. Marrocchi, G. Iacono-Marziano, M. Moreira, B. Scaillet, G. Rogerie, *[Redox controls during magma ocean degassing](https://doi.org/10.1016/j.epsl.2021.117255)*, Earth and Planetary Science Letters, 577, 117255, 2022. [SciX](https://scixplorer.org/abs/2022E%26PSL.57717255G/abstract).
[^cite-libourel2003]: G. Libourel, B. Marty, F. Humbert, *[Nitrogen solubility in basaltic melt. Part I. Effect of oxygen fugacity](https://doi.org/10.1016/S0016-7037(03)00259-X)*, Geochimica et Cosmochimica Acta, 67, 4123-4135, 2003. [SciX](https://scixplorer.org/abs/2003GeCoA..67.4123L/abstract).
[^cite-namur2016]: O. Namur, B. Charlier, F. Holtz, C. Cartier, C. McCammon, *[Sulfur solubility in reduced mafic silicate melts: Implications for the speciation and distribution of sulfur on Mercury](https://doi.org/10.1016/j.epsl.2016.05.024)*, Earth and Planetary Science Letters, 448, 102-114, 2016. [SciX](https://scixplorer.org/abs/2016E%26PSL.448..102N/abstract).
[^cite-oneillmavrogenes2002]: H. St. C. O'Neill, J. A. Mavrogenes, *[The sulfide capacity and the sulfur content at sulfide saturation of silicate melts at 1400 °C and 1 bar](https://doi.org/10.1093/petrology/43.6.1049)*, Journal of Petrology, 43, 1049-1087, 2002. [SciX](https://scixplorer.org/abs/2002JPet...43.1049O/abstract).
[^cite-thomas2026]: R. W. Thomas, B. J. Wood, *[Sulfur speciation in silicate melts at high pressure](https://doi.org/10.1016/j.gca.2026.02.003)*, Geochimica et Cosmochimica Acta, 417, 37-51, 2026.
