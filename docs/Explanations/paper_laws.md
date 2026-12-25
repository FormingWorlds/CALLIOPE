# Solubility under high pressure

**How much gas does a melt hold under a thick atmosphere?** A solubility law gives the content of a gas in the melt at a given pressure. It decides how much of each element stays in the magma ocean, and so the surface pressure.

By default CALLIOPE puts the partial pressure of each gas into its [solubility law](solubility.md). Above about 1 kbar this holds too little CO$_2$, CO and CH$_4$ in the melt, and above about 5 to 8 kbar the content of these 3 gases even falls. Water differs: at 2173 K the default law holds up to 12 % more H$_2$O than `'paper'` between 1 bar and 7.6 kbar, and less above. The [other water law](#water-in-peridotite) of `'paper'` holds more than both between 1 bar and 117 kbar. The key `solubility_laws` selects laws that stay close to the experiments up to the pressures where they were made.

## The 3 settings { #settings }

| `solubility_laws` | H$_2$O | CO$_2$, CO, CH$_4$ | S$_2$ | Gas model |
|---|---|---|---|---|
| `'partial_pressure'` (default) | $524\sqrt{p}$ | the [default laws](solubility.md), with partial pressures | no volume term | both |
| `'linear'` | as the default | $c\,p^n$, no volume term | as the default | both |
| `'paper'` | molecules and OH, with the fugacity | $c\,f^n$ with a volume term, as in the papers | $f$ and a volume term | [real gas](real_gas.md) only |

N$_2$ and the noble gases have the same laws with all 3, in partial pressures. H$_2$ keeps the law of [its own key](h2_melt.md).

## Fugacity and volume { #fugacity-and-volume }

High pressure does 2 things to a gas over a melt.

1. **It pushes the gas in.** The melt responds to the [fugacity](real_gas.md#pressure-and-fugacity) $f$, the pressure that an ideal gas would need to push as hard. In a dense gas $f$ is mostly larger than the partial pressure $p$. Pure CO$_2$ at 2173 K and 10 kbar has $f = 5.7\,p$.
2. **It costs room.** A dissolved molecule fills a volume $V$ in the melt. The higher the pressure, the more work this takes.

Both together give the content $X$ of CO, CH$_4$ and S$_2$ \[ppmw, micrograms per gram of dry melt\]:

$$
X = c\, f^{\,n} \exp\left(-\frac{V\,(P - 1\ \mathrm{bar})}{R\,T}\right),
$$

with $P$ the total pressure \[bar\], $T$ the temperature \[K\], $R$ = 83.14 bar cm$^3$ mol$^{-1}$ K$^{-1}$, and $c$ and $n$ constants of the gas. CO$_2$ has the same law for its mole fraction, and [H$_2$O](#water) for its molecules. The default laws of CO$_2$, CO and CH$_4$ have the exponential but not the fugacity. They count the cost and leave out the push, so they fall too early.

This is pure CO$_2$ at 2173 K, in ppmw:

| $P$ \[bar\] | `'partial_pressure'` | `'linear'` | `'paper'` |
|---:|---:|---:|---:|
| 100 | 45.1 | 45.7 | 45.9 |
| 1000 | 402 | 457 | 475 |
| 10 000 | 1281 | 4570 | 7367 |
| 100 000 | 0.14 | 45 700 | 252 000 |

The setting `'linear'` leaves out both effects. They partly cancel, so it is closer to `'paper'` than the default is, and it needs no real gas. It is a simple law without a source above 1 kbar.

## Water { #water }

**Why does water need its own law?** H$_2$O dissolves in 2 forms. Some molecules stay whole. Others react with an oxygen of the melt and give 2 OH groups:

$$
\mathrm{H_2O + O = 2\,OH}.
$$

At 1 bar almost all the water is OH, and its content follows $\sqrt{f}$. This is the default law. Under pressure the melt fills with whole molecules, whose content follows $f$ itself. Under pure H$_2$O at 10 kbar and 2173 K, they are 63 % of the water with the default constants for [mantle rock](#water-in-peridotite).

Dixon et al. (1995)[^cite-dixon1995] measured both forms in basalt glass. Their model has 2 steps. The mole fraction $m$ of the molecules is

$$
m = K f \exp\left(-\frac{V\,(P - 1\ \mathrm{bar})}{R\,T}\right), \qquad V = 12\ \mathrm{cm^3/mol},
$$

and the mole fraction $x$ of OH is in balance with it:

$$
\ln\frac{x^2}{m\,(1 - m - x)} = -(a + 15.333\,x + 10.894\,m).
$$

The melt then holds $X = m + x/2$ mol of H$_2$O per mol of oxygen, which is $10^6\,(18.015/36.594)\,X/(1 - X)$ ppmw of dry melt. The volume of 12 cm$^3$/mol belongs to the molecules alone. A law that puts it on all the water gives 37 % too little at 6 kbar, and [the test](../Validation/paper_laws.md#h2o) refuses it.

### From basalt to mantle rock { #water-in-peridotite }

Dixon et al. (1995) give $K = 3.28 \times 10^{-5}$ bar$^{-1}$ and $a = 0.403$ for basalt. A magma ocean is made of mantle rock (peridotite), and Sossi et al. (2023)[^cite-sossi2023] measured 524 ppmw at 1 bar in it, about half as much. So 1 of the 2 constants must change. The key `solubility_H2O` selects which one:

| `solubility_H2O` | Changed for peridotite | Kept from basalt | H$_2$O at 10 kbar, 2173 K \[ppmw\] |
|---|---|---|---:|
| `'fit_molecular'` (default) | $K = 6.91 \times 10^{-6}$ bar$^{-1}$ | $a = 0.403$ | 55 500 |
| `'fit_hydroxyl'` | $a = 2.01$ | $K = 3.28 \times 10^{-5}$ bar$^{-1}$ | 226 000 |

Both give 524 ppmw at 1 bar, and no experiment on molten peridotite under high pressure tells them apart. They differ by a factor of 4 at 10 kbar, because the default lowers the molecules too. [This choice](#open-choices) matters for a third of our test planets.

**The value at 1 bar.** The content of Sossi et al. (2023) rests on how strongly OH absorbs infrared light in the glass. With the coefficient of basalt glass, 6.3 m$^2$/mol, it is 524 ppmw. With 5.1 m$^2$/mol for peridotite glass, it is 647 ppmw. The paper calls this second value preliminary, because it comes from a single glass. CALLIOPE uses 524 ppmw in all settings.

## The constants { #constants }

| Gas | $c$ \[ppmw bar$^{-n}$\] | $n$ | $V$ \[cm$^3$/mol\] | Source |
|---|---:|---:|---:|---|
| H$_2$O | [2 forms](#water) | 1 | 12 | Dixon et al. (1995), Eq. 2 and Table 5; Sossi et al. (2023), Eq. 11 |
| CO$_2$ | 0.457 | 1 | 23 | Dixon et al. (1995), Eq. 6; $V$ measured by Pan et al. (1991)[^cite-pan1991] |
| CO | 0.426 | 0.876 | 17.4 | Armstrong et al. (2015)[^cite-armstrong2015], Eq. 10 |
| CH$_4$ | 0.0138 | 1 | 26.85 | Ardia et al. (2013)[^cite-ardia2013], Eqs. 7a and 8 |
| S$_2$ | from $T$, FeO and $f_{\mathrm{O}_2}$ | 0.5 | 10.72 | Gaillard et al. (2022)[^cite-gaillard2022], Eq. 10; $V$: Thomas & Wood (2026)[^cite-thomaswood2026], Eq. 14 |
| N$_2$ | as [the default](solubility.md) | | | Dasgupta et al. (2022)[^cite-dasgupta2022], Eq. 10 |

### Why these values { #why-these-values }

4 choices need a reason.

- **CO$_2$ per dry melt.** Dixon et al. (1995) give the mole fraction $x$ of CO$_2$. CALLIOPE multiplies the content with the mass of the melt without its gases, so it uses $x/(1-x)$.
- **Temperature in the volume term of CO.** Eq. 10 of Armstrong et al. (2015) has a pressure term but no $T$. Their own glasses were made at 1673 K. We read the term as $V P/(RT)$ at this temperature, which gives $V$, and then use the $T$ of the melt. The 7 glasses of Stanley et al. (2014)[^cite-stanley2014] at 2.0 to 3.2 GPa and 1511 to 1617 °C agree with this reading. With $f_\mathrm{CO}$ from their $f_{\mathrm{O}_2}$ and graphite, the typical error of the law is 0.13 in $\log_{10}$ of the C content, and 0.20 without the $T$. This is a weak test, because Armstrong et al. fitted Eq. 10 to these glasses too, and the paper says that the pressure term rests on "very few data" (p. 298).
- **Volume of S.** Thomas & Wood (2026) measured how much S melts hold at 1400 °C between 3 and 25 kbar. The content falls as $10^{-0.056\,P/T}$, which is 10.72 cm$^3$ per mol of S. Boulliung & Wood (2023)[^cite-boulliungwood2023] give 6.2 cm$^3$/mol, but this is the volume difference of solid FeS and FeO, not a value from a melt. At 100 kbar and 2173 K the law is used at 4 times the pressure and 500 K above the temperature of the experiments. The value decides [where the S is](#effect) in a deep magma ocean.
- **N$_2$ takes the partial pressure.** Dasgupta et al. (2022) fitted their law to the partial pressure and the total pressure. With the fugacity it [misses their own glasses](../Validation/paper_laws.md#n2) by a typical factor of 14, in place of 1.8. Their contents are per gram of glass with its gases; CALLIOPE uses them per gram of dry melt, which are equal to 1 % for N contents below 1 %.

## Above the maximum { #maximum }

The content rises with pressure while 1 mol of the gas fills more than $V/n$. A gas shrinks under pressure, so above some pressure the formula falls. **CALLIOPE keeps each content at this maximum.** No measurement reaches it.

| Pressure of the maximum \[kbar\] | H$_2$O | CO$_2$ | CO | CH$_4$ | S$_2$ |
|---|---:|---:|---:|---:|---:|
| 1500 K | 123 | 82 | 91 | 35 | 274 |
| 2173 K | 156 | 109 | 129 | 49 | 394 |
| 3000 K | 198 | 143 | 175 | 68 | above 1000 |
| 4000 K | 250 | 187 | 232 | 90 | above 1000 |

At a fixed composition of the gas no content then falls when the pressure rises. The composition itself changes, though: pressure turns CO$_2$ into CO, which dissolves less. So 1 budget of carbon can still have [several states](mass_balance.md#several-states-real-gas), and CALLIOPE takes the one with the lowest pressure.

## What it changes { #effect }

We solved 92 test planets with a real gas, fully molten at 2173 K. Their mantles have 0.2 to 9 Earth masses and hold 0.001 to 4 % of H and 0.001 to 1 % each of C, N and S by mass, at $\Delta\mathrm{IW}$ from -6 to +6. The set covers extremes; it is not a sample of real planets. This table changes 1 law at a time from the default to `'paper'`:

| Law changed | Planets whose pressure moves by more than 10 % | Range of the change |
|---|---:|---:|
| H$_2$O | 14 | -47 to +9 % |
| CO | 18 | -63 to 0 % |
| CO$_2$ | 10 | -69 to 0 % |
| S$_2$ | 0 | -4 to +2 % |
| CH$_4$ | 0 | -0.8 to 0 % |
| N$_2$ | 0 | 0 % |
| all 6 | 34 | -69 to +10 % |

The pressure mostly falls, because the melt takes up more of the gas. Below about 5 kbar the melt holds a little less H$_2$O than with the default, and the pressure rises. With `'linear'`, 17 planets move, by up to -52 %.

The total pressure says little about S, because S is a small part of most of these gases. In 5 of the planets near 60 kbar, the melt holds 5 % of the S with the default laws and 59 to 60 % with `'paper'`. With 6.2 in place of 10.72 cm$^3$/mol it would hold 85 to 87 %.

### Open choices { #open-choices }

The data leave some choices open. The same planets show how much each one matters, against `'paper'` with its defaults. The rows at 4000 K keep the oxygen mass of each planet from 2173 K:

| Other choice | $T$ \[K\] | Planets whose pressure moves by more than 10 % | Largest change |
|---|---:|---:|---:|
| `'fit_hydroxyl'` for the [water law](#water-in-peridotite) | 2173 | 29 | -52 % |
| 647 ppmw of H$_2$O at 1 bar, not 524 | 2173 | 21, all lower | -32 % |
| volume of whole H$_2$O molecules of 10 cm$^3$/mol, not 12 | 2173 | 15, all lower | -46 % |
| water from H$_2$, [the full term](#limits-of-water) | 2173 | 28, all lower | -64 % |
| temperature slope of water by Thompson et al. (2025)[^cite-thompson2025] | 4000 | 1 | -12 % |
| temperature slope of water by Sossi et al. (2023) | 4000 | 43 of 91, all higher | +137 % |
| [no $T$ in the volume term](#why-these-values) of CO | 2173 | 7 | +122 % |

With the slope of Sossi et al. (2023), 1 of the 92 planets finds no state at 4000 K.

## Limits { #limits }

### Water { #limits-of-water }

- **Water at 1 bar and temperature.** CALLIOPE keeps 524 ppmw at every temperature. The data [disagree on the change](#open-choices). If we extend the fits to 4000 K, the melt holds 6 % more water than at 2173 K after Thompson et al. (2025), and half as much after Sossi et al. (2023). Nobody measured water above about 2200 K.
- **Water from H$_2$.** Sossi et al. (2023), Eq. 11, add $183\sqrt{f_\mathrm{H_2}}$ ppmw of water from H$_2$. CALLIOPE leaves this out, because this water takes its oxygen from Fe$^{3+}$ in the melt. All Fe$^{3+}$ of the mantle is used up at about 5 bar of H$_2$. Measurements at 0.4 to 1 bar of H$_2$ by Thompson et al. (2025) allow at most about 1/7 of the term.
- **Water and melt become 1 fluid.** Under pure H$_2$O at 100 kbar, `'paper'` with its default water law gives 2.8 g of H$_2$O per gram of dry melt at 2173 K, and 9.5 g at 3000 K and above. Mibe et al. (2007)[^cite-mibe2007] found that the border between hydrous peridotite melt and water vanishes at 38 ± 2 kbar and about 1000 °C. Above it, a separate melt under a gas of H$_2$O is a simplification. The law stops at a mole fraction of 0.95 of whole molecules, which is this 9.5 g.
- **H$_2$O above 6 kbar.** Mitchell et al. (2017)[^cite-mitchell2017] found that basalt holds at least 20.6 % of H$_2$O by weight at 10 kbar and 1200 °C. The law with the constants of basalt gives 14.5 %. A smaller volume of the molecules would close this gap, but not at higher pressure: the same paper estimates about 40 % at 20 kbar (read from their Fig. 11), where the law gives 32 % with 12 cm$^3$/mol, 50 % with 10 and 85 % with 8. CALLIOPE keeps 12.

### All laws { #limits-of-all-laws }

- **Temperature.** The experiments were made at 1100 to 1200 °C (H$_2$O in basalt), 1200 to 1600 °C (CO$_2$), 1340 to 1617 °C (CO), 1400 to 1450 °C (CH$_4$) and 1400 °C (volume of S). A magma ocean at 2173 to 4000 K is hotter. Only the volume term and the fugacity know the temperature. No warning says this, and `solubility_mark` has no mark for temperature.
- **Melt.** The carbon laws and the pressure part of the water law come from basalt, not from peridotite.
- **Pressure.** The output [`solubility_mark`](../How-to/configuration.md#optional-solubility-laws) is 1 above the experiments and 2 where a content is held at its maximum. The experiments end at 6.1 kbar (H$_2$O, Hamilton et al. 1964[^cite-hamilton1964]), 15 kbar (CO$_2$), 30 kbar (CH$_4$), 32 kbar (CO) and 82 kbar (N$_2$). S$_2$ never sets the mark, although its volume rests on data up to 25 kbar.
- **Each gas dissolves alone.** Dixon et al. (1995) count the melt, the H$_2$O and the CO$_2$ in each mole fraction. CALLIOPE leaves the other gas out. This moves the pressure of the test planets by at most 0.4 %.
- **CO$_2$ at 15 kbar.** The law gives 20 to 26 % more than the measurement.
- **Dissolved S and N have no upper bound.** In a gas of almost pure S$_2$ or N$_2$ at tens of kbar the formulas pass 100 % of the melt. A content that is negative or infinite stops the solve with `RuntimeError`.

**Where this is checked.** [Solubility under high pressure](../Validation/paper_laws.md) on the Validation tab.

[^cite-ardia2013]: P. Ardia, M. M. Hirschmann, A. C. Withers, B. D. Stanley, *[Solubility of CH$_4$ in a synthetic basaltic melt, with applications to atmosphere-magma ocean-core partitioning of volatiles and to the evolution of the Martian atmosphere](https://doi.org/10.1016/j.gca.2013.03.028)*, Geochimica et Cosmochimica Acta, 114, 52-71, 2013. [SciX](https://scixplorer.org/abs/2013GeCoA.114...52A/abstract).
[^cite-armstrong2015]: L. S. Armstrong, M. M. Hirschmann, B. D. Stanley, E. G. Falksen, S. D. Jacobsen, *[Speciation and solubility of reduced C-O-H-N volatiles in mafic melt: implications for volcanism, atmospheric evolution, and deep volatile cycles in the terrestrial planets](https://doi.org/10.1016/j.gca.2015.07.007)*, Geochimica et Cosmochimica Acta, 171, 283-302, 2015. [SciX](https://scixplorer.org/abs/2015GeCoA.171..283A/abstract).
[^cite-boulliungwood2023]: J. Boulliung, B. J. Wood, *[Sulfur oxidation state and solubility in silicate melts](https://doi.org/10.1007/s00410-023-02033-9)*, Contributions to Mineralogy and Petrology, 178, 56, 2023. [SciX](https://scixplorer.org/abs/2023CoMP..178...56B/abstract).
[^cite-dasgupta2022]: R. Dasgupta, E. Falksen, A. Pal, C. Sun, *[The fate of nitrogen during parent body partial melting and accretion of the inner Solar System bodies at reducing conditions](https://doi.org/10.1016/j.gca.2022.09.012)*, Geochimica et Cosmochimica Acta, 336, 291-307, 2022. [SciX](https://scixplorer.org/abs/2022GeCoA.336..291D/abstract).
[^cite-dixon1995]: J. E. Dixon, E. M. Stolper, J. R. Holloway, *[An experimental study of water and carbon dioxide solubilities in mid-ocean ridge basaltic liquids. Part I: Calibration and solubility models](https://doi.org/10.1093/oxfordjournals.petrology.a037267)*, Journal of Petrology, 36, 1607-1631, 1995. [SciX](https://scixplorer.org/abs/1995JPet...36.1607D/abstract).
[^cite-gaillard2022]: F. Gaillard, F. Bernadou, M. Roskosz, M. A. Bouhifd, Y. Marrocchi, G. Iacono-Marziano, M. Moreira, B. Scaillet, G. Rogerie, *[Redox controls during magma ocean degassing](https://doi.org/10.1016/j.epsl.2021.117255)*, Earth and Planetary Science Letters, 577, 117255, 2022. [SciX](https://scixplorer.org/abs/2022E%26PSL.57717255G/abstract).
[^cite-hamilton1964]: D. L. Hamilton, C. W. Burnham, E. F. Osborn, *[The solubility of water and effects of oxygen fugacity and water content on crystallization in mafic magmas](https://doi.org/10.1093/petrology/5.1.21)*, Journal of Petrology, 5, 21-39, 1964. [SciX](https://scixplorer.org/abs/1964JPet....5...21H/abstract).
[^cite-mibe2007]: K. Mibe, M. Kanzaki, T. Kawamoto, K. N. Matsukage, Y. Fei, S. Ono, *[Second critical endpoint in the peridotite-H$_2$O system](https://doi.org/10.1029/2005JB004125)*, Journal of Geophysical Research, 112, B03201, 2007. [SciX](https://scixplorer.org/abs/2007JGRB..112.3201M/abstract).
[^cite-mitchell2017]: A. L. Mitchell, G. A. Gaetani, J. A. O'Leary, E. H. Hauri, *[H$_2$O solubility in basalt at upper mantle conditions](https://doi.org/10.1007/s00410-017-1401-x)*, Contributions to Mineralogy and Petrology, 172, 85, 2017. [SciX](https://scixplorer.org/abs/2017CoMP..172...85M/abstract).
[^cite-pan1991]: V. Pan, J. R. Holloway, R. L. Hervig, *[The pressure and temperature dependence of carbon dioxide solubility in tholeiitic basalt melts](https://doi.org/10.1016/0016-7037(91)90130-W)*, Geochimica et Cosmochimica Acta, 55, 1587-1595, 1991. [SciX](https://scixplorer.org/abs/1991GeCoA..55.1587P/abstract).
[^cite-sossi2023]: P. A. Sossi, P. M. E. Tollan, J. Badro, D. J. Bower, *[Solubility of water in peridotite liquids and the prevalence of steam atmospheres on rocky planets](https://doi.org/10.1016/j.epsl.2022.117894)*, Earth and Planetary Science Letters, 601, 117894, 2023. [SciX](https://scixplorer.org/abs/2023E%26PSL.60117894S/abstract).
[^cite-stanley2014]: B. D. Stanley, M. M. Hirschmann, A. C. Withers, *[Solubility of C-O-H volatiles in graphite-saturated martian basalts](https://doi.org/10.1016/j.gca.2013.12.013)*, Geochimica et Cosmochimica Acta, 129, 54-76, 2014. [SciX](https://scixplorer.org/abs/2014GeCoA.129...54S/abstract).
[^cite-thomaswood2026]: R. W. Thomas, B. J. Wood, *[Sulfur speciation in silicate melts at high pressure](https://doi.org/10.1016/j.gca.2026.02.003)*, Geochimica et Cosmochimica Acta, 417, 37-51, 2026. [SciX](https://scixplorer.org/abs/2026GeCoA.417...37T/abstract).
[^cite-thompson2025]: M. A. Thompson, P. A. Sossi, D. J. Bower, A. Shahar, C. Liebske, J. Allaz, *[Water solubility in silicate melts: The effects of melt composition under reducing conditions and implications for nebular ingassing on rocky planets](https://doi.org/10.1016/j.chemgeo.2025.123048)*, Chemical Geology, 695, 123048, 2025. [SciX](https://scixplorer.org/abs/2025ChGeo.69523048T/abstract).
