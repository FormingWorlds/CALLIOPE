# Solubility under high pressure

**How much gas does a melt hold under a thick atmosphere?** By default CALLIOPE puts the partial pressure of each gas into its [solubility law](solubility.md). Above about 1 kbar this holds too little CO$_2$, CO and CH$_4$ in the melt, and above about 5 to 8 kbar the content even falls. The key `solubility_laws` selects laws that stay close to the experiments up to the pressures where they were made.

## The 3 settings { #settings }

| `solubility_laws` | CO$_2$, CO, CH$_4$ | S$_2$ | Gas model |
|---|---|---|---|
| `'partial_pressure'` (default) | laws of the [previous page](solubility.md), with partial pressures | no volume term | both |
| `'linear'` | $c\,p^n$, no volume term | as the default | both |
| `'paper'` | $c\,f^n$ with a volume term, as in the papers | $f$ and a volume term | [real gas](real_gas.md) only |

N$_2$ has the same law with all 3. H$_2$ keeps the law of [its own key](h2_melt.md).

!!! warning "The law of water is not chosen yet"
    With `'paper'` a solve raises `ValueError`, because the law of H$_2$O for this setting is not decided. The laws of the other 5 gases are in the module [`calliope.paper_laws`](../Reference/api/calliope.paper_laws.md) and you can call them there.

## Fugacity and volume { #fugacity-and-volume }

High pressure does 2 things to a gas over a melt.

1. **It pushes the gas in.** The melt responds to the [fugacity](real_gas.md#pressure-and-fugacity) $f$, the pressure that an ideal gas would need to push as hard. In a dense gas $f$ is larger than the partial pressure $p$. Pure CO$_2$ at 2173 K and 10 kbar has $f = 5.7\,p$.
2. **It costs room.** A dissolved molecule fills a volume $V$ in the melt. The higher the pressure, the more work this takes.

Both together give the content $X$ of the melt \[ppmw, micrograms per gram of dry melt\]:

$$
X = c\, f^{\,n} \exp\left(-\frac{V\,(P - 1\ \mathrm{bar})}{R\,T}\right),
$$

with $P$ the total pressure \[bar\], $T$ the temperature \[K\], $R$ = 83.14 bar cm$^3$ mol$^{-1}$ K$^{-1}$, and $c$ and $n$ constants of the gas. The default laws of CO$_2$, CO and CH$_4$ have the exponential but not the fugacity. They count the cost and leave out the push, so they fall too early.

This is pure CO$_2$ at 2173 K, in ppmw:

| $P$ \[bar\] | `'partial_pressure'` | `'linear'` | `'paper'` |
|---:|---:|---:|---:|
| 100 | 45.1 | 45.7 | 45.9 |
| 1000 | 402 | 457 | 475 |
| 10 000 | 1281 | 4570 | 7367 |
| 100 000 | 0.14 | 45 700 | 252 000 |

The setting `'linear'` leaves out both effects. They partly cancel, so it is closer to `'paper'` than the default is, and it needs no real gas. It is a simple law without a source above 1 kbar.

## The constants { #constants }

| Gas | $c$ \[ppmw bar$^{-n}$\] | $n$ | $V$ \[cm$^3$/mol\] | Source |
|---|---:|---:|---:|---|
| CO$_2$ | 0.457 | 1 | 23 | Dixon et al. (1995)[^cite-dixon1995], Eq. 6; $V$ measured by Pan et al. (1991)[^cite-pan1991] |
| CO | 0.426 | 0.876 | 17.4 | Armstrong et al. (2015)[^cite-armstrong2015], Eq. 10 |
| CH$_4$ | 0.0138 | 1 | 26.85 | Ardia et al. (2013)[^cite-ardia2013], Eqs. 7a and 8 |
| S$_2$ | Gaillard et al. (2022)[^cite-gaillard2022], Eq. 10 | 0.5 | 10.72 | $V$: Thomas & Wood (2026)[^cite-thomaswood2026], abstract |
| N$_2$ | as [the default](solubility.md) | | | Dasgupta et al. (2022)[^cite-dasgupta2022], Eq. 10 |

4 choices need a reason.

- **CO$_2$ per dry melt.** Dixon et al. (1995) give the mole fraction $x$ of CO$_2$. CALLIOPE multiplies the content with the mass of the melt without its gases, so it uses $x/(1-x)$.
- **Temperature in the volume term of CO.** Eq. 10 of Armstrong et al. (2015) has a pressure term but no $T$. Their own glasses were made at 1673 K. We read the term as $V P/(RT)$ at this temperature, which gives $V$, and then use the $T$ of the melt. We know no data that test this, and the paper says that the pressure term rests on "very few data" (p. 298). Without $T$, 7 of 92 test planets change their pressure by more than 10 %. The 2 richest in CO change by +107 % and +42 %.
- **Volume of S.** Thomas & Wood (2026)[^cite-thomaswood2026] measured how much S melts hold at 1400 °C between 1 bar and 25 kbar. The content falls as $10^{-0.056\,P/T}$, which is 10.72 cm$^3$ per mol of S. Boulliung & Wood (2023)[^cite-boulliungwood2023] give 6.2 cm$^3$/mol, but this is the volume difference of solid FeS and FeO, not a value from a melt. At 100 kbar and 2173 K the law is used at 4 times the pressure and 500 K above the temperature of the experiments. The value decides [where the S is](#effect) in a deep magma ocean.
- **N$_2$ takes the partial pressure.** Dasgupta et al. (2022) fitted their law to the partial pressure and the total pressure. With the fugacity it [misses their own glasses](../Validation/paper_laws.md#n2) by a typical factor of 14, in place of 1.8.

## Above the maximum { #maximum }

The fugacity term wins while 1 mol of the gas fills more than $V/n$. A gas shrinks under pressure, so at some pressure the volume term wins and the formula falls. **CALLIOPE keeps each content at this maximum.** No measurement reaches it, and a content that falls would let 1 budget have [more than 1 atmosphere](mass_balance.md#more-than-one-root).

| Pressure of the maximum \[kbar\] | CO$_2$ | CO | CH$_4$ | S$_2$ |
|---|---:|---:|---:|---:|
| 1500 K | 82 | 91 | 35 | 285 |
| 2173 K | 109 | 129 | 49 | 351 |
| 3000 K | 143 | 175 | 68 | 388 |
| 4000 K | 187 | 232 | 90 | above 1000 |

## What it changes { #effect }

We solved 92 test planets at 2173 K with a real gas, and changed 1 law at a time from the default to `'paper'`:

| Law changed | Planets whose pressure moves by more than 10 % | Largest change |
|---|---:|---:|
| CO | 18 | -63 % |
| CO$_2$ | 10 | -69 % |
| S$_2$ | 0 | -5 % |
| CH$_4$ | 0 | -0.7 % |
| N$_2$ | 0 | 0 % |
| all 5 | 20 | -69 % |

The pressure falls, because the melt takes up more of the gas. The planets that move most have a gas of mainly CO$_2$ or CO. With `'linear'`, 17 planets move, by up to -52 %.

The pressure hides the S, which is a small part of most of these gases. In 5 of the planets near 100 kbar, the melt holds 6 % of the S with the default law and 29 % with `'paper'`. With 6.2 in place of 10.72 cm$^3$/mol it would hold 84 to 85 %.

## Limits { #limits }

- **Temperature.** The experiments were made at 1200 to 1600 °C (CO$_2$), 1340 to 1617 °C (CO), 1400 to 1450 °C (CH$_4$) and 1400 °C (volume of S). A magma ocean at 2173 to 4000 K is hotter. Only the volume term and the fugacity know the temperature.
- **Melt.** All 3 carbon laws come from basalt, not from peridotite.
- **Pressure.** The output `solubility_mark` is 1 above the experiments: 15 kbar (CO$_2$), 30 kbar (CH$_4$), 32 kbar (CO) and 82 kbar (N$_2$). It is 2 where a content is held at its maximum. A gas counts if it brings more than 1 % of the H, C or N of the melt. S$_2$ never sets the mark, although its volume rests on data up to 25 kbar. CALLIOPE logs 1 line per mark and Python process that names the gases.
- **CO$_2$ at 15 kbar.** The law gives 19 to 25 % more than the measurement.
- **Dissolved S and N have no upper bound.** In a gas of almost pure S$_2$ or N$_2$ at tens of kbar the formulas pass 100 % of the melt. A content that is negative or infinite stops the solve with `RuntimeError`.

**Where this is checked.** [Solubility under high pressure](../Validation/paper_laws.md) on the Validation tab.

[^cite-ardia2013]: P. Ardia, M. M. Hirschmann, A. C. Withers, B. D. Stanley, *[Solubility of CH$_4$ in a synthetic basaltic melt, with applications to atmosphere-magma ocean-core partitioning of volatiles and to the evolution of the Martian atmosphere](https://doi.org/10.1016/j.gca.2013.03.028)*, Geochimica et Cosmochimica Acta, 114, 52-71, 2013. [SciX](https://scixplorer.org/abs/2013GeCoA.114...52A/abstract).
[^cite-armstrong2015]: L. S. Armstrong, M. M. Hirschmann, B. D. Stanley, E. G. Falksen, S. D. Jacobsen, *[Speciation and solubility of reduced C-O-H-N volatiles in mafic melt: implications for volcanism, atmospheric evolution, and deep volatile cycles in the terrestrial planets](https://doi.org/10.1016/j.gca.2015.07.007)*, Geochimica et Cosmochimica Acta, 171, 283-302, 2015. [SciX](https://scixplorer.org/abs/2015GeCoA.171..283A/abstract).
[^cite-boulliungwood2023]: J. Boulliung, B. J. Wood, *[Sulfur oxidation state and solubility in silicate melts](https://doi.org/10.1007/s00410-023-02033-9)*, Contributions to Mineralogy and Petrology, 178, 56, 2023. [SciX](https://scixplorer.org/abs/2023CoMP..178...56B/abstract).
[^cite-dasgupta2022]: R. Dasgupta, E. Falksen, A. Pal, C. Sun, *[The fate of nitrogen during parent body partial melting and accretion of the inner Solar System bodies at reducing conditions](https://doi.org/10.1016/j.gca.2022.09.012)*, Geochimica et Cosmochimica Acta, 336, 291-307, 2022. [SciX](https://scixplorer.org/abs/2022GeCoA.336..291D/abstract).
[^cite-dixon1995]: J. E. Dixon, E. M. Stolper, J. R. Holloway, *[An experimental study of water and carbon dioxide solubilities in mid-ocean ridge basaltic liquids. Part I: Calibration and solubility models](https://doi.org/10.1093/oxfordjournals.petrology.a037267)*, Journal of Petrology, 36, 1607-1631, 1995. [SciX](https://scixplorer.org/abs/1995JPet...36.1607D/abstract).
[^cite-gaillard2022]: F. Gaillard, F. Bernadou, M. Roskosz, M. A. Bouhifd, Y. Marrocchi, G. Iacono-Marziano, M. Moreira, B. Scaillet, G. Rogerie, *[Redox controls during magma ocean degassing](https://doi.org/10.1016/j.epsl.2021.117255)*, Earth and Planetary Science Letters, 577, 117255, 2022. [SciX](https://scixplorer.org/abs/2022E%26PSL.57717255G/abstract).
[^cite-pan1991]: V. Pan, J. R. Holloway, R. L. Hervig, *[The pressure and temperature dependence of carbon dioxide solubility in tholeiitic basalt melts](https://doi.org/10.1016/0016-7037(91)90130-W)*, Geochimica et Cosmochimica Acta, 55, 1587-1595, 1991. [SciX](https://scixplorer.org/abs/1991GeCoA..55.1587P/abstract).
[^cite-thomaswood2026]: R. W. Thomas, B. J. Wood, *[Sulfur speciation in silicate melts at high pressure](https://doi.org/10.1016/j.gca.2026.02.003)*, Geochimica et Cosmochimica Acta, 417, 37-51, 2026. [SciX](https://scixplorer.org/abs/2026GeCoA.417...37T/abstract).
