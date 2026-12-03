# O and Si exchange with the silicate

How much O and Si does the metal take from the silicate when the core forms, and how does that change the mantle?

**The short answer.** With `exchange` on, the [core and mantle split](core_split.md) lets the metal take O from the FeO and Si from the SiO2 of the silicate. The Si reaction gives FeO back to the silicate, so the mantle gets more FeO and becomes more oxidised. CALLIOPE solves the closed balance of Fe, O and Si until 2 exchange laws hold: Fe, O and Si move only between the metal and the silicate, so the total of each stays the same. The metal O and Si, the end silicate and the redox state $\Delta\mathrm{IW}$ are then results, not inputs. For an Earth-mass planet at 60 GPa and 4000 K the metal holds 4.9 wt% O and 7.2 wt% Si, and the mantle FeO rises from 8.1 to 15.4 wt%.

To run it, follow [Step 6 of the core split tutorial](../Tutorials/core_split.md#step-6-let-the-metal-take-o-and-si). Every argument and output is in the [partition file reference](../Reference/partition_file.md#o-and-si-exchange).

## The 2 reactions

The metal takes O by breaking FeO, and Si by reducing SiO2 with Fe of the metal:

$$
\mathrm{FeO} = \mathrm{Fe} + \mathrm{O}, \qquad \mathrm{SiO_2} + 2\,\mathrm{Fe} = \mathrm{Si} + 2\,\mathrm{FeO}.
$$

The second reaction is Eq. 6 of Rubie et al. (2015)[^cite-rubie2015], p. 93. Each Si that enters the metal puts 2 FeO into the silicate. This is why core formation can oxidise the mantle.

Each reaction has an exchange coefficient $K_\mathrm{D}$, as Fischer et al. (2015)[^cite-fischer2015] define it on p. 182. Here $x$ is a mole fraction in the metal and $X$ a mole fraction in the silicate, with one mole per mole of cations (the single-cation basis):

$$
K_\mathrm{D}(\mathrm{O}) = \frac{x_\mathrm{Fe}\,x_\mathrm{O}}{X_\mathrm{FeO}}, \qquad
K_\mathrm{D}(\mathrm{Si}) = \frac{x_\mathrm{Si}\,X_\mathrm{FeO}^2}{X_\mathrm{SiO_2}\,x_\mathrm{Fe}^2}.
$$

The metal mole fractions $x$ leave out H and C. They are the $x'$ of the [core split](core_split.md#the-redox-state); this page drops the prime. The laws `fischer2015_t2` give $\log_{10} K_\mathrm{D} = a + b/T + cP/T$ (their Eq. 2) with the values of their Table 2, p. 184 ([the packaged laws](../Validation/core_split_exchange.md#the-packaged-o-and-si-laws)).

## The redox state is a result

$\Delta\mathrm{IW}$ is the oxygen fugacity relative to the iron-wüstite buffer, $2\log_{10}(X_\mathrm{FeO}/x_\mathrm{Fe})$. Without `exchange` it is an input of the split. With `exchange` the balance sets $X_\mathrm{FeO}$ and $x_\mathrm{Fe}$, so it also sets $\Delta\mathrm{IW}$. The split therefore refuses a `dIW` argument with `exchange`. The H, C, N and S laws read the result, `flags['balance']['dIW_eq']`.

## The mass balance

The metal starts as pure Fe. The H, C, N and S of the split are added to it and take no part in the exchange. The silicate starts with the composition `oxides`. Fe, O and Si move only between the 2 reservoirs, so the code checks 3 ledgers: Fe, O and Si each close to $10^{-12}$ of their start. It also checks the end metal and end silicate masses to $10^{-12}$.

The exchange changes the masses. The O reaction moves O and the Fe of the broken FeO into the metal. The Si reaction moves Si into the metal and takes 2 Fe out of it. The code chooses the start Fe so that the end metal, with its H, C, N and S, has the mass `M_metal`, and the end silicate the mass `M_silicate`. `flags['balance']['M_metal_start']` gives that start Fe mass.

The oxides are used as given, not scaled to 100 wt%. A part of the silicate that `oxides` does not list stays in the silicate mass and takes no part in the exchange.

## How the solver finds the balance

The moved O and Si are 2 unknowns. For a given Si, the code finds the O that meets the O law with a bracketed root search. It then finds the Si that meets the Si law, with the O of each try solved again. The bracket of each unknown is the range of moles that can move, from 0 to the whole reservoir that supplies it. Each unknown is written as a share of its bracket, so a reservoir that almost runs out keeps its precision. The miss of each law, in log10, must change sign between the 2 ends of its bracket; when it does not, the code raises `ValueError`. With constant $K_\mathrm{D}$ the balance has 1 root: the 2 laws are the conditions for a minimum of the ideal Gibbs energy, which is convex in the 2 moved amounts. A $K_\mathrm{D}$ of Si that varies with $\Delta\mathrm{IW}$ breaks this when O also exchanges; a constant $D$ of Si can then give 3 roots, so the split refuses it.

The H, C, N and S of the metal change the mole fractions, and the end metal changes their laws. The split therefore repeats the balance inside its fixed point on these elements. After the fixed point, a final balance runs at the returned H, C, N and S. `flags[e]['D_residual']` then measures how well each law of H, C, N and S holds on that metal. The split raises `RuntimeError` when it is above $10^{-9}$.

## A worked example

Take the masses of the Earth's core and mantle, $1.94 \times 10^{24}$ kg of metal and $4.03 \times 10^{24}$ kg of KLB1 silicate (8.1 wt% FeO), at 60 GPa and 4000 K. At this point $\log_{10} K_\mathrm{D}$ is -0.020 for O and -2.075 for Si. The balance ends with:

- 4.86 wt% O and 7.21 wt% Si in the metal;
- 15.4 wt% FeO in the silicate;
- $\Delta\mathrm{IW} = -1.65$.

Both laws are inside the ranges of their data here.

## How reliable it is

The laws have an uncertainty. Supplement Tables A7 and A8 of Fischer et al. (2015) give the covariance of $a$, $b$ and $c$. At 60 GPa and 4000 K the 1-sigma uncertainty of $\log_{10} K_\mathrm{D}$, from the full covariance, is 0.075 for O and 0.106 for Si. Each row of the table below shifts $a$ of one law by this amount, so that law moves by 1 sigma at 60 GPa and 4000 K. The 1-sigma of $a$ alone is larger (0.42 for O, 0.33 for Si), because $a$, $b$ and $c$ are correlated. The split of the example above changes to:

| Law shifted | Metal O (wt%) | Metal Si (wt%) | Silicate FeO (wt%) | $\Delta\mathrm{IW}$ |
|---|---|---|---|---|
| none | 4.86 | 7.21 | 15.38 | -1.65 |
| O, -1 sigma | 4.07 | 6.85 | 16.08 | -1.64 |
| O, +1 sigma | 5.79 | 7.66 | 14.57 | -1.67 |
| Si, -1 sigma | 4.45 | 6.57 | 14.67 | -1.72 |
| Si, +1 sigma | 5.31 | 7.90 | 16.09 | -1.59 |

The numerical error is much smaller. Over 309 exchange splits (9 Earth-like points and 300 random planets) the largest `D_residual` is $4 \times 10^{-13}$.

## Limits

- **Ideal mixing.** The activity coefficients of O and Si are 1, as in the fit of the laws. CALLIOPE does not use the composition terms of Fischer et al. (2015), Section 4.2.
- **A law outside the range of its data.** The split flags it at $\Delta\mathrm{IW}$ of the result, in `flags['O']` and `flags['Si']`, logs one warning per law in each process, and does not move the point.
- **A Si law written as $D$.** A mole-basis $D$ law of Si takes the form $\log_{10} K_\mathrm{D} = \log_{10} D + \Delta\mathrm{IW}$. It must have no NBO/T term ($e = 0$), no `eps` terms, and $d \cdot$ `dIW_factor` $\le 0$. With O exchanged it must have $d \cdot$ `dIW_factor` $= -1$, the law of Si$^{4+}$, so that $K_\mathrm{D}$ is constant ([why](#how-the-solver-finds-the-balance)). Otherwise `PartitionTableError` names the field.
- **States and inputs the split refuses.** `ValueError`: oxides above 100 wt% or with no cation other than Fe and Si; a silicate that alone reduces to more Fe, O and Si than the end metal holds; an end FeO cation fraction below $10^{-6}$ (laws far outside their data); an end metal iron mass fraction below $10^{-8}$. `RuntimeError`: a law residual or a ledger off its tolerance. The [reference](../Reference/partition_file.md#o-and-si-exchange) lists each rule.
- **One stage.** The balance is one equilibrium of the whole metal with the whole silicate. It does not follow an accretion history. A single stage from a pure Fe metal at Earth-like conditions ends with more FeO in the mantle than the Earth has today (see [the single stage of Siebert et al. (2012)](../Validation/core_split_exchange.md#the-single-stage-of-siebert-et-al-2012)[^cite-siebert2012]).
- **The new silicate stays in CALLIOPE.** The end silicate is a result of the split only. A structure model that uses its own mantle composition, such as the MgSiO3 mantle of Zalmoxis, does not see the change of FeO.

**Where this is checked.** The [O and Si exchange](../Validation/core_split_exchange.md) page checks each reaction against its polynomial, the limit of a very large silicate, the packaged laws, and a published single stage.

[^cite-rubie2015]: D. C. Rubie, S. A. Jacobson, A. Morbidelli, D. P. O'Brien, E. D. Young, J. de Vries, F. Nimmo, H. Palme, D. J. Frost, *[Accretion and differentiation of the terrestrial planets with implications for the compositions of early-formed Solar System bodies and accretion of water](https://doi.org/10.1016/j.icarus.2014.10.015)*, Icarus, 248, 89-108, 2015. [SciX](https://scixplorer.org/abs/2015Icar..248...89R/abstract).
[^cite-fischer2015]: R. A. Fischer, Y. Nakajima, A. J. Campbell, D. J. Frost, D. Harries, F. Langenhorst, N. Miyajima, K. Pollok, D. C. Rubie, *[High pressure metal-silicate partitioning of Ni, Co, V, Cr, Si, and O](https://doi.org/10.1016/j.gca.2015.06.026)*, Geochimica et Cosmochimica Acta, 167, 177-194, 2015. [SciX](https://scixplorer.org/abs/2015GeCoA.167..177F/abstract).
[^cite-siebert2012]: J. Siebert, J. Badro, D. Antonangeli, F. J. Ryerson, *[Metal-silicate partitioning of Ni and Co in a deep magma ocean](https://doi.org/10.1016/j.epsl.2012.01.013)*, Earth and Planetary Science Letters, 321-322, 189-197, 2012. [SciX](https://scixplorer.org/abs/2012E%26PSL.321..189S/abstract).
