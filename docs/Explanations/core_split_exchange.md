# O and Si exchange with the silicate

How much O and Si does the metal take from the silicate when the core forms, and how does that change the mantle?

**The short answer.** With `exchange` on, the [core and mantle split](core_split.md) lets the metal take O from the FeO and Si from the SiO2 of the silicate. The Si reaction gives FeO back to the silicate, so the mantle gets more FeO and becomes more oxidised. CALLIOPE solves the closed balance of Fe, O and Si until the exchange law of each element in `exchange` (O, Si or both) holds: Fe, O and Si move only between the metal and the silicate, so the total of each stays the same. The metal mass fraction of each element in `exchange`, the end silicate and the redox state $\Delta\mathrm{IW}$ are then results, not inputs. For an Earth-mass planet at 60 GPa and 4000 K the metal holds 4.9 wt% O and 7.2 wt% Si, and the mantle FeO rises from 8.1 to 15.4 wt%.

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

The metal starts as pure Fe. The H, C, N and S of the split are added to it, and so is an element of `w_fixed` that is not exchanged (for example Si when only O is exchanged). These elements take no part in the exchange. The silicate starts with the composition `oxides`. Fe, O and Si move only between the 2 reservoirs, so the code checks 3 ledgers: Fe, O and Si each close to $10^{-12}$ of their start. It also checks the end metal and end silicate masses to $10^{-12}$.

The exchange changes the masses. The O reaction moves O and the Fe of the broken FeO into the metal. The Si reaction moves Si into the metal and takes 2 Fe out of it. The code chooses the start Fe so that the end metal, with its H, C, N and S, has the mass `M_metal`, and the end silicate the mass `M_silicate`. `flags['balance']['M_metal_start']` gives that start Fe mass.

The oxides are used as given, not scaled to 100 wt%, and must sum to at least 95 and at most 100 wt%. A part of the silicate that `oxides` does not list stays in the silicate mass and takes no part in the exchange.

### How the code finds the start Fe

The code searches this start Fe from $10^{-9}$ of the end Fe-O-Si metal up to that metal plus `M_silicate`:

1. At a small start Fe the balance can have no root, for example when much S in the metal keeps the Si law from being met. The search then steps up by a factor of 10.
2. It bisects, on a log scale, to the lowest start Fe with a balance, to a relative $10^{-9}$.
3. It takes the end metal to grow with the start Fe, and finds the start Fe that gives the end metal.

The split raises `ValueError` when the lowest start Fe with a balance already ends above the end metal (at the bottom of the search, the silicate alone reduces to more metal than `M_metal`), and when no start Fe up to the top of the search reaches it. With a balance that can have 3 roots (below), the search follows the root the solver finds at each start Fe. Where the lowest start Fe ends above the end metal and the count of its balance finds 0 roots or more than 1 root, or does not settle within `ROOT_BOXES` boxes, the split raises `ValueError` as a failed root count instead; with more than 1 root, another start Fe can give a balance with 1 root.

## How the solver finds the balance

The moved O and Si are 2 unknowns. For a given Si, the code finds the O that meets the O law with a bracketed root search. It then finds the Si that meets the Si law, with the O of each try solved again. The bracket of each unknown is the range of moles that can move. The moved Si runs from 0 to the whole SiO2 (with Si alone, to at most half the start Fe). The moved O runs up to the FeO present at that Si; it starts at 0, or, when the Si reaction takes more Fe than the start metal holds, at the O that gives that Fe back, $2 n_\mathrm{Si} - \mathrm{Fe}_0$. Each unknown is written as a share $t$ of its bracket, from 0 to 1, and the solver works on the logit of the share, $\ln(t/(1-t))$, so a reservoir that almost runs out keeps its precision. The miss of each law, in log10, must change sign between the 2 ends of its bracket; when it does not, the code raises `ValueError`.

The H, C, N and S of the metal change the mole fractions, and the end metal changes their laws. The split therefore repeats the balance inside its fixed point on these elements. After the fixed point, a final balance runs at the returned H, C, N and S. `flags[e]['D_residual']` then measures how well each law of H, C, N and S holds on that metal. The split raises `RuntimeError` when it is above $10^{-9}$.

### Why the balance has 1 root, and when the code counts

With a constant $K_\mathrm{D}$ of each element, the balance has 1 root. Take the Gibbs energy of the 2 reservoirs with ideal mixing: the metal mixes Fe, O, Si and its other elements, and the silicate mixes its cation units. The 2 laws hold where this energy has its minimum in the moved O and Si. The energy is strictly convex in the moved O and Si (it curves upward in every direction), so it has 1 minimum. With 1 element exchanged, its law has 1 root when the $\Delta\mathrm{IW}$ slope of $\log_{10} K_\mathrm{D}$ is at most 1, because the miss of the law then rises with the moved amount.

A $K_\mathrm{D}$ of Si that changes with $\Delta\mathrm{IW}$ breaks the convexity when O also exchanges: for example at slopes 1 and 0.5 there are silicates with 3 roots. In that case the code counts the roots of the returned balance only. It divides the range of the 2 moved amounts into boxes and bounds the miss of each law on each box from the box edges. A box whose bounds exclude the band from $-10^{-9}$ to $10^{-9}$ holds no root and is dropped. The others are divided until their side is below $10^{-9}$ in the logit of the shares, so every root lies in a kept box. Kept boxes in neighbouring rows of the logit of the moved Si share form a group; where the Si miss changes slowly, a group is long and can hold several roots. In each group the code solves the O law at up to 4096 box centres and 1 box side outside each end, and counts the sign changes of the Si miss between neighbours, each 1 root. The split raises `ValueError`, naming the Si law, the pressure and the temperature, for a count other than 1 root or past $5 \times 10^{7}$ boxes.

## A worked example

Take the masses of the Earth's core and mantle, $1.94 \times 10^{24}$ kg of metal and $4.03 \times 10^{24}$ kg of KLB1 silicate (8.1 wt% FeO), at 60 GPa and 4000 K, with the H, C, N and S of the [tutorial](../Tutorials/core_split.md#step-6-let-the-metal-take-o-and-si) ($1.5 \times 10^{20}$, $1.5 \times 10^{19}$, $8.0 \times 10^{18}$ and $8.0 \times 10^{20}$ kg). At this point $\log_{10} K_\mathrm{D}$ is -0.020 for O and -2.075 for Si. The balance ends with:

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

??? info "How to reproduce the table"
    The rows are the split of the worked example, with the H, C, N and S of the tutorial, and $a$ of one law shifted by its 1-sigma:

    ```python
    import numpy as np
    from calliope.core_split import split_core_mantle
    from calliope.metal import get_law

    bulk = {'H': 1.5e20, 'C': 1.5e19, 'N': 8.0e18, 'S': 8.0e20}  # kg, as in the tutorial
    P, T = 60.0, 4000.0
    for el in ('O', 'Si'):
        law = get_law(el, 'fischer2015_t2')
        j = np.array([1.0, 1.0 / T, P / T, 0.0, 0.0])  # slope of log10 K_D in a, b, c, d, e
        sigma = float(np.sqrt(j @ np.array(law['covariance']) @ j))
        for sign in (-1, 1):
            laws = {'O': 'fischer2015_t2', 'Si': 'fischer2015_t2'}
            laws[el] = {**law, 'a': law['a'] + sign * sigma}
            _, _, flags = split_core_mantle(bulk, 1.94e24, 4.03e24, P_eq=P, T_eq=T, exchange=laws)
            bal = flags['balance']
            print(f"{el} {sign:+d} sigma ({sigma:.3f}): O {100 * bal['w_O']:.2f}, "
                  f"Si {100 * bal['w_Si']:.2f}, FeO {bal['oxides_end']['FeO']:.2f}, "
                  f"dIW {bal['dIW_eq']:.2f}")
    ```

The numerical error is much smaller. Over 309 exchange splits (9 Earth-like points and 300 random planets) the largest `D_residual` is $4 \times 10^{-13}$.

## Limits

- **Ideal mixing.** The activity coefficients of O and Si are 1, as in the fit of the laws, without the composition terms of Fischer et al. (2015), Section 4.2.
- **A law outside the range of its data.** The split keeps the point, flags it in `flags['O']` and `flags['Si']` at the $\Delta\mathrm{IW}$ of the result, and warns once per law and process.
- **A Si law written as $D$.** A mole-basis $D$ law of Si, $\log_{10} K_\mathrm{D} = \log_{10} D + \Delta\mathrm{IW}$, must give its $K_\mathrm{D}$ a $\Delta\mathrm{IW}$ slope of at most 1 (rules in the [reference](../Reference/partition_file.md#o-and-si-exchange)). With O and a slope other than 0, the code [counts the roots](#why-the-balance-has-1-root-and-when-the-code-counts).
- **Refused states.** Oxides that sum below 95 or above 100 wt% or that have no cation other than Fe and Si, no start Fe that gives the end metal, a failed root count, and an end silicate or metal far outside the data raise `ValueError` ([rules](../Reference/partition_file.md#o-and-si-exchange)).
- **One stage.** The balance is one equilibrium of the whole metal with the whole silicate, not an accretion history. From pure Fe metal at Earth-like conditions it ends with more mantle FeO than the Earth has (case of [Siebert et al. (2012)](../Validation/core_split_exchange.md#the-single-stage-of-siebert-et-al-2012)[^cite-siebert2012]).
- **The new silicate stays in CALLIOPE.** A structure model with its own mantle, such as the MgSiO3 mantle of Zalmoxis, does not see the new FeO.

### Numerical limits

- **Close roots.** 2 or 3 roots between 2 neighbouring points of a group (about $6 \times 10^{-10}$ apart in the logit of the moved Si share, or the group width over 4096) count as 0 or 1: a balance with 3 roots there is taken as 1 root, and a count of 0 is refused.
- **Near Fe exhaustion.** With O exchanged, the end Fe loses digits and can raise `RuntimeError`.
- **Memory.** A count stores the kept boxes of 1 level at a time. The largest of 400 random inputs (3.3 $\times 10^{7}$ boxes tested) needs 0.33 GB; a count near the cap of $5 \times 10^{7}$ boxes can need 0.5 to 1.5 GB (extrapolated, not measured).
- **The start-Fe search.** It follows 1 root and assumes, unproved, that the end metal grows with the start Fe; a law with 3 roots can break this. With a constant $D$ of Si ($\log_{10} D = 0$, slope 1), the O law `fischer2015_t2`, KLB1, 60 GPa, 4000 K, `M_metal` of 0.15 and `M_silicate` of 0.85 Earth masses, the split is refused at the floor of the search, while a start Fe of 1.03 times the end metal gives a balance with 1 root ($\Delta\mathrm{IW} = -0.91$). A scan of the start Fe for each balance with 1 root would remove this refusal.

**Where this is checked.** The [O and Si exchange](../Validation/core_split_exchange.md) page checks each reaction against its polynomial, the limit of a very large silicate, the packaged laws, and a published single stage.

[^cite-rubie2015]: D. C. Rubie, S. A. Jacobson, A. Morbidelli, D. P. O'Brien, E. D. Young, J. de Vries, F. Nimmo, H. Palme, D. J. Frost, *[Accretion and differentiation of the terrestrial planets with implications for the compositions of early-formed Solar System bodies and accretion of water](https://doi.org/10.1016/j.icarus.2014.10.015)*, Icarus, 248, 89-108, 2015. [SciX](https://scixplorer.org/abs/2015Icar..248...89R/abstract).
[^cite-fischer2015]: R. A. Fischer, Y. Nakajima, A. J. Campbell, D. J. Frost, D. Harries, F. Langenhorst, N. Miyajima, K. Pollok, D. C. Rubie, *[High pressure metal-silicate partitioning of Ni, Co, V, Cr, Si, and O](https://doi.org/10.1016/j.gca.2015.06.026)*, Geochimica et Cosmochimica Acta, 167, 177-194, 2015. [SciX](https://scixplorer.org/abs/2015GeCoA.167..177F/abstract).
[^cite-siebert2012]: J. Siebert, J. Badro, D. Antonangeli, F. J. Ryerson, *[Metal-silicate partitioning of Ni and Co in a deep magma ocean](https://doi.org/10.1016/j.epsl.2012.01.013)*, Earth and Planetary Science Letters, 321-322, 189-197, 2012. [SciX](https://scixplorer.org/abs/2012E%26PSL.321..189S/abstract).
