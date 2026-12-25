# Real gas

**How does a thick atmosphere differ from an ideal gas, and what does CALLIOPE do about it?** An ideal gas has molecules without size. Below a surface pressure of about 1 kbar this is a good picture. In a thicker atmosphere the molecules get in each other's way, and that changes which gases form. With the setting `gas_model = 'real'`, CALLIOPE describes each gas with its **fugacity**, a pressure that accounts for this. With the default, `'ideal'`, nothing changes for you.

For example, a planet with 2 % of H in its mantle at 3000 K has 43 700 bar in place of 47 100 bar, and 1.7 times as much H$_2$ in the gas. The [tutorial](../Tutorials/real_gas.md) runs this planet.

## Pressure and fugacity { #pressure-and-fugacity }

A chemical reaction, and a melt that dissolves a gas, respond to the **fugacity** $f_i$ of a gas. It is the pressure that an ideal gas would need to push as hard. For a thin gas it equals the partial pressure $p_i$. In a dense gas the 2 differ by the **fugacity coefficient** $\varphi_i$:

$$
f_i = \varphi_i(T, P)\, p_i, \qquad p_i = x_i P,
$$

with $x_i$ the mole fraction, $P$ the total pressure \[bar\] and $T$ the temperature \[K\]. These are the values at 2000 K:

| $P$ \[bar\] | H$_2$ | H$_2$O | CO$_2$ | SO$_2$ |
|---:|---:|---:|---:|---:|
| 1 | 1.00 | 1.00 | 1.00 | 1.00 |
| 1000 | 1.08 | 1.04 | 1.19 | 1.22 |
| 10 000 | 2.00 | 1.82 | 6.56 | 10.1 |
| 50 000 | 20.2 | 41.5 | 4600 | 35 000 |

A large molecule such as SO$_2$ has the largest $\varphi$, because it needs the most room.

**What this does to the chemistry.** A reaction at a fixed oxygen fugacity fixes the ratio of 2 fugacities, for example $f_{\mathrm{H}_2}/f_{\mathrm{H_2O}}$. At 50 000 bar and 2000 K, H$_2$O has a $\varphi$ twice as large as H$_2$. The same ratio of fugacities then needs twice as much H$_2$ for each H$_2$O. High pressure therefore favours the small molecules.

## What the solve does { #what-the-solve-does }

The unknowns of a solve are the pressures of H$_2$O, CO$_2$, N$_2$, S$_2$ and the noble gases. With `'real'` they are the fugacities of these gases. Each step of the solve has 3 parts:

1. The [gas reactions](equilibrium_chemistry.md) give the fugacities of the other gases.
2. The total pressure is the root of

    $$
    \sum_i \frac{f_i}{\varphi_i(T, P)\,P} = 1 .
    $$

    Each term falls when $P$ rises, so there is exactly 1 root.
3. The partial pressures are $p_i = f_i/\varphi_i(T, P)$. They sum to $P$, and they set the mass of the gas.

By default the [solubility laws](solubility.md) still take partial pressures and the total pressure ([below](#solubility-laws)).

You give start values as partial pressures with both models. Give those of all gases, not only of the 4 primary ones: CALLIOPE needs the total pressure to turn them into fugacities.

## Where the numbers come from { #sources }

H$_2$ and He come from the density tables of Chabrier et al. (2019)[^cite-chabrier2019], and the other 14 gases from the equation of state of Zhang & Duan (2009)[^cite-zhangduan2009].

Zhang & Duan (2009) use 1 equation (their Eqs. 8 to 11, 14 and 15) for all gases. They scale temperature and volume with 2 numbers per gas: the energy $\varepsilon$ and the distance $\sigma$ of the attraction between 2 molecules.

| Gas | $\varepsilon/k$ \[K\] | $\sigma$ \[10$^{-10}$ m\] | Source of the 2 numbers |
|---|---:|---:|---|
| H$_2$O, CO$_2$, CO, CH$_4$, O$_2$ | 510, 235, 105.6, 154, 124.5 | 2.88, 3.79, 3.66, 3.691, 3.36 | Zhang & Duan (2009), Table 4 |
| SO$_2$ | 335.4 | 4.112 | Svehla (1962)[^cite-svehla1962] |
| S$_2$ | 1000 | 3.906 | critical temperature and volume of sulfur, Rau et al. (1973a)[^cite-rau1973a] |
| N$_2$, NH$_3$, H$_2$S | 93.1, 317, 281 | 3.639, 3.265, 3.611 | fitted here to the reference equation of each gas |
| Ne, Ar, Kr, Xe | 11.3, 129.8, 177.6, 239.1 | 2.767, 3.405, 3.612, 3.966 | fitted here to the reference equation of each gas |

A **reference equation** is a long formula fitted to all good measurements of 1 gas. The [Validation page](../Validation/real_gas.md) names each one and compares CALLIOPE with it. The fugacity of H$_2$O agrees to 6 % up to 10 kbar, that of CO$_2$ to 8 % up to 8 kbar.

The tables of H$_2$ and He join first-principles simulations of the dense fluid to a semi-analytic model of the thin gas. The later tables of Chabrier & Debras (2021)[^cite-chabrier2021] are no substitute: their H contains the effect of He and "must not be used as a pure H EOS", as the paper says on p. 2.

## Molecules and atoms of hydrogen { #atoms-of-hydrogen }

Hot, thin H$_2$ splits into atoms. The table counts both forms, so at 4000 K and 1 bar its hydrogen takes 1.6 times the volume of pure H$_2$. CALLIOPE has **no gas H**, and $\varphi$ must describe the molecule. The code therefore does 2 things. It starts the integral of $\ln\varphi$ from the share of atoms at 1 bar, which the table itself gives, and it divides this share out again at every pressure. So $\varphi$ is 1 at 1 bar at every temperature. Without the start value the fugacity at 20 kbar and 4000 K is 4 times too large.

In a real atmosphere, H is more than 1 % of a pure hydrogen gas below these pressures:

| Temperature \[K\] | 2000 | 2500 | 3000 | 3500 | 4000 |
|---|---:|---:|---:|---:|---:|
| Pressure \[bar\] | 0.03 | 6 | 240 | 3400 | 24 000 |

CALLIOPE leaves these atoms out. Above 4000 K they matter in a thick gas as well: at 1 kbar 18 % of the particles are atoms at 5000 K and 40 % at 6000 K, and at 6000 K and 1 Mbar still 1.6 %.

## Mixtures { #mixtures }

The rule $f_i = \varphi_i\,x_i P$ with $\varphi_i$ of the **pure** gas is the rule of Lewis and Randall. It says that a molecule in a mixture feels its neighbours as if they were of its own kind. Zhang & Duan (2009) also give a form for mixtures (their Eqs. 12 to 16). In 92 test planets at 2173 K it moves the total pressure by -6.8 to +7.9 %, and by more than 5 % in 12 of them. The 12 largest changes are all in gases with at least 14 % of He.

Which of the 2 is closer to nature? Aranovich & Newton (1999)[^cite-aranovichnewton1999] measured the activity of H$_2$O and CO$_2$ in their mixture at 600 to 1000 °C and 6 to 14 kbar. The activity is the fugacity over that of the pure gas at the same $P$, so the rule of Lewis and Randall says that it equals $x_i$.

| Rule | Typical (rms) error of $\ln f_i$ |
|---|---:|
| Lewis and Randall | 0.40 |
| Mixture form, constants of a pair from those of its 2 gases | 0.43 |
| Mixture form, 2 constants fitted to H$_2$O-CO$_2$ by Zhang & Duan (2009), Table 7 | 0.17 |

The mixture form is better only with constants that were fitted to the pair. Such constants exist for H$_2$O-CO$_2$ and H$_2$O-CH$_4$, not for H$_2$ or He. The 2 fitted pairs change the pressure of the 92 planets by at most 0.3 %, because the hot gas over a magma ocean mixes almost ideally: at 2000 K and 10 kbar the form gives a correction of 2 % for H$_2$O-CO$_2$. CALLIOPE keeps the simple rule.

## The solubility laws with a real gas { #solubility-laws }

By default the [solubility laws](solubility.md) take partial pressures and the total pressure, as with the ideal gas. This leaves 2 errors:

- A law that was fitted to fugacities, such as that of CO, dissolves too little of a dense gas.
- The laws of H$_2$O, S$_2$ and the noble gases have no volume term. The gas needs room in the melt, and high pressure makes that harder, so a missing volume term dissolves too much.

The 2 errors have opposite signs and do not cancel. **This is the largest known error of a planet with a real gas over a melt**, and CALLIOPE logs 1 line per Python process that names it.

For water there is also an effect of the other sign: the default law leaves out the [whole molecules](paper_laws.md#water) that dissolve under pressure.

The setting `solubility_laws = 'paper'` removes most of this error. Its laws of H$_2$O, CO$_2$, CO, CH$_4$ and S$_2$ take the fugacity and have the volume term ([Solubility under high pressure](paper_laws.md)). N$_2$ keeps the partial pressure on purpose, and the noble gases and H$_2$ keep their default laws. With noble gases CALLIOPE still logs the line for them. The setting changes the pressure of 34 of 92 test planets at 2173 K by more than 10 %, between -69 and +10 %.

## Constants of S$_2$ { #constants-of-s2 }

Nobody measured pure, dense S$_2$ gas. CALLIOPE takes the 2 constants from the **critical point** of sulfur, the state above which liquid and vapour are 1 fluid. Rau et al. (1973a) give 1313 K, 158 cm$^3$/mol and 182 bar, from an observed temperature and their own measurements of vapour and liquid. The temperature and the volume set the 2 constants. The pressure is then a check: the equation gives 186 bar. The [Validation page](../Validation/real_gas.md#critical-point-of-sulfur) shows it.

There are 2 other ways to choose them:

| Choice | $\varepsilon/k$ \[K\] | $\sigma$ \[10$^{-10}$ m\] | What it rests on | Density of sulfur vapour above 80 atm |
|---|---:|---:|---|---:|
| Critical point (CALLIOPE) | 1000 | 3.906 | $\varepsilon$: critical temperature; $\sigma$: critical volume | 3 % too low |
| Svehla (1962) | 847 | 4.519 | $\varepsilon$: 1.18 times the boiling point of liquid sulfur; $\sigma$: a rule for the radius of the atom | 6 % too low |
| Boiling point | 847 | 3.9 | $\varepsilon$: the same; $\sigma$: critical volume | 12 % too low |

The last column compares each choice with the nearest data: densities of sulfur vapour, a mixture of S$_2$ to S$_8$, up to 146 bar at 1273 K (Rau et al. (1973b)[^cite-rau1973b]). All of these molecules get the same $\varphi$, as in that paper. The amounts of S$_3$ to S$_5$ were fitted again for each choice, so the densities separate the choices less than 3 against 12 % suggests.

No choice comes from a measurement on S$_2$ alone. At the boiling point (718 K) the vapour is mainly S$_6$ to S$_8$. Near the critical point more than half of the molecules are S$_2$, and the average molecule has 2.8 atoms. This is why CALLIOPE uses the critical point.

### What the choice changes { #effect-of-s2 }

The choice does not matter in a thin gas. At 2173 K the 3 values of $\varphi$ agree to 2 % at 146 bar. They differ by 10 % at 0.8 kbar and by 50 % at 2.8 kbar, and at 10 kbar they are 2.3, 8.4 and 3.1 in the order of the table. **Above about 1 kbar the fugacity of S$_2$ is a choice and not a measurement.**

For the total pressure this matters only in a planet rich in sulfur. Of 92 test planets, 84 keep their pressure to 2 % with each choice. The [other 8](../Validation/real_gas.md#constants-of-s2) have 0.26 to 1 % of S in the mantle. With the constants of Svehla (1962) their pressure is 2 to 20 % higher; with those of the boiling point it is at most 1.7 % higher.

## Range { #range }

- **Temperature.** 700 to 6000 K. Outside this range a solve raises `ValueError`.
- **Above 50 kbar.** No static experiment on a gas goes much higher (H$_2$O to 40 kbar), so $\varphi$ is extrapolated. The output `P_mark` is 1.
- **Above 400 kbar.** The table ends and each gas keeps its volume. `P_mark` is 2.
- **Above 1 Mbar.** The solve stops with an error that names the pressure and the limit. On an Earth-size planet such a gas has 5.2 × 10$^{24}$ kg, 0.9 Earth masses. If a solve finds no state, and the budgets weigh more than 1 Mbar even after the melt and the metal have each taken up their own mass of volatiles, the error gives this weight.

## Limits { #limits }

- **Cold H$_2$ and He.** At 1000 K the fugacity of H$_2$ is 24 % too low at 20 kbar, and that of He 23 % too high at 10 kbar. From 1500 K up both agree to 0.15 in $\ln f$.
- **Solubility laws.** Over a melt the default laws take partial pressures, and those of H$_2$O, S$_2$ and the noble gases have no volume term ([above](#solubility-laws)).
- **Cold sulfur.** Below 1283 K the equation gives S$_2$ a liquid, so CALLIOPE uses $\varphi$ of S$_2$ at 1300 K for lower temperatures and logs 1 line per Python process. With 1400 K instead, 92 frozen planets at 700 to 1299 K keep their pressure to 0.01 % and their oxygen fugacity to 0.14 log units.
- **Atomic hydrogen.** CALLIOPE has no gas H. The atoms matter in a hot, thin gas, and above 4000 K in a thick one ([above](#atoms-of-hydrogen)).
- **Mixtures.** The rule of Lewis and Randall has a typical error of a factor of 1.5 in the fugacities of a H$_2$O-CO$_2$ gas at 6 to 14 kbar ([above](#mixtures)).
- **Constants of S$_2$.** Above 146 bar no measurement fixes the fugacity of S$_2$ ([above](#constants-of-s2)).
- **The iron-wüstite buffer stays at 1 bar.** `fO2_shift_IW` counts from the buffer at 1 bar, as with the ideal gas. Under pressure the buffer rises, by 0.29 log units at 10 kbar and 2.8 at 100 kbar at 2000 K (Hirschmann (2021)[^cite-hirschmann2021]). At 100 kbar this rise would lower H$_2$/H$_2$O by a factor of 26 at the same offset from the buffer, while $\varphi$ raises it by a factor of 8. A solve that [takes the mass of oxygen](authoritative_oxygen.md) is not affected, since the oxygen fugacity is then a result.
- **No condensation.** Water, graphite and sulfur never leave the gas, whatever the pressure.

**Where this is checked.** [Real gas](../Validation/real_gas.md) on the Validation tab.

[^cite-aranovichnewton1999]: L. Y. Aranovich, R. C. Newton, *[Experimental determination of CO$_2$-H$_2$O activity-composition relations at 600-1000 °C and 6-14 kbar by reversed decarbonation and dehydration reactions](https://doi.org/10.2138/am-1999-0908)*, American Mineralogist, 84, 1319-1332, 1999. [SciX](https://scixplorer.org/abs/1999AmMin..84.1319A/abstract).
[^cite-chabrier2019]: G. Chabrier, S. Mazevet, F. Soubiran, *[A new equation of state for dense hydrogen-helium mixtures](https://doi.org/10.3847/1538-4357/aaf99f)*, The Astrophysical Journal, 872, 51, 2019. [SciX](https://scixplorer.org/abs/2019ApJ...872...51C/abstract).
[^cite-chabrier2021]: G. Chabrier, F. Debras, *[A new equation of state for dense hydrogen-helium mixtures. II. Taking into account hydrogen-helium interactions](https://doi.org/10.3847/1538-4357/abfc48)*, The Astrophysical Journal, 917, 4, 2021. [SciX](https://scixplorer.org/abs/2021ApJ...917....4C/abstract).
[^cite-hirschmann2021]: M. M. Hirschmann, *[Iron-wüstite revisited: a revised calibration accounting for variable stoichiometry and the effects of pressure](https://doi.org/10.1016/j.gca.2021.08.039)*, Geochimica et Cosmochimica Acta, 313, 74-84, 2021. [SciX](https://scixplorer.org/abs/2021GeCoA.313...74H/abstract).
[^cite-rau1973a]: H. Rau, T. R. N. Kutty, J. R. F. Guedes de Carvalho, *[High temperature saturated vapour pressure of sulphur and the estimation of its critical quantities](https://doi.org/10.1016/s0021-9614(73)80089-8)*, The Journal of Chemical Thermodynamics, 5, 291-302, 1973.
[^cite-rau1973b]: H. Rau, T. R. N. Kutty, J. R. F. Guedes de Carvalho, *[Thermodynamics of sulphur vapour](https://doi.org/10.1016/s0021-9614(73)80045-x)*, The Journal of Chemical Thermodynamics, 5, 833-844, 1973.
[^cite-svehla1962]: R. A. Svehla, *Estimated viscosities and thermal conductivities of gases at high temperatures*, NASA Technical Report R-132, 1962.
[^cite-zhangduan2009]: C. Zhang, Z. Duan, *[A model for C-O-H fluid in the Earth's mantle](https://doi.org/10.1016/j.gca.2009.01.021)*, Geochimica et Cosmochimica Acta, 73, 2089-2102, 2009. [SciX](https://scixplorer.org/abs/2009GeCoA..73.2089Z/abstract).
