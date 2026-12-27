# Equilibrium chemistry

CALLIOPE assumes the gas phase above the magma ocean is in instantaneous chemical equilibrium at the surface temperature $T = T_\mathrm{magma}$ and at the oxygen fugacity $f_{\mathrm{O}_2}$ set by the magma redox state (see [Oxygen fugacity](oxygen_fugacity.md)). This page documents the six redox couples that produce six of the seven secondary species from the four primary unknowns; the buffer gives the seventh, O$_2$. With the setting `sulfur_vapour`, S$_3$ to S$_8$ also form from S$_2$, without a redox reaction ([Sulfur vapour](#sulfur-vapour)).

## The modified equilibrium constant

For a generic gas-phase reaction with stoichiometric form

$$
A \rightleftharpoons B + n_{\mathrm{O}_2}\, \mathrm{O_2},
$$

equilibrium requires

$$
K_\mathrm{eq}(T) = \frac{p_B \cdot f_{\mathrm{O}_2}^{n_{\mathrm{O}_2}}}{p_A}.
$$

CALLIOPE rolls $f_{\mathrm{O}_2}$ into the constant by defining

$$
G_\mathrm{eq}(T, f_{\mathrm{O}_2}) \equiv 10^{\,\log_{10} K_\mathrm{eq}(T) - n_{\mathrm{O}_2}\,\log_{10} f_{\mathrm{O}_2}} = \frac{p_B}{p_A},
$$

so that the secondary partial pressure follows from the primary one as $p_B = G_\mathrm{eq} \cdot p_A$. This is the `ModifiedKeq.__call__` returns in `chemistry.py`:

```python
def __call__(self, T, fO2_shift):
    fO2 = self.fO2(T, fO2_shift)
    Keq, fO2_stoich = self.callmodel(T)
    Geq = 10 ** (Keq - fO2_stoich * fO2)
    return Geq
```

For more complex stoichiometries (CH$_4$, NH$_3$, SO$_2$, H$_2$S, which involve multi-power dependences on the primaries), the same $G_\mathrm{eq}$ form is reused but the substitution into $p_B$ involves additional factors of $p_{\mathrm{H_2}}$, $p_{\mathrm{O_2}}$, etc. - see [Speciation tree](#speciation-tree) below.

## Reaction-by-reaction calibration

The fitted constants and their sources, all in $\log_{10}$ form (CALLIOPE's `Keq, fO2_stoich` tuple):

### H$_2$ from H$_2$O ($\mathrm{H_2O} \rightleftharpoons \mathrm{H_2} + \tfrac{1}{2}\,\mathrm{O_2}$)

$$
\log_{10} K_\mathrm{eq}^{\mathrm{H_2}}(T) = -\frac{13152.4778}{T} + 3.0386
$$

(`janaf_H2` in `chemistry.py`; JANAF[^cite-chase1998] fit, valid $1500 \le T \le 3000$ K). Bower et al. (2022)[^cite-bower2022] give the equivalent Schaefer & Fegley (2017)[^cite-schaeferfegley2017] fit $-12794/T + 2.7768$ as `schaefer_H`. The two differ by $\sim$1% in the resulting $G_\mathrm{eq}$ across the validation range; CALLIOPE uses the JANAF coefficients by default in `solve.get_partial_pressures`. Stoichiometric coefficient on $f_{\mathrm{O}_2}$ is $+0.5$.

### CO from CO$_2$ ($\mathrm{CO_2} \rightleftharpoons \mathrm{CO} + \tfrac{1}{2}\,\mathrm{O_2}$)

$$
\log_{10} K_\mathrm{eq}^{\mathrm{CO}}(T) = -\frac{14467.5114}{T} + 4.3481
$$

(`janaf_CO`; JANAF[^cite-chase1998] fit). Schaefer & Fegley (2017)[^cite-schaeferfegley2017] equivalent in `schaefer_C`: $-14787/T + 4.5472$. Stoichiometric coefficient $+0.5$.

### CH$_4$ from CO$_2$ + 2H$_2$ ($\mathrm{CO_2} + 2\,\mathrm{H_2} \rightleftharpoons \mathrm{CH_4} + \mathrm{O_2}$)

$$
\log_{10} K_\mathrm{eq}^{\mathrm{CH_4}}(T) = -\frac{16276}{T} - 5.4738
$$

(`schaefer_CH4`, IVTHANTHERMO via Schaefer & Fegley (2017)[^cite-schaeferfegley2017]). Stoichiometric coefficient $+1.0$. The methane abundance is then $p_{\mathrm{CH_4}} = G_\mathrm{eq} \cdot p_{\mathrm{CO_2}} \cdot p_{\mathrm{H_2}}^2$; this is the only species whose speciation depends on a second primary species (H$_2$ via H$_2$O).

### SO$_2$ from S$_2$ + 2O$_2$ ($\mathrm{S_2} + 2\,\mathrm{O_2} \rightleftharpoons 2\,\mathrm{SO_2}$, doubled form)

$$
\log_{10} K_\mathrm{eq}^{\mathrm{SO_2}}(T) = +\frac{37774}{T} - 7.6128
$$

(`janaf_SO2`; doubled JANAF fit, factor 2 of the formation constant for $\tfrac{1}{2}\mathrm{S_2} + \mathrm{O_2} \to \mathrm{SO_2}$). Stoichiometric coefficient is **0** because the O$_2$ dependence is carried explicitly by the $p_{\mathrm{O_2}}^2$ factor in the recovery formula

$$
p_{\mathrm{SO_2}} = \sqrt{G_\mathrm{eq}^{\mathrm{SO_2}} \cdot p_{\mathrm{S_2}} \cdot p_{\mathrm{O_2}}^2}.
$$

This unusual encoding (zero `fO2_stoich`, but explicit $p_{\mathrm{O_2}}$ in the recovery formula) is documented in `chemistry.janaf_SO2` and is what makes the analytical-vs-code consistency test in `tests/test_stoichiometry.py::TestEquilibriumChemistry::test_SO2_equilibrium` parametric over $T$.

### H$_2$S from S$_2$ + 2H$_2$ ($\mathrm{S_2} + 2\,\mathrm{H_2} \rightleftharpoons 2\,\mathrm{H_2S}$, doubled form)

$$
\log_{10} K_\mathrm{eq}^{\mathrm{H_2S}}(T) = +\frac{9440.1746}{T} - 5.1691
$$

(`janaf_H2S`; doubled JANAF fit, twice a least-squares fit of $\log_{10} K_f(\mathrm{H_2S}) - \tfrac{1}{2}\log_{10} K_f(\mathrm{S_2})$ over the JANAF rows at $700 \le T \le 5000$ K, in `tools/fit_H2S.ipynb`; largest deviation 0.018 dex per mole, at 700 K). Stoichiometric coefficient 0; recovery is

$$
p_{\mathrm{H_2S}} = \sqrt{G_\mathrm{eq}^{\mathrm{H_2S}} \cdot p_{\mathrm{S_2}} \cdot p_{\mathrm{H_2}}^2}.
$$

### NH$_3$ from N$_2$ + 3H$_2$ ($\mathrm{N_2} + 3\,\mathrm{H_2} \rightleftharpoons 2\,\mathrm{NH_3}$, doubled form)

$$
\log_{10} K_\mathrm{eq}^{\mathrm{NH_3}}(T) = +\frac{5648.8504}{T} - 12.1515
$$

(`janaf_NH3`; doubled JANAF fit, twice a least-squares fit of $\log_{10} K_f(\mathrm{NH_3})$ over the JANAF rows at $700 \le T \le 5000$ K, in `tools/fit_NH3.ipynb`; largest deviation 0.034 dex per mole, at 5000 K). Stoichiometric coefficient 0; recovery is

$$
p_{\mathrm{NH_3}} = \sqrt{G_\mathrm{eq}^{\mathrm{NH_3}} \cdot p_{\mathrm{N_2}} \cdot p_{\mathrm{H_2}}^3}.
$$

!!! note "On the doubled-form notation"
    The "doubled form" for SO$_2$, H$_2$S, NH$_3$ is a notational trick: rather than parameterising the formation constant $K_f$ for $\tfrac{1}{2}A + B \to AB$, CALLIOPE stores $K_f^2$ (which is $K$ for $A + 2B \to 2AB$). This lets the `Geq * p_S2 * p_O2^2` product in `solve.py` be square-rooted in one go to recover the formation product, which is more numerically stable when partial pressures span 12 dex than computing the formation constant and multiplying by a half-power directly. Whatever it gains in stability it costs in clarity, which is why the test file ties the analytical $K_f$ form back to the code form for every doubled-form species.

## Sulfur vapour: S$_2$ to S$_8$ { #sulfur-vapour }

Which molecules does sulfur vapour hold, and what changes when CALLIOPE counts them?

The vapour holds molecules of 2 to 8 sulfur atoms, and dense or cool vapour holds more of the large ones. This matters for a sulfur-rich planet that cools: the large molecules lower the pressure of S$_2$ and raise the mean molar mass of the gas, which makes the atmosphere thinner. The setting `sulfur_vapour` of `ddict` adds the 6 gases S$_3$ to S$_8$ to the solve. It is `False` by default, and the elemental sulfur of the gas is then all S$_2$.

With the setting, S$_2$ stays the primary species and the solve has no new unknown. The other 6 gases follow from S$_2$:

$$
\tfrac{k}{2}\,\mathrm{S_2} \rightleftharpoons \mathrm{S}_k, \qquad p_{\mathrm{S}_k} = K_k(T)\; p_{\mathrm{S_2}}^{k/2}, \qquad k = 3 \ldots 8.
$$

Here $k$ is the number of atoms in a molecule, $p$ is a partial pressure in bar, $K_k$ is the equilibrium constant and $T$ is the temperature in K. Redox plays no part, because every molecule holds only sulfur.

Pressure and temperature decide how much of the sulfur is in the large molecules. With 1 bar of S$_2$, S$_3$ to S$_8$ hold 0.8 % of the sulfur of the vapour at 2000 K, 2.3 % at 1500 K and 31.5 % at 1000 K. At 1700 K, in 4000 bar of sulfur vapour (all molecules together), they hold 77 %.

### What changes in a solve

The surface pressure is the weight of the gas per area, so it changes only when the mass of the gas changes. A gas of sulfur alone above solid rock keeps its pressure: the same mass is above the ground, in fewer molecules, so the mean molar mass is higher. The pressure of S$_2$ falls, and this changes the mass of other gases in 3 ways:

- **The melt holds less sulfur, which raises the pressure.** The melt dissolves S$_2$ by its pressure, so sulfur moves from the melt to the gas.
- **Less SO$_2$ forms, which lowers the pressure.** With a fixed oxygen fugacity the mass of oxygen is free, and the gas loses the oxygen of this SO$_2$. A gas of 10$^{23}$ kg of sulfur at 1700 K and IW+4 above solid rock falls from 23 431 to 20 078 bar. Above a melt, this loss can be larger than the gain from the melt.
- **Hydrogen moves from H$_2$S to H$_2$O, which raises the pressure.** Each new H$_2$O takes an oxygen atom from the buffer. A gas of 10$^{21}$ kg of hydrogen and 2 × 10$^{22}$ kg of sulfur at 1400 K and IW+3 above solid rock rises from 4254 to 4359 bar.

The partial pressures of the other gases change too. H$_2$S and SO$_2$ are in equilibrium with S$_2$, whose pressure falls. The higher mean molar mass also raises the partial pressure that a given mass of gas has. In step 2 of the [tutorial](../Tutorials/sulfur_vapour.md), at 1700 K, H$_2$S rises from 550 to 823 bar while S$_2$ falls from 3258 to 1439 bar.

### The equilibrium constants of sulfur

Rau et al. (1973)[^cite-rau1973] measured the density of sulfur vapour. For each molecule they give the heat capacity $C_p = a + bT + c/T^2$, with 3 fitted numbers $a$, $b$ and $c$ (Table 1 of their paper), and the enthalpy and entropy at 298.15 K (Table 2 of their paper). `sulfur.py` integrates these to the free energy $G_k(T)$ of 1 mole of S$_k$ in J/mol, which is the enthalpy minus $T$ times the entropy. It then uses

$$
\ln K_k = \frac{\tfrac{k}{2}\,G_2 - G_k}{RT} + \left(1 - \tfrac{k}{2}\right) \ln\frac{1\,\mathrm{atm}}{1\,\mathrm{bar}},
$$

with the free energy $G_2$ of S$_2$ and the gas constant $R$ in J/(mol K). The last term changes the unit of pressure from the 1 atm of the tables to bar.

### Limits of sulfur vapour

- The constants are fits to data between 473 and 1273 K. Above 1273 K they are extrapolated, with no warning.
- The gas is ideal. Near the critical point of sulfur (1313 K) the measured vapour is denser than the ideal one: the densities differ by up to 13 % below 30 atm and by up to 40 % at 144 atm.
- CALLIOPE does not check whether the sulfur condenses, and gives no warning. A surface that is colder than the dew point of the vapour needs an atmosphere model that rains out sulfur.
- The melt dissolves S$_2$ by its own pressure. No solubility law for the larger molecules exists in the code.

**Where this is checked.** [Atoms per molecule](../Validation/chemistry.md#atoms-per-molecule-of-sulfur-vapour) and [density of sulfur vapour](../Validation/chemistry.md#density-of-sulfur-vapour) compare the result with 2 sets of measured densities.

## Speciation tree

`get_partial_pressures(pin, ddict)` in `solve.py` walks the eleven species in this order, with each species conditional on its `_included` flag:

| Step | Species | Source | Formula |
|---|---|---|---|
| 1 | H$_2$O | primary input | $p_\mathrm{H_2O} = \mathrm{pin[H_2O]}$ |
| 2 | H$_2$ | reduces H$_2$O | $p_\mathrm{H_2} = G^{\mathrm{H_2}} \cdot p_\mathrm{H_2O}$ |
| 3 | CO$_2$ | primary input | $p_\mathrm{CO_2} = \mathrm{pin[CO_2]}$ |
| 4 | CO | reduces CO$_2$ | $p_\mathrm{CO} = G^{\mathrm{CO}} \cdot p_\mathrm{CO_2}$ |
| 5 | CH$_4$ | requires H$_2$ + CO$_2$ | $p_\mathrm{CH_4} = G^{\mathrm{CH_4}} \cdot p_\mathrm{CO_2} \cdot p_\mathrm{H_2}^2$ |
| 6 | N$_2$ | primary input | $p_\mathrm{N_2} = \mathrm{pin[N_2]}$ |
| 7 | NH$_3$ | requires N$_2$ + H$_2$ | $p_\mathrm{NH_3} = \sqrt{G^{\mathrm{NH_3}} \cdot p_\mathrm{N_2} \cdot p_\mathrm{H_2}^3}$ |
| 8 | O$_2$ | $f_{\mathrm{O}_2}$ buffer | $p_\mathrm{O_2} = 10^{\log_{10} f_{\mathrm{O}_2}^\mathrm{IW}(T) + \Delta\mathrm{IW}}$ |
| 9 | S$_2$ | primary input | $p_\mathrm{S_2} = \mathrm{pin[S_2]}$ |
| 10 | SO$_2$ | requires S$_2$ + O$_2$ | $p_\mathrm{SO_2} = \sqrt{G^{\mathrm{SO_2}} \cdot p_\mathrm{S_2} \cdot p_\mathrm{O_2}^2}$ |
| 11 | H$_2$S | requires S$_2$ + H$_2$ | $p_\mathrm{H_2S} = \sqrt{G^{\mathrm{H_2S}} \cdot p_\mathrm{S_2} \cdot p_\mathrm{H_2}^2}$ |

With `sulfur_vapour`, a 12th step adds S$_3$ to S$_8$ from the S$_2$ pressure ([Sulfur vapour](#sulfur-vapour)).

After the walk, every `p_d[s]` is clipped to be non-negative. The function returns the dictionary that downstream pieces (atmospheric mass, dissolved mass) consume.

## Why this is the right level of detail

The choice to expand only six redox couples is a deliberate trade-off between completeness and well-posedness. Adding more species (e.g. HCN, HCl, CS$_2$) requires either (i) more elemental constraints (Cl, additional H atoms in HCN), or (ii) extra equilibrium reactions whose constants are calibrated outside the relevant $T$-range. In the present species set, every secondary species of a redox couple has a clean reduction back to one of the four primaries via a [JANAF](https://janaf.nist.gov/) or IVTHANTHERMO fit. The underlying fits are valid over a wider window ($\sim$500-4000 K for the Schaefer & Fegley (2017)[^cite-schaeferfegley2017] IVTHANTHERMO sources). `janaf_H2` and `janaf_CO` have a use range of $1500 \le T \le 3000$ K, named in their `chemistry.py` docstrings; `janaf_H2S` and `janaf_NH3` are fitted over $700 \le T \le 5000$ K, and 700 K is the default outgassing temperature floor in PROTEUS (`outgas.T_floor`). `janaf_SO2`, from the source cited in `chemistry.py`, has no stated fit window here. CALLIOPE evaluates each closed form at the temperature it is given and does not clip $T$, so outside these ranges a constant is an extrapolation; below 700 K `janaf_H2S` and `janaf_NH3` each log one warning per process. H$_2$S and NH$_3$ also inherit the use range of `janaf_H2`, since both form from the H$_2$ that `janaf_H2` sets; the warning does not cover that range. S$_3$ to S$_8$ have their own constants, with their own limits ([Sulfur vapour](#limits-of-sulfur-vapour)). The solubility laws have their own calibration windows (see [Solubility laws](solubility.md)).

For application contexts that require Cl-bearing species, sub-ideal real-gas effects, or condensation, the [atmodeller](https://atmodeller.readthedocs.io/) JAX-based solver (Bower et al. (2025)[^cite-bower2025]) is the supported alternative within the PROTEUS framework.

## See also

- [Oxygen fugacity](oxygen_fugacity.md): how the IW buffer enters the modified equilibrium constants
- [Mass balance & solver](mass_balance.md): how the four primary partial pressures are determined from the elemental conservation constraints
- [Solubility laws](solubility.md): how the dissolved-volatile masses close the system
- [Sulfur vapour in a cooling atmosphere](../Tutorials/sulfur_vapour.md): the setting `sulfur_vapour` on 1 planet

[^cite-bower2022]: D. J. Bower, K. Hakim, P. A. Sossi, P. Sanan, *[Retention of water in terrestrial magma oceans and carbon-rich early atmospheres](https://doi.org/10.3847/PSJ/ac5fb1)*, The Planetary Science Journal, 3, 93, 2022. [SciX](https://scixplorer.org/abs/2022PSJ.....3...93B/abstract).
[^cite-bower2025]: D. J. Bower, M. A. Thompson, K. Hakim, M. Tian, P. A. Sossi, *[Diversity of low-mass planet atmospheres in the C-H-O-N-S-Cl system with interior dissolution, nonideality, and condensation: application to TRAPPIST-1e and sub-Neptunes](https://doi.org/10.3847/1538-4357/ae1479)*, The Astrophysical Journal, 995, 59, 2025. [SciX](https://scixplorer.org/abs/2025ApJ...995...59B/abstract).
[^cite-chase1998]: M. W. Chase, *[NIST-JANAF Thermochemical Tables, 4th edition](https://janaf.nist.gov/)*, Journal of Physical and Chemical Reference Data Monograph 9, 1998.
[^cite-schaeferfegley2017]: L. Schaefer, B. Fegley, *[Redox states of initial atmospheres outgassed on rocky planets and planetesimals](https://doi.org/10.3847/1538-4357/aa784f)*, The Astrophysical Journal, 843, 120, 2017. [SciX](https://scixplorer.org/abs/2017ApJ...843..120S/abstract).
[^cite-rau1973]: H. Rau, T. R. N. Kutty, J. R. F. Guedes de Carvalho, *[Thermodynamics of sulphur vapour](https://doi.org/10.1016/S0021-9614(73)80045-X)*, The Journal of Chemical Thermodynamics, 5, 833-844, 1973.
