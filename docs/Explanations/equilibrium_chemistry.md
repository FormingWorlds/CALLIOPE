# Equilibrium chemistry

CALLIOPE assumes the gas phase above the magma ocean is in instantaneous chemical equilibrium at the surface temperature $T = T_\mathrm{magma}$ and at the oxygen fugacity $f_{\mathrm{O}_2}$ set by the magma redox state (see [Oxygen fugacity](oxygen_fugacity.md)). This page documents the six redox couples that produce the seven secondary species from the four primary unknowns.

**With a real gas** (`gas_model = 'real'`), the reactions relate fugacities and not partial pressures. Read each $p$ in the equations of this page as a fugacity. CALLIOPE turns the fugacities into partial pressures after the reactions ([Real gas](real_gas.md#what-the-solve-does)).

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

After the walk, every `p_d[s]` is clipped to be non-negative. The function returns the dictionary that downstream pieces (atmospheric mass, dissolved mass) consume.

## Why this is the right level of detail

The choice to expand only six redox couples is a deliberate trade-off between completeness and well-posedness. Adding more species (e.g. HCN, HCl, CS$_2$) requires either (i) more elemental constraints (Cl, additional H atoms in HCN), or (ii) extra equilibrium reactions whose constants are calibrated outside the relevant $T$-range. In the present species set, every secondary species has a clean reduction back to one of the four primaries via a [JANAF](https://janaf.nist.gov/) or IVTHANTHERMO fit. The underlying fits are valid over a wider window ($\sim$500-4000 K for the Schaefer & Fegley (2017)[^cite-schaeferfegley2017] IVTHANTHERMO sources). `janaf_H2` and `janaf_CO` have a use range of $1500 \le T \le 3000$ K, named in their `chemistry.py` docstrings; `janaf_H2S` and `janaf_NH3` are fitted over $700 \le T \le 5000$ K, and 700 K is the default outgassing temperature floor in PROTEUS (`outgas.T_floor`). `janaf_SO2`, from the source cited in `chemistry.py`, has no stated fit window here. CALLIOPE evaluates each closed form at the temperature it is given and does not clip $T$, so outside these ranges a constant is an extrapolation; below 700 K `janaf_H2S` and `janaf_NH3` each log one warning per process. H$_2$S and NH$_3$ also inherit the use range of `janaf_H2`, since both form from the H$_2$ that `janaf_H2` sets; the warning does not cover that range. The solubility laws have their own calibration windows (see [Solubility laws](solubility.md)).

For application contexts that require Cl-bearing species or condensation, the [atmodeller](https://atmodeller.readthedocs.io/) JAX-based solver (Bower et al. (2025)[^cite-bower2025]) is the supported alternative within the PROTEUS framework.

## See also

- [Oxygen fugacity](oxygen_fugacity.md): how the IW buffer enters the modified equilibrium constants
- [Mass balance & solver](mass_balance.md): how the four primary partial pressures are determined from the elemental conservation constraints
- [Solubility laws](solubility.md): how the dissolved-volatile masses close the system
- [Real gas](real_gas.md): fugacities in place of partial pressures

[^cite-bower2022]: D. J. Bower, K. Hakim, P. A. Sossi, P. Sanan, *[Retention of water in terrestrial magma oceans and carbon-rich early atmospheres](https://doi.org/10.3847/PSJ/ac5fb1)*, The Planetary Science Journal, 3, 93, 2022. [SciX](https://scixplorer.org/abs/2022PSJ.....3...93B/abstract).
[^cite-bower2025]: D. J. Bower, M. A. Thompson, K. Hakim, M. Tian, P. A. Sossi, *[Diversity of low-mass planet atmospheres in the C-H-O-N-S-Cl system with interior dissolution, nonideality, and condensation: application to TRAPPIST-1e and sub-Neptunes](https://doi.org/10.3847/1538-4357/ae1479)*, The Astrophysical Journal, 995, 59, 2025. [SciX](https://scixplorer.org/abs/2025ApJ...995...59B/abstract).
[^cite-chase1998]: M. W. Chase, *[NIST-JANAF Thermochemical Tables, 4th edition](https://janaf.nist.gov/)*, Journal of Physical and Chemical Reference Data Monograph 9, 1998.
[^cite-schaeferfegley2017]: L. Schaefer, B. Fegley, *[Redox states of initial atmospheres outgassed on rocky planets and planetesimals](https://doi.org/10.3847/1538-4357/aa784f)*, The Astrophysical Journal, 843, 120, 2017. [SciX](https://scixplorer.org/abs/2017ApJ...843..120S/abstract).
