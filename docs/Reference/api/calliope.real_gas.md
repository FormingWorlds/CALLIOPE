# `calliope.real_gas`

`calliope.real_gas` computes the fugacity coefficient of each gas and turns the fugacities of a solve into partial pressures. A solve uses it when `ddict['gas_model']` is `'real'`. [Real gas](../../Explanations/real_gas.md) derives the equations and gives their limits.

| Function | Inputs | Result |
|---|---|---|
| `fugacity_coefficients` | temperature \[K\], total pressure \[bar\] | $\varphi$ of each of the 16 gases (dict) |
| `partial_pressures` | fugacities \[bar\] (dict), temperature \[K\] | partial pressures \[bar\] (dict), whose sum is the total pressure |
| `pressure_mark` | total pressure \[bar\] | 0 up to 50 kbar, 1 above it, 2 above 400 kbar |
| `zhang_duan` | temperature \[K\], energy $\varepsilon/k$ \[K\], distance $\sigma$ \[10$^{-10}$ m\] | isotherm of a pure gas: pressure \[bar\], $\ln\varphi$, $Z = PV/(RT)$ and molar volume \[cm$^3$/mol\] |

| Constant | Value | Meaning |
|---|---:|---|
| `T_MIN`, `T_MAX` | 700, 6000 K | range of the temperature; `ValueError` outside |
| `T_MIN_S2` | 1300 K | $\varphi$ of S$_2$ is held at this temperature below it |
| `P_DATA` | 5e4 bar | end of the experiments |
| `P_TOP` | 4e5 bar | end of the table; constant volume of each gas above |
| `P_LIMIT` | 1e6 bar | largest total pressure of a solve; `RuntimeError` above |

**The table of H$_2$ and He.** `data/h_he_densities.npz` holds `ln_T` (21 temperatures, 631 to 6310 K, \[K\]), `ln_P` (114 pressures, 1 bar to 447 kbar, \[bar\]) and `ln_rho_H2`, `ln_rho_He` (density \[g/cm$^3$\]), all as natural logarithms. `tools/build_h_he_table.py` cuts it from the tables of Chabrier et al. (2019)[^cite-chabrier2019].

::: calliope.real_gas
    options:
      inherited_members: false
      show_source: true

[^cite-chabrier2019]: G. Chabrier, S. Mazevet, F. Soubiran, *[A new equation of state for dense hydrogen-helium mixtures](https://doi.org/10.3847/1538-4357/aaf99f)*, The Astrophysical Journal, 872, 51, 2019. [SciX](https://scixplorer.org/abs/2019ApJ...872...51C/abstract).
