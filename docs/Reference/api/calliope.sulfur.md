# `calliope.sulfur`

This module gives the partial pressures of S$_3$ to S$_8$ in equilibrium with S$_2$. A solve with `ddict['sulfur_vapour'] = True` calls it. [Sulfur vapour](../../Explanations/equilibrium_chemistry.md#sulfur-vapour) explains the equations, their source and their limits.

| Function | Inputs | Result |
|---|---|---|
| `ln_constants` | temperature \[K\] | array of 6 numbers, $\ln K_k$ of S$_3$ to S$_8$, for pressures in bar |
| `allotrope_pressures` | S$_2$ pressure \[bar\], temperature \[K\] | dictionary with the 6 pressures \[bar\] of `S3` to `S8`; all are 0 for an S$_2$ pressure of 0 or below |

Both raise `ValueError` for a temperature that is not positive and finite. The names of the 6 gases are in `calliope.constants.sulfur_allotropes`. The molar mass of S$_k$ is $k/2$ times that of S$_2$, so that the split conserves the mass of sulfur.

::: calliope.sulfur
    options:
      inherited_members: false
      show_source: true
