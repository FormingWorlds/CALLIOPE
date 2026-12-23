# `calliope.h2_melt`

[H$_2$ in the melt](../../Explanations/h2_melt.md) derives the law and gives its limits. A solve uses this module when `ddict['solubility_H2']` is `'basalt_gilmore26'`.

| Function | Inputs | Result | Range |
|---|---|---|---|
| `h2_ppmw` | H$_2$ pressure and total pressure \[bar\], temperature \[K\] | dissolved H$_2$ \[ppmw of the dry melt\] | pressures of 0 or more, temperature above 0 |
| `h2_mole_fraction` | the same | moles of H$_2$ over moles of H$_2$, MgO and SiO$_2$ | 0 to 1 |
| `critical_temperature` | total pressure \[bar\] | temperature \[K\] above which H$_2$ and melt mix fully | pressure held between 2 and 10 GPa |
| `is_miscible` | total pressure \[bar\], temperature \[K\] | True where gas and melt are 1 fluid | True only from 2 GPa up |

`h2_ppmw` and `h2_mole_fraction` raise `ValueError` for a negative or missing (NaN) input. Data stand behind 0.5 to 3 GPa at 1673 to 1723 K, and simulations behind 2 to 10 GPa at 2500 to 3500 K.

::: calliope.h2_melt
    options:
      inherited_members: false
      show_source: true
