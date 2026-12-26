# `calliope.h2_melt`

[H$_2$ in the melt](../../Explanations/h2_melt.md) derives the law and gives its limits. A solve uses this module when `ddict['solubility_H2']` is `'basalt_gilmore26'`.

| Function | Inputs | Result |
|---|---|---|
| `h2_ppmw` | H$_2$ pressure and total pressure \[bar\], temperature \[K\] | dissolved H$_2$ \[ppmw of the dry melt\] |
| `h2_mole_fraction` | the same | moles of H$_2$ over moles of H$_2$, MgO and SiO$_2$, from 0 to 1 |
| `critical_temperature` | total pressure \[bar\] | temperature \[K\] above which H$_2$ and melt mix fully, for the pressure held between 2 and 10 GPa |
| `is_miscible` | total pressure \[bar\], temperature \[K\], H$_2$ mole fraction of the melt | True where gas and melt are 1 fluid: above the critical temperature with an H$_2$ fraction above 0, and below 2 GPa above `X_CRIT` (about 0.717) |

`h2_ppmw` and `h2_mole_fraction` raise `ValueError` for a negative or NaN pressure and for a temperature that is NaN, infinite or not above 0 K. An H$_2$ pressure above the total pressure counts as the total pressure. `is_miscible` takes the values of a solved state and does not check them.

Basalt runs stand behind 0.5 to 3 GPa at 1673 to 1723 K, and simulations behind 2 to 10 GPa at 2500 to 3500 K.

::: calliope.h2_melt
    options:
      inherited_members: false
      show_source: true
