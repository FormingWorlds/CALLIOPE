# `calliope.paper_laws`

[Solubility under high pressure](../../Explanations/paper_laws.md) derives the laws and gives their limits. A solve uses this module when `ddict['solubility_laws']` is `'paper'`, and its constants when it is `'linear'`.

| Function | Inputs | Result |
|---|---|---|
| `dissolved_ppmw` | partial pressures \[bar\] (dict), total pressure \[bar\], temperature \[K\], offset from the iron-wüstite buffer \[log10\], name of the buffer, name of the water law | content \[ppmw\] of H$_2$O, CO$_2$, CO, CH$_4$, N$_2$ and S$_2$ (dict) |
| `water_ppmw` | fugacity \[bar\], total pressure \[bar\], temperature \[K\], the 2 numbers of `water_constants` | content of H$_2$O \[ppmw\], molecules and OH, without the hold at the maximum |
| `water_constants` | name of the water law (`'fit_molecular'` or `'fit_hydroxyl'`), content at 1 bar \[ppmw\] (default 524) | mole fraction of molecular H$_2$O at 1 bar, constant $a$ of the OH equation |
| `hydroxyl` | mole fraction of molecular H$_2$O, constant $a$ | mole fraction of OH |
| `carbon_ppmw` | gas (`'CO2'`, `'CO'` or `'CH4'`), fugacity \[bar\], total pressure \[bar\], temperature \[K\] | content \[ppmw\] of the formula, without the hold at the maximum |
| `sulfur_ppmw` | S$_2$ fugacity \[bar\], total pressure \[bar\], temperature \[K\], offset from the buffer, name of the buffer | content of S \[ppmw\] |
| `pressure_of_maximum` | gas, temperature \[K\] | total pressure \[bar\] above which the content is held |
| `held` | gas, partial pressure \[bar\], total pressure \[bar\], temperature \[K\] | fugacity and total pressure \[bar\] at which the law is read |

| Constant | Keys | Meaning |
|---|---|---|
| `AT_1_BAR` | CO$_2$, CO, CH$_4$ | content at a fugacity of 1 bar \[ppmw\] |
| `POWER` | H$_2$O, CO$_2$, CO, CH$_4$, S$_2$ | power of the fugacity |
| `VOLUME` | H$_2$O, CO$_2$, CO, CH$_4$, S$_2$ | volume in the melt \[cm$^3$/mol\] |
| `DATA_END` | H$_2$O, CO$_2$, CO, CH$_4$, N$_2$ | highest pressure of the experiments \[bar\] |
| `H2O_AT_1_BAR` | | content of H$_2$O over peridotite at a fugacity of 1 bar \[ppmw\] |
| `BASALT_MOLECULAR`, `OH_A`, `OH_B`, `OH_C` | | constants of the water law of [Dixon et al. (1995) for basalt](../../Explanations/paper_laws.md#water) <!-- docs-check: ignore --> |
| `MOLECULAR_MAX` | | largest mole fraction of molecular H$_2$O |

::: calliope.paper_laws
    options:
      inherited_members: false
      show_source: true
