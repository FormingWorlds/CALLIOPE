# `calliope.paper_laws`

[Solubility under high pressure](../../Explanations/paper_laws.md) derives the laws and gives their limits. A solve uses this module when `ddict['solubility_laws']` is `'paper'`, and its constants when it is `'linear'`.

| Function | Inputs | Result |
|---|---|---|
| `dissolved_ppmw` | partial pressures \[bar\] (dict), total pressure \[bar\], temperature \[K\], offset from the iron-wüstite buffer \[log10\], name of the buffer | content \[ppmw\] of H$_2$O, CO$_2$, CO, CH$_4$, N$_2$ and S$_2$ (dict) |
| `carbon_ppmw` | gas (`'CO2'`, `'CO'` or `'CH4'`), fugacity \[bar\], total pressure \[bar\], temperature \[K\] | content \[ppmw\] of the formula, without the hold at the maximum |
| `sulfur_ppmw` | S$_2$ fugacity \[bar\], total pressure \[bar\], temperature \[K\], offset from the buffer, name of the buffer | content of S \[ppmw\] |
| `pressure_of_maximum` | gas, temperature \[K\] | total pressure \[bar\] above which the content is held |
| `held` | gas, partial pressure \[bar\], total pressure \[bar\], temperature \[K\] | fugacity and total pressure \[bar\] at which the law is read |

| Constant | Keys | Meaning |
|---|---|---|
| `AT_1_BAR` | CO$_2$, CO, CH$_4$ | content at a fugacity of 1 bar \[ppmw\] |
| `POWER` | CO$_2$, CO, CH$_4$, S$_2$ | power of the fugacity |
| `VOLUME` | CO$_2$, CO, CH$_4$, S$_2$ | volume in the melt \[cm$^3$/mol\] |
| `DATA_END` | CO$_2$, CO, CH$_4$, N$_2$ | highest pressure of the experiments \[bar\] |
| `H2O_LAW` | | law of H$_2$O, a function of partial pressure, total pressure and temperature; `None` as long as it is not chosen |

::: calliope.paper_laws
    options:
      inherited_members: false
      show_source: true
