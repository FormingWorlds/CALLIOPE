# `calliope.melt_oxygen`

This module gives the oxygen that S and N in the melt set free from the silicate, and the S and N contents above which a solve marks its melt. A solve reads the setting from `ddict['melt_oxygen']`. It can return contents above the limits: it then sets `melt_overfull` = 1 and logs a warning, once per element and process. [Oxygen from dissolved sulfur and nitrogen](../../Explanations/melt_oxygen.md) derives the numbers and names the papers.

| Constant&nbsp;or&nbsp;function | Value or inputs | Meaning |
|---|---|---|
| `MELT_OXYGEN` | `'none'`, `'sulfide'`, `'sulfide_nitride'` | settings, each with its oxygen \[kg/kg\] per S and per nitride N of the melt |
| `DEFAULT_MELT_OXYGEN` | `'sulfide_nitride'` | setting of a solve without the key |
| `O_PER_SULFIDE_S` | 0.49903 kg/kg | 1 O per S |
| `O_PER_NITRIDE_N` | 1.71332 kg/kg | 1.5 O per N |
| `O_SILICATE` | 0.4419 kg/kg | O of the peridotite KLB-1, the most that S and N can replace; `silicate_oxides` does not change it |
| `N_LIMIT_PPMW` | 95 000 ppmw | N content above which a melt is marked |
| `sulfur_limit` | temperature \[K\], pressure at the melt surface \[bar\], log10 of the oxygen fugacity in bar | the larger of 2 published S contents at saturation \[ppmw\], at most $10^6$; `ValueError` for a temperature below 1 K, a pressure below 0 or an input that is not finite |
| `oxygen_per_kg` | setting | its 2 numbers of `MELT_OXYGEN`; `ValueError` for any other value |

`sulfur_limit` rests on runs at 1 bar to 2.5 GPa near the iron-wüstite buffer and 1 bar to 4 GPa below it. Its pressure terms stay constant above these pressures. It holds for a mantle melt with the oxides of KLB-1 and 10 wt% FeO.

A solve returns `S_ppmw_limit`, the smaller of 2 numbers:

1. `sulfur_limit` at the state of the solve.
2. The S that would replace all O of the silicate that the nitride leaves: `O_SILICATE` less `O_PER_NITRIDE_N` times the nitride N, divided by `O_PER_SULFIDE_S`. The nitride N counts up to `N_LIMIT_PPMW` here.

The mark for nitrogen compares all dissolved N, nitride and N$_2$, with `N_ppmw_limit`.

::: calliope.melt_oxygen
    options:
      inherited_members: false
      show_source: true
